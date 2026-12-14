#!/usr/bin/env python3
"""Rebuild the bounded 2026-12-14 public V3V4 pilot, without network or dependencies.

Accept either the original public-reference analysis directory or the compact
source archive in an existing bundle. Re-extract every source marker, verify
the archived analysis, preserve original species labels, and retain every
eligible competitor. This builder never establishes species-call validation.
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import re


BUNDLE_ID = "v3v4-pathogen-pilot-20261214"
RELEASE = "2026-12-14"
FORWARD = "CCTACGGGNGGCWGCAG"
REVERSE = "GACTACHVGGGTATCTAATCC"
ASSAY = {
    "id": "16S-V3V4-341F-805R",
    "forward_primer": FORWARD,
    "reverse_primer": REVERSE,
    "sequence_region": "primer-excluded-merged",
    "orientation": "forward",
    "min_length": 400,
    "max_length": 470,
}
IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
    "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT",
    "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
ACCESSION = re.compile(r"[A-Z][A-Z0-9_]*\.[0-9]+")
SOURCE_FILES = (
    "source/records.jsonl",
    "source/reference_sequences.fasta",
    "source/collection_manifest.json",
    "source/input_provenance.json",
)
QC_FIELDS = (
    "v3v4_status", "orientation", "forward_start0", "reverse_start0",
    "forward_mismatches", "reverse_mismatches", "primer_inclusive_length",
)
KNOWN_CONFLICTS = {
    "MN889306.1": (
        "Original A. baumannii label flagged in the source-reference review: "
        "its V3V4 insert matches A. soli NR_044454.1. Retain the submitted "
        "label and the full competitor sequence; identity is not adjudicated."
    ),
    "MF144500.1": (
        "Original P. aeruginosa label flagged in the source-reference review: "
        "its V3V4 insert matches the P. nitroreducens-associated sequence "
        "group. Retain the submitted label and the full competitor sequence; "
        "identity is not adjudicated."
    ),
}


def sha256(data: bytes | str) -> str:
    return hashlib.sha256(data.encode("utf-8") if isinstance(data, str) else data).hexdigest()


def json_bytes(value: object) -> bytes:
    return (json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2) + "\n").encode("utf-8")


def canonical_sha256(value: object) -> str:
    return sha256(json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":")))


def file_descriptor(data: bytes) -> dict:
    return {"sha256": sha256(data), "bytes": len(data)}


def indexed(rows: list[dict], label: str) -> dict[str, dict]:
    result = {}
    for row in rows:
        accession = row.get("accession", "")
        if not ACCESSION.fullmatch(accession):
            raise ValueError(f"{label}: accession.version required, got {accession!r}")
        if accession in result:
            raise ValueError(f"{label}: duplicate accession {accession}")
        result[accession] = row
    return result


def read_fasta(data: bytes) -> dict[str, str]:
    records, accession, chunks = {}, None, []
    for line in data.decode("ascii").splitlines():
        if not line.strip():
            continue
        if line.startswith(">"):
            if accession is not None:
                records[accession] = "".join(chunks).upper()
            accession = line[1:].split()[0]
            if accession in records or not ACCESSION.fullmatch(accession):
                raise ValueError(f"FASTA duplicate or invalid accession.version: {accession!r}")
            chunks = []
        elif accession is None:
            raise ValueError("FASTA sequence before the first accession")
        else:
            chunks.append("".join(line.split()))
    if accession is not None:
        records[accession] = "".join(chunks).upper()
    if not records or any(not seq or set(seq) - set(IUPAC) for seq in records.values()):
        raise ValueError("FASTA must contain nonempty IUPAC nucleotide sequences")
    return records


def original_organism(row: dict) -> tuple[str, str]:
    """Use explicit original metadata when present; never use harmonized names."""
    for key in ("original_organism", "organism"):
        value = row.get(key)
        if isinstance(value, str) and value.strip():
            return value.strip(), f"metadata.{key}"
    values = row.get("source_qualifiers", {}).get("organism", [])
    if len(values) == 1 and isinstance(values[0], str):
        return values[0].strip(), "metadata.source_qualifiers.organism"
    return "", "unresolved"


def named_species(organism: str) -> str:
    """Retain an explicit source binomial, or an empty unresolved-species field."""
    tokens = organism.split()
    unresolved = {
        "sp", "spp", "bacterium", "uncultured", "unclassified", "unidentified",
        "endosymbiont", "metagenome", "cf", "aff", "group", "complex",
    }
    if len(tokens) < 2 or tokens[1].rstrip(".").lower() in unresolved:
        return ""
    if not re.fullmatch(r"[A-Z][a-z]+", tokens[0]):
        return ""
    if not re.fullmatch(r"[a-z][a-z-]+", tokens[1]):
        return ""
    if len(tokens) > 2 and tokens[2].lower().rstrip(".") in {"group", "complex"}:
        return ""
    return " ".join(tokens[:2])


def record_status(record: dict) -> str:
    if record["accession"] in KNOWN_CONFLICTS:
        return "conflict"
    # RefSeq accession syntax alone is not evidence that the record was reviewed.
    if re.search(r"\bREVIEWED REFSEQ:", record.get("ncbi_comment", "")):
        return "reviewed"
    return "unreviewed"


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def primer_hits(sequence: str, primer: str) -> list[tuple[int, int]]:
    """Ungapped degenerate-primer matches; ambiguous source bases mismatch."""
    allowed = [IUPAC[base] for base in primer]
    hits = []
    for start in range(len(sequence) - len(primer) + 1):
        errors = 0
        for offset, bases in enumerate(allowed):
            errors += sequence[start + offset] not in bases
            if errors > 2:
                break
        else:
            hits.append((start, errors))
    return hits


def extract_v3v4(sequence: str) -> dict:
    """Independently reproduce the source analysis's unique best primer pair."""
    reverse_site = reverse_complement(REVERSE)
    candidates = []
    for orientation, oriented in (("+", sequence), ("-", reverse_complement(sequence))):
        left = primer_hits(oriented, FORWARD)
        right = primer_hits(oriented, reverse_site)
        for forward_start, forward_errors in left:
            for reverse_start, reverse_errors in right:
                inclusive_length = reverse_start + len(REVERSE) - forward_start
                if 350 <= inclusive_length <= 550:
                    candidates.append({
                        "orientation": orientation,
                        "forward_start0": forward_start,
                        "reverse_start0": reverse_start,
                        "forward_mismatches": forward_errors,
                        "reverse_mismatches": reverse_errors,
                        "primer_inclusive_length": inclusive_length,
                        "sequence": oriented[forward_start + len(FORWARD):reverse_start],
                    })
    if not candidates:
        return {"status": "no_eligible_primer_pair"}
    score = min(row["forward_mismatches"] + row["reverse_mismatches"] for row in candidates)
    best = [row for row in candidates if row["forward_mismatches"] + row["reverse_mismatches"] == score]
    if len(best) != 1:
        return {"status": "multiple_equally_good_primer_pairs", "candidate_count": len(best)}
    result = best[0]
    result["status"] = "ok" if set(result["sequence"]) <= set("ACGT") else "ambiguous_insert_bases"
    return result


def load_analysis(root: Path) -> dict:
    required = (
        "results/processed_references.json", "data/reference_metadata.json",
        "data/reference_manifest.json", "data/reference_sequences.fasta",
    )
    optional = (
        "results/reference_extraction_qc.csv", "results/analysis_manifest.json",
        "scripts/analyze_resolution.py", "scripts/fetch_references.py",
        "docs/interpretation_review.md",
    )
    files = {path: (root / path).read_bytes() for path in required}
    files.update({path: (root / path).read_bytes() for path in optional if (root / path).is_file()})
    metadata = indexed(json.loads(files["data/reference_metadata.json"]), "metadata")
    processed = indexed(json.loads(files["results/processed_references.json"]), "processed analysis")
    if set(processed) - set(metadata):
        raise ValueError("Processed analysis includes accessions absent from source metadata")
    collection = json.loads(files["data/reference_manifest.json"])
    for relative in ("data/reference_sequences.fasta", "data/reference_metadata.json"):
        expected = collection.get("output_files", {}).get(Path(relative).name, {}).get("sha256")
        if expected and sha256(files[relative]) != expected:
            raise ValueError(f"Original collection-manifest checksum mismatch: {relative}")
    qc = {}
    if "results/reference_extraction_qc.csv" in files:
        qc = indexed(list(csv.DictReader(io.StringIO(files["results/reference_extraction_qc.csv"].decode("utf-8")))), "extraction QC")
        if set(qc) != set(metadata):
            raise ValueError("Extraction QC and original metadata accession sets differ")
    if "results/analysis_manifest.json" in files:
        analysis = json.loads(files["results/analysis_manifest.json"])
        if analysis.get("forward_primer") != FORWARD or analysis.get("reverse_primer") != REVERSE:
            raise ValueError("Original analysis primers do not match the V3V4 pilot assay")
    records = []
    for accession, meta in sorted(metadata.items()):
        original, original_field = original_organism(meta)
        row = processed.get(accession)
        if row is None and named_species(original):
            raise ValueError(f"Named source record missing from processed analysis: {accession}")
        clean = (row or {}).get("regions", {}).get("v3v4")
        any_insert = (row or {}).get("regions_with_ambiguity", {}).get("v3v4", clean)
        if clean is not None and (not clean or set(clean) - set("ACGT") or clean != any_insert):
            raise ValueError(f"Inconsistent clean V3V4 in processed analysis: {accession}")
        records.append({
            "accession": accession,
            "original_organism": original,
            "original_organism_field": original_field,
            "source_species_field": meta.get("species"),
            "processed_species_original": (row or {}).get("species_original"),
            "processed_species_harmonized": (row or {}).get("species_harmonized"),
            "source_url": meta.get("source_url", f"https://www.ncbi.nlm.nih.gov/nuccore/{accession}"),
            "source_sequence_length": meta["length"],
            "source_sequence_sha256": meta["sha256"],
            "ncbi_comment": meta.get("comment", ""),
            "taxids": meta.get("taxids", []),
            "strain": meta.get("strain", []),
            "type_material": meta.get("type_material", []),
            "culture_collection": meta.get("culture_collection", []),
            "aliases": meta.get("aliases", []),
            "original_genbank_accessions": meta.get("original_genbank_accessions", []),
            "panel_sources": meta.get("panel_sources", []),
            "collection_queries": meta.get("collection_queries", []),
            "source_metadata_canonical_sha256": canonical_sha256(meta),
            "source_processed_canonical_sha256": canonical_sha256(row) if row is not None else None,
            "processed_record_present": row is not None,
            "processed_clean_v3v4_sha256": sha256(clean) if clean is not None else None,
            "processed_any_v3v4_sha256": sha256(any_insert) if any_insert is not None else None,
            "original_extraction_qc": {key: qc[accession].get(key, "") for key in QC_FIELDS} if qc else {},
        })
    return {
        "records": records,
        "fasta": files["data/reference_sequences.fasta"],
        "collection_manifest": files["data/reference_manifest.json"],
        "input_provenance": {
            "schema_version": 1,
            "source_dataset": "public-16s-species-resolution-20261214",
            "source_kind": "Public NCBI short 16S marker records; no project ASVs or patient data",
            "original_files": {path: file_descriptor(data) for path, data in sorted(files.items())},
            "row_hash_encoding": "UTF-8 JSON with sorted keys, ensure_ascii=False, compact separators; no trailing newline",
            "archive_policy": "Original source FASTA and collection manifest retained verbatim; selected metadata and extracted-region hashes retain a compact offline rebuild input. Full processed analysis, full metadata, and raw NCBI XML are identified by their hashes, not duplicated.",
            "extraction_rule": "Both orientations; ungapped IUPAC primers; at most 2 mismatches per primer; 350-550 nt primer-inclusive span; unique minimum total mismatch pair; exclude both primer sites; source ambiguous bases never imputed",
            "bundle_length_filter": [ASSAY["min_length"], ASSAY["max_length"]],
            "taxonomy_policy": "Original organism binomial only; no synonym harmonization. Unresolved labels remain competitors with an empty species field.",
        },
    }


def load_snapshot(bundle: Path) -> dict:
    manifest = json.loads((bundle / "manifest.json").read_bytes())
    if manifest.get("reference_id") != BUNDLE_ID or manifest.get("release") != RELEASE:
        raise ValueError("Source bundle is not the expected public V3V4 pilot release")
    files = {}
    for relative in SOURCE_FILES:
        data = (bundle / relative).read_bytes()
        expected = manifest.get("provenance", {}).get("source_archive", {}).get(relative)
        if expected != file_descriptor(data):
            raise ValueError(f"Source archive checksum/size mismatch: {relative}")
        files[relative] = data
    return {
        "records": [json.loads(line) for line in files["source/records.jsonl"].decode("utf-8").splitlines() if line],
        "fasta": files["source/reference_sequences.fasta"],
        "collection_manifest": files["source/collection_manifest.json"],
        "input_provenance": json.loads(files["source/input_provenance.json"]),
    }


def evaluate_record(record: dict, sequence: str) -> dict:
    accession = record["accession"]
    if len(sequence) != record["source_sequence_length"] or sha256(sequence) != record["source_sequence_sha256"]:
        raise ValueError(f"Source sequence checksum/length mismatch: {accession}")
    extraction = extract_v3v4(sequence)
    insert = extraction.get("sequence", "")
    clean_hash = sha256(insert) if extraction["status"] == "ok" else None
    if record["processed_record_present"]:
        if clean_hash != record["processed_clean_v3v4_sha256"]:
            raise ValueError(f"Re-extracted clean V3V4 differs from original analysis: {accession}")
        if (sha256(insert) if insert else None) != record["processed_any_v3v4_sha256"]:
            raise ValueError(f"Re-extracted V3V4 differs from original analysis: {accession}")
    for key, expected in record.get("original_extraction_qc", {}).items():
        actual = extraction.get("status" if key == "v3v4_status" else key, "")
        if str(actual) != str(expected):
            raise ValueError(f"Original extraction QC disagrees for {accession}: {key}")
    reason = "" if extraction["status"] == "ok" else extraction["status"]
    if not reason and not ASSAY["min_length"] <= len(insert) <= ASSAY["max_length"]:
        reason = "outside_assay_length_bounds"
    return {
        "record": record,
        "species": named_species(record["original_organism"]),
        "record_status": record_status(record),
        "extraction": extraction,
        "sequence": insert,
        "included": not reason,
        "exclusion_reason": reason,
    }


def tsv_bytes(rows: list[dict], columns: list[str]) -> bytes:
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def record_provenance(row: dict) -> dict:
    record, extraction = row["record"], row["extraction"]
    insert_start = extraction.get("forward_start0")
    insert_start = insert_start + len(FORWARD) if insert_start is not None else None
    insert_end = extraction.get("reverse_start0")
    original_start, original_end = insert_start, insert_end
    if extraction.get("orientation") == "-":
        original_start = record["source_sequence_length"] - insert_end
        original_end = record["source_sequence_length"] - insert_start
    return {
        "reference_id": record["accession"],
        "original_organism": record["original_organism"],
        "species": row["species"],
        "source_url": record["source_url"],
        "record_status": row["record_status"],
        "included": "true" if row["included"] else "false",
        "exclusion_reason": row["exclusion_reason"],
        "source_sequence_length": record["source_sequence_length"],
        "source_sequence_sha256": record["source_sequence_sha256"],
        "extraction_status": extraction["status"],
        "source_orientation": extraction.get("orientation", ""),
        "forward_start0": extraction.get("forward_start0", ""),
        "reverse_start0": extraction.get("reverse_start0", ""),
        "forward_mismatches": extraction.get("forward_mismatches", ""),
        "reverse_mismatches": extraction.get("reverse_mismatches", ""),
        "primer_inclusive_length": extraction.get("primer_inclusive_length", ""),
        "oriented_insert_start0": insert_start,
        "oriented_insert_end0": insert_end,
        "original_insert_start0": original_start,
        "original_insert_end0": original_end,
        "insert_length": len(row["sequence"]) if row["sequence"] else None,
        "insert_sha256": sha256(row["sequence"]) if row["sequence"] else "",
        "source_metadata_canonical_sha256": record["source_metadata_canonical_sha256"],
        "source_processed_canonical_sha256": record["source_processed_canonical_sha256"],
        "known_conflict_note": KNOWN_CONFLICTS.get(record["accession"], ""),
    }


def coverage_evidence(rows: list[dict], collection: dict) -> dict:
    included = [row for row in rows if row["included"]]
    by_species = defaultdict(lambda: {"source_records": 0, "included_records": 0, "excluded_records": 0})
    for row in rows:
        counts = by_species[row["species"]]
        counts["source_records"] += 1
        counts["included_records" if row["included"] else "excluded_records"] += 1
    conflicts = []
    for row in included:
        accession = row["record"]["accession"]
        if accession in KNOWN_CONFLICTS:
            witnesses = [
                {"reference_id": other["record"]["accession"], "species": other["species"], "source_url": other["record"]["source_url"]}
                for other in included
                if other["sequence"] == row["sequence"] and other["species"] != row["species"]
            ]
            conflicts.append({"reference_id": accession, "original_species": row["species"], "note": KNOWN_CONFLICTS[accession], "exact_v3v4_other_species_witnesses": witnesses})
    lengths = [len(row["sequence"]) for row in included]
    return {
        "schema_version": 1,
        "status": "bounded_panel",
        "source_records": len(rows),
        "included_records": len(included),
        "excluded_records": len(rows) - len(included),
        "unique_included_sequences": len({row["sequence"] for row in included}),
        "named_species_in_source": len({row["species"] for row in rows if row["species"]}),
        "named_species_included": len({row["species"] for row in included if row["species"]}),
        "unresolved_label_competitors_included": sum(not row["species"] for row in included),
        "included_length_range": [min(lengths), max(lengths)] if lengths else [],
        "included_record_status_counts": dict(sorted(Counter(row["record_status"] for row in included).items())),
        "excluded_by_reason": dict(sorted(Counter(row["exclusion_reason"] for row in rows if not row["included"]).items())),
        "original_target_labels": collection.get("targets", []),
        "original_required_neighbor_queries": collection.get("required_named_neighbors", []),
        "required_neighbor_query_returned_labels": collection.get("required_neighbor_query_returned_labels", {}),
        "records_by_original_species": dict(sorted(by_species.items())),
        "known_source_label_conflicts": conflicts,
        "limitations": [
            "Finite source panel: genus RefSeq markers plus capped target and neighbor supplements; not an exhaustive clinical, environmental, or genus-wide sequence database.",
            "Original source labels and NCBI review annotations are not independent biological truth or held-out validation.",
            "All eligible accessions and identical sequences are retained; accession counts do not measure independent strains, genomes, or rRNA operons.",
            "Excluded ambiguous and unextractable records can conceal additional competitors; all exclusions remain in the archive and provenance table.",
            "All distances and exact collisions are conditional on this reference snapshot and assay endpoints, not species-call accuracy.",
            "Known conflict annotations are not an exhaustive label audit and do not resolve organism identity.",
            "No actual project ASVs, abundance tables, positive controls, negative controls, or independent truth labels were supplied to this bundle build.",
        ],
    }


def readme_text(coverage: dict) -> str:
    counts = coverage["included_record_status_counts"]
    length_range = coverage["included_length_range"]
    targets = "\n".join(
        f"| {species} | {coverage['records_by_original_species'].get(species, {}).get('source_records', 0)} | {coverage['records_by_original_species'].get(species, {}).get('included_records', 0)} |"
        for species in coverage["original_target_labels"]
    )
    return f"""# Bounded public V3V4 reference pilot — {RELEASE}

This is a finite **public NCBI reference panel**, assembled to exercise the optional
RiboSnake species-evidence layer. It is not a complete clinical database and has
**no empirical species-call validation**. The manifest deliberately declares
`coverage.status: bounded_panel` and `validations: []`. Neither successful build
checks nor an exact reference match changes those declarations.

## Contents and scope

The archived analysis supplied {coverage['source_records']:,} short 16S marker
records. The bundle retains all {coverage['included_records']:,} eligible full
V3V4 inserts, comprising {coverage['unique_included_sequences']:,} distinct
sequences and {coverage['named_species_included']:,} original binomial labels.
All accessions and version suffixes are preserved, including identical sequences;
different accessions are not assumed to be independent strains or genomes.

| Original target label | Source records | Eligible V3V4 records |
| --- | ---: | ---: |
{targets}

Competitor coverage extends beyond those five targets to the eligible references
from the entire collected panel. It is not restricted to target sequences or to
a preferred RefSeq subset. Collection was bounded: genus RefSeq queries, capped
GenBank target additions, and specified neighbor supplements. See the original
`source/collection_manifest.json` for query URLs, retrieval timestamps, request
hashes, caps, returned labels, and sampling limitations. Later NCBI updates do
not alter this archived snapshot.

## Exact assay representation

| Field | Contract |
| --- | --- |
| Assay ID | `16S-V3V4-341F-805R` |
| Forward primer | `{FORWARD}` |
| Reverse primer | `{REVERSE}` |
| Sequence region | `primer-excluded-merged` |
| Sequence orientation | Forward from the 341F site |
| Accepted complete insert length | 400–470 nt |
| Observed retained insert length | {length_range[0]}–{length_range[1]} nt |
| Reference alphabet | A, C, G, T only |

The builder searches both orientations for ungapped degenerate-primer sites,
allows at most two mismatches per primer, and considers 350–550 nt spans including
both primers. It requires a unique best pair by total primer mismatches and then
removes both primer binding sites. It independently checks that the result agrees
with the archived processed region and extraction QC. The 400–470 nt bundle
filter is applied to the complete primer-excluded insert afterward.

This is an extraction rule for homologous sites, not a PCR success model. A query
must have the same endpoints and forward orientation. Arbitrary trimming,
primer-retaining fragments, single-end reads, truncated inserts, and native
workflow output without the matching primer removal are not interchangeable
with these full sequences. No reference is silently cropped to force a match.

There are {coverage['excluded_records']} sequence/extraction exclusions:
{coverage['excluded_by_reason'].get('ambiguous_insert_bases', 0)} ambiguous inserts
and {coverage['excluded_by_reason'].get('no_eligible_primer_pair', 0)} records
without an eligible primer pair. `exclusions.tsv` records every reason;
`provenance.tsv` and the source FASTA retain all source records. Ambiguous source
bases are not imputed. An exclusion may remove a potential competitor and is
another reason the coverage claim remains bounded.

## Taxonomy and conflict policy

`taxonomy.tsv` has one row for every reference FASTA accession, with columns
`reference_id`, `species`, `source_url`, and `record_status`. Species comes from
the original organism metadata (`original_organism` when available; otherwise
the original `organism` field). Strain and subspecies suffixes stay in the source
archive; the resolver's species field is the explicit binomial.

The earlier analysis's harmonized species field is archived solely for audit.
It is **not** used to label or group competitors. In particular,
*Pseudomonas aeruginosa* and *Pseudomonas paraeruginosa* remain distinct. The
retrieved *Metapseudomonas otitidis* name also remains as retrieved. No medical
reporting-name mapping is applied. Unresolved `sp.`, `cf.`, `aff.`, uncultured,
group, or complex labels would remain eligible sequence competitors with an
empty species field; a binomial is never invented. This snapshot contains
{coverage['unresolved_label_competitors_included']} such eligible unnamed records.

Record status is conservative about its meaning:

- `reviewed` ({counts.get('reviewed', 0)} records): the archived NCBI comment
  explicitly contains `REVIEWED REFSEQ:`. This records source curation only;
  it does not establish organism truth or assay validation.
- `unreviewed` ({counts.get('unreviewed', 0)} records): no such explicit review
  annotation. These records remain full competitors.
- `conflict` ({counts.get('conflict', 0)} records): the source review flagged an
  unresolved label question. These records also remain full competitors.

The two explicit conflicts are retained with their original submitted labels:

- [MN889306.1](https://www.ncbi.nlm.nih.gov/nuccore/MN889306.1),
  *Acinetobacter baumannii*, has the same retained insert as
  [NR_044454.1](https://www.ncbi.nlm.nih.gov/nuccore/NR_044454.1), *A. soli*.
- [MF144500.1](https://www.ncbi.nlm.nih.gov/nuccore/MF144500.1),
  *Pseudomonas aeruginosa*, matches the nitroreducens-associated sequence
  group, including [NR_042435.1](https://www.ncbi.nlm.nih.gov/nuccore/NR_042435.1),
  *P. nitroreducens*.

`coverage.json` lists all exact other-species witnesses for those two flags.
These observations do not adjudicate which source labels are correct or prove
biological identity between correctly identified isolates. A low review status
never removes a tie or permits a more confident competing species call. Other
cross-species marker collisions remain visible even without a conflict flag;
an identical marker alone is not proof of a mislabeled record.

## Provenance and reproducibility

- `references.fasta` and `taxonomy.tsv`: resolver inputs; their SHA-256 hashes
  are bound into `manifest.json`.
- `coverage.json`: full source and retained species counts, exclusions, known
  conflict witnesses, and bounded-coverage evidence.
- `provenance.tsv`: all source accessions, original labels, source/insert hashes,
  extraction status, orientation, primer mismatch counts, and coordinates.
- `source/reference_sequences.fasta`: the original public marker FASTA,
  retained verbatim; no private patient sequences or project ASVs.
- `source/records.jsonl`: compact original metadata, NCBI review comments,
  processed-region checksums, and original extraction QC. Full original metadata
  and processed-row canonical hashes allow comparison to the archived analysis.
- `source/collection_manifest.json`: the original collection manifest,
  retained verbatim, including public retrieval links and raw response hashes.
- `source/input_provenance.json`: byte hashes of original inputs and analysis
  scripts, and a description of the compact archive. The full processed JSON,
  full metadata JSON, raw NCBI XML, and prior reports are not duplicated here.
- `SHA256SUMS`: every other bundle file, for local integrity checking.

Coordinates are zero-based, half-open. `forward_start0` and `reverse_start0`
refer to the source sequence after the recorded orientation is applied.
`oriented_insert_start0:end0` excludes both primers; `original_insert_start0:end0`
maps that interval back to the original source strand. No coordinate is invented
when a unique primer pair cannot be extracted.

From the repository root, rebuild with Python's standard library only:

```bash
python workflow/scripts/build_species_pilot.py \\
  --source-bundle resources/species/{BUNDLE_ID} \\
  --output-dir /tmp/ribosnake-species-pilot-rebuilt
diff -r resources/species/{BUNDLE_ID} /tmp/ribosnake-species-pilot-rebuilt
```

To recreate the compact archive directly from the original public-reference
analysis, use `--analysis-dir /path/to/16s-species-resolution-20261214` instead of
`--source-bundle`. No download, QIIME, Biopython, NumPy, or edlib is needed.
The source FASTA, every per-record source hash, the archived extracted-region
hashes, and original extraction QC are checked before output is written.
Sorting, formatting, release values, and hashes are deterministic; the builder
does not inject the current time or local absolute paths.

## Interpretation limits

Minimum edit distance and exact-reference agreement describe this finite panel,
not known species-identification accuracy. Source accessions can share strains
or biological material; complete within-species diversity and all rRNA operons
are not represented. This bundle has no held-out isolate/genome truth, calibrated
decision thresholds, or complete competitor-coverage evidence.

Actual project ASVs and their abundance tables have **not yet been provided**
for this pilot. Consequently, no claim is made about species yield, read-level
performance, negative controls, or any of the user's samples. Successful
software and checksum checks are not empirical biological validation. A future
validated release would require new explicit coverage and validation evidence;
this pilot must not acquire a blanket validation assertion.
"""


def build_files(snapshot: dict) -> dict[str, bytes]:
    records = indexed(snapshot["records"], "source archive")
    fasta = read_fasta(snapshot["fasta"])
    if set(records) != set(fasta):
        raise ValueError("Source FASTA and metadata accession sets differ")
    rows = [evaluate_record(record, fasta[accession]) for accession, record in sorted(records.items())]
    included = [row for row in rows if row["included"]]
    if not included:
        raise ValueError("No eligible V3V4 references")
    collection = json.loads(snapshot["collection_manifest"])
    coverage = coverage_evidence(rows, collection)
    provenance = [record_provenance(row) for row in rows]
    files = {
        "source/records.jsonl": ("\n".join(json.dumps(records[accession], ensure_ascii=False, sort_keys=True, separators=(",", ":")) for accession in sorted(records)) + "\n").encode("utf-8"),
        "source/reference_sequences.fasta": snapshot["fasta"],
        "source/collection_manifest.json": snapshot["collection_manifest"],
        "source/input_provenance.json": json_bytes(snapshot["input_provenance"]),
        "references.fasta": "".join(f">{row['record']['accession']}\n{row['sequence']}\n" for row in included).encode("ascii"),
        "taxonomy.tsv": tsv_bytes([
            {"reference_id": row["record"]["accession"], "species": row["species"], "source_url": row["record"]["source_url"], "record_status": row["record_status"]}
            for row in included
        ], ["reference_id", "species", "source_url", "record_status"]),
        "provenance.tsv": tsv_bytes(provenance, list(provenance[0])),
        "exclusions.tsv": tsv_bytes([row for row in provenance if row["included"] == "false"], [
            "reference_id", "original_organism", "species", "source_url", "exclusion_reason",
            "source_sequence_length", "source_sequence_sha256", "insert_length", "insert_sha256",
        ]),
        "coverage.json": json_bytes(coverage),
        "README.md": readme_text(coverage).encode("utf-8"),
    }
    manifest = {
        "schema_version": 1,
        "reference_id": BUNDLE_ID,
        "release": RELEASE,
        "assay": ASSAY,
        "reference_fasta_sha256": sha256(files["references.fasta"]),
        "reference_taxonomy_sha256": sha256(files["taxonomy.tsv"]),
        "coverage": {
            "status": "bounded_panel",
            "description": f"Finite public-reference snapshot: {len(included)} full primer-excluded V3V4 records from {len(rows)} collected markers. All eligible competitors and original species labels retained; no completeness or clinical-validation claim.",
            "evidence_uri": "coverage.json",
        },
        "validations": [],
        "reference_count": len(included),
        "source_record_count": len(rows),
        "taxonomy_policy": "Original organism binomial; no medical synonym collapse; unresolved labels remain competitors with an empty species field. Reviewed records indicate explicit NCBI source curation, not biological truth.",
        "provenance": {
            "builder": {"path": "workflow/scripts/build_species_pilot.py", "sha256": sha256(Path(__file__).read_bytes())},
            "source_archive": {path: file_descriptor(files[path]) for path in SOURCE_FILES},
            "supporting_files": {path: file_descriptor(files[path]) for path in ("coverage.json", "provenance.tsv", "exclusions.tsv", "README.md")},
            "source_kind": "public NCBI short 16S marker references",
        },
    }
    files["manifest.json"] = json_bytes(manifest)
    files["SHA256SUMS"] = "".join(f"{sha256(data)}  {path}\n" for path, data in sorted(files.items())).encode("ascii")
    return files


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--analysis-dir", type=Path, help="Original public-reference analysis directory")
    source.add_argument("--source-bundle", type=Path, help="Existing pilot containing the compact source archive")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    snapshot = load_analysis(args.analysis_dir) if args.analysis_dir else load_snapshot(args.source_bundle)
    files = build_files(snapshot)
    for relative, data in sorted(files.items()):
        path = args.output_dir / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    coverage = json.loads(files["coverage.json"])
    print(json.dumps({"reference_id": BUNDLE_ID, "source_records": coverage["source_records"], "included_records": coverage["included_records"], "excluded_records": coverage["excluded_records"], "coverage_status": "bounded_panel", "validations": []}, sort_keys=True))


if __name__ == "__main__":
    main()
