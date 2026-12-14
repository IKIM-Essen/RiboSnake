#!/usr/bin/env python3
"""Conservative, exact-sequence species evidence for merged V3-V4 ASVs.

This program consumes the post-abundance-filtered DADA2 feature table. The
workflow must enforce that provenance: FASTA and count files alone cannot prove
that features are ASVs rather than OTU centroids. It performs no denoising,
primer removal, alignment, reverse complementation, or empirical validation.

FASTA wrapping is removed and sequence letters are uppercased. Sequence hashes
in validation profiles are SHA-256 of that normalized sequence, without a
newline. Reference-file hashes instead cover the original file bytes.
"""

import argparse
import csv
from decimal import Decimal, InvalidOperation
import hashlib
import html
import io
import json
import os
from pathlib import Path
import re
import sys
import tempfile


ASSAY = {
    "id": "16S-V3V4-341F-805R",
    "forward_primer": "CCTACGGGNGGCWGCAG",
    "reverse_primer": "GACTACHVGGGTATCTAATCC",
    "sequence_region": "primer-excluded-merged",
    "orientation": "forward",
    "min_length": 400,
    "max_length": 470,
}
STATES = (
    "unique_reference_candidate",
    "ambiguous_species_set",
    "reference_label_conflict",
    "incomplete_reference_annotation",
    "no_exact_match",
    "ineligible_sequence",
)
TAXONOMY_FIELDS = ("reference_id", "species", "source_url", "record_status")
FEATURE_FIELDS = (
    "feature_id", "sequence_sha256", "sequence_length", "assignment_state",
    "candidate_species", "matching_reference_ids", "reporting_groups",
    "unresolved_reference_ids", "unreviewed_reference_ids", "conflict_reference_ids",
    "validation_status", "validation_ids", "reported_species", "fallback_label",
    "promotion_blockers", "eligibility_reasons", "total_count", "nonzero_samples",
)
SAMPLE_FIELDS = (
    "sample_id", "feature_id", "count", "sample_total", "post_filter_read_fraction",
    "assignment_state", "candidate_species", "validation_status", "reported_species",
)
NOTES = [
    "Candidates are exact, full-query, forward-string matches within the supplied reference snapshot.",
    "Reported species require a unique reviewed candidate, reviewed background coverage, and an applicable externally declared validation profile.",
    "Validation status records supplied external assessments. This program does not perform or independently verify empirical validation.",
    "The input contract is a post-abundance-filtered DADA2 feature-count table and its merged, primer-excluded ASVs; the workflow enforces that provenance.",
    "Read fractions use all counts in the supplied table, including unresolved, unmatched, and ineligible features. They are not absolute cell counts.",
    "Shared-feature counts remain attached to their ASV and are not allocated or duplicated across candidate species.",
    "Upstream filtering can remove sample columns. Specimens in a supplied roster but absent from the export have unknown results and denominators; they are not imputed as zeros.",
    "No exact match or no retained counts does not establish biological absence or a detection limit.",
    "Species marker evidence does not establish viability, strain, serogroup, virulence, antimicrobial resistance, or health risk.",
]
STATE_LABELS = {
    "unique_reference_candidate": "One reference-supported candidate",
    "ambiguous_species_set": "Marker shared between species",
    "reference_label_conflict": "Reference-label conflict",
    "incomplete_reference_annotation": "Reference species labels incomplete",
    "no_exact_match": "No exact reference match",
    "ineligible_sequence": "Sequence outside the accepted assay criteria",
}
VALIDATION_LABELS = {
    "not_assessed": "Not assessed",
    "validated": "Passed external assessment",
    "failed": "Failed external assessment",
}
BLOCKER_LABELS = {
    **STATE_LABELS,
    "reference_records_not_all_reviewed": "The matching reference records are not all reviewed.",
    "reference_source_provenance_missing": "A matching reference lacks its source provenance.",
    "reference_coverage_not_reviewed_background": "Background reference coverage has not been qualified.",
    "external_validation_not_assessed": "No applicable external assessment establishes this species assignment.",
    "external_validation_failed": "An applicable external assessment failed.",
}


class EvidenceError(ValueError):
    """An invalid input or an inconsistent evidence manifest."""


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def sequence_sha256(sequence):
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def _text(value, label):
    if not isinstance(value, str) or not value.strip():
        raise EvidenceError("{} must be a nonempty string".format(label))
    return value


def _hash(value, label):
    if not isinstance(value, str) or not re.fullmatch(r"[0-9a-fA-F]{64}", value):
        raise EvidenceError("{} must be a SHA-256 hex digest".format(label))
    return value.lower()


def _unique_json_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise EvidenceError("Duplicate JSON key: {!r}".format(key))
        result[key] = value
    return result


def read_manifest(path):
    try:
        with Path(path).open(encoding="utf-8-sig") as handle:
            manifest = json.load(handle, object_pairs_hook=_unique_json_object)
    except json.JSONDecodeError as error:
        raise EvidenceError("Invalid manifest JSON: {}".format(error)) from error
    if not isinstance(manifest, dict):
        raise EvidenceError("Manifest must be an object")
    if type(manifest.get("schema_version")) is not int or manifest["schema_version"] != 1:
        raise EvidenceError("Manifest schema_version must be integer 1")
    for key in ("reference_id", "release"):
        _text(manifest.get(key), "Manifest " + key)
    assay = manifest.get("assay")
    if not isinstance(assay, dict):
        raise EvidenceError("Manifest assay must be an object")
    for key, expected in ASSAY.items():
        if assay.get(key) != expected or type(assay.get(key)) is not type(expected):
            raise EvidenceError("Unsupported assay {}: expected {!r}".format(key, expected))
    for key in ("reference_fasta_sha256", "reference_taxonomy_sha256"):
        manifest[key] = _hash(manifest.get(key), "Manifest " + key)
    coverage = manifest.get("coverage")
    if not isinstance(coverage, dict) or coverage.get("status") not in {
        "bounded_panel", "reviewed_background"
    }:
        raise EvidenceError("Manifest coverage.status must be bounded_panel or reviewed_background")
    for key in ("description", "evidence_uri"):
        _text(coverage.get(key), "Manifest coverage." + key)
    validations = manifest.get("validations", [])
    if not isinstance(validations, list):
        raise EvidenceError("Manifest validations must be a list")
    seen = set()
    for number, profile in enumerate(validations, 1):
        label = "Validation profile {}".format(number)
        if not isinstance(profile, dict):
            raise EvidenceError(label + " must be an object")
        profile["sequence_sha256"] = _hash(profile.get("sequence_sha256"), label + " sequence_sha256")
        for key in ("species", "evidence_uri", "scope", "validation_id", "assay_id"):
            _text(profile.get(key), label + " " + key)
        if not is_binomial(profile["species"]):
            raise EvidenceError(label + " species must be a resolved binomial")
        if profile.get("status") not in {"validated", "failed"}:
            raise EvidenceError(label + " status must be validated or failed")
        if profile["validation_id"] in seen:
            raise EvidenceError("Duplicate validation_id: {!r}".format(profile["validation_id"]))
        seen.add(profile["validation_id"])
        for key in ("reference_fasta_sha256", "reference_taxonomy_sha256"):
            profile[key] = _hash(profile.get(key), label + " " + key)
            if profile[key] != manifest[key]:
                raise EvidenceError(label + " " + key + " does not match the manifest snapshot")
        if profile["assay_id"] != assay["id"]:
            raise EvidenceError(label + " assay_id does not match the manifest assay")
    manifest["validations"] = sorted(validations, key=lambda row: row["validation_id"])
    return manifest


def read_fasta(path, allow_empty=False):
    records = {}
    current = None
    fragments = []

    def finish():
        if current is not None:
            sequence = "".join(fragments).upper()
            if not sequence:
                raise EvidenceError("Empty FASTA sequence for {!r} in {}".format(current, path))
            records[current] = sequence

    with Path(path).open(encoding="utf-8-sig") as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                finish()
                header = line[1:].split()
                if not header:
                    raise EvidenceError("Empty FASTA identifier in {} at line {}".format(path, number))
                current = header[0]
                if current in records:
                    raise EvidenceError("Duplicate FASTA identifier {!r} in {}".format(current, path))
                fragments = []
            else:
                if current is None:
                    raise EvidenceError("Sequence before FASTA header in {} at line {}".format(path, number))
                fragments.append("".join(line.split()))
        finish()
    if not records and not allow_empty:
        raise EvidenceError("No reference sequences in {}".format(path))
    return records


def is_binomial(label):
    """Recognize full binomials; preserve every original label separately."""
    match = re.fullmatch(r"([A-Z][A-Za-z0-9_-]+) ([a-z][a-z0-9_-]+)", label or "")
    if not match:
        return False
    genus, epithet = (part.lower() for part in match.groups())
    return genus not in {"uncultured", "unclassified", "unknown", "unidentified", "unassigned"} and epithet not in {
        "sp", "spp", "bacterium", "bacteria", "uncultured", "unclassified", "unknown", "unidentified",
        "unassigned", "unresolved", "metagenome"
    }


def _identifier(value, label):
    if not value or value != value.strip():
        raise EvidenceError(label + " must be nonempty without surrounding whitespace")
    return value


def read_taxonomy(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames
        if not header or len(header) != len(set(header)):
            raise EvidenceError("Missing or duplicate reference-taxonomy header fields")
        missing = sorted(set(TAXONOMY_FIELDS) - set(header))
        if missing:
            raise EvidenceError("Missing reference-taxonomy fields: " + ", ".join(missing))
        records = {}
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise EvidenceError("Malformed reference-taxonomy row at line {}".format(reader.line_num))
            identifier = _identifier(row["reference_id"], "Reference identifier")
            if identifier in records:
                raise EvidenceError("Duplicate taxonomy reference_id: {!r}".format(identifier))
            if row["record_status"] not in {"reviewed", "unreviewed", "conflict"}:
                raise EvidenceError("Invalid record_status for reference {!r}".format(identifier))
            if row["species"] != row["species"].strip():
                raise EvidenceError("Species label has surrounding whitespace for {!r}".format(identifier))
            records[identifier] = {
                "reference_id": identifier,
                "species": row["species"],
                "source_url": row["source_url"],
                "record_status": row["record_status"],
                "reporting_group": row.get("reporting_group", ""),
            }
    return records


def _parse_count(value, sample, feature):
    try:
        number = Decimal(value)
    except InvalidOperation as error:
        raise EvidenceError("Invalid count for sample {!r}, feature {!r}: {!r}".format(sample, feature, value)) from error
    if not number.is_finite() or number < 0 or number != number.to_integral_value():
        raise EvidenceError("Counts must be finite nonnegative integers; sample {!r}, feature {!r}".format(sample, feature))
    return int(number)


def read_counts(path):
    samples = None
    counts = {}
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row or all(not cell for cell in row):
                continue
            if samples is None:
                if row[0] != "#OTU ID":
                    if row[0].startswith("#"):
                        continue
                    raise EvidenceError("Count table requires a #OTU ID header")
                samples = [_identifier(value, "Sample identifier") for value in row[1:]]
                if not samples:
                    raise EvidenceError("Count table must retain at least one sample column")
                if len(samples) != len(set(samples)):
                    raise EvidenceError("Duplicate sample identifier in count-table header")
                continue
            if len(row) != len(samples) + 1:
                raise EvidenceError("Count-table row has the wrong number of columns: {!r}".format(row[0]))
            feature = _identifier(row[0], "Feature identifier")
            if feature in counts:
                raise EvidenceError("Duplicate count-table feature identifier: {!r}".format(feature))
            counts[feature] = {sample: _parse_count(value, sample, feature) for sample, value in zip(samples, row[1:])}
    if samples is None:
        raise EvidenceError("Count table requires a #OTU ID header")
    return samples, counts


def read_sample_metadata(path):
    """Read only the existing RiboSnake CSV's specimen identifiers."""
    identifiers = []
    seen = set()
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader, None)
        if not header:
            raise EvidenceError("Sample metadata CSV requires a sample_name header")
        normalized = [value.strip().lower() for value in header]
        if len(normalized) != len(set(normalized)):
            raise EvidenceError("Duplicate normalized sample-metadata header fields")
        if "sample_name" not in normalized:
            raise EvidenceError("Sample metadata CSV requires a sample_name header")
        column = normalized.index("sample_name")
        for row in reader:
            if not row:
                continue
            if row[0].strip().lower() == "#q2:types":
                continue
            if len(row) != len(header):
                raise EvidenceError("Malformed sample-metadata CSV row at line {}".format(reader.line_num))
            if row[column].strip().lower() == "#q2:types":
                continue
            identifier = _identifier(row[column], "Sample metadata sample_name")
            if identifier in seen:
                raise EvidenceError("Duplicate sample metadata identifier: {!r}".format(identifier))
            seen.add(identifier)
            identifiers.append(identifier)
    return identifiers


def _same_ids(left, right, label):
    if set(left) != set(right):
        only_left = sorted(set(left) - set(right))
        only_right = sorted(set(right) - set(left))
        raise EvidenceError("{} ID mismatch; only in first: {}; only in second: {}".format(label, only_left[:10], only_right[:10]))


def _eligibility_reasons(sequence, assay):
    reasons = []
    if not re.fullmatch(r"[ACGT]+", sequence):
        reasons.append("sequence_contains_non_ACGT_characters")
    if not assay["min_length"] <= len(sequence) <= assay["max_length"]:
        reasons.append("sequence_length_outside_assay_range")
    return reasons


def resolve_feature(feature_id, sequence, matching_references, manifest):
    reasons = _eligibility_reasons(sequence, manifest["assay"])
    # UTF-8 hashing keeps invalid input auditable without treating it as DNA.
    digest = hashlib.sha256(sequence.encode("utf-8")).hexdigest()
    refs = sorted(matching_references, key=lambda row: row["reference_id"])
    species = sorted({row["species"] for row in refs if is_binomial(row["species"])})
    unresolved = [row["reference_id"] for row in refs if not is_binomial(row["species"])]
    conflicts = [row["reference_id"] for row in refs if row["record_status"] == "conflict"]
    unreviewed = [row["reference_id"] for row in refs if row["record_status"] == "unreviewed"]
    if reasons:
        state = "ineligible_sequence"
    elif not refs:
        state = "no_exact_match"
    elif conflicts:
        state = "reference_label_conflict"
    elif unresolved:
        state = "incomplete_reference_annotation"
    elif len(species) > 1:
        state = "ambiguous_species_set"
    else:
        state = "unique_reference_candidate"
    profiles = [row for row in manifest["validations"] if row["sequence_sha256"] == digest]
    applicable = [row for row in profiles if len(species) == 1 and row["species"] == species[0]]
    statuses = {row["status"] for row in applicable}
    validation_status = "failed" if "failed" in statuses else "validated" if "validated" in statuses else "not_assessed"
    all_reviewed = bool(refs) and all(row["record_status"] == "reviewed" for row in refs)
    blockers = []
    if state != "unique_reference_candidate":
        blockers.append(state)
    if not all_reviewed:
        blockers.append("reference_records_not_all_reviewed")
    if any(not row["source_url"].strip() for row in refs):
        blockers.append("reference_source_provenance_missing")
    if manifest["coverage"]["status"] != "reviewed_background":
        blockers.append("reference_coverage_not_reviewed_background")
    if validation_status != "validated":
        blockers.append("external_validation_" + validation_status)
    reported = species[0] if not blockers else ""
    genera = {name.split(" ", 1)[0] for name in species}
    fallback = ""
    if not reported and len(genera) == 1 and not unresolved and state != "ineligible_sequence":
        fallback = next(iter(genera)) + " (species unresolved)"
    return {
        "feature_id": feature_id,
        "sequence": sequence,
        "sequence_sha256": digest,
        "sequence_length": len(sequence),
        "assignment_state": state,
        "candidate_species": species,
        "matching_reference_ids": [row["reference_id"] for row in refs],
        "matching_references": refs,
        "reporting_groups": sorted({row["reporting_group"] for row in refs if row["reporting_group"]}),
        "unresolved_reference_ids": unresolved,
        "unreviewed_reference_ids": unreviewed,
        "conflict_reference_ids": conflicts,
        "validation_status": validation_status,
        "validation_ids": [row["validation_id"] for row in applicable],
        "validation_evidence": profiles,
        "reported_species": reported,
        "fallback_label": fallback,
        "promotion_blockers": blockers,
        "eligibility_reasons": reasons,
    }


def analyze(sequences, counts, reference_fasta, reference_taxonomy, manifest, sample_metadata=None):
    paths = {key: Path(value) for key, value in {
        "sequences": sequences, "counts": counts, "reference_fasta": reference_fasta,
        "reference_taxonomy": reference_taxonomy, "manifest": manifest,
    }.items()}
    if sample_metadata is not None:
        paths["sample_metadata"] = Path(sample_metadata)
    settings = read_manifest(paths["manifest"])
    input_hashes = {key: sha256_file(path) for key, path in paths.items()}
    for key in ("reference_fasta", "reference_taxonomy"):
        if input_hashes[key] != settings[key + "_sha256"]:
            raise EvidenceError(key + " SHA-256 mismatch against the manifest")
    reference_sequences = read_fasta(paths["reference_fasta"])
    taxonomy = read_taxonomy(paths["reference_taxonomy"])
    _same_ids(reference_sequences, taxonomy, "Reference FASTA/taxonomy")
    by_sequence = {}
    for identifier, sequence in reference_sequences.items():
        reasons = _eligibility_reasons(sequence, settings["assay"])
        if reasons:
            raise EvidenceError("Ineligible reference sequence {!r}: {}".format(identifier, ", ".join(reasons)))
        by_sequence.setdefault(sequence, []).append(taxonomy[identifier])
    queries = read_fasta(paths["sequences"], allow_empty=True)
    samples, table = read_counts(paths["counts"])
    _same_ids(queries, table, "Sequence/count-table feature")
    expected_samples = None
    missing_samples = []
    if sample_metadata is not None:
        expected_samples = read_sample_metadata(paths["sample_metadata"])
        unexpected = sorted(set(samples) - set(expected_samples))
        if unexpected:
            raise EvidenceError("Exported samples not present in sample metadata: {}".format(unexpected[:10]))
        exported = set(samples)
        missing_samples = [sample for sample in expected_samples if sample not in exported]
    sample_totals = {sample: sum(row[sample] for row in table.values()) for sample in samples}
    features = []
    sample_rows = []
    state_features = dict.fromkeys(STATES, 0)
    state_counts = dict.fromkeys(STATES, 0)
    for feature_id in sorted(queries):
        feature = resolve_feature(feature_id, queries[feature_id], by_sequence.get(queries[feature_id], []), settings)
        feature["total_count"] = sum(table[feature_id].values())
        feature["nonzero_samples"] = sum(value > 0 for value in table[feature_id].values())
        features.append(feature)
        state_features[feature["assignment_state"]] += 1
        state_counts[feature["assignment_state"]] += feature["total_count"]
        for sample in samples:
            count = table[feature_id][sample]
            if count:
                sample_rows.append({
                    "sample_id": sample, "feature_id": feature_id, "count": count,
                    "sample_total": sample_totals[sample],
                    "post_filter_read_fraction": count / sample_totals[sample],
                    "assignment_state": feature["assignment_state"],
                    "candidate_species": feature["candidate_species"],
                    "validation_status": feature["validation_status"],
                    "reported_species": feature["reported_species"],
                })
    sample_rows.sort(key=lambda row: (row["sample_id"], row["feature_id"]))
    total = sum(sample_totals.values())
    return {
        "schema_version": 1,
        "analysis_type": "exact_forward_asv_species_evidence",
        "count_provenance": "post-abundance-filtered DADA2 feature-count table (required upstream workflow contract)",
        "sequence_normalization": "FASTA whitespace removed; letters uppercased; no trimming, substring matching, alignment, or reverse complementation",
        "reference_snapshot": {
            "reference_id": settings["reference_id"], "release": settings["release"],
            "reference_fasta_sha256": settings["reference_fasta_sha256"],
            "reference_taxonomy_sha256": settings["reference_taxonomy_sha256"],
            "reference_records": len(reference_sequences),
            "assay": settings["assay"], "coverage": settings["coverage"],
        },
        "inputs": {key: {"path": str(path.resolve()), "sha256": input_hashes[key]} for key, path in paths.items()},
        "summary": {
            "features": len(features), "samples": len(samples), "total_count": total,
            "expected_samples": len(expected_samples) if expected_samples is not None else None,
            "missing_from_export": len(missing_samples) if expected_samples is not None else None,
            "nonzero_sample_feature_rows": len(sample_rows), "no_retained_counts": total == 0,
            "reported_species_features": sum(bool(row["reported_species"]) for row in features),
            "feature_counts_by_assignment_state": state_features,
            "read_counts_by_assignment_state": state_counts,
        },
        "samples": [
            {"sample_id": sample, "total_count": sample_totals[sample], "has_retained_counts": sample_totals[sample] > 0,
             "data_state": "retained_counts" if sample_totals[sample] > 0 else "zero_total_in_export"}
            for sample in samples
        ] + [
            {"sample_id": sample, "total_count": None, "has_retained_counts": None, "data_state": "not_in_export"}
            for sample in missing_samples
        ],
        "features": features,
        "sample_evidence": sample_rows,
        "notes": NOTES,
    }


def _tsv(fields, rows):
    handle = io.StringIO(newline="")
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(fields)
    for row in rows:
        values = []
        for field in fields:
            value = row[field]
            if isinstance(value, (list, dict)):
                value = json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
            elif isinstance(value, float):
                value = format(value, ".12g")
            values.append(value)
        writer.writerow(values)
    return handle.getvalue()


def render_html(evidence):
    escape = lambda value: html.escape(str(value), quote=True)
    snapshot = evidence["reference_snapshot"]
    summary = evidence["summary"]
    limit = 1000
    parts = ["""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>ASV species evidence</title><style>
body{font:16px/1.5 system-ui,sans-serif;color:#142d3c;background:#f3f6f8;margin:0}main{max-width:1400px;margin:auto;padding:2rem}
h1,h2{line-height:1.2;color:#123b51}section{background:white;border:1px solid #d5e0e7;border-radius:10px;padding:1.2rem;margin:1.2rem 0}
.scroll{overflow:auto}table{border-collapse:collapse;width:100%;font-size:.88rem}th,td{text-align:left;vertical-align:top;padding:.6rem;border-bottom:1px solid #dfe7ed;overflow-wrap:anywhere}
th{background:#edf3f7}.notice{border-left:4px solid #b47600;padding:.6rem 1rem;background:#fff7e6}.muted{color:#4b6170}code{overflow-wrap:anywhere}a{color:#155a89}
details{margin-top:.6rem}summary{cursor:pointer;font-weight:600}.evidence{min-width:17rem}.evidence ul{padding-left:1.2rem}dt{font-weight:600}dd{margin:0 0 .65rem}
</style></head><body><main><h1>ASV species evidence</h1>
<p>Exact forward-sequence matches, preserved ambiguity, and separately declared external validation.</p>"""]
    parts.append("<section><h2>Assay and reference scope</h2><p><strong>16S V3–V4, 341F/805R</strong> · merged reads with primers excluded · forward orientation · {}–{} retained bases</p>".format(
        snapshot["assay"]["min_length"], snapshot["assay"]["max_length"]))
    if snapshot["coverage"]["status"] == "bounded_panel":
        parts.append('<p class="notice"><strong>Bounded reference panel: candidate assignments only.</strong> The background-coverage requirement for reporting a species has not been met.</p>')
    else:
        parts.append('<p class="notice"><strong>Reviewed background coverage is declared.</strong> Reporting a species also requires complete reviewed matching labels and an external assessment for the exact sequence and reference snapshot.</p>')
    parts.append("<p>{}</p><details><summary>Reference snapshot and coverage evidence</summary><dl>".format(escape(snapshot["coverage"]["description"])))
    for label, value in (
        ("Reference collection", snapshot["reference_id"]),
        ("Release", snapshot["release"]),
        ("Coverage evidence", snapshot["coverage"]["evidence_uri"]),
        ("Reference FASTA SHA-256", snapshot["reference_fasta_sha256"]),
        ("Reference taxonomy SHA-256", snapshot["reference_taxonomy_sha256"]),
    ):
        parts.append("<dt>{}</dt><dd><code>{}</code></dd>".format(escape(label), escape(value)))
    parts.append("</dl></details></section>")
    parts.append("<section><h2>Retained data</h2><p>{} features · {} exported samples · {} input counts · {} features with a reported species</p>".format(
        summary["features"], summary["samples"], summary["total_count"], summary["reported_species_features"]))
    if summary["expected_samples"] is not None:
        parts.append("<p>{} expected specimens in the supplied roster; {} absent from the exported table.</p>".format(
            summary["expected_samples"], summary["missing_from_export"]))
        if summary["missing_from_export"]:
            parts.append('<p class="notice">Specimens absent from the export have no observed denominator in this report. Upstream filtering or processing may remove samples; their results remain unavailable, without zero imputation.</p>')
    else:
        parts.append('<p class="muted">No specimen roster was supplied. Samples missing from the export cannot be enumerated.</p>')
    if summary["no_retained_counts"]:
        parts.append('<p class="notice">No retained counts are available. This result does not establish biological absence.</p>')
    parts.append('<p><a href="feature-evidence.tsv">Feature evidence TSV</a> · <a href="sample-evidence.tsv">Sample evidence TSV</a> · <a href="evidence.json">Complete JSON evidence</a></p></section>')
    parts.append("<section><h2>Feature evidence</h2>")
    if not evidence["features"]:
        parts.append("<p>No features remain in the supplied table and sequence file.</p>")
    else:
        if len(evidence["features"]) > limit:
            parts.append("<p>Showing the first {} features by identifier. The TSV and JSON contain every feature.</p>".format(limit))
        parts.append('<div class="scroll"><table><thead><tr><th>ASV</th><th>Retained bases</th><th>Counts</th><th>Assignment</th><th>Candidate species and fallback</th><th>External assessment</th><th>Reported species</th><th>Supporting evidence and limits</th></tr></thead><tbody>')
        for feature in evidence["features"][:limit]:
            parts.append("<tr>" + "".join("<td>{}</td>".format(escape(value)) for value in (
                feature["feature_id"], feature["sequence_length"], feature["total_count"], STATE_LABELS[feature["assignment_state"]])))
            parts.append("<td>{}".format(escape("; ".join(feature["candidate_species"]) or "No resolved candidate")))
            if feature["fallback_label"]:
                parts.append('<p class="muted">{}</p>'.format(escape(feature["fallback_label"])))
            parts.append("</td><td>{}</td><td>{}</td><td class=\"evidence\">".format(
                escape(VALIDATION_LABELS[feature["validation_status"]]), escape(feature["reported_species"] or "—")))
            if feature["promotion_blockers"]:
                parts.append("<ul>" + "".join("<li>{}</li>".format(escape(BLOCKER_LABELS[code])) for code in feature["promotion_blockers"]) + "</ul>")
            else:
                parts.append("<p>All declared requirements for reporting this marker assignment are met.</p>")
            parts.append("<details><summary>{} matching reference records</summary>".format(len(feature["matching_references"])))
            if feature["matching_references"]:
                parts.append("<ul>")
                for reference in feature["matching_references"]:
                    status = {"reviewed": "Reviewed", "unreviewed": "Not reviewed", "conflict": "Flagged label conflict"}[reference["record_status"]]
                    parts.append("<li><code>{}</code> — {}; {}".format(
                        escape(reference["reference_id"]), escape(reference["species"] or "Species label missing"), escape(status)))
                    if reference["reporting_group"]:
                        parts.append("<br>Display group: {}".format(escape(reference["reporting_group"])))
                    if reference["source_url"]:
                        parts.append("<br>Source: <code>{}</code>".format(escape(reference["source_url"])))
                    parts.append("</li>")
                parts.append("</ul>")
            else:
                parts.append("<p>No exact matching reference record.</p>")
            parts.append("<p>ASV sequence SHA-256: <code>{}</code></p></details>".format(escape(feature["sequence_sha256"])))
            if feature["validation_evidence"]:
                parts.append("<details><summary>Supplied external assessments</summary><ul>")
                for profile in feature["validation_evidence"]:
                    parts.append("<li><strong>{}</strong> — {}: {}<br>Scope: {}<br>Evidence: <code>{}</code></li>".format(
                        escape(profile["validation_id"]), escape(profile["species"]), escape(VALIDATION_LABELS[profile["status"]]),
                        escape(profile["scope"]), escape(profile["evidence_uri"])))
                parts.append("</ul></details>")
            parts.append("</td></tr>")
        parts.append("</tbody></table></div>")
    parts.append("</section><section><h2>Sample denominators</h2><p>Every retained input count contributes to its sample denominator, including unresolved and unmatched features. A specimen absent from the table has an unavailable denominator, distinct from an observed zero total.</p>")
    parts.append('<div class="scroll"><table><thead><tr><th>Sample</th><th>Total counts</th><th>Data state</th></tr></thead><tbody>')
    for sample in evidence["samples"]:
        state = {
            "retained_counts": "Retained counts available",
            "zero_total_in_export": "Observed zero total in exported table; no absence inference",
            "not_in_export": "Absent from exported table; result and denominator unavailable",
        }[sample["data_state"]]
        parts.append("<tr><td>{}</td><td>{}</td><td>{}</td></tr>".format(
            escape(sample["sample_id"]), sample["total_count"] if sample["total_count"] is not None else "—", escape(state)))
    parts.append("</tbody></table></div></section><section><h2>Interpretation</h2><ul>")
    parts.extend("<li>{}</li>".format(escape(note)) for note in evidence["notes"])
    parts.append("</ul></section></main></body></html>\n")
    return "".join(parts)


def write_outputs(evidence, output_dir):
    payloads = {
        "feature-evidence.tsv": _tsv(FEATURE_FIELDS, evidence["features"]),
        "sample-evidence.tsv": _tsv(SAMPLE_FIELDS, evidence["sample_evidence"]),
        "evidence.json": json.dumps(evidence, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False) + "\n",
        "index.html": render_html(evidence),
    }
    output = Path(output_dir)
    output.parent.mkdir(parents=True, exist_ok=True)
    # Complete validation/rendering before writing, then atomically replace each
    # finished artifact; publish index.html last.
    with tempfile.TemporaryDirectory(prefix=".species-evidence-", dir=str(output.parent)) as temporary:
        for name, payload in payloads.items():
            (Path(temporary) / name).write_text(payload, encoding="utf-8", newline="")
        output.mkdir(parents=True, exist_ok=True)
        for name in payloads:
            os.replace(str(Path(temporary) / name), str(output / name))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("sequences", "counts", "reference-fasta", "reference-taxonomy", "manifest", "output-dir"):
        parser.add_argument("--" + option, required=True, type=Path)
    parser.add_argument("--sample-metadata", type=Path, help="Existing RiboSnake metadata CSV with sample_name identifiers; missing exported samples remain unevaluated")
    args = parser.parse_args(argv)
    try:
        evidence = analyze(args.sequences, args.counts, args.reference_fasta, args.reference_taxonomy, args.manifest, sample_metadata=args.sample_metadata)
        write_outputs(evidence, args.output_dir)
    except (EvidenceError, OSError, UnicodeError) as error:
        print("species_evidence: error: {}".format(error), file=sys.stderr)
        return 2
    print("Species evidence: {} features, {} samples, {} reported-species features".format(
        evidence["summary"]["features"], evidence["summary"]["samples"], evidence["summary"]["reported_species_features"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
