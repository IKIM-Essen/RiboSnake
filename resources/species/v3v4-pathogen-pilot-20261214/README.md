# Bounded public V3V4 reference pilot — 2026-12-14

This is a finite **public NCBI reference panel**, assembled to exercise the optional
RiboSnake species-evidence layer. It is not a complete clinical database and has
**no empirical species-call validation**. The manifest deliberately declares
`coverage.status: bounded_panel` and `validations: []`. Neither successful build
checks nor an exact reference match changes those declarations.

## Contents and scope

The archived analysis supplied 1,050 short 16S marker
records. The bundle retains all 952 eligible full
V3V4 inserts, comprising 501 distinct
sequences and 466 original binomial labels.
All accessions and version suffixes are preserved, including identical sequences;
different accessions are not assumed to be independent strains or genomes.

| Original target label | Source records | Eligible V3V4 records |
| --- | ---: | ---: |
| Acinetobacter baumannii | 56 | 51 |
| Klebsiella pneumoniae | 66 | 58 |
| Pseudomonas aeruginosa | 53 | 52 |
| Enterococcus faecium | 56 | 55 |
| Legionella pneumophila | 55 | 44 |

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
| Forward primer | `CCTACGGGNGGCWGCAG` |
| Reverse primer | `GACTACHVGGGTATCTAATCC` |
| Sequence region | `primer-excluded-merged` |
| Sequence orientation | Forward from the 341F site |
| Accepted complete insert length | 400–470 nt |
| Observed retained insert length | 420–460 nt |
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

There are 98 sequence/extraction exclusions:
84 ambiguous inserts
and 14 records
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
0 such eligible unnamed records.

Record status is conservative about its meaning:

- `reviewed` (671 records): the archived NCBI comment
  explicitly contains `REVIEWED REFSEQ:`. This records source curation only;
  it does not establish organism truth or assay validation.
- `unreviewed` (279 records): no such explicit review
  annotation. These records remain full competitors.
- `conflict` (2 records): the source review flagged an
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
python workflow/scripts/build_species_pilot.py \
  --source-bundle resources/species/v3v4-pathogen-pilot-20261214 \
  --output-dir /tmp/ribosnake-species-pilot-rebuilt
diff -r resources/species/v3v4-pathogen-pilot-20261214 /tmp/ribosnake-species-pilot-rebuilt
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
