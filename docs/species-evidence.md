# Species evidence from V3–V4 ASVs

RiboSnake can add a separate species-evidence report to a paired DADA2 run.
It compares each complete, primer-excluded V3–V4 sequence variant with every
identical sequence in a pinned reference snapshot. It preserves all compatible
species names and the original feature counts. The existing genus-level
tables and notebook keep their current meanings.

The initial reference panel is a **bounded public-reference pilot**. It ships
without any validated species profiles. A unique match is shown as a
reference-supported candidate; it is not automatically presented as a
validated pathogen identification.

## Enable the optional path

Prepare the normal run configuration and biological sample metadata first.
Use a new run identifier when switching an existing analysis to this method:
the optional path deliberately changes DADA2 input preprocessing.

```bash
snakemake --snakefile workflow/Snakefile \
  --configfile config/my-run.yaml config/species-evidence-v3v4.yaml \
  --cores 16 --software-deployment-method conda species_evidence
```

`config/my-run.yaml` is your actual run configuration, including its input
paths and run identifier. Choose a core allocation that satisfies that
configuration. The species overlay selects paired DADA2, the 341F/805R primer
pair, zero additional left trimming, and the included pilot reference files.
Review read quality and paired-read overlap before choosing truncation lengths;
the overlay does not establish that the general example's lengths suit a run.

When enabled for a normal full workflow run, the same evidence files are also
included in its report and archive. When disabled, the existing processing
path is unchanged. The feature remains owned by RiboSnake; it introduces no
RCC-specific workflow identity or service.

### Supported sequence path

1. Import the original paired reads using the existing workflow.
2. Remove an anchored 341F primer from the forward mate and an anchored 805R
   primer from the reverse mate. Discard a pair if either primer is absent.
3. Denoise and merge with DADA2, with no additional left trimming. Retain the
   native trimming and denoising logs and QIIME provenance.
4. Apply the existing abundance filter and export the corresponding ASV
   sequences and original feature counts.
5. Match complete forward-orientation ASV strings to complete reference
   inserts and produce the evidence report.

This overlay expects primer-bearing input reads. Previously primer-trimmed
FASTQs need a separately verified input path; applying the anchored trimming
step again would discard them. Inspect the trimming and denoising retention
statistics before interpreting any downstream count table.

The scientific environment already pins QIIME/q2-cutadapt 2022.11.1 and
Cutadapt 4.2. The new trim command supplies both front adapters and
`discard-untrimmed`; the plugin passes these to Cutadapt without overriding
its paired filtering default. Cutadapt 4.2 therefore discards the pair if
either mate lacks its adapter. Anchored adapters and disabled primer indels
make the retained boundary explicit. This is a declared method change, not a
claim of equivalence to the original untrimmed DADA2 path.

The initially supported assay is:

| Field | Value |
| --- | --- |
| Assay identifier | `16S-V3V4-341F-805R` |
| Forward primer | `CCTACGGGNGGCWGCAG` |
| Reverse primer | `GACTACHVGGGTATCTAATCC` |
| Query region | Complete merged insert, excluding both primers |
| Orientation | Forward |
| Feature method | Unclustered DADA2 ASVs |

Single-end and clustered vsearch/reduced modes cannot enable this path. An
OTU representative's exact match cannot establish the identities of every
sequence and count incorporated into that cluster. A genus-collapsed table
cannot recover the lost distinction. Other assays need their own verified
preprocessing and matching reference region; changing the assay name alone
does not supply that evidence.

## Read the result

Outputs are under `results/<run>/visual/report/species-evidence/`:

| File | Purpose |
| --- | --- |
| `index.html` | Portable human-readable evidence review |
| `feature-evidence.tsv` | One decision per ASV with its matching references and candidate species |
| `sample-evidence.tsv` | Nonzero sample/ASV counts, assignment state, and the complete sample denominator |
| `evidence.json` | Structured decisions, sample totals and missing-export states, reference and input hashes, validation provenance |

Assignment and validation are separate fields:

| Assignment state | Meaning |
| --- | --- |
| `unique_reference_candidate` | All named exact matches point to one species in this snapshot |
| `ambiguous_species_set` | Two or more species share the complete observed sequence |
| `reference_label_conflict` | At least one exact matching reference has a recorded unresolved label conflict |
| `incomplete_reference_annotation` | An exact matching reference lacks a usable species label |
| `no_exact_match` | No identical complete sequence was found in the eligible reference collection |
| `ineligible_sequence` | The sequence does not meet the declared region/sequence requirements |

The candidate names remain visible, including in unresolved results. A common
genus can be shown as a fallback without inventing a named species complex.
Separate reporting groups do not merge the original biological candidate set.

`reported_species` is filled only for a unique candidate with reviewed
matching reference records, a reference collection whose coverage has been
reviewed, and an applicable independently documented validation profile.
Otherwise the reference candidate and its limitations remain the result.
The program records an imported validation assessment; it cannot establish
its scientific truth merely by reading a manifest.

An unclassified result is not proof that the organism is absent. In
particular, no exact match can reflect reference incompleteness, a different
retained region, or a genuine sequence variant. A count of zero in an
evaluated sample and a technically missing sample are different observations.

### Count semantics

Each ASV count is retained once. A shared *E. faecium/E. lactis* feature with
30 reads remains one shared feature with 30 reads; it does not become 30 reads
for each species. Reference duplication, ordering, and majority voting cannot
eliminate a compatible minority species.

Sample fractions use all counts in the supplied, post-abundance-filtered
feature table, including unresolved features and features without a reference
match. They are not renormalized over named pathogens. Zero-total samples
present in that export remain explicit and do not receive a defined relative
abundance. The workflow also supplies its existing sample metadata: a specimen
listed there but absent from the exported table is shown as `not_in_export`
with a null count, rather than silently disappearing or becoming a biological
zero. Upstream filtering can drop empty samples; the report records the
absence without inventing its cause. Samples in the count table must be
present in the declared metadata. These are amplicon read counts, not cell
concentrations, viability, strain, serogroup, virulence, or resistance measurements.

## Reference bundle and validation scope

The included bundle lives in
`resources/species/v3v4-pathogen-pilot-20261214/`. It preserves the public
reference study's target and competitor sequences, accession versions,
original species labels, extraction provenance, exclusions and known label
conflicts. Its README describes the source snapshot and offline rebuild.

The manifest binds the assay and full reference inputs to SHA-256 digests.
The resolver rejects a digest mismatch, missing or extra taxonomy identifiers,
duplicate identifiers, malformed counts, and mismatched ASV/count identifiers.
It uses exact full-string equality, not a 97% similarity threshold, a top hit,
a substring match, or the number of records supporting a name.

The reference taxonomy has these columns:

| Column | Meaning |
| --- | --- |
| `reference_id` | Accession/version or another stable identifier matching FASTA |
| `species` | Original species binomial; empty when unresolved |
| `source_url` | Source record for review |
| `record_status` | `reviewed`, `unreviewed`, or `conflict` |
| `reporting_group` | Optional display grouping; never suppresses a species candidate |

A source database's reviewed annotation is reference curation. It is not
independent validation of a diagnostic method or a project ASV. The bundled
coverage status is `bounded_panel`, and its `validations` list is empty.

An externally assessed validation entry must identify its sequence SHA-256,
original species, assay identifier, both reference input digests,
`validation_id`, evidence location, intended scope, and `validated` or `failed`
status. Copying an old profile into a changed reference snapshot fails its
digest binding. A failed applicable assessment blocks promotion even if a
validated assessment is also present. Conflicted, incomplete, or shared
matches cannot become unique species results through a validation annotation.

These are scientific evidence fields within the existing workflow, not an
additional deployment approval process. No validator profiles are manufactured
from the fact that a reference sequence matches itself.

### What the original five-pathogen study supports

| Target | Interpretation for the first pilot |
| --- | --- |
| *Legionella pneumophila* | Strong first validation candidate: the studied panel separated its clean V3–V4 haplotypes from the included neighbors. Finite panel coverage still limits the claim. |
| *Acinetobacter baumannii* | Promising curated haplotypes, with an expanded public-record label conflict that remains visible. Assess each observed sequence. |
| *Klebsiella pneumoniae* | Some V3–V4 sequences are shared with close relatives, including type-labelled records. Shared sequences remain a candidate set. |
| *Pseudomonas aeruginosa* | Preserve the original *aeruginosa/paraeruginosa* distinction. A combined medical reporting name must not be mistaken for molecular separation. |
| *Enterococcus faecium* | Shared haplotypes include *E. lactis* and other close relatives. A species label needs stronger, sequence-specific support. |

The original study compared reference records and haplotypes, not independent
clinical isolates. Its simulations were not held-out empirical validation.
The initial bundle is useful for reproducibility and candidate review; it is
not a comprehensive production background database or a species-wide allowlist.

## Validate using the paired metagenomes

Every metagenome has a corresponding 16S sample according to the project
owner. That provides a practical validation route, once the authoritative
specimen manifest and original feature artifacts are available to the run.

1. Join assays using authoritative specimen and assay identifiers. Record
   whether material is the same extract, a split aliquot, or a related
   collection. Do not join by similar sample names or processing dates.
2. Freeze the 16S method, reference snapshot, and intended claim before
   evaluation. If pairs inform reference construction or thresholds, reserve
   independent test specimens first; keep related specimens, strains and
   technical replicates together.
3. Establish shotgun species support using informative non-16S genomic or
   multiple-marker evidence and the relevant competing species. Preserve
   `supported`, `not detected at an evaluated limit`, and `indeterminate` as
   distinct comparator outcomes. Missing MAGs or failed assembly are not
   automatically negatives.
4. Compare strict unique-species agreement separately from compatibility with
   an ambiguous 16S candidate set. Report eligible and unevaluable specimens,
   discordances, and denominators. Do not infer sample accuracy from the
   fraction of reference haplotypes that appear unique.
5. Review available blanks, known-composition material, close-relative
   challenges and sample matrices before choosing reporting thresholds.
   Record the resulting scope and evidence in applicable validation profiles.

If shotgun supports *E. lactis* and the 16S feature is shared with
*E. faecium*, the combined interpretation is **shotgun-supported E. lactis;
16S compatible but unresolved**. It is not a successful independent 16S
species identification. If both candidate species occur in a specimen, their
shared ASV counts cannot be divided between them from co-occurrence alone.

## Software verification and biological acceptance

The standard `.tests` suite covers decision invariants, count conservation,
input/reference integrity, native enabled and disabled workflow graphs,
primer-trimming argument bindings, and report/archive integration. The pilot
bundle also supplies actual public-reference collision examples. Synthetic
counts used in tests are labelled as such.

Native Snakemake tests with a limited QIIME mock verify runner behavior only.
They do not establish that the pinned QIIME environment has solved, processed
real reads, or produced an accepted species result. Before activating this
method for routine use, run the real scientific environment on representative
paired reads, inspect primer retention/denoising/merge statistics and exported
features, review the species evidence, and exercise an interrupted-run resume.
The paired-cohort assessment above remains a separate biological measurement.

## Primary method references

- [DADA2 species assignment](https://benjjneb.github.io/dada2/assign.html):
  exact matching and preservation of multiple compatible species.
- [DADA2 tutorial](https://benjjneb.github.io/dada2/tutorial.html): primer
  removal, read-quality review and sufficient paired overlap.
- [Cutadapt 4.2 paired filtering](https://cutadapt.readthedocs.io/en/v4.2/guide.html#filtering-paired-end-reads).
- [Pinned q2-cutadapt implementation](https://github.com/qiime2/q2-cutadapt/blob/2022.11.1/q2_cutadapt/_trim.py).
- [Johnson et al., 2019](https://www.nature.com/articles/s41467-019-13036-1):
  resolution differences between partial and full-length 16S sequences.
- [Choi et al., 2024](https://link.springer.com/article/10.1186/s12864-023-09945-7):
  genome and 16S distinctions for *E. faecium* and *E. lactis*.

