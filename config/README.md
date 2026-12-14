# Run configuration

`config/config.yaml` supplies the existing scientific defaults. Pass an additional YAML file with `--configfile` to override them; `--config` overrides both. The JSON Schema in `workflow/schemas/config.schema.yaml` checks types, required keys, mode names and numeric bounds before a job can start. It does not establish that a scientifically valid choice is appropriate for your samples.

Choose `Modus: DADA2`, `vsearch` or `reduced`. Single-end inputs are currently supported only for DADA2 with `bowtie: false`; other single-end combinations stop with an explanation because the legacy graphs require further scientific review. Paired inputs retain all three modes. Enable exactly one of `database.Silva`, `database.Greengenes` and `database.NCBI`.

## File roles and paths

`metadata` is a comma-separated source table. It must contain `sample_name` and `run_date`. Every biological sample must have a unique, nonempty ID and the same run date. A run date may contain letters, numbers, dots, underscores and hyphens, beginning with a letter or number; spaces, directory separators and `..` are rejected. An ISO date such as `2026-12-14` is suitable.

The optional `#q2:types` row describes metadata columns as `numeric` or `categorical`. This row is not a sample. Metadata-driven outputs use those annotations. Select actual column names under `metadata-parameters` and `ancom`; remove unsuitable columns with `remove-columns`.

`sample-sheet` is the tab-separated QIIME table, beginning with a `sample-ID` column. `sample-info` is the comma-separated read inventory, containing `sample-ID`, `run_date`, `path1`, and `path2` for paired data. All three tables must describe the same samples. Paths are relative to the working directory, not to the location of the table.

The default sample-table paths are beside `pepfile`. The existing default is:

```yaml
pepfile: config/pep/config.yaml
metadata: config/pep/metadata.txt
# These optional entries make the default paths explicit:
sample-sheet: config/pep/sample.tsv
sample-info: config/pep/sample_info.txt
```

For an existing input directory, write the inventory directly. All declared FASTQs must share one directory for the CASAVA import, and that directory must not contain undeclared FASTQs. Each sample has one `L001` file for each expected direction. The filenames are `<sample-ID>_<sample-number>_L001_R1_001.fastq.gz` and, for paired data, the corresponding `R2` file. Multi-lane consolidation is not performed implicitly.

## Optional preparation

`data_prep` copies selected reads from `input` to `<data>/<run_date>` and writes both tables. Use an analysis-specific destination on the correct filesystem. Preparation validates the full selected read set before copying. Repeating preparation verifies existing files by size and SHA-256 content and reuses matching copies. This explicit verification reads those files; normal analysis resume does not rerun preparation. A differing existing file is retained and causes an actionable failure; preparation does not silently replace another run's data.

```bash
snakemake --profile profiles/local --cores 1 \
  --configfile config/my-run.yaml \
  --config include-data-prep=true -- data_prep
```

Set `include-data-prep: false` for the following analysis invocation. Bootstrap does not require the two output sample tables to exist yet. Metadata export preserves the historical convention of replacing empty or pandas-recognized missing optional cells with `0`; review missingness before scientific interpretation. Sample identifiers and run names are preserved literally, including a sample ID such as `NA`. The sample sheet must match the source metadata's exported values and type row; editing raw metadata alone triggers a clear request to refresh the sheet.

## CPU settings

`threads`, `sequence_joining.threads` and `diversity.beta.diversity-n-jobs` retain their existing defaults and are now reflected in scheduler reservations. Some legacy commands have explicit fixed worker counts; those reservations also account for the tool's main thread where required. `--cores` must cover the largest requested local job. An undersized allocation fails instead of silently reducing an explicitly recorded setting.

The phylogeny pipeline previously requested `auto` and could use the whole host. It now uses the explicit `threads` setting. This is a resource-policy correction and must be considered when comparing execution characteristics.

## References and presets

Presets contain scientific choices, not general guarantees for a sample type. Check read lengths, primers, metadata columns and filtering thresholds against the actual experiment. The default relative-abundance threshold is `0.000001`, inherited from current main; older RiboSnake releases used different defaults. Record the exact source revision and effective configuration when comparing results.

Database URLs and some legacy tool requirements are not content locks. Preserve the resolved environment and database hashes for an accepted run. See [migration and validation](../docs/snakemake-9-migration.md) before treating a new runner as a production-qualified analysis.

## Optional notebook graphics

`notebook-report: true` adds the complete notebook review to native reports and result archives. It defaults to `false`; the explicit `notebook_review` target remains available in either case. `notebook-top-taxa` defaults to 12 and accepts integers from 1 through 30. `notebook-context` is an optional visible study or demonstration label, limited to 160 characters.

These are display settings. Other taxa retain their full contribution in an explicit Other group; source tables and scientific parameters are unchanged. The review reads existing level-6 tables from before the separate mitochondria/chloroplast exclusion and labels sequence counts accordingly. See [notebook graphics](../docs/notebook-review.md) for output files, denominators and validation scope.

## Optional species evidence for 341F/805R

`species-evidence.enabled` defaults to `false`. The explicit overlay
[`species-evidence-v3v4.yaml`](species-evidence-v3v4.yaml) enables evidence from
complete merged V3–V4 ASVs and points to the bundled, bounded reference panel.
Use a new run identifier and output directory for this scientific preprocessing
change. With your project inputs configured, an explicit evidence run is:

```bash
snakemake --profile profiles/local --cores 16 \
  --configfile config/my-run.yaml config/species-evidence-v3v4.yaml \
  -- species_evidence
```

Enabling this feature requires paired-end `DADA2`, the exact configured
341F/805R primer strings, and `dada2-paired.trim-left-f: 0` plus
`trim-left-r: 0`. Its separate Cutadapt rule removes both anchored primers before
DADA2, allows substitutions at error rate 0.1, forbids indels, and discards a pair
when either mate lacks its primer. Choose DADA2 truncation lengths from the
actual quality profiles and retain enough overlap for the full merged insert.
Existing read-quality, abundance-filtering, and minimum-overlap settings remain
explicit inputs to the analysis.

The three reference settings are `reference-fasta`, `reference-taxonomy`, and
`manifest`, all inside `species-evidence`. Paths are relative to the run's working
directory. They are declared workflow inputs; the resolver checks their content
hashes, assay declaration, and allowed sequence lengths. It compares every exact
reference match to the observed full amplicon. The supplied panel has bounded
coverage and no assay validation, so it can produce reference candidates and
unresolved groups without authorizing a species-level report.

The configured metadata file supplies the expected sample identifiers. A sample
omitted by upstream filtering is reported as absent from the export with an
unknown count; it is not assigned a zero or treated as a negative result. The
evidence records identifiers and the metadata file's hash, without copying its
other fields into the new report.

The evidence directory is `results/<run_date>/visual/report/species-evidence/`,
with `index.html`, `feature-evidence.tsv`, `sample-evidence.tsv`, and
`evidence.json`. When enabled, normal reports and archives include the directory.
The effective configuration and archived execution logs record the producing run.
The ordinary taxonomy tables and notebook remain at their existing level-6
definition. See [species evidence](../docs/species-evidence.md) for the reference
contract, interpretation, and scientific validation limits.
