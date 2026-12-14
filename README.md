# RiboSnake

A Snakemake workflow for 16S rRNA analysis with QIIME 2. RiboSnake assembles its existing trimming, denoising or clustering, taxonomy, diversity and reporting steps into a resumable analysis.

[![Tests](https://github.com/IKIM-Essen/RiboSnake/actions/workflows/main.yaml/badge.svg)](https://github.com/IKIM-Essen/RiboSnake/actions/workflows/main.yaml)
[![Snakemake](https://img.shields.io/badge/Snakemake-9.27.2-brightgreen)](https://snakemake.readthedocs.io/en/v9.27.2/)

**Runner: Snakemake 9.27.2, Python 3.12.** The QIIME 2 environment and scientific defaults are retained from the existing workflow. Runner tests, a working DAG and successful mock commands do not establish biological correctness or qualify this revision for production RCC use. See [migration and validation](docs/snakemake-9-migration.md) for the exact scope and remaining acceptance work.

## Choose an analysis

| Input | `Modus` | Current support |
| --- | --- | --- |
| Paired reads | `DADA2` | ASV analysis; existing DADA2 parameters |
| Paired reads | `vsearch` | OTU analysis; existing vsearch parameters |
| Paired reads | `reduced` | Existing reduced vsearch analysis and report |
| Single reads | `DADA2` | Existing single-end DADA2 path; `bowtie: false` |
| Single reads | `vsearch` or `reduced` | Refused: these legacy graphs and reports require paired joining |
| Single reads | Any mode with `bowtie: true` | Refused: the legacy SAM filter does not reliably select unmapped reads |

By default, DADA2 consumes the imported reads directly, and the cutadapt stage belongs to the vsearch/reduced paths. The optional [V3–V4 species-evidence path](docs/species-evidence.md) explicitly adds anchored primer removal before paired DADA2; enabling it is a separate scientific method choice.

## Start a run

Run these commands from a checkout reserved for one analysis. Keep the checkout at a recorded commit. The files under `config/` are templates: choose the parameters and metadata columns appropriate to your experiment before starting.

### 1. Install the runner

With an existing Conda installation:

```bash
conda env create --name ribosnake-runner --file workflow/envs/snakemake.yaml
conda activate ribosnake-runner
snakemake --version
```

The runner is separate from the rule environments. Snakemake creates those environments when `--software-deployment-method conda` is used. Use a persistent environment cache on systems where the same approved environments are reused. The legacy QIIME environment still needs a resolved, recorded dependency set; the new runner pin is not a complete scientific environment lock.

### 2. Configure inputs and scientific parameters

Use `--configfile config/my-run.yaml` to select a configuration. Snakemake merges it with the workflow defaults; command-line `--config` values take precedence. Check the effective configuration in the resulting report.

The three input tables serve distinct purposes:

| File | Format | Purpose |
| --- | --- | --- |
| `metadata` | Comma-separated | Experimental sample metadata, including `sample_name` and one `run_date` |
| `sample-sheet` | Tab-separated | QIIME metadata, with `sample-ID` as its first column |
| `sample-info` | Comma-separated | Read inventory: `sample-ID`, `run_date`, `path1`, and `path2` for paired reads |

`sample-sheet` and `sample-info` are optional configuration keys. Their defaults are `sample.tsv` and `sample_info.txt` beside the configured `pepfile`; existing `config/pep/` layouts continue to work. All paths are relative to the run's working directory unless absolute. The optional `#q2:types` row is retained as metadata and is not treated as a sample.

The existing CASAVA import expects one lane and one read file per sample and direction:

```text
sampleA_S1_L001_R1_001.fastq.gz
sampleA_S1_L001_R2_001.fastq.gz
```

Use a directory containing exactly the declared FASTQs. Additional undeclared reads, duplicate names, missing paths, mismatched sample IDs and unsafe run names fail before analysis tools start. See [configuration details](config/README.md).

### 3. Prepare the input tables, if needed

If you already have complete tables and staged reads, proceed to the dry run. Otherwise set `input` to the incoming FASTQ directory and `data` to a suitable run staging directory, then run:

```bash
snakemake --profile profiles/local --cores 1 \
  --configfile config/my-run.yaml \
  --config include-data-prep=true -- data_prep
```

Preparation copies the selected reads once, retains matching staged files on repeat execution, and writes both sample tables. It refuses to overwrite a differing staged read or mix another sample set into the staging directory. Set `include-data-prep: false` for analysis; this is a deliberate two-invocation preparation and analysis sequence, not a dynamic checkpoint.

On RCC, use its existing project and data-staging path. A path on a shared filesystem does not become node-local merely because it is called `data` or `scratch`.

### 4. Inspect the complete plan

The default target now explicitly requests the final result archive and log archive.

```bash
snakemake --profile profiles/local --cores 16 \
  --configfile config/my-run.yaml --dry-run
```

Allocate enough CPUs for the explicit settings in the configuration. The default global tool setting is 15 threads; the example therefore supplies 16 cores. The workflow rejects an allocation smaller than an explicit tool setting instead of silently changing that setting. `--cores` must fit the allocation actually available to this process.

Inspect primer sequences, truncation lengths, filtering thresholds, selected metadata columns and database choice. Choosing a kit preset does not validate those settings for a new assay.

### 5. Execute and resume

```bash
snakemake --profile profiles/local --cores 16 \
  --configfile config/my-run.yaml
```

Run the same command after an interruption. Keep `.snakemake`, the input tables, source checkout and referenced read files together. Do not clean logs or intermediate files during a resumable run. FASTQs consumed by import, quality control and host filtering are declared inputs, so Snakemake can detect input changes and plan affected work again.

For Slurm, install the site's approved executor plugin and use its existing profile:

```bash
snakemake --profile /path/to/approved/site-profile \
  --configfile config/my-run.yaml \
  --software-deployment-method conda --jobs 20 --dry-run
```

Replace the profile path and job limit with the site's settings. Remove `--dry-run` only after inspecting that plan. RCC remains responsible for authenticated project access, allocation, staging and workflow qualification. RiboSnake does not introduce another submission service or cluster-policy registry.

## Results

The main deliverables are `results/<run_date>/<run_date>.tar.gz` and `logs/<run_date>_logs.tar.gz`. The result archive contains the existing `16S-report` layout, including `report.zip`, QIIME artifacts and supporting tables. The configured `output` destination retains the existing publication-copy behavior.

The native Snakemake report uses a snapshot of the effective configuration, including CLI overrides. Its displayed parameter table and downloadable `config.effective.yaml` are produced from that same snapshot and included in the archive. The parameter page is standalone HTML and does not fetch external scripts or styles. Archives read their declared result files directly, avoiding a second uncompressed staging copy. Full logs remain in the working directory after archiving. Treat QIIME visualizations and sample metadata according to the project's data classification when sharing a report.

### Optional notebook graphics

Set `notebook-report: true` to include an interactive sequence-count review in the normal report and archive. It shows counts per sample, taxonomic composition and representation across samples using existing exported tables. The bundle includes standalone HTML, a successfully executed Jupyter notebook, SVG/PNG figures, full summary tables and input hashes. Sequence counts are not absolute bacterial abundance; the review labels its exact workflow stage and preserves the original sample denominators.

You can also request only the review, even with automatic inclusion disabled:

```bash
snakemake --profile profiles/local --cores 16 \
  --configfile config/my-run.yaml -- notebook_review
```

With existing exported inputs, this schedules only the review. Open `results/<run_date>/visual/report/notebook-review/review.html` first; keep the whole directory when exploring a notebook copy in JupyterLab. See [notebook graphics](docs/notebook-review.md) for display settings, bounded sample views, provenance, execution and validation scope.

### Optional pathogen species evidence

For paired 341F/805R reads, the [species-evidence overlay](config/species-evidence-v3v4.yaml) adds an ASV-level report with all exact reference matches, competing species, original counts and separate validation status. The report distinguishes exported zero counts from expected specimens absent from the export. It is included in the normal report and archive when enabled.

The reproducible public-reference pilot retains 952 complete V3–V4 inserts and their original species labels, including known conflicts. It supplies reference-supported candidates and has no pre-approved species calls. Shared sequences remain unresolved; a species reporting profile must be independently assessed for the exact sequence, assay and reference snapshot. See [species evidence](docs/species-evidence.md) for activation, the paired-metagenome validation plan and output interpretation.

## I/O and reproducibility

Prefer preparing selected data once on appropriate local storage and reusing completed outputs. Keep reusable, versioned reference databases and approved environments in the site's established cache. Never use `--shared-fs-usage none` as an isolated speed switch: filesystem staging needs a matching storage plugin and an execution profile that describes which data and software are shared.

The [official filesystem plugin](https://snakemake.github.io/snakemake-plugin-catalog/plugins/storage/fs.html) and [Slurm executor](https://snakemake.github.io/snakemake-plugin-catalog/plugins/executor/slurm.html) provide that integration. RCC should qualify them against its current staging contract before enabling them for this workflow. The input helper also reads small project metadata on the controller; a generic storage-provider switch alone is not proof of disconnected worker support.

Record the workflow commit, effective configuration, input inventory, resolved tool environments and hashes of database artifacts with every accepted run. Some legacy environment requirements and database URLs are mutable. A complete scientific repeatability claim requires freezing those resolved dependencies and comparing real outputs, as described in the migration document.

## Tests and development

The bounded runner tests require Python 3.12 and no QIIME installation:

```bash
python -m pip install -r .tests/requirements.txt
python -m unittest discover -s .tests -p 'test_*.py' -v
```

They execute native Snakemake with synthetic input fixtures, inspect the supported DAGs, run metadata preparation and validation, capture selected QIIME command arguments, check input-change/resume behavior, and exercise report generation. Notebook tests additionally use hand-authored exported tables and a real Jupyter kernel by default. The mock executable deliberately does not produce real QIIME artifacts; notebook-only tests do not supply a scientific mock command. CI does not download multi-gigabyte references for these tests.

Full scientific acceptance is a separate real-tool comparison using the same recorded inputs, environment builds and references on the old and new revisions. Do not award an RCC qualification star from this runner test suite alone.

## Containers and updates

The checked-in generated container recipe predates this runner migration. Regenerate and build it with the recorded environment closure before using it with this revision; it is not an accepted Snakemake 9 image. Conda is the documented execution route for this migration.

For an update, obtain the new source into a separate checkout, inspect the migration notes, and test it against a representative run. Retain the previous commit and its resolved environments for comparison and rollback. Avoid merging new source into an active analysis directory.

## Attribution

Original workflow author: Ann-Kathrin Dörr (@AKBrueggemann), with repository contributors. Cite [IKIM-Essen/RiboSnake](https://github.com/IKIM-Essen/RiboSnake) and the actual workflow revision used, along with QIIME 2 and the scientific methods used in your analysis. License: [MIT](LICENSE).
