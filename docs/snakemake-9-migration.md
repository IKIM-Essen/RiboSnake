# Snakemake 9 migration and validation

Date: 2026-12-14. Scientific source baseline: `IKIM-Essen/RiboSnake` main commit `5bc4917972554dbde484a36c502f016d46a58075` (2026-07-30).

## Decision and scope

Use the released Snakemake **9.27.2** controller and report runtime with **Python 3.12**. The previous workflow admitted Snakemake 6.10, documented 7.32/8.0 and installed an unversioned runner. One explicit runner contract removes that ambiguity. The environment also pins the directly used pandas, peppy and eido versions.

This change preserves the current main branch's QIIME environment definitions, reference-selection settings, primer sequences, denoising/clustering choices and filtering defaults. It does not update QIIME 2, databases, biological algorithms or RCC qualification evidence. The checked-in QIIME environment uses the 2022.11 release family and Python 3.8.15. The controller's Python 3.12 environment is separate.

Do not use the older `v0.11.0` tag as the scientific control for this migration. Current main already differs from that tag: the default relative-abundance threshold is `0.000001` rather than `0.001`, the default selected metadata columns changed, and Songbird/Qurro rules were removed. The version file alone does not identify an equivalent scientific configuration.

## What changes

| Area | Previous behavior | New contract |
| --- | --- | --- |
| Runner | Conflicting minimum, README and unpinned environment | Snakemake 9.27.2 and Python 3.12 runner/report environment |
| Default target | Target selection was left implicit across included rule files | `all` explicitly selects final results and archived logs |
| Configuration | Invalid modes/types or malformed input tables failed late | JSON Schema plus metadata/manifest checks run while building the plan |
| Input paths | Several rules hardcoded `config/pep` or `data/<date>` | Sample-table overrides and explicit FASTQ dependencies are used consistently |
| Preparation | Existing reads could disappear from rebuilt inventory; names were matched by substring | Complete sample inventory, exact filename matching and reusable staged reads |
| Resources | Several tools requested CPUs that their rules did not reserve | Explicit tool settings have matching reservations; undersized allocations fail |
| Phylogeny and Bowtie CPUs | Phylogeny `auto` could use the whole host; Bowtie emitted duplicate CPU flags | Existing global `threads` value is explicit and recorded, with one Bowtie CPU flag |
| Report | Child Snakemake could reparse default configuration and a report could race parameter export | Native report uses the effective configuration snapshot and depends on its standalone parameter page and machine-readable YAML |
| Result archive | Selected results were copied into an uncompressed staging tree before compression; original logs were deleted | GNU tar reads declared results directly with the existing archive layout, and logs remain available for resume |
| Removed upstream steps | DADA2/vsearch report inputs still required Qurro output with no producer | Stale report/archive references are removed; existing Gneiss analysis remains |
| Metadata validation | A named-input list could resolve both paths to its first element; NaN blanks were missed | Named paths take precedence; blanks and duplicates are detected without coercing literal IDs such as `NA` |
| Reference decompression | Metadata sentinel could become a second gzip operand | Only the named reference archive is decompressed |
| Legacy unsupported paths | Single-end branches could run paired-only work or retain host-mapped reads | Those combinations fail before tools run, with an explicit reason |
| CI | DAG-only jobs fetched large references/tutorial downloads | Bounded native runner, preparation, command, report and resume regressions |

The single-end support boundary is deliberate. Paired DADA2, vsearch and reduced modes, plus single-end DADA2 with Bowtie disabled, are the acceptance matrix for this migration. Single-end vsearch/reduced reports currently depend on paired joining. The legacy single-end Bowtie filter excludes secondary alignments without requiring the unmapped flag. This migration blocks those paths; it does not claim to have repaired or scientifically validated them.

## How to migrate an existing project

1. Retain the current checkout, its effective settings, input inventory, resolved environments and reference files. Finish or stop an active run before moving it to another workflow revision.
2. Create a separate checkout and runner environment. Use the same experimental configuration and inputs when comparing old and new behavior.
3. Check sample-table paths. Existing `config/pep` paths remain defaults. Optional `sample-sheet` and `sample-info` overrides let the input tables stay with a project.
4. If preparation is required, run `data_prep` with `include-data-prep=true`, then start analysis with it disabled. Preparation is not a dynamic checkpoint in a running analysis DAG.
5. Inspect a full dry run with sufficient allocated CPUs. Resolve explicit input/mode errors instead of suppressing validation or reducing the scheduler reservation below a tool's requested setting.
6. Execute the representative acceptance dataset using the same resolved scientific environments and references as the comparison run. Inspect scientific outputs before adopting the new revision.
7. On RCC, attach the new source commit and run evidence to the existing workflow qualification process. Keep the older candidate's commit and stars separate. A runner upgrade does not transfer scientific qualification automatically.

## Tests: what they establish

The checked-in tests run through the native Snakemake command, using an isolated temporary working directory. They cover supported graph construction, invalid configurations and manifests, real preparation and metadata-validation scripts, command argument preservation for selected QIIME steps, insufficient CPU allocation, resume and input-change invalidation, and native report generation from the effective configuration.

Selected analysis steps use `.tests/mock_qiime.py`. This records arguments and makes explicitly synthetic outputs. It demonstrates orchestration and dependencies; it does not produce QIIME artifacts or measure biological agreement. The native report fixture renders actual HTML/ZIP results but contains synthetic test data. The production exporter and four archive branches are executed with fixture payloads to check the retained directory layout, configuration overrides, exported-copy integrity, log retention and unchanged-run reuse.

Run the suite with:

```bash
python -m pip install -r .tests/requirements.txt
python -m unittest discover -s .tests -p 'test_*.py' -v
```

A different local executable can be selected with `RIBOSNAKE_SNAKEMAKE`. Tests do not silently skip when the runner is missing. The CI runner uses the same pinned dependency file.

### Local execution record

On 2026-12-14, the complete suite passed **20 of 20 test methods in 109.575 seconds**, with zero failures, errors or skips, against the final formatted source. Native Snakemake 9.27.2 was installed in an isolated Python 3.12 environment. The command was:

```bash
RIBOSNAKE_SNAKEMAKE=/path/to/ribosnake-runtime/bin/snakemake \
  /path/to/ribosnake-runtime/bin/python \
  -m unittest discover -s .tests -p 'test_*.py' -v
```

The suite includes **seven supported full DAG variants** (three paired modes with and without Bowtie, plus single-end DADA2), the three refused single-end combinations, preparation and stale-input regressions, real gzip, selected mock command semantics, restart/invalidation, native reports and four production archive branches. These subcases are included in the 20 methods, not added to the test count.

Native `python .tests/lint_workflow.py` also passed **all three modes**, with no suppressed lint failures. Separately, an independent review exercised **ten native resource-allocation dry-run outcomes**, checking explicit and fixed tool counts, underallocation and CLI thread overrides. Those probes are separate from the persistent suite count.

The QIIME and general scientific environment files and the existing scientific configuration presets are byte-for-byte unchanged from the baseline. No real QIIME analysis, Conda environment solve, container build, Slurm submission or RCC filesystem benchmark has been performed in this environment.

## Scientific acceptance still required

Use the exact source baseline above as the old controller-side workflow, with the same resolved tools and reference bytes on both sides. A historical tutorial dataset is a useful public fixture, but its source, checksum, selected sample subset and metadata mapping must be recorded. The former CI used the QIIME 2 2022.2 CASAVA paired-end importing example; downloading it and drawing a DAG was not an end-to-end scientific test.

For paired DADA2, compare read-retention summaries, feature counts, representative sequences, taxonomy assignments and selected diversity results under the same scientific settings. For vsearch/reduced, compare trimming/joining counts, filtering and chimera summaries, OTU counts and taxonomy. Distinguish stochastic/statistical tolerance from exact artifact-byte equality: provenance and run metadata can differ even when tables agree.

Exercise a real interruption and resume, a deliberately changed read inventory, and an undersized allocation. Preserve logs and the effective parameter table. Measure shared-filesystem bytes and requests separately from node-local bytes; compare staging, intermediate reuse and publication against the same input set. A working local DAG does not establish I/O efficiency on RCC.

## Remaining reproducibility limits

The scientific environment files remain unchanged to avoid mixing a runner migration with an assay/tool upgrade. They are not fully locked: the QIIME environment includes an unpinned `q2-repeat-rarefy` Git dependency, and the general Python environment leaves several tools, including Bowtie2 and Samtools, unversioned. Some reference URLs contain `latest` or `current`.

For a production candidate, record the installed builds and reference checksums from the accepted run, then use the existing environment/artifact qualification mechanism. Snakemake's standard platform-specific Conda pin files can record a resolved environment beside its YAML. Do not invent exact builds or hashes before a successful solve and run. Retaining an environment YAML alone cannot prove that two analyses used identical tools.

The generated container files also predate this migration. They remain historical build inputs until regenerated, built and compared against the accepted environment closure. This PR does not certify an existing container as Snakemake 9 compatible.

## I/O policy and ownership

Data preparation stages selected inputs once and reuses matching local copies. Repeating preparation verifies existing files by SHA-256, which reads both source and staged content; normal analysis resume does not rerun this preparation. Small sample tables are loaded during controller planning rather than repeatedly for each helper call. The workflow retains direct read dependencies so changes are visible to Snakemake. Execution profiles, not scientific configuration, select the scheduler, environment cache and node-local filesystem strategy.

Result archives use GNU tar's native path transforms on Linux to preserve their existing member layout without a second uncompressed copy. This eliminates that copy by construction; it is not a measured RCC throughput improvement. The optional filesystem and executor plugins belong to the qualified site environment rather than the report environment.

Reuse RCC's existing Slurm executor and staging integration. The official filesystem storage plugin handles staging when configured with appropriate shared-filesystem categories and node-local paths. Do not copy the former blanket `--shared-fs-usage none` advice into a site profile without that integration. Controller-side metadata access and directory imports also need explicit acceptance under any remote-worker staging strategy.

## Primary guidance

- [Snakemake 9.27.2 release](https://github.com/snakemake/snakemake/releases/tag/v9.27.2)
- [Migration guide](https://snakemake.readthedocs.io/en/v9.27.2/getting_started/migration.html)
- [Workflow best practices](https://snakemake.readthedocs.io/en/v9.27.2/snakefiles/best_practices.html)
- [Configuration and validation](https://snakemake.readthedocs.io/en/v9.27.2/snakefiles/configuration.html)
- [Deployment and Conda pin files](https://snakemake.readthedocs.io/en/v9.27.2/snakefiles/deployment.html)
- [Slurm executor plugin](https://snakemake.github.io/snakemake-plugin-catalog/plugins/executor/slurm.html)
- [Filesystem storage plugin](https://snakemake.github.io/snakemake-plugin-catalog/plugins/storage/fs.html)
- [SAM flags](https://www.htslib.org/doc/samtools-flags.html)
