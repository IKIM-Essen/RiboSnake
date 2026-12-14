# Runner migration tests

These tests exercise the production workflow with Snakemake 9.27.2 and small,
generated local inputs. They require no reference database downloads or Conda
environments. They do **not** establish that QIIME or any biological analysis
ran successfully.

## Run locally

Use a separate Python 3.12 environment:

```bash
python3.12 -m venv .venv-runner-tests
.venv-runner-tests/bin/python -m pip install -r .tests/requirements.txt
PATH="$PWD/.venv-runner-tests/bin:$PATH" \
  .venv-runner-tests/bin/python -m unittest discover -s .tests -p 'test_*.py' -v
```

Alternatively set `RIBOSNAKE_SNAKEMAKE` to the exact Snakemake executable. The
test interpreter must contain the pinned helper packages. A missing runner
fails the suite rather than silently skipping its tests. The suite does not
apply a site profile, deploy Conda environments, or submit scheduler jobs.

The direct dependency versions in `requirements.txt` match the tested
controller, report helpers and optional notebook graphics runtime. This is not
a complete transitive lock or a lock of the scientific Conda environments.

## What is exercised

| Scope | Native behavior and assertions |
| --- | --- |
| Default workflow target | Full DAG reaches archive, report, and log targets for paired DADA2, vsearch, and reduced; single-end DADA2 without Bowtie. |
| Host-filter graph | Paired Bowtie DAGs in all three modes. Single-end Bowtie, vsearch, and reduced are rejected before tools; this does not add single-end method support. |
| Configuration and manifests | Invalid mode, datatype, resource values, thresholds, run identifiers, duplicate/mismatched samples, missing/extra reads, stale metadata, and mismatched mate prefixes fail early. |
| Native input objects | Real Snakemake named input lists, including reversed order; both tables checked; blank/NaN/whitespace handling; literal `NA` sample identifiers retained. |
| Data preparation | Actual Python script from absent manifests, custom paths, complete repeatable rebuild, unchanged staged files, missing mates, and changed bytes with preserved size/mtime. |
| Gzip | Actual production decompression rule with a tiny local reference; the metadata marker is a dependency, not an archive argument. |
| Selected tool commands | Production import, DADA2, Cutadapt, merge, and quality-filter rules call an explicitly limited mock executable. Exact argv and method options are checked. |
| Reuse and recovery | Actual runner makes no new tool calls for unchanged outputs; changed inputs and parameters invalidate work; a failed partial output is removed and a new process resumes the completed upstream work. |
| CPU allocation | Insufficient cores, maximum threads, and per-rule overrides fail before tools. A larger allocation preserves the recorded tool-visible parameter. |
| Reports and archives | Actual report renderer, effective configuration exporter, report/result/log archive layout and bytes, special-character paths, reuse, and refusal to execute missing analysis results. |
| Notebook data | Exact count/fraction identities, conserved Other denominators, literal identifiers, zero-depth and absent samples, invalid values, overflow and bounded input sizes. |
| Notebook graphics | Actual Plotly figures, PNG/SVG/HTML exports, source/input hashes, display limits and complete portable bundles from labelled synthetic tables. |
| Notebook execution | A real kernel runs the production review; saved Plotly MIME and embedded PNG outputs, unchanged-run reuse, display-only invalidation and relocated-bundle execution are checked. |

Fixtures create genuine small synthetic FASTQs. `mock_qiime.py` implements no
biological algorithm and refuses every command outside its small allowed set.
Its generated files start with `MOCK OUTPUT; NOT A QIIME ARTIFACT`. No mock
artifact is sent to a real scientific program. Full analysis checks are native
dry runs; the suite never claims a complete biological workflow execution.

Temporary directories include spaces and an apostrophe. Input and output
paths also include spaces. The argument checks therefore exercise shell quoting
and actual data bindings, not only command text matching. Each native process
captures its output; a failure includes the command and relevant output in the
test report.

## Notebook execution and restricted local checks

Kernel tests run by default. Notebook-only workflow fixtures provide real,
hand-authored TSVs and remove the scientific mock executable: accidental
scientific work must fail. The numerical oracles are independent of QIIME and
are explicitly labelled as synthetic verification data.

If the execution environment explicitly denies Jupyter/ZeroMQ startup, use
`RIBOSNAKE_SKIP_KERNEL_TESTS=1` for the permitted local remainder. The resulting
skips are visible and do not establish notebook execution. CI sets this value
to `0`, and setting it to `1` under CI is an error. No alternate kernel transport
or local policy workaround is part of these tests.

The renderer-only example command is:

```bash
python .tests/notebook_fixture.py /path/to/synthetic-review
```

It never creates `review.executed.ipynb`. Only the successful real-kernel test can
produce the completed example exported as a CI artifact. The standalone HTML
and embedded PNG improve portability; actual interactive rendering in the
site's JupyterLab frontend still needs client acceptance.

## Optional species evidence

`test_species_workflow.py` exercises the optional species layer with native
Snakemake. It checks disabled defaults, the enabled paired-DADA2 graphs with
and without longitudinal analysis or Bowtie, reference and sample-roster
dependencies, and early rejection of incompatible modes or sequence trimming.
It also runs native lint with the optional rules enabled.

The primer command test uses the explicitly labelled QIIME argv recorder. It
checks both anchored primers, pair rejection, indel exclusion, and the DADA2
input handoff without claiming actual primer removal or denoising. Other
species workflow tests remove that recorder and supply hand-authored FASTA/TSV
exports. They execute the real resolver, distinguish missing exported samples
from actual zero columns, check reference-hash rejection and recovery, and
preserve the complete evidence in native HTML/ZIP and tar archives.

The resolver's independent decision tests and the small reference-bundle tests
remain separate from assay validation. The bundled reference panel has bounded
coverage and no assay validation; passing software tests does not promote its
candidates to validated species assignments.

## CI and lint

The GitHub Actions job installs the pinned Python runner, checks Python syntax,
and runs every `test_*.py` module through standard unittest discovery. It does
not download SILVA, a host genome, or a tutorial archive merely to build a DAG.

`python .tests/lint_workflow.py` runs native lint in each mode. CI requires a
clean result in all three modes; lint failures are not suppressed. Python
syntax, native lint, and behavioral tests replace the old unpinned broad
super-linter job; its separate formatting coverage is not claimed here.

## Scientific-runtime acceptance remains separate

A release claiming biological equivalence still needs the actual QIIME and
other tool environments, reference database digests, exact input digests,
configuration, and supported scheduler/runtime recorded. Compare a qualified
baseline and candidate on the same small representative input for each
supported method. Keep the original science options fixed while changing the
runner; review any intentional method change separately.

Compare exported sample/feature identities and counts, representative
sequences, taxonomy, filtering/denoising summaries, and applicable diversity
results. Check deterministic outputs exactly and document justified tolerances
or repeated runs for stochastic results. Raw QZA/QZV archive hashes alone are
not a scientific-equivalence oracle because provenance identifiers and archive
metadata may differ. Inspect the final report, primary outputs, restart after
an interrupted real tool, and invalidation after an input or parameter change.

The mock command ledger and successful native DAG cannot substitute for that
acceptance. They isolate runner, path, scheduling, and handoff regressions so
the remaining scientific checks have a clearer scope.
