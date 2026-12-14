# Notebook graphics review

RiboSnake can add a reproducible graphics bundle to its existing reports. Start
with `review.html` in a browser. Use the accompanying notebook in JupyterLab
when you want to inspect the tables or extend the figures.

The review is optional. It reads the existing exported count and fraction tables,
the configured sample sheet and the effective run configuration. It does not
read FASTQs, load large QIIME artifacts, reclassify sequences or calculate new
diversity statistics.

## What the first version shows

| View | Question | Calculation |
| --- | --- | --- |
| Counts per sample | How many retained sequences are represented here? | Sum of the exported counts, on a linear axis |
| Taxonomic composition | Which displayed taxa account for these sequences? | Existing within-sample fractions, with an explicit Other group |
| Representation across samples | How widely represented are the displayed taxa? | Mean fraction and fraction of nonempty samples with a nonzero count |

These are **taxonomy level 6 counts from `table-cluster-filtered.qza`, after
abundance filtering and before the separate mitochondria/chloroplast
exclusion**. They are sequence counts, not absolute bacterial abundance or cell
concentrations. A zero count does not establish biological absence.

Taxa are ranked by total sequence count, with full taxonomy strings breaking
ties. The configurable top-taxa number changes only the display. Other contains
every omitted taxon; the displayed fractions retain their original denominator
and are never rescaled to make selected taxa sum to one. Full lineages,
unassigned categories and organelle assignments remain in the tables.

Zero-depth samples remain visible but have no composition estimate. They are
excluded from the mean-fraction and representation denominators. Samples present
in metadata but absent from the result table are listed separately, rather than
being assigned invented zero counts. When every table sample has zero counts,
composition and representation estimates are undefined.

For bounded browser rendering, the count and composition plots include at most
the first 500 samples in table order, with an explicit notice when this applies.
They initially display 50 samples when necessary and support panning and zooming.
The static figure shows at most the first 60 samples in panels A and B. Taxon
ranking and the representation summary use **all** eligible samples; all samples
remain in the source tables and downloadable summaries.

## Produce the review

To include the bundle in the normal report and result archive, add these values
to the run configuration:

```yaml
notebook-report: true
notebook-top-taxa: 12
notebook-context: "Study label or cohort description"
```

`notebook-report` defaults to `false`. `notebook-top-taxa` accepts integers from
1 through 30. The optional context is limited to 160 characters and appears on
the report and figures. For examples and demonstrations, use an explicit label
such as `Synthetic verification data — not biological results`.

The explicit target is available regardless of that flag:

```bash
snakemake --profile profiles/local --cores 16 \
  --configfile config/my-run.yaml -- notebook_review
```

Use the site's approved execution profile on RCC, with the same project access
and data-staging arrangements as the analysis. The notebook rule itself requests
one CPU, 2 GiB of memory and a ten-minute runtime. The example uses the workflow's
normal overall CPU allocation; allocation checks still apply to the configured
analysis. The local profile enables the separate Conda rule environment.

If the exported inputs already exist, Snakemake schedules only the notebook rule
and its aggregate target. Missing upstream results remain ordinary dependencies:
inspect `--dry-run` before executing against an incomplete analysis. Repeat the
same command to resume. Changing the top-taxa number or context refreshes the
review; it does not change scientific tool parameters. The effective
configuration and native Snakemake report can also refresh when the overall
configuration changes.

## Files and user path

The complete bundle lives at:

```text
results/<run_date>/visual/report/notebook-review/
```

| File | Use |
| --- | --- |
| `review.html` | Browser review with hover, zoom, legend selection and downloads |
| `review.executed.ipynb` | Notebook containing outputs from successful kernel execution |
| `review.ipynb` | Clean source notebook for starting again |
| `graphics.svg`, `graphics.png` | Static figure exports |
| `taxon-summary.tsv` | Full taxon identifiers, counts, mean fractions and explicit denominators |
| `sample-summary.tsv` | Sequence totals and whether composition is defined |
| `input-manifest.json` | Input hashes, actual package versions, settings, scope and completion record |
| `data/` | Exact small input-table and effective-configuration copies |
| `lib/`, `options.json`, `notebook-env.yaml` | Helpers, display settings and environment recipe |

**Review.** Open the HTML result. Its Plotly JavaScript is embedded, so the
browser controls work without a running Python kernel or a public CDN. Download
the figure or summary tables directly when that answers the question.

**Explore.** Keep the whole directory together, copy it into the project's
JupyterLab workspace, select a compatible Python kernel and open a notebook
copy. Run all cells from a fresh kernel. The tables are available as
`data.counts`, `data.relative`, `data.metadata` and `data.summary`. A notebook
file alone is not the complete portable workflow.

Interactive notebook figures use Plotly's supported JSON MIME renderer for
JupyterLab. The JupyterLab frontend must provide a compatible Plotly renderer;
this is a site acceptance check. The notebook also embeds the static PNG so
ordinary viewers retain a useful result. Normal notebook trust rules apply to
outputs imported from another machine; this workflow does not change them.

**Extend.** Record changes to filtering, taxonomic aggregation or statistical
tests as new analysis choices. Python-backed widgets need an active kernel;
exported HTML cannot execute arbitrary Python callbacks. The current review
uses Plotly's browser interactions and does not add a widget server.

RCC can expose the HTML as a main result and offer the full bundle for the
existing Workbench/JupyterLab path. This change adds the RiboSnake artifacts;
it does not install an RCC application, add a new authentication service or
implement an RCC-to-JupyterLab deep link.

## Execution and provenance

A standard Snakemake `script:` rule calls Jupyter's public `NotebookClient` API.
Each execution starts from a clean source notebook with bundle-relative paths.
There is a five-minute per-cell timeout and a one-minute kernel-start timeout.
The rule creates the final result directory only after successful execution and
artifact checks. On failure it records the exception and, when available, the
partially executed notebook beside the log. It does not publish an
`executed` result for a renderer-only preview.

This uses Snakemake's existing dependency tracking, report-directory support and
archive rules. It does not require an engine patch or another workflow service.
The report and all four existing archive variants include the whole directory
when enabled. Source files and the environment recipe are declared dependencies.

The reader checks finite nonnegative integer counts, matching sample/taxon
identities and agreement of fractions with counts divided by sample totals
(absolute tolerance `1e-8`, no relative tolerance). Each input is limited to
64 MiB and the count matrix to two million cells. These limits bound a graphics
review; they are not limits on the upstream scientific analysis.

The manifest records actual runtime versions and SHA-256 hashes of the copied
inputs, source notebook, helpers, options and environment recipe. It documents
this review's inputs and calculations. It does not replace the original QIIME
artifact provenance or establish that the full scientific environment and
reference databases are qualified. Keep the workflow revision and the original
analysis provenance with the bundle.

The optional Conda environment is separate from the retained scientific
environments. Published package pins have been checked, but a successful pip
test environment is not proof of a solved Conda environment. Site acceptance
must resolve and record the actual Conda closure.

## Verification and example

Install `.tests/requirements.txt` and run the normal test suite described in the
README. Default tests exercise a real kernel and CI explicitly enables them.
They cover numerical denominators, missing and zero-depth samples, complete
portable outputs, reruns, display-only changes and existing report/archive
integration. Hand-authored test tables are visibly labelled synthetic.

In an environment that explicitly prevents kernel startup, the restricted local
check can use `RIBOSNAKE_SKIP_KERNEL_TESTS=1`. This skips only the kernel tests,
reports the skips and is rejected under CI. It is not evidence of notebook
execution. The renderer-only example can still be produced with:

```bash
python .tests/notebook_fixture.py /path/to/synthetic-review
```

That example deliberately contains no `review.executed.ipynb`. It tests the
production data and graphics code directly, using synthetic input. Real QIIME
output comparison, browser/JupyterLab usability on the site's supported clients
and RCC scientific qualification remain separate acceptance work.

## Existing visualizations to retain

Keep the existing QIIME taxonomic, Emperor/Empress, rarefaction and diversity
outputs in the main result set. This review complements them with an accessible
summary and reusable graphics; it does not duplicate their scientific methods.
A later QC attrition view should consume explicit stage-specific tables. The
legacy combined HTML/CSV summaries have inconsistent stage names and missing
value handling and are not a reliable data contract for new calculations.

## References

- [Jupyter notebook execution API](https://nbclient.readthedocs.io/en/latest/client.html)
- [Plotly interactive HTML export](https://plotly.com/python/interactive-html-export/)
- [Snakemake report directories](https://snakemake.readthedocs.io/en/v9.27.2/snakefiles/reporting.html)
- [QIIME visualization guidance](https://use.qiime2.org/en/stable/how-to-guides/view-visualizations/)
