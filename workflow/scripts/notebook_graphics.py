"""Interactive and publication exports from RiboSnake's existing small tables."""

from html import escape
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import plotly.graph_objects as go
import plotly.io as pio

from notebook_data import STAGE_LABEL as STAGE, top_taxa

INTERPRETATION = (
    "Sequence counts are not absolute bacterial abundance or cell concentrations. "
    "Fractions use all counted sequences within each nonempty sample. "
    "A zero count does not establish biological absence."
)
COLORS = (
    "#0072B2",
    "#E69F00",
    "#009E73",
    "#CC79A7",
    "#D55E00",
    "#56B4E9",
    "#6C5B7B",
    "#3B7A57",
    "#A23E48",
    "#927C54",
    "#5C6784",
    "#8E5572",
)
MAX_PLOTTED_SAMPLES = 500


def short_label(value, limit=68):
    text = str(value)
    # The lineage tail carries the most specific assignment. Full identifiers
    # remain in hover text and the exported tables.
    return text if len(text) <= limit else "…" + text[-(limit - 1) :]


def style_figure(figure, title, context):
    subtitle = f"<br><sup>{escape(context)}</sup>" if context else ""
    figure.update_layout(
        title=dict(text=title + subtitle, font=dict(size=19)),
        template="plotly_white",
        font=dict(family="Arial, sans-serif", size=13, color="#18353D"),
        margin=dict(l=65, r=30, t=90, b=100),
        paper_bgcolor="#FFFFFF",
        plot_bgcolor="#FFFFFF",
        legend=dict(orientation="h", yanchor="top", y=-0.28),
        height=520,
    )
    figure.update_xaxes(showgrid=False, automargin=True)
    figure.update_yaxes(gridcolor="#E2E9E8", automargin=True)
    return figure


def build_figures(data, top_n=12, context=""):
    selected = top_taxa(data, top_n)
    samples = list(data.counts.columns[:MAX_PLOTTED_SAMPLES])
    totals = data.totals.reindex(samples)
    escaped_samples = [escape(str(value)) for value in samples]
    counts = go.Figure(
        go.Bar(
            x=escaped_samples,
            y=totals.astype(float).tolist(),
            marker_color=["#007F7B" if value else "#9AA9AC" for value in totals],
            hovertemplate="Sample: %{x}<br>Sequence count: %{y:,.0f}<extra></extra>",
            name="Sequence counts",
        )
    )
    style_figure(counts, "Counts available for this review", context)
    counts.update_layout(
        xaxis_title="Sample", yaxis_title="Sequence count (linear scale)"
    )

    composition = go.Figure()
    for index, taxon in enumerate(selected.relative.index):
        fractions = selected.relative.loc[taxon].reindex(samples).astype(float)
        values = [
            None if totals[sample] == 0 else float(fractions[sample] * 100)
            for sample in samples
        ]
        label = short_label(taxon)
        color = (
            "#B6C2C5" if taxon == selected.other_label else COLORS[index % len(COLORS)]
        )
        composition.add_trace(
            go.Bar(
                name=escape(label),
                x=escaped_samples,
                y=values,
                marker_color=color,
                customdata=[
                    [escape(str(taxon)), int(totals[sample])] for sample in samples
                ],
                hovertemplate="Sample: %{x}<br>Taxon: %{customdata[0]}<br>Fraction: %{y:.2f}%<br>Sample denominator: %{customdata[1]:,}<extra></extra>",
            )
        )
    style_figure(
        composition,
        f"Taxonomic composition · top {len(selected.selected_taxa)} taxa",
        context,
    )
    composition.update_layout(
        barmode="stack",
        xaxis_title="Sample",
        yaxis_title="Fraction of counted sequences (%)",
        height=560 + 20 * len(selected.relative.index),
        margin=dict(b=110 + 20 * len(selected.relative.index)),
        legend=dict(orientation="v", x=0, y=-0.2, font=dict(size=11)),
    )
    composition.update_yaxes(range=[0, 100])
    for figure in (counts, composition):
        # Sample identifiers remain identifiers, including numeric strings such
        # as 001 and 1 and date-like values. The viewport uses category indices.
        figure.update_xaxes(
            type="category", categoryorder="array", categoryarray=escaped_samples
        )
    if len(samples) > 50:
        for figure in (counts, composition):
            figure.update_xaxes(range=[-0.5, 49.5])
            figure.add_annotation(
                text=(
                    f"Initial view: 50 of {len(samples)} plotted samples. "
                    + (
                        f"Tables contain all {len(data.counts.columns)} samples."
                        if len(data.counts.columns) > len(samples)
                        else "Pan or zoom to explore all."
                    )
                ),
                xref="paper",
                yref="paper",
                x=0,
                y=1.12,
                showarrow=False,
            )

    summary = data.summary.reindex(selected.selected_taxa)
    prevalence = go.Figure(
        go.Scatter(
            mode="markers",
            x=(summary["mean_fraction"] * 100).tolist(),
            y=(summary["prevalence_fraction"] * 100).tolist(),
            marker=dict(
                size=12,
                color=[COLORS[index % len(COLORS)] for index in range(len(summary))],
                line=dict(color="white", width=1),
            ),
            customdata=[
                [
                    escape(str(taxon)),
                    int(row["detected_samples"]),
                    int(row["eligible_samples"]),
                    int(row["total_count"]),
                ]
                for taxon, row in summary.iterrows()
            ],
            hovertemplate="Taxon: %{customdata[0]}<br>Mean within-sample fraction: %{x:.2f}%<br>Nonzero samples: %{customdata[1]} / %{customdata[2]}<br>Total sequence count: %{customdata[3]:,}<extra></extra>",
            name="Displayed taxa",
        )
    )
    style_figure(prevalence, "Representation across samples", context)
    prevalence.update_layout(
        xaxis_title="Mean fraction across nonempty samples (%)",
        yaxis_title="Nonempty samples with a nonzero count (%)",
        showlegend=False,
    )
    prevalence.update_yaxes(range=[0, 105])
    if not data.eligible_sample_ids:
        for figure in (composition, prevalence):
            figure.add_annotation(
                text="No retained sequence counts. Composition is undefined.",
                xref="paper",
                yref="paper",
                x=0.5,
                y=0.5,
                showarrow=False,
            )
    return {"counts": counts, "composition": composition, "prevalence": prevalence}


def figure_html(figure, name, include_javascript=False):
    return pio.to_html(
        figure,
        full_html=False,
        include_plotlyjs=include_javascript,
        include_mathjax=False,
        div_id=f"ribosnake-{name}",
        config={
            "displaylogo": False,
            "responsive": True,
            "toImageButtonOptions": {"format": "svg"},
        },
    )


def static_graphics(data, destination, top_n, context):
    selected = top_taxa(data, top_n)
    # Static publication export stays legible. Full tables retain every sample.
    samples = list(data.counts.columns[:60])
    totals = data.totals.reindex(samples)
    summary = data.summary.reindex(selected.selected_taxa)
    with plt.rc_context(
        {"svg.hashsalt": "ribosnake-review-v1", "font.family": "DejaVu Sans"}
    ):
        figure, axes = plt.subplots(3, 1, figsize=(13, 14), constrained_layout=True)
        title = "RiboSnake · sequence-count review"
        if context:
            title += "\n" + context
        figure.suptitle(title, fontsize=18, fontweight="bold")
        positions = np.arange(len(samples))
        axes[0].bar(positions, totals.to_numpy(), color="#007F7B")
        axes[0].set_ylabel("Sequence count")
        axes[0].set_ylim(bottom=0)
        axes[0].set_title(
            "A  Counts in the exported table", loc="left", fontweight="bold"
        )
        bottom = np.zeros(len(samples))
        for index, taxon in enumerate(selected.relative.index):
            values = (
                selected.relative.loc[taxon].reindex(samples).to_numpy(dtype=float)
                * 100
            )
            color = (
                "#B6C2C5"
                if taxon == selected.other_label
                else COLORS[index % len(COLORS)]
            )
            axes[1].bar(
                positions,
                values,
                bottom=bottom,
                color=color,
                label=(
                    short_label(taxon, 55)
                    if taxon == selected.other_label
                    else f"{index + 1}. {short_label(taxon, 55)}"
                ),
            )
            bottom += values
        axes[1].set_ylabel("Fraction of sequences (%)")
        axes[1].set_ylim(0, 100)
        axes[1].set_title(
            "B  Composition; zero-depth samples have no estimate",
            loc="left",
            fontweight="bold",
        )
        axes[1].legend(
            loc="upper left", bbox_to_anchor=(1, 1), frameon=False, fontsize=8
        )
        for axis in axes[:2]:
            axis.set_xticks(
                positions,
                [str(value) for value in samples],
                rotation=60,
                ha="right",
                fontsize=8,
            )
            axis.set_xlabel("Sample")
        axes[2].scatter(
            summary["mean_fraction"] * 100,
            summary["prevalence_fraction"] * 100,
            s=65,
            color=[COLORS[index % len(COLORS)] for index in range(len(summary))],
            edgecolors="white",
        )
        for index, (_, row) in enumerate(summary.iterrows()):
            if np.isfinite(row["mean_fraction"]) and np.isfinite(
                row["prevalence_fraction"]
            ):
                axes[2].annotate(
                    str(index + 1),
                    (row["mean_fraction"] * 100, row["prevalence_fraction"] * 100),
                    xytext=(5, 5),
                    textcoords="offset points",
                    fontsize=8,
                )
        axes[2].set_xlabel("Mean fraction across nonempty samples (%)")
        axes[2].set_ylabel("Nonempty samples with a nonzero count (%)")
        axes[2].set_ylim(-2, 105)
        axes[2].set_title(
            "C  Representation of displayed taxa", loc="left", fontweight="bold"
        )
        if not data.eligible_sample_ids:
            for axis in axes[1:]:
                axis.text(
                    0.5,
                    0.5,
                    "No retained counts; estimate undefined",
                    transform=axis.transAxes,
                    ha="center",
                    va="center",
                )
        for axis in axes:
            axis.spines[["top", "right"]].set_visible(False)
            axis.grid(axis="y", alpha=0.2)
            axis.set_axisbelow(True)
        note = "Sequence counts, not cell concentrations. Level 6; before organelle exclusion."
        if len(data.counts.columns) > len(samples):
            note += f" Panels A/B show the first {len(samples)} of {len(data.counts.columns)} samples; source tables include all."
        figure.supxlabel(note, fontsize=9, wrap=True)
        figure.savefig(
            destination / "graphics.png",
            dpi=160,
            metadata={"Description": context or "RiboSnake sequence-count review"},
        )
        figure.savefig(
            destination / "graphics.svg",
            metadata={
                "Date": None,
                "Description": context or "RiboSnake sequence-count review",
            },
        )
        plt.close(figure)


def file_record(filename, root):
    return {
        "path": str(filename.relative_to(root)),
        "bytes": filename.stat().st_size,
        "sha256": hashlib.sha256(filename.read_bytes()).hexdigest(),
    }


def review_notices(data):
    notices = []
    if len(data.counts.columns) > MAX_PLOTTED_SAMPLES:
        notices.append(
            f"Interactive count and composition plots show the first {MAX_PLOTTED_SAMPLES} "
            f"of {len(data.counts.columns)} samples in table order. All samples remain in "
            "the source tables, taxon ranking and representation summary."
        )
    if data.zero_depth_samples:
        notices.append(
            "No retained counts; composition undefined: "
            + ", ".join(map(str, data.zero_depth_samples))
        )
    if data.missing_samples:
        notices.append(
            "Metadata samples absent from this exported table: "
            + ", ".join(map(str, data.missing_samples))
        )
    return notices


def write_review(data, figures, output_dir, top_n=12, context=""):
    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    selected = top_taxa(data, top_n)
    static_graphics(data, destination, top_n, context)
    data.summary.to_csv(
        destination / "taxon-summary.tsv",
        sep="\t",
        index_label="taxonomy",
        na_rep="undefined",
    )
    sample_summary = data.totals.rename("sequence_count").to_frame()
    sample_summary["composition_defined"] = sample_summary["sequence_count"] > 0
    sample_summary.to_csv(
        destination / "sample-summary.tsv", sep="\t", index_label="sample-ID"
    )
    versions = {
        name: importlib.metadata.version(name)
        for name in (
            "pandas",
            "numpy",
            "plotly",
            "matplotlib",
            "nbformat",
            "nbclient",
            "ipykernel",
            "PyYAML",
        )
    }
    files = sorted(
        path
        for path in destination.rglob("*")
        if path.is_file()
        and (
            path.parent.name in {"data", "lib"}
            or path.name in {"notebook-env.yaml", "options.json", "review.ipynb"}
        )
    )
    manifest = {
        "schema": "ribosnake.notebook-review.v1",
        "context": context,
        "stage": STAGE,
        "interpretation": INTERPRETATION,
        "top_taxa": top_n,
        "ranking": "total sequence count descending, full taxonomy for ties",
        "samples_in_table": len(data.counts.columns),
        "interactive_sample_limit": MAX_PLOTTED_SAMPLES,
        "interactive_sample_order": "First samples in the exported count table; all samples remain in the tables and summary calculations.",
        "static_sample_limit": 60,
        "taxa_in_table": len(data.counts.index),
        "eligible_samples": len(data.eligible_sample_ids),
        "zero_depth_samples": data.zero_depth_samples,
        "metadata_samples_absent_from_table": data.missing_samples,
        "other_taxa": selected.other_taxa,
        "prevalence_denominator": "Samples with a positive total sequence count; zero-depth and absent samples excluded.",
        "python": platform.python_version(),
        "packages": versions,
        "files": [file_record(path, destination) for path in files],
    }
    (destination / "input-manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    warnings = review_notices(data)
    notices = "".join(f'<p class="notice">{escape(text)}</p>' for text in warnings)
    sections = []
    captions = {
        "counts": "Counts at the recorded workflow stage. The linear axis includes zero-count samples.",
        "composition": "Full sample denominators are retained. Other includes all taxa outside the displayed top set; it is not a new taxonomic assignment.",
        "prevalence": f"Each point is a displayed taxon. Both measures use the {len(data.eligible_sample_ids)} samples with retained counts. Hover for full lineage, numerator and denominator.",
    }
    for index, (name, figure) in enumerate(figures.items()):
        sections.append(
            "<section>"
            + figure_html(figure, name, include_javascript=index == 0)
            + f'<p class="caption">{escape(captions[name])}</p></section>'
        )
    title_context = f'<p class="context">{escape(context)}</p>' if context else ""
    # The executor inserts the completed-notebook download only after the kernel
    # has succeeded and that file exists. Direct rendering remains truthful.
    notebook_link = '<a href="review.ipynb" download>Source notebook</a><!-- executed-notebook-download -->'
    html = (
        """<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>RiboSnake · review your results</title>
<style>
:root { color-scheme:light; --ink:#18353d; --muted:#516870; --line:#dce7e5; --accent:#007f7b; }
* { box-sizing:border-box; } body { margin:0; color:var(--ink); background:#f4f7f5; font:16px/1.6 system-ui,sans-serif; }
main { max-width:1220px; margin:auto; padding:clamp(20px,4vw,48px); } header { padding-bottom:28px; border-bottom:1px solid var(--line); }
.eyebrow { color:var(--accent); font-weight:700; letter-spacing:.08em; text-transform:uppercase; font-size:.8rem; }
h1 { font-size:clamp(2rem,4vw,3rem); line-height:1.15; margin:.4em 0; } h2 { font-size:1.3rem; }
p { max-width:85ch; } .context { font-weight:700; } .caption,.scope { color:var(--muted); }
nav { display:flex; flex-wrap:wrap; gap:10px; margin:24px 0; } a { color:#006d70; text-underline-offset:3px; }
nav a { padding:9px 14px; border:1px solid #aebfbd; border-radius:5px; background:white; text-decoration:none; }
nav a:hover,nav a:focus-visible { background:#e4f2ee; outline:2px solid #007f7b; outline-offset:2px; }
section { margin:24px 0; padding:16px; background:white; border:1px solid var(--line); border-radius:8px; overflow:hidden; }
.caption { margin:8px 20px; font-size:.94rem; } .notice { padding:12px 16px; border-left:4px solid #b47900; background:#fff3d8; }
.summary { display:flex; flex-wrap:wrap; gap:24px; padding:16px 0; } .summary strong { font-size:1.5rem; display:block; }
details { padding:16px 0; border-top:1px solid var(--line); } summary { cursor:pointer; font-weight:600; }
@media (max-width:600px) { main { padding:16px; } section { padding:4px; } nav a { flex:1 1 40%; } }
</style></head><body><main><header><p class="eyebrow">RiboSnake · study review</p>
<h1>Review your sequence results</h1>"""
        + title_context
        + '<p class="scope">'
        + escape(STAGE)
        + "</p><p>"
        + escape(INTERPRETATION)
        + '</p></header><nav aria-label="Download results">'
        + notebook_link
        + """<a href="graphics.svg" download>Vector figure</a><a href="graphics.png" download>PNG figure</a><a href="taxon-summary.tsv" download>Taxon summary</a><a href="sample-summary.tsv" download>Sample summary</a></nav>
"""
        + f'<div class="summary"><div><strong>{len(data.counts.columns)}</strong>samples in table</div><div><strong>{len(data.counts.index)}</strong>taxa in table</div><div><strong>{len(data.eligible_sample_ids)}</strong>samples with counts</div></div>'
        + notices
        + "".join(sections)
        + """<details><summary>Inputs, methods and further exploration</summary>
<p>The figures use existing workflow exports. No denoising, classification, filtering or diversity calculation is performed here. The full taxonomic labels and all input samples are retained in the data tables.</p>
<p>Hover, zoom and legend selection work in this HTML file without a running kernel. To change calculations, open a copy of the notebook in your project's JupyterLab environment. Changing the displayed top-taxa count changes only this review.</p>
<p><a href="data/counts.tsv">Sequence counts</a> · <a href="data/relative.tsv">Fractions</a> · <a href="data/sample-metadata.tsv">Metadata</a> · <a href="data/config.effective.yaml">Effective configuration</a> · <a href="input-manifest.json">Input hashes and software versions</a> · <a href="notebook-env.yaml">Notebook environment</a></p>
<p>Notebook, data and helpers belong together. Keep the whole review directory when downloading it for further exploration.</p>
</details></main></body></html>"""
    )
    (destination / "review.html").write_text(html, encoding="utf-8")
    return manifest
