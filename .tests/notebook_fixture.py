"""Explicit synthetic exported tables and a renderer-only example generator.

No QIIME artifact or scientific calculation is fabricated. The small count
matrix is hand-authored to give exact, inspectable denominator oracles.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import shutil
import sys

import yaml

from runner_test_support import ROOT, RUN_DATE, WorkflowFixture

SAMPLES = ("001", "NA", "Sample_C", "Zero")
TAXA = ("001", "NA", "Synthetic taxon C", "Synthetic taxon D", "Other")
COUNTS = (
    (30, 5, 0, 0),
    (10, 15, 0, 0),
    (5, 0, 20, 0),
    (5, 5, 0, 0),
    (0, 5, 0, 0),
)
TOTALS = (50, 30, 20, 0)
SYNTHETIC_CONTEXT = "Synthetic verification data — not biological results"
RENDERER_CONTEXT = "Synthetic renderer verification only — not biological results"
SOURCE_DIRECTORY = ROOT / "workflow/scripts"


def write_rows(path, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with Path(path).open("w", encoding="utf-8", newline="") as handle:
        csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(rows)


def write_synthetic_inputs(
    directory,
    *,
    sample_ids=SAMPLES,
    config=None,
    metadata_path=None,
    include_absent_metadata=True,
):
    """Write real BIOM-style TSV exports with deliberately reordered fractions."""
    destination = Path(directory)
    destination.mkdir(parents=True, exist_ok=True)
    if len(sample_ids) != len(TOTALS):
        raise ValueError("The synthetic oracle has exactly four table samples.")
    counts = destination / "counts.tsv"
    relative = destination / "relative.tsv"
    metadata = (
        Path(metadata_path) if metadata_path else destination / "sample-metadata.tsv"
    )
    effective = destination / "config.effective.yaml"
    preamble = ["# Constructed from biom file"]
    write_rows(
        counts,
        [
            preamble,
            ["#OTU ID", *sample_ids, "taxonomy"],
            *[
                [taxon, *(f"{count}.0" for count in row), "synthetic annotation only"]
                for taxon, row in zip(TAXA, COUNTS)
            ],
        ],
    )
    # Reverse both axes: identities, rather than row/column position, must bind
    # the two exported tables. Zero-depth sample values remain explicitly zero.
    write_rows(
        relative,
        [
            preamble,
            ["#OTU ID", *reversed(sample_ids)],
            *[
                [
                    TAXA[index],
                    *[
                        (
                            format(COUNTS[index][column] / TOTALS[column], ".17g")
                            if TOTALS[column]
                            else "0"
                        )
                        for column in reversed(range(len(sample_ids)))
                    ],
                ]
                for index in reversed(range(len(TAXA)))
            ],
        ],
    )
    if metadata_path is None:
        rows = [
            ["sample-ID", "group", "source"],
            ["#q2:types", "categorical", "categorical"],
            *[
                [sample, "A" if index < 2 else "B", "synthetic"]
                for index, sample in enumerate(sample_ids)
            ],
        ]
        if include_absent_metadata:
            rows.append(["Absent_from_table", "B", "synthetic"])
        write_rows(metadata, rows)
    effective.write_text(
        yaml.safe_dump(
            config
            or {
                "Modus": "DADA2",
                "synthetic_fixture": True,
                "notebook-top-taxa": 2,
                "notebook-context": SYNTHETIC_CONTEXT,
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    return {
        "counts": counts,
        "relative": relative,
        "metadata": metadata,
        "config": effective,
    }


def production_modules():
    if str(SOURCE_DIRECTORY) not in sys.path:
        sys.path.insert(0, str(SOURCE_DIRECTORY))
    import notebook_data
    import notebook_graphics

    return notebook_data, notebook_graphics


def prepare_renderer_bundle(
    inputs, destination, *, top_taxa=2, context=RENDERER_CONTEXT
):
    """Copy the same portable source/data ingredients without executing a cell."""
    destination = Path(destination)
    (destination / "data").mkdir(parents=True, exist_ok=True)
    (destination / "lib").mkdir(exist_ok=True)
    names = {
        "counts": "counts.tsv",
        "relative": "relative.tsv",
        "metadata": "sample-metadata.tsv",
        "config": "config.effective.yaml",
    }
    for key, name in names.items():
        shutil.copyfile(inputs[key], destination / "data" / name)
    for name in ("notebook_data.py", "notebook_graphics.py"):
        shutil.copyfile(SOURCE_DIRECTORY / name, destination / "lib" / name)
    shutil.copyfile(
        ROOT / "workflow/notebooks/review.py.ipynb", destination / "review.ipynb"
    )
    shutil.copyfile(
        ROOT / "workflow/envs/notebook.yaml", destination / "notebook-env.yaml"
    )
    (destination / "options.json").write_text(
        json.dumps({"top_taxa": top_taxa, "context": context}, indent=2) + "\n",
        encoding="utf-8",
    )
    return destination


def render_example(destination):
    """Run production Python renderers; never label this as notebook execution."""
    destination = Path(destination)
    source = destination.parent / (destination.name + "-synthetic-inputs")
    inputs = write_synthetic_inputs(source)
    prepare_renderer_bundle(inputs, destination)
    data_module, graphics_module = production_modules()
    data = data_module.load_review_data(
        **{
            "counts_path": inputs["counts"],
            "relative_path": inputs["relative"],
            "metadata_path": inputs["metadata"],
            "config_path": inputs["config"],
        }
    )
    figures = graphics_module.build_figures(data, top_n=2, context=RENDERER_CONTEXT)
    graphics_module.write_review(
        data, figures, destination, top_n=2, context=RENDERER_CONTEXT
    )
    (destination / "SYNTHETIC-EXAMPLE.md").write_text(
        "# Synthetic renderer example\n\n"
        "These hand-authored counts are test data, not biological results. "
        "The shipped Python renderers produced the HTML, PNG, and SVG. "
        "A Jupyter kernel did not execute this example. There is deliberately "
        "no review.executed.ipynb. Keep the source notebook, data, helpers, "
        "and environment together to execute it in a permitted runtime.\n",
        encoding="utf-8",
    )
    return destination


class NotebookWorkflowFixture(WorkflowFixture):
    """Supply actual exported tables to the production notebook-only target."""

    def __init__(self, *, mode="DADA2", enabled=False, provide_exports=True):
        super().__init__(mode=mode)
        # A notebook test never supplies a scientific mock executable. An
        # accidental request for a scientific command must not appear to pass.
        (self.work / "test tools/qiime").unlink()
        self.config.update(
            {
                "notebook-report": enabled,
                "notebook-top-taxa": 2,
                "notebook-context": SYNTHETIC_CONTEXT,
            }
        )
        self.write_config()
        self.review = self.work / f"results/{RUN_DATE}/visual/report/notebook-review"
        self.notebook_inputs = {}
        if provide_exports:
            generated = write_synthetic_inputs(
                self.work / "synthetic source tables",
                sample_ids=self.samples,
                config=self.config,
                metadata_path=self.sample_sheet,
                include_absent_metadata=False,
            )
            targets = {
                "counts": self.work
                / f"results/{RUN_DATE}/visual/report/taxa_collapsed_absolute.tsv",
                "relative": self.work
                / f"results/{RUN_DATE}/visual/report/taxa_collapsed_relative.tsv",
                "metadata": self.sample_sheet,
                "config": self.work / f"results/{RUN_DATE}/out/config.effective.yaml",
            }
            for key, target in targets.items():
                target.parent.mkdir(parents=True, exist_ok=True)
                if generated[key] != target:
                    shutil.copyfile(generated[key], target)
            self.notebook_inputs = targets


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    arguments = parser.parse_args()
    print(render_example(arguments.destination))
