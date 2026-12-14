"""Run the portable review notebook with Jupyter's public execution API."""

import json
from pathlib import Path
import shutil
import sys
import tempfile
import traceback

import nbformat
from nbclient import NotebookClient

MAX_INPUT_BYTES = 64 * 1024 * 1024


def copy_bounded(source, destination):
    source = Path(source)
    if not source.is_file() or source.stat().st_size > MAX_INPUT_BYTES:
        raise ValueError(f"Notebook input is missing or exceeds 64 MiB: {source}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, destination)


def execute_review(snakemake):
    destination = Path(snakemake.output.review).resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    log_path = Path(snakemake.log.log)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    notebook = None
    try:
        with tempfile.TemporaryDirectory(
            prefix=".notebook-review-", dir=destination.parent
        ) as temporary:
            bundle = Path(temporary)
            sources = {
                "data/counts.tsv": snakemake.input.counts,
                "data/relative.tsv": snakemake.input.relative,
                "data/sample-metadata.tsv": snakemake.input.metadata,
                "data/config.effective.yaml": snakemake.input.config,
                "lib/notebook_data.py": snakemake.input.helper_data,
                "lib/notebook_graphics.py": snakemake.input.helper_graphics,
                "notebook-env.yaml": snakemake.input.environment,
                "review.ipynb": snakemake.input.template,
            }
            for name, source in sources.items():
                copy_bounded(source, bundle / name)
            options = {
                "top_taxa": snakemake.params.top_taxa,
                "context": snakemake.params.context,
            }
            (bundle / "options.json").write_text(
                json.dumps(options, indent=2) + "\n", encoding="utf-8"
            )
            sys.path.insert(0, str(bundle / "lib"))
            from notebook_data import load_review_data

            load_review_data(
                bundle / "data/counts.tsv",
                bundle / "data/relative.tsv",
                bundle / "data/sample-metadata.tsv",
                bundle / "data/config.effective.yaml",
            )
            notebook = nbformat.read(bundle / "review.ipynb", as_version=4)
            for cell in notebook.cells:
                if cell.cell_type == "code":
                    cell.outputs = []
                    cell.execution_count = None
            client = NotebookClient(
                notebook,
                timeout=300,
                startup_timeout=60,
                kernel_name="python3",
                allow_errors=False,
                record_timing=False,
                resources={"metadata": {"path": str(bundle)}},
            )
            client.execute()
            nbformat.write(notebook, bundle / "review.executed.ipynb")
            required = [
                "review.html",
                "graphics.png",
                "graphics.svg",
                "input-manifest.json",
                "sample-summary.tsv",
                "taxon-summary.tsv",
            ]
            for name in required:
                artifact = bundle / name
                if not artifact.is_file() or artifact.stat().st_size == 0:
                    raise ValueError(
                        f"Notebook did not produce its declared review artifact: {name}"
                    )
            manifest_path = bundle / "input-manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest["execution"] = {
                "engine": "Jupyter nbclient",
                "kernel": "python3",
                "status": "completed",
            }
            manifest_path.write_text(
                json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
            )
            report_path = bundle / "review.html"
            report_html = report_path.read_text(encoding="utf-8")
            marker = "<!-- executed-notebook-download -->"
            if report_html.count(marker) != 1:
                raise ValueError("Notebook report is missing its completion marker.")
            report_path.write_text(
                report_html.replace(
                    marker,
                    '<a href="review.executed.ipynb" download>Executed notebook</a>',
                ),
                encoding="utf-8",
            )
            bytecode = bundle / "lib" / "__pycache__"
            if bytecode.exists():
                shutil.rmtree(bytecode)
            # This rule exclusively owns this generated directory. Publish only
            # after execution and artifact checks have succeeded.
            if destination.exists():
                shutil.rmtree(destination)
            shutil.move(str(bundle), str(destination))
        log_path.write_text(
            "Executed the portable Jupyter review notebook and published verified graphics.\n",
            encoding="utf-8",
        )
    except Exception:
        log_path.write_text(traceback.format_exc(), encoding="utf-8")
        if notebook is not None:
            nbformat.write(notebook, log_path.with_suffix(".failed.ipynb"))
        raise


if __name__ == "__main__":
    execute_review(snakemake)
