"""Notebook graphics contracts, with genuine kernel tests enabled by default.

RIBOSNAKE_SKIP_KERNEL_TESTS=1 is only for an explicitly documented local
capability refusal. CI rejects that flag; renderer tests do not impersonate a
notebook execution or create a review.executed.ipynb.
"""

import csv
import hashlib
from html.parser import HTMLParser
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import tarfile
import tempfile
import textwrap
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import nbformat
from nbclient import NotebookClient
from PIL import Image

from notebook_fixture import (
    COUNTS,
    RENDERER_CONTEXT,
    ROOT,
    RUN_DATE,
    SAMPLES,
    SYNTHETIC_CONTEXT,
    TAXA,
    TOTALS,
    NotebookWorkflowFixture,
    prepare_renderer_bundle,
    production_modules,
    write_rows,
    write_synthetic_inputs,
)

SKIP_KERNEL = os.environ.get("RIBOSNAKE_SKIP_KERNEL_TESTS") == "1"
if SKIP_KERNEL and os.environ.get("CI", "").lower() in {"true", "1", "yes"}:
    raise RuntimeError(
        "CI must execute the real notebook kernel tests; a local kernel skip is forbidden."
    )


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def planned_rules(result):
    return set(
        re.findall(r"(?m)^\s*(?:local)?rule ([A-Za-z0-9_]+):\s*$", result.stdout)
    )


def rule_inputs(result, name):
    match = re.search(
        rf"(?m)^\s*(?:local)?rule {name}:\n\s+input: (.*)$", result.stdout
    )
    if not match:
        raise AssertionError(
            f"No native input listing for rule {name}:\n{result.stdout}"
        )
    return match.group(1)


class HTMLReferences(HTMLParser):
    def __init__(self):
        super().__init__()
        self.script_sources = []
        self.links = []

    def handle_starttag(self, tag, attributes):
        values = dict(attributes)
        if tag == "script" and values.get("src"):
            self.script_sources.append(values["src"])
        if tag == "a" and values.get("href"):
            self.links.append(values["href"])


class ReviewAssertions:
    def assert_review_outputs(
        self,
        directory,
        inputs,
        *,
        samples=SAMPLES,
        context=RENDERER_CONTEXT,
        executed=False,
    ):
        directory = Path(directory)
        html = (directory / "review.html").read_text(encoding="utf-8")
        references = HTMLReferences()
        references.feed(html)
        self.assertEqual(
            references.script_sources,
            [],
            "The review must not fetch external JavaScript",
        )
        self.assertIn(context, html)
        self.assertIn("Sequence counts are not absolute bacterial abundance", html)
        self.assertIn("composition undefined", html)
        self.assertIn("Other includes all taxa", html)
        self.assertIn("ribosnake-composition", html)
        self.assertEqual("review.executed.ipynb" in references.links, executed)
        if not executed:
            self.assertIn("review.ipynb", references.links)
            self.assertFalse((directory / "review.executed.ipynb").exists())
        with Image.open(directory / "graphics.png") as picture:
            self.assertEqual(picture.format, "PNG")
            self.assertGreaterEqual(picture.width, 1000)
            self.assertGreaterEqual(picture.height, 1000)
            self.assertEqual(picture.info.get("Description"), context)
            picture.verify()
        svg = ET.parse(directory / "graphics.svg")
        self.assertTrue(svg.getroot().tag.endswith("svg"))
        self.assertIn(context, (directory / "graphics.svg").read_text())
        manifest = json.loads((directory / "input-manifest.json").read_text())
        self.assertEqual(manifest["samples_in_table"], 4)
        self.assertEqual(manifest["taxa_in_table"], 5)
        self.assertEqual(manifest["eligible_samples"], 3)
        self.assertEqual(manifest["zero_depth_samples"], [samples[3]])
        files = {entry["path"]: entry for entry in manifest["files"]}
        names = {
            "counts": "counts.tsv",
            "relative": "relative.tsv",
            "metadata": "sample-metadata.tsv",
            "config": "config.effective.yaml",
        }
        for key, name in names.items():
            path = "data/" + name
            self.assertEqual(
                (directory / path).read_bytes(), Path(inputs[key]).read_bytes()
            )
            self.assertEqual(files[path]["sha256"], sha256(inputs[key]))
        for path, record in files.items():
            self.assertFalse(Path(path).is_absolute())
            self.assertNotIn("..", Path(path).parts)
            self.assertEqual(record["sha256"], sha256(directory / path))
        with (directory / "sample-summary.tsv").open(newline="") as handle:
            rows = {
                row["sample-ID"]: row for row in csv.DictReader(handle, delimiter="\t")
            }
        self.assertEqual(set(rows), set(samples))
        for sample, total in zip(samples, TOTALS):
            self.assertEqual(int(rows[sample]["sequence_count"]), total)
            self.assertEqual(
                rows[sample]["composition_defined"].lower(), str(total > 0).lower()
            )
        return manifest


class NotebookGraphicsTests(ReviewAssertions, unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(
            prefix="ribosnake renderer O'Brien "
        )
        self.addCleanup(self.temporary.cleanup)
        self.work = Path(self.temporary.name)
        self.inputs = write_synthetic_inputs(self.work / "input exports")
        self.data_module, self.graphics = production_modules()
        self.data = self.data_module.load_review_data(
            self.inputs["counts"],
            self.inputs["relative"],
            self.inputs["metadata"],
            self.inputs["config"],
        )

    def test_figures_keep_full_denominators_exact_ids_and_undefined_zero_depth(self):
        figures = self.graphics.build_figures(
            self.data, top_n=2, context=RENDERER_CONTEXT
        )
        self.assertEqual(set(figures), {"counts", "composition", "prevalence"})
        counts = figures["counts"].data[0]
        self.assertEqual(list(counts.x), list(SAMPLES))
        self.assertEqual(list(counts.y), list(TOTALS))
        composition = figures["composition"].data
        self.assertEqual([trace.name for trace in composition[:2]], ["001", "NA"])
        self.assertNotEqual(
            composition[2].name,
            "Other",
            "An actual taxon named Other must not be relabelled as the remainder",
        )
        expected = ((60, 100 / 6, 0), (20, 50, 0), (20, 100 / 3, 100))
        for trace, values in zip(composition, expected):
            self.assertEqual(list(trace.x), list(SAMPLES))
            for observed, wanted in zip(trace.y[:3], values):
                self.assertAlmostEqual(observed, wanted, places=10)
            self.assertIsNone(
                trace.y[3],
                "Zero-depth composition is undefined, not an estimated zero fraction",
            )
            self.assertEqual([row[1] for row in trace.customdata], list(TOTALS))
        for index in range(3):
            self.assertAlmostEqual(sum(trace.y[index] for trace in composition), 100)
        prevalence = figures["prevalence"].data[0]
        for observed, wanted in zip(
            prevalence.x, (100 * (0.6 + 1 / 6) / 3, 100 * (0.2 + 0.5) / 3)
        ):
            self.assertAlmostEqual(observed, wanted, places=10)
        self.assertEqual(
            [row[1:] for row in prevalence.customdata], [[2, 3, 35], [2, 3, 25]]
        )
        for observed in prevalence.y:
            self.assertAlmostEqual(observed, 200 / 3)

    def test_renderer_exports_portable_hashes_tables_and_offline_graphics_without_fake_execution(
        self,
    ):
        directory = prepare_renderer_bundle(self.inputs, self.work / "review bundle")
        figures = self.graphics.build_figures(
            self.data, top_n=2, context=RENDERER_CONTEXT
        )
        self.graphics.write_review(
            self.data, figures, directory, top_n=2, context=RENDERER_CONTEXT
        )
        manifest = self.assert_review_outputs(directory, self.inputs)
        self.assertNotIn("execution", manifest)
        self.assertEqual(
            manifest["metadata_samples_absent_from_table"], ["Absent_from_table"]
        )
        self.assertEqual(manifest["other_taxa"], list(TAXA[2:]))
        with (directory / "taxon-summary.tsv").open(newline="") as handle:
            rows = {
                row["taxonomy"]: row for row in csv.DictReader(handle, delimiter="\t")
            }
        self.assertEqual(set(rows), set(TAXA))
        for taxon, values in zip(TAXA, COUNTS):
            self.assertEqual(int(rows[taxon]["total_count"]), sum(values))
            self.assertEqual(int(rows[taxon]["eligible_samples"]), 3)
            self.assertEqual(
                int(rows[taxon]["detected_samples"]),
                sum(value > 0 for value in values[:3]),
            )
            self.assertAlmostEqual(
                float(rows[taxon]["mean_fraction"]),
                sum(value / total for value, total in zip(values[:3], TOTALS[:3])) / 3,
            )
        source = nbformat.read(directory / "review.ipynb", as_version=4)
        nbformat.validate(source)
        for cell in source.cells:
            if cell.cell_type == "code":
                self.assertIsNone(cell.execution_count)
                self.assertEqual(cell.outputs, [])
        self.assertNotIn(str(self.work), (directory / "review.ipynb").read_text())
        self.assertNotIn(
            str(self.work), (directory / "input-manifest.json").read_text()
        )

    def test_numeric_sample_axes_and_plot_limits_keep_full_ranking_and_denominators(
        self,
    ):
        numeric_ids = ("001", "1", "002", "2")
        inputs = write_synthetic_inputs(
            self.work / "numeric identifiers", sample_ids=numeric_ids
        )
        data = self.data_module.load_review_data(
            inputs["counts"], inputs["relative"], inputs["metadata"], inputs["config"]
        )
        figures = self.graphics.build_figures(data, top_n=2)
        for name in ("counts", "composition"):
            self.assertEqual(figures[name].layout.xaxis.type, "category")
            self.assertEqual(
                list(figures[name].layout.xaxis.categoryarray), list(numeric_ids)
            )
            self.assertEqual(list(figures[name].data[0].x), list(numeric_ids))

        samples = [f"{index:04d}" for index in range(501)]
        first = [1] * 501
        second = [1] * 500 + [1000]
        write_rows(
            inputs["counts"], [["#OTU ID", *samples], ["A", *first], ["B", *second]]
        )
        write_rows(
            inputs["relative"],
            [
                ["#OTU ID", *samples],
                ["A", *[a / (a + b) for a, b in zip(first, second)]],
                ["B", *[b / (a + b) for a, b in zip(first, second)]],
            ],
        )
        write_rows(
            inputs["metadata"],
            [["sample-ID", "source"], *[[sample, "synthetic"] for sample in samples]],
        )
        data = self.data_module.load_review_data(
            inputs["counts"], inputs["relative"], inputs["metadata"], inputs["config"]
        )
        figures = self.graphics.build_figures(data, top_n=1, context=RENDERER_CONTEXT)
        for name in ("counts", "composition"):
            self.assertEqual(list(figures[name].data[0].x), samples[:500])
        self.assertEqual(figures["composition"].data[0].customdata[0][0], "B")
        self.assertEqual(
            list(figures["prevalence"].data[0].customdata[0]), ["B", 501, 501, 1500]
        )
        self.assertAlmostEqual(
            figures["prevalence"].data[0].x[0], 100 * (250 + 1000 / 1001) / 501
        )
        notices = "\n".join(self.graphics.review_notices(data))
        self.assertIn("first 500 of 501", notices)
        self.assertIn("All samples remain", notices)
        directory = prepare_renderer_bundle(
            inputs, self.work / "bounded large review", top_taxa=1
        )
        manifest = self.graphics.write_review(
            data, figures, directory, top_n=1, context=RENDERER_CONTEXT
        )
        self.assertEqual(manifest["samples_in_table"], 501)
        self.assertEqual(manifest["interactive_sample_limit"], 500)
        self.assertEqual(manifest["static_sample_limit"], 60)
        self.assertIn("first 500 of 501", (directory / "review.html").read_text())
        self.assertIn("first 60 of 501", (directory / "graphics.svg").read_text())
        with (directory / "sample-summary.tsv").open(newline="") as handle:
            self.assertEqual(len(list(csv.DictReader(handle, delimiter="\t"))), 501)

    def executor_request(self):
        spec = importlib.util.spec_from_file_location(
            "tested_notebook_executor",
            ROOT / "workflow/scripts/execute_notebook_review.py",
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        sources = {
            **self.inputs,
            "helper_data": ROOT / "workflow/scripts/notebook_data.py",
            "helper_graphics": ROOT / "workflow/scripts/notebook_graphics.py",
            "template": ROOT / "workflow/notebooks/review.py.ipynb",
            "environment": ROOT / "workflow/envs/notebook.yaml",
        }
        destination = self.work / "previous review"
        destination.mkdir()
        (destination / "previous.txt").write_bytes(b"previous confirmed bundle\n")
        request = SimpleNamespace(
            input=SimpleNamespace(**sources),
            output=SimpleNamespace(review=destination),
            params=SimpleNamespace(top_taxa=2, context=SYNTHETIC_CONTEXT),
            log=SimpleNamespace(log=self.work / "review.log"),
        )
        return module, request, destination

    def test_invalid_export_preserves_previous_bundle_before_any_kernel_start(self):
        module, request, destination = self.executor_request()
        self.inputs["relative"].write_text("#OTU ID\t001\n001\t-0.1\n")
        with patch.object(module, "NotebookClient") as client:
            with self.assertRaises(ValueError):
                module.execute_review(request)
            client.assert_not_called()
        self.assertEqual(
            (destination / "previous.txt").read_bytes(), b"previous confirmed bundle\n"
        )
        self.assertFalse((destination / "review.executed.ipynb").exists())
        self.assertTrue(request.log.log.is_file())

    def test_kernel_failure_handling_never_publishes_success(self):
        module, request, destination = self.executor_request()
        with patch.object(module, "NotebookClient") as client:
            client.return_value.execute.side_effect = RuntimeError(
                "test-only startup refusal; no kernel launched"
            )
            with self.assertRaisesRegex(RuntimeError, "test-only startup refusal"):
                module.execute_review(request)
        self.assertEqual(
            (destination / "previous.txt").read_bytes(), b"previous confirmed bundle\n"
        )
        self.assertFalse((destination / "review.executed.ipynb").exists())
        failed = nbformat.read(
            request.log.log.with_suffix(".failed.ipynb"), as_version=4
        )
        self.assertTrue(
            all(cell.get("execution_count") is None for cell in failed.cells)
        )
        self.assertEqual(list(destination.parent.glob(".notebook-review-*")), [])


class NotebookWorkflowTests(unittest.TestCase):
    def fixture(self, **kwargs):
        fixture = NotebookWorkflowFixture(**kwargs)
        self.addCleanup(fixture.close)
        return fixture

    def test_report_and_archive_inputs_enable_only_the_requested_graphics_layer(self):
        branches = (
            ("DADA2", False, False),
            ("DADA2", True, False),
            ("vsearch", False, False),
            ("vsearch", True, False),
            ("reduced", False, False),
            ("reduced", False, True),
        )
        for mode, longitudinal, bowtie in branches:
            for enabled in (False, True):
                with self.subTest(
                    mode=mode, longitudinal=longitudinal, bowtie=bowtie, enabled=enabled
                ):
                    fixture = self.fixture(
                        mode=mode, enabled=enabled, provide_exports=False
                    )
                    fixture.config.update(longitudinal=longitudinal, bowtie=bowtie)
                    fixture.write_config()
                    result = fixture.run("--dry-run", cores=32)
                    rules = planned_rules(result)
                    self.assertIn("all", rules)
                    self.assertEqual("render_notebook_review" in rules, enabled)
                    for rule in ("snakemake_report", "zip_report"):
                        self.assertEqual(
                            "/notebook-review" in rule_inputs(result, rule), enabled
                        )
                    self.assertFalse(fixture.review.exists())
                    self.assertEqual(fixture.calls(), [])

    def test_explicit_target_uses_supplied_exports_without_scheduling_scientific_work(
        self,
    ):
        for mode in ("DADA2", "vsearch", "reduced"):
            with self.subTest(mode=mode):
                fixture = self.fixture(mode=mode)
                before = {
                    name: sha256(path) for name, path in fixture.notebook_inputs.items()
                }
                result = fixture.run("notebook_review", "--dry-run")
                self.assertEqual(
                    planned_rules(result), {"render_notebook_review", "notebook_review"}
                )
                self.assertEqual(
                    {
                        name: sha256(path)
                        for name, path in fixture.notebook_inputs.items()
                    },
                    before,
                )
                self.assertEqual(fixture.calls(), [])

    def test_native_archive_keeps_the_complete_renderer_bundle_and_exact_bytes(self):
        fixture = self.fixture(enabled=True)
        prepare_renderer_bundle(fixture.notebook_inputs, fixture.review)
        data_module, graphics = production_modules()
        paths = fixture.notebook_inputs
        data = data_module.load_review_data(
            paths["counts"], paths["relative"], paths["metadata"], paths["config"]
        )
        figures = graphics.build_figures(data, top_n=2, context=RENDERER_CONTEXT)
        graphics.write_review(
            data, figures, fixture.review, top_n=2, context=RENDERER_CONTEXT
        )
        wrapper = fixture.work / "Archive notebook fixture.smk"
        wrapper.write_text(
            textwrap.dedent(f"""\
            configfile: "config/config.yaml"

            module pipeline:
                snakefile: {str(ROOT / "workflow/Snakefile")!r}
                config: config

            use rule zip_report from pipeline as archive_notebook_fixture with:
                input:
                    {str(fixture.review)!r},
            """),
            encoding="utf-8",
        )
        target = f"results/{RUN_DATE}/{RUN_DATE}.tar.gz"
        result = fixture.run("--snakefile", wrapper, target)
        self.assertEqual(planned_rules(result), {"archive_notebook_fixture"})
        prefix = f"results/{RUN_DATE}/16S-report/additional/notebook-review"
        with tarfile.open(fixture.work / target) as archive:
            for path in fixture.review.rglob("*"):
                if path.is_file():
                    name = f"{prefix}/{path.relative_to(fixture.review).as_posix()}"
                    self.assertEqual(
                        archive.extractfile(name).read(), path.read_bytes()
                    )
        self.assertFalse((fixture.review / "review.executed.ipynb").exists())
        self.assertEqual(fixture.calls(), [])

    def test_native_report_zip_keeps_directory_html_and_all_portable_links_together(
        self,
    ):
        fixture = self.fixture(enabled=True)
        prepare_renderer_bundle(fixture.notebook_inputs, fixture.review)
        data_module, graphics = production_modules()
        paths = fixture.notebook_inputs
        data = data_module.load_review_data(
            paths["counts"], paths["relative"], paths["metadata"], paths["config"]
        )
        figures = graphics.build_figures(data, top_n=2, context=RENDERER_CONTEXT)
        graphics.write_review(
            data, figures, fixture.review, top_n=2, context=RENDERER_CONTEXT
        )
        target = f"results/{RUN_DATE}/out/report.zip"
        wrapper = fixture.work / "Notebook report fixture.smk"
        wrapper.write_text(
            textwrap.dedent(f"""\
            import os
            configfile: "config/config.yaml"
            SAMPLE_SHEET = "config/pep/sample.tsv"

            def get_date():
                return {RUN_DATE!r}

            include: {str(ROOT / "workflow/rules/notebook.smk")!r}

            rule all:
                default_target: True
                input: {target!r}

            rule package_review:
                input:
                    rules.render_notebook_review.output,
                output:
                    "results/{{date}}/out/report.zip",
                params:
                    snakefile=workflow.main_snakefile,
                    workdir=os.getcwd(),
                    effective_config=lambda wildcards: config,
                log:
                    "native-report-{{date}}.log",
                script:
                    {str(ROOT / "workflow/scripts/snakemake_report.py")!r}
            """),
            encoding="utf-8",
        )
        # Inspect the actual plan before running: this check must never launch
        # a kernel or a scientific tool when given the existing renderer bundle.
        plan = fixture.run("--snakefile", wrapper, "--dry-run", target)
        self.assertEqual(planned_rules(plan), {"package_review"})
        result = fixture.run("--snakefile", wrapper, target, timeout=90)
        self.assertEqual(planned_rules(result), {"package_review"})
        with ZipFile(fixture.work / target) as archive:
            reviews = [
                name for name in archive.namelist() if name.endswith("/review.html")
            ]
            self.assertEqual(len(reviews), 1)
            prefix = reviews[0].rsplit("/", 1)[0]
            references = HTMLReferences()
            references.feed(archive.read(reviews[0]).decode("utf-8"))
            self.assertEqual(references.script_sources, [])
            self.assertNotIn("review.executed.ipynb", references.links)
            for name in (
                "review.ipynb",
                "graphics.png",
                "graphics.svg",
                "options.json",
                "notebook-env.yaml",
                "data/counts.tsv",
                "data/relative.tsv",
                "data/sample-metadata.tsv",
                "data/config.effective.yaml",
                "lib/notebook_data.py",
                "lib/notebook_graphics.py",
                "input-manifest.json",
                "sample-summary.tsv",
                "taxon-summary.tsv",
            ):
                self.assertEqual(
                    archive.read(f"{prefix}/{name}"),
                    (fixture.review / name).read_bytes(),
                )
            for link in references.links:
                if not link.startswith(("https:", "http:", "#")):
                    self.assertIn(f"{prefix}/{link}", archive.namelist())
        self.assertEqual(fixture.calls(), [])


@unittest.skipIf(
    SKIP_KERNEL,
    "Explicit local skip: Jupyter/ZeroMQ startup was refused by this executor; CI must run this test.",
)
class NativeNotebookKernelTests(ReviewAssertions, unittest.TestCase):
    def fixture(self):
        fixture = NotebookWorkflowFixture()
        self.addCleanup(fixture.close)
        return fixture

    def assert_executed(self, notebook):
        code = [cell for cell in notebook.cells if cell.cell_type == "code"]
        self.assertGreaterEqual(len(code), 3)
        for cell in code:
            self.assertIsInstance(cell.execution_count, int)
            self.assertFalse(
                any(output.output_type == "error" for output in cell.outputs)
            )
            self.assertNotIn("snakemake-job-properties", cell.metadata.get("tags", []))
        outputs = [output.get("data", {}) for cell in code for output in cell.outputs]
        plotly = [
            data["application/vnd.plotly.v1+json"]
            for data in outputs
            if "application/vnd.plotly.v1+json" in data
        ]
        self.assertEqual(len(plotly), 3)
        self.assertTrue(all(figure["data"] for figure in plotly))
        self.assertTrue(any(data.get("image/png") for data in outputs))
        self.assertFalse(
            any("<script" in str(data.get("text/html", "")).lower() for data in outputs)
        )

    def test_real_kernel_executes_reuses_and_rebuilds_only_report_settings(self):
        fixture = self.fixture()
        result = fixture.run("notebook_review", timeout=180)
        self.assertEqual(
            planned_rules(result), {"render_notebook_review", "notebook_review"}
        )
        manifest = self.assert_review_outputs(
            fixture.review,
            fixture.notebook_inputs,
            samples=fixture.samples,
            context=SYNTHETIC_CONTEXT,
            executed=True,
        )
        self.assertEqual(manifest["execution"]["status"], "completed")
        self.assertEqual(manifest["execution"]["engine"], "Jupyter nbclient")
        for name, version in (
            ("pandas", "2.3.3"),
            ("plotly", "7.2.0"),
            ("matplotlib", "3.11.2"),
            ("nbformat", "5.11.1"),
            ("nbclient", "0.11.0"),
        ):
            self.assertEqual(manifest["packages"][name], version)
        executed = fixture.review / "review.executed.ipynb"
        self.assert_executed(nbformat.read(executed, as_version=4))
        stamp = executed.stat().st_mtime_ns
        digest = sha256(executed)
        unchanged = fixture.run("notebook_review", timeout=180)
        self.assertNotIn("render_notebook_review", planned_rules(unchanged))
        self.assertEqual(
            (executed.stat().st_mtime_ns, sha256(executed)), (stamp, digest)
        )
        original_tables = {
            key: (sha256(path), path.stat().st_mtime_ns)
            for key, path in fixture.notebook_inputs.items()
            if key != "config"
        }
        original_summary = (fixture.review / "taxon-summary.tsv").read_bytes()
        fixture.config["notebook-top-taxa"] = 3
        fixture.write_config()
        plan = fixture.run("notebook_review", "--dry-run")
        self.assertIn("render_notebook_review", planned_rules(plan))
        self.assertTrue(
            planned_rules(plan)
            <= {"render_notebook_review", "notebook_review", "export_parameters"}
        )
        rerun = fixture.run("notebook_review", timeout=180)
        self.assertTrue(
            planned_rules(rerun)
            <= {"render_notebook_review", "notebook_review", "export_parameters"}
        )
        self.assertEqual(
            json.loads((fixture.review / "input-manifest.json").read_text())[
                "top_taxa"
            ],
            3,
        )
        self.assertEqual(
            (fixture.review / "taxon-summary.tsv").read_bytes(), original_summary
        )
        self.assertEqual(
            {
                key: (sha256(path), path.stat().st_mtime_ns)
                for key, path in fixture.notebook_inputs.items()
                if key != "config"
            },
            original_tables,
        )
        self.assert_executed(nbformat.read(executed, as_version=4))
        self.assertEqual(fixture.calls(), [])
        self.assertEqual(list(fixture.work.rglob("*.qza")), [])
        artifact = os.environ.get("RIBOSNAKE_NOTEBOOK_ARTIFACT_DIR")
        if artifact:
            # Only this actual, successful kernel path may produce the CI demo.
            shutil.copytree(fixture.review, Path(artifact))
            (Path(artifact) / "SYNTHETIC-VERIFICATION.md").write_text(
                "# Completed synthetic notebook verification\n\n"
                "The production Snakemake rule executed this notebook through "
                "Jupyter nbclient. Inputs are explicit synthetic verification "
                "data, not biological results. Input hashes, software versions "
                "and execution status are in input-manifest.json.\n",
                encoding="utf-8",
            )

    def test_portable_source_notebook_executes_from_a_relocated_complete_bundle(self):
        fixture = self.fixture()
        fixture.run("notebook_review", timeout=180)
        temporary = tempfile.TemporaryDirectory(prefix="relocated notebook O'Brien ")
        self.addCleanup(temporary.cleanup)
        destination = Path(temporary.name) / "review copied with data"
        shutil.copytree(fixture.review, destination)
        for name in (
            "review.executed.ipynb",
            "review.html",
            "graphics.png",
            "graphics.svg",
        ):
            (destination / name).unlink()
        notebook = nbformat.read(destination / "review.ipynb", as_version=4)
        client = NotebookClient(
            notebook,
            timeout=60,
            startup_timeout=60,
            kernel_name="python3",
            allow_errors=False,
            resources={"metadata": {"path": str(destination)}},
        )
        client.execute()
        self.assert_executed(notebook)
        nbformat.write(notebook, destination / "manual.executed.ipynb")
        self.assert_review_outputs(
            destination,
            fixture.notebook_inputs,
            samples=fixture.samples,
            context=SYNTHETIC_CONTEXT,
            executed=False,
        )
        self.assertNotIn(str(fixture.work), (destination / "review.ipynb").read_text())


if __name__ == "__main__":
    unittest.main()
