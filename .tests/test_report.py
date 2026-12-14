"""Native report/configuration checks; these fixtures do not run QIIME science."""

import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
import textwrap
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from zipfile import ZipFile

import yaml

ROOT = Path(__file__).resolve().parents[1]
REPORT_SCRIPT = ROOT / "workflow/scripts/snakemake_report.py"
PARAMETER_SCRIPT = ROOT / "workflow/scripts/yaml_to_table.py"


class NativeReportTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory(prefix="ribosnake report fixture ")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.work = self.root / "working directory"
        self.workflow = self.root / "workflow source"
        self.work.mkdir()
        self.workflow.mkdir()
        self.snakefile = self.workflow / "ReportFixture.smk"
        self.report = self.work / "report output/native report.zip"
        self.report.parent.mkdir()
        self.log = self.work / "report log.txt"
        self.expected = {
            "Modus": "DADA2",
            "pepfile": "project data/pep.yaml",
            "scientific": {
                "threshold": 0.97,
                "keep_choice": True,
                "label": "<b>Keep 'quoted' choices & ${HOME}; exact</b>",
                "stages": ["original step", "second step"],
            },
        }
        (self.work / "expected.json").write_text(json.dumps(self.expected))
        (self.work / "default.yaml").write_text(
            yaml.safe_dump({"Modus": "reduced", "removed_default": "must stay absent"})
        )
        overrides = {**self.expected, "Modus": "vsearch"}
        (self.work / "run settings.yaml").write_text(yaml.safe_dump(overrides))
        pep = self.work / "project data"
        pep.mkdir()
        (pep / "pep.yaml").write_text("pep_version: 2.0.0\nsample_table: samples.csv\n")
        (pep / "samples.csv").write_text("sample_name\nfixture\n")
        # A report subprocess must not silently load another workflow profile.
        profile = self.workflow / "profiles/default"
        profile.mkdir(parents=True)
        (profile / "profile.v9+.yaml").write_text(
            "configfile: missing-profile-config.yaml\n"
        )
        evidence_script = self.workflow / "fixture_evidence.py"
        evidence_script.write_text(
            "import json\nfrom pathlib import Path\n"
            "with open('executions.txt', 'a') as counter:\n"
            "    counter.write('fixture executed\\n')\n"
            "Path(snakemake.output[0]).write_text(\n"
            "    json.dumps(snakemake.params.effective_config, sort_keys=True))\n"
        )
        self.snakefile.write_text(
            textwrap.dedent("""\
                import json
                import os
                from pathlib import Path

                configfile: "default.yaml"
                pepfile: config["pepfile"]

                expected = json.loads(Path("expected.json").read_text())
                if config != expected:
                    raise ValueError("Report did not preserve the effective configuration")

                rule all:
                    input:
                        "report output/native report.zip"
                    default_target: True

                rule fixture_evidence:
                    output:
                        report("evidence/" + config["Modus"] + " data.txt", category="Fixture")
                    params:
                        effective_config=lambda wildcards: config,
                    script:
                        EVIDENCE_SCRIPT

                rule export_parameters:
                    input:
                        configfiles=workflow.configfiles,
                    output:
                        html=report("parameter summary.html", category="Parameters"),
                        config=report("config.effective.yaml", category="Parameters"),
                    params:
                        effective_config=lambda wildcards: config,
                    log:
                        "parameters.log"
                    script:
                        PARAMETER_SCRIPT

                rule snakemake_report:
                    input:
                        "evidence/" + config["Modus"] + " data.txt",
                        "parameter summary.html",
                        "config.effective.yaml",
                    output:
                        "report output/native report.zip",
                    params:
                        snakefile=workflow.main_snakefile,
                        workdir=os.getcwd(),
                        effective_config=lambda wildcards: config,
                    log:
                        "report log.txt",
                    script:
                        REPORT_SCRIPT
                """)
            .replace("PARAMETER_SCRIPT", repr(str(PARAMETER_SCRIPT)))
            .replace("REPORT_SCRIPT", repr(str(REPORT_SCRIPT)))
            .replace("EVIDENCE_SCRIPT", repr(str(evidence_script)))
        )

    def run_workflow(self):
        return subprocess.run(
            [
                sys.executable,
                "-m",
                "snakemake",
                "--snakefile",
                str(self.snakefile),
                "--directory",
                str(self.work),
                "--cores",
                "1",
                "--profile",
                "none",
                "--workflow-profile",
                "none",
                "--configfile",
                str(self.work / "run settings.yaml"),
                "--replace-workflow-config",
                "--config",
                "Modus=DADA2",
            ],
            capture_output=True,
            text=True,
            timeout=90,
        )

    def test_native_report_keeps_effective_config_paths_and_resume(self):
        result = self.run_workflow()
        log = self.log.read_text() if self.log.exists() else ""
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr + log)
        self.assertTrue(self.report.is_file())
        self.assertEqual(
            (self.work / "executions.txt").read_text(), "fixture executed\n"
        )
        summary = (self.work / "parameter summary.html").read_text()
        self.assertIn("DADA2", summary)
        self.assertNotIn("must stay absent", summary)
        self.assertIn("0.97", summary)
        self.assertIn("Effective value", summary)
        self.assertIn("&lt;b&gt;", summary)
        self.assertIn("&amp;", summary)
        self.assertNotIn("<b>", summary)
        self.assertNotIn("<script", summary)
        effective_yaml = (self.work / "config.effective.yaml").read_bytes()
        self.assertEqual(yaml.safe_load(effective_yaml), self.expected)
        with ZipFile(self.report) as archive:
            payloads = [
                archive.read(name)
                for name in archive.namelist()
                if name.endswith("DADA2 data.txt")
            ]
            self.assertEqual(len(payloads), 1)
            self.assertEqual(json.loads(payloads[0]), self.expected)
            self.assertTrue(
                any(name.endswith("report.html") for name in archive.namelist())
            )
            self.assertTrue(
                any(
                    name.endswith("parameter summary.html")
                    for name in archive.namelist()
                )
            )
            archived_configs = [
                archive.read(name)
                for name in archive.namelist()
                if name.endswith("config.effective.yaml")
            ]
            self.assertEqual(archived_configs, [effective_yaml])
        before = self.report.stat().st_mtime_ns
        resumed = self.run_workflow()
        self.assertEqual(resumed.returncode, 0, resumed.stdout + resumed.stderr)
        self.assertEqual(
            (self.work / "executions.txt").read_text(), "fixture executed\n"
        )
        self.assertEqual(self.report.stat().st_mtime_ns, before)

    def test_report_refuses_missing_results_without_executing_workflow(self):
        spec = importlib.util.spec_from_file_location(
            "ribosnake_report_fixture", REPORT_SCRIPT
        )
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        request = SimpleNamespace(
            params=SimpleNamespace(
                snakefile=str(self.snakefile),
                workdir=str(self.work),
                effective_config=self.expected,
            ),
            output=[str(self.report)],
            log=[str(self.log)],
        )
        snapshots = []

        def temporary_snapshot(*args, **kwargs):
            temporary = TemporaryDirectory(*args, **kwargs)
            snapshots.append(Path(temporary.name))
            return temporary

        with patch.object(module, "TemporaryDirectory", side_effect=temporary_snapshot):
            with self.assertRaises(subprocess.CalledProcessError):
                module.render_report(request)
        self.assertFalse((self.work / "executions.txt").exists())
        self.assertFalse(self.report.exists())
        self.assertIn("does not exist", self.log.read_text())
        self.assertTrue(snapshots)
        self.assertTrue(all(not path.exists() for path in snapshots))


class NativeArchiveTests(unittest.TestCase):
    def test_archive_payload_layout_export_and_logs_survive_all_branches(self):
        from runner_test_support import WorkflowFixture

        native = str(Path(sys.executable).with_name("snakemake"))
        for mode, bowtie in [
            ("DADA2", False),
            ("vsearch", False),
            ("reduced", False),
            ("reduced", True),
        ]:
            with self.subTest(mode=mode, bowtie=bowtie), patch.dict(
                os.environ, {"RIBOSNAKE_SNAKEMAKE": native}
            ):
                fixture = WorkflowFixture(mode=mode)
                self.addCleanup(fixture.close)
                fixture.config["bowtie"] = bowtie
                fixture.write_config()
                sources = fixture.work / "archive source O'Brien"
                sources.mkdir()
                table = sources / "feature table.txt"
                table.write_bytes(b"bounded archive fixture\n")
                directory = sources / "nested directory"
                directory.mkdir()
                (directory / "binary payload.bin").write_bytes(b"\x00exact\xff\n")
                report = sources / "report.zip"
                with ZipFile(report, "w") as archive:
                    archive.writestr("report.html", "Native archive fixture only")
                original_report = report.read_bytes()
                source_log = fixture.work / "logs" / fixture.date / "source job.log"
                source_log.parent.mkdir(parents=True)
                source_log.write_bytes(b"original execution log\n")
                wrapper = fixture.work / "ArchiveFixture.smk"
                wrapper.write_text(
                    textwrap.dedent("""\
                        configfile: "config/config.yaml"

                        module ribosnake:
                            snakefile: SOURCE_SNAKEFILE
                            config: config

                        use rule export_parameters from ribosnake as parameters_fixture

                        use rule zip_report from ribosnake as archive_fixture with:
                            input:
                                TABLE_INPUT,
                                DIRECTORY_INPUT,
                                EFFECTIVE_HTML,
                                EFFECTIVE_YAML,
                                report=REPORT_INPUT,

                        use rule concatenate_logs from ribosnake as logs_fixture
                        """)
                    .replace("SOURCE_SNAKEFILE", repr(str(ROOT / "workflow/Snakefile")))
                    .replace("TABLE_INPUT", repr(str(table)))
                    .replace("DIRECTORY_INPUT", repr(str(directory)))
                    .replace(
                        "EFFECTIVE_HTML",
                        repr(f"results/{fixture.date}/out/config_parameters.html"),
                    )
                    .replace(
                        "EFFECTIVE_YAML",
                        repr(f"results/{fixture.date}/out/config.effective.yaml"),
                    )
                    .replace("REPORT_INPUT", repr(str(report)))
                )
                arguments = [
                    "--snakefile",
                    str(wrapper),
                    "--profile",
                    "none",
                    "--workflow-profile",
                    "none",
                    f"logs/{fixture.date}_logs.tar.gz",
                    "--config",
                    "adapter1=ACGT",
                ]
                fixture.run(*arguments)
                produced = (
                    fixture.work / "results" / fixture.date / f"{fixture.date}.tar.gz"
                )
                effective_yaml = produced.parent / "out/config.effective.yaml"
                effective_html = produced.parent / "out/config_parameters.html"
                self.assertEqual(
                    yaml.safe_load(effective_yaml.read_bytes())["adapter1"], "ACGT"
                )
                self.assertIn("ACGT", effective_html.read_text())
                prefix = f"results/{fixture.date}/16S-report"
                with tarfile.open(produced) as archive:
                    expected = {
                        f"{prefix}/additional/feature table.txt": table.read_bytes(),
                        f"{prefix}/additional/nested directory/binary payload.bin": b"\x00exact\xff\n",
                        f"{prefix}/report.zip": original_report,
                        f"{prefix}/additional/config.effective.yaml": effective_yaml.read_bytes(),
                        f"{prefix}/additional/config_parameters.html": effective_html.read_bytes(),
                    }
                    actual = {
                        member.name: archive.extractfile(member).read()
                        for member in archive.getmembers()
                        if member.isfile()
                    }
                    self.assertEqual(actual, expected)
                published = fixture.work / "published results" / produced.name
                self.assertEqual(published.read_bytes(), produced.read_bytes())
                self.assertFalse((produced.parent / "16S-report").exists())
                self.assertEqual(source_log.read_bytes(), b"original execution log\n")
                with tarfile.open(
                    fixture.work / "logs" / f"{fixture.date}_logs.tar.gz"
                ) as archive:
                    self.assertEqual(
                        archive.extractfile(
                            f"logs/{fixture.date}/source job.log"
                        ).read(),
                        b"original execution log\n",
                    )
                before = produced.stat().st_mtime_ns
                fixture.run(*arguments)
                self.assertEqual(produced.stat().st_mtime_ns, before)
                self.assertEqual(fixture.calls(), [])


if __name__ == "__main__":
    unittest.main()
