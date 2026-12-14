"""Runner migration contracts, separate from scientific-runtime acceptance.

These tests build the real production DAG, run the real metadata/gzip steps,
and exercise selected production shell rules with an explicit mock QIIME
executable. The mock records argv and failure/restart behavior; its outputs
are NOT QIIME artifacts and establish no biological result equivalence.
"""

import copy
import csv
import gzip
import os
from pathlib import Path
import re
import shutil
import unittest

from runner_test_support import PAIRED, RUN_DATE, SINGLE, WorkflowFixture


def planned_rules(result):
    return set(
        re.findall(r"(?m)^\s*(?:local)?rule ([A-Za-z0-9_]+):\s*$", result.stdout)
    )


class NativeRunnerTests(unittest.TestCase):
    def fixture(self, **kwargs):
        fixture = WorkflowFixture(**kwargs)
        self.addCleanup(fixture.close)
        return fixture

    def assert_rejected_before_tools(self, fixture, pattern, *args):
        result = fixture.run(*args, expected=None)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertRegex(result.stdout, pattern)
        self.assertEqual(fixture.calls(), [])
        return result

    def test_default_dag_reaches_archives_reports_and_each_supported_method(self):
        cases = [
            ("DADA2", PAIRED),
            ("vsearch", PAIRED),
            ("reduced", PAIRED),
            ("DADA2", SINGLE),
        ]
        for mode, datatype in cases:
            with self.subTest(mode=mode, datatype=datatype):
                fixture = self.fixture(mode=mode, datatype=datatype)
                result = fixture.run("--dry-run", cores=32)
                rules = planned_rules(result)
                self.assertTrue(
                    {
                        "all",
                        "read_samples",
                        "validate_metadata",
                        "snakemake_report",
                        "zip_report",
                        "concatenate_logs",
                    }
                    <= rules,
                    result.stdout,
                )
                self.assertIn(f"results/{RUN_DATE}/{RUN_DATE}.tar.gz", result.stdout)
                self.assertIn(f"logs/{RUN_DATE}_logs.tar.gz", result.stdout)
                self.assertIn(
                    f"results/archive-indicator/{RUN_DATE}.archived", result.stdout
                )
                if mode == "DADA2":
                    self.assertIn("dada2", rules)
                    self.assertTrue(
                        {
                            "trim_paired",
                            "join_ends",
                            "de_novo_clustering",
                            "chimera_filtering",
                        }.isdisjoint(rules)
                    )
                else:
                    self.assertTrue(
                        {
                            "trim_paired",
                            "join_ends",
                            "fastq_score",
                            "de_novo_clustering",
                            "chimera_filtering",
                        }
                        <= rules
                    )
                    self.assertNotIn("dada2", rules)
                self.assertFalse(
                    (fixture.work / "results").exists(),
                    "A DAG test must not execute a scientific step",
                )
                self.assertEqual(fixture.calls(), [])

    def test_paired_bowtie_dags_remain_available_and_unsupported_single_end_paths_fail_early(
        self,
    ):
        for mode in ("DADA2", "vsearch", "reduced"):
            with self.subTest(mode=mode, bowtie="paired"):
                fixture = self.fixture(mode=mode)
                fixture.config["bowtie"] = True
                fixture.write_config()
                rules = planned_rules(fixture.run("--dry-run", cores=32))
                self.assertIn("read_samples", rules)
                self.assertIn("filter_unmapped", rules)
                self.assertIn("all", rules)
        for mode, bowtie in (("vsearch", False), ("reduced", False), ("DADA2", True)):
            with self.subTest(mode=mode, datatype=SINGLE, bowtie=bowtie):
                fixture = self.fixture(mode=mode, datatype=SINGLE)
                fixture.config["bowtie"] = bowtie
                fixture.write_config()
                self.assert_rejected_before_tools(
                    fixture, r"(?i)single.end", "--dry-run"
                )

    def test_invalid_configuration_and_run_identifier_fail_before_tools(self):
        cases = [
            ("Modus", "unrecognised"),
            ("datatype", "FASTQ"),
            ("threads", 0),
            ("testing", "false"),
            (("classification", "perc-identity"), 1.5),
        ]
        for key, value in cases:
            with self.subTest(key=key, value=value):
                fixture = self.fixture()
                if isinstance(key, tuple):
                    fixture.config[key[0]][key[1]] = value
                else:
                    fixture.config[key] = value
                fixture.write_config()
                self.assert_rejected_before_tools(
                    fixture,
                    r"(?i)(validat|schema|must|not one of|less than|greater than)",
                    "--dry-run",
                )
        fixture = self.fixture()
        for row in fixture.metadata_rows[2:]:
            row[1] = "run/other"
        fixture.write_rows(fixture.metadata, fixture.metadata_rows)
        self.assert_rejected_before_tools(fixture, r"run_date", "--dry-run")

    def test_sample_correspondence_blank_paths_and_missing_read_inputs_fail_before_tools(
        self,
    ):
        for kind in (
            "different-sample",
            "duplicate",
            "blank-path",
            "missing-file",
            "extra-file",
            "stale-sheet",
            "different-mate-prefix",
            "id-not-first-sheet",
            "id-not-first-info",
        ):
            with self.subTest(kind=kind):
                fixture = self.fixture()
                if kind == "different-sample":
                    fixture.info_rows[-1][0] = "AnotherSample"
                elif kind == "duplicate":
                    fixture.info_rows[-1][0] = fixture.info_rows[1][0]
                elif kind == "blank-path":
                    fixture.info_rows[1][2] = " "
                elif kind == "missing-file":
                    fixture.read_paths[0].unlink()
                elif kind == "extra-file":
                    shutil.copyfile(
                        fixture.read_paths[0],
                        fixture.read_paths[0].with_name("Other_9_L001_R1_001.fastq.gz"),
                    )
                elif kind == "stale-sheet":
                    fixture.sheet_rows[2][2] = "Changed group"
                    fixture.write_rows(
                        fixture.sample_sheet, fixture.sheet_rows, delimiter="\t"
                    )
                elif kind == "different-mate-prefix":
                    fixture.info_rows[1][3] = fixture.info_rows[1][3].replace(
                        "_1_L001_", "_9_L001_"
                    )
                elif kind == "id-not-first-sheet":
                    fixture.sheet_rows = [
                        row[1:2] + row[:1] + row[2:] for row in fixture.sheet_rows
                    ]
                    fixture.write_rows(
                        fixture.sample_sheet, fixture.sheet_rows, delimiter="\t"
                    )
                else:
                    fixture.info_rows = [
                        row[1:2] + row[:1] + row[2:] for row in fixture.info_rows
                    ]
                fixture.write_rows(fixture.sample_info, fixture.info_rows)
                self.assert_rejected_before_tools(
                    fixture,
                    r"(?i)(sample|blank|missing input|undeclared|FASTQ)",
                    "--dry-run",
                    f"results/{RUN_DATE}/out/table-cluster-lengthfilter.qza",
                )

    def test_native_data_prep_bootstraps_custom_paths_and_rebuilds_complete_tables_deterministically(
        self,
    ):
        fixture = self.fixture(prepared=False)
        fixture.config["sample-sheet"] = "project metadata/custom samples.tsv"
        fixture.config["sample-info"] = "project metadata/custom reads.csv"
        # Source metadata need not put sample_name first. QIIME's generated
        # table and the read inventory must still put sample-ID first.
        fixture.metadata_rows = [
            row[1:3] + row[:1] + row[3:] for row in fixture.metadata_rows
        ]
        fixture.write_rows(fixture.metadata, fixture.metadata_rows)
        fixture.write_config()
        sheet = fixture.work / fixture.config["sample-sheet"]
        info = fixture.work / fixture.config["sample-info"]
        fixture.run("data_prep")
        first = (sheet.read_bytes(), info.read_bytes())
        self.assertEqual(sheet.read_text().splitlines()[0].split("\t")[0], "sample-ID")
        with info.open(newline="") as handle:
            reader = csv.DictReader(handle)
            rows = list(reader)
            self.assertEqual(reader.fieldnames[0], "sample-ID")
        self.assertEqual([row["sample-ID"] for row in rows], list(fixture.samples))
        for row in rows:
            for name in ("path1", "path2"):
                staged = fixture.work / row[name]
                original = fixture.work / "incoming reads" / staged.name
                self.assertEqual(staged.read_bytes(), original.read_bytes())
        mtimes = {path: path.stat().st_mtime_ns for path in fixture.read_paths}
        info.unlink()
        fixture.run("data_prep", env={"PYTHONHASHSEED": "723"})
        self.assertEqual((sheet.read_bytes(), info.read_bytes()), first)
        self.assertEqual(
            {path: path.stat().st_mtime_ns for path in fixture.read_paths}, mtimes
        )
        fixture.run("data_prep")
        self.assertEqual((sheet.read_bytes(), info.read_bytes()), first)
        self.assertEqual(
            fixture.calls(),
            [],
            "Data preparation is the actual Python script, without QIIME",
        )
        result = fixture.run("--dry-run", cores=32)
        self.assertIn("all", planned_rules(result))

    def test_native_data_prep_refuses_missing_mates_and_conflicting_staged_content(
        self,
    ):
        missing = self.fixture(prepared=False)
        next((missing.work / "incoming reads").glob("*_R2_001.fastq.gz")).unlink()
        result = missing.run("data_prep", expected=None)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("Missing FASTQs", result.stdout)
        self.assertFalse(missing.sample_info.exists())
        self.assertEqual(missing.calls(), [])

        mismatched = self.fixture(prepared=False)
        mate = next(
            (mismatched.work / "incoming reads").glob("*_1_L001_R2_001.fastq.gz")
        )
        mate.rename(mate.with_name(mate.name.replace("_1_L001_", "_9_L001_")))
        result = mismatched.run("data_prep", expected=None)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertRegex(
            result.stdout, r"(?i)(paired.*prefix|mate.*prefix|same.*prefix)"
        )
        self.assertFalse(mismatched.sample_info.exists())
        self.assertEqual(
            list((mismatched.work / "reads staged" / RUN_DATE).glob("*.fastq.gz")), []
        )
        self.assertEqual(mismatched.calls(), [])

        conflict = self.fixture(prepared=False)
        conflict.run("data_prep")
        kept = conflict.read_paths[0]
        stat = kept.stat()
        changed = bytearray(kept.read_bytes())
        changed[4] ^= 1  # Valid gzip timestamp change; same length, different bytes.
        kept.write_bytes(changed)
        os.utime(kept, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        self.assertEqual(kept.stat().st_size, stat.st_size)
        self.assertEqual(kept.stat().st_mtime_ns, stat.st_mtime_ns)
        before = kept.read_bytes()
        result = conflict.run("data_prep", "--forcerun", "data_prep", expected=None)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("Staged FASTQ differs", result.stdout)
        self.assertEqual(
            kept.read_bytes(),
            before,
            "A conflicting existing file must not be overwritten",
        )

    def test_actual_gzip_step_uses_only_the_named_archive(self):
        fixture = self.fixture()
        fasta = b">fixture sequence\nACGTACGT\n"
        archive = fixture.work / "resources/ref-genome.fna.gz"
        archive.write_bytes(gzip.compress(fasta, mtime=0))
        fixture.run("--notemp", "resources/ref-genome.fna")
        self.assertEqual(
            (fixture.work / "resources/ref-genome.fna").read_bytes(), fasta
        )
        self.assertTrue((fixture.work / "results/validate_metadata.ok").is_file())
        self.assertEqual(fixture.calls(), [])

    def test_mock_tool_receives_exact_import_and_dada2_semantics_for_both_supported_read_types(
        self,
    ):
        for datatype in (PAIRED, SINGLE):
            with self.subTest(datatype=datatype):
                fixture = self.fixture(datatype=datatype)
                target = f"results/{RUN_DATE}/out/table-cluster-lengthfilter.qza"
                fixture.run(target)
                calls = fixture.calls()
                expected_stage = (
                    "dada2 denoise-paired"
                    if datatype == PAIRED
                    else "dada2 denoise-single"
                )
                self.assertEqual(
                    [call["stage"] for call in calls], ["tools import", expected_stage]
                )
                self.assertEqual(calls[0]["options"]["--type"], datatype)
                self.assertEqual(
                    calls[0]["options"]["--input-path"], f"reads staged/{RUN_DATE}"
                )
                self.assertEqual(
                    calls[0]["options"]["--input-format"],
                    "CasavaOneEightSingleLanePerSampleDirFmt",
                )
                options = calls[1]["options"]
                expected = {
                    "--p-trunc-q": "5",
                    "--p-chimera-method": "consensus",
                    "--p-pooling-method": "independent",
                    "--p-min-fold-parent-over-abundance": "1.0",
                    "--p-n-reads-learn": "1000000",
                    "--p-n-threads": "2",
                }
                if datatype == PAIRED:
                    expected.update(
                        {
                            "--p-trunc-len-f": "240",
                            "--p-trunc-len-r": "240",
                            "--p-trim-left-f": "10",
                            "--p-trim-left-r": "10",
                            "--p-max-ee-f": "2.0",
                            "--p-max-ee-r": "2.0",
                            "--p-min-overlap": "12",
                        }
                    )
                else:
                    expected.update(
                        {
                            "--p-trunc-len": "240",
                            "--p-trim-left": "10",
                            "--p-max-ee": "2.0",
                        }
                    )
                self.assertEqual(
                    {
                        key: value
                        for key, value in options.items()
                        if key.startswith("--p-")
                    },
                    expected,
                )
                self.assertEqual(
                    options["--i-demultiplexed-seqs"],
                    f"results/{RUN_DATE}/out/demux-paired-end.qza",
                )
                self.assertTrue(
                    (fixture.work / target)
                    .read_text()
                    .startswith("MOCK OUTPUT; NOT A QIIME ARTIFACT")
                )

    def test_mock_tool_preserves_paired_trimming_joining_and_quality_filter_semantics(
        self,
    ):
        for mode in ("vsearch", "reduced"):
            with self.subTest(mode=mode):
                fixture = self.fixture(mode=mode)
                fixture.run(f"results/{RUN_DATE}/out/demux-joined-filtered.qza")
                calls = fixture.calls()
                self.assertEqual(
                    [call["stage"] for call in calls],
                    [
                        "tools import",
                        "cutadapt trim-paired",
                        "vsearch merge-pairs",
                        "quality-filter q-score",
                    ],
                )
                self.assertEqual(
                    {
                        key: value
                        for key, value in calls[1]["options"].items()
                        if key.startswith("--p-")
                    },
                    {
                        "--p-cores": "2",
                        "--p-adapter-f": "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
                        "--p-front-f": "CCTACGGGNGGCWGCAG",
                        "--p-front-r": "GACTACHVGGGTATCTAATCC",
                        "--p-adapter-r": "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG",
                        "--p-error-rate": "0.1",
                        "--p-times": "2",
                        "--p-overlap": "5",
                        "--p-minimum-length": "8",
                    },
                )
                self.assertEqual(
                    {
                        key: value
                        for key, value in calls[2]["options"].items()
                        if key.startswith("--p-")
                    },
                    {
                        "--p-minovlen": "30",
                        "--p-minlen": "1",
                        "--p-maxdiffs": "10",
                        "--p-threads": "2",
                    },
                )
                self.assertIn("--p-allowmergestagger", calls[2]["flags"])
                self.assertEqual(
                    {
                        key: value
                        for key, value in calls[3]["options"].items()
                        if key.startswith("--p-")
                    },
                    {
                        "--p-min-quality": "20",
                        "--p-min-length-fraction": "0.75",
                        "--p-max-ambiguous": "50",
                    },
                )

    def test_native_reuse_parameter_and_input_invalidation_with_mock_tools(self):
        fixture = self.fixture()
        target = f"results/{RUN_DATE}/out/table-cluster-lengthfilter.qza"
        fixture.run(target)
        initial = fixture.calls()
        fixture.run(target)
        self.assertEqual(
            fixture.calls(),
            initial,
            "An unchanged successful target must not execute tools again",
        )
        fixture.config["dada2-paired"]["trunc-len-f"] = 200
        fixture.write_config()
        fixture.run(target)
        changed = fixture.calls()
        self.assertGreater(len(changed), len(initial))
        self.assertEqual(changed[-1]["options"]["--p-trunc-len-f"], "200")
        read = fixture.read_paths[0]
        content = gzip.decompress(read.read_bytes())
        sequence = content.index(b"\n") + 1
        changed_base = b"C" if content[sequence : sequence + 1] == b"A" else b"A"
        read.write_bytes(
            gzip.compress(
                content[:sequence] + changed_base + content[sequence + 1 :], mtime=0
            )
        )
        fixture.run(target)
        after = fixture.calls()[len(changed) :]
        self.assertEqual(
            [row["stage"] for row in after], ["tools import", "dada2 denoise-paired"]
        )
        fixture.run(target)
        self.assertEqual(fixture.calls(), changed + after)

    def test_native_failed_tool_resumes_in_a_new_process_without_reimporting_completed_input(
        self,
    ):
        fixture = self.fixture()
        target = f"results/{RUN_DATE}/out/table-cluster-lengthfilter.qza"
        fixture.fail_once.write_text("dada2 denoise-paired", encoding="utf-8")
        result = fixture.run(target, expected=None)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertFalse(
            (fixture.work / target).exists(),
            "Snakemake must remove the failed partial output",
        )
        self.assertEqual(
            [row["stage"] for row in fixture.calls()],
            ["tools import", "dada2 denoise-paired"],
        )
        fixture.run("--rerun-incomplete", target)
        self.assertEqual(
            [row["stage"] for row in fixture.calls()],
            ["tools import", "dada2 denoise-paired", "dada2 denoise-paired"],
        )
        self.assertTrue(
            (fixture.work / target)
            .read_text()
            .startswith("MOCK OUTPUT; NOT A QIIME ARTIFACT")
        )
        fixture.run(target)
        self.assertEqual(len(fixture.calls()), 3)

    def test_insufficient_cpu_allocation_fails_before_tools_without_changing_the_method(
        self,
    ):
        fixture = self.fixture()
        target = f"results/{RUN_DATE}/out/table-cluster-lengthfilter.qza"
        before = copy.deepcopy(fixture.config["dada2-paired"])
        for cores, overrides in (
            (1, ()),
            (2, ("--max-threads", "1")),
            (2, ("--set-threads", "dada2=1")),
        ):
            with self.subTest(cores=cores, overrides=overrides):
                result = fixture.run(
                    target, "--dry-run", *overrides, cores=cores, expected=None
                )
                self.assertNotEqual(result.returncode, 0, result.stdout)
                self.assertRegex(
                    result.stdout, r"(?i)(requests 2 CPUs|allocation|increase --cores)"
                )
        result = fixture.run(target, "--dry-run", "--set-threads", "dada2=4", cores=4)
        self.assertRegex(result.stdout, r"--p-n-threads\s+2(?:\s|$)")
        self.assertEqual(fixture.calls(), [])
        self.assertEqual(fixture.config["dada2-paired"], before)


if __name__ == "__main__":
    unittest.main()
