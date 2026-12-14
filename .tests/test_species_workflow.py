"""Native species workflow contracts using explicit synthetic sequence exports.

The primer command test records argv with the existing labelled QIIME mock.
Resolver/report tests use hand-authored exports and remove that executable.
These checks do not execute QIIME biology or establish assay performance.
"""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import re
import tarfile
import textwrap
import unittest
from zipfile import ZipFile

from runner_test_support import PAIRED, ROOT, RUN_DATE, SINGLE, WorkflowFixture


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def planned_rules(result):
    return set(re.findall(r"(?m)^\s*(?:local)?rule ([A-Za-z0-9_]+):\s*$", result.stdout))


def rule_inputs(result, name):
    match = re.search(rf"(?m)^\s*(?:local)?rule {name}:\n\s+input: (.*)$", result.stdout)
    if not match:
        raise AssertionError(f"No input listing for {name}:\n{result.stdout}")
    return match.group(1)


class SpeciesFixture(WorkflowFixture):
    """Independent, bounded exact-match fixture with no biological claim."""

    def __init__(
        self, *, mode="DADA2", datatype=PAIRED, enabled=True,
        provide_exports=False, science_mock=False,
    ):
        super().__init__(mode=mode, datatype=datatype)
        if not science_mock:
            (self.work / "test tools/qiime").unlink()
        reference_dir = self.work / "reference bundle O'Brien"
        reference_dir.mkdir()
        self.reference_fasta = reference_dir / "references.fasta"
        self.reference_taxonomy = reference_dir / "taxonomy.tsv"
        self.manifest_path = reference_dir / "manifest.json"
        sequence = "ACGT" * 105
        self.reference_fasta.write_text(f">ref-A\n{sequence}\n", encoding="utf-8")
        self.reference_taxonomy.write_text(
            "reference_id\tspecies\tsource_url\trecord_status\n"
            "ref-A\tExample species\thttps://example.invalid/ref-A\treviewed\n",
            encoding="utf-8",
        )
        self.manifest = {
            "schema_version": 1,
            "reference_id": "synthetic-workflow-fixture",
            "release": "test-only",
            "assay": {
                "id": "16S-V3V4-341F-805R",
                "forward_primer": "CCTACGGGNGGCWGCAG",
                "reverse_primer": "GACTACHVGGGTATCTAATCC",
                "sequence_region": "primer-excluded-merged",
                "orientation": "forward",
                "min_length": 400,
                "max_length": 470,
            },
            "reference_fasta_sha256": sha256(self.reference_fasta),
            "reference_taxonomy_sha256": sha256(self.reference_taxonomy),
            "coverage": {
                "status": "bounded_panel",
                "description": "Synthetic workflow contract test only",
                "evidence_uri": "https://example.invalid/synthetic-fixture",
            },
            "validations": [],
        }
        self.write_manifest()
        self.config["species-evidence"] = {
            "enabled": enabled,
            "reference-fasta": str(self.reference_fasta),
            "reference-taxonomy": str(self.reference_taxonomy),
            "manifest": str(self.manifest_path),
        }
        if enabled:
            self.config["dada2-paired"]["trim-left-f"] = 0
            self.config["dada2-paired"]["trim-left-r"] = 0
        self.write_config()
        self.evidence = self.work / f"results/{RUN_DATE}/visual/report/species-evidence"
        self.sequences = self.work / (
            f"results/{RUN_DATE}/out/species-evidence-inputs/sequences/dna-sequences.fasta"
        )
        self.counts = self.work / f"results/{RUN_DATE}/out/species-evidence-inputs/feature-counts.tsv"
        if provide_exports:
            self.sequences.parent.mkdir(parents=True, exist_ok=True)
            self.sequences.write_text(f">ASV1\n{sequence}\n", encoding="utf-8")
            self.counts.write_text(
                "# Constructed from biom file\n#OTU ID\t"
                + "\t".join(self.samples)
                + "\nASV1\t3.0\t0.0\t0.0\t0.0\n",
                encoding="utf-8",
            )

    def write_manifest(self):
        self.manifest_path.write_text(json.dumps(self.manifest, indent=2) + "\n", encoding="utf-8")


class SpeciesWorkflowTests(unittest.TestCase):
    def fixture(self, **kwargs):
        fixture = SpeciesFixture(**kwargs)
        self.addCleanup(fixture.close)
        return fixture

    def test_disabled_feature_keeps_original_dada2_inputs_and_requires_explicit_opt_in(self):
        for datatype in (PAIRED, SINGLE):
            with self.subTest(datatype=datatype):
                fixture = self.fixture(enabled=False, datatype=datatype)
                result = fixture.run("--dry-run", cores=32)
                self.assertIn(f"results/{RUN_DATE}/out/demux-paired-end.qza", rule_inputs(result, "dada2"))
                self.assertTrue(
                    {"species_trim_primers", "species_export_inputs", "classify_species_evidence"}
                    .isdisjoint(planned_rules(result))
                )
                for name in ("snakemake_report", "zip_report"):
                    self.assertNotIn("/species-evidence", rule_inputs(result, name))
                refused = fixture.run("species_evidence", "--dry-run", expected=None)
                self.assertNotEqual(refused.returncode, 0)
                self.assertIn("requires species-evidence.enabled: true", refused.stdout)
                self.assertEqual(fixture.calls(), [])

    def test_enabled_dada2_graph_binds_primer_removal_references_reports_and_archives(self):
        for longitudinal, bowtie in ((False, False), (True, False), (False, True), (True, True)):
            with self.subTest(longitudinal=longitudinal, bowtie=bowtie):
                fixture = self.fixture()
                fixture.config.update(longitudinal=longitudinal, bowtie=bowtie)
                fixture.write_config()
                result = fixture.run("--dry-run", cores=32)
                self.assertTrue(
                    {"species_trim_primers", "species_export_inputs", "classify_species_evidence"}
                    <= planned_rules(result)
                )
                self.assertEqual(
                    rule_inputs(result, "dada2"),
                    f"results/{RUN_DATE}/out/species-primer-trimmed.qza",
                )
                for path in (fixture.reference_fasta, fixture.reference_taxonomy, fixture.manifest_path):
                    self.assertIn(str(path), rule_inputs(result, "classify_species_evidence"))
                self.assertIn(fixture.config["metadata"], rule_inputs(result, "classify_species_evidence"))
                for name in ("snakemake_report", "zip_report"):
                    self.assertIn(f"results/{RUN_DATE}/visual/report/species-evidence", rule_inputs(result, name))
                self.assertFalse(fixture.evidence.exists())
                self.assertEqual(fixture.calls(), [])

    def test_enabled_workflow_passes_native_lint(self):
        fixture = self.fixture()
        fixture.run("--lint")
        self.assertEqual(fixture.calls(), [])

    def test_invalid_mode_primers_trimming_and_reference_config_fail_before_tools(self):
        cases = [
            ("vsearch", PAIRED, None, None, "requires Modus: DADA2"),
            ("reduced", PAIRED, None, None, "requires Modus: DADA2"),
            ("DADA2", SINGLE, None, None, "requires paired-end"),
            ("DADA2", PAIRED, ("primertrimming", "forward"), "ACGT", "341F/805R primers"),
            ("DADA2", PAIRED, ("primertrimming", "reverse"), "ACGT", "341F/805R primers"),
            ("DADA2", PAIRED, ("dada2-paired", "trim-left-f"), 10, "trim-left-f and trim-left-r to 0"),
            ("DADA2", PAIRED, ("dada2-paired", "trim-left-r"), 10, "trim-left-f and trim-left-r to 0"),
            ("DADA2", PAIRED, ("species-evidence", "enabled"), "true", "not of type 'boolean'"),
            ("DADA2", PAIRED, ("species-evidence", "manifest"), None, "manifest"),
        ]
        for mode, datatype, key, value, message in cases:
            with self.subTest(mode=mode, datatype=datatype, key=key, value=value):
                fixture = self.fixture(mode=mode, datatype=datatype)
                if key:
                    if value is None:
                        del fixture.config[key[0]][key[1]]
                    else:
                        fixture.config[key[0]][key[1]] = value
                fixture.write_config()
                result = fixture.run("species_evidence", "--dry-run", expected=None)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(message, result.stdout)
                self.assertEqual(fixture.calls(), [])
                self.assertFalse(fixture.evidence.exists())

    def test_mock_command_requires_both_anchored_primers_before_unchanged_dada2_options(self):
        fixture = self.fixture(science_mock=True)
        expected_dada2 = copy.deepcopy(fixture.config["dada2-paired"])
        target = f"results/{RUN_DATE}/out/table-cluster-lengthfilter.qza"
        fixture.run(target)
        calls = fixture.calls()
        self.assertEqual(
            [call["stage"] for call in calls],
            ["tools import", "cutadapt trim-paired", "dada2 denoise-paired"],
        )
        trim = calls[1]
        self.assertEqual(
            {key: value for key, value in trim["options"].items() if key.startswith("--p-")},
            {
                "--p-front-f": "^CCTACGGGNGGCWGCAG",
                "--p-front-r": "^GACTACHVGGGTATCTAATCC",
                "--p-error-rate": "0.1",
                "--p-times": "1",
                "--p-minimum-length": "1",
                "--p-cores": "2",
            },
        )
        self.assertTrue(
            {"--p-no-indels", "--p-match-adapter-wildcards", "--p-discard-untrimmed"}
            <= set(trim["flags"])
        )
        dada2 = calls[2]["options"]
        self.assertEqual(dada2["--i-demultiplexed-seqs"], f"results/{RUN_DATE}/out/species-primer-trimmed.qza")
        for key in ("trim-left-f", "trim-left-r", "trunc-len-f", "trunc-len-r", "min-overlap"):
            self.assertEqual(dada2["--p-" + key], str(expected_dada2[key]))
        self.assertEqual(fixture.config["dada2-paired"], expected_dada2)
        self.assertTrue((fixture.work / target).read_text().startswith("MOCK OUTPUT; NOT A QIIME ARTIFACT"))
        fixture.run(target)
        self.assertEqual(fixture.calls(), calls)

    def test_supplied_exports_execute_only_resolver_and_reference_change_is_checked(self):
        fixture = self.fixture(provide_exports=True)
        paths = (fixture.sequences, fixture.counts, fixture.reference_fasta, fixture.reference_taxonomy, fixture.manifest_path)
        original = {path: sha256(path) for path in paths}
        result = fixture.run("species_evidence")
        self.assertEqual(planned_rules(result), {"classify_species_evidence", "species_evidence"})
        for name in ("index.html", "feature-evidence.tsv", "sample-evidence.tsv", "evidence.json"):
            self.assertTrue((fixture.evidence / name).is_file())
        data = json.loads((fixture.evidence / "evidence.json").read_text())
        self.assertEqual(data["summary"]["total_count"], 3)
        self.assertEqual(data["summary"]["samples"], 4)
        self.assertEqual(data["summary"]["reported_species_features"], 0)
        self.assertEqual(data["features"][0]["assignment_state"], "unique_reference_candidate")
        self.assertFalse(data["features"][0]["reported_species"])
        self.assertEqual({path: sha256(path) for path in paths}, original)
        before = (fixture.evidence / "evidence.json").stat().st_mtime_ns
        fixture.run("species_evidence")
        self.assertEqual((fixture.evidence / "evidence.json").stat().st_mtime_ns, before)
        fixture.reference_taxonomy.write_text(fixture.reference_taxonomy.read_text() + "\n")
        refused = fixture.run("species_evidence", expected=None)
        self.assertNotEqual(refused.returncode, 0)
        log = fixture.work / f"logs/{RUN_DATE}/species/classify-evidence.log"
        self.assertRegex(log.read_text(), r"(?i)(hash|sha-?256|digest)")
        self.assertFalse((fixture.evidence / "index.html").exists())
        fixture.manifest["reference_taxonomy_sha256"] = sha256(fixture.reference_taxonomy)
        fixture.write_manifest()
        fixture.run("species_evidence")
        repaired = json.loads((fixture.evidence / "evidence.json").read_text())
        self.assertEqual(repaired["reference_snapshot"]["reference_taxonomy_sha256"], sha256(fixture.reference_taxonomy))
        self.assertEqual(fixture.calls(), [])

    def test_metadata_roster_keeps_unexported_samples_distinct_from_exported_zero(self):
        fixture = self.fixture(provide_exports=True)
        fixture.counts.write_text(
            "# Constructed from biom file\n#OTU ID\t"
            + "\t".join(fixture.samples[:2])
            + "\nASV1\t3.0\t0.0\n",
            encoding="utf-8",
        )
        fixture.run("species_evidence")
        data = json.loads((fixture.evidence / "evidence.json").read_text())
        self.assertEqual(data["summary"]["samples"], 2)
        self.assertEqual(data["summary"]["expected_samples"], 4)
        self.assertEqual(data["summary"]["missing_from_export"], 2)
        samples = {row["sample_id"]: row for row in data["samples"]}
        self.assertEqual(samples[fixture.samples[1]]["total_count"], 0)
        self.assertEqual(samples[fixture.samples[1]]["data_state"], "zero_total_in_export")
        for sample in fixture.samples[2:]:
            self.assertEqual(samples[sample]["data_state"], "not_in_export")
            self.assertIsNone(samples[sample]["total_count"])
            self.assertIsNone(samples[sample]["has_retained_counts"])
        self.assertEqual(fixture.calls(), [])

    def test_native_report_and_archive_preserve_complete_evidence_and_logs(self):
        fixture = self.fixture(provide_exports=True)
        fixture.run("species_evidence")
        report_target = f"results/{RUN_DATE}/out/species-test-report.zip"
        report_wrapper = fixture.work / "Species report fixture.smk"
        report_wrapper.write_text(
            textwrap.dedent(f"""\
            import os
            configfile: "config/config.yaml"

            include: {str(ROOT / "workflow/rules/common.smk")!r}
            include: {str(ROOT / "workflow/rules/species.smk")!r}

            rule all:
                default_target: True
                input:
                    {report_target!r},

            rule package_evidence:
                input:
                    rules.classify_species_evidence.output,
                output:
                    "results/{{date}}/out/species-test-report.zip",
                params:
                    snakefile=workflow.main_snakefile,
                    workdir=os.getcwd(),
                    effective_config=lambda wildcards: config,
                log:
                    "species-native-report-{{date}}.log",
                script:
                    {str(ROOT / "workflow/scripts/snakemake_report.py")!r}
            """),
            encoding="utf-8",
        )
        result = fixture.run("--snakefile", report_wrapper, report_target, timeout=90)
        self.assertEqual(planned_rules(result), {"package_evidence"})
        filenames = ("index.html", "feature-evidence.tsv", "sample-evidence.tsv", "evidence.json")
        with ZipFile(fixture.work / report_target) as archive:
            indexes = [name for name in archive.namelist() if name.endswith("/index.html")]
            self.assertEqual(len(indexes), 1)
            prefix = indexes[0].rsplit("/", 1)[0]
            for name in filenames:
                self.assertEqual(archive.read(f"{prefix}/{name}"), (fixture.evidence / name).read_bytes())
        archive_wrapper = fixture.work / "Species archive fixture.smk"
        archive_wrapper.write_text(
            textwrap.dedent(f"""\
            configfile: "config/config.yaml"

            include: {str(ROOT / "workflow/rules/common.smk")!r}
            include: {str(ROOT / "workflow/rules/outputs_DADA2.smk")!r}

            use rule zip_report as archive_species_fixture with:
                input:
                    {str(fixture.evidence)!r},
                conda:
                    {str(ROOT / "workflow/envs/snakemake.yaml")!r}

            ruleorder: archive_species_fixture > zip_report

            rule all:
                default_target: True
                input:
                    "logs/{RUN_DATE}_logs.tar.gz",
            """),
            encoding="utf-8",
        )
        fixture.run("--snakefile", archive_wrapper, f"logs/{RUN_DATE}_logs.tar.gz")
        with tarfile.open(fixture.work / f"results/{RUN_DATE}/{RUN_DATE}.tar.gz") as archive:
            prefix = f"results/{RUN_DATE}/16S-report/additional/species-evidence"
            for name in filenames:
                self.assertEqual(archive.extractfile(f"{prefix}/{name}").read(), (fixture.evidence / name).read_bytes())
        original_log = fixture.work / f"logs/{RUN_DATE}/species/classify-evidence.log"
        with tarfile.open(fixture.work / f"logs/{RUN_DATE}_logs.tar.gz") as archive:
            self.assertEqual(archive.extractfile(f"logs/{RUN_DATE}/species/classify-evidence.log").read(), original_log.read_bytes())
        self.assertEqual(fixture.calls(), [])


if __name__ == "__main__":
    unittest.main()
