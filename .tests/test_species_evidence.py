"""Scientific invariants for the standalone species evidence resolver.

Every sequence and validation profile below is a synthetic temporary fixture.
None represents biological validation or a production reference collection.
The upstream DADA2-versus-OTU gate is exercised by test_species_workflow.py.
"""

import copy
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "species_evidence.py"
SPEC = importlib.util.spec_from_file_location("tested_species_evidence", SCRIPT)
resolver = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(resolver)

BASE = "A" * 210 + "C" * 210
SECOND = "C" + BASE[1:]
OTHER = "G" * 420


class SpeciesEvidenceTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="ribo species evidence ")
        self.addCleanup(self.temporary.cleanup)
        self.work = Path(self.temporary.name)
        self.paths = {
            "sequences": self.work / "asvs.fasta",
            "counts": self.work / "counts.tsv",
            "reference_fasta": self.work / "reference.fasta",
            "reference_taxonomy": self.work / "taxonomy.tsv",
            "manifest": self.work / "manifest.json",
        }
        self.output = self.work / "output"
        self.prepare()

    @staticmethod
    def digest(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()

    def prepare(self, references=None, sequences=None, samples=None, count_rows=None, coverage="bounded_panel"):
        if references is None:
            references = [("ref-a", BASE, "Example alpha", "reviewed", "")]
        if sequences is None:
            sequences = [("ASV1", BASE)]
        if samples is None:
            samples = ["sampleA", "sample_zero"]
        if count_rows is None:
            count_rows = [("ASV1", "3.0", "0.0")]
        self.paths["sequences"].write_text("".join(">{}\n{}\n".format(identifier, sequence) for identifier, sequence in sequences), encoding="utf-8")
        self.paths["reference_fasta"].write_text("".join(">{}\n{}\n".format(row[0], row[1]) for row in references), encoding="utf-8")
        with self.paths["reference_taxonomy"].open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["reference_id", "species", "source_url", "record_status", "reporting_group"])
            for identifier, sequence, species, status, group in references:
                writer.writerow([identifier, species, "https://example.invalid/synthetic/" + identifier, status, group])
        with self.paths["counts"].open("w", encoding="utf-8", newline="") as handle:
            handle.write("# Constructed from biom file\n")
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["#OTU ID"] + samples)
            writer.writerows(count_rows)
        self.manifest = {
            "schema_version": 1,
            "reference_id": "synthetic-regression-fixture",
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
            "reference_fasta_sha256": self.digest(self.paths["reference_fasta"]),
            "reference_taxonomy_sha256": self.digest(self.paths["reference_taxonomy"]),
            "coverage": {
                "status": coverage,
                "description": "Synthetic fixtures only; no biological assessment.",
                "evidence_uri": "urn:synthetic:test-reference",
            },
            "validations": [],
        }
        self.save_manifest()

    def save_manifest(self):
        self.paths["manifest"].write_text(json.dumps(self.manifest), encoding="utf-8")

    def add_validation(self, sequence=BASE, species="Example alpha", status="validated", validation_id="synthetic-test-only"):
        self.manifest["validations"].append({
            "sequence_sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
            "species": species,
            "status": status,
            "evidence_uri": "urn:synthetic:test-validation",
            "scope": "Synthetic regression fixture; not biological validation.",
            "validation_id": validation_id,
            "reference_fasta_sha256": self.manifest["reference_fasta_sha256"],
            "reference_taxonomy_sha256": self.manifest["reference_taxonomy_sha256"],
            "assay_id": "16S-V3V4-341F-805R",
        })
        self.save_manifest()

    def analyze(self):
        return resolver.analyze(**self.paths)

    def feature(self):
        return self.analyze()["features"][0]

    def cli(self):
        command = [sys.executable, str(SCRIPT)]
        for key, path in self.paths.items():
            command.extend(["--" + key.replace("_", "-"), str(path)])
        command.extend(["--output-dir", str(self.output)])
        return subprocess.run(command, capture_output=True, text=True, check=False)

    def test_exact_match_without_validation_is_only_a_candidate(self):
        feature = self.feature()
        self.assertEqual(feature["assignment_state"], "unique_reference_candidate")
        self.assertEqual(feature["candidate_species"], ["Example alpha"])
        self.assertEqual(feature["matching_reference_ids"], ["ref-a"])
        self.assertEqual(feature["validation_status"], "not_assessed")
        self.assertEqual(feature["reported_species"], "")

    def test_reviewed_background_alone_does_not_promote(self):
        self.prepare(coverage="reviewed_background")
        self.assertEqual(self.feature()["reported_species"], "")
        self.assertEqual(self.feature()["validation_status"], "not_assessed")

    def test_bound_external_validation_can_promote_a_reviewed_singleton(self):
        self.prepare(coverage="reviewed_background")
        self.add_validation()
        feature = self.feature()
        self.assertEqual(feature["reported_species"], "Example alpha")
        self.assertEqual(feature["validation_status"], "validated")
        self.assertEqual(feature["promotion_blockers"], [])
        self.assertEqual(feature["validation_ids"], ["synthetic-test-only"])

    def test_bounded_panel_blocks_promotion_even_with_external_validation(self):
        self.add_validation()
        feature = self.feature()
        self.assertEqual(feature["validation_status"], "validated")
        self.assertEqual(feature["reported_species"], "")
        self.assertIn("reference_coverage_not_reviewed_background", feature["promotion_blockers"])

    def test_shared_marker_keeps_both_species_and_never_uses_reporting_group_to_merge(self):
        references = [
            ("ref-a", BASE, "Example alpha", "reviewed", "Example medical group"),
            ("ref-b", BASE, "Example beta", "reviewed", "Example medical group"),
        ]
        self.prepare(references=references, coverage="reviewed_background")
        self.add_validation()
        feature = self.feature()
        self.assertEqual(feature["assignment_state"], "ambiguous_species_set")
        self.assertEqual(feature["candidate_species"], ["Example alpha", "Example beta"])
        self.assertEqual(feature["reporting_groups"], ["Example medical group"])
        self.assertEqual(feature["reported_species"], "")
        self.assertEqual(feature["fallback_label"], "Example (species unresolved)")

    def test_a_hundred_to_one_reference_majority_cannot_hide_a_collision(self):
        references = [("majority-{:03d}".format(index), BASE, "Example alpha", "reviewed", "") for index in range(100)]
        references.append(("minority", BASE, "Example beta", "reviewed", ""))
        self.prepare(references=references)
        feature = self.feature()
        self.assertEqual(feature["assignment_state"], "ambiguous_species_set")
        self.assertEqual(feature["candidate_species"], ["Example alpha", "Example beta"])
        self.assertEqual(len(feature["matching_reference_ids"]), 101)
        self.assertEqual(feature["total_count"], 3)

    def test_reference_order_does_not_change_feature_evidence(self):
        references = [
            ("ref-z", BASE, "Example alpha", "reviewed", ""),
            ("ref-a", BASE, "Other beta", "reviewed", ""),
            ("ref-other", SECOND, "Example gamma", "reviewed", ""),
        ]
        self.prepare(references=references)
        original = self.feature()
        self.prepare(references=list(reversed(references)))
        self.assertEqual(original, self.feature())
        self.assertEqual(self.feature()["fallback_label"], "")

    def test_a_near_match_is_not_assigned(self):
        self.prepare(sequences=[("ASV1", SECOND)])
        feature = self.feature()
        self.assertEqual(feature["assignment_state"], "no_exact_match")
        self.assertEqual(feature["candidate_species"], [])
        self.assertEqual(feature["reported_species"], "")

    def test_shorter_in_range_substring_is_not_a_full_length_match(self):
        self.prepare(sequences=[("ASV1", BASE[:410])])
        self.assertEqual(self.feature()["assignment_state"], "no_exact_match")

    def test_reverse_complement_is_not_silently_matched(self):
        reverse = BASE.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        self.prepare(sequences=[("ASV1", reverse)])
        self.assertEqual(self.feature()["assignment_state"], "no_exact_match")

    def test_230_base_forward_fragment_and_out_of_range_queries_are_ineligible(self):
        for sequence in (BASE[:230], BASE[:399], "A" * 471):
            with self.subTest(length=len(sequence)):
                self.prepare(sequences=[("ASV1", sequence)])
                feature = self.feature()
                self.assertEqual(feature["assignment_state"], "ineligible_sequence")
                self.assertIn("sequence_length_outside_assay_range", feature["eligibility_reasons"])

    def test_non_acgt_query_does_not_treat_ambiguity_as_a_wildcard(self):
        self.prepare(sequences=[("ASV1", "N" + BASE[1:])])
        feature = self.feature()
        self.assertEqual(feature["assignment_state"], "ineligible_sequence")
        self.assertIn("sequence_contains_non_ACGT_characters", feature["eligibility_reasons"])

    def test_empty_and_unresolved_reference_labels_block_known_singleton(self):
        for label in ("", "uncultured bacterium", "Example sp.", "A. alpha", "Unclassified species"):
            with self.subTest(label=label):
                self.prepare(references=[
                    ("ref-known", BASE, "Example alpha", "reviewed", ""),
                    ("ref-unresolved", BASE, label, "reviewed", ""),
                ], coverage="reviewed_background")
                self.add_validation()
                feature = self.feature()
                self.assertEqual(feature["assignment_state"], "incomplete_reference_annotation")
                self.assertEqual(feature["candidate_species"], ["Example alpha"])
                self.assertEqual(feature["unresolved_reference_ids"], ["ref-unresolved"])
                self.assertEqual(feature["reported_species"], "")
                self.assertEqual(feature["matching_references"][1]["species"], label)

    def test_conflict_status_blocks_even_a_single_species_label(self):
        self.prepare(references=[("ref-a", BASE, "Example alpha", "conflict", "")], coverage="reviewed_background")
        self.add_validation()
        feature = self.feature()
        self.assertEqual(feature["assignment_state"], "reference_label_conflict")
        self.assertEqual(feature["conflict_reference_ids"], ["ref-a"])
        self.assertEqual(feature["reported_species"], "")

    def test_unreviewed_records_block_promotion(self):
        self.prepare(references=[("ref-a", BASE, "Example alpha", "unreviewed", "")], coverage="reviewed_background")
        self.add_validation()
        feature = self.feature()
        self.assertEqual(feature["assignment_state"], "unique_reference_candidate")
        self.assertEqual(feature["validation_status"], "validated")
        self.assertIn("reference_records_not_all_reviewed", feature["promotion_blockers"])
        self.assertEqual(feature["reported_species"], "")

    def test_failed_validation_wins_over_a_successful_profile(self):
        self.prepare(coverage="reviewed_background")
        self.add_validation(validation_id="success")
        self.add_validation(status="failed", validation_id="failure")
        feature = self.feature()
        self.assertEqual(feature["validation_status"], "failed")
        self.assertEqual(feature["reported_species"], "")
        self.assertEqual(feature["validation_ids"], ["failure", "success"])

    def test_validation_must_match_sequence_and_species(self):
        for sequence, species in ((SECOND, "Example alpha"), (BASE, "Example beta")):
            with self.subTest(sequence=sequence[:4], species=species):
                self.prepare(coverage="reviewed_background")
                self.add_validation(sequence=sequence, species=species)
                self.assertEqual(self.feature()["validation_status"], "not_assessed")
                self.assertEqual(self.feature()["reported_species"], "")

    def test_copied_profile_must_match_both_reference_hashes_and_assay(self):
        for key, replacement in (
            ("reference_fasta_sha256", "0" * 64),
            ("reference_taxonomy_sha256", "f" * 64),
            ("assay_id", "16S-V4"),
        ):
            with self.subTest(key=key):
                self.prepare(coverage="reviewed_background")
                self.add_validation()
                self.manifest["validations"][0][key] = replacement
                self.save_manifest()
                with self.assertRaisesRegex(resolver.EvidenceError, "does not match"):
                    self.analyze()

    def test_validation_requires_nonempty_scope_evidence_id_and_snapshot_bindings(self):
        for key in ("scope", "evidence_uri", "validation_id", "reference_fasta_sha256", "reference_taxonomy_sha256", "assay_id"):
            with self.subTest(key=key):
                self.prepare(coverage="reviewed_background")
                self.add_validation()
                del self.manifest["validations"][0][key]
                self.save_manifest()
                with self.assertRaises(resolver.EvidenceError):
                    self.analyze()

    def test_reference_file_hash_mismatch_fails_before_output(self):
        with self.paths["reference_fasta"].open("a", encoding="utf-8") as handle:
            handle.write("\n")
        result = self.cli()
        self.assertEqual(result.returncode, 2)
        self.assertIn("SHA-256 mismatch", result.stderr)
        self.assertFalse(self.output.exists())

    def test_taxonomy_hash_mismatch_is_also_fatal(self):
        with self.paths["reference_taxonomy"].open("a", encoding="utf-8") as handle:
            handle.write("\n")
        with self.assertRaisesRegex(resolver.EvidenceError, "reference_taxonomy SHA-256 mismatch"):
            self.analyze()

    def test_reference_fasta_and_taxonomy_ids_must_match(self):
        self.paths["reference_taxonomy"].write_text(
            "reference_id\tspecies\tsource_url\trecord_status\nwrong-id\tExample alpha\turn:synthetic:test\treviewed\n",
            encoding="utf-8",
        )
        self.manifest["reference_taxonomy_sha256"] = self.digest(self.paths["reference_taxonomy"])
        self.save_manifest()
        with self.assertRaisesRegex(resolver.EvidenceError, "Reference FASTA/taxonomy ID mismatch"):
            self.analyze()

    def test_sequence_and_count_ids_must_match_in_both_directions(self):
        for sequences, rows in (
            ([("ASV1", BASE), ("ASV2", SECOND)], [("ASV1", 3, 0)]),
            ([("ASV1", BASE)], [("ASV1", 3, 0), ("ASV2", 4, 0)]),
        ):
            with self.subTest(sequence_count=len(sequences), count_rows=len(rows)):
                self.prepare(sequences=sequences, count_rows=rows)
                with self.assertRaisesRegex(resolver.EvidenceError, "Sequence/count-table feature ID mismatch"):
                    self.analyze()

    def test_duplicate_reference_and_query_ids_are_fatal(self):
        self.prepare(references=[
            ("duplicate", BASE, "Example alpha", "reviewed", ""),
            ("duplicate", SECOND, "Example beta", "reviewed", ""),
        ])
        with self.assertRaisesRegex(resolver.EvidenceError, "Duplicate FASTA identifier"):
            self.analyze()
        self.prepare(sequences=[("ASV1", BASE), ("ASV1", SECOND)])
        with self.assertRaisesRegex(resolver.EvidenceError, "Duplicate FASTA identifier"):
            self.analyze()

    def test_duplicate_taxonomy_ids_are_fatal(self):
        with self.paths["reference_taxonomy"].open("a", encoding="utf-8") as handle:
            handle.write("ref-a\tExample beta\turn:synthetic:test\treviewed\t\n")
        self.manifest["reference_taxonomy_sha256"] = self.digest(self.paths["reference_taxonomy"])
        self.save_manifest()
        with self.assertRaisesRegex(resolver.EvidenceError, "Duplicate taxonomy reference_id"):
            self.analyze()

    def test_duplicate_sample_and_feature_count_ids_are_fatal(self):
        self.prepare(samples=["sampleA", "sampleA"])
        with self.assertRaisesRegex(resolver.EvidenceError, "Duplicate sample"):
            self.analyze()
        self.prepare(count_rows=[("ASV1", 3, 0), ("ASV1", 5, 0)])
        with self.assertRaisesRegex(resolver.EvidenceError, "Duplicate count-table feature"):
            self.analyze()

    def test_counts_are_integral_finite_and_nonnegative(self):
        for value in ("-1", "0.5", "NaN", "Infinity", "text", ""):
            with self.subTest(value=value):
                self.prepare(count_rows=[("ASV1", value, 0)])
                with self.assertRaises(resolver.EvidenceError):
                    self.analyze()

    def test_unexpected_taxonomy_column_is_rejected(self):
        self.prepare(samples=["sampleA", "taxonomy"], count_rows=[("ASV1", 3, "Example alpha")])
        with self.assertRaisesRegex(resolver.EvidenceError, "Invalid count"):
            self.analyze()

    def test_numeric_sample_named_taxonomy_or_na_is_preserved(self):
        self.prepare(samples=["taxonomy", "NA"], count_rows=[("ASV1", 3, 0)])
        self.assertEqual(self.analyze()["samples"], [
            {"sample_id": "taxonomy", "total_count": 3, "has_retained_counts": True, "data_state": "retained_counts"},
            {"sample_id": "NA", "total_count": 0, "has_retained_counts": False, "data_state": "zero_total_in_export"},
        ])

    def test_counts_are_conserved_across_unique_ambiguous_unmatched_and_ineligible_features(self):
        references = [
            ("ref-unique", BASE, "Example alpha", "reviewed", ""),
            ("ref-shared1", SECOND, "Example beta", "reviewed", ""),
            ("ref-shared2", SECOND, "Example delta", "reviewed", ""),
            ("ref-unknown", "T" * 420, "", "reviewed", ""),
        ]
        sequences = [("unique", BASE), ("shared", SECOND), ("unmatched", OTHER), ("short", BASE[:230]), ("unknown", "T" * 420)]
        rows = [("unique", 3, 0, 0), ("shared", 5, 2, 0), ("unmatched", 7, 0, 0), ("short", 11, 0, 0), ("unknown", 13, 0, 0)]
        self.prepare(references=references, sequences=sequences, samples=["sampleA", "sampleB", "sample_zero"], count_rows=rows)
        evidence = self.analyze()
        self.assertEqual(evidence["summary"]["total_count"], 41)
        self.assertEqual(sum(row["total_count"] for row in evidence["features"]), 41)
        self.assertEqual(sum(row["count"] for row in evidence["sample_evidence"]), 41)
        self.assertEqual(sum(evidence["summary"]["read_counts_by_assignment_state"].values()), 41)
        self.assertEqual(evidence["samples"], [
            {"sample_id": "sampleA", "total_count": 39, "has_retained_counts": True, "data_state": "retained_counts"},
            {"sample_id": "sampleB", "total_count": 2, "has_retained_counts": True, "data_state": "retained_counts"},
            {"sample_id": "sample_zero", "total_count": 0, "has_retained_counts": False, "data_state": "zero_total_in_export"},
        ])
        shared = [row for row in evidence["sample_evidence"] if row["feature_id"] == "shared"]
        self.assertEqual(len(shared), 2)
        self.assertEqual(sum(row["count"] for row in shared), 7)
        self.assertAlmostEqual(shared[0]["post_filter_read_fraction"], 5 / 39)
        self.assertEqual(shared[1]["post_filter_read_fraction"], 1.0)
        self.assertEqual(len(evidence["sample_evidence"]), 6)

    def test_all_zero_counts_remain_explicit_and_produce_no_sample_feature_rows(self):
        self.prepare(count_rows=[("ASV1", 0, 0)])
        evidence = self.analyze()
        self.assertTrue(evidence["summary"]["no_retained_counts"])
        self.assertEqual(evidence["sample_evidence"], [])
        self.assertEqual(len(evidence["features"]), 1)
        self.assertEqual([row["total_count"] for row in evidence["samples"]], [0, 0])

    def test_empty_feature_files_preserve_zero_sample_denominators(self):
        self.prepare(sequences=[], count_rows=[])
        result = self.cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        evidence = json.loads((self.output / "evidence.json").read_text(encoding="utf-8"))
        self.assertEqual(evidence["features"], [])
        self.assertEqual(evidence["sample_evidence"], [])
        self.assertEqual(len(evidence["samples"]), 2)
        self.assertTrue(evidence["summary"]["no_retained_counts"])
        self.assertEqual(len((self.output / "sample-evidence.tsv").read_text().splitlines()), 1)
        self.assertIn("does not establish biological absence", (self.output / "index.html").read_text())

    def test_cli_writes_all_four_artifacts_and_escapes_html(self):
        feature_id = '<img/src=x/onerror="bad">'
        sample_id = '<script>alert("bad")</script>'
        self.prepare(sequences=[(feature_id, BASE)], samples=[sample_id, "sample_zero"], count_rows=[(feature_id, 3, 0)])
        self.manifest["coverage"]["description"] = '<script>alert("description")</script>'
        self.save_manifest()
        result = self.cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual({path.name for path in self.output.iterdir()}, {"feature-evidence.tsv", "sample-evidence.tsv", "evidence.json", "index.html"})
        page = (self.output / "index.html").read_text(encoding="utf-8")
        self.assertNotIn("<script>", page)
        self.assertNotIn("<img/src=", page)
        self.assertIn("&lt;script&gt;", page)
        self.assertIn("&lt;img/src=", page)
        self.assertNotIn("unique_reference_candidate", page)
        self.assertNotIn("reference_coverage_not_reviewed_background", page)
        self.assertIn("One reference-supported candidate", page)
        self.assertIn("Example (species unresolved)", page)
        self.assertIn("ref-a", page)
        with (self.output / "sample-evidence.tsv").open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["sample_id"], sample_id)
        self.assertEqual(rows[0]["feature_id"], feature_id)
        self.assertEqual(rows[0]["count"], "3")
        self.assertEqual(json.loads(rows[0]["candidate_species"]), ["Example alpha"])

    def test_sequence_case_and_wrapping_are_normalized_without_changing_bases(self):
        self.paths["sequences"].write_text(">ASV1 description\n" + BASE[:210].lower() + "\n" + BASE[210:].lower() + "\n", encoding="utf-8")
        feature = self.feature()
        self.assertEqual(feature["assignment_state"], "unique_reference_candidate")
        self.assertEqual(feature["sequence_sha256"], hashlib.sha256(BASE.encode("ascii")).hexdigest())

    def test_manifest_cannot_relabel_a_partial_or_different_assay(self):
        for key, value in (("min_length", 200), ("orientation", "reverse"), ("forward_primer", "ACGT"), ("sequence_region", "forward-only")):
            with self.subTest(key=key):
                original = copy.deepcopy(self.manifest)
                self.manifest["assay"][key] = value
                self.save_manifest()
                with self.assertRaisesRegex(resolver.EvidenceError, "Unsupported assay"):
                    self.analyze()
                self.manifest = original
                self.save_manifest()

    def test_ineligible_reference_sequences_are_rejected_without_silent_filtering(self):
        for sequence in (BASE[:230], "N" + BASE[1:]):
            with self.subTest(length=len(sequence), first=sequence[0]):
                self.prepare(references=[("ref-a", sequence, "Example alpha", "reviewed", "")])
                with self.assertRaisesRegex(resolver.EvidenceError, "Ineligible reference sequence"):
                    self.analyze()

    def write_sample_metadata(self, rows, header=None):
        self.paths["sample_metadata"] = self.work / "sample_metadata.csv"
        with self.paths["sample_metadata"].open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(header if header is not None else [" Sample_Name ", "Private notes"])
            writer.writerows(rows)

    def test_metadata_roster_distinguishes_absent_specimen_from_observed_zero(self):
        self.write_sample_metadata([
            ["#q2:types", "categorical"],
            ["sampleA", "PRIVATE-DETAIL-A"],
            ["sample_zero", "PRIVATE-DETAIL-ZERO"],
            ["sample_missing", "PRIVATE-DETAIL-MISSING"],
        ])
        result = self.cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        evidence = json.loads((self.output / "evidence.json").read_text(encoding="utf-8"))
        self.assertEqual(evidence["summary"]["samples"], 2)
        self.assertEqual(evidence["summary"]["expected_samples"], 3)
        self.assertEqual(evidence["summary"]["missing_from_export"], 1)
        self.assertEqual(evidence["samples"], [
            {"sample_id": "sampleA", "total_count": 3, "has_retained_counts": True, "data_state": "retained_counts"},
            {"sample_id": "sample_zero", "total_count": 0, "has_retained_counts": False, "data_state": "zero_total_in_export"},
            {"sample_id": "sample_missing", "total_count": None, "has_retained_counts": None, "data_state": "not_in_export"},
        ])
        self.assertEqual(evidence["inputs"]["sample_metadata"]["sha256"], self.digest(self.paths["sample_metadata"]))
        self.assertNotIn("sample_missing", [row["sample_id"] for row in evidence["sample_evidence"]])
        self.assertEqual(evidence["summary"]["total_count"], 3)
        self.assertNotIn("PRIVATE-DETAIL", json.dumps(evidence))
        page = (self.output / "index.html").read_text(encoding="utf-8")
        self.assertIn("sample_missing", page)
        self.assertIn("Absent from exported table; result and denominator unavailable", page)
        self.assertIn("Observed zero total in exported table", page)
        self.assertNotIn("PRIVATE-DETAIL", page)

    def test_metadata_preserves_literal_na_and_taxonomy_identifiers(self):
        self.prepare(samples=["NA", "taxonomy"], count_rows=[("ASV1", 3, 0)])
        self.write_sample_metadata([["NA", ""], ["taxonomy", ""], ["not_exported", ""]])
        evidence = self.analyze()
        self.assertEqual([row["sample_id"] for row in evidence["samples"]], ["NA", "taxonomy", "not_exported"])
        self.assertEqual([row["data_state"] for row in evidence["samples"]], ["retained_counts", "zero_total_in_export", "not_in_export"])

    def test_exported_sample_unknown_to_metadata_is_fatal(self):
        self.write_sample_metadata([["sampleA", ""], ["another_specimen", ""]])
        with self.assertRaisesRegex(resolver.EvidenceError, "Exported samples not present in sample metadata"):
            self.analyze()

    def test_blank_or_duplicate_metadata_identifiers_are_rejected(self):
        for identifiers in (["sampleA", "sampleA"], ["sampleA", ""], ["sampleA", "   "]):
            with self.subTest(identifiers=identifiers):
                self.write_sample_metadata([[identifier, ""] for identifier in identifiers])
                with self.assertRaises(resolver.EvidenceError):
                    self.analyze()

    def test_absence_of_metadata_does_not_invent_an_expected_cohort(self):
        evidence = self.analyze()
        self.assertIsNone(evidence["summary"]["expected_samples"])
        self.assertIsNone(evidence["summary"]["missing_from_export"])
        self.assertNotIn("sample_metadata", evidence["inputs"])


if __name__ == "__main__":
    unittest.main()
