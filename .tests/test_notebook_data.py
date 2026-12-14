"""Numerical oracles for the exported-table notebook review, without QIIME."""

import copy
import csv
import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "ribosnake_notebook_data", ROOT / "workflow/scripts/notebook_data.py"
)
data_module = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = data_module
SPEC.loader.exec_module(data_module)


class NotebookDataTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="ribosnake review O'Brien ")
        self.addCleanup(self.temporary.cleanup)
        self.folder = Path(self.temporary.name)
        self.paths = {
            name: self.folder / filename
            for name, filename in (
                ("counts", "taxa_collapsed_absolute.tsv"),
                ("relative", "taxa_collapsed_relative.tsv"),
                ("metadata", "sample.tsv"),
                ("config", "config.effective.yaml"),
            )
        }
        self.taxa = [
            "d__Bacteria; p__Firmicutes; g__A",
            "d__Bacteria; p__Proteobacteria; g__B",
            "Unassigned",
        ]
        self.samples = ["001", "NA", "zero"]
        self.count_values = [[10, 0, 0], [10, 5, 0], [0, 5, 0]]
        self.relative_values = [[0.5, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0]]
        self.metadata_rows = [
            ["sample-ID", "group", "age"],
            ["#q2:types", "categorical", "numeric"],
            ["001", "A", "20"],
            ["NA", "B", ""],
            ["zero", "A", "25"],
            ["only-metadata", "B", "30"],
        ]
        self.write_matrix("counts", self.count_values)
        self.write_matrix("relative", self.relative_values)
        self.write_metadata()
        self.paths["config"].write_text(
            yaml.safe_dump(
                {
                    "Modus": "DADA2",
                    "datatype": "SampleData[PairedEndSequencesWithQuality]",
                    "threads": 15,
                    "filtering": {"relative-abundance-filter": 0.000001},
                }
            ),
            encoding="utf-8",
        )

    def write_matrix(self, kind, values, *, taxa=None, samples=None, annotation=False):
        taxa = self.taxa if taxa is None else taxa
        samples = self.samples if samples is None else samples
        with self.paths[kind].open("w", encoding="utf-8", newline="") as handle:
            handle.write("# Constructed from biom file\n")
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(
                ["#OTU ID", *samples, *(["taxonomy"] if annotation else [])]
            )
            for taxon, row in zip(taxa, values):
                writer.writerow([taxon, *row, *([taxon] if annotation else [])])

    def write_metadata(self, rows=None):
        with self.paths["metadata"].open("w", encoding="utf-8", newline="") as handle:
            csv.writer(handle, delimiter="\t", lineterminator="\n").writerows(
                self.metadata_rows if rows is None else rows
            )

    def load(self):
        return data_module.load_review_data(
            self.paths["counts"],
            self.paths["relative"],
            self.paths["metadata"],
            self.paths["config"],
        )

    def test_explicit_count_fraction_and_prevalence_oracles(self):
        data = self.load()
        self.assertEqual(data.totals.to_dict(), {"001": 20, "NA": 10, "zero": 0})
        self.assertEqual(data.counts.index.tolist(), self.taxa)
        self.assertEqual(data.counts.columns.tolist(), self.samples)
        self.assertEqual(data.zero_depth_samples, ["zero"])
        self.assertEqual(data.eligible_sample_ids, ["001", "NA"])
        self.assertEqual(data.missing_samples, ["only-metadata"])
        self.assertEqual(data.metadata.index.tolist(), [*self.samples, "only-metadata"])
        self.assertEqual(data.metadata.at["NA", "age"], "")
        self.assertEqual(data.summary["total_count"].tolist(), [10, 15, 5])
        np.testing.assert_array_equal(data.summary["mean_fraction"], [0.25, 0.5, 0.25])
        self.assertEqual(data.summary["detected_samples"].tolist(), [1, 2, 1])
        self.assertEqual(data.summary["eligible_samples"].tolist(), [2, 2, 2])
        np.testing.assert_array_equal(
            data.summary["prevalence_fraction"], [0.5, 1, 0.5]
        )
        self.assertEqual(
            data.config["filtering"]["relative-abundance-filter"], 0.000001
        )
        self.assertIn(
            "before the separate mitochondria/chloroplast exclusion", data.stage_label
        )

    def test_relative_table_aligns_by_identifiers_without_reordering_the_count_table(
        self,
    ):
        self.write_matrix(
            "relative",
            [[0, 0.5, 0], [0, 0, 0.5], [0, 0.5, 0.5]],
            taxa=[self.taxa[2], self.taxa[0], self.taxa[1]],
            samples=["zero", "NA", "001"],
        )
        data = self.load()
        np.testing.assert_array_equal(data.relative, self.relative_values)
        self.assertEqual(data.relative.index.tolist(), self.taxa)
        self.assertEqual(data.relative.columns.tolist(), self.samples)

    def test_top_taxa_conserves_both_tables_and_original_denominators(self):
        data = self.load()
        original_counts = data.counts.copy(deep=True)
        original_relative = data.relative.copy(deep=True)
        display = data_module.top_taxa(data, 1)
        self.assertEqual(display.selected_taxa, [self.taxa[1]])
        self.assertEqual(display.other_taxa, [self.taxa[0], self.taxa[2]])
        self.assertEqual(display.other_label, "Other")
        np.testing.assert_array_equal(display.counts, [[10, 5, 0], [10, 5, 0]])
        np.testing.assert_array_equal(display.relative, [[0.5, 0.5, 0], [0.5, 0.5, 0]])
        pd.testing.assert_series_equal(
            display.counts.sum(axis=0), data.counts.sum(axis=0)
        )
        pd.testing.assert_series_equal(
            display.relative.sum(axis=0), data.relative.sum(axis=0)
        )
        pd.testing.assert_frame_equal(data.counts, original_counts)
        pd.testing.assert_frame_equal(data.relative, original_relative)
        all_taxa = data_module.top_taxa(data, 30)
        self.assertIsNone(all_taxa.other_label)
        self.assertEqual(all_taxa.other_taxa, [])
        self.assertEqual(
            all_taxa.selected_taxa, [self.taxa[1], self.taxa[0], self.taxa[2]]
        )

    def test_top_taxa_ties_and_other_label_collision_are_deterministic(self):
        taxa = ["Other", "Alpha", "Beta"]
        values = [[1, 0, 0], [0, 1, 0], [0, 0, 0]]
        self.write_matrix("counts", values, taxa=taxa)
        self.write_matrix("relative", values, taxa=taxa)
        display = data_module.top_taxa(self.load(), 1)
        self.assertEqual(display.selected_taxa, ["Alpha"])
        self.assertEqual(display.other_taxa, ["Other", "Beta"])
        self.assertNotIn(display.other_label, taxa)
        self.assertTrue(display.counts.index.is_unique)
        np.testing.assert_array_equal(display.counts.sum(axis=0), [1, 1, 0])
        for value in (0, 31, 1.5, True):
            with self.subTest(value=value), self.assertRaises(
                data_module.ReviewDataError
            ):
                data_module.top_taxa(self.load(), value)

    def test_all_zero_samples_have_no_composition_or_prevalence_denominator(self):
        zero = [[0, 0, 0] for _ in self.taxa]
        self.write_matrix("counts", zero)
        self.write_matrix("relative", zero)
        data = self.load()
        self.assertEqual(data.zero_depth_samples, self.samples)
        self.assertEqual(data.eligible_sample_ids, [])
        self.assertTrue(data.summary["mean_fraction"].isna().all())
        self.assertTrue(data.summary["prevalence_fraction"].isna().all())
        self.assertTrue(data.summary["detected_samples"].eq(0).all())
        self.assertTrue(data.summary["eligible_samples"].eq(0).all())
        self.assertTrue(data_module.top_taxa(data, 1).relative.eq(0).all().all())

    def test_counts_accept_integer_decimal_serialization_and_reject_invalid_values(
        self,
    ):
        values = copy.deepcopy(self.count_values)
        values[0][0] = "10.0"
        self.write_matrix("counts", values)
        self.assertEqual(self.load().counts.at[self.taxa[0], "001"], 10)
        for bad in (
            "",
            "NaN",
            "Infinity",
            "-1",
            "1.25",
            "1.00000000000000000001",
            str(2**63),
        ):
            with self.subTest(value=bad):
                values[0][0] = bad
                self.write_matrix("counts", values)
                with self.assertRaises(data_module.ReviewDataError):
                    self.load()
        values[0][0] = str(2**63 - 1)
        self.write_matrix("counts", values)
        with self.assertRaisesRegex(data_module.ReviewDataError, "count total"):
            self.load()

    def test_relative_values_reject_missing_nonfinite_percentages_and_disagreement(
        self,
    ):
        for bad in (
            "",
            "NaN",
            "Infinity",
            "-0.1",
            "50",
            "1.00000000000000000001",
            "0.4",
        ):
            with self.subTest(value=bad):
                values = copy.deepcopy(self.relative_values)
                values[0][0] = bad
                self.write_matrix("relative", values)
                with self.assertRaises(data_module.ReviewDataError):
                    self.load()
        values = copy.deepcopy(self.relative_values)
        values[0][2] = 0.1
        self.write_matrix("relative", values)
        with self.assertRaisesRegex(data_module.ReviewDataError, "zero-depth"):
            self.load()

    def test_relative_comparison_uses_declared_absolute_tolerance(self):
        values = copy.deepcopy(self.relative_values)
        values[0][0] += data_module.RELATIVE_TOLERANCE / 2
        values[1][0] -= data_module.RELATIVE_TOLERANCE / 2
        self.write_matrix("relative", values)
        self.load()
        values[0][0] = 0.5 + 2 * data_module.RELATIVE_TOLERANCE
        values[1][0] = 0.5 - 2 * data_module.RELATIVE_TOLERANCE
        self.write_matrix("relative", values)
        with self.assertRaisesRegex(data_module.ReviewDataError, "disagree"):
            self.load()

    def test_identity_mismatches_and_duplicates_are_rejected(self):
        self.write_matrix(
            "relative", self.relative_values, taxa=["different", *self.taxa[1:]]
        )
        with self.assertRaisesRegex(
            data_module.ReviewDataError, "same taxonomy and sample"
        ):
            self.load()
        self.write_matrix(
            "relative", self.relative_values, samples=["different", *self.samples[1:]]
        )
        with self.assertRaisesRegex(
            data_module.ReviewDataError, "same taxonomy and sample"
        ):
            self.load()
        self.write_matrix("relative", self.relative_values)
        for kind, taxa, samples in (
            ("counts", [self.taxa[0], self.taxa[0], self.taxa[2]], self.samples),
            ("counts", self.taxa, ["001", "001", "zero"]),
            ("relative", [self.taxa[0], self.taxa[0], self.taxa[2]], self.samples),
        ):
            with self.subTest(kind=kind, taxa=taxa, samples=samples):
                self.write_matrix("counts", self.count_values)
                self.write_matrix("relative", self.relative_values)
                self.write_matrix(
                    kind,
                    self.count_values if kind == "counts" else self.relative_values,
                    taxa=taxa,
                    samples=samples,
                )
                with self.assertRaisesRegex(data_module.ReviewDataError, "duplicate"):
                    self.load()

    def test_metadata_sample_coverage_and_qiime_type_row(self):
        self.write_metadata(
            [row for row in self.metadata_rows if row[0] != "#q2:types"]
        )
        self.assertEqual(self.load().missing_samples, ["only-metadata"])
        self.write_metadata([row for row in self.metadata_rows if row[0] != "NA"])
        with self.assertRaisesRegex(
            data_module.ReviewDataError, "missing from the metadata: NA"
        ):
            self.load()
        self.write_metadata([*self.metadata_rows, self.metadata_rows[2]])
        with self.assertRaisesRegex(data_module.ReviewDataError, "duplicate"):
            self.load()
        self.write_metadata([*self.metadata_rows, self.metadata_rows[1]])
        with self.assertRaisesRegex(data_module.ReviewDataError, "#q2:types"):
            self.load()

    def test_optional_taxonomy_annotation_is_not_a_sample_and_literal_taxonomy_sample_survives(
        self,
    ):
        self.write_matrix("counts", self.count_values, annotation=True)
        self.write_matrix("relative", self.relative_values, annotation=True)
        self.assertEqual(self.load().counts.columns.tolist(), self.samples)
        metadata = copy.deepcopy(self.metadata_rows)
        metadata[4][0] = "taxonomy"
        self.write_metadata(metadata)
        samples = ["001", "NA", "taxonomy"]
        self.write_matrix("counts", self.count_values, samples=samples)
        self.write_matrix("relative", self.relative_values, samples=samples)
        self.assertEqual(self.load().zero_depth_samples, ["taxonomy"])

    def test_file_and_matrix_limits_are_enforced_before_large_data_processing(self):
        originals = {name: path.read_bytes() for name, path in self.paths.items()}
        for name, path in self.paths.items():
            with self.subTest(file=name), patch.object(
                data_module, "MAX_INPUT_BYTES", 1024
            ):
                path.write_bytes(b" " * 1025)
                with self.assertRaisesRegex(
                    data_module.ReviewDataError, "review limit"
                ):
                    self.load()
                path.write_bytes(originals[name])
        values = copy.deepcopy(self.count_values)
        values[-1][-1] = "not parsed after the cell limit"
        self.write_matrix("counts", values)
        with patch.object(data_module, "MAX_MATRIX_CELLS", 8):
            with self.assertRaisesRegex(
                data_module.ReviewDataError, "cell review limit"
            ):
                self.load()

    def test_malformed_headers_rows_and_config_fail_without_imputation(self):
        original = self.paths["counts"].read_text(encoding="utf-8")
        for malformed in (
            "",
            original.replace("#OTU ID", "taxonomy", 1),
            original + "incomplete\t2\n",
        ):
            with self.subTest(table=malformed[:30]):
                self.paths["counts"].write_text(malformed, encoding="utf-8")
                with self.assertRaises(data_module.ReviewDataError):
                    self.load()
        self.paths["counts"].write_text(original, encoding="utf-8")
        self.paths["config"].write_text("- not\n- a mapping\n", encoding="utf-8")
        with self.assertRaisesRegex(data_module.ReviewDataError, "YAML mapping"):
            self.load()

    def test_reading_and_display_selection_leave_inputs_unchanged(self):
        before = {name: path.read_bytes() for name, path in self.paths.items()}
        (self.folder / "unrelated.fastq.gz").write_bytes(
            b"not a sequence input for this layer"
        )
        data = self.load()
        data_module.top_taxa(data, 2)
        self.assertEqual(
            {name: path.read_bytes() for name, path in self.paths.items()}, before
        )


if __name__ == "__main__":
    unittest.main()
