"""Exercise the production validator with real Snakemake named input lists."""

import importlib.util
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

from snakemake.iocontainers import InputFiles

from runner_test_support import ROOT, WorkflowFixture


class MetadataValidationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="ribosnake metadata ")
        self.addCleanup(self.temp.cleanup)
        self.work = Path(self.temp.name)
        self.sheet = self.work / "sample metadata.tsv"
        self.info = self.work / "read paths.csv"
        self.sheet_rows = [
            ["sample-ID", "age"],
            ["#q2:types", "numeric"],
            ["A", ""],
            ["B", "23"],
        ]
        self.info_rows = [
            ["sample-ID", "run_date", "path1", "path2"],
            ["A", "2022-03-17", "A_R1.fastq.gz", "A_R2.fastq.gz"],
            ["B", "2022-03-17", "B_R1.fastq.gz", "B_R2.fastq.gz"],
        ]
        self.write_inputs()
        spec = importlib.util.spec_from_file_location(
            "tested_metadata", ROOT / "workflow/scripts/validate_metadata.py"
        )
        self.validator = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.validator)

    def write_inputs(self):
        WorkflowFixture.write_rows(self.sheet, self.sheet_rows, delimiter="\t")
        WorkflowFixture.write_rows(self.info, self.info_rows)

    def validate(self, inputs):
        self.validator.snakemake = SimpleNamespace(input=inputs)
        self.validator.main()

    def test_native_named_inputs_resolve_names_instead_of_position(self):
        inputs = InputFiles(
            fromdict={"sample_info": str(self.info), "sample_tsv": str(self.sheet)}
        )
        self.validate(inputs)
        self.sheet_rows[-1][0] = "A"
        self.write_inputs()
        with self.assertRaisesRegex(ValueError, "(?i)duplicate.*sample.tsv"):
            self.validate(inputs)

    def test_second_table_is_checked_with_named_and_explicit_positional_inputs(self):
        self.info_rows[-1][0] = "A"
        self.write_inputs()
        variants = [
            InputFiles(
                fromdict={"sample_tsv": str(self.sheet), "sample_info": str(self.info)}
            ),
            [str(self.sheet), str(self.info)],
        ]
        for inputs in variants:
            with self.subTest(inputs=type(inputs).__name__), self.assertRaisesRegex(
                ValueError, "(?i)duplicate.*sample_info"
            ):
                self.validate(inputs)

    def test_missing_and_whitespace_paths_fail_but_optional_scientific_metadata_stays_missing(
        self,
    ):
        inputs = InputFiles(
            fromdict={"sample_tsv": str(self.sheet), "sample_info": str(self.info)}
        )
        self.validate(inputs)
        for value in ("", "   "):
            with self.subTest(value=repr(value)):
                self.info_rows[1][2] = value
                self.write_inputs()
                with self.assertRaisesRegex(ValueError, "(?i)(empty|missing)"):
                    self.validate(inputs)
        frame = self.validator.pd.DataFrame(
            {"sample-id": ["A"], "path1": [float("nan")]}
        )
        self.assertTrue(self.validator._check_empty_values(frame, "sample_info"))

    def test_empty_sample_table_fails(self):
        self.info_rows = self.info_rows[:1]
        self.write_inputs()
        with self.assertRaisesRegex(ValueError, "(?i)(empty|no sample)"):
            self.validate([str(self.sheet), str(self.info)])

    def test_literal_na_sample_identifier_survives_reversed_named_inputs(self):
        self.sheet_rows[2][0] = "NA"
        self.info_rows[1][0] = "NA"
        self.info_rows[1][2:] = ["NA_R1.fastq.gz", "NA_R2.fastq.gz"]
        self.write_inputs()
        self.validate(
            InputFiles(
                fromdict={"sample_info": str(self.info), "sample_tsv": str(self.sheet)}
            )
        )


if __name__ == "__main__":
    unittest.main()
