"""Validate the existing RiboSnake input contract before scheduling tools.

Paths in the run configuration and sample manifest are relative to the run's
working directory, as they are for Snakemake. No sequence files are read here.
"""

from pathlib import Path
import re

import pandas as pd

PAIRED = "SampleData[PairedEndSequencesWithQuality]"
CASAVA_READ = re.compile(r"^(.+)_([^_]+)_L001_R([12])_001\.fastq\.gz$")
RUN_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$")


def validate_read_pair(left, right):
    first = CASAVA_READ.fullmatch(Path(left).name)
    second = CASAVA_READ.fullmatch(Path(right).name)
    if (
        not first
        or not second
        or first[3] != "1"
        or second[3] != "2"
        or first.group(1, 2) != second.group(1, 2)
    ):
        raise ValueError(
            "Paired FASTQ files must have the same sample and CASAVA sample-number prefix."
        )


def read_table(filename, separator):
    """Keep identifiers and explicit missing-value tokens as strings."""
    try:
        frame = pd.read_csv(filename, sep=separator, dtype=str, keep_default_na=False)
    except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError) as error:
        raise ValueError(f"Cannot read {filename}: {error}") from error
    frame.columns = frame.columns.str.strip().str.lower()
    return frame


def sample_rows(frame, key, label):
    if key not in frame.columns:
        raise ValueError(f"{label} requires a '{key}' column.")
    rows = frame.loc[frame[key] != "#q2:types"].copy()
    names = rows[key].str.strip()
    if rows.empty or names.eq("").any():
        raise ValueError(f"{label} contains missing or blank sample names.")
    if names.duplicated().any():
        duplicates = ", ".join(sorted(names[names.duplicated()].unique()))
        raise ValueError(f"{label} contains duplicate sample names: {duplicates}.")
    if not names.eq(rows[key]).all():
        raise ValueError(f"Remove surrounding whitespace from sample names in {label}.")
    return rows


def export_sample_metadata(filename):
    """Keep the established missing-cell export, preserving literal identifiers."""
    raw = read_table(filename, ",")
    exported = pd.read_csv(filename, dtype=str).fillna("0")
    exported.columns = exported.columns.str.strip().str.lower()
    for identifier in ("sample_name", "run_date"):
        exported[identifier] = raw[identifier]
    exported = exported.rename(columns={"sample_name": "sample-ID"})
    return exported[
        ["sample-ID", *[name for name in exported.columns if name != "sample-ID"]]
    ]


class WorkflowInputs:
    """One validated snapshot of the small metadata tables for DAG construction."""

    def __init__(self, config):
        self.config = config
        pep_directory = Path(config["pepfile"]).parent
        self.sample_sheet = str(
            config.get("sample-sheet", pep_directory / "sample.tsv")
        )
        self.sample_info = str(
            config.get("sample-info", pep_directory / "sample_info.txt")
        )
        self.metadata = read_table(config["metadata"], ",")
        self.samples = sample_rows(self.metadata, "sample_name", config["metadata"])
        if "run_date" not in self.samples.columns:
            raise ValueError("The metadata requires a 'run_date' column.")
        dates = self.samples["run_date"].unique()
        if len(dates) != 1 or not RUN_NAME.fullmatch(dates[0]) or ".." in dates[0]:
            raise ValueError(
                "Use one nonempty, safe run_date for all samples: letters, numbers, "
                "dots, underscores and hyphens; no spaces, slashes or '..'."
            )
        self.date = dates[0]
        self.info = None
        self.reads = []
        self.read_by_name = {}
        self.manifest_error = None
        if (
            not Path(self.sample_sheet).is_file()
            or not Path(self.sample_info).is_file()
        ):
            if config["include-data-prep"]:
                return
            raise ValueError(self.preparation_message)
        try:
            self._load_manifest()
        except ValueError as error:
            if not config["include-data-prep"]:
                raise
            # An explicit preparation invocation may replace stale tables. An
            # analysis invocation still fails when it requests its read inputs.
            self.manifest_error = str(error)
            self.info = None
            self.reads = []
            self.read_by_name = {}

    @property
    def preparation_message(self):
        return (
            f"Missing sample tables: provide {self.sample_sheet} and {self.sample_info}, "
            "or run the data_prep target with --config include-data-prep=true, "
            "then start a new analysis invocation."
        )

    def _load_manifest(self):
        sheet = read_table(self.sample_sheet, "\t")
        if sheet.columns[0] != "sample-id":
            raise ValueError(
                "The sample sheet must have sample-ID as its first column."
            )
        sheet_rows = sample_rows(sheet, "sample-id", self.sample_sheet)
        info = read_table(self.sample_info, ",")
        if info.columns[0] != "sample-id":
            raise ValueError("sample_info must have sample-ID as its first column.")
        info = sample_rows(info, "sample-id", self.sample_info)
        sample_ids = set(self.samples["sample_name"])
        if (
            set(sheet_rows["sample-id"]) != sample_ids
            or set(info["sample-id"]) != sample_ids
        ):
            raise ValueError(
                "Metadata, sample sheet and sample_info must contain the same sample IDs."
            )
        expected = export_sample_metadata(self.config["metadata"])
        expected.columns = expected.columns.str.lower()
        expected = expected.set_index("sample-id")
        actual = sheet.set_index("sample-id")
        if (
            not actual.index.is_unique
            or set(actual.index) != set(expected.index)
            or set(expected.columns) != set(actual.columns)
            or not actual.reindex(
                index=expected.index, columns=expected.columns
            ).equals(expected)
        ):
            raise ValueError(
                "The sample sheet is stale or differs from the source metadata. "
                "Regenerate it with data_prep, or make its values and type row match "
                "the source metadata's exported snapshot."
            )
        path_columns = (
            ["path1", "path2"] if self.config["datatype"] == PAIRED else ["path1"]
        )
        required = ["run_date", *path_columns]
        missing = sorted(set(required) - set(info.columns))
        if missing:
            raise ValueError(
                f"{self.sample_info} is missing columns: {', '.join(missing)}."
            )
        if info[required].apply(lambda column: column.str.strip().eq("")).any().any():
            raise ValueError(f"{self.sample_info} contains blank required values.")
        if not info["run_date"].eq(self.date).all():
            raise ValueError("sample_info run_date must match the metadata run_date.")
        if len(path_columns) == 2:
            for left, right in zip(info["path1"], info["path2"]):
                validate_read_pair(left, right)
        for column in path_columns:
            direction = str(path_columns.index(column) + 1)
            for sample_id, value in zip(info["sample-id"], info[column]):
                filename = Path(value).name
                match = CASAVA_READ.fullmatch(filename)
                if not match or match[1] != sample_id or match[3] != direction:
                    raise ValueError(
                        f"Invalid FASTQ path for sample {sample_id}: {value}. Expected "
                        f"{sample_id}_<sample-number>_L001_R{direction}_001.fastq.gz."
                    )
                if filename in self.read_by_name:
                    raise ValueError(
                        f"Duplicate FASTQ filename in sample_info: {filename}."
                    )
                self.read_by_name[filename] = value
                self.reads.append(value)
        if len({str(Path(value).resolve()) for value in self.reads}) != len(self.reads):
            raise ValueError("A FASTQ file is assigned more than once in sample_info.")
        if len({str(Path(value).parent.resolve()) for value in self.reads}) != 1:
            raise ValueError(
                "The CASAVA import requires all declared FASTQs in one directory."
            )
        self.info = info

    def input_reads(self):
        if self.info is None:
            raise ValueError(self.manifest_error or self.preparation_message)
        return list(self.reads)

    def input_read(self, filename):
        self.input_reads()
        try:
            return self.read_by_name[filename]
        except KeyError as error:
            raise ValueError(
                f"FASTQ is not declared in sample_info: {filename}."
            ) from error

    def data_directory(self):
        reads = self.input_reads()
        directory = Path(reads[0]).parent
        if directory.is_dir():
            extras = {path.name for path in directory.glob("*.fastq.gz")} - set(
                self.read_by_name
            )
            if extras:
                raise ValueError(
                    "The CASAVA import directory contains undeclared FASTQs: "
                    + ", ".join(sorted(extras))
                    + ". Use a directory containing only this run's declared reads."
                )
        return str(directory)

    def metadata_columns(self, kind):
        hints = self.metadata.loc[self.metadata["sample_name"] == "#q2:types"]
        if hints.empty:
            return []
        excluded = {name.strip().lower() for name in self.config["remove-columns"]}
        columns = [
            name for name in self.metadata.columns if hints.iloc[0][name] == kind
        ]
        if kind == "categorical":
            columns = [
                name
                for name in columns
                if "barcode" not in name
                and self.samples[name].nunique(dropna=False) > 1
            ]
        return [name for name in columns if name not in excluded]
