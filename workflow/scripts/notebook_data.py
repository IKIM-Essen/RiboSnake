"""Read small, already exported RiboSnake tables for a graphics-only review.

This module does not run QIIME, read sequence files, or change the analysis.
The matrices are the existing level-6 taxonomy collapse of
``table-cluster-filtered.qza``, before the separate organelle-taxon exclusion.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from io import StringIO
from numbers import Integral
from pathlib import Path
import stat

import numpy as np
import pandas as pd
import yaml

MAX_INPUT_BYTES = 64 * 1024 * 1024
MAX_MATRIX_CELLS = 2_000_000
MAX_TOP_TAXA = 30
RELATIVE_TOLERANCE = 1e-8
MAX_COUNT = np.iinfo(np.int64).max
STAGE_LABEL = (
    "Taxonomy level 6 from table-cluster-filtered.qza, after abundance filtering "
    "and before the separate mitochondria/chloroplast exclusion"
)


class ReviewDataError(ValueError):
    """The supplied exported tables cannot support an unambiguous review."""


@dataclass(frozen=True)
class ReviewData:
    counts: pd.DataFrame
    relative: pd.DataFrame
    metadata: pd.DataFrame
    config: dict
    totals: pd.Series
    summary: pd.DataFrame
    missing_samples: list[str]

    @property
    def zero_depth_samples(self) -> list[str]:
        return self.totals.index[self.totals.eq(0)].tolist()

    @property
    def eligible_sample_ids(self) -> list[str]:
        return self.totals.index[self.totals.gt(0)].tolist()

    @property
    def stage_label(self) -> str:
        return STAGE_LABEL


@dataclass(frozen=True)
class TopTaxa:
    counts: pd.DataFrame
    relative: pd.DataFrame
    selected_taxa: list[str]
    other_taxa: list[str]
    other_label: str | None


def _read_text(filename, label):
    path = Path(filename)
    try:
        information = path.stat()
        if not stat.S_ISREG(information.st_mode):
            raise ReviewDataError(f"{label} must be a regular exported file: {path}")
        if information.st_size > MAX_INPUT_BYTES:
            raise ReviewDataError(
                f"{label} exceeds the {MAX_INPUT_BYTES}-byte review limit: {path}"
            )
        with path.open("rb") as handle:
            content = handle.read(MAX_INPUT_BYTES + 1)
        if len(content) > MAX_INPUT_BYTES:
            raise ReviewDataError(f"{label} grew beyond the review size limit: {path}")
        return content.decode("utf-8-sig")
    except (OSError, UnicodeError) as error:
        raise ReviewDataError(f"Cannot read {label} as UTF-8: {path}") from error


def _rows(text, label):
    try:
        for row in csv.reader(StringIO(text), delimiter="\t", strict=True):
            if row:
                yield row
    except csv.Error as error:
        raise ReviewDataError(f"Malformed tab-separated {label}: {error}") from error


def _unique(values, label):
    if any(not value.strip() for value in values):
        raise ReviewDataError(f"{label} contains a blank identifier.")
    if len(set(values)) != len(values):
        raise ReviewDataError(f"{label} contains duplicate identifiers.")


def _metadata(filename):
    rows = iter(_rows(_read_text(filename, "sample metadata"), "sample metadata"))
    header = next(rows, [])
    if not header or header[0].lower() != "sample-id":
        raise ReviewDataError("Sample metadata must begin with the sample-ID column.")
    _unique(header, "Metadata columns")
    records = []
    type_rows = 0
    for row in rows:
        if len(row) != len(header):
            raise ReviewDataError(
                "A metadata row has a different number of fields from its header."
            )
        if row[0] == "#q2:types":
            type_rows += 1
            if type_rows > 1:
                raise ReviewDataError(
                    "Sample metadata has more than one #q2:types row."
                )
            continue
        if row[0].startswith("#q2:"):
            raise ReviewDataError(
                "This review expects the exported metadata and its optional #q2:types row."
            )
        records.append(row)
    if not records:
        raise ReviewDataError("Sample metadata contains no sample rows.")
    _unique([row[0] for row in records], "Metadata sample IDs")
    frame = pd.DataFrame(records, columns=["sample-ID", *header[1:]], dtype=str)
    return frame.set_index("sample-ID")


def _number(value, label, *, counts):
    try:
        number = Decimal(value.strip())
    except (InvalidOperation, ValueError) as error:
        raise ReviewDataError(
            f"{label} contains a missing or nonnumeric value."
        ) from error
    if not number.is_finite() or number < 0:
        raise ReviewDataError(f"{label} values must be finite and nonnegative.")
    if counts:
        if number != number.to_integral_value():
            raise ReviewDataError(
                "Count values must be integers; values are never rounded."
            )
        if number > int(MAX_COUNT):
            raise ReviewDataError(
                "A count exceeds the supported signed 64-bit integer range."
            )
        return int(number)
    if number > 1:
        raise ReviewDataError(
            "Relative-frequency values must be fractions between 0 and 1, not percentages."
        )
    return float(number)


def _matrix(filename, label, sample_ids, *, counts):
    rows = iter(_rows(_read_text(filename, label), label))
    header = next(rows, [])
    if len(header) == 1 and header[0].startswith("# Constructed from biom file"):
        header = next(rows, [])
    if not header or header[0] != "#OTU ID":
        raise ReviewDataError(
            f"{label} requires a BIOM TSV header beginning with #OTU ID."
        )
    # BIOM can append observation metadata after the numeric sample columns.
    # A declared sample called 'taxonomy' is numeric, never silently discarded.
    has_taxonomy = (
        len(header) > 1 and header[-1] == "taxonomy" and "taxonomy" not in sample_ids
    )
    columns = header[1:-1] if has_taxonomy else header[1:]
    if not columns:
        raise ReviewDataError(f"{label} contains no sample columns.")
    _unique(columns, f"{label} sample IDs")
    if len(columns) > MAX_MATRIX_CELLS:
        raise ReviewDataError(
            f"{label} exceeds the {MAX_MATRIX_CELLS}-cell review limit."
        )
    taxa = []
    values = []
    total = 0
    for row in rows:
        if len(row) != len(header):
            raise ReviewDataError(
                f"A {label} row has a different number of fields from its header."
            )
        if (len(taxa) + 1) * len(columns) > MAX_MATRIX_CELLS:
            raise ReviewDataError(
                f"{label} exceeds the {MAX_MATRIX_CELLS}-cell review limit."
            )
        numeric = row[1:-1] if has_taxonomy else row[1:]
        parsed = [_number(value, label, counts=counts) for value in numeric]
        if counts:
            total += sum(parsed)
            if total > int(MAX_COUNT):
                raise ReviewDataError(
                    "The count total exceeds the supported signed 64-bit integer range."
                )
        taxa.append(row[0])
        values.append(parsed)
    if not taxa:
        raise ReviewDataError(f"{label} contains no taxonomy rows.")
    _unique(taxa, f"{label} taxonomy IDs")
    return pd.DataFrame(
        values,
        index=pd.Index(taxa, name="taxonomy"),
        columns=pd.Index(columns, name="sample-ID"),
        dtype=np.int64 if counts else np.float64,
    )


def load_review_data(counts_path, relative_path, metadata_path, config_path):
    """Load and validate existing results without changing their identities.

    Relative values must agree with counts / sample total within
    ``RELATIVE_TOLERANCE`` (absolute tolerance, zero relative tolerance).
    A zero-depth column must contain zeros in both files; its composition is
    undefined, and it is excluded from mean-fraction and prevalence denominators.
    Metadata samples absent from both result matrices are recorded separately.
    """
    metadata = _metadata(metadata_path)
    sample_ids = set(metadata.index)
    counts = _matrix(counts_path, "counts table", sample_ids, counts=True)
    relative = _matrix(
        relative_path, "relative-frequency table", sample_ids, counts=False
    )
    if set(counts.index) != set(relative.index) or set(counts.columns) != set(
        relative.columns
    ):
        raise ReviewDataError(
            "Counts and relative tables must have the same taxonomy and sample IDs."
        )
    relative = relative.reindex(index=counts.index, columns=counts.columns)
    absent = [sample for sample in counts.columns if sample not in sample_ids]
    if absent:
        raise ReviewDataError(
            "Table samples are missing from the metadata: " + ", ".join(absent)
        )
    try:
        config = yaml.safe_load(_read_text(config_path, "effective configuration"))
    except yaml.YAMLError as error:
        raise ReviewDataError(
            "The effective configuration is not valid YAML."
        ) from error
    if not isinstance(config, dict):
        raise ReviewDataError("The effective configuration must be a YAML mapping.")

    totals = counts.sum(axis=0).rename("total_count")
    eligible = totals.index[totals.gt(0)]
    zero_depth = totals.index[totals.eq(0)]
    if relative.loc[:, zero_depth].ne(0).any().any():
        raise ReviewDataError(
            "A zero-depth sample must have zero relative values; its composition is undefined."
        )
    if len(eligible):
        expected = counts.loc[:, eligible].div(totals.loc[eligible], axis="columns")
        if not np.isclose(
            relative.loc[:, eligible].to_numpy(),
            expected.to_numpy(),
            rtol=0,
            atol=RELATIVE_TOLERANCE,
        ).all():
            raise ReviewDataError(
                "Relative frequencies disagree with counts / sample totals."
            )
        if not np.isclose(
            relative.loc[:, eligible].sum(axis=0).to_numpy(),
            1,
            rtol=0,
            atol=RELATIVE_TOLERANCE,
        ).all():
            raise ReviewDataError(
                "Relative frequencies do not sum to one for a positive-depth sample."
            )

    detected = counts.loc[:, eligible].gt(0).sum(axis=1)
    summary = pd.DataFrame(
        {
            "total_count": counts.sum(axis=1),
            "mean_fraction": relative.loc[:, eligible].mean(axis=1),
            "detected_samples": detected,
            "eligible_samples": len(eligible),
            "prevalence_fraction": (
                detected / len(eligible) if len(eligible) else np.nan
            ),
        }
    )
    return ReviewData(
        counts=counts,
        relative=relative,
        metadata=metadata,
        config=config,
        totals=totals,
        summary=summary,
        missing_samples=[
            sample for sample in metadata.index if sample not in counts.columns
        ],
    )


def top_taxa(data: ReviewData, n=12) -> TopTaxa:
    """Select by summed counts, retaining omitted mass in an explicit Other row.

    Ties use the complete taxonomy string. The original per-sample denominator
    is retained, including zeros. No taxon is removed or renamed in the source.
    """
    if isinstance(n, bool) or not isinstance(n, Integral) or not 1 <= n <= MAX_TOP_TAXA:
        raise ReviewDataError(
            f"The displayed taxon count must be an integer from 1 to {MAX_TOP_TAXA}."
        )
    ranked = sorted(
        data.counts.index,
        key=lambda taxon: (-int(data.summary.at[taxon, "total_count"]), taxon),
    )
    selected = ranked[: int(n)]
    omitted = ranked[int(n) :]
    counts = data.counts.loc[selected].copy()
    relative = data.relative.loc[selected].copy()
    other_label = None
    if omitted:
        other_label = "Other"
        suffix = 1
        while other_label in data.counts.index:
            other_label = f"Other (remaining taxa {suffix})"
            suffix += 1
        counts.loc[other_label] = data.counts.loc[omitted].sum(axis=0)
        relative.loc[other_label] = data.relative.loc[omitted].sum(axis=0)
    return TopTaxa(counts, relative, selected, omitted, other_label)
