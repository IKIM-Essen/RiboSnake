"""Stage this run's reads once and write complete, repeatable sample tables."""

from pathlib import Path
import hashlib
import os
import shutil
import tempfile

import pandas as pd

from workflow_inputs import CASAVA_READ, export_sample_metadata, validate_read_pair


def same_file_content(source, destination):
    if source.stat().st_size != destination.stat().st_size:
        return False

    def digest(filename):
        value = hashlib.sha256()
        with filename.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                value.update(block)
        return value.digest()

    return digest(source) == digest(destination)


def atomic_table(frame, destination, separator):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", dir=destination.parent, delete=False
    ) as handle:
        temporary = Path(handle.name)
        try:
            frame.to_csv(handle, sep=separator, index=False)
            handle.flush()
            os.fsync(handle.fileno())
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise
    try:
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)


def prepare(snakemake):
    metadata = pd.read_csv(snakemake.input.metadata, dtype=str, keep_default_na=False)
    metadata.columns = metadata.columns.str.strip().str.lower()
    samples = metadata.loc[metadata["sample_name"] != "#q2:types"]
    names = samples["sample_name"].tolist()
    date = samples["run_date"].iloc[0]
    source = Path(snakemake.params.source)
    destination = Path(snakemake.params.staging) / date
    paired = snakemake.params.datatype == "SampleData[PairedEndSequencesWithQuality]"
    directions = ("1", "2") if paired else ("1",)
    candidates = {}
    for value in snakemake.input.reads:
        filename = Path(value)
        match = CASAVA_READ.fullmatch(filename.name)
        if not match or match[1] not in names or match[3] not in directions:
            continue
        key = (match[1], match[3])
        if key in candidates:
            raise ValueError(f"More than one read file for sample/direction {key}.")
        if filename.stat().st_size == 0:
            raise ValueError(f"Empty FASTQ file: {filename}.")
        candidates[key] = filename
    missing = [
        f"{name} R{direction}"
        for name in names
        for direction in directions
        if (name, direction) not in candidates
    ]
    if missing:
        raise ValueError(f"Missing FASTQs in {source}: {', '.join(missing)}.")
    if paired:
        for name in names:
            validate_read_pair(candidates[(name, "1")], candidates[(name, "2")])
    destination.mkdir(parents=True, exist_ok=True)
    expected_names = {filename.name for filename in candidates.values()}
    extras = {
        filename.name for filename in destination.glob("*.fastq.gz")
    } - expected_names
    if extras:
        raise ValueError(
            "Staging contains reads from another sample set. Choose a new data directory; existing reads were retained."
        )
    to_copy = []
    for filename in candidates.values():
        staged = destination / filename.name
        if filename.resolve() == staged.resolve():
            continue
        if staged.exists():
            if not same_file_content(filename, staged):
                raise ValueError(
                    f"Staged FASTQ differs from its source: {staged}. Choose a new data directory."
                )
            continue
        to_copy.append((filename, staged))
    for filename, staged in to_copy:
        descriptor, temporary_name = tempfile.mkstemp(
            dir=destination, prefix=".staging-"
        )
        os.close(descriptor)
        temporary = Path(temporary_name)
        try:
            shutil.copy2(filename, temporary)
            os.replace(temporary, staged)
        finally:
            temporary.unlink(missing_ok=True)
    records = []
    for name in names:
        record = {"sample-ID": name, "run_date": date}
        for direction in directions:
            record[f"path{direction}"] = str(
                destination / candidates[(name, direction)].name
            )
        records.append(record)
    exported = export_sample_metadata(snakemake.input.metadata)
    atomic_table(exported, snakemake.output.metadata, "\t")
    atomic_table(pd.DataFrame(records), snakemake.output.sample_info, ",")
    with open(snakemake.log[0], "w") as log:
        print(
            f"Prepared {len(names)} samples in {destination}; existing matching reads were reused.",
            file=log,
        )


if __name__ == "__main__":
    prepare(snakemake)
