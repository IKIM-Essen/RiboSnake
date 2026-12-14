"""Small local fixtures for the real Snakemake runner, without scientific tools."""

from __future__ import annotations

import csv
import gzip
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile

import yaml

ROOT = Path(__file__).resolve().parents[1]
RUN_DATE = "2022-03-17"
PAIRED = "SampleData[PairedEndSequencesWithQuality]"
SINGLE = "SampleData[SequencesWithQuality]"


def snakemake_executable() -> str:
    requested = os.environ.get("RIBOSNAKE_SNAKEMAKE")
    found = requested or shutil.which("snakemake")
    if not found or not Path(found).is_file():
        raise RuntimeError(
            "Native runner tests require the pinned Snakemake environment. "
            "Install .tests/requirements.txt and put its bin directory on PATH, "
            "or set RIBOSNAKE_SNAKEMAKE to that executable."
        )
    return str(Path(found).resolve())


class WorkflowFixture:
    """Use production rules with generated inputs in an isolated work directory.

    The FASTQs are valid small synthetic files. Files labelled as QIIME
    artifacts are deliberately marked mock payloads and are never passed to
    a real QIIME process. Full-workflow checks are dry runs only.
    """

    def __init__(self, *, source=ROOT, mode="DADA2", datatype=PAIRED, prepared=True):
        self.source = Path(source)
        self.temp = tempfile.TemporaryDirectory(prefix="ribosnake runner O'Brien ")
        self.work = Path(self.temp.name)
        self.date = RUN_DATE
        # A literal "NA" identifier must survive pandas parsing in real scripts.
        self.samples = ("NA", "Sample2", "Sample3", "Sample4")
        self.metadata = self.work / "config/pep/metadata.txt"
        self.sample_sheet = self.work / "config/pep/sample.tsv"
        self.sample_info = self.work / "config/pep/sample_info.txt"
        self.ledger = self.work / "mock-qiime-calls.jsonl"
        self.fail_once = self.work / "fail-next-tool-call.txt"
        self.config_path = self.work / "config/config.yaml"
        self.invocations = []
        self.config = yaml.safe_load(
            (self.source / ".tests/config/config.yaml").read_text(encoding="utf-8")
        )
        self.config.update(
            {
                "Modus": mode,
                "datatype": datatype,
                "include-data-prep": not prepared,
                "input": "incoming reads/",
                "data": "reads staged/",
                "output": "published results/",
                "metadata": "config/pep/metadata.txt",
                "threads": 2,
                "remove-columns": ["sample_name", "run_date", "individual"],
            }
        )
        self.config["sequence_joining"]["threads"] = 2
        self.config["metadata-parameters"].update(
            {
                name: "group"
                for name in (
                    "taxa-heatmap-column",
                    "beta-metadata-column",
                    "gneiss-metadata-column",
                    "absolute-taxa-name",
                )
            }
        )
        self.config["ancom"]["metadata-column"] = ["group"]
        self.config["longitudinal-params"].update(
            state_column="time",
            individual_id_column="individual",
            metric="age",
            group="group",
            **{"random-effects": "time"},
        )
        self.metadata.parent.mkdir(parents=True)
        (self.metadata.parent / "config.yaml").write_text(
            "pep_version: 2.0.0\n", encoding="utf-8"
        )
        self.metadata_rows = [
            ["sample_name", "run_date", "group", "age", "time", "individual"],
            [
                "#q2:types",
                "categorical",
                "categorical",
                "numeric",
                "numeric",
                "categorical",
            ],
            *[
                [
                    sample,
                    RUN_DATE,
                    "A" if index < 2 else "B",
                    str(index + 20),
                    str(index % 2),
                    f"P{index // 2 + 1}",
                ]
                for index, sample in enumerate(self.samples)
            ],
        ]
        self.write_rows(self.metadata, self.metadata_rows)
        self.read_paths = []
        sample_rows = []
        for index, sample in enumerate(self.samples, start=1):
            paths = []
            for read in (1, 2) if datatype == PAIRED else (1,):
                filename = f"{sample}_{index}_L001_R{read}_001.fastq.gz"
                incoming = self.work / "incoming reads" / filename
                incoming.parent.mkdir(exist_ok=True)
                rng = random.Random(index * 10 + read)
                fastq = "".join(
                    f"@{sample}.{read}.{record}\n"
                    + "".join(rng.choices("ACGT", k=200))
                    + "\n+\n"
                    + "I" * 200
                    + "\n"
                    for record in range(4)
                ).encode("ascii")
                incoming.write_bytes(gzip.compress(fastq, mtime=0))
                staged = self.work / "reads staged" / RUN_DATE / filename
                if prepared:
                    staged.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(incoming, staged)
                self.read_paths.append(staged)
                paths.append(str(staged.relative_to(self.work)))
            sample_rows.append([sample, RUN_DATE, *paths])
        self.info_rows = [
            [
                "sample-ID",
                "run_date",
                "path1",
                *(["path2"] if datatype == PAIRED else []),
            ],
            *sample_rows,
        ]
        self.sheet_rows = [
            ["sample-ID", *self.metadata_rows[0][1:]],
            *self.metadata_rows[1:],
        ]
        if prepared:
            self.write_rows(self.sample_sheet, self.sheet_rows, delimiter="\t")
            self.write_rows(self.sample_info, self.info_rows)
        resources = self.work / "resources"
        resources.mkdir()
        stylesheet = self.source / "resources/custom-stylesheet.css"
        if stylesheet.exists():
            shutil.copyfile(stylesheet, resources / stylesheet.name)
        self.write_config()
        tools = self.work / "test tools"
        tools.mkdir()
        mock = tools / "qiime"
        mock.write_text(
            f"#!{sys.executable}\n"
            + (ROOT / ".tests/mock_qiime.py").read_text(encoding="utf-8"),
            encoding="utf-8",
        )
        mock.chmod(0o755)
        self.env = os.environ.copy()
        self.env.update(
            PATH=str(tools)
            + os.pathsep
            + str(Path(snakemake_executable()).parent)
            + os.pathsep
            + self.env.get("PATH", ""),
            PYTHONHASHSEED="0",
            RIBOSNAKE_TEST_LEDGER=str(self.ledger),
            RIBOSNAKE_TEST_FAIL_ONCE=str(self.fail_once),
        )
        self.env.pop("SNAKEMAKE_PROFILE", None)

    @staticmethod
    def write_rows(path, rows, *, delimiter=","):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        with Path(path).open("w", encoding="utf-8", newline="") as handle:
            csv.writer(handle, delimiter=delimiter, lineterminator="\n").writerows(rows)

    def write_config(self):
        self.config_path.write_text(
            yaml.safe_dump(self.config, sort_keys=False), encoding="utf-8"
        )

    def run(self, *args, cores=2, timeout=60, expected=0, env=None):
        command = [
            snakemake_executable(),
            "--snakefile",
            str(self.source / "workflow/Snakefile"),
            "--directory",
            str(self.work),
            "--cores",
            str(cores),
            "--scheduler",
            "greedy",
            "--printshellcmds",
            "--show-failed-logs",
            *map(str, args),
        ]
        result = subprocess.run(
            command,
            cwd=self.work,
            env={**self.env, **(env or {})},
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=timeout,
            check=False,
        )
        self.invocations.append(result)
        (self.work / f"runner-{len(self.invocations):02d}.log").write_text(
            result.stdout, encoding="utf-8"
        )
        if expected is not None and result.returncode != expected:
            raise AssertionError(
                f"Snakemake returned {result.returncode}, expected {expected}.\n"
                f"Command: {command!r}\n{result.stdout[-18000:]}"
            )
        return result

    def calls(self):
        if not self.ledger.exists():
            return []
        return [
            json.loads(line)
            for line in self.ledger.read_text(encoding="utf-8").splitlines()
        ]

    def close(self):
        self.temp.cleanup()
