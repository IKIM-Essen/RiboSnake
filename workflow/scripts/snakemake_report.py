"""Render a native Snakemake report with the producing run's configuration."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import yaml


def render_report(snakemake):
    workdir = Path(snakemake.params.workdir).resolve(strict=True)
    snakefile = Path(snakemake.params.snakefile).resolve(strict=True)
    report = Path(snakemake.output[0])
    if not report.is_absolute():
        report = workdir / report

    # CLI key=value reconstruction loses nested values and quoting. A native
    # YAML config file preserves the effective values after all outer overrides.
    with TemporaryDirectory(prefix="ribosnake-report-") as temporary:
        snapshot = Path(temporary) / "effective-config.yaml"
        with snapshot.open("w", encoding="utf-8") as handle:
            yaml.safe_dump(snakemake.params.effective_config, handle, sort_keys=False)

        command = [
            sys.executable,
            "-m",
            "snakemake",
            "--snakefile",
            str(snakefile),
            "--directory",
            str(workdir),
            "--configfile",
            str(snapshot),
            "--replace-workflow-config",
            "--profile",
            "none",
            "--workflow-profile",
            "none",
            # The outer workflow owns the lock. --report renders existing
            # results; it does not schedule another analysis execution.
            "--nolock",
            "--report",
            str(report),
        ]
        with open(snakemake.log[0], "w", encoding="utf-8") as log:
            subprocess.run(
                command,
                cwd=workdir,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )


if __name__ == "__main__":
    render_report(snakemake)
