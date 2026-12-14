"""Bounded argv-recording fixture, never a QIIME implementation or artifact."""

import json
import os
from pathlib import Path
import sys

args = sys.argv[1:]
stage = " ".join(args[:2])
allowed = {
    "tools import",
    "cutadapt trim-paired",
    "cutadapt trim-single",
    "vsearch merge-pairs",
    "quality-filter q-score",
    "dada2 denoise-paired",
    "dada2 denoise-single",
}
if stage not in allowed:
    raise SystemExit(f"Mock tool refuses an untested stage: {stage}")
values = {}
flags = []
index = 2
while index < len(args):
    flag = args[index]
    if not flag.startswith("--") or flag in values or flag in flags:
        raise SystemExit(f"Malformed or duplicate fixture argument: {flag}")
    if index + 1 < len(args) and not args[index + 1].startswith("--"):
        values[flag] = args[index + 1]
        index += 2
    else:
        flags.append(flag)
        index += 1
for flag, value in values.items():
    if flag == "--input-path" or flag.startswith("--i-"):
        if not Path(value).exists():
            raise SystemExit(f"The fixture input is absent: {flag} {value}")
outputs = [
    value
    for flag, value in values.items()
    if flag == "--output-path" or flag.startswith("--o-")
]
if not outputs:
    raise SystemExit("No fixture output was declared")
record = {
    "fixture": "mock-qiime",
    "stage": stage,
    "argv": args,
    "options": values,
    "flags": flags,
}
ledger = Path(os.environ["RIBOSNAKE_TEST_LEDGER"])
with ledger.open("a", encoding="utf-8") as handle:
    handle.write(json.dumps(record, sort_keys=True) + "\n")
failure = Path(os.environ["RIBOSNAKE_TEST_FAIL_ONCE"])
if failure.exists() and failure.read_text(encoding="utf-8").strip() == stage:
    failure.unlink()
    partial = Path(outputs[0])
    partial.parent.mkdir(parents=True, exist_ok=True)
    partial.write_text(
        "INCOMPLETE MOCK OUTPUT; NOT A QIIME ARTIFACT\n", encoding="utf-8"
    )
    raise SystemExit("Deliberate fixture tool failure after a partial output")
for path in outputs:
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(
        "MOCK OUTPUT; NOT A QIIME ARTIFACT\n"
        + json.dumps(record, sort_keys=True)
        + "\n",
        encoding="utf-8",
    )
