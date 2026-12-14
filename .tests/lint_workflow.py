"""Run native lint with valid generated metadata and no external datasets."""

from runner_test_support import WorkflowFixture


def main():
    failed = False
    for mode in ("DADA2", "vsearch", "reduced"):
        fixture = WorkflowFixture(mode=mode)
        try:
            result = fixture.run("--lint", expected=None)
            print(f"Native lint: Modus={mode}")
            print(result.stdout)
            failed = failed or result.returncode != 0
        finally:
            fixture.close()
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
