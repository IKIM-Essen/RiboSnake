"""Write the effective configuration as reusable YAML and standalone HTML."""

from html import escape
from pathlib import Path

import yaml


def display_value(value):
    if isinstance(value, (dict, list)):
        return yaml.safe_dump(value, sort_keys=False, allow_unicode=True).rstrip()
    if value is None:
        return "null"
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def export_parameters(snakemake):
    effective = snakemake.params.effective_config
    yaml_path = Path(snakemake.output.config)
    yaml_path.write_text(
        yaml.safe_dump(effective, sort_keys=False, allow_unicode=True),
        encoding="utf-8",
    )
    rows = "\n".join(
        '<tr><th scope="row">'
        + escape(str(key))
        + "</th><td><pre>"
        + escape(display_value(value))
        + "</pre></td></tr>"
        for key, value in effective.items()
    )
    document = (
        """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Effective RiboSnake configuration</title>
<style>
body { font-family: system-ui, sans-serif; max-width: 80rem; margin: auto; padding: 2rem; color: #17212b; }
table { width: 100%; border-collapse: collapse; }
th, td { padding: .8rem; border: 1px solid #cbd2d9; text-align: left; vertical-align: top; }
thead th { background: #edf2f7; }
tbody th { width: 28%; }
pre { margin: 0; white-space: pre-wrap; overflow-wrap: anywhere; }
</style>
</head>
<body>
<h1>Effective configuration</h1>
<p>These are the values used for this run after configuration file and command-line overrides.</p>
<p>Machine-readable companion: <code>"""
        + escape(yaml_path.name)
        + """</code>.</p>
<table>
<thead><tr><th scope="col">Field</th><th scope="col">Effective value</th></tr></thead>
<tbody>
"""
        + rows
        + """
</tbody>
</table>
</body>
</html>
"""
    )
    Path(snakemake.output.html).write_text(document, encoding="utf-8")
    Path(snakemake.log[0]).write_text(
        "Exported the effective configuration to HTML and YAML.\n", encoding="utf-8"
    )


if __name__ == "__main__":
    export_parameters(snakemake)
