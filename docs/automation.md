# Python

```python
from pathlib import Path
import syntenykit

path = Path("tests/fixtures/two_blocks.collinearity")
try:
    with path.open(encoding="utf-8") as stream:
        result = syntenykit.stats(stream)
        print(result.blocks, result.anchor_rows, result.warnings)
except syntenykit.FormatError as exc:
    print(exc.diagnostic)
```

Pass a fresh text stream per call. Use `validate(stream)` for counts or
`iter_blocks(stream)` for typed headers and anchors. Exhaust the iterator to
validate the whole file. Each pass retains the current block and seen block IDs.
Statistics also store one entry per distinct gene ID.

Compose the block API with a fresh iterator for each analysis.

```python
from syntenykit import BlockFilter, filter_blocks, inspect_blocks, iter_blocks

with path.open(encoding="utf-8") as stream:
    selected = filter_blocks(iter_blocks(stream), BlockFilter(genes=("A.2",)))
    report = inspect_blocks(selected, include_anchors=True)
    print([r.header.block_id for r in report.records])  # [0, 1]
```

`summarize(blocks)`, `write_collinearity(blocks, output)` and
`export_tsv(blocks, output)` also consume block iterables. The Python writers
stream directly into a caller-provided text handle opened with `newline=""`.
An invalid tail can leave partial output in that handle. The CLI stages output
in memory and spills to a temporary file over 1 MiB. JSON with inline content
and inspection records are held in memory.

# Automation

```sh
syntenykit --help
syntenykit --version
syntenykit --describe
syntenykit validate --schema
syntenykit stats --schema
```

The catalogue lists positional arguments, flags, accepted choices and examples.
It and all per-command JSON Schemas are available offline. Schema version
`1` evolves independently of the tool version. JSON mode emits one object
on stdout. Failures have `ok=false`, `data=null` and one diagnostic with a
code, message, nullable one-based physical line and nullable block ID.
An unknown command has `command=null`.

| Exit | Meaning |
| --- | --- |
| 0 | Valid, possibly with warnings, or informational output |
| 1 | Invalid content |
| 2 | CLI usage error |
| 3 | I/O or gzip failure |

An agent can simulate a missing last row in memory and report the first
failure while preserving the original file.

```python
import json
import subprocess
from pathlib import Path

source = Path("tests/fixtures/two_blocks.collinearity")
partial = b"".join(source.read_bytes().splitlines(keepends=True)[:-1])
run = subprocess.run(["syntenykit", "validate", "-", "--json"],
                     input=partial, capture_output=True)
reply = json.loads(run.stdout)
if run.returncode:
    issue = reply["errors"][0]
    print(issue["code"], issue["line"], issue["message"])
    # E_ANCHOR_COUNT 7 Block 1 declares 2 anchors but contains 1.
    raise SystemExit(run.returncode)
```

Run `python -m pytest -q`, `python -m build` and `python tests/check_wheel.py`
to test, build both archives and exercise an isolated wheel install.
Regenerate the standalone schemas with `python tools/build_schemas.py` after
changing a response contract. CI checks the schemas and figures for drift.
