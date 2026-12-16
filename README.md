# SyntenyKIT

Check one existing MCScanX collinearity file offline with Python 3.10+.
Both entry points use the same standard-library reader. No MCScanX installation is required.

## Try it from the checkout

In a virtual environment, run these commands from the repository root.

```sh
python -m pip install -e ".[dev]"
syntenykit validate tests/fixtures/two_blocks.collinearity --json
syntenykit stats tests/fixtures/two_blocks.collinearity --json
```

After release, install with `pip install syntenykit`. Use `python -m syntenykit`
interchangeably with `syntenykit`. Omit `--json` for a short human summary.

Validation reports 2 blocks and 5 anchor rows. The full statistics for the
[synthetic fixture](tests/fixtures/two_blocks.collinearity) are

```json
{
  "schema_version": "1",
  "tool_version": "0.1.0",
  "command": "stats",
  "ok": true,
  "data": {
    "blocks": 2,
    "anchor_rows": 5,
    "distinct_gene_ids": 9,
    "plus_blocks": 1,
    "minus_blocks": 1,
    "min_anchors": 2,
    "max_anchors": 3,
    "mean_anchors": 2.5
  },
  "warnings": [],
  "errors": []
}
```

Each alignment contributes one block. Each row contributes one anchor pair.
Minimum, maximum and arithmetic mean use observed rows per block. These sizes
have no base-pair units. The global union of both ID columns preserves case,
punctuation and version suffixes. `A.2` occurs twice and counts once.
Plus and minus count relative block orientations. The file alone cannot
establish individual gene strands, species boundaries, genome gene counts,
coverage or one-to-one orthology.

## Input and compatibility

```sh
syntenykit validate "my results.collinearity.gz"
syntenykit stats - --json < results.collinearity
```

Use UTF-8 with LF or CRLF. Files may be gzip compressed. Standard input is
uncompressed. Blank lines, leading padding, spaces, tabs and comments beginning
with `#` are accepted. Lines starting with `## Alignment` must be valid headers.

```text
## Alignment 0: score=120.0 e_value=1e-20 N=1 aa1&bb1 plus
  0-  0: A.1 B.1 1e-30
```

- Block and row indices are nonnegative integers. Block IDs are unique.
  Each row repeats its block ID and has a unique index within that block.
  Gaps in indices are allowed. Positive N must equal the row count at the
  next header or EOF. Mismatches point to the opening header.
- Sequence labels are opaque nonempty tokens separated by `&`. Orientation
  is `plus` or `minus`. Two whitespace-delimited gene IDs may repeat.
  Score, E-value and the final row value retain their decimal tokens,
  including zero and scientific notation. Non-finite numbers are rejected.
  The reader assigns no additional meaning to the final value.
- Empty and unrelated comment-only files fail. A Parameters banner followed
  by `# MATCH_SIZE:` with an integer and no blocks produces `W_NO_BLOCKS`,
  zero counts and null size statistics. A truncated preamble can look identical
  to a genuine empty result. Comment totals are ignored.

Compatibility is limited to this dialect of the
[MCScanX writer](https://github.com/wyp1125/MCScanX/blob/0956cb8f900c152e2be8ba3196829e50ab454b94/out_utils.cc#L44-L67).
For an independent check we ran that revision's MCScanX with its
[bundled data/example inputs](https://github.com/wyp1125/MCScanX/tree/0956cb8f900c152e2be8ba3196829e50ab454b94/data).
Independent header and row counts agreed with 1,284 blocks (682 plus and
602 minus), 56,085 anchors and 61,697 distinct IDs. Tests use synthetic data only.

## Python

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

## Automation

```sh
syntenykit --help
syntenykit --version
syntenykit --describe
syntenykit validate --schema
syntenykit stats --schema
```

The catalogue and both JSON Schemas are available offline. Schema version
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
