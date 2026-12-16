# SyntenyKIT

Work with existing MCScanX and JCVI synteny results offline with Python 3.10+.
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
  "tool_version": "0.5.0",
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

## Inspect, filter and export

```sh
syntenykit inspect tests/fixtures/two_blocks.collinearity --gene A.2 --anchors
syntenykit stats tests/fixtures/two_blocks.collinearity --min-anchors 3
syntenykit filter tests/fixtures/two_blocks.collinearity --orientation minus -o subset.collinearity
syntenykit export subset.collinearity -o anchors.tsv
```

All commands except `validate` accept whole-block filters. Repeating
`--block-id`, `--gene` or `--sequence` selects alternatives within each flag.
Different flags must all match. Gene and sequence matching is case-sensitive
on either side. Use `--sequence-a` and `--sequence-b` for an ordered pair.
`--orientation` takes `plus`, `minus` or `unknown`. Limits on `--min-anchors`,
`--max-anchors`, `--min-score` and `--max-e-value` are inclusive. A gene match
keeps every row of its block. Use `inspect --anchors` to include those rows.

`filter` normalizes layout and omits comments and preamble totals. `export`
writes tab-separated fields with CSV quoting. It preserves block and row
indices, header and row line numbers, gene IDs, labels and numeric tokens.
This is lossless for parsed fields. It does not reproduce whitespace or comments.

File-producing commands validate the entire input before emitting output.
Default output is UTF-8 on stdout. Use `-o FILE` for a new file or `-o FILE.gz`
for gzip. Existing files are protected. With `--json`, the output text is in
`data.content` unless a file was requested, in which case it is null.
No matches yield `W_NO_MATCHES`. An empty MCScanX selection writes no file and
an empty TSV contains only column headings.

## SVG figures

![Relative block orientation and gene positions on synthetic sequences](examples/links.svg)

```sh
syntenykit plot tests/fixtures/two_blocks.collinearity --kind sizes -o sizes.svg
syntenykit plot tests/fixtures/two_blocks.collinearity --kind dotplot --bed-a tests/fixtures/genes.bed -o dots.svg
syntenykit plot tests/fixtures/two_blocks.collinearity --kind links --bed-a tests/fixtures/genes.bed -o links.svg
```

- [Size distribution](examples/sizes.svg) uses observed anchor counts. For ranges
  spanning a factor of 32 or more, bins grow geometrically to show the long
  tail. Labels give inclusive bounds. The vertical axis always counts blocks.
- [Dot plots](examples/dotplot.svg) and link diagrams place anchor endpoints
  at the midpoints of [BED4+](https://genome.ucsc.edu/FAQ/FAQformat.html#format1)
  intervals. Supply sequence, zero-based start, exclusive end and exact gene ID.
  A combined BED works for both columns. Add `--bed-b` for a separate B index.
  Each sequence and gene combination must be unique. Unresolved coordinates fail.
- Each axis uses the input BED order for selected sequences. Segments run
  from zero to the last annotated end on that sequence. Scales are independent
  between A and B. Labels are thinned when crowded. Filter to a smaller set of
  blocks for detail. Hover over a mark in a standalone SVG for source IDs.
  No matching blocks produce no figure.

Run `python examples/figures.py` to regenerate the editable 180 mm SVGs with
the standard library. Colors follow the contrast_three and cividis_eight
palettes in pypubfigs, the Python implementation of
[ggpubfigs (Steenwyk & Rokas, 2021)](https://doi.org/10.1128/MRA.00871-21).
Coordinate plots store the BED indices and one mark per selected anchor.

## Orthogroup membership

```sh
syntenykit annotate tests/fixtures/two_blocks.collinearity --groups tests/fixtures/orthohmm_orthogroups.txt -o evidence.tsv
syntenykit plot tests/fixtures/two_blocks.collinearity --kind links --bed-a tests/fixtures/genes.bed --groups tests/fixtures/Orthogroups.tsv -o membership.svg
```

![Membership evidence for each synthetic anchor](examples/memberships.svg)

`annotate` keeps each anchor once and appends four TSV columns. Parse the table
with a tab-delimited CSV reader, then decode `memberships_a`, `memberships_b`
and `shared_groups` as JSON arrays. Each membership includes its group ID,
species column (or null) and input line. `status` follows these rules in order.

| Status | Evidence |
| --- | --- |
| ambiguous | Either ID has multiple candidate memberships, even within one group |
| unmapped | One or both IDs have no membership |
| shared | Each ID has one membership and the groups agree |
| disjoint | Each ID has one membership and the groups differ |

Shared membership alone cannot establish pairwise orthology. Exact IDs
can recur across species. Use `--species-a Alpha --species-b Beta` to restrict
the example to known columns. That resolves both ambiguous rows involving
`A.2`. With `--groups`, link and dot plot legends count **anchors by membership
status**. Hover over an anchor to inspect its candidates and orientation.

`--groups-format auto` recognizes the following membership files. Use a
membership table, never a count matrix.

- `orthohmm` accepts [OrthoHMM group lists](https://github.com/JLSteenwyk/orthohmm/blob/0525f8275fa8aaed4f59e3ca60bac0ed1cf548d7/tests/expected/orthohmm_orthogroups.txt)
  with one `OG0: gene1 gene2` record per line.
- `orthofinder` accepts [OrthoFinder tables](https://github.com/OrthoFinderLab/OrthoFinder/blob/c2142b862aea0ea8cfad71a32764572e4b086aa6/src/orthofinder/mcl_orthogroups/mcl.py#L145-L172)
  headed by `Orthogroup` followed by species columns with comma-separated IDs.
  For HOG tables starting with `HOG`, `OG`, `Gene Tree Parent Clade`, the HOG
  is the membership key and species begin at column four.

Python provides `read_orthogroups(stream)`, `groups.for_species(a, b)`,
`groups.evidence(anchor)` and `annotate(blocks, groups, output)`. The index
stores all memberships. IDs are never split on periods or matched by prefix.

## Formats

Choose an input dialect explicitly. All commands default to `--format mcscanx`.
Python accepts `format="jcvi"` or `format="tsv"` on `iter_blocks`, `validate` and
`stats`. All accept plain text. The CLI also accepts gzip files and plain stdin.

```sh
syntenykit inspect tests/fixtures/two_blocks.anchors --format jcvi --anchors
syntenykit export tests/fixtures/two_blocks.anchors --format jcvi | syntenykit stats - --format tsv
```

### JCVI anchors

`--format jcvi` reads the [JCVI AnchorFile writer's dialect](https://github.com/tanghaibao/jcvi/blob/90e3811f7c04293689b52be61be31d379806031e/src/jcvi/compara/base.py#L87-L98).
Each block begins with a standalone `###` followed by one or more rows of
two gene IDs and an integer score, optionally suffixed with `L` for lifted
anchors. Empty blocks fail. With no declared count, a missing final row
in a nonempty block is undetectable. Observed counts supply N. Block and
row indices start at zero in file order and are regenerated on reading a
filtered JCVI file. Use TSV to preserve them.

Block scores, E-values, sequence labels and orientations are unavailable.
Inspection returns nulls. Filters on unavailable fields give no matches.
`stats` adds `unknown_blocks` to JSON when positive. Python exposes that
count as a property. Coordinate plots require a unique BED hit per ID on
its side. The four upstream [JCVI anchor fixtures](https://github.com/tanghaibao/jcvi/tree/90e3811f7c04293689b52be61be31d379806031e/tests/compara)
matched independent counts (84 blocks, 1,003 rows in total).

### SyntenyKIT TSV

`--format tsv` reopens the exact 13-column `export` table. Blocks must be
contiguous and have identical header fields on every row. Empty metadata
fields represent unknown JCVI values. Format errors refer to physical
TSV lines. Parsed records retain the original header and anchor line numbers.
A header alone is a valid zero-block table. Use `filter` to keep the
input format. The toolkit never fabricates MCScanX metadata from JCVI.

### MCScanX collinearity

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

## Automation

```sh
syntenykit --help
syntenykit --version
syntenykit --describe
syntenykit validate --schema
syntenykit stats --schema
```

The catalogue and per-command JSON Schemas are available offline. Schema version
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
