# Formats

Choose an input dialect explicitly. All commands default to `--format mcscanx`.
Python accepts `format="jcvi"` or `format="tsv"` on `iter_blocks`, `validate` and
`stats`. All accept plain text. The CLI also accepts gzip files and plain stdin.

```sh
syntenykit inspect tests/fixtures/two_blocks.anchors --format jcvi --anchors
syntenykit export tests/fixtures/two_blocks.anchors --format jcvi | syntenykit stats - --format tsv
```

## JCVI anchors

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
its side. The five upstream [JCVI anchor fixtures](https://github.com/tanghaibao/jcvi/tree/90e3811f7c04293689b52be61be31d379806031e/tests/compara)
matched the [JCVI reader](comparison.md) in block boundaries, gene pairs and score tokens (154 blocks, 1,968 rows).

## SyntenyKIT TSV

`--format tsv` reopens the exact 13-column `export` table. Blocks must be
contiguous and have identical header fields on every row. Empty metadata
fields represent unknown JCVI values. Format errors refer to physical
TSV lines. Parsed records retain the original header and anchor line numbers.
A header alone is a valid zero-block table. Use `filter` to keep the
input format. The toolkit never fabricates MCScanX metadata from JCVI.

## MCScanX collinearity

```sh
syntenykit validate "my results.collinearity.gz"
syntenykit stats - --json < results.collinearity
```

Use UTF-8 with LF or CRLF. Files may be gzip compressed. Standard input is
uncompressed. Blank lines, leading padding, spaces, tabs and comments beginning
with `#` are accepted. Lines starting with `## Alignment` must be valid headers.

```text
# Alignment 0: score=120.0 e_value=1e-20 N=1 aa1&bb1 plus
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
