# Inspect, filter and export

```sh
syntenykit inspect tests/fixtures/two_blocks.collinearity --gene A.2 --anchors
syntenykit stats tests/fixtures/two_blocks.collinearity --min-anchors 3
syntenykit filter tests/fixtures/two_blocks.collinearity --orientation minus -o subset.collinearity
syntenykit export subset.collinearity -o anchors.tsv
```

All commands except `validate` accept whole-block filters. In `neighborhood` and `conservation`, `--gene` selects the focal gene and retains information from other blocks. For other commands the following filtering rules apply. Repeating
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

# SVG figures

![Relative block orientation and gene positions on synthetic sequences](../examples/links.svg)

```sh
syntenykit plot tests/fixtures/two_blocks.collinearity --kind map --bed-a tests/fixtures/genes.bed -o map.svg
syntenykit plot tests/fixtures/two_blocks.collinearity --kind matrix --bed-a tests/fixtures/genes.bed -o matrix.svg
syntenykit plot tests/fixtures/two_blocks.collinearity --kind sizes -o sizes.svg
syntenykit plot tests/fixtures/two_blocks.collinearity --kind dotplot --bed-a tests/fixtures/genes.bed -o dots.svg
syntenykit plot tests/fixtures/two_blocks.collinearity --kind links --bed-a tests/fixtures/genes.bed -o links.svg
```

Use the same names with Python, for example
`sk.plot(blocks, output, kind="map", bed_a=bed)`.

- The [circular map](../examples/map.svg) places column A on the left and B
  on the right. Each curve connects two gene midpoints. Arc lengths scale
  with annotated extents within each half. Rim bars count endpoints in
  28 equal intervals per sequence, with a shared maximum across both sides.
- The [matrix](../examples/matrix.svg) uses circle area for the number of
  pairs in a cell. Rows represent A and columns represent B. Both overviews
  color by A sequence in BED order, cycling after 12 colors.
- The [size distribution](../examples/sizes.svg) groups blocks by observed
  anchor count. Horizontal bars count blocks by orientation. Share uses
  all selected blocks. For ranges spanning a factor of 32 or more, bins
  grow geometrically. Bounds are inclusive.
- The [dot plot](../examples/dotplot.svg) locates each pair by its two gene
  midpoints. With a single A sequence and 2–12 B sequences, each partner
  has its own vertical scale. Above 12 pairs the busiest row also gets a
  close-up on the same horizontal scale. Use `--sequence-a NAME` to focus.
- [Link diagrams](../examples/links.svg) use ribbons spanning BED intervals
  with a minimum visible width. For up to 12 pairs on one A and up to
  three B sequences, a second panel shows positions. A guide marks
  repeated A positions. Plus and minus describe block orientation.

All kinds except `sizes` require [BED4+](https://genome.ucsc.edu/FAQ/FAQformat.html#format1)
with sequence, zero-based start, exclusive end and exact gene ID. A combined
BED works for both columns. Add `--bed-b` for a separate B index. Each
sequence and gene combination must be unique. Unresolved coordinates fail.
Sequences follow BED order from zero to their last annotated end. Crowded
labels may be shortened or omitted. Hover over marks in a standalone SVG
for details. No matching blocks produce no figure.

Run `python examples/figures.py` to regenerate the editable 180 mm SVGs.
The two overviews use a larger synthetic comparison generated in that script.
The other examples use the five pairs from the commands above. The colors
come from [ggpubfigs (Steenwyk & Rokas, 2021)](https://doi.org/10.1128/MRA.00871-21).
Text uses Lato and C059 where available, with system fallbacks.
Coordinate plots retain BED indices and selected pairs in memory.

# Orthogroup membership

```sh
syntenykit annotate tests/fixtures/two_blocks.collinearity --groups tests/fixtures/orthohmm_orthogroups.txt -o evidence.tsv
syntenykit plot tests/fixtures/two_blocks.collinearity --kind links --bed-a tests/fixtures/genes.bed --groups tests/fixtures/Orthogroups.tsv --species-a Alpha --species-b Beta -o membership.svg
```

![Membership evidence for each synthetic anchor](../examples/memberships.svg)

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
status**. With up to 12 pairs and an explicit species selection, the link
diagram compares all columns with the selected columns below the ribbons.
Legend counts refer to the selected columns. Hover over an anchor to inspect its candidates and orientation.

`--groups-format auto` recognizes the following membership files. Use a
membership table, never a count matrix.

- `orthohmm` accepts [OrthoHMM group lists](https://github.com/JLSteenwyk/orthohmm/blob/0525f8275fa8aaed4f59e3ca60bac0ed1cf548d7/tests/expected/orthohmm_orthogroups.txt)
  with one `OG0: gene1 gene2` record per line.
- `orthofinder` accepts [OrthoFinder tables](https://github.com/OrthoFinderLab/OrthoFinder/blob/c2142b862aea0ea8cfad71a32764572e4b086aa6/src/orthofinder/mcl_orthogroups/mcl.py#L145-L172)
  headed by `Orthogroup` followed by species columns with comma-separated IDs.
  A final `Total` column is reserved for count tables and is rejected.
  For HOG tables starting with `HOG`, `OG`, `Gene Tree Parent Clade`, the HOG
  is the membership key and species begin at column four.

Python provides `read_orthogroups(stream)`, `groups.for_species(a, b)`,
`groups.evidence(anchor)` and `annotate(blocks, groups, output)`. The index
stores all memberships. IDs are never split on periods or matched by prefix.
