# Inspect, filter and export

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

# SVG figures

![Relative block orientation and gene positions on synthetic sequences](../examples/links.svg)

```sh
syntenykit plot tests/fixtures/two_blocks.collinearity --kind sizes -o sizes.svg
syntenykit plot tests/fixtures/two_blocks.collinearity --kind dotplot --bed-a tests/fixtures/genes.bed -o dots.svg
syntenykit plot tests/fixtures/two_blocks.collinearity --kind links --bed-a tests/fixtures/genes.bed -o links.svg
```

- [Size distribution](../examples/sizes.svg) uses observed anchor counts. For ranges
  spanning a factor of 32 or more, bins grow geometrically to show the long
  tail. Labels give inclusive bounds. The vertical axis always counts blocks.
- [Dot plots](../examples/dotplot.svg) and link diagrams place anchor endpoints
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

# Orthogroup membership

```sh
syntenykit annotate tests/fixtures/two_blocks.collinearity --groups tests/fixtures/orthohmm_orthogroups.txt -o evidence.tsv
syntenykit plot tests/fixtures/two_blocks.collinearity --kind links --bed-a tests/fixtures/genes.bed --groups tests/fixtures/Orthogroups.tsv -o membership.svg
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
status**. Hover over an anchor to inspect its candidates and orientation.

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
