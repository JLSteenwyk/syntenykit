# Candidate boundaries and conservation landscapes

Use a consistent reference in column A. For separate annotations pass
`--bed-a human.bed --bed-b mouse.bed` to both breakpoints and conservation.
A combined BED is sufficient when all loci resolve uniquely.

```sh
syntenykit breakpoints results.collinearity --bed-a genes.bed -o candidates.tsv
syntenykit breakpoints results.collinearity --bed-a genes.bed --map chr1 -o map.svg
syntenykit breakpoints results.collinearity --bed-a genes.bed --detail 1 -o evidence.svg
syntenykit conservation results.collinearity --bed-a genes.bed --all-genes -o scores.tsv
syntenykit landscape scores.tsv --bed-a genes.bed --bin-size 2000000 -o landscape.svg
syntenykit landscape scores.tsv --bed-a genes.bed --bin-size 2000000 --table -o bins.tsv
```

Substitute a retained reference sequence and a candidate number from your
table. Keep BEDs, filters and parameters identical across views. Candidate
numbers start at one and follow BED sequence order, then gene order. SVG is
the default figure format. PNG and PDF use the optional export dependencies.

## Evidence and limitations

Each distinct pair counts once. A pair is retained only if each endpoint has
one partner in its respective input column in the selected data. Excluded
counts distinct rejected A loci. Review exclusions in duplicated regions.
Coordinates are zero-based gene starts. Ranks include unpaired genes, sorted
by start, end and identifier on each sequence.

At each possible cut on A, require four retained pairs on each side
(`--support`, minimum 3). Each side must map monotonically to one B sequence,
with successive rank distances of at most 10 on both tracks (`--gap`).
Assign the first applicable category across the cut.

1. **Sequence switch** when the target sequence changes.
2. **Order reversal** when local directions differ. Adjacent competing
   cuts retain the larger absolute target step, preferring the earlier tie.
3. **Support gap** when the A rank step exceeds the limit.
4. **Order jump** when the target step exceeds the limit or opposes both runs.

The evidence table gives identities, directions, skipped A ranks and signed
target rank change (empty across sequences). Map symbols use the midpoint of
the two reference starts and can overlap. The detail view spaces genes
equally by order and groups different partner sequences separately.

These are descriptive candidates. Neither a specific event nor an exact
breakpoint follows from a change in anchor order. Filtering, duplicated loci,
uneven annotations and assembly gaps can generate signals. Short, noisy or
terminal changes may lack sufficient support. Entirely reversed collinear
sequences have no internal reversal.

## Landscape

Use the [all-genes score table](conservation.md). Select A (including a shared
AB namespace) or use `--side B` with the matching BED supplied to `--bed-a`.
Average defined partner scores within each focal locus, then average loci
by BED midpoint in zero-based half-open bins. The default width divides the
longest BED extent into about 120 bins. Tracks end at the last annotated
bin. Gray denotes no defined scores. Each occupied bin has equal visual width.
Use the table for precise values or more than 10,000 bins per track.

A triangle marks a local dip of at least 0.20 below both immediately adjacent
bins. All three bins must contain at least three scored loci each. The table
reports the smaller neighbor mean minus the focal mean and leaves this
contrast blank without sufficient data. This exploratory threshold has no
statistical significance interpretation. Inspect bin counts and vary bin width.

## Python

```python
import syntenykit as sk

with open("genes.bed") as stream:
    bed = sk.read_bed(stream)
with open("results.collinearity") as stream:
    result = sk.breakpoints(sk.iter_blocks(stream), bed_a=bed)
with open("candidates.tsv", "x", newline="") as stream:
    sk.write_boundaries(result, stream)
if result.events:
    overview = sk.boundary_map(result, result.events[0].sequence)
    detail = sk.boundary_detail(result, 1)
with open("scores.tsv") as stream:
    summary, svg = sk.landscape(stream, bed_a=bed)
```
