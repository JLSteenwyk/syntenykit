# Comparing candidate duplicates

The experimental `duplicates` command compares all distinct anchored
partners of a reference locus in each target. It accepts the
[multi-species manifest](multispecies.md) with **one or more** targets.
Keep column A as the reference throughout. Reverse the input relationships
and coordinate tracks to ask the opposite question.

```sh
syntenykit duplicates comparisons.tsv --orthogroups Orthogroups.tsv -o duplicates.tsv
syntenykit duplicates comparisons.tsv --orthogroups Orthogroups.tsv --table matrix -o matrix.tsv
syntenykit duplicates comparisons.tsv --orthogroups Orthogroups.tsv --view ribbons --gene MEF2C --target Zebrafish -o copies.svg
syntenykit duplicates comparisons.tsv --orthogroups Orthogroups.tsv --view comparison --target Zebrafish -o differences.svg
syntenykit duplicates comparisons.tsv --orthogroups Orthogroups.tsv --view heatmap -o groups.svg
syntenykit duplicates comparisons.tsv --orthogroups Orthogroups.tsv --view retention --target Zebrafish -o neighbors.svg
```

Substitute your manifest, group columns, gene and target names. Outputs use
new paths. SVG is editable. PNG and PDF require the export extra.
For an offline example, generate the [controls](#controls) below. The
manifest reader resolves files relative to the manifest's directory.

## Evidence table

One family means a reference locus and a target species with at least two
distinct partners in the anchor file. The same orthogroup may contribute
several families. Each partner gets one row, even with repeated anchors.
Coordinates are zero-based BED starts. All observed links contribute context.

Optional OrthoFinder memberships match exact column names. OrthoHMM
memberships use unqualified IDs and require globally unambiguous identifiers.
A unique group shared by both endpoints makes a copy eligible. Disjoint,
unmapped or ambiguous memberships remain visible with their individual
scores. Without a membership table, links are unchecked and all are
eligible. Multiple anchors alone cannot establish a duplication event,
orthology, direction of change or an ancestral state.

- The [order score](conservation.md) uses the best forward or reverse chain
  through the focal link. The default window is ten genes on each side.
  A blank score means a window has no flanking genes.
- `best_gap` subtracts the second-highest eligible defined score from the
  highest. Ties give zero. All alternatives remain in the table.
- `tandem_candidate` requires eligible copies on one sequence with at most
  `--max-gap` intervening annotated genes between successive copies
  (default zero). Other layouts describe separated copies on the same
  sequence, different sequences, or a mixture with a local cluster.
  Separate assembly fragments can mimic dispersion.
- `covered` counts distinct reference neighbor positions with a link into
  the target window, regardless of order. With two eligible copies,
  `exclusive` counts positions linked only to that copy and `shared`
  counts those linked to both. Focal positions are excluded.

## Exploratory asymmetry test

Test only two eligible partners with no additional alternatives and
complete, nonoverlapping target windows and a complete reference window.
Other cases record membership, copy count, overlap or clipping in
`test_status`. A full BED window does not guarantee complete annotation.

Let a and b count reference neighbors linked exclusively to each window.
Under independent discordant positions with equal chance of supporting
either window, a conditional on a+b follows Binomial(a+b, 0.5). The
two-sided exact P-value doubles the lower tail at min(a,b), capped at one.
With no discordance the P-value is one. The test concerns coverage. It
does not test the difference between gene-order scores. Apply
Benjamini–Hochberg adjustment once over all tested families in a run.
Each copy row repeats its family's p and q. Count each family only once.

Neighbors within conserved blocks can change together. Related species,
overlapping reference windows, incomplete annotations and correlated losses
can invalidate independence assumptions. The tests are exploratory. Scores
describe resemblance to the chosen extant reference.

## Figures and group summary

The ribbon view includes every alternative with the reference above the
target. Numbers are signed gene ranks. The red ribbon connects focal genes.
The comparison ranks up to ten tested pairs by score gap. The retention view
counts both, one or neither window per reference position in tested pairs.
The histogram uses the absolute difference in covered positions.

The matrix counts distinct uniquely matched target loci, including
single-copy cases. An unanchored member never creates a link. For each
group, average defined scores first per target copy across linked reference
genes and then across copies. Scored and anchored counts can differ.
An absent cell means no qualifying anchor. The heatmap shows up to
14 groups with one anchored reference gene and multiple matched copies
in at least one target. It prioritizes species coverage, then gene name.

## Python

```python
import syntenykit as sk

with open("ref.bed") as f:
    reference = sk.read_bed(f)
with open("target.bed") as f:
    target = sk.read_bed(f)
with open("links.anchors") as f:
    panel = sk.Panel("Target", target, sk.iter_blocks(f, format="jcvi"))
    result = sk.duplicates("Reference", reference, [panel], flank=10)
with open("copies.tsv", "x", newline="") as out:
    sk.write_duplicates(result, out)
```

## Controls

```sh
python tools/simulate_duplicates.py --seed 2026 --repeats 500 --examples controls > simulation.jsonl
syntenykit duplicates controls/segmental/manifest.tsv --json -o evidence.tsv
syntenykit duplicates controls/segmental/manifest.tsv --view retention --target Target -o retention.svg
```

The simulator writes a manifest, BEDs, links and truth for the first replicate
of each scenario under a new folder. The JSONL contains counts and rates
for every scenario. Each replicate has 61 reference positions. A truth
positive has two surviving biological copies. An observed candidate has
two anchored target positions. The simulator supplies links, so this checks
evidence recovery under controlled perturbations, without evaluating an
upstream caller. Fixed structural controls can repeat identical arrangements.
The focal position varies. The rejection rate describes the designated
central locus among replicates where it was testable.

In 500 replicates per condition the single-copy control yielded no candidates.
Complete whole-genome and segmental links recovered all known duplicates.
All tandem centers were flagged for overlap and all fragmented centers
for clipping. Reversing the second sequence preserved the full score in
reverse order. Removing 35% of annotations on one sequence dropped sensitivity
to 65.0%. An extra erroneous annotated copy and link produced a false
candidate at every affected locus, even though the overall false-positive
rate across all 61 loci was only 1.64%.

With independent retention of each noncentral link at 50% in both windows,
14 of 500 focal tests rejected at 0.05. With a deliberately large imbalance
(90% versus 10%), 500 of 500 rejected. Missing annotations alone produced
250 rejections among 323 testable centers. These outcomes motivate direct
inspection of annotation quality before biological interpretation.
