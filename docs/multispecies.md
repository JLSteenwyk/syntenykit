# Multi-species gene order

Choose a single reference genome and at least two distinct target genomes.
Supply existing pairwise results, with the reference in column A throughout.
The command does not infer homologs. Use a tab-delimited manifest with this exact header.

```text
reference	bed_a	species	bed_b	format	anchors
Human	human.bed	Mouse	mouse.bed	mcscanx	hm.collinearity
Human	human.bed	Rat	rat.bed	jcvi	hr.anchors
Human	human.bed	Zebrafish	fish.bed	tsv	hz.tsv
```

Paths inside the manifest resolve relative to it, or to the current directory
when the manifest comes from stdin. Inputs support gzip. Use files for each
BED and anchor set. Reuse the same reference BED path. The `tsv` dialect
here is the SyntenyKIT block export. No downloads or external tools are required.

```sh
syntenykit multispecies comparisons.tsv --orthogroups Orthogroups.tsv --output conservation.tsv
syntenykit multispecies comparisons.tsv --table evidence -o evidence.tsv
syntenykit multispecies comparisons.tsv --table groups --orthogroups Orthogroups.tsv -o groups.tsv
syntenykit multispecies comparisons.tsv --permutations 999 --seed 2026 --stratum-size 40 -o tested.tsv --json
syntenykit multispecies comparisons.tsv --permutations 999 --seed 2026 --stratum-size 40 --table null -o null.tsv
```

For an offline smoke test, use `tests/fixtures/comparisons.tsv`. It deliberately
encodes the same synthetic links in two formats to check agreement. Never
treat technical duplicates as independent species.

## Which loci contribute?

Every annotated reference locus gets a row. The evidence table explains
each target separately. A focal pair requires exactly one distinct partner
on both sides. Duplicate rows count once. A missing link, ambiguous partner
or singleton sequence with no flanks has a blank score. A scored pair with
no neighboring support gets zero. Nearby ambiguous pairs remain available
as alternative links to the [one-to-one chain algorithm](conservation.md).
The chain cannot count one position twice. Orientation describes local order.

Each informative species has equal weight in the mean. The support fraction
divides the number scoring at least `--threshold` (default 0.5) by the
informative count. The `low_in` field names scored targets at or below half
the threshold when at least two other scores reach the threshold. It is an
exploratory contrast. Shared ancestry, gene loss, incomplete annotation and
uneven anchor coverage complicate interpretation. Avoid inferring a branch
or an evolutionary event from this pattern alone.

The optional group table uses unambiguous reference memberships from
OrthoFinder (exact reference column) or OrthoHMM (use unique IDs).
Repeated reference IDs on different sequences cannot be uniquely assigned.
We average defined reference locus scores within each group and target,
then give each informative target equal weight. A group can have different
contributing genes in different targets. Membership never creates anchors.

## Randomization

The default is descriptive only. With B positive permutations, each gene
with at least two informative comparisons receives a one-sided enrichment
test of its mean score. For each replicate and target independently, shuffle
target genes among annotated positions on the same chromosome with the
same distinct anchor degree. All incident links move together. Unanchored
positions, reference links, chromosome membership, positions, gene density
and degree at each position stay fixed. Recompute the chains and boundary
clipping. Singleton strata stay fixed. The optional `--stratum-size 40`
further restricts exchange to consecutive, non-overlapping groups of 40 BED
ranks, starting at rank zero per chromosome. Zero uses the entire chromosome.

- `null_mean` is the mean over the shuffled gene scores. `effect` is observed minus null mean.
- `p` is (1 + number of shuffles meeting or exceeding the observation) / (B + 1).
- `q` is the Benjamini–Hochberg adjusted P-value over all tested reference loci in one run. The group summary is descriptive.
- `--table null` gives the mean over tested genes in each replicate. Row zero is the observed mean. Repeat with the same input order, Python version, seed and settings for matching permutations.

Choose the null model before testing. A global shuffle breaks broad synteny,
so rejection can be widespread. The local baseline depends on bin size
and boundaries. Short tracks or small bins can admit few distinct shuffles.
Inspect effect sizes and the Monte Carlo floor 1/(B+1). Overlapping windows
and related species create dependence. The correction alone cannot guarantee
error control under arbitrary dependence. These tests cannot establish
selection, orthology or an ancestral state. Runtime grows approximately
linearly with permutations. The index retains one reference window per
eligible gene and target, plus the requested genome means.

## Figures

```sh
syntenykit multispecies comparisons.tsv --view heatmap --gene TP53 -o scores.svg
syntenykit multispecies comparisons.tsv --view neighborhood --gene OSBPL8 -o context.svg
syntenykit multispecies comparisons.tsv --view null --permutations 199 --seed 2026 --stratum-size 40 -o baseline.svg
syntenykit multispecies comparisons.tsv --view contrast --target Zebrafish -o contrast.svg
```

The heatmap displays up to six targets and eight reference neighbors per
side. The neighborhood shows four per side in increasing coordinate order,
independently of the scoring flank (default ten). The contrast map uses
complete profiles only and requires at least three targets. The histogram
shows the distribution of replicate means. Optional PNG and PDF export uses
the existing export extra.

## Python

```python
from pathlib import Path
import syntenykit as sk

root = Path("tests/fixtures")
with (root / "genes.bed").open() as f:
    bed = sk.read_bed(f)
with (root / "two_blocks.collinearity").open() as a, (root / "two_blocks.anchors").open() as b:
    result = sk.multispecies("Alpha", bed, [
        sk.Panel("Beta", bed, sk.iter_blocks(a)),
        sk.Panel("Gamma", bed, sk.iter_blocks(b, format="jcvi")),
    ], permutations=99, seed=42)
print(result.summary)
with open("profiles.tsv", "x", newline="") as output:
    sk.write_multispecies(result, output)
```

See [validation and method scope](multi-validation.md) for simulation settings and comparisons.
