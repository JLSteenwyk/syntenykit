# Neighborhood conservation

Use the same input, BED and flank settings for the score and [neighborhood figure](../examples/neighborhood.svg).

```sh
syntenykit conservation tests/fixtures/two_blocks.collinearity --bed-a tests/fixtures/genes.bed --gene A.2 --flank 3 --json
syntenykit neighborhood tests/fixtures/two_blocks.collinearity --bed-a tests/fixtures/genes.bed --gene A.2 --flank 3 --theme colorblind -o A2.svg
```

```python
from pathlib import Path
import syntenykit as sk

data = Path("tests/fixtures")
with (data / "genes.bed").open(encoding="utf-8") as f:
    bed = sk.read_bed(f)
with (data / "two_blocks.collinearity").open(encoding="utf-8") as f:
    result = sk.conservation(sk.iter_blocks(f), gene="A.2", flank=3, bed_a=bed)
for row in result.partners:
    print(row.partner, row.score, row.order)
```

## Definition

This experimental descriptive score measures support for a consistent order through a focal anchor. Each distinct direct partner gets a separate comparison. Use [the same BED and selection rules](tracks.md#neighborhood) as for the plot.

1. Order genes by start, end and ID on each sequence. Take up to `flank` entries before and after each focal gene, stopping at sequence ends. Let L and R count the actual noncentral entries on each side of the comparison, including genes without anchors.
2. Assign each gene its signed rank relative to its center. For each observed anchor inside both windows, record (x, y) with the query side first. Remove links touching either center and collapse duplicate rank pairs.
3. For forward support F keep pairs with xy > 0. Find the largest subset strictly increasing in both x and y. For reverse support Rv repeat with y replaced by −y. The sign restriction forces the ordered matches to pass through the focal pair. Strict ordering allows each gene at most once in a chain.
4. Compute **S = 2 × max(F, Rv) / (L + R)**. If either flank count is zero, report null. Otherwise S lies between 0 and 1 because a chain can contain at most min(L, R) matches.

The larger chain determines `order`. Equal positive support gives `tie`. Two zero counts give `unsupported`. A reversed order can score 1. A single match can also score 1 when both windows contain only one neighbor. Always inspect the counts. The algorithm sorts ties in x by decreasing transformed y and finds a strict increasing subsequence in O(k log k) time for k distinct links. The current implementation retains the BED indices and selected anchors and scans the latter once per partner.

| Synthetic partner | L | R | F | Rv | S |
|---|---:|---:|---:|---:|---:|
| B.2 | 3 | 2 | 2 | 0 | 0.80 |
| C.8 | 3 | 1 | 0 | 1 | 0.50 |

## Interpretation

- `distinct_links` counts unique noncentral pairs before order filtering. `multi_partner_loci` counts endpoints on either side with multiple distinct neighbors in these pairs. This can flag duplication candidates or ambiguous mappings. Reverse support can flag candidate rearrangements. Both require independent evidence before calling an event.
- With `--groups`, `membership` counts all displayed anchor rows per panel, including focal and repeated rows, by [evidence status](analysis.md#orthogroup-membership). Group membership never creates a match or changes the score. Use species filters only for consistently assigned input columns.
- Overall totals count the union of displayed block IDs and anchor rows. A row can occur in multiple partner panels. A missing target gives an empty list and a warning. Ambiguous target loci give E_FOCAL_GENE.
- Scores depend on gene annotation, detection thresholds, block selection and flank width. Compare like settings. S has no calibrated null distribution and cannot establish orthology, evolutionary direction or statistical significance.

## Benchmark and scope

On Linux with Python 3.10, the [MCScanX example](formats.md) took a median of 5.00 seconds over three runs including parsing the BED and all 56,085 rows. With ten genes per flank, OsKitaake01g390800.1.p had three partners on sb1, sb3 and sb9. The best chains contained 0, 12 and 4 flanking pairs respectively out of 20 neighbors on each sequence. The resulting scores were 0.00, 0.60 and 0.20. These are observations without a biological ground truth.

For controlled tests we used UCSC [sacCer3 SGD annotations](https://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/database/sgdGene.txt.gz) and [dm6 Ensembl annotations](https://hgdownload.soe.ucsc.edu/goldenPath/dm6/database/ensGene.txt.gz). The script merges transcript bounds by sequence and gene ID, selects the chromosome with the most IDs, and constructs a second copy. Simulated anchors preserve order, reverse order or retain every other match. With ten genes on each flank all six cases recovered the expected 1.0, 1.0 and 0.5. Median times over nine calls, including BED and JCVI parsing after annotation preparation, were 0.011 seconds for yeast chrIV (853 IDs) and 0.110 seconds for fly chr2R (5,155 IDs). These controls check implementation accuracy. See the [independent fission yeast and human–mouse evaluation](validation.md) for observed cross-species comparisons.

Run locally with downloaded tables and the matching MCScanX output and BED. Supply BED columns in sequence, start, end, gene order.

```sh
python tools/benchmark_conservation.py --yeast sgdGene.txt.gz --fly ensGene.txt.gz --result example.collinearity --bed example.bed --gene OsKitaake01g390800.1.p
```

SHA-256 digests of the benchmark inputs

```text
52f8b74d483367dd835e3128e64631e8840f3eecfbe07504967953515d5e9f5f  sgdGene.txt.gz
31d5729f41a4223664dbf52177dee50acea166d4869f2db6dfba6ba679f5e8cd  ensGene.txt.gz
5e6cb71fe111247ec06ca4af41f4457d9f96e3ab3eed930dc25616379a54cd05  example.collinearity
04031e37a0e940c9d7a94491dffc9cb1f17d8c91fa3376c9ceb3d0a538fc50bd  example.bed
```

## Score every anchored locus

Choose either `--gene ID` or `--all-genes`. For a large comparison, write the
TSV to a new file and keep the JSON summary on stdout.

```sh
syntenykit conservation tests/fixtures/two_blocks.collinearity --bed-a tests/fixtures/genes.bed --all-genes --flank 10 --output scores.tsv --json
```

The fixture has 5 anchor rows, 9 anchored loci and 10 directed comparisons.
Each distinct partner gets a row in each direction. A self-link gets one row.
Loci appear in first-seen order, then partners in first-seen order within each
locus. Repeated anchors do not add comparisons. A shared BED uses side
`AB`. With separate BEDs, sides `A` and `B` distinguish identical IDs.
Unanchored neighbors still affect window sizes. Only selected anchors define
focal loci and supply links.

An empty score means that at least one window has no flanking genes.
The four membership counts stay blank without a group table. With groups they
count supporting window rows including the focal pair and repeated rows.
Without `--output`, stdout contains TSV or, with `--json`, a JSON envelope
with the TSV in `data.content`. Writing to a file leaves that field null.

```python
with (data / "two_blocks.collinearity").open(encoding="utf-8") as f:
    for row in sk.iter_conservation(sk.iter_blocks(f), bed_a=bed, flank=10):
        print(row.side, row.gene, row.result.partner, row.result.score)
```

Use `sk.write_conservation(blocks, output, bed_a=bed)` with a writable text
stream for TSV and a typed summary. Both APIs index the entire selection once.
Memory grows with BED entries, anchor rows and partner relationships.
The iterator yields results without collecting the full output table.
See the [method comparison](comparison.md) for measured runtimes and agreement.
