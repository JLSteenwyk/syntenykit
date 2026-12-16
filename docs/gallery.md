# SyntenyKIT figure gallery

Run these commands from the repository root after installing SyntenyKIT.
Choose a new output filename on each run. SVG is editable. Install the
`export` extra to use a PDF or PNG filename. Add `--dpi 600` for a 600 dpi PNG.

Figures 13 and 14 use the [validation](validation.md) and [comparison](comparison.md)
aggregates. All other examples use synthetic inputs. The [generator](../examples/gallery.py)
builds the inputs and runs every command offline. Run `python examples/gallery.py`
to refresh the examples and this page. The gallery uses [ggpubfigs palettes](https://doi.org/10.1128/MRA.00871-21).

[Plot inputs](formats.md) · [Neighborhoods](tracks.md) · [Breakpoints](boundaries.md) · [Multi-species profiles](multispecies.md) · [Benchmark inputs](benchmarks.md) · [Duplicate copies](duplicates.md) · [Phylogeny](phylogeny.md)

Figures 26–29 use a [simulated history](../examples/gallery/phylogeny/truth.json) with eight tips and 80 groups. Review the [effect of missing annotations](phylogeny-review.md) before interpreting candidate changes.

## 1. Circular map

[<img width="460" alt="Circular map" src="../examples/gallery/figure-01.svg">](../examples/gallery/figure-01.svg)

```sh
syntenykit plot examples/gallery/B.collinearity --bed-a examples/gallery/A.bed --bed-b examples/gallery/B.bed --kind map -o figure-01.svg
```

## 2. Sequence matrix

[<img width="460" alt="Sequence matrix" src="../examples/gallery/figure-02.svg">](../examples/gallery/figure-02.svg)

```sh
syntenykit plot examples/gallery/B.collinearity --bed-a examples/gallery/A.bed --bed-b examples/gallery/B.bed --kind matrix -o figure-02.svg
```

## 3. Anchor dot plot

[<img width="460" alt="Anchor dot plot" src="../examples/gallery/figure-03.svg">](../examples/gallery/figure-03.svg)

```sh
syntenykit plot examples/gallery/B.collinearity --bed-a examples/gallery/A.bed --bed-b examples/gallery/B.bed --kind dotplot -o figure-03.svg
```

## 4. Gene links

[<img width="460" alt="Gene links" src="../examples/gallery/figure-04.svg">](../examples/gallery/figure-04.svg)

```sh
syntenykit plot tests/fixtures/two_blocks.collinearity --bed-a tests/fixtures/genes.bed --kind links -o figure-04.svg
```

## 5. Membership evidence

[<img width="460" alt="Membership evidence" src="../examples/gallery/figure-05.svg">](../examples/gallery/figure-05.svg)

```sh
syntenykit plot tests/fixtures/two_blocks.collinearity --bed-a tests/fixtures/genes.bed --kind links --groups tests/fixtures/Orthogroups.tsv --species-a Alpha --species-b Beta -o figure-05.svg
```

## 6. Block size distribution

[<img width="460" alt="Block size distribution" src="../examples/gallery/figure-06.svg">](../examples/gallery/figure-06.svg)

```sh
syntenykit plot examples/gallery/B.collinearity --kind sizes -o figure-06.svg
```

## 7. Four genome tracks

[<img width="460" alt="Four genome tracks" src="../examples/gallery/figure-07.svg">](../examples/gallery/figure-07.svg)

```sh
syntenykit stack examples/gallery/local.collinearity --bed-a examples/gallery/local.bed --track A --track B --track C --track D -o figure-07.svg
```

## 8. Focal gene and partners

[<img width="460" alt="Focal gene and partners" src="../examples/gallery/figure-08.svg">](../examples/gallery/figure-08.svg)

```sh
syntenykit neighborhood examples/gallery/local.collinearity --bed-a examples/gallery/local.bed --gene B6 --flank 4 -o figure-08.svg
```

## 9. Membership in a neighborhood

[<img width="460" alt="Membership in a neighborhood" src="../examples/gallery/figure-09.svg">](../examples/gallery/figure-09.svg)

```sh
syntenykit neighborhood examples/gallery/local.collinearity --bed-a examples/gallery/local.bed --gene B6 --flank 4 --groups examples/gallery/groups.txt -o figure-09.svg
```

## 10. Three partner windows

[<img width="460" alt="Three partner windows" src="../examples/gallery/figure-10.svg">](../examples/gallery/figure-10.svg)

```sh
syntenykit neighborhood examples/gallery/multiple.collinearity --bed-a examples/gallery/local.bed --gene B6 --flank 5 -o figure-10.svg
```

## 11. Three sequence tracks

[<img width="460" alt="Three sequence tracks" src="../examples/gallery/figure-11.svg">](../examples/gallery/figure-11.svg)

```sh
syntenykit stack tests/fixtures/two_blocks.collinearity --bed-a tests/fixtures/genes.bed --track bb1 --track aa1 --track bb2 -o figure-11.svg
```

## 12. Accessible neighborhood colors

[<img width="460" alt="Accessible neighborhood colors" src="../examples/gallery/figure-12.svg">](../examples/gallery/figure-12.svg)

```sh
syntenykit neighborhood tests/fixtures/two_blocks.collinearity --bed-a tests/fixtures/genes.bed --gene A.2 --flank 3 --theme colorblind -o figure-12.svg
```

## 13. Conservation across window sizes

[<img width="460" alt="Conservation across window sizes" src="../examples/gallery/figure-13.svg">](../examples/gallery/figure-13.svg)

```sh
syntenykit benchmark docs/validation.jsonl -o figure-13.svg
```

## 14. Method comparison

[<img width="460" alt="Method comparison" src="../examples/gallery/figure-14.svg">](../examples/gallery/figure-14.svg)

```sh
syntenykit benchmark docs/comparison.jsonl --kind comparison -o figure-14.svg
```

## 15. Genome-wide conservation

[<img width="460" alt="Genome-wide conservation" src="../examples/gallery/figure-15.svg">](../examples/gallery/figure-15.svg)

```sh
syntenykit landscape examples/gallery/scores.tsv --bed-a examples/gallery/A.bed --bin-size 30000 -o figure-15.svg
```

## 16. Candidate boundaries

[<img width="460" alt="Candidate boundaries" src="../examples/gallery/figure-16.svg">](../examples/gallery/figure-16.svg)

```sh
syntenykit breakpoints examples/gallery/B.collinearity --bed-a examples/gallery/A.bed --bed-b examples/gallery/B.bed --map A1 -o figure-16.svg
```

## 17. Boundary evidence

[<img width="460" alt="Boundary evidence" src="../examples/gallery/figure-17.svg">](../examples/gallery/figure-17.svg)

```sh
syntenykit breakpoints examples/gallery/B.collinearity --bed-a examples/gallery/A.bed --bed-b examples/gallery/B.bed --detail 1 -o figure-17.svg
```

## 18. Multi-species heatmap

[<img width="460" alt="Multi-species heatmap" src="../examples/gallery/figure-18.svg">](../examples/gallery/figure-18.svg)

```sh
syntenykit multispecies examples/gallery/panel.tsv --view heatmap --gene A1.14 -o figure-18.svg
```

## 19. Multi-species neighborhood

[<img width="460" alt="Multi-species neighborhood" src="../examples/gallery/figure-19.svg">](../examples/gallery/figure-19.svg)

```sh
syntenykit multispecies examples/gallery/panel.tsv --view neighborhood --gene A1.18 -o figure-19.svg
```

## 20. Permutation distribution

[<img width="460" alt="Permutation distribution" src="../examples/gallery/figure-20.svg">](../examples/gallery/figure-20.svg)

```sh
syntenykit multispecies examples/gallery/panel.tsv --view null --permutations 99 --seed 42 --stratum-size 20 -o figure-20.svg
```

## 21. Target-specific contrast

[<img width="460" alt="Target-specific contrast" src="../examples/gallery/figure-21.svg">](../examples/gallery/figure-21.svg)

```sh
syntenykit multispecies examples/gallery/panel.tsv --view contrast --target Delta -o figure-21.svg
```

## 22. Alternative copy neighborhoods

[<img width="460" alt="Alternative copy neighborhoods" src="../examples/gallery/figure-22.svg">](../examples/gallery/figure-22.svg)

```sh
syntenykit duplicates examples/gallery/copies.tsv --orthogroups examples/gallery/copies.groups.tsv --view ribbons --gene A1.20 --target North -o figure-22.svg
```

## 23. Copy score differences

[<img width="460" alt="Copy score differences" src="../examples/gallery/figure-23.svg">](../examples/gallery/figure-23.svg)

```sh
syntenykit duplicates examples/gallery/copies.tsv --orthogroups examples/gallery/copies.groups.tsv --view comparison --target South -o figure-23.svg
```

## 24. Anchored copies per group

[<img width="460" alt="Anchored copies per group" src="../examples/gallery/figure-24.svg">](../examples/gallery/figure-24.svg)

```sh
syntenykit duplicates examples/gallery/copies.tsv --orthogroups examples/gallery/copies.groups.tsv --view heatmap -o figure-24.svg
```

## 25. Neighbor retention

[<img width="460" alt="Neighbor retention" src="../examples/gallery/figure-25.svg">](../examples/gallery/figure-25.svg)

```sh
syntenykit duplicates examples/gallery/copies.tsv --orthogroups examples/gallery/copies.groups.tsv --view retention --target North -o figure-25.svg
```

## 26. Conservation across the species tree

[<img width="460" alt="Conservation across the species tree" src="../examples/gallery/figure-26.svg">](../examples/gallery/figure-26.svg)

```sh
syntenykit phylogeny examples/gallery/phylogeny/comparisons.tsv --tree examples/gallery/phylogeny/species.nwk --orthogroups examples/gallery/phylogeny/groups.tsv --rate 0.5 --view heatmap -o figure-26.svg
```

## 27. Candidate ancestral gene orders

[<img width="460" alt="Candidate ancestral gene orders" src="../examples/gallery/figure-27.svg">](../examples/gallery/figure-27.svg)

```sh
syntenykit phylogeny examples/gallery/phylogeny/comparisons.tsv --tree examples/gallery/phylogeny/species.nwk --orthogroups examples/gallery/phylogeny/groups.tsv --rate 0.5 --view ancestral -o figure-27.svg
```

## 28. Candidate adjacency changes by branch

[<img width="460" alt="Candidate adjacency changes by branch" src="../examples/gallery/figure-28.svg">](../examples/gallery/figure-28.svg)

```sh
syntenykit phylogeny examples/gallery/phylogeny/comparisons.tsv --tree examples/gallery/phylogeny/species.nwk --orthogroups examples/gallery/phylogeny/groups.tsv --rate 0.5 --view changes -o figure-28.svg
```

## 29. Local context by tree distance

[<img width="460" alt="Local context by tree distance" src="../examples/gallery/figure-29.svg">](../examples/gallery/figure-29.svg)

```sh
syntenykit phylogeny examples/gallery/phylogeny/comparisons.tsv --tree examples/gallery/phylogeny/species.nwk --orthogroups examples/gallery/phylogeny/groups.tsv --rate 0.5 --view distance -o figure-29.svg
```


Figure 15 uses the included score table. Rebuild it with

```sh
syntenykit conservation examples/gallery/B.collinearity --bed-a examples/gallery/A.bed --bed-b examples/gallery/B.bed --all-genes --flank 5 --groups examples/gallery/families.txt -o scores.tsv
```
