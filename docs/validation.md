# Cross-species validation of neighborhood conservation

We evaluated the [experimental score](conservation.md) on 20,399 one-to-one gene pairs from two external comparisons. The method and the default flank of ten genes were fixed before this evaluation. No reported comparison was used to tune the score.

**Use the same window size when comparing loci.** Both datasets show much more local order than chromosome-matched shuffles. In fission yeasts the mean dropped from 0.527 to 0.274 as the flank grew from 5 to 20 genes. The score measures the fraction of available neighbors in a consistent order, so a larger window can include more matches and still score lower.

## Observed and shuffled scores

| Comparison | Genes per flank | Pairs | Mean | Median | Mean across shuffles | Largest shuffled mean |
|---|---:|---:|---:|---:|---:|---:|
| Fission yeasts | 5 | 4,254 | 0.527 | 0.500 | 0.010 | 0.0115 |
| Fission yeasts | 10 | 4,254 | 0.405 | 0.400 | 0.014 | 0.0153 |
| Fission yeasts | 20 | 4,254 | 0.274 | 0.250 | 0.017 | 0.0179 |
| Human–mouse | 5 | 16,145 | 0.766 | 0.800 | 0.036 | 0.0369 |
| Human–mouse | 10 | 16,145 | 0.728 | 0.800 | 0.050 | 0.0505 |
| Human–mouse | 20 | 16,145 | 0.670 | 0.725 | 0.059 | 0.0590 |

The controls shuffle partner assignments separately within each ordered chromosome pair using Python seeds 0 through 19. They retain the same genes, chromosome-pair counts and gene density. Singleton bins and random fixed points can remain unchanged. These controls test local order beyond chromosome membership. They provide neither per-gene significance nor an estimate of false discoveries.

## Does direction agree with external evidence?

The score uses rank order alone. The checks below use information withheld from scoring. The agreement denominator excludes ties, unsupported directions and pairs without a reference. Windows overlap, so counts are descriptive and should not be treated as independent trials.

| Reference | Flank | Reference available | Direction called | Agree | Agreement among calls |
|---|---:|---:|---:|---:|---:|
| Fission yeast strand proxy | 5 | 4,254 | 4,068 | 3,968 | 97.5% |
| Fission yeast strand proxy | 10 | 4,254 | 4,080 | 3,869 | 94.8% |
| Fission yeast strand proxy | 20 | 4,254 | 4,076 | 3,732 | 91.6% |
| Human–mouse alignment | 5 | 15,657 | 15,569 | 14,993 | 96.3% |
| Human–mouse alignment | 10 | 15,657 | 15,609 | 15,029 | 96.3% |
| Human–mouse alignment | 20 | 15,657 | 15,615 | 15,029 | 96.2% |

**Human–mouse.** We compared direction against [UCSC hg38–mm39 whole-genome alignment nets](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/vsMm39/). We required each gene midpoint to fall within the corresponding target or query span of the same top-level fill. This excluded 488 pairs. A plus fill predicts forward order and a minus fill predicts reverse order. At flank 10, agreement was 7,812/8,069 for plus and 7,217/7,540 for minus. Another 48 eligible pairs had no unique direction. Top-level spans can contain gaps and nested rearrangements, so the reference is coarse.

**Fission yeasts.** As a secondary check, we compared inferred direction to relative orientation of the focal genes in the annotations. Same strand predicts forward and opposite strands predict reverse if gene orientation is preserved within the surrounding region. Individual genes can flip independently. This proxy does not label inversion events and is weaker than independent alignment evidence.

## Do scores fall near alignment boundaries?

We used the distance from each human gene midpoint to the nearest end of its top-level fill. The exploratory 250 kb split uses physical coordinates independently of gene rank. We also compared both groups within the same fill to check whether different fill lengths alone drive the pooled result.

| Flank | Within 250 kb (1,740 pairs) | At least 250 kb (13,917 pairs) | Fills with higher interior mean | Median within-fill difference |
|---|---:|---:|---:|---:|
| 5 | 0.554 | 0.798 | 211/245 | +0.191 |
| 10 | 0.479 | 0.766 | 207/245 | +0.180 |
| 20 | 0.409 | 0.710 | 178/245 | +0.095 |

The first two columns of results are pooled mean scores. Each of the 245 fills with observations in both groups contributes one interior-minus-edge difference to the last two columns. Assembly gaps, annotation density and local gene losses could also reduce support. A low score alone cannot identify a breakpoint.

## Inputs and exclusions

- **Fungi.** [PomBase April 2026](https://www.pombase.org/monthly_releases/2026/pombase-2026-04-01/curated_orthologs/) supplied curated *Schizosaccharomyces pombe* to *S. japonicus* relationships. We retained nuclear chromosomes I–III and protein-coding gene features from [PomBase](https://doi.org/10.1093/genetics/iyag001) and [JaponicusDB](https://www.japonicusdb.org/data/genome_sequence_and_features/gff3/). GFF3 starts were converted to zero-based coordinates. The two annotations contained 5,111 and 4,869 coding genes. Of 4,265 unique one-to-one pairs, 4,254 mapped unambiguously.
- **Mammals.** We selected classes with a single human and mouse symbol from the [Mouse Genome Informatics homology report](https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt), excluding repeated symbols per species. We merged NM_ and XM_ transcript spans by symbol and chromosome from UCSC [hg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeq.txt.gz) and [mm39](https://hgdownload.soe.ucsc.edu/goldenPath/mm39/database/ncbiRefSeq.txt.gz) RefSeq tables on numbered chromosomes, X and Y. Of 17,089 unique pairs, 16,145 mapped to unique symbols among 19,885 human and 22,133 mouse entries.
- **Scope.** These benchmarks use existing one-to-one relationships as the anchor set. Neither comparison depends on running a synteny caller. Source curators may have used genomic context. Results may differ for sparse MCScanX output, duplication-rich families, fragmented assemblies or different annotation sets. The exercise supports descriptive use of the score and does not calibrate it as a probability.

## Reproduce the checks

The [input manifest](../tools/validation_inputs.tsv) gives exact source URLs, local filenames and SHA-256 hashes. Obtain those seven files separately. Some providers update files in place. The runner prints changed digests to stderr. Use matching snapshots for an exact replication. The script and tests make no network requests.

From a checkout with SyntenyKIT installed, run

```sh
python tools/validate_conservation.py /path/to/inputs > results.jsonl
python -m pytest -q tests/test_validation.py tests/test_conservation.py
```

Compare the output with the [aggregate results](validation.jsonl) from Python 3.10 on Linux. Each dataset header is followed by one record per flank. For every observed pair and flank, the runner constructs two local BED windows, keeping unmatched genes and clipping only at chromosome ends. It encodes the observed local links as a JCVI-style block with a constant unused weight. The public Python API must agree on both chain lengths, order and score with a separate quadratic dynamic program. All 61,197 comparisons agreed. The shuffles use the independent program alone. The offline tests cover coordinate conversion, ambiguity filtering, top-level fill boundaries, chromosome clipping and the shuffle constraints.
