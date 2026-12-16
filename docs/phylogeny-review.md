# Evaluating phylogenetic inference

## Prior work and choice of comparator

The current evidence supports an offline exploratory workflow. There is no evidence here for a new reconstruction algorithm or improved accuracy over established tools.

| Prior work | Relevant distinction and evaluation implication |
|---|---|
| [EdgeHOG](https://www.nature.com/articles/s41559-025-02818-0) | Hierarchical orthologous groups capture changing gene families through time. This is the closest comparator for ancestral gene order. Evaluate on shared single-copy inputs first and assess duplication-rich families separately. |
| [AGORA](https://www.nature.com/articles/s41559-022-01956-z) | Reconstructs ancestral gene orders across large clades. A fair comparison should score shared adjacencies and the coverage of assembled paths separately. Long paths alone can reward false joins. |
| [DeCo](https://pmc.ncbi.nlm.nih.gov/articles/PMC3436801/) and [probabilistic extensions](https://pmc.ncbi.nlm.nih.gov/articles/PMC4603630/) | Reconciled gene trees allow adjacency histories in the presence of gene duplication and loss. A flat group and a species tree leave many such histories unresolved. Excluding ambiguous copies limits coverage. |
| [DESCHRAMBLER](https://pmc.ncbi.nlm.nih.gov/articles/PMC5502614/) | Orders syntenic fragments at chromosome scale. Fragment boundaries and single-gene adjacency endpoints require different evaluation units. |
| [Count](https://academic.oup.com/bioinformatics/article/26/15/1910/189891) | Provides precedent for parsimony and likelihood analysis of phylogenetic profiles. Gene-content and neighboring-pair characters encode different observations. |
| [syntenet](https://bioconductor.org/packages/release/bioc/html/syntenet.html) | Networks of anchor pairs describe cross-genome relationships. Here an edge connects two neighboring groups within a genome. Compare networks only after matching edge definitions. |

[Fair proportion](https://academic.oup.com/sysbio/article/72/3/606/6567364) distributes shared branch length among descendants. Weighting reduces the leverage of densely sampled relatives in some panels. [Phylogenetic nonindependence](https://www.journals.uchicago.edu/doi/10.1086/284325) persists. In 5,000 simulations using independent mean-zero Gaussian branch increments with variance equal to branch length, the ordinary and weighted means had mean squares 0.09783 and 0.09746. Ignoring covariance predicted just 0.04286 for the ordinary mean. This diagnostic uses a known mean of zero and seed 413. It does not calibrate a test for bounded context scores.

## Known histories

[Reproduction instructions](phylogeny.md) and [raw counts](phylogeny.jsonl) accompany this benchmark. Each condition uses the same 100 seeds 0–99, eight tips and 80 single-copy groups. Each branch receives round(40 × length) operations on segments of 3–10 genes, 65% inversions and otherwise relocations. Compare true endpoint adjacencies after all operations. Incomplete annotation drops each tip gene independently with probability 0.20 and closes ranks. Fragmentation starts a new sequence before each gene with probability 0.12. Both stress tests use separate observation seeds 100000–100099. The model rate is 0.5 and cutoff 0.8 throughout.

Rows pool internal-node outcomes over the union of pairs occurring in any true history node or admitted by the observed candidate filter for that replicate. Sensitivity and specificity condition on resolved calls. Coverage divides resolved calls by the full evaluation set. Recovery divides correct positive calls by all true positives including pairs unseen or unresolved. Specificity therefore depends on the candidate universe. All values are percentages.

| Input | Method | Sensitivity | Specificity | Coverage | Recovery |
|---|---|---:|---:|---:|---:|
| complete | parsimony | 94.0 | 99.8 | 93.4 | 84.7 |
| complete | model | 93.9 | 99.8 | 93.4 | 84.7 |
| complete | consensus | 94.0 | 99.8 | 93.3 | 84.6 |
| missing | parsimony | 93.0 | 98.3 | 76.5 | 75.3 |
| missing | model | 93.4 | 97.7 | 77.2 | 76.3 |
| missing | consensus | 93.5 | 98.3 | 75.8 | 74.7 |
| fragments | parsimony | 98.5 | 67.1 | 62.5 | 90.2 |
| fragments | model | 98.8 | 66.0 | 64.6 | 91.2 |
| fragments | consensus | 98.8 | 66.3 | 61.6 | 90.1 |

The two methods share observations, so agreement is weak evidence of robustness to missing data. With fragmentation, pairs broken onto separate sequences become unknown. This removes negative evidence and consensus specificity falls to 66.3%. High recovery can coexist with many false links.

| Input | True changes | Calls | Correct direction and branch | Precision | Recall |
|---|---:|---:|---:|---:|---:|
| Complete | 22,466 | 13,417 | 11,858 | 88.4% | 52.8% |
| Missing annotations | 22,466 | 10,085 | 4,159 | 41.2% | 18.5% |
| Fragmented | 22,466 | 2,535 | 2,313 | 91.2% | 10.3% |

These counts measure endpoint differences. The generator changes linked groups in segments while inference treats pairs independently. Posterior cutoffs have no empirical calibration guarantee. Candidate ascertainment, a fixed topology, uniform root prior, known group identities, absent gene turnover and correlated errors limit generalization.

## Before recommending use on real data

Run a matched comparison against EdgeHOG and AGORA on held-out trees, measuring both correctly recovered adjacencies and false joins per path. Mask well-annotated taxa and evaluate annotation loss and assembly fragmentation separately. Vary topology, root, rates and thresholds. Include uncertainty intervals by resampling whole histories. Compare branch calls only when parent and child labels and endpoint definitions agree. No external program was benchmarked in this analysis.
