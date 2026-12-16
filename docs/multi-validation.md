# Validation of the multi-species preview

## Scope

The unit of testing is a reference gene with scores in at least two
targets. We used ten neighbors per side, a 0.5 support cutoff, 199 shuffles
per model and seed 2026. The local null used 40 target BED ranks per bin.

| Reference | Targets | Tested | Observed mean | Chromosome null | Local null |
|---|---|---:|---:|---:|---:|
| Human | Mouse, rat, zebrafish | 15,446 | 0.6160 | 0.0138 | 0.1322 |
| Fission yeast (S. pombe) | S. japonicus, S. cerevisiae | 2,650 | 0.2161 | 0.0055 | 0.0542 |

These panels use external homology evidence to exercise the scoring method.
They do not benchmark upstream synteny callers or provide known evolutionary
events. Across both panels the existing pairwise Python API agreed exactly
on the selected partner, score and orientation for all 47,243 informative
comparisons. This checks consistency. Both implementations use the same chain
routine. A separate simulation test rebuilds shuffled links and compares
the permutation calculations with direct pairwise scoring.

The global and local models respectively yielded 15,403 and 15,311 adjusted
P-values at or below 0.05 in the animal panel, and 2,517 and 2,308 in the
yeast panel. The high detection rates and coarse minimum P-value of 0.005
limit discrimination. The tests assess enrichment relative to randomized
order. They do not identify exceptional loci among already conserved regions.
Observe how strongly the expected mean changes under the more local null.

## Data sources

The [validation manifest](../tools/validation_inputs.tsv) identifies the
reference annotation snapshots. Human, mouse, [rat rn7](https://hgdownload.soe.ucsc.edu/goldenPath/rn7/database/ncbiRefSeq.txt.gz)
and [zebrafish danRer11](https://hgdownload.soe.ucsc.edu/goldenPath/danRer11/database/ncbiRefSeq.txt.gz)
use merged RefSeq coding transcript bounds on numbered or sex chromosomes.
We retained uniquely placed symbols for building candidate links. Each
[MGI homology class](https://www.informatics.jax.org/downloads/reports/HOM_AllOrganism.rpt)
supplied all mapped human-to-target symbol combinations. These links can be
many-to-many. Focal scores require a reciprocal single partner in the
retained graph. Nearby ambiguous links can influence chain lengths.

The [fission yeast panel](validation.md) also uses [PomBase budding yeast relationships](https://www.pombase.org/monthly_releases/2026/pombase-2026-04-01/curated_orthologs/pombe_cerevisiae_orthologs.txt)
and [sacCer3 SGD gene positions](https://hgdownload.soe.ucsc.edu/goldenPath/sacCer3/database/sgdGene.txt.gz).
We matched pipe-separated IDs exactly against uniquely located nuclear ORF
names. Composite expression strings without an exact locus were skipped.
Across all panels, annotation gaps and inclusion rules can affect the
availability of apparently unique partners.

## Null controls

Run `python tools/calibrate_multi.py` for 100 independent simulated datasets
with 80 genes on two chromosomes and three target genomes per dataset.
Each target permutes partners within each chromosome. With five genes per
flank and 99 shuffles per analysis, 4.14% of raw tests met the nominal
5% cutoff (replicate-level standard error 0.25 percentage points). No
replicate had a BH rejection. The attainable P-value grid is coarse.

A second simulation used 20 genes on one chromosome with 499 shuffles.
The raw rate was 5.65% (standard error 0.74 percentage points), and 5 of 100
replicates had a BH rejection. Repeat with

```sh
python -c 'from tools.calibrate_multi import simulate; print(simulate(n=20, permutations=499))'
```

A third control restricted the simulated and tested permutations to bins
of 20 genes. With 80 genes and 99 shuffles, 4.41% of raw tests met the
5% cutoff (standard error 0.30 percentage points). None of 100 replicates
had a BH rejection. Repeat with the same import and `simulate(stratum_size=20)`.

These controls use single-copy links. They do not establish calibration
for complex duplications or phylogenetically correlated targets. All three
ran with Python 3.10 on Linux.

## Related methods

This is a documentation comparison. The [earlier benchmark](comparison.md)
separately describes which upstream functions were executed.

| Method | Published or documented capability | Relevant distinction |
|---|---|---|
| [GENESPACE](https://github.com/jtlovell/GENESPACE) | Orthology and synteny across genomes | SyntenyKIT consumes already computed pair sets. |
| [syntenet](https://github.com/almeidasilvaf/syntenet) | Inference and analysis of synteny networks | Our test statistic summarizes local order around a reference gene. |
| [SynNet-Pipeline](https://github.com/zhaotao1987/SynNet-Pipeline) | Microsynteny network construction and profiling | Our score requires no network clustering. |
| [JCVI MCscan](https://github.com/tanghaibao/jcvi/wiki/Mcscan-%28Python-version%29) | Collinearity analysis and microsynteny displays | JCVI anchors can supply each comparison. |
| [i-ADHoRe](https://academic.oup.com/nar/article/40/2/e11/2409742) | Multi-genome detection of homologous regions and statistical evaluation | The permutation family here consists of individual reference loci. |
| [Ensembl Compara](https://mart.ensembl.org/info/genome/compara/Ortholog_qc_manual.html) | Gene order conservation for ortholog quality assessment | The present analysis pools informative target scores with explicit exclusions. |

These overlaps rule out claiming novelty from multi-genome comparison,
gene order scoring or randomization alone. A formal comparison needs
matched inputs, known events, power and calibration across duplication regimes.
