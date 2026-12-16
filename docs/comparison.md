# Genome-wide conservation benchmarks

We scored the [same one-to-one pairs and full gene tracks](validation.md)
with two window sizes. A flank of 2 uses up to two genes on each side.
The smaller window tracked Ensembl's gene order conservation (GOC) scores
more closely in both datasets. Neither method provides ground truth.
These correlations cannot establish accuracy or an optimal window size.

| Dataset | Pairs | Flank | Mean SyntenyKIT | Pearson r with GOC | Batch seconds |
|---|---:|---:|---:|---:|---:|
| Fission yeasts | 4,254 | 2 | 0.634 | 0.860 | 0.31 |
| Fission yeasts | 4,254 | 10 | 0.405 | 0.620 | 0.60 |
| Human–mouse | 16,145 | 2 | 0.794 | 0.815 | 2.17 |
| Human–mouse | 16,145 | 10 | 0.728 | 0.617 | 3.94 |

The harness runs the [Ensembl Compara Perl scoring methods](https://github.com/Ensembl/ensembl-compara/blob/002f890a5647dfa0d63db9b31c747c033b362525/modules/Bio/EnsEMBL/Compara/RunnableDB/OrthologQM/GeneOrderConservation.pm#L259-L369)
in isolation with our ordered genes, strands and links. GOC uses two
neighbors per side, relative strands and an allowed gap of one. We kept the
larger directional score and divided by 100. Mean GOC was 0.663 for yeasts
and 0.851 for mammals. We skipped database preparation, paralog collapsing
and the eHive workflow. SyntenyKIT measures ordered links without strand
information. We used one score per pair from the A side for all summaries.

## Do pairs in detected blocks have higher scores?

We supplied the same matched pairs with unit weights to
[GENESPACE run_mcscanx](https://github.com/jtlovell/GENESPACE/blob/7561036be821e333c1dfb52461ccec7222e95582/R/run_mcscanx.R)
and its [MCScanX_h executable](https://github.com/wyp1125/MCScanX/tree/0956cb8f900c152e2be8ba3196829e50ab454b94)
with block size 5 and gap limit 25. We captured the intermediate collinearity
file. SyntenyKIT, the wrapper and [syntenet's edge reader](https://github.com/almeidasilvaf/syntenet/blob/1607c7f2f69cb3ba9e7b979cb20b705edbeee05e/R/04_synteny_detection.R#L69-L88)
returned identical ordered block IDs and gene pairs after converting wrapper
IDs to zero-based indices and stripping the wrapper's `xxxx` suffix.

| Dataset | Blocks | Rows | Distinct pairs inside | Mean inside | Mean outside |
|---|---:|---:|---:|---:|---:|
| Fission yeasts | 265 | 3,225 | 3,218 | 0.485 | 0.157 |
| Human–mouse | 276 | 15,735 | 15,706 | 0.739 | 0.351 |

Inside means the pair occurred in at least one block. Means use flank 10
and all original pairs and annotated genes for scoring. Both analyses use
gene order, so this enrichment is descriptive. The comparison covers these
functions only. Separately, the [JCVI AnchorFile reader](https://github.com/tanghaibao/jcvi/blob/90e3811f7c04293689b52be61be31d379806031e/src/jcvi/compara/base.py)
and SyntenyKIT agreed on all five upstream test files, including block
boundaries and ordered gene and score tokens (154 blocks and 1,968 rows).

## Correctness and timing

All 40,798 pair and flank combinations matched an independent quadratic
dynamic program for order and score. All partner fields matched single-gene
calls for 20 evenly spaced A loci per dataset and flank (80 checks).
Two full runs gave identical non-timing fields in the [results](comparison.jsonl).

Linux timings use Python 3.10 and pre-parsed inputs. Batch time is the median
of three runs including indexing, both directions and collecting A results.
The JSONL also records elapsed time for the 20 individual calls combined
and median Perl scoring time after indexing. The workloads differ and
cannot support a speed ranking. A separate end-to-end CLI run on the
[plant MCScanX example](conservation.md) took 8.9 seconds with flank 10,
writing 112,070 directed comparisons across 61,697 loci from 56,085 rows.

## Repeat offline

Use the [validation input snapshots](../tools/validation_inputs.tsv) and
check out the linked source revisions in sibling directories named
`ensembl-compara`, `GENESPACE`, `MCScanX`, `syntenet` and `jcvi`.
Use a writable working directory and paths without spaces for the upstream
wrapper. Install SyntenyKIT and the pinned JCVI checkout in the benchmark
environment. The harness also requires Perl, Rscript, data.table (tested
with 1.17.8) and a C++ compiler. These are benchmark-only dependencies.
Run from the SyntenyKIT root with the two paths adjusted.

```sh
repos=/path/to/checkouts
inputs=/path/to/validation-inputs
(cd "$repos/MCScanX" && g++ -O2 struct.cc mcscan_h.cc read_homology.cc out_homology.cc dagchainer.cc msa.cc permutation.cc -o MCScanX_h)
python tools/comparison/run.py "$inputs" "$repos" > results.jsonl
```

Use matching input hashes for replication. The harness checks the extracted
Perl and R source files against their SHA-256 digests. Run without Python
optimization so assertions remain enabled.
