# Phylogenetic context and ancestral adjacencies

Use a rooted species tree to summarize context across targets and propose ancestral adjacencies and branch changes. The two analyses share input labels but use different evidence. See the [method review and benchmark](phylogeny-review.md) before interpreting either.

## Try the included example

After installation, run this from the repository root to create [Figure 27](gallery.md#27-candidate-ancestral-gene-orders).

```sh
syntenykit phylogeny examples/gallery/phylogeny/comparisons.tsv --tree examples/gallery/phylogeny/species.nwk --orthogroups examples/gallery/phylogeny/groups.tsv --rate 0.5 --view ancestral -o ancestral.svg
```

Use `--table adjacencies` in place of `--view ancestral` and write to a new TSV path to examine support for every link. In simulations, missing annotations sharply reduced the precision of branch calls. Treat inferred changes as candidates for follow-up.

## Reproduce the example

From an installed source checkout, use a new directory for the generated data. This runs the benchmark as well as generating the example. All files are synthetic. The seed selects the example only.

```sh
python tools/simulate_phylogeny.py --example demo --seed 2026 > benchmark.jsonl
syntenykit phylogeny demo/comparisons.tsv --tree demo/species.nwk --orthogroups demo/groups.tsv --rate 0.5 --output evolutionary_conservation.tsv
for table in clades distance adjacencies paths
do
  syntenykit phylogeny demo/comparisons.tsv --tree demo/species.nwk --orthogroups demo/groups.tsv --rate 0.5 --table "$table" -o "$table.tsv"
done
for view in heatmap ancestral changes distance
do
  syntenykit phylogeny demo/comparisons.tsv --tree demo/species.nwk --orthogroups demo/groups.tsv --rate 0.5 --view "$view" -o "$view.svg"
done
```

Expect 8 tips, 80 reference loci and 193 candidate pairs. Root component 1 connects G002 through G009. Compare paths in either direction with demo/truth.json. Select an internal node with `--node Crown` on the ancestral view or center the eight-column heatmap with `--gene Aster_G037`. The default heatmap takes the first eight BED entries, which can cross a sequence boundary. Short labels can be clipped. Look up exact names in the TSV.

## Inputs

Use the multispecies manifest with columns `reference bed_a species bed_b format anchors` separated by tabs. Supply one reference and at least two distinct targets. Paths are relative to the manifest. Include all annotated genes in BED order, including intervening genes without an anchor. Supply an OrthoFinder membership TSV with a species column for each tip. Flat groups can hide paralogy even when each extant species has one copy.

The outer Newick node defines the root. Quote names with single quotes and double embedded quotes. Square-bracket comments are skipped. All labels must be unique, including internal nodes. Omitted internal names get @1, @2 and so on in postorder. Provide finite positive lengths for every non-root edge or omit all lengths for edge counts and a warning. A root stem is ignored. Use a headerless two-column tab-separated `--tip-map` from tree labels to manifest labels. Tips after mapping must equal the reference plus all targets. Inspect rooting, branch units and gene identifiers before use.

## Evidence and outputs

* **genes** gives the existing multispecies score for each informative reciprocal anchor with a default window of ten genes per side. The larger of the forward and reverse ordered chain lengths is doubled and divided by the combined available flank size. Missing scores stay blank. For the weighted mean, divide each branch among its informative descendant targets, sum shares per target and normalize to unit total at each locus. A single informative target receives weight one.
* **distance** reports the sum of edge lengths on the path from the reference, full-panel target weights, informative locus counts and means. **clades** compares the unweighted means inside and outside each target-only subtree, including individual tips, when both sides contain scores. Different genes can contribute to different summaries. These are descriptive contrasts with no independence assumption or significance test.
* **adjacencies** uses BED ranks and group assignments directly. A pair is present when the two uniquely assigned single-copy groups are immediate neighbors on one sequence, absent when separated on that sequence and unknown across sequences or with missing or ambiguous copies. Retain unordered pairs observed adjacent in at least one tip and measurable in at least two. Missing annotations can create false neighbors. A blank observed field means internal or unknown. The minimum-change and model columns can infer a state even at an unobserved tip. The consensus marks that tip unknown.
* **paths** lists each internal node's connected components of consensus present edges. Orient a linear path by its lexicographically first endpoint for reproducibility. Cycles or vertices with more than two neighbors produce a conflict with blank positions. No isolated genes, chromosome assignments, gene strands or direction are inferred.

Every pair is fit separately. Two passes over the tree compute globally optimal unit-cost states and branch differences, retaining ties. A separate log-space pass integrates all assignments under equal root frequencies and symmetric two-state transition probabilities. The probability of different endpoints on length t is (1 − exp(−2rt))/2. Unknown tips contribute equal likelihoods. Rate r defaults to 0.1 per branch unit, specified by the user and never fitted. The demonstration uses 0.5. Require agreement across optimal assignments and posterior support at least `--cutoff` (default 0.8) for each call. A branch call uses the joint probability of a gain, loss or unchanged endpoints. Require observations on both sides. Hidden repeated events remain undetectable. A rearrangement can affect multiple adjacencies.

The Python API exposes parse_newick, reconstruct, phylogeny, write_phylogeny, neighborhoods and phylo_plot. Inspect the CLI with `syntenykit phylogeny --help` or `--schema`. Memory grows with the locus-by-target matrix and the candidate-by-node state table. Identical tip patterns share state calculations. Use modest panels during evaluation.
