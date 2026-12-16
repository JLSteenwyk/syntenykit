# Networks and comparative evidence

```sh
syntenykit network tests/fixtures/two_blocks.collinearity --table edges
syntenykit network tests/fixtures/two_blocks.collinearity --table graphml -o synteny.graphml
syntenykit network tests/fixtures/two_blocks.collinearity --table profiles --species-map tests/fixtures/species.tsv
syntenykit compare tests/fixtures/two_blocks.collinearity tests/fixtures/two_blocks.anchors --other-format jcvi --json
```

## What the graph represents

Each **exact gene ID** becomes a vertex. IDs must be unique across genomes
unless the same string really represents the same node. Reversed and repeated
anchor pairs share an undirected edge. All observations contribute to support.
Self-loops are retained. A loop contributes two to degree. The reference
fixture gives nine nodes, five edges and four connected components.
`A.2` connects to both `B.2` and `C.8`.

| `network --table` | Contents |
| --- | --- |
| `edges` (default) | Sorted endpoints, component, row support, distinct supporting block IDs in source order and counts by orientation |
| `nodes` | ID, component, degree after collapsing repeats, and endpoint occurrences before collapsing repeats |
| `components` | Counts of nodes, edges, anchor rows and unique self-loops per connected component |
| `profiles` | Number of distinct observed nodes per component and species |
| `graphml` | Undirected [GraphML](https://graphml.graphdrawing.org/primer/graphml-primer.html) with stable XML IDs, gene labels, node metrics and edge evidence |

Component numbers start at zero in order of each component's smallest ID.
They are local to this graph. Removing edges can change component numbers.
The JSON summary includes the largest component size in nodes (zero for an
empty network). Use `-o` with `--json` for a summary without the full text.

For profiles, pass a tab-separated file headed `gene_id` and `species`.
Every observed gene must have a unique assignment. The species name
`component` is reserved for the first output column. Zero means no observed
anchor endpoint in that component, which cannot demonstrate gene loss.
The [synthetic map](../tests/fixtures/species.tsv) gives the following counts.

| component | Alpha | Beta | Gamma |
| --- | --- | --- | --- |
| 0 | 1 | 1 | 0 |
| 1 | 1 | 1 | 1 |
| 2 | 1 | 1 | 0 |
| 3 | 1 | 0 | 1 |

Like [syntenet](https://bioconductor.org/packages/release/bioc/html/syntenet.html)
and [SynNet-Pipeline](https://github.com/zhaotao1987/SynNet-Pipeline),
SyntenyKIT uses anchor pairs as undirected links. This release starts from
existing blocks and reports reachability, with evidence counts for each link.
Connected components can span several families. Community detection, species
tree reconstruction and evolutionary event inference are outside this analysis.

## Comparing two sets of blocks

`compare LEFT RIGHT` writes one row per distinct unordered pair across both
inputs, with support and source block IDs on each side. The second dialect
defaults to `--format`. Override with `--other-format`. Filters apply to both
files, even when block IDs have different meanings in each. Use `filter` first
when the two inputs need different selections.

The JSON summary reports shared pairs, pairs unique to either input and
Jaccard similarity (intersection size divided by union size, null for an empty
union). Shared pairs are classified by their **relative block orientation**.
All supporting blocks on each side must agree internally and have known
orientation. Otherwise the comparison is unresolved. A reversal of a sequence
in an assembly can also change this value. These counts cannot establish
an inversion. In the example all five pairs match and all five orientations
are unresolved because the JCVI file has none.

To compare results with different gene IDs, supply a common membership table.

```sh
syntenykit compare tests/fixtures/two_blocks.collinearity tests/fixtures/two_blocks.anchors --other-format jcvi --by group --groups tests/fixtures/Orthogroups.tsv --json
```

Each endpoint must have one unique membership. Ambiguous and unmapped anchors
are excluded with `W_EXCLUDED` and counted separately per input. Use `annotate`
on each input for all candidates. In the example two unambiguous rows on each
side map to two group pairs, including one within-group pair. Group similarity
describes overlap in the retained evidence only. The same species restrictions
apply to both files. Both analyses keep distinct pairs and block support in
memory. Network construction also holds the vertices and adjacency lists.

## Python

```python
from pathlib import Path
import syntenykit as sk

base = Path("tests/fixtures")
with (base / "two_blocks.collinearity").open(encoding="utf-8") as stream:
    graph = sk.build_network(sk.iter_blocks(stream))
print(graph.summary)
print([n.gene_id for n in graph.nodes if n.degree > 1])  # ['A.2']
with (base / "two_blocks.collinearity").open(encoding="utf-8") as left, (base / "two_blocks.anchors").open(encoding="utf-8") as right:
    overlap = sk.compare(sk.iter_blocks(left), sk.iter_blocks(right, format="jcvi"))
print(overlap.shared_pairs, overlap.jaccard)  # 5 1.0
```

Use `write_network(graph, output, table="edges")` with a text handle. For
profiles add `species=read_species_map(stream)`. The optional third positional
argument of `compare` is a text handle for pair-level evidence. The optional
`groups=` keyword enables orthogroup projection.
