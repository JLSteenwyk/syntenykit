# SyntenyKIT

SyntenyKIT is an offline Python toolkit for **existing synteny results**.
Use it to validate MCScanX or JCVI output, inspect individual blocks, draw
coordinate plots, compare gene order across species and test conservation
against shuffled genomes.
Detection happens upstream. SyntenyKIT reads the resulting files directly.
The core toolkit requires only Python 3.10+. PDF and PNG export use optional dependencies.

**[Explore all 29 figures and copy the commands](docs/gallery.md)**

![Circular map of 1,865 synthetic anchor pairs on ten sequences per side](examples/map.svg)

Explore the [sequence matrix](examples/matrix.svg), [gene links](examples/links.svg),
[dot plot](examples/dotplot.svg), [orthogroup comparison](examples/memberships.svg)
and [block sizes](examples/sizes.svg).

Compare [sequence tracks](examples/stack.svg) and [gene neighborhoods](examples/neighborhood.svg).

| Task | Commands and reference |
| --- | --- |
| Check a file or count blocks and anchor pairs | [`validate`, `stats` and input formats](docs/formats.md) |
| Find blocks containing a gene, filter results or write TSV | [`inspect`, `filter`, `export`](docs/analysis.md) |
| Score one gene or all anchored loci | [`conservation`](docs/conservation.md), [cross-species validation](docs/validation.md) and [method comparison](docs/comparison.md) |
| Compare reference loci across species and test gene order | [`multispecies` and permutation tests](docs/multispecies.md) |
| Compare alternative anchored copies | [`duplicates` and simulation controls](docs/duplicates.md) |
| Compare neighborhoods on a species tree and infer candidate ancestral paths | [`phylogeny`](docs/phylogeny.md) and [simulation results](docs/phylogeny-review.md) |
| Plot validation and method comparison reports | [`benchmark` and JSONL inputs](docs/benchmarks.md) |
| Find candidate boundaries and plot local conservation | [`breakpoints` and `landscape`](docs/boundaries.md) |
| Stack genomes, examine neighboring genes or export PDF and PNG | [`stack`, `neighborhood` and figure options](docs/tracks.md) |
| Draw SVG figures or add OrthoHMM and OrthoFinder evidence | [`plot`, `annotate`](docs/analysis.md#svg-figures) |
| Explore connected components, species profiles and pair overlap | [`network`, `compare`](docs/networks.md) |
| Use the Python API, JSON schemas or handle errors | [Python and automation guide](docs/automation.md) |

## Try it from the checkout

In a virtual environment, run these commands from the repository root.

```sh
python -m pip install -e ".[dev]"
syntenykit validate tests/fixtures/two_blocks.collinearity --json
syntenykit stats tests/fixtures/two_blocks.collinearity --json
```

After release, install with `pip install syntenykit`. Use `python -m syntenykit`
interchangeably with `syntenykit`. Omit `--json` for human summaries or raw tables and figures.

Validation reports 2 blocks and 5 anchor rows. The full statistics for the
[synthetic fixture](tests/fixtures/two_blocks.collinearity) are

```json
{
  "schema_version": "1",
  "tool_version": "0.14.0.dev0",
  "command": "stats",
  "ok": true,
  "data": {
    "blocks": 2,
    "anchor_rows": 5,
    "distinct_gene_ids": 9,
    "plus_blocks": 1,
    "minus_blocks": 1,
    "min_anchors": 2,
    "max_anchors": 3,
    "mean_anchors": 2.5
  },
  "warnings": [],
  "errors": []
}
```

Each alignment contributes one block. Each row contributes one anchor pair.
Minimum, maximum and arithmetic mean use observed rows per block. These sizes
have no base-pair units. The global union of both ID columns preserves case,
punctuation and version suffixes. `A.2` occurs twice and counts once.
Plus and minus count relative block orientations. The file alone cannot
establish individual gene strands, species boundaries, genome gene counts,
coverage or one-to-one orthology.

## Follow an anchor through the analysis

```sh
syntenykit inspect tests/fixtures/two_blocks.collinearity --gene A.2 --anchors
syntenykit network tests/fixtures/two_blocks.collinearity --table nodes
syntenykit plot tests/fixtures/two_blocks.collinearity --kind links --bed-a tests/fixtures/genes.bed -o links.svg
```

The gene `A.2` appears in both blocks, with partners `B.2` and `C.8`. Its
degree is two in the network. The [link diagram](examples/links.svg) shows the two links from
the same position. BED intervals supply the coordinates.

Use `-o` to create a new file. Existing outputs are protected. With `--json`,
file-producing commands return inline text in `data.content` unless `-o` is
given. Plain files, gzip files and uncompressed standard input (`-`) work
offline. Use `--format jcvi` for JCVI anchors or `--format tsv` to reopen
a SyntenyKIT export.

## Discovery and verification

```sh
syntenykit --help
syntenykit --describe
syntenykit inspect --schema
python -m pytest -q
python -m build
python tests/check_wheel.py
```

Every command supports `--help`, `--json` and `--schema`. Exit codes are
0 for success (including warnings), 1 for invalid content, 2 for usage
and 3 for I/O or gzip errors. The [agent example](docs/automation.md#automation)
shows how to locate a truncated block without changing the input.

Figures use colors from [ggpubfigs (Steenwyk & Rokas, 2021)](https://doi.org/10.1128/MRA.00871-21)
via its Python implementation pypubfigs. Regenerate the synthetic figures
with `python examples/figures.py`.
