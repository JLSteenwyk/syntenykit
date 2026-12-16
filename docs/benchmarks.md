# Plot benchmark reports

The `benchmark` command renders precomputed JSON Lines reports offline.
It reads the [validation](validation.md) and [method comparison](comparison.md)
outputs directly. The external programs used to collect the measurements
are unnecessary for plotting.

```sh
syntenykit benchmark docs/validation.jsonl -o validation.svg
syntenykit benchmark docs/comparison.jsonl --kind comparison -o comparison.svg
syntenykit benchmark --schema
```

[See both plots in the gallery](gallery.md#13-conservation-across-window-sizes).
Use a new output file. Omitting `-o` writes SVG to stdout. With `--json`,
the response includes `kind`, dataset count, plotted row count and SVG
content (null when writing to disk). The optional `export` extra enables
PNG and PDF paths. Use `--dpi` only with PNG. Gzip files and plain stdin
are supported.

## Validation

Start each dataset with a unique name. Follow it with one measurement per
flank size. Here is a synthetic example.

```jsonl
{"dataset":"Example pair"}
{"flank":5,"n":80,"shuffled_mean":0.11,"mean":0.62}
{"flank":10,"n":80,"shuffled_mean":0.08,"mean":0.51,"by_distance":{"edge":{"n":12,"mean":0.42},"interior":{"n":60,"mean":0.55}}}
```

Flank sizes and sample counts are positive integers. Means range from zero
to one. The optional second panel compares pairs less than 250 kb from an
alignment boundary with those at least 250 kb away. Its two counts follow
the legend order. Omit `by_distance` or use an empty object when unavailable.

## Method comparison

Supply one record per dataset. The optional leading JCVI reader summary
in the repository report is skipped. A synthetic record follows.

```jsonl
{"dataset":"Example pair","pairs":80,"inside":60,"results":{"2":{"pearson":0.76},"10":{"pearson":0.49,"outside":0.24,"inside":0.62}}}
```

The top panel pairs Pearson correlations with Ensembl gene order conservation
at two and ten neighbors per flank. The axis expands to include negative
correlations when present. The bottom panel compares mean ten-flank scores
outside and inside MCScanX blocks. Both groups need at least one pair.
The names `yeast` and `mammal` label the bundled fission yeast and human–mouse
comparisons. Use descriptive names for your own datasets. Additional fields
in either report are ignored.

## Python

```python
from pathlib import Path
import syntenykit as sk

with open("docs/validation.jsonl", encoding="utf-8") as stream:
    summary, svg = sk.benchmark(stream, kind="validation")
print(summary.datasets, summary.rows)
with Path("validation.svg").open("x", encoding="utf-8") as output:
    output.write(svg)
```

Malformed rows raise `FormatError` with diagnostic code `E_BENCHMARK`.
The command reports the physical input line when available and leaves
the output path untouched.
