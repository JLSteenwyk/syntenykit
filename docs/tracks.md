# Ordered genome tracks and gene neighborhoods

These commands work from one existing anchor file. Prepare BED4+ coordinates for all selected anchors. Use column 6 of BED6 to specify + or - strand. Other or missing values draw rectangles. Gene spacing represents rank within a sequence. BED intervals are sorted by start, end and ID. The commands accept the same input formats, whole-block filters, output safeguards, gzip and JSON options as plot.

## Stack

```sh
syntenykit stack results.collinearity --bed-a genes.bed \
  --track a1,a2 --track b1 --track c1,c2 \
  --label Alpha --label Beta --label Gamma \
  --color '#0077BB' --color '#009988' --color '#7648A0' -o tracks.svg
```

Provide a combined BED with unique sequence names. Each repeated track lists the sequences of one genome in display order, separated by commas. Labels and colors are optional. When specified, supply one per track. Only pairs between selected tracks are shown. Nonadjacent pairs get their own panels. A ring identifies genes with multiple distinct partners in another track. Such links do not prove duplication. A minus block indicates relative reverse order and does not establish an inversion event.

## Neighborhood

```sh
syntenykit neighborhood tests/fixtures/two_blocks.collinearity --gene A.2 --flank 2 \
  --bed-a tests/fixtures/genes.bed --groups tests/fixtures/Orthogroups.tsv -o neighborhood.svg
```

Choose one anchored gene on either side. Use separate BEDs with --bed-b if the two sides have distinct coordinate namespaces. If the ID identifies more than one anchored locus, use sequence or block filters to disambiguate. Each direct partner receives a separate panel. Flank defaults to 10 genes on either side and stops at sequence ends. Windows include unanchored BED records. Only observed links within both windows are shown. A zero flank shows just the focal pair. The summary counts each input anchor row once across overlapping panels. Here repeated_loci flags a focal gene with multiple partners.

For both commands, --groups switches ribbon colors to membership evidence. Species restrictions always apply to the original anchor columns. Use them only when those columns have consistent identities. Shared membership alone cannot establish pairwise orthology. The commands retain selected pairs and BED records in memory. Use smaller selections for readability on dense inputs.

## Figure styling and export

`plot`, `stack` and `neighborhood` write editable SVG by default. Choose a new file ending in .pdf or .png for binary export. Install the optional extra with `python -m pip install -e ".[export]"` and ensure the Cairo library is available. SVG output and scoring use only the Python standard library.

```sh
syntenykit neighborhood tests/fixtures/two_blocks.collinearity --bed-a tests/fixtures/genes.bed --gene A.2 --flank 3 --theme colorblind --width-mm 150 --gene-gap 0.25 --dpi 600 -o local.png
syntenykit plot tests/fixtures/two_blocks.collinearity --kind sizes --theme grayscale --title "Block sizes" --font "DejaVu Sans" -o sizes.pdf
```

- Use `--width-mm` or `--height-mm` for proportional resizing. Supplying both fits the figure inside that page. PNG defaults to 300 dpi and accepts 72–1200, subject to a limit of 80 megapixels and 32,760 pixels per edge.
- Choose `--theme default`, `colorblind` or `grayscale`. Alternatively supply `--palette '#0072B2,#D55E00,#CC79A7,#E69F00,#606060'` for shared/plus, minus, disjoint, ambiguous and unmapped colors. Short palettes cycle. Check contrast and font availability before publication.
- `--opacity` sets ribbon and map link opacity between 0 and 1. For gene tracks, `--gene-gap` reserves a fraction of each rank slot, from 0 to 0.9. Width caps on sparse tracks can leave more space.
- Repeat `--rename 'A.2=Target'` to replace exact visible text labels. This leaves source identifiers in tooltips intact. Long labels may need shortening. `--title` overrides the heading.
- Use `syntenykit.FigureStyle` with the Python functions. Binary export accepts trusted SVG generated locally by SyntenyKIT.

```python
from io import StringIO
from pathlib import Path
import syntenykit as sk

data = Path("tests/fixtures")
with (data / "genes.bed").open(encoding="utf-8") as f:
    bed = sk.read_bed(f)
with (data / "two_blocks.collinearity").open(encoding="utf-8") as f:
    blocks = list(sk.iter_blocks(f))
tracks = [sk.Track(seq, (seq,), color) for seq, color in
          zip(("bb1", "aa1", "bb2"), ("#0077BB", "#009988", "#7648A0"))]
svg = StringIO()
sk.stack(blocks, svg, tracks=tracks, bed_a=bed)
local = StringIO()
sk.neighborhood(blocks, local, gene="A.2", bed_a=bed,
                style=sk.FigureStyle(theme="colorblind", width_mm=150))
png = sk.export_figure(local.getvalue(), "png", dpi=600)
```
