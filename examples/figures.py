"""Recreate the editable SVG figures from the packaged synthetic examples.

Palette: ggpubfigs (Steenwyk & Rokas, 2021), doi:10.1128/MRA.00871-21.
"""

from pathlib import Path

import syntenykit as sk

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "tests" / "fixtures"


def main() -> None:
    with (DATA / "genes.bed").open(encoding="utf-8") as handle:
        bed = sk.read_bed(handle)
    for kind in ("sizes", "links", "dotplot"):
        with (
            (DATA / "two_blocks.collinearity").open(encoding="utf-8") as stream,
            (HERE / f"{kind}.svg").open("w", encoding="utf-8", newline="") as output,
        ):
            sk.plot(
                sk.iter_blocks(stream),
                output,
                kind=kind,
                bed_a=None if kind == "sizes" else bed,
            )


if __name__ == "__main__":
    main()
