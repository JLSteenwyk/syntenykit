"""Recreate the editable SVG figures from the packaged synthetic examples.

Palette: ggpubfigs (Steenwyk & Rokas, 2021), doi:10.1128/MRA.00871-21.
"""

from pathlib import Path

import syntenykit as sk

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "tests" / "fixtures"


def overviews() -> None:
    """Synthetic rearrangements across ten sequence pairs, with unequal block sizes."""
    bed = []
    lines = []
    for prefix in "AB":
        for i in range(10):
            seq = f"{prefix}{i + 1}"
            for j in range(240):
                bed.append(f"{seq} {100 * j} {100 * j + 80} {seq}.{j}")
    for i, partner in enumerate([2, 0, 4, 1, 7, 3, 8, 5, 9, 6]):
        for k, (start, n, shift) in enumerate(
            [(0, 126 - i * 5, 0), (130, 60, 3), (200, 23, 7)]
        ):
            block = 3 * i + k
            a, b = f"A{i + 1}", f"B{(partner + shift) % 10 + 1}"
            reverse = (i + 2 * k) % 4 == 1
            orientation = "minus" if reverse else "plus"
            lines.append(
                f"## Alignment {block}: score=1 e_value=0 N={n} {a}&{b} {orientation}"
            )
            for j in range(n):
                pos = n - 1 - j if reverse else j
                lines.append(f"{block}-{j}: {a}.{start + j} {b}.{start + pos} 0")
    index = sk.read_bed(bed)
    for kind in ("map", "matrix"):
        with (HERE / f"{kind}.svg").open("w", encoding="utf-8", newline="") as out:
            sk.plot(sk.iter_blocks(lines), out, kind=kind, bed_a=index)


def main() -> None:
    overviews()
    with (DATA / "genes.bed").open(encoding="utf-8") as handle:
        bed = sk.read_bed(handle)
    with (DATA / "Orthogroups.tsv").open(encoding="utf-8") as handle:
        groups = sk.read_orthogroups(handle)
    with (DATA / "two_blocks.collinearity").open(encoding="utf-8") as stream:
        blocks = list(sk.iter_blocks(stream))
    with (HERE / "stack.svg").open("w", encoding="utf-8", newline="") as output:
        sk.stack(
            blocks,
            output,
            bed_a=bed,
            tracks=[
                sk.Track(name, (name,), color)
                for name, color in zip(
                    ("bb1", "aa1", "bb2"), ("#0077BB", "#009988", "#7648A0")
                )
            ],
            style=sk.FigureStyle(title="Three sequence tracks"),
        )
    with (HERE / "neighborhood.svg").open("w", encoding="utf-8", newline="") as output:
        sk.neighborhood(
            blocks,
            output,
            bed_a=bed,
            gene="A.2",
            flank=3,
            style=sk.FigureStyle(theme="colorblind"),
        )
    for name in ("sizes", "links", "dotplot", "memberships"):
        kind = "links" if name == "memberships" else name
        with (
            (DATA / "two_blocks.collinearity").open(encoding="utf-8") as stream,
            (HERE / f"{name}.svg").open("w", encoding="utf-8", newline="") as output,
        ):
            sk.plot(
                sk.iter_blocks(stream),
                output,
                kind=kind,
                groups=groups.for_species("Alpha", "Beta")
                if name == "memberships"
                else None,
                bed_a=None if kind == "sizes" else bed,
            )


if __name__ == "__main__":
    main()
