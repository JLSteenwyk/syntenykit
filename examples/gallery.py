"""Regenerate all gallery examples with the installed SyntenyKIT CLI.

Palette credits: ggpubfigs, Steenwyk & Rokas 2021, doi:10.1128/MRA.00871-21.
"""

from pathlib import Path
import runpy
import subprocess
import tempfile
import sys
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
DIR = ROOT / "examples/gallery"


def save(path, text):
    path.write_text(text, encoding="utf-8", newline="\n")


def demo():
    """Eight reference tracks, three partners, inversions and shifted segments."""
    manifest = ["reference\tbed_a\tspecies\tbed_b\tformat\tanchors"]
    for prefix in "ABCD":
        genes = []
        blocks = []
        for chrom in range(1, 9):
            for i in range(48):
                start = i * 10000 + 500 * (i % 4)
                genes.append(
                    f"{prefix}{chrom}\t{start}\t{start + 3000}\t{prefix}{chrom}.{i + 1:02}"
                )
            if prefix == "A":
                continue
            if prefix == "B":
                start = [14, 6, 17, 9, 11, 8, 16, 6][chrom - 1]
                stop = [26, 18, 26, 17, 30, 22, 27, 13][chrom - 1]
                segments = [
                    (0, start, chrom, 0, 1),
                    (start, stop, chrom, stop - 1, -1),
                    (stop, 36, chrom, stop, 1),
                    (36, 48, chrom % 8 + 1, 36, 1),
                ]
            elif prefix == "C":
                segments = [(0, 48, chrom, 47, -1)]
            else:
                segments = [(0, 48, chrom, 0, 1)]
            span = [20, 30, 12, 25, 32, 20, 36, 16][chrom - 1]
            for lo, hi, target, first, step in segments:
                pairs = []
                for i in range(lo, hi):
                    j = first + step * (i - lo)
                    if prefix == "D" and 10 <= i < 10 + span:
                        j = (
                            10
                            + ((i - 10) * [3, 7, 5, 9, 11, 3, 13, 7][chrom - 1]) % span
                        )
                    if prefix == "C" and i == 7:
                        continue
                    pairs.append(
                        (f"A{chrom}.{i + 1:02}", f"{prefix}{target}.{j + 1:02}")
                    )
                if prefix == "D" and lo == 0:
                    pairs.append((f"A{chrom}.06", f"D{chrom}.07"))
                blocks.append((f"A{chrom}", f"{prefix}{target}", step, pairs))
        save(DIR / f"{prefix}.bed", "\n".join(genes) + "\n")
        if prefix == "A":
            continue
        if prefix == "B":
            data = []
            for n, (a, b, step, pairs) in enumerate(blocks):
                direction = "plus" if step == 1 else "minus"
                data.append(
                    f"## Alignment {n}: score={len(pairs) * 10} e_value=1e-8 N={len(pairs)} {a}&{b} {direction}"
                )
                data.extend(f"{n}-{i}:\t{x}\t{y}\t0" for i, (x, y) in enumerate(pairs))
            fmt, filename = "mcscanx", "B.collinearity"
            save(
                DIR / "families.txt",
                "".join(
                    f"OG{a}: {a} {b}\n" for _, _, _, pairs in blocks for a, b in pairs
                ),
            )
        else:
            data = [
                line
                for _, _, _, pairs in blocks
                for line in ["###", *[f"{x}\t{y}\t1" for x, y in pairs]]
            ]
            fmt, filename = "jcvi", prefix + ".anchors"
        save(DIR / filename, "\n".join(data) + "\n")
        manifest.append(
            f"Alpha\tA.bed\t{dict(B='Beta', C='Gamma', D='Delta')[prefix]}\t{prefix}.bed\t{fmt}\t{filename}"
        )
    save(DIR / "panel.tsv", "\n".join(manifest) + "\n")
    genes = [
        f"{p}\t{i * 100}\t{i * 100 + 70}\t{p}{i}" for p in "ABCD" for i in range(1, 12)
    ]
    save(DIR / "local.bed", "\n".join(genes) + "\n")
    links = []
    for n, (a, b, lo, hi, orientation) in enumerate(
        [
            ("A", "B", 1, 11, "plus"),
            ("B", "C", 1, 3, "plus"),
            ("B", "C", 4, 8, "minus"),
            ("B", "C", 9, 11, "plus"),
            ("C", "D", 1, 11, "plus"),
        ]
    ):
        links.append(
            f"## Alignment {n}: score=50 e_value=0 N={hi - lo + 1} {a}&{b} {orientation}"
        )
        for i in range(lo, hi + 1):
            j = lo + hi - i if orientation == "minus" else i
            links.append(f"{n}-{i - lo}:\t{a}{i}\t{b}{j}\t1")
    save(DIR / "local.collinearity", "\n".join(links) + "\n")
    extra = [
        "## Alignment 5: score=50 e_value=0 N=5 B&D minus",
        *[f"5-{i}:\tB{i + 4}\tD{8 - i}\t1" for i in range(5)],
    ]
    save(DIR / "multiple.collinearity", "\n".join(links + extra) + "\n")
    save(
        DIR / "groups.txt",
        "".join(f"OG{i}: A{i} B{i} C{i} D{i}\n" for i in range(1, 12)),
    )


def copy_demo():
    """One reference and two targets with different duplicated segments."""
    manifest = ["reference\tbed_a\tspecies\tbed_b\tformat\tanchors"]
    groups = ["Orthogroup\tRef\tNorth\tSouth"]
    for tag, name in [("N", "North"), ("S", "South")]:
        genes = []
        pairs = ["###"]
        for j in range(1, 49):
            genes.append(f"{tag}1\t{j * 100}\t{j * 100 + 50}\t{tag}{j}")
            pairs.append(f"A1.{j:02}\t{tag}{j}\t1")
        pairs.append("###")
        for i in range(1, 49):
            j = 49 - i if tag == "N" else 1 + ((i - 1) * 5) % 48
            genes.append(f"{tag}2\t{i * 100}\t{i * 100 + 50}\t{tag}b{j}")
            if (tag == "N" and (j % 5 or j == 20)) or (tag == "S" and j % 3 == 0):
                pairs.append(f"A1.{j:02}\t{tag}b{j}\t1")
        save(DIR / f"{name}.bed", "\n".join(genes) + "\n")
        save(DIR / f"{name}.anchors", "\n".join(pairs) + "\n")
        manifest.append(f"Ref\tA.bed\t{name}\t{name}.bed\tjcvi\t{name}.anchors")
    for j in range(1, 49):
        groups.append(f"OG{j}\tA1.{j:02}\tN{j}, Nb{j}\tS{j}, Sb{j}")
    save(DIR / "copies.tsv", "\n".join(manifest) + "\n")
    save(DIR / "copies.groups.tsv", "\n".join(groups) + "\n")


def tree_demo():
    """Generate a fresh, known history without running the full benchmark."""
    simulator = runpy.run_path(str(ROOT / "tools/simulate_phylogeny.py"))
    dest = DIR / "phylogeny"
    dest.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as folder:
        source = Path(folder) / "demo"
        simulator["save"](source, 2026)
        for path in source.iterdir():
            save(dest / path.name, path.read_text(encoding="utf-8"))


def commands():
    d = "examples/gallery"
    small = "tests/fixtures"
    base = f"{d}/B.collinearity --bed-a {d}/A.bed --bed-b {d}/B.bed"
    tiny = f"{small}/two_blocks.collinearity --bed-a {small}/genes.bed"
    local = f"{d}/local.collinearity --bed-a {d}/local.bed"
    copies = f"duplicates {d}/copies.tsv --orthogroups {d}/copies.groups.tsv"
    tree = f"phylogeny {d}/phylogeny/comparisons.tsv --tree {d}/phylogeny/species.nwk --orthogroups {d}/phylogeny/groups.tsv --rate 0.5"
    panel = f"multispecies {d}/panel.tsv"
    return [
        ("Circular map", f"plot {base} --kind map"),
        ("Sequence matrix", f"plot {base} --kind matrix"),
        ("Anchor dot plot", f"plot {base} --kind dotplot"),
        ("Gene links", f"plot {tiny} --kind links"),
        (
            "Membership evidence",
            f"plot {tiny} --kind links --groups {small}/Orthogroups.tsv --species-a Alpha --species-b Beta",
        ),
        ("Block size distribution", f"plot {d}/B.collinearity --kind sizes"),
        (
            "Four genome tracks",
            f"stack {local} --track A --track B --track C --track D",
        ),
        ("Focal gene and partners", f"neighborhood {local} --gene B6 --flank 4"),
        (
            "Membership in a neighborhood",
            f"neighborhood {local} --gene B6 --flank 4 --groups {d}/groups.txt",
        ),
        (
            "Three partner windows",
            f"neighborhood {d}/multiple.collinearity --bed-a {d}/local.bed --gene B6 --flank 5",
        ),
        ("Three sequence tracks", f"stack {tiny} --track bb1 --track aa1 --track bb2"),
        (
            "Accessible neighborhood colors",
            f"neighborhood {tiny} --gene A.2 --flank 3 --theme colorblind",
        ),
        ("Conservation across window sizes", "benchmark docs/validation.jsonl"),
        ("Method comparison", "benchmark docs/comparison.jsonl --kind comparison"),
        (
            "Genome-wide conservation",
            f"landscape {d}/scores.tsv --bed-a {d}/A.bed --bin-size 30000",
        ),
        ("Candidate boundaries", f"breakpoints {base} --map A1"),
        ("Boundary evidence", f"breakpoints {base} --detail 1"),
        ("Multi-species heatmap", f"{panel} --view heatmap --gene A1.14"),
        ("Multi-species neighborhood", f"{panel} --view neighborhood --gene A1.18"),
        (
            "Permutation distribution",
            f"{panel} --view null --permutations 99 --seed 42 --stratum-size 20",
        ),
        ("Target-specific contrast", f"{panel} --view contrast --target Delta"),
        (
            "Alternative copy neighborhoods",
            f"{copies} --view ribbons --gene A1.20 --target North",
        ),
        ("Copy score differences", f"{copies} --view comparison --target South"),
        ("Anchored copies per group", f"{copies} --view heatmap"),
        ("Neighbor retention", f"{copies} --view retention --target North"),
        ("Conservation across the species tree", f"{tree} --view heatmap"),
        ("Candidate ancestral gene orders", f"{tree} --view ancestral"),
        ("Candidate adjacency changes by branch", f"{tree} --view changes"),
        ("Local context by tree distance", f"{tree} --view distance"),
    ]


def run(command):
    return subprocess.check_output(
        [sys.executable, "-m", "syntenykit", *command.split()], cwd=ROOT
    )


def main():
    DIR.mkdir(exist_ok=True)
    demo()
    copy_demo()
    tree_demo()
    prep = "conservation examples/gallery/B.collinearity --bed-a examples/gallery/A.bed --bed-b examples/gallery/B.bed --all-genes --flank 5 --groups examples/gallery/families.txt"
    (DIR / "scores.tsv").write_bytes(run(prep))
    intro = """# SyntenyKIT figure gallery

Run these commands from the repository root after installing SyntenyKIT.
Choose a new output filename on each run. SVG is editable. Install the
`export` extra to use a PDF or PNG filename. Add `--dpi 600` for a 600 dpi PNG.

Figures 13 and 14 use the [validation](validation.md) and [comparison](comparison.md)
aggregates. All other examples use synthetic inputs. The [generator](../examples/gallery.py)
builds the inputs and runs every command offline. Run `python examples/gallery.py`
to refresh the examples and this page. The gallery uses [ggpubfigs palettes](https://doi.org/10.1128/MRA.00871-21).

[Plot inputs](formats.md) · [Neighborhoods](tracks.md) · [Breakpoints](boundaries.md) · [Multi-species profiles](multispecies.md) · [Benchmark inputs](benchmarks.md) · [Duplicate copies](duplicates.md) · [Phylogeny](phylogeny.md)

Figures 26–29 use a [simulated history](../examples/gallery/phylogeny/truth.json) with eight tips and 80 groups. Review the [effect of missing annotations](phylogeny-review.md) before interpreting candidate changes.

"""
    rows = []
    for i, (name, cmd) in enumerate(commands(), 1):
        raw = run(cmd)
        assert ET.fromstring(raw).tag.endswith("svg")
        file = f"figure-{i:02}.svg"
        (DIR / file).write_bytes(raw)
        rows.append(
            f'## {i}. {name}\n\n[<img width="460" alt="{name}" src="../examples/gallery/{file}">](../examples/gallery/{file})\n\n```sh\nsyntenykit {cmd} -o {file}\n```\n'
        )
    save(
        ROOT / "docs/gallery.md",
        intro
        + "\n".join(rows)
        + "\n\nFigure 15 uses the included score table. Rebuild it with\n\n```sh\nsyntenykit "
        + prep
        + " -o scores.tsv\n```\n",
    )


if __name__ == "__main__":
    main()
