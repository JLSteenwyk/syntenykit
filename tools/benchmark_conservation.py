"""Offline controls on UCSC annotations plus a user-supplied MCScanX result."""

import argparse
import gzip
from collections import defaultdict
from pathlib import Path
from statistics import median
from time import perf_counter

import syntenykit as sk


def control(path: Path, kind: str) -> None:
    # Keep one span per gene per chromosome, merging transcript bounds.
    genes = {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        for line in f:
            fields = line.split()
            key = (fields[2], fields[12] if kind == "fly" else fields[1])
            start, end = int(fields[4]), int(fields[5])
            a, b = genes.get(key, (start, end))
            genes[key] = (min(start, a), max(end, b))
    chromosomes = defaultdict(list)
    for (seq, gene), (start, end) in genes.items():
        chromosomes[seq].append((start, end, gene))
    seq = max(chromosomes, key=lambda s: len(chromosomes[s]))
    source = sorted(chromosomes[seq])
    center = len(source) // 2
    query = source[center][2]
    runs = []
    for case, expected in [("forward", 1.0), ("reverse", 1.0), ("half", 0.5)]:
        rows = [
            (i, len(source) - 1 - i if case == "reverse" else i)
            for i in range(len(source))
            if case != "half" or (i - center) % 2 == 0
        ]
        lines = ["###"] + [f"{source[i][2]} copy_{source[j][2]} 1" for i, j in rows]
        coords = [f"{seq} {a} {b} {gene}" for a, b, gene in source]
        for _ in range(3):
            then = perf_counter()
            r = sk.conservation(
                sk.iter_blocks(lines, format="jcvi"),
                bed_a=sk.read_bed(coords),
                bed_b=sk.read_bed(
                    f"{seq} {a} {b} copy_{name}" for a, b, name in source
                ),
                gene=query,
            )
            runs.append(perf_counter() - then)
            assert len(r.partners) == 1 and r.partners[0].score == expected
            assert r.partners[0].order == (
                "reverse" if case == "reverse" else "forward"
            )
    print(kind, seq, len(source), query, "median seconds", round(median(runs), 4))


def observed(result: Path, bed: Path, gene: str) -> None:
    runs = []
    for _ in range(3):
        then = perf_counter()
        with result.open(encoding="utf-8") as f, bed.open(encoding="utf-8") as g:
            r = sk.conservation(sk.iter_blocks(f), bed_a=sk.read_bed(g), gene=gene)
        runs.append(perf_counter() - then)
    print("observed", r, "median seconds", round(median(runs), 4))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--yeast", type=Path, required=True)
    parser.add_argument("--fly", type=Path, required=True)
    parser.add_argument("--result", type=Path, required=True)
    parser.add_argument("--bed", type=Path, required=True)
    parser.add_argument("--gene", required=True)
    args = parser.parse_args()
    control(args.yeast, "yeast")
    control(args.fly, "fly")
    observed(args.result, args.bed, args.gene)
