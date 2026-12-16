"""Offline, cross-species evaluation. See docs/validation.md for inputs and scope."""

import argparse
import csv
import gzip
import hashlib
import json
import random
import re
import sys
from bisect import bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import mean, median

import syntenykit as sk


@dataclass(frozen=True, order=True)
class Gene:
    chrom: str
    start: int
    end: int
    name: str
    strand: str

    @property
    def midpoint(self):
        return (self.start + self.end) // 2


def fungal(path):
    opener = gzip.open if path.suffix == ".gz" else open
    genes = []
    with opener(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            f = line.rstrip().split("\t")
            if len(f) != 9 or f[0] not in ("I", "II", "III") or f[2] != "gene":
                continue
            attrs = dict(s.split("=", 1) for s in f[8].split(";") if "=" in s)
            if attrs.get("so_term_name") == "protein_coding_gene":
                genes.append(Gene(f[0], int(f[3]) - 1, int(f[4]), attrs["ID"], f[6]))
    return sorted(genes)


def mammal(path):
    spans = {}
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            f = line.rstrip().split("\t")
            if not re.fullmatch(r"chr(?:[0-9]+|X|Y)", f[2]) or not f[1].startswith(
                ("NM_", "XM_")
            ):
                continue
            key = (f[2], f[12])
            gene = Gene(f[2], int(f[4]), int(f[5]), f[12], f[3])
            prev = spans.get(key, gene)
            spans[key] = Gene(
                gene.chrom,
                min(prev.start, gene.start),
                max(prev.end, gene.end),
                gene.name,
                gene.strand if prev.strand == gene.strand else ".",
            )
    return sorted(spans.values())


def pairs(path, yeast):
    groups = defaultdict(lambda: [[], []])
    with path.open(encoding="utf-8") as stream:
        if not yeast:
            next(stream)
        for line in stream:
            f = line.rstrip("\n").split("\t")
            if yeast:
                if f[1] == "NONE":
                    continue
                groups[f[0]][0] = [f[0]]
                groups[f[0]][1].extend(f[1].split("|"))
            else:
                groups[f[0]][{"9606": 0, "10090": 1}[f[2]]].append(f[3])
    freq = [Counter(s for g in groups.values() for s in g[i]) for i in range(2)]
    return [
        (x[0], y[0])
        for x, y in groups.values()
        if len(x) == len(y) == 1 and freq[0][x[0]] == freq[1][y[0]] == 1
    ]


def top_fills(path):
    """Only outermost fills, never nested alignments."""
    fills = defaultdict(list)
    with gzip.open(path, "rb") as stream:
        for line in stream:
            if line.startswith(b"net "):
                chrom = line.split()[1].decode()
            elif line.startswith(b" fill "):
                _, left, size, q, sign, right, length, *_ = line.decode().split()
                fills[chrom].append(
                    (
                        int(left),
                        int(left) + int(size),
                        q,
                        sign,
                        int(right),
                        int(right) + int(length),
                    )
                )
    return fills


def reference(x, y, fills):
    if fills is None:
        if "." in (x.strand, y.strand):
            return None, None, None
        return ("forward" if x.strand == y.strand else "reverse"), None, None
    rows = fills[x.chrom]
    i = bisect_right(rows, x.midpoint, key=lambda row: row[0]) - 1
    if i < 0:
        return None, None, None
    start, end, q, sign, a, b = rows[i]
    if x.midpoint >= end or q != y.chrom or not a <= y.midpoint < b:
        return None, None, None
    return (
        ("forward" if sign == "+" else "reverse"),
        min(x.midpoint - start, end - x.midpoint),
        (x.chrom, start),
    )


def index(genes):
    counts = Counter(g.name for g in genes)
    return {g.name: i for i, g in enumerate(genes) if counts[g.name] == 1}


def window(genes, i, k):
    return [
        j
        for j in range(max(0, i - k), min(i + k + 1, len(genes)))
        if genes[j].chrom == genes[i].chrom
    ]


def oracle(offsets, sign):
    """Independent quadratic DP with the focal pair forced into the chain."""
    points = sorted((x, sign * y) for x, y in offsets if x * y * sign > 0)
    lengths = []
    for i, (x, y) in enumerate(points):
        lengths.append(
            1
            + max(
                (lengths[j] for j, (a, b) in enumerate(points[:i]) if a < x and b < y),
                default=0,
            )
        )
    return max(lengths, default=0)


def evaluate(a, b, links, k, verify):
    # Include every annotated neighbor, even without a one-to-one link.
    def bed(genes, ids, prefix):
        return sk.read_bed(
            f"{genes[i].chrom} {genes[i].start} {genes[i].end} {prefix}{i:09d}"
            for i in ids
        )

    for i, j in links.items():
        left, right = window(a, i, k), window(b, j, k)
        included = [(x, links[x]) for x in left if links.get(x) in right]
        offsets = [(x - i, y - j) for x, y in included]
        f, r = oracle(offsets, 1), oracle(offsets, -1)
        denom = len(left) + len(right) - 2
        score = 2 * max(f, r) / denom if min(len(left), len(right)) > 1 else None
        order = (
            "unsupported"
            if not max(f, r)
            else "tie"
            if f == r
            else "forward"
            if f > r
            else "reverse"
        )
        if verify:
            rows = ["###"] + [f"A{x:09d} B{y:09d} 1" for x, y in included]
            result = sk.conservation(
                sk.iter_blocks(rows, format="jcvi"),
                gene=f"A{i:09d}",
                flank=k,
                bed_a=bed(a, left, "A"),
                bed_b=bed(b, right, "B"),
            )
            (p,) = result.partners
            if (p.forward, p.reverse, p.score, p.order) != (f, r, score, order):
                raise AssertionError((a[i], b[j], p, f, r, score))
        yield i, score, order


def shuffle(a, b, links, seed):
    rng = random.Random(seed)
    bins = defaultdict(list)
    for i, j in links.items():
        bins[a[i].chrom, b[j].chrom].append(i)
    out = {}
    for ids in bins.values():
        targets = [links[i] for i in ids]
        rng.shuffle(targets)
        out.update(zip(ids, targets))
    return out


def summarize(a, b, links, fills, k, repeats):
    actual = list(evaluate(a, b, links, k, True))
    scores = [s for _, s, _ in actual if s is not None]
    ref = Counter()
    distances = defaultdict(list)
    strata = defaultdict(lambda: defaultdict(list))
    for i, s, order in actual:
        expected, d, region = reference(a[i], b[links[i]], fills)
        if expected is None:
            continue
        ref["eligible"] += 1
        if order in ("forward", "reverse"):
            ref[expected + "_called"] += 1
            ref[expected + "_correct"] += int(order == expected)
        if d is not None and s is not None:
            label = "edge" if d < 250000 else "interior"
            distances[label].append(s)
            strata[region][label].append(s)
    differences = [
        mean(v["interior"]) - mean(v["edge"]) for v in strata.values() if len(v) == 2
    ]
    null = []
    for seed in range(repeats):
        shuffled = shuffle(a, b, links, seed)
        null.append(
            mean(s for _, s, _ in evaluate(a, b, shuffled, k, False) if s is not None)
        )
    return dict(
        flank=k,
        n=len(scores),
        median=median(scores),
        mean=mean(scores),
        shuffled_mean=mean(null),
        shuffled_max=max(null),
        orders=dict(Counter(o for _, _, o in actual)),
        direction=dict(ref),
        paired_regions=dict(
            n=len(differences),
            positive=sum(x > 0 for x in differences),
            median=median(differences) if differences else None,
        ),
        by_distance={key: dict(n=len(v), mean=mean(v)) for key, v in distances.items()},
    )


def inputs(root):
    with (
        Path(__file__)
        .with_name("validation_inputs.tsv")
        .open(encoding="utf-8") as handle
    ):
        for row in csv.DictReader(handle, delimiter="\t"):
            digest = hashlib.sha256()
            with (root / row["name"]).open("rb") as stream:
                while chunk := stream.read(1024**2):
                    digest.update(chunk)
            if digest.hexdigest() != row["sha256"]:
                print(
                    f"Different input {row['name']} SHA256 {digest.hexdigest()}",
                    file=sys.stderr,
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--repeats", type=int, default=20)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("Provide at least one shuffle.")
    root = args.directory
    inputs(root)
    for yeast in (True, False):
        if yeast:
            a, b = fungal(root / "pm"), fungal(root / "ja.gz")
            fills = None
        else:
            a, b = mammal(root / "hg38.gz"), mammal(root / "mm39.gz")
            fills = top_fills(root / "net.gz")
        ids = pairs(root / ("jp" if yeast else "mgi"), yeast)
        ix, iy = index(a), index(b)
        links = {ix[x]: iy[y] for x, y in ids if x in ix and y in iy}
        print(
            json.dumps(
                dict(
                    dataset="yeast" if yeast else "mammal",
                    genes=[len(a), len(b)],
                    unique_pairs=len(ids),
                    mapped=len(links),
                )
            ),
            flush=True,
        )
        for k in (5, 10, 20):
            print(
                json.dumps(summarize(a, b, links, fills, k, args.repeats)), flush=True
            )


if __name__ == "__main__":
    main()
