"""Seeded genome-level null controls for multispecies permutation scores."""

import random
import json
from statistics import mean, stdev
from math import sqrt
from syntenykit import read_bed, iter_blocks
from syntenykit.multi import Panel, multispecies


def simulate(repeats=100, n=80, permutations=99, stratum_size=0):
    if stratum_size and (stratum_size < 2 or 40 % stratum_size):
        raise ValueError("Select a stratum size dividing 40 for these controls.")
    span = stratum_size or 40
    rng = random.Random(90210)
    bed = read_bed(f"c{i // 40} {i} {i + 1} g{i}" for i in range(n))
    rates = []
    any_q = 0
    for rep in range(repeats):
        panels = []
        for name in ("a", "b", "c"):
            pairs = ["###"]
            for j in range(0, n, span):
                ids = list(range(j, min(n, j + span)))
                for a, b in zip(ids, rng.sample(ids, len(ids))):
                    pairs.append(f"g{a} g{b} 1")
            panels.append(Panel(name, bed, iter_blocks(pairs, format="jcvi")))
        scores = multispecies(
            "ref",
            bed,
            panels,
            flank=5,
            permutations=permutations,
            seed=rep,
            stratum_size=stratum_size,
        ).profiles
        rates.append(mean(s.p <= 0.05 for s in scores))
        any_q += int(any(s.q <= 0.05 for s in scores))
    return dict(
        replicates=repeats,
        genes=n,
        stratum_size=stratum_size,
        permutations=permutations,
        raw_rate=mean(rates),
        replicate_se=stdev(rates) / sqrt(repeats),
        any_adjusted=any_q,
    )


if __name__ == "__main__":
    print(json.dumps(simulate()))
