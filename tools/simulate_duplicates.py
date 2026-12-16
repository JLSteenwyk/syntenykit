"""Seeded duplicate-copy controls. No sequence data or external tools required."""

import argparse
from collections import Counter
from dataclasses import dataclass
import json
from pathlib import Path
import random

from syntenykit import read_bed, iter_blocks
from syntenykit.duplicates import duplicates
from syntenykit.multi import Panel

SCENARIOS = (
    "single",
    "whole_genome",
    "segmental",
    "tandem",
    "dispersed",
    "loss",
    "reversal",
    "fragmented",
    "missing",
    "annotation_error",
    "symmetric",
    "asymmetric",
)
N = 61


@dataclass(frozen=True)
class Fixture:
    reference: list[str]
    target: list[str]
    links: list[str]
    truth: set[str]
    center: str

    def run(self):
        panel = Panel(
            "Target", read_bed(self.target), iter_blocks(self.links, format="jcvi")
        )
        return duplicates("Reference", read_bed(self.reference), [panel], flank=10)

    def save(self, folder: Path):
        folder.mkdir(parents=True, exist_ok=False)
        for name, lines in [
            ("ref.bed", self.reference),
            ("target.bed", self.target),
            ("links.anchors", self.links),
            (
                "manifest.tsv",
                [
                    "reference\tbed_a\tspecies\tbed_b\tformat\tanchors",
                    "Reference\tref.bed\tTarget\ttarget.bed\tjcvi\tlinks.anchors",
                ],
            ),
        ]:
            (folder / name).write_text("\n".join(lines) + "\n", encoding="utf-8")
        (folder / "truth.json").write_text(
            json.dumps(
                dict(center=self.center, duplicated=sorted(self.truth)), indent=2
            )
            + "\n",
            encoding="utf-8",
        )


def simulate(scenario: str, rng: random.Random) -> Fixture:
    """Track true duplicated reference IDs separately from observable evidence."""
    if scenario not in SCENARIOS:
        raise ValueError(scenario)
    center = rng.randrange(18, 43)
    original = list(range(N))
    second = list(range(center - 10, center + 11))
    if scenario in ("single", "annotation_error"):
        second = []
    if scenario in ("whole_genome", "missing", "fragmented", "reversal", "loss"):
        second = original.copy()
    if scenario in ("tandem", "dispersed"):
        second = [center]
    if scenario == "loss":
        second = [i for i in second if rng.random() > 0.35]
    truth = {f"r{i}" for i in second}
    if scenario == "missing":
        second = [i for i in second if rng.random() > 0.35]
    if scenario == "reversal":
        second.reverse()
    ref = [f"R {100 * i} {100 * i + 50} r{i}" for i in original]
    tracks = {"X": [("x", i) for i in original], "Y": [("y", i) for i in second]}
    if scenario == "tandem":
        tracks["X"].insert(center + 1, tracks["Y"].pop())
    if scenario == "dispersed":
        tracks["Y"] = (
            [("z", i) for i in range(10)]
            + tracks["Y"]
            + [("z", i) for i in range(10, 20)]
        )
    if scenario == "fragmented":
        cut = center + rng.randrange(-4, 5)
        tracks["Y"], tracks["Z"] = tracks["Y"][:cut], tracks["Y"][cut:]
    if scenario == "annotation_error":
        tracks["Y"] = [("y", center)]
    bed = []
    links = ["###"]
    for seq, genes in tracks.items():
        for rank, (tag, i) in enumerate(genes):
            bed.append(f"{seq} {100 * rank} {100 * rank + 50} {tag}{i}")
            if tag == "z":
                continue
            if (
                scenario in ("symmetric", "asymmetric")
                and i != center
                and abs(i - center) <= 10
            ):
                rate = 0.5 if scenario == "symmetric" else 0.9 if tag == "x" else 0.1
                if rng.random() >= rate:
                    continue
            links.append(f"r{i} {tag}{i} 1")
    return Fixture(ref, bed, links, truth, f"r{center}")


def benchmark(repeats=100, seed=2026, folder=None):
    for scenario in SCENARIOS:
        rng = random.Random(f"{seed}.{scenario}")
        totals = Counter()
        for j in range(repeats):
            example = simulate(scenario, rng)
            if folder is not None and not j:
                example.save(folder / scenario)
            run = example.run()
            found = {r.gene for r in run.families}
            truth = example.truth
            totals.update(
                tp=len(found & truth),
                fp=len(found - truth),
                fn=len(truth - found),
                tn=N - len(found | truth),
            )
            for f in run.families:
                if f.gene != example.center:
                    continue
                totals["center_found"] += 1
                totals[f.layout] += 1
                totals[f.test_status] += 1
                if f.p is not None and f.p <= 0.05:
                    totals["reject"] += 1
                if f.q is not None and f.q <= 0.05:
                    totals["adjusted"] += 1
                if f.gap and f.copies[0].score.score > f.copies[1].score.score:
                    totals["first_higher"] += 1
                if f.copies[1].score.order == "reverse":
                    totals["reversed"] += 1

        def rate(x, y):
            return totals[x] / y if y else None

        yield dict(
            scenario=scenario,
            repeats=repeats,
            seed=seed,
            counts=dict(totals),
            sensitivity=rate("tp", totals["tp"] + totals["fn"]),
            false_positive_rate=rate("fp", totals["fp"] + totals["tn"]),
            rejection_rate=rate("reject", totals["tested"]),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--repeats", type=int, default=100)
    parser.add_argument("--examples", type=Path)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("Supply at least one replicate.")
    for row in benchmark(args.repeats, args.seed, args.examples):
        print(json.dumps(row), flush=True)
