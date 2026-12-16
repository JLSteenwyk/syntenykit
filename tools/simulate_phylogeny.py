"""Genome rearrangements on a known tree. Run offline from the checkout."""

import argparse
from collections import Counter
from pathlib import Path
import json
from statistics import fmean
import random
from syntenykit.tree import parse_newick
from syntenykit.phylogeny import adjacencies, infer, resolved, event

NEWICK = "(((Aster:0.05,Birch:0.05)North:0.09,(Cedar:0.07,Elm:0.07)West:0.07)Crown:0.16,((Fir:0.09,Hazel:0.09)East:0.10,(Iris:0.13,Juniper:0.13)South:0.06)Base:0.11)Root;"
TREE = parse_newick(NEWICK)


def history(seed, n=80):
    rng = random.Random(seed)
    orders = {TREE.root: [f"G{i:03}" for i in range(1, n + 1)]}
    for u in reversed(TREE.children):
        for v in TREE.children[u]:
            row = orders[u].copy()
            for _ in range(round(TREE.lengths[v] * n * 0.5)):
                start = rng.randrange(n - 10)
                stop = start + rng.randrange(3, 11)
                piece = row[start:stop]
                if rng.random() < 0.65:
                    row[start:stop] = piece[::-1]
                else:
                    del row[start:stop]
                    i = rng.randrange(len(row) + 1)
                    row[i:i] = piece
            orders[v] = row
    return orders


def observation(orders, seed, mode):
    rng = random.Random(seed + 100000)
    observed = {}
    for t in TREE.tips:
        rank = part = 0
        track = {}
        for g in orders[t]:
            if mode == "missing" and rng.random() < 0.2:
                continue
            if mode == "fragments" and rng.random() < 0.12:
                part += 1
                rank = 0
            track[g] = (str(part), rank)
            rank += 1
        observed[t] = track
    return observed


def save(folder, seed):
    orders = history(seed)
    folder.mkdir(parents=True, exist_ok=False)

    def write(name, rows):
        (folder / name).write_text("\n".join(rows) + "\n", encoding="utf-8")

    write("species.nwk", [NEWICK])
    write("truth.json", [json.dumps(orders)])
    ref = TREE.tips[0]
    write(
        "groups.tsv",
        ["Orthogroup\t" + "\t".join(TREE.tips)]
        + [
            g + "\t" + "\t".join(t + "_" + g for t in TREE.tips)
            for g in orders[TREE.root]
        ],
    )
    manifest = ["reference\tbed_a\tspecies\tbed_b\tformat\tanchors"]
    for t in TREE.tips:
        write(
            t + ".bed",
            [
                f"chr1\t{i * 1000}\t{i * 1000 + 500}\t{t}_{g}"
                for i, g in enumerate(orders[t])
            ],
        )
        if t != ref:
            manifest.append(f"{ref}\t{ref}.bed\t{t}\t{t}.bed\tjcvi\t{t}.anchors")
            write(
                t + ".anchors",
                ["###"] + [f"{ref}_{g}\t{t}_{g}\t1" for g in orders[ref]],
            )
    write("comparisons.tsv", manifest)


def evaluate(repeats, mode, rate=0.5, cutoff=0.8):
    counts = {m: Counter() for m in ("parsimony", "model", "consensus")}
    changes = Counter()
    for seed in range(repeats):
        orders = history(seed)
        truth = {
            v: adjacencies({g: ("0", j) for j, g in enumerate(row)})
            for v, row in orders.items()
        }
        calls = {r.pair: r for r in infer(TREE, observation(orders, seed, mode), rate)}
        universe = set(calls).union(*truth.values())
        for pair in sorted(universe):
            record = calls.get(pair)
            for v, kids in TREE.children.items():
                if not kids:
                    continue
                pos = pair in truth[v]
                for method, c in counts.items():
                    if record is None:
                        c["unseen_pos" if pos else "unseen_neg"] += 1
                        continue
                    state = record.states[v]
                    call = (
                        state.parsimony
                        if method == "parsimony"
                        else (
                            "present"
                            if state.presence >= cutoff
                            else "absent"
                            if state.presence <= 1 - cutoff
                            else "uncertain"
                        )
                        if method == "model"
                        else resolved(record, v, cutoff)
                    )
                    key = (
                        ("tp" if pos else "fp")
                        if call == "present"
                        else ("fn" if pos else "tn")
                        if call == "absent"
                        else ("unknown_pos" if pos else "unknown_neg")
                    )
                    c[key] += 1
                for child in kids:
                    true = (
                        "stable"
                        if pos == (pair in truth[child])
                        else "loss"
                        if pos
                        else "gain"
                    )
                    called = event(TREE, record, child, cutoff) if record else "unseen"
                    if true != "stable":
                        changes["actual"] += 1
                    if called in ("gain", "loss"):
                        changes["called"] += 1
                        changes["correct"] += int(called == true)

    def ratio(x, y):
        return x / y if y else None

    metrics = {}
    for m, c in counts.items():
        metrics[m] = dict(
            counts=dict(c),
            sensitivity=ratio(c["tp"], c["tp"] + c["fn"]),
            specificity=ratio(c["tn"], c["tn"] + c["fp"]),
            coverage=ratio(
                sum(c[k] for k in ("tp", "fp", "tn", "fn")), sum(c.values())
            ),
            recovery=ratio(
                c["tp"], sum(c[k] for k in ("tp", "fn", "unknown_pos", "unseen_pos"))
            ),
        )
    return dict(
        mode=mode,
        repeats=repeats,
        rate=rate,
        cutoff=cutoff,
        metrics=metrics,
        events=dict(changes),
        precision=ratio(changes["correct"], changes["called"]),
        recall=ratio(changes["correct"], changes["actual"]),
    )


def dependence(repeats=5000):
    # Under shared Gaussian increments, compare the actual sampling variance
    # with the variance predicted if equal-length tip paths were independent.
    rng = random.Random(413)
    targets = TREE.tips[1:]
    weights = TREE.weights(targets)
    samples = []
    for _ in range(repeats):
        x = {TREE.root: 0.0}
        for u in reversed(TREE.children):
            for v in TREE.children[u]:
                x[v] = x[u] + rng.gauss(0, TREE.lengths[v] ** 0.5)
        samples.append(
            (fmean(x[t] for t in targets), sum(x[t] * weights[t] for t in targets))
        )
    return dict(
        repeats=repeats,
        naive=0.30 / len(targets),
        ordinary=fmean(a * a for a, b in samples),
        weighted=fmean(b * b for a, b in samples),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--example", type=Path)
    p.add_argument("--seed", type=int, default=2026)
    p.add_argument("--repeats", type=int, default=100)
    args = p.parse_args()
    if args.repeats < 1:
        p.error("Provide positive repeats.")
    if args.example:
        save(args.example, args.seed)
    for mode in ("complete", "missing", "fragments"):
        print(json.dumps(evaluate(args.repeats, mode)), flush=True)
    print(json.dumps(dependence()))
