"""Reference scores and independent, unordered single-copy adjacency characters."""

import csv
from collections import defaultdict
from dataclasses import dataclass
from statistics import fmean
from typing import Iterable, TextIO

from .bed import BedIndex
from .groups import Orthogroups
from .model import Diagnostic, FormatError
from .multi import MultiResult, Panel, multispecies
from .tracks import _genes
from .tree import State, Tree, reconstruct

Pair = tuple[str, str]
Position = tuple[str, int]


@dataclass(frozen=True)
class Character:
    pair: Pair
    observed: dict[str, int | None]
    states: dict[str, State]


@dataclass(frozen=True)
class PhyloSummary:
    reference: str
    tips: int
    loci: int
    characters: int
    flank: int
    rate: float
    cutoff: float
    unit_edges: bool

    @property
    def warnings(self) -> tuple[Diagnostic, ...]:
        warnings = []
        if self.unit_edges:
            warnings.append(
                Diagnostic(
                    "W_UNIT_EDGES", "No lengths supplied. Distances count edges."
                )
            )
        if not self.characters:
            warnings.append(
                Diagnostic(
                    "W_NO_ADJACENCIES",
                    "No adjacency observed with at least two known tips.",
                )
            )
        return tuple(warnings)


@dataclass(frozen=True)
class PhyloResult:
    summary: PhyloSummary
    tree: Tree
    multi: MultiResult
    characters: list[Character]
    weighted: list[float | None]
    distances: dict[str, float]
    scores: dict[str, list[float]]


def positions(bed: BedIndex, groups: Orthogroups, species: str) -> dict[str, Position]:
    # Rank before filtering to avoid stitching across an unassigned gene.
    counts: dict[str, int] = defaultdict(int)
    unique = {}
    for gene, hits in groups.memberships.items():
        names = [h.group for h in hits if h.species == species]
        for name in names:
            counts[name] += 1
        if len(names) == 1 and len(bed.locations.get(gene, {})) == 1:
            unique[gene] = names[0]
    return {
        unique[g.gene]: (seq, i)
        for seq, track in _genes(bed).items()
        for i, g in enumerate(track)
        if g.gene in unique and counts[unique[g.gene]] == 1
    }


def adjacencies(track: dict[str, Position]) -> set[Pair]:
    by_pos = {pos: g for g, pos in track.items()}
    return {
        (min(g, h), max(g, h))
        for g, (s, i) in track.items()
        if (h := by_pos.get((s, i + 1))) is not None
    }


def observe(track: dict[str, Position], pair: Pair) -> int | None:
    a, b = (track.get(g) for g in pair)
    if not a or not b or a[0] != b[0]:
        return None
    return int(abs(a[1] - b[1]) == 1)


def infer(
    tree: Tree, tracks: dict[str, dict[str, Position]], rate: float
) -> list[Character]:
    candidates = set().union(*(adjacencies(track) for track in tracks.values()))
    records = []
    cache: dict[tuple[int | None, ...], dict[str, State]] = {}
    for pair in sorted(candidates):
        obs = {t: observe(tracks[t], pair) for t in tree.tips}
        pattern = tuple(obs.values())
        if sum(v is not None for v in pattern) < 2:
            continue
        if pattern not in cache:
            cache[pattern] = reconstruct(tree, obs, rate)
        records.append(Character(pair, obs, cache[pattern]))
    return records


def phylogeny(
    reference: str,
    bed_a: BedIndex,
    panels: Iterable[Panel],
    *,
    tree: Tree,
    groups: Orthogroups,
    flank: int = 10,
    rate: float = 0.1,
    cutoff: float = 0.8,
) -> PhyloResult:
    """Treat the outermost Newick node as root and keep score and adjacency evidence separate."""
    if not 0.5 < cutoff <= 1 or not 0 < rate < float("inf") or flank < 1:
        raise ValueError(
            "Use a finite positive rate, cutoff in (0.5,1] and positive flank."
        )
    if not set(tree.tips) <= set(groups.species):
        raise FormatError(
            Diagnostic("E_GROUPS", "Supply an OrthoFinder column for each tree tip.")
        )
    tracks = {reference: positions(bed_a, groups, reference)}

    def indexed() -> Iterable[Panel]:
        for p in panels:
            tracks[p.species] = positions(p.bed, groups, p.species)
            yield p

    multi = multispecies(reference, bed_a, indexed(), groups=groups, flank=flank)
    if set(tracks) != set(tree.tips):
        raise FormatError(
            Diagnostic(
                "E_TIPS", "Tree tips must match the reference and every target exactly."
            )
        )
    chars = infer(tree, tracks, rate)
    distances = {t: tree.distance(reference, t) for t in multi.summary.species}
    scores: dict[str, list[float]] = {s: [] for s in distances}
    weighted = []
    cache: dict[tuple[str, ...], dict[str, float]] = {}
    for r in multi.profiles:
        vs = {s: c.score for s, c in zip(distances, r.cells) if c.score is not None}
        for t, val in vs.items():
            scores[t].append(val)
        key = tuple(vs)
        if key not in cache:
            cache[key] = tree.weights(key)
        weighted.append(sum(cache[key][t] * v for t, v in vs.items()) if vs else None)
    summary = PhyloSummary(
        reference,
        len(tree.tips),
        len(weighted),
        len(chars),
        flank,
        rate,
        cutoff,
        tree.unit_edges,
    )
    return PhyloResult(summary, tree, multi, chars, weighted, distances, scores)


def resolved(c: Character, node: str, cutoff: float) -> str:
    s = c.states[node]
    if node in c.observed and c.observed[node] is None:
        return "unknown"
    if s.parsimony == "present" and s.presence >= cutoff:
        return "present"
    if s.parsimony == "absent" and s.presence <= 1 - cutoff:
        return "absent"
    return "uncertain"


def event(tree: Tree, c: Character, v: str, cutoff: float) -> str:
    if v == tree.root:
        return "root"
    known = {t for t, val in c.observed.items() if val is not None}
    inside = known.intersection(tree.descendants[v])
    if not inside or inside == known:
        return "unknown"
    s = c.states[v]
    if s.change == "gain" and s.gain >= cutoff:
        return "gain"
    if s.change == "loss" and s.loss >= cutoff:
        return "loss"
    if s.change == "stable" and 1 - s.gain - s.loss >= cutoff:
        return "stable"
    return "uncertain"


def neighborhoods(
    records: list[Character], node: str, cutoff: float
) -> list[tuple[str, tuple[str, ...]]]:
    """Only linear components can be ordered. Retain conflicts explicitly."""
    graph: dict[str, set[str]] = defaultdict(set)
    for c in records:
        if resolved(c, node, cutoff) == "present":
            a, b = c.pair
            graph[a].add(b)
            graph[b].add(a)
    seen = set()
    result = []
    for start in sorted(graph):
        if start in seen:
            continue
        component = set()
        todo = [start]
        while todo:
            v = todo.pop()
            if v in component:
                continue
            component.add(v)
            todo.extend(graph[v])
        seen.update(component)
        ends = sorted(g for g in component if len(graph[g]) == 1)
        if len(ends) != 2 or any(len(graph[g]) > 2 for g in component):
            result.append(("conflict", tuple(sorted(component))))
            continue
        path = [ends[0]]
        while path[-1] != ends[1]:
            path.append(next(iter(graph[path[-1]].difference(path[-2:]))))
        result.append(("path", tuple(path)))
    return result


def write_phylogeny(
    data: PhyloResult, out: TextIO, table: str = "genes"
) -> PhyloSummary:
    tree = data.tree
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    summary = data.summary
    if table == "genes":
        w.writerow(
            [
                "sequence",
                "gene",
                "group",
                "membership",
                "informative",
                "mean",
                "weighted_mean",
                *["score_" + s for s in data.distances],
            ]
        )
        for r, weighted in zip(data.multi.profiles, data.weighted):
            w.writerow(
                [
                    r.sequence,
                    r.gene,
                    r.group,
                    r.membership,
                    r.informative,
                    r.mean,
                    weighted,
                    *[c.score for c in r.cells],
                ]
            )
    elif table == "distance":
        w.writerow(["tip", "distance", "weight", "scored", "mean"])
        weights = tree.weights(tuple(data.distances))
        for t, d in data.distances.items():
            vs = data.scores[t]
            w.writerow([t, d, weights[t], len(vs), fmean(vs) if vs else None])
    elif table == "adjacencies":
        w.writerow(
            "group_a group_b node parent observed minimum_change posterior_present consensus branch_change posterior_gain posterior_loss event".split()
        )
        parents = {v: u for u, kids in tree.children.items() for v in kids}
        for c in data.characters:
            for node, state in c.states.items():
                w.writerow(
                    [
                        *c.pair,
                        node,
                        parents.get(node),
                        c.observed.get(node),
                        state.parsimony,
                        state.presence,
                        resolved(c, node, summary.cutoff),
                        state.change,
                        state.gain if node != tree.root else None,
                        state.loss if node != tree.root else None,
                        event(tree, c, node, summary.cutoff),
                    ]
                )
    elif table == "paths":
        w.writerow(["ancestor", "component", "status", "position", "group"])
        for node, kids in tree.children.items():
            if kids:
                for i, (status, path) in enumerate(
                    neighborhoods(data.characters, node, summary.cutoff), 1
                ):
                    for j, g in enumerate(path, 1):
                        w.writerow(
                            [node, i, status, j if status == "path" else None, g]
                        )
    elif table == "clades":
        w.writerow(
            [
                "sequence",
                "gene",
                "node",
                "inside_n",
                "outside_n",
                "inside_mean",
                "outside_mean",
                "difference",
            ]
        )
        for r in data.multi.profiles:
            vals = {
                s: c.score
                for s, c in zip(data.distances, r.cells)
                if c.score is not None
            }
            for node, leaves in tree.descendants.items():
                if summary.reference in leaves:
                    continue
                left = [x for t, x in vals.items() if t in leaves]
                right = [x for t, x in vals.items() if t not in leaves]
                if left and right:
                    w.writerow(
                        [
                            r.sequence,
                            r.gene,
                            node,
                            len(left),
                            len(right),
                            fmean(left),
                            fmean(right),
                            fmean(left) - fmean(right),
                        ]
                    )
    else:
        raise ValueError("Unknown phylogeny table.")
    return summary
