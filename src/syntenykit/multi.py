"""Reference-centred gene-order evidence and chromosome-stratified randomization."""

import csv
import random
from collections import defaultdict
from dataclasses import dataclass, replace
from statistics import fmean
from typing import Iterable, TextIO

from .bed import BedIndex
from .conservation import _chain
from .groups import Orthogroups
from .model import Block, Diagnostic, FormatError
from .tracks import _genes

Key = tuple[str, str]


@dataclass(frozen=True)
class Panel:
    species: str
    bed: BedIndex
    blocks: Iterable[Block]


@dataclass(frozen=True)
class Cell:
    status: str
    partners: int
    partner: str | None = None
    sequence: str | None = None
    score: float | None = None
    order: str | None = None


@dataclass(frozen=True)
class Profile:
    sequence: str
    gene: str
    group: str | None
    membership: str
    cells: tuple[Cell, ...]
    mean: float | None
    informative: int
    supported: int
    low_in: tuple[str, ...]
    null_mean: float | None = None
    effect: float | None = None
    p: float | None = None
    q: float | None = None


@dataclass(frozen=True)
class MultiSummary:
    reference: str
    species: tuple[str, ...]
    loci: int
    informative_loci: int
    tested: int
    flank: int
    threshold: float
    permutations: int
    seed: int
    stratum_size: int

    @property
    def warnings(self) -> tuple[Diagnostic, ...]:
        if not self.informative_loci:
            return (Diagnostic("W_NO_EVIDENCE", "No informative comparisons."),)
        if self.permutations and not self.tested:
            return (
                Diagnostic("W_NO_TESTS", "No loci with two informative comparisons."),
            )
        return ()


@dataclass(frozen=True)
class MultiResult:
    summary: MultiSummary
    profiles: list[Profile]
    distribution: list[float]


def _ranks(bed: BedIndex) -> dict[Key, tuple[int, int]]:
    return {
        (seq, g.gene): (i, len(track))
        for seq, track in _genes(bed).items()
        for i, g in enumerate(track)
    }


class _Index:
    """Each permutation moves the entire set of incident edges with a target."""

    def __init__(
        self,
        ref: BedIndex,
        ranks: dict[Key, tuple[int, int]],
        panel: Panel,
        k: int,
        size: int = 0,
    ):
        other = _ranks(panel.bed)
        pairs: dict[Key, dict[Key, None]] = defaultdict(dict)
        degree: dict[Key, int] = defaultdict(int)
        for block in panel.blocks:
            for a in block.anchors:
                x = ref.lookup(a.gene_a, block.header.sequence_a, a)
                y = panel.bed.lookup(a.gene_b, block.header.sequence_b, a)
                u, v = (x.sequence, a.gene_a), (y.sequence, a.gene_b)
                if v not in pairs[u]:
                    pairs[u][v] = None
                    degree[v] += 1
        buckets: dict[tuple[str, int, int], list[int]] = defaultdict(list)
        indices = {}
        self.positions: list[int] = []
        for v, (i, _) in other.items():
            if v in degree:
                indices[v] = len(self.positions)
                buckets[v[0], degree[v], i // size if size else 0].append(
                    len(self.positions)
                )
                self.positions.append(i)
        self.strata = [ids for ids in buckets.values() if len(ids) > 1]
        by_rank = {(u[0], i): u for u, (i, _) in ranks.items()}
        self.cells = []
        self.windows: dict[int, tuple[int, int, int, list[tuple[int, int]]]] = {}
        self.k = k
        for j, (u, (i, n)) in enumerate(ranks.items()):
            hits = pairs.get(u, {})
            if not hits:
                self.cells.append(Cell("missing", 0))
                continue
            v = next(iter(hits))
            if len(hits) != 1 or degree[v] != 1:
                self.cells.append(Cell("ambiguous", len(hits)))
                continue
            pos, m = other[v]
            lo, hi = max(0, i - k), min(n, i + k + 1)
            if n == 1 or m == 1:
                self.cells.append(Cell("undefined", 1, v[1], v[0]))
                continue
            edges = [
                (ii - i, indices[w])
                for ii in range(lo, hi)
                if ii != i
                for w in pairs.get(by_rank[u[0], ii], {})
                if w[0] == v[0]
            ]
            self.windows[j] = (indices[v], hi - lo - 1, m, edges)
            score, order = self.measure(j, self.positions)
            self.cells.append(Cell("scored", 1, v[1], v[0], score, order))

    def shuffled(self, rng: random.Random) -> list[int]:
        moved = self.positions.copy()
        for ids in self.strata:
            values = [self.positions[i] for i in ids]
            rng.shuffle(values)
            for i, v in zip(ids, values):
                moved[i] = v
        return moved

    def measure(self, j: int, pos: list[int]) -> tuple[float, str]:
        idx, n, m, edges = self.windows[j]
        mid = pos[idx]
        k = self.k
        offsets = {(dx, pos[t] - mid) for dx, t in edges if abs(pos[t] - mid) <= k}
        if not offsets:
            return 0.0, "unsupported"
        f, r = _chain(offsets, 1), _chain(offsets, -1)
        count = min(mid, k) + min(m - 1 - mid, k)
        return 2 * max(f, r) / (
            n + count
        ), "tie" if f == r else "forward" if f > r else "reverse"


def _bh(values: dict[int, float]) -> dict[int, float]:
    ordered = sorted(values, key=values.__getitem__)
    out = {}
    q = 1.0
    for rank in range(len(ordered), 0, -1):
        i = ordered[rank - 1]
        q = min(q, values[i] * len(ordered) / rank)
        out[i] = q
    return out


def multispecies(
    reference: str,
    bed_a: BedIndex,
    panels: Iterable[Panel],
    *,
    groups: Orthogroups | None = None,
    flank: int = 10,
    threshold: float = 0.5,
    permutations: int = 0,
    seed: int = 0,
    stratum_size: int = 0,
) -> MultiResult:
    """Score all reference loci. Test mean conservation across at least two targets."""
    if stratum_size < 0 or stratum_size == 1:
        raise ValueError("Stratum size must be zero or at least two.")
    if flank < 1 or not 0 < threshold <= 1 or permutations < 0:
        raise ValueError(
            "Require flank >= 1, threshold in (0,1] and permutations >= 0."
        )
    if groups and groups.species and reference not in groups.species:
        raise FormatError(
            Diagnostic("E_GROUPS", "Reference column missing in memberships.")
        )
    ranks = _ranks(bed_a)
    indices = {}
    for panel in panels:
        if (
            not reference
            or not panel.species
            or panel.species in indices
            or panel.species == reference
        ):
            raise FormatError(Diagnostic("E_PANEL", "Expected distinct species names."))
        try:
            indices[panel.species] = _Index(bed_a, ranks, panel, flank, stratum_size)
        except FormatError as exc:
            d = exc.diagnostic
            raise FormatError(
                Diagnostic(d.code, f"{panel.species} — {d.message}", d.line, d.block_id)
            ) from None
    if len(indices) < 2:
        raise FormatError(Diagnostic("E_PANEL", "Supply at least two target species."))
    profiles = []
    species = tuple(indices)
    observed = {}
    for j, (seq, gene) in enumerate(ranks):
        cells = tuple(idx.cells[j] for idx in indices.values())
        vals = [c.score for c in cells if c.score is not None]
        supported = sum(v >= threshold for v in vals)
        low = tuple(
            t
            for t, c in zip(species, cells)
            if supported >= 2 and c.score is not None and c.score <= threshold / 2
        )
        hits = (
            [
                h.group
                for h in groups.memberships.get(gene, ())
                if h.species in (None, reference)
            ]
            if groups
            else []
        )
        ambiguous = len(hits) > 1 or (len(bed_a.locations[gene]) > 1 and bool(hits))
        group = hits[0] if hits and not ambiguous else None
        state = "ambiguous" if ambiguous else "assigned" if group else "unmapped"
        value = fmean(vals) if vals else None
        if len(vals) >= 2 and permutations:
            observed[j] = sum(vals)
        profiles.append(
            Profile(seq, gene, group, state, cells, value, len(vals), supported, low)
        )
    distribution = []
    if observed:
        rng = random.Random(seed)
        distribution.append(
            fmean(v / profiles[i].informative for i, v in observed.items())
        )
        totals = dict.fromkeys(observed, 0.0)
        extreme = dict.fromkeys(observed, 0)
        work = [
            (index, [j for j in observed if j in index.windows])
            for index in indices.values()
        ]
        for _ in range(permutations):
            scores = dict.fromkeys(observed, 0.0)
            for index, ids in work:
                moved = index.shuffled(rng)
                for j in ids:
                    scores[j] += index.measure(j, moved)[0]
            total = 0.0
            for j, v in scores.items():
                totals[j] += v
                extreme[j] += int(v >= observed[j] - 1e-12)
                total += v / profiles[j].informative
            distribution.append(total / len(scores))
        p = {j: (count + 1) / (permutations + 1) for j, count in extreme.items()}
        q = _bh(p)
        for j, v in observed.items():
            profile = profiles[j]
            null = totals[j] / permutations / profile.informative
            profiles[j] = replace(
                profile,
                null_mean=null,
                effect=v / profile.informative - null,
                p=p[j],
                q=q[j],
            )
    summary = MultiSummary(
        reference,
        species,
        len(ranks),
        sum(r.informative > 0 for r in profiles),
        len(observed),
        flank,
        threshold,
        permutations,
        seed,
        stratum_size,
    )
    return MultiResult(summary, profiles, distribution)


def write_multispecies(
    result: MultiResult, out: TextIO, table: str = "genes"
) -> MultiSummary:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    species = result.summary.species
    if table == "genes":
        w.writerow(
            "sequence gene group membership informative supported fraction mean low_in null_mean effect p q".split()
            + ["score_" + t for t in species]
        )
        for r in result.profiles:
            w.writerow(
                [
                    r.sequence,
                    r.gene,
                    r.group,
                    r.membership,
                    r.informative,
                    r.supported,
                    r.supported / r.informative if r.informative else None,
                    r.mean,
                    "|".join(r.low_in),
                    r.null_mean,
                    r.effect,
                    r.p,
                    r.q,
                    *[c.score for c in r.cells],
                ]
            )
    elif table == "evidence":
        w.writerow(
            "sequence gene species status partners partner partner_sequence order score".split()
        )
        for r in result.profiles:
            for t, c in zip(species, r.cells):
                w.writerow(
                    [
                        r.sequence,
                        r.gene,
                        t,
                        c.status,
                        c.partners,
                        c.partner,
                        c.sequence,
                        c.order,
                        c.score,
                    ]
                )
    elif table == "groups":
        groups: dict[str, list[Profile]] = defaultdict(list)
        for r in result.profiles:
            if r.group:
                groups[r.group].append(r)
        w.writerow(
            [
                "group",
                "loci",
                "informative",
                "supported",
                "fraction",
                "mean",
                *["score_" + t for t in species],
            ]
        )
        for group, rows in groups.items():
            scores = []
            for i in range(len(species)):
                vs = [r.cells[i].score for r in rows if r.cells[i].score is not None]
                scores.append(fmean(v for v in vs if v is not None) if vs else None)
            values = [v for v in scores if v is not None]
            count = sum(v >= result.summary.threshold for v in values)
            w.writerow(
                [
                    group,
                    len(rows),
                    len(values),
                    count,
                    count / len(values) if values else None,
                    fmean(values) if values else None,
                    *scores,
                ]
            )
    elif table == "null":
        w.writerow(["replicate", "type", "mean"])
        for i, x in enumerate(result.distribution):
            w.writerow([i, "permuted" if i else "observed", x])
    else:
        raise ValueError("Unknown multispecies table.")
    return result.summary
