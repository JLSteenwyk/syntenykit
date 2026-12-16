"""Candidate boundaries between locally ordered, unambiguous anchors."""

import csv
from collections import defaultdict
from dataclasses import dataclass
from typing import Iterable, TextIO

from .bed import BedIndex
from .model import Block, Validation
from .tracks import _genes


@dataclass(frozen=True)
class Link:
    gene: str
    rank: int
    start: int
    target: str
    partner: str
    other_rank: int
    other_start: int


@dataclass(frozen=True)
class Boundary:
    sequence: str
    kind: str
    before: str
    after: str
    left: tuple[Link, ...]
    right: tuple[Link, ...]


@dataclass(frozen=True)
class Scan(Validation):
    retained: int
    excluded: int
    candidates: int


@dataclass(frozen=True)
class Breakpoints:
    summary: Scan
    tracks: dict[str, list[Link]]
    events: list[Boundary]


def direction(group: list[Link], gap: int) -> str:
    """Require a single, densely supported monotone run."""
    sign = 0
    for a, b in zip(group, group[1:]):
        step = b.other_rank - a.other_rank
        if (
            a.target != b.target
            or b.rank - a.rank > gap
            or abs(step) > gap
            or sign * step < 0
            or not step
        ):
            return ""
        sign = step
    return "forward" if sign > 0 else "reverse"


def scan(seq: str, links: list[Link], k: int, gap: int) -> list[Boundary]:
    found: list[Boundary] = []
    last = -2
    strength = 0
    for i in range(k, len(links) - k + 1):
        left, right = links[i - k : i], links[i : i + k]
        before, after = direction(left, gap), direction(right, gap)
        if not (before and after):
            continue
        a, b = left[-1], right[0]
        jump = b.other_rank - a.other_rank
        if a.target != b.target:
            kind = "sequence"
        elif before != after:
            kind = "orientation"
        elif b.rank - a.rank > gap:
            kind = "support_gap"
        elif abs(jump) > gap or (jump > 0) != (before == "forward"):
            kind = "order_jump"
        else:
            continue
        event = Boundary(seq, kind, before, after, tuple(left), tuple(right))
        # A turning point can support two neighboring cuts. Retain the larger jump.
        if i == last + 1 and kind == "orientation" and found[-1].kind == kind:
            if abs(jump) <= strength:
                continue
            found.pop()
        found.append(event)
        last, strength = i, abs(jump)
    return found


def breakpoints(
    blocks: Iterable[Block],
    *,
    bed_a: BedIndex,
    bed_b: BedIndex | None = None,
    support: int = 4,
    gap: int = 10,
) -> Breakpoints:
    """Scan side A in BED order. Duplicated links count once."""
    if support < 3 or gap < 1:
        raise ValueError("Require support >= 3 and gap >= 1.")
    target = bed_b or bed_a
    ranks = {
        (seq, g.gene): i
        for seq, genes in _genes(target).items()
        for i, g in enumerate(genes)
    }
    pairs: dict[tuple[str, str], set[tuple[str, str]]] = defaultdict(set)
    reverse: dict[tuple[str, str], set[tuple[str, str]]] = defaultdict(set)
    count = rows = 0
    for block in blocks:
        count += 1
        for a in block.anchors:
            rows += 1
            x = bed_a.lookup(a.gene_a, block.header.sequence_a, a)
            y = target.lookup(a.gene_b, block.header.sequence_b, a)
            u, v = (x.sequence, a.gene_a), (y.sequence, a.gene_b)
            pairs[u].add(v)
            reverse[v].add(u)
    tracks = {}
    events = []
    for seq, genes in _genes(bed_a).items():
        track = []
        for i, g in enumerate(genes):
            hits = pairs.get((seq, g.gene))
            if not hits or len(hits) != 1:
                continue
            key = next(iter(hits))
            if len(reverse[key]) != 1:
                continue
            t, name = key
            track.append(
                Link(
                    g.gene,
                    i,
                    g.region.start,
                    t,
                    name,
                    ranks[key],
                    target.locations[name][t].start,
                )
            )
        if track:
            tracks[seq] = track
            events.extend(scan(seq, track, support, gap))
    kept = sum(map(len, tracks.values()))
    return Breakpoints(
        Scan(count, rows, kept, len(pairs) - kept, len(events)), tracks, events
    )


def write_boundaries(result: Breakpoints, out: TextIO) -> None:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(
        "candidate sequence kind left_gene left_start right_gene right_start left_target left_partner left_partner_start right_target right_partner right_partner_start left_order right_order support_per_side skipped_a delta_b".split()
    )
    for i, c in enumerate(result.events, 1):
        a, b = c.left[-1], c.right[0]
        w.writerow(
            [
                i,
                c.sequence,
                c.kind,
                a.gene,
                a.start,
                b.gene,
                b.start,
                a.target,
                a.partner,
                a.other_start,
                b.target,
                b.partner,
                b.other_start,
                c.before,
                c.after,
                len(c.left),
                b.rank - a.rank - 1,
                b.other_rank - a.other_rank if a.target == b.target else None,
            ]
        )
