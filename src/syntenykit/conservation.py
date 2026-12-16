"""Order-preserving matches through an anchored focal pair."""

import csv
from bisect import bisect_left
from collections import Counter, defaultdict
from dataclasses import dataclass
from typing import Iterable, Iterator, Literal, TextIO

from .bed import BedIndex
from .groups import Orthogroups
from .model import Block, Validation
from .tracks import _genes, _pairs, _windows


@dataclass(frozen=True)
class PartnerScore:
    partner: str
    sequence: str
    focal_flanks: int
    partner_flanks: int
    distinct_links: int
    forward: int
    reverse: int
    order: Literal["forward", "reverse", "tie", "unsupported"]
    score: float | None
    multi_partner_loci: int
    membership: dict[str, int] | None


@dataclass(frozen=True)
class Conservation(Validation):
    gene: str
    sequence: str | None
    flank: int
    partners: tuple[PartnerScore, ...]


def _chain(pairs: set[tuple[int, int]], sign: int) -> int:
    """Longest strict chain through (0,0), excluding that point.

    Sort tied x values by descending transformed y so the increasing
    subsequence cannot reuse an x. bisect_left enforces distinct y.
    """
    ordered = sorted((x, -sign * y) for x, y in pairs if x * y * sign > 0)
    tails: list[int] = []
    for _, neg_y in ordered:
        y = -neg_y
        i = bisect_left(tails, y)
        if i == len(tails):
            tails.append(y)
        else:
            tails[i] = y
    return len(tails)


def conservation(
    blocks: Iterable[Block],
    *,
    gene: str,
    bed_a: BedIndex,
    bed_b: BedIndex | None = None,
    flank: int = 10,
    groups: Orthogroups | None = None,
) -> Conservation:
    """Score distinct links among the same BED windows used by neighborhood()."""
    data = _windows(
        blocks, gene=gene, bed_a=bed_a, bed_b=bed_b, flank=flank, groups=groups
    )
    if data is None:
        return Conservation(0, 0, gene, None, flank, ())
    focal, left, panels, used = data
    results = []
    for partner, right, joins in panels:
        links = {
            (left[u], right[v]) for u, v, _ in joins if u != focal and v != partner
        }
        statuses = Counter(p.key for _, _, p in joins) if groups is not None else None
        results.append(
            _score(
                partner.gene,
                partner.region.sequence,
                len(left) - 1,
                len(right) - 1,
                links,
                statuses,
            )
        )
    return Conservation(
        len({block for block, _ in used}),
        len(used),
        gene,
        focal.region.sequence,
        flank,
        tuple(results),
    )


def _score(
    partner: str,
    sequence: str,
    n: int,
    m: int,
    links: set[tuple[int, int]],
    statuses: Counter[str] | None,
) -> PartnerScore:
    forward, reverse = _chain(links, 1), _chain(links, -1)
    best = max(forward, reverse)
    order: Literal["forward", "reverse", "tie", "unsupported"]
    if not best:
        order = "unsupported"
    elif forward == reverse:
        order = "tie"
    elif forward > reverse:
        order = "forward"
    else:
        order = "reverse"
    degree = Counter((side, rank) for link in links for side, rank in enumerate(link))
    membership = (
        {k: statuses[k] for k in ("shared", "disjoint", "ambiguous", "unmapped")}
        if statuses is not None
        else None
    )
    return PartnerScore(
        partner,
        sequence,
        n,
        m,
        len(links),
        forward,
        reverse,
        order,
        2 * best / (n + m) if n and m else None,
        sum(v > 1 for v in degree.values()),
        membership,
    )


@dataclass(frozen=True)
class GenomeScore:
    """A directed, coordinate-resolved comparison. A shared BED uses side AB."""

    side: str
    gene: str
    sequence: str
    partner_side: str
    result: PartnerScore


@dataclass(frozen=True)
class GenomeSummary(Validation):
    flank: int
    loci: int
    comparisons: int
    scored: int


# A rank is local to one BED namespace and sequence.
_Key = tuple[str, str, int]


class _GenomeIndex:
    def __init__(
        self,
        blocks: Iterable[Block],
        bed_a: BedIndex,
        bed_b: BedIndex | None,
        groups: Orthogroups | None,
    ):
        shared = bed_b is None or bed_b is bed_a
        a, b = ("AB", "AB") if shared else ("A", "B")
        beds = {a: bed_a, b: bed_b or bed_a}
        self.names = {}
        self.lengths = {}
        keys = {}
        for side, bed in beds.items():
            for seq, genes in _genes(bed).items():
                self.lengths[side, seq] = len(genes)
                for rank, locus in enumerate(genes):
                    key = (side, seq, rank)
                    self.names[key] = locus.gene
                    keys[side, locus] = key

        self.partners: dict[_Key, dict[_Key, None]] = defaultdict(dict)
        self.edges: dict[_Key, list[int]] = defaultdict(list)
        self.rows: list[tuple[_Key, _Key, str]] = []
        self.groups = groups is not None
        ids = set()
        for u, v, p in _pairs(blocks, bed_a, beds[b], groups):
            left, right = keys[a, u], keys[b, v]
            ids.add(p.anchor.block_id)
            self.partners[left][right] = None
            self.partners[right][left] = None
            self.edges[left].append(len(self.rows))
            if left != right:
                self.edges[right].append(len(self.rows))
            self.rows.append((left, right, p.key))
        self.blocks = len(ids)

    def window(self, center: _Key, flank: int) -> dict[_Key, int]:
        side, seq, i = center
        stop = min(self.lengths[side, seq], i + flank + 1)
        return {(side, seq, j): j - i for j in range(max(0, i - flank), stop)}

    def scores(self, flank: int) -> Iterator[GenomeScore]:
        for focal, partners in self.partners.items():
            left = self.window(focal, flank)
            nearby = {idx for key in left for idx in self.edges.get(key, ())}
            for partner in partners:
                right = self.window(partner, flank)
                links = set()
                counts: Counter[str] | None = Counter() if self.groups else None
                for idx in nearby:
                    x, y, status = self.rows[idx]
                    # Match the single-query priority for overlapping windows.
                    if x in left and y in right:
                        i, j = left[x], right[y]
                    elif y in left and x in right:
                        i, j = left[y], right[x]
                    else:
                        continue
                    if i and j:
                        links.add((i, j))
                    if counts is not None:
                        counts[status] += 1
                score = _score(
                    self.names[partner],
                    partner[1],
                    len(left) - 1,
                    len(right) - 1,
                    links,
                    counts,
                )
                yield GenomeScore(
                    focal[0], self.names[focal], focal[1], partner[0], score
                )


def iter_conservation(
    blocks: Iterable[Block],
    *,
    bed_a: BedIndex,
    bed_b: BedIndex | None = None,
    flank: int = 10,
    groups: Orthogroups | None = None,
) -> Iterator[GenomeScore]:
    """Index the complete selection once, yielding each locus and partner in input order."""
    if flank < 0:
        raise ValueError("Specify a nonnegative flank.")
    return _GenomeIndex(blocks, bed_a, bed_b, groups).scores(flank)


_STATUSES = ("shared", "disjoint", "ambiguous", "unmapped")


def write_conservation(
    blocks: Iterable[Block],
    output: TextIO,
    *,
    bed_a: BedIndex,
    bed_b: BedIndex | None = None,
    flank: int = 10,
    groups: Orthogroups | None = None,
) -> GenomeSummary:
    """Write all directed comparisons as TSV, leaving undefined scores empty."""
    if flank < 0:
        raise ValueError("Specify a nonnegative flank.")
    index = _GenomeIndex(blocks, bed_a, bed_b, groups)
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow(
        (
            "side",
            "gene",
            "sequence",
            "partner_side",
            "partner",
            "partner_sequence",
            "flank",
            "focal_flanks",
            "partner_flanks",
            "distinct_links",
            "forward",
            "reverse",
            "order",
            "score",
            "multi_partner_loci",
            *_STATUSES,
        )
    )
    comparisons = scored = 0
    for row in index.scores(flank):
        p = row.result
        comparisons += 1
        scored += int(p.score is not None)
        writer.writerow(
            (
                row.side,
                row.gene,
                row.sequence,
                row.partner_side,
                p.partner,
                p.sequence,
                flank,
                p.focal_flanks,
                p.partner_flanks,
                p.distinct_links,
                p.forward,
                p.reverse,
                p.order,
                p.score,
                p.multi_partner_loci,
                *[(p.membership or {}).get(s) for s in _STATUSES],
            )
        )
    return GenomeSummary(
        index.blocks, len(index.rows), flank, len(index.partners), comparisons, scored
    )
