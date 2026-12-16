"""Order-preserving matches through an anchored focal pair."""

from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass
from typing import Iterable, Literal

from .bed import BedIndex
from .groups import Orthogroups
from .model import Block, Validation
from .tracks import _windows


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
        forward, reverse = _chain(links, 1), _chain(links, -1)
        n, m = len(left) - 1, len(right) - 1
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
        degree = Counter(
            (side, rank) for link in links for side, rank in enumerate(link)
        )
        statuses = Counter(p.key for _, _, p in joins)
        membership = (
            {k: statuses[k] for k in ("shared", "disjoint", "ambiguous", "unmapped")}
            if groups is not None
            else None
        )
        results.append(
            PartnerScore(
                partner.gene,
                partner.region.sequence,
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
        )
    return Conservation(
        len({block for block, _ in used}),
        len(used),
        gene,
        focal.region.sequence,
        flank,
        tuple(results),
    )
