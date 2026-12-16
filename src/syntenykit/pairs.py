"""Aggregate exact, unordered anchor pairs and compare two result sets."""

import csv
import json
from collections import Counter
from dataclasses import dataclass, field, replace
from typing import Iterable, Literal, TextIO

from .groups import Orthogroups
from .model import Block, Diagnostic, FormatError, Validation

Pair = tuple[str, str]


@dataclass
class Support:
    """Per-pair evidence, including every anchor and each supporting block once."""

    block_ids: list[int] = field(default_factory=list)
    plus: int = 0
    minus: int = 0
    unknown: int = 0

    def add(self, block: Block) -> None:
        h = block.header
        if not self.block_ids or self.block_ids[-1] != h.block_id:
            self.block_ids.append(h.block_id)
        if h.orientation == "plus":
            self.plus += 1
        elif h.orientation == "minus":
            self.minus += 1
        else:
            self.unknown += 1

    @property
    def rows(self) -> int:
        return self.plus + self.minus + self.unknown

    @property
    def orientation(self) -> str:
        if self.unknown or (self.plus and self.minus):
            return "unknown"
        return "plus" if self.plus else "minus"


@dataclass(frozen=True)
class PairCounts(Validation):
    distinct_pairs: int
    ambiguous: int
    unmapped: int


def collect(
    blocks: Iterable[Block], groups: Orthogroups | None = None
) -> tuple[PairCounts, dict[Pair, Support]]:
    """Collapse repeated pairs, preserving multiplicity and block provenance."""
    pairs: dict[Pair, Support] = {}
    count = rows = ambiguous = unmapped = 0
    for block in blocks:
        count += 1
        rows += len(block.anchors)
        for anchor in block.anchors:
            a, b = anchor.gene_a, anchor.gene_b
            if groups is not None:
                evidence = groups.evidence(anchor)
                if evidence.status == "ambiguous":
                    ambiguous += 1
                    continue
                if evidence.status == "unmapped":
                    unmapped += 1
                    continue
                a, b = evidence.memberships_a[0].group, evidence.memberships_b[0].group
            key = (a, b) if a <= b else (b, a)
            if key not in pairs:
                pairs[key] = Support()
            pairs[key].add(block)
    return PairCounts(count, rows, len(pairs), ambiguous, unmapped), pairs


@dataclass(frozen=True)
class Comparison:
    by: Literal["gene", "group"]
    left: PairCounts
    right: PairCounts
    shared_pairs: int
    left_only_pairs: int
    right_only_pairs: int
    jaccard: float | None
    agree: int
    opposite: int
    unresolved: int

    @property
    def warnings(self) -> tuple[Diagnostic, ...]:
        result = []
        if not self.left.blocks or not self.right.blocks:
            result.append(
                Diagnostic(
                    "W_NO_BLOCKS",
                    "At least one comparison input has no selected blocks.",
                )
            )
        if any(c.ambiguous or c.unmapped for c in (self.left, self.right)):
            result.append(
                Diagnostic(
                    "W_EXCLUDED",
                    "Group comparison excludes ambiguous or unmapped anchors. Use annotate to inspect them.",
                )
            )
        return tuple(result)


def _relation(left: Support | None, right: Support | None) -> str:
    if left is None:
        return "right_only"
    if right is None:
        return "left_only"
    if "unknown" in (left.orientation, right.orientation):
        return "unresolved"
    return "agree" if left.orientation == right.orientation else "opposite"


def _details(hit: Support | None) -> tuple[int, str, str]:
    if hit is None:
        return (0, "[]", "")
    return (hit.rows, json.dumps(hit.block_ids), hit.orientation)


def compare(
    left: Iterable[Block],
    right: Iterable[Block],
    output: TextIO | None = None,
    *,
    groups: Orthogroups | None = None,
) -> Comparison:
    """Compare distinct undirected pairs. Supply memberships for group projection."""

    def read(
        blocks: Iterable[Block], side: str
    ) -> tuple[PairCounts, dict[Pair, Support]]:
        try:
            return collect(blocks, groups)
        except FormatError as exc:
            issue = exc.diagnostic
            raise FormatError(
                replace(issue, message=f"{side} input. {issue.message}")
            ) from None

    lcounts, first = read(left, "Left")
    rcounts, second = read(right, "Right")
    writer = None
    if output is not None:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "id_a",
                "id_b",
                "relation",
                "left_rows",
                "left_blocks",
                "left_orientation",
                "right_rows",
                "right_blocks",
                "right_orientation",
            )
        )
    counts: Counter[str] = Counter()
    union = first.keys() | second.keys()
    for pair in sorted(union):
        a, b = first.get(pair), second.get(pair)
        relation = _relation(a, b)
        counts[relation] += 1
        if writer:
            writer.writerow((*pair, relation, *_details(a), *_details(b)))
    shared = len(union) - counts["left_only"] - counts["right_only"]
    return Comparison(
        "group" if groups else "gene",
        lcounts,
        rcounts,
        shared,
        counts["left_only"],
        counts["right_only"],
        shared / len(union) if union else None,
        counts["agree"],
        counts["opposite"],
        counts["unresolved"],
    )
