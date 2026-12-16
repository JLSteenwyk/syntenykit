"""Offline validation and summary of MCScanX collinearity files."""

from dataclasses import dataclass
from importlib.metadata import version
from typing import Iterable

from .mcscanx import Anchor, Block, Diagnostic, FormatError, Header, iter_blocks

__version__ = version("syntenykit")
__all__ = [
    "Anchor",
    "Block",
    "Header",
    "Diagnostic",
    "FormatError",
    "Validation",
    "Stats",
    "iter_blocks",
    "validate",
    "stats",
]


@dataclass(frozen=True)
class Validation:
    blocks: int
    anchor_rows: int

    @property
    def warnings(self) -> tuple[Diagnostic, ...]:
        if self.blocks:
            return ()
        return (Diagnostic("W_NO_BLOCKS", "Parameters found but no alignment blocks."),)


@dataclass(frozen=True)
class Stats(Validation):
    distinct_gene_ids: int
    plus_blocks: int
    minus_blocks: int
    min_anchors: int | None
    max_anchors: int | None
    mean_anchors: float | None


def validate(stream: Iterable[str]) -> Validation:
    blocks = rows = 0
    for block in iter_blocks(stream):
        blocks += 1
        rows += len(block.anchors)
    return Validation(blocks, rows)


def stats(stream: Iterable[str]) -> Stats:
    genes: set[str] = set()
    blocks = rows = plus = 0
    smallest = largest = None
    for block in iter_blocks(stream):
        blocks += 1
        size = len(block.anchors)
        rows += size
        plus += block.header.orientation == "plus"
        smallest = size if smallest is None else min(smallest, size)
        largest = size if largest is None else max(largest, size)
        for anchor in block.anchors:
            genes.update((anchor.gene_a, anchor.gene_b))
    return Stats(
        blocks,
        rows,
        len(genes),
        plus,
        blocks - plus,
        smallest,
        largest,
        rows / blocks if blocks else None,
    )
