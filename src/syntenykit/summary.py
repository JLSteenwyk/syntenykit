"""Summary statistics without retaining all blocks."""

from typing import Iterable

from .mcscanx import iter_blocks
from .model import Block, Stats, Validation


def validate(stream: Iterable[str]) -> Validation:
    blocks = rows = 0
    for block in iter_blocks(stream):
        blocks += 1
        rows += len(block.anchors)
    return Validation(blocks, rows)


def stats(stream: Iterable[str]) -> Stats:
    return summarize(iter_blocks(stream))


def summarize(source: Iterable[Block]) -> Stats:
    genes: set[str] = set()
    blocks = rows = plus = 0
    smallest = largest = None
    for block in source:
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
