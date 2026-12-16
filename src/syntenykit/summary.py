"""Summary statistics without retaining all blocks."""

from typing import Iterable

from .formats import InputFormat, iter_blocks
from .model import Block, Stats, Validation


def validate(stream: Iterable[str], *, format: InputFormat = "mcscanx") -> Validation:
    blocks = rows = 0
    for block in iter_blocks(stream, format=format):
        blocks += 1
        rows += len(block.anchors)
    return Validation(blocks, rows)


def stats(stream: Iterable[str], *, format: InputFormat = "mcscanx") -> Stats:
    return summarize(iter_blocks(stream, format=format))


def summarize(source: Iterable[Block]) -> Stats:
    genes: set[str] = set()
    blocks = rows = plus = minus = 0
    smallest = largest = None
    for block in source:
        blocks += 1
        size = len(block.anchors)
        rows += size
        plus += block.header.orientation == "plus"
        minus += block.header.orientation == "minus"
        smallest = size if smallest is None else min(smallest, size)
        largest = size if largest is None else max(largest, size)
        for anchor in block.anchors:
            genes.update((anchor.gene_a, anchor.gene_b))
    return Stats(
        blocks,
        rows,
        len(genes),
        plus,
        minus,
        smallest,
        largest,
        rows / blocks if blocks else None,
    )
