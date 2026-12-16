"""Immutable records shared by readers and analyses."""

from dataclasses import dataclass
from typing import Literal


@dataclass(frozen=True)
class Diagnostic:
    code: str
    message: str
    line: int | None = None
    block_id: int | None = None


class FormatError(ValueError):
    def __init__(self, diagnostic: Diagnostic):
        self.diagnostic = diagnostic
        super().__init__(diagnostic.message)


@dataclass(frozen=True)
class Header:
    line: int
    block_id: int
    score: str | None
    e_value: str | None
    n: int
    sequence_a: str | None
    sequence_b: str | None
    orientation: Literal["plus", "minus"] | None


@dataclass(frozen=True)
class Anchor:
    line: int
    block_id: int
    index: int
    gene_a: str
    gene_b: str
    value: str


@dataclass(frozen=True)
class Block:
    header: Header
    anchors: tuple[Anchor, ...]


@dataclass(frozen=True)
class Validation:
    blocks: int
    anchor_rows: int

    @property
    def warnings(self) -> tuple[Diagnostic, ...]:
        if self.blocks:
            return ()
        return (Diagnostic("W_NO_BLOCKS", "No alignment blocks."),)


@dataclass(frozen=True)
class Stats(Validation):
    distinct_gene_ids: int
    plus_blocks: int
    minus_blocks: int
    min_anchors: int | None
    max_anchors: int | None
    mean_anchors: float | None

    @property
    def unknown_blocks(self) -> int:
        return self.blocks - self.plus_blocks - self.minus_blocks
