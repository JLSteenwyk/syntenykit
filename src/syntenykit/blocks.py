"""Whole-block selection, inspection and tabular export."""

import csv
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from typing import Iterable, Iterator, Literal, TextIO

from .model import Anchor, Block, Diagnostic, FormatError, Header, Validation


@dataclass(frozen=True)
class BlockFilter:
    """Match any value in each category and all specified categories together."""

    block_ids: tuple[int, ...] = ()
    sequences: tuple[str, ...] = ()
    genes: tuple[str, ...] = ()
    sequence_a: str | None = None
    sequence_b: str | None = None
    orientation: Literal["plus", "minus", "unknown"] | None = None
    min_anchors: int = 1
    max_anchors: int | None = None
    min_score: Decimal | None = None
    max_e_value: Decimal | None = None

    def __post_init__(self) -> None:
        if any(i < 0 for i in self.block_ids):
            raise ValueError("Block IDs must be nonnegative.")
        if self.min_anchors < 1 or (
            self.max_anchors is not None and self.max_anchors < self.min_anchors
        ):
            raise ValueError("Anchor limits must be positive and in increasing order.")
        if any(
            v is not None and not v.is_finite()
            for v in (self.min_score, self.max_e_value)
        ):
            raise ValueError("Score and E-value limits must be finite.")
        if self.orientation not in (None, "plus", "minus", "unknown"):
            raise ValueError("Expected plus, minus or unknown.")

    def matches(self, block: Block) -> bool:
        h = block.header
        if self.block_ids and h.block_id not in self.block_ids:
            return False
        if self.sequence_a is not None and self.sequence_a != h.sequence_a:
            return False
        if self.sequence_b is not None and self.sequence_b != h.sequence_b:
            return False
        if self.orientation and (h.orientation or "unknown") != self.orientation:
            return False
        if (
            self.sequences
            and h.sequence_a not in self.sequences
            and h.sequence_b not in self.sequences
        ):
            return False
        if h.n < self.min_anchors or (
            self.max_anchors is not None and h.n > self.max_anchors
        ):
            return False
        try:
            if self.min_score is not None and (
                h.score is None or Decimal(h.score) < self.min_score
            ):
                return False
            if self.max_e_value is not None and (
                h.e_value is None or Decimal(h.e_value) > self.max_e_value
            ):
                return False
        except InvalidOperation:
            raise FormatError(
                Diagnostic(
                    "E_NUMBER",
                    "Header exponent outside comparison range.",
                    h.line,
                    h.block_id,
                )
            ) from None
        return not self.genes or any(
            a.gene_a in self.genes or a.gene_b in self.genes for a in block.anchors
        )


def filter_blocks(blocks: Iterable[Block], criteria: BlockFilter) -> Iterator[Block]:
    """Yield complete matching blocks in input order. Exhaust to validate the tail."""
    return (block for block in blocks if criteria.matches(block))


@dataclass(frozen=True)
class InspectedBlock:
    header: Header
    anchors: tuple[Anchor, ...] | None


@dataclass(frozen=True)
class Inspection(Validation):
    records: tuple[InspectedBlock, ...]


def inspect_blocks(
    blocks: Iterable[Block], *, include_anchors: bool = False
) -> Inspection:
    """Collect headers and optionally all anchor details for a selection."""
    records = tuple(
        InspectedBlock(b.header, b.anchors if include_anchors else None) for b in blocks
    )
    return Inspection(len(records), sum(r.header.n for r in records), records)


COLUMNS = (
    "block_id",
    "header_line",
    "score",
    "e_value",
    "n",
    "sequence_a",
    "sequence_b",
    "orientation",
    "row_index",
    "row_line",
    "gene_a",
    "gene_b",
    "value",
)


def anchor_fields(header: Header, anchor: Anchor) -> tuple[str | int | None, ...]:
    return (
        header.block_id,
        header.line,
        header.score,
        header.e_value,
        header.n,
        header.sequence_a,
        header.sequence_b,
        header.orientation,
        anchor.index,
        anchor.line,
        anchor.gene_a,
        anchor.gene_b,
        anchor.value,
    )


def export_tsv(blocks: Iterable[Block], output: TextIO) -> Validation:
    """Stream all parsed fields to a tab-delimited file, one row per anchor."""
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow(COLUMNS)
    count = rows = 0
    for block in blocks:
        count += 1
        rows += len(block.anchors)
        writer.writerows(anchor_fields(block.header, a) for a in block.anchors)
    return Validation(count, rows)


def write_collinearity(blocks: Iterable[Block], output: TextIO) -> Validation:
    """Write normalized MCScanX blocks without stale preamble statistics."""
    count = rows = 0
    for block in blocks:
        h = block.header
        if h.orientation is None:
            raise FormatError(
                Diagnostic(
                    "E_FORMAT", "MCScanX metadata unavailable.", h.line, h.block_id
                )
            )
        output.write(
            f"## Alignment {h.block_id}: score={h.score} e_value={h.e_value} "
            f"N={h.n} {h.sequence_a}&{h.sequence_b} {h.orientation}\n"
        )
        for a in block.anchors:
            output.write(
                f"{a.block_id:3}-{a.index:3}:\t{a.gene_a}\t{a.gene_b}\t{a.value}\n"
            )
        count += 1
        rows += len(block.anchors)
    return Validation(count, rows)
