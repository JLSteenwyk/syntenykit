"""Explicit readers for existing block results. No inference from filenames."""

import csv
import re
from typing import Iterable, Iterator, Literal, TextIO

from . import mcscanx
from .blocks import COLUMNS
from .model import Anchor, Block, Diagnostic, FormatError, Header, Validation

InputFormat = Literal["mcscanx", "jcvi", "tsv"]
_JCVI_SCORE = re.compile(r"[0-9]+L?")


def iter_blocks(
    stream: Iterable[str], *, format: InputFormat = "mcscanx"
) -> Iterator[Block]:
    """Yield complete blocks in source order. Exhaust the iterator to check EOF."""
    if format == "mcscanx":
        return mcscanx.iter_blocks(stream)
    if format == "jcvi":
        return _jcvi(stream)
    if format == "tsv":
        return _tsv(stream)
    raise ValueError(f"Unsupported block format {format!r}.")


def _jcvi_block(line: int, block_id: int, rows: list[Anchor]) -> Block:
    if not rows:
        raise FormatError(
            Diagnostic("E_ANCHOR_COUNT", "Empty JCVI block.", line, block_id)
        )
    header = Header(line, block_id, None, None, len(rows), None, None, None)
    return Block(header, tuple(rows))


def _jcvi(stream: Iterable[str]) -> Iterator[Block]:
    start = None
    block_id = 0
    rows: list[Anchor] = []
    for line, raw in enumerate(stream, 1):
        text = raw.strip()
        if not text:
            continue
        if text == "###":
            if start is not None:
                yield _jcvi_block(start, block_id, rows)
                block_id += 1
                rows.clear()
            start = line
        elif text.startswith("#"):
            if text.startswith(("###", "## Alignment")):
                raise FormatError(
                    Diagnostic("E_HEADER", "Expected a standalone ### delimiter.", line)
                )
        elif start is None:
            raise FormatError(
                Diagnostic("E_ORPHAN", "Expected ### before first JCVI anchor.", line)
            )
        else:
            fields = text.split()
            if len(fields) != 3 or not _JCVI_SCORE.fullmatch(fields[2]):
                raise FormatError(
                    Diagnostic(
                        "E_ROW",
                        "Expected two gene IDs and a JCVI integer score with optional L.",
                        line,
                        block_id,
                    )
                )
            rows.append(Anchor(line, block_id, len(rows), *fields))
    if start is None:
        raise FormatError(Diagnostic("E_EMPTY", "No JCVI blocks."))
    yield _jcvi_block(start, block_id, rows)


def write_jcvi(blocks: Iterable[Block], output: TextIO) -> Validation:
    """Write JCVI anchors, retaining score tokens and lifted markers."""
    count = rows = 0
    for block in blocks:
        if block.header.orientation is not None:
            raise FormatError(
                Diagnostic(
                    "E_FORMAT",
                    "Expected JCVI data.",
                    block.header.line,
                    block.header.block_id,
                )
            )
        output.write("###\n")
        for a in block.anchors:
            output.write(f"{a.gene_a}\t{a.gene_b}\t{a.value}\n")
        count += 1
        rows += len(block.anchors)
    return Validation(count, rows)


def _integer(token: str, minimum: int = 0) -> int:
    if token.isascii() and token.isdecimal():
        number = int(token)
        if number >= minimum:
            return number
    raise ValueError("Invalid integer.")


def _tsv_row(fields: list[str], line: int) -> tuple[Header, Anchor]:
    if len(fields) != len(COLUMNS):
        raise FormatError(Diagnostic("E_TSV", "Wrong number of TSV columns.", line))
    bid, hl, score, ev, n, sa, sb, direction, idx, al, a, b, value = fields
    try:
        block_id = _integer(bid)
        start = _integer(hl, 1)
        size = _integer(n, 1)
        index = _integer(idx)
        row_line = _integer(al, start + 1)
    except ValueError:
        raise FormatError(
            Diagnostic("E_TSV", "Invalid index, size or source line.", line)
        ) from None
    if not all(re.fullmatch(r"\S+", token) for token in (a, b)):
        raise FormatError(Diagnostic("E_ROW", "Expected two gene IDs.", line, block_id))
    if not any((score, ev, sa, sb, direction)):
        header = Header(start, block_id, None, None, size, None, None, None)
        valid = _JCVI_SCORE.fullmatch(value)
    else:
        if (
            direction not in ("plus", "minus")
            or not all(re.fullmatch(r"[^&\s]+", token) for token in (sa, sb))
            or not all(re.fullmatch(mcscanx.NUMBER, token) for token in (score, ev))
        ):
            raise FormatError(
                Diagnostic(
                    "E_HEADER",
                    "Incomplete or invalid MCScanX metadata.",
                    line,
                    block_id,
                )
            )
        header = Header(
            start,
            block_id,
            score,
            ev,
            size,
            sa,
            sb,
            "plus" if direction == "plus" else "minus",
        )
        valid = re.fullmatch(mcscanx.NUMBER, value)
    if not valid:
        raise FormatError(Diagnostic("E_ROW", "Invalid anchor value.", line, block_id))
    return header, Anchor(row_line, block_id, index, a, b, value)


def _tsv(stream: Iterable[str]) -> Iterator[Block]:
    # Report physical TSV lines on failure. Keep the original source lines in
    # successful records so re-export is lossless even after filtering.
    seen: set[int] = set()
    current = None
    first = 0
    rows: dict[int, Anchor] = {}
    found_columns = False
    for line, raw in enumerate(stream, 1):
        if not raw.strip():
            continue
        try:
            fields = next(csv.reader([raw], delimiter="\t", strict=True))
        except csv.Error:
            raise FormatError(
                Diagnostic("E_TSV", "Invalid TSV quoting.", line)
            ) from None
        if not found_columns:
            if tuple(fields) != COLUMNS:
                raise FormatError(
                    Diagnostic("E_TSV", "Expected the SyntenyKIT export header.", line)
                )
            found_columns = True
            continue
        header, anchor = _tsv_row(fields, line)
        if current is None or header.block_id != current.block_id:
            if current is not None:
                yield mcscanx.finish_block(current, rows, line=first)
                rows.clear()
            if header.block_id in seen:
                raise FormatError(
                    Diagnostic(
                        "E_DUPLICATE_BLOCK",
                        "Noncontiguous block ID.",
                        line,
                        header.block_id,
                    )
                )
            seen.add(header.block_id)
            first, current = line, header
        elif header != current:
            raise FormatError(
                Diagnostic(
                    "E_HEADER",
                    "Inconsistent metadata within block.",
                    line,
                    header.block_id,
                )
            )
        if anchor.index in rows:
            raise FormatError(
                Diagnostic(
                    "E_DUPLICATE_ROW", "Repeated row index.", line, header.block_id
                )
            )
        rows[anchor.index] = anchor
    if current is not None:
        yield mcscanx.finish_block(current, rows, line=first)
    elif not found_columns:
        raise FormatError(Diagnostic("E_EMPTY", "Missing SyntenyKIT export header."))
