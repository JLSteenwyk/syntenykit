"""Streaming reader for the MCScanX collinearity text format."""

import re
from dataclasses import dataclass
from typing import Iterable, Iterator, Literal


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
    score: str
    e_value: str
    n: int
    sequence_a: str
    sequence_b: str
    orientation: Literal["plus", "minus"]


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


_NUMBER = r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
_HEADER = re.compile(
    rf"##\s*Alignment\s+([0-9]+)\s*:\s*score\s*=\s*({_NUMBER})"
    rf"\s+e_value\s*=\s*({_NUMBER})\s+N\s*=\s*([0-9]+)"
    r"\s+([^&\s]+)\s*&\s*([^&\s]+)\s+(plus|minus)"
)
_ROW = re.compile(rf"([0-9]+)\s*-\s*([0-9]+)\s*:\s*(\S+)\s+(\S+)\s+({_NUMBER})")


def _finish(header: Header, rows: dict[int, Anchor]) -> Block:
    if len(rows) != header.n:
        raise FormatError(
            Diagnostic(
                "E_ANCHOR_COUNT",
                f"Block {header.block_id} declares {header.n} anchors but contains {len(rows)}.",
                header.line,
                header.block_id,
            )
        )
    return Block(header, tuple(rows.values()))


def iter_blocks(stream: Iterable[str]) -> Iterator[Block]:
    """Yield complete blocks in file order. Exhaust the iterator to check EOF."""
    seen: set[int] = set()
    rows: dict[int, Anchor] = {}
    header = None
    parameters = match_size = False
    for line, raw in enumerate(stream, 1):
        text = raw.strip()
        if not text:
            continue
        if re.match(r"##\s*Alignment", text):
            if header:
                yield _finish(header, rows)
                rows.clear()
            match = _HEADER.fullmatch(text)
            if not match:
                raise FormatError(
                    Diagnostic("E_HEADER", "Malformed alignment header.", line)
                )
            bid, score, e_value, count, left, right, orientation = match.groups()
            try:
                block_id, n = int(bid), int(count)
            except ValueError:
                raise FormatError(
                    Diagnostic("E_HEADER", "Header integer too large.", line)
                ) from None
            if n == 0:
                raise FormatError(
                    Diagnostic("E_HEADER", "N must be positive.", line, block_id)
                )
            if block_id in seen:
                raise FormatError(
                    Diagnostic(
                        "E_DUPLICATE_BLOCK", "Duplicate block ID.", line, block_id
                    )
                )
            seen.add(block_id)
            header = Header(line, block_id, score, e_value, n, left, right, orientation)
        elif text.startswith("#"):
            if re.fullmatch(r"#+\s*Parameters\s*#*", text):
                parameters = True
            elif parameters and re.fullmatch(r"#\s*MATCH_SIZE\s*:\s*[0-9]+", text):
                match_size = True
        else:
            match = _ROW.fullmatch(text)
            current = header.block_id if header else None
            if not match:
                raise FormatError(
                    Diagnostic("E_ROW", "Malformed anchor row.", line, current)
                )
            if header is None:
                raise FormatError(
                    Diagnostic("E_ORPHAN", "Anchor before first block.", line)
                )
            bid, index, a, b, value = match.groups()
            try:
                block_id, row = int(bid), int(index)
            except ValueError:
                raise FormatError(
                    Diagnostic("E_ROW", "Row integer too large.", line, current)
                ) from None
            if block_id != current:
                raise FormatError(
                    Diagnostic(
                        "E_BLOCK_ID",
                        "Anchor block ID differs from header.",
                        line,
                        current,
                    )
                )
            if row in rows:
                raise FormatError(
                    Diagnostic("E_DUPLICATE_ROW", "Repeated row index.", line, current)
                )
            rows[row] = Anchor(line, block_id, row, a, b, value)
    if header:
        yield _finish(header, rows)
    elif not match_size:
        raise FormatError(
            Diagnostic("E_EMPTY", "No alignment or recognizable parameters section.")
        )
