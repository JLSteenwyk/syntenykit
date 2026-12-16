"""Streaming reader for the MCScanX collinearity text format."""

import re
from typing import Iterable, Iterator, Literal, cast

from .model import Anchor, Block, Diagnostic, FormatError, Header

NUMBER = r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
_HEADER = re.compile(
    rf"##\s*Alignment\s+([0-9]+)\s*:\s*score\s*=\s*({NUMBER})"
    rf"\s+e_value\s*=\s*({NUMBER})\s+N\s*=\s*([0-9]+)"
    r"\s+([^&\s]+)\s*&\s*([^&\s]+)\s+(plus|minus)"
)
_ROW = re.compile(rf"([0-9]+)\s*-\s*([0-9]+)\s*:\s*(\S+)\s+(\S+)\s+({NUMBER})")


def finish_block(
    header: Header, rows: dict[int, Anchor], *, line: int | None = None
) -> Block:
    if len(rows) != header.n:
        raise FormatError(
            Diagnostic(
                "E_ANCHOR_COUNT",
                f"Block {header.block_id} declares {header.n} anchors but contains {len(rows)}.",
                line or header.line,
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
                yield finish_block(header, rows)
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
            orientation = cast(Literal["plus", "minus"], orientation)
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
        yield finish_block(header, rows)
    elif not match_size:
        raise FormatError(
            Diagnostic("E_EMPTY", "No alignment or recognizable parameters section.")
        )
