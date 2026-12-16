"""CLI-only UTF-8 and gzip file handling."""

import gzip
import sys
from contextlib import contextmanager
from typing import Iterable, Iterator, TextIO

from .model import Diagnostic, FormatError


def _decode(stream: Iterable[bytes]) -> Iterator[str]:
    for number, line in enumerate(stream, 1):
        try:
            yield line.decode("utf-8")
        except UnicodeDecodeError:
            raise FormatError(
                Diagnostic("E_ENCODING", "Expected UTF-8 text.", number)
            ) from None


@contextmanager
def read_lines(path: str) -> Iterator[Iterator[str]]:
    if path == "-":
        yield _decode(sys.stdin.buffer)
        return
    with open(path, "rb") as raw:
        magic = raw.peek(2)[:2]
        if magic == b"\x1f\x8b" or path.lower().endswith(".gz"):
            if not magic:
                raise gzip.BadGzipFile("Missing gzip header")
            with gzip.GzipFile(fileobj=raw, mode="rb") as stream:
                yield _decode(stream)
        else:
            yield _decode(raw)


def write_output(staged: TextIO, path: str | None) -> None:
    """Copy validated output without clobbering inputs or previous results."""

    def chunks() -> Iterator[bytes]:
        while chunk := staged.read(65536):
            yield chunk.encode("utf-8")

    if path is None:
        sys.stdout.buffer.writelines(chunks())
        return
    with open(path, "xb") as dest:
        if path.lower().endswith(".gz"):
            with gzip.GzipFile(
                filename="", fileobj=dest, mode="wb", mtime=0
            ) as compressed:
                compressed.writelines(chunks())
        else:
            dest.writelines(chunks())
