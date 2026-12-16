"""Index BED4+ intervals by sequence and exact gene ID for coordinate plots."""

from dataclasses import dataclass
from typing import Iterable

from .model import Anchor, Diagnostic, FormatError


@dataclass(frozen=True)
class Interval:
    sequence: str
    start: int
    end: int
    strand: str | None = None

    @property
    def midpoint(self) -> float:
        return (self.start + self.end) / 2


@dataclass(frozen=True)
class BedIndex:
    locations: dict[str, dict[str, Interval]]
    ends: dict[str, int]

    def lookup(self, gene: str, sequence: str | None, anchor: Anchor) -> Interval:
        matches = self.locations.get(gene, {})
        if sequence is not None and sequence in matches:
            return matches[sequence]
        if sequence is None and len(matches) == 1:
            return next(iter(matches.values()))
        reason = "Ambiguous" if sequence is None and matches else "Missing"
        location = f" on {sequence}" if sequence is not None else ""
        raise FormatError(
            Diagnostic(
                "E_COORDINATE",
                f"{reason} BED interval for {gene}{location}.",
                anchor.line,
                anchor.block_id,
            )
        )


def read_bed(stream: Iterable[str]) -> BedIndex:
    """Read zero-based, half-open intervals. The fourth column is the gene ID."""
    locations: dict[str, dict[str, Interval]] = {}
    ends: dict[str, int] = {}
    for line, raw in enumerate(stream, 1):
        text = raw.strip()
        if not text or text.startswith(("#", "track ", "browser ")):
            continue
        fields = text.split()
        if len(fields) < 4:
            raise FormatError(
                Diagnostic("E_BED", "Expected sequence, start, end and gene ID.", line)
            )
        sequence, start, end, gene = fields[:4]
        try:
            if not (
                start.isascii()
                and start.isdecimal()
                and end.isascii()
                and end.isdecimal()
            ):
                raise ValueError
            left, right = int(start), int(end)
            if not 0 <= left < right <= 2**53:
                raise ValueError
        except ValueError:
            raise FormatError(
                Diagnostic(
                    "E_BED",
                    "Expected integer coordinates with 0 <= start < end <= 2^53.",
                    line,
                )
            ) from None
        entries = locations.setdefault(gene, {})
        if sequence in entries:
            raise FormatError(
                Diagnostic(
                    "E_BED", f"Duplicate BED entry for {gene} on {sequence}.", line
                )
            )
        strand = fields[5] if len(fields) >= 6 and fields[5] in ("+", "-") else None
        entries[sequence] = Interval(sequence, left, right, strand)
        ends[sequence] = max(ends.get(sequence, 0), right)
    if not ends:
        raise FormatError(Diagnostic("E_BED", "No BED intervals."))
    return BedIndex(locations, ends)
