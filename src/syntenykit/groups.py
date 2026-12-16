"""Attach existing membership evidence without calling pairwise orthology."""

import csv
import json
import re
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, replace
from typing import Iterable, Literal, TextIO

from .blocks import COLUMNS, anchor_fields
from .model import Anchor, Block, Diagnostic, FormatError, Validation
from .tsv import fields

GroupFormat = Literal["auto", "orthohmm", "orthofinder"]
Status = Literal["shared", "disjoint", "ambiguous", "unmapped"]


@dataclass(frozen=True)
class Membership:
    group: str
    species: str | None
    line: int


@dataclass(frozen=True)
class Evidence:
    memberships_a: tuple[Membership, ...]
    memberships_b: tuple[Membership, ...]

    @property
    def shared_groups(self) -> tuple[str, ...]:
        """Intersection in first appearance order, even for ambiguous IDs."""
        right = {m.group for m in self.memberships_b}
        return tuple(
            dict.fromkeys(m.group for m in self.memberships_a if m.group in right)
        )

    @property
    def status(self) -> Status:
        if len(self.memberships_a) > 1 or len(self.memberships_b) > 1:
            return "ambiguous"
        if not self.memberships_a or not self.memberships_b:
            return "unmapped"
        return "shared" if self.shared_groups else "disjoint"


@dataclass(frozen=True)
class Orthogroups:
    memberships: dict[str, tuple[Membership, ...]]
    species: tuple[str, ...]
    species_a: str | None = None
    species_b: str | None = None

    def for_species(self, a: str | None = None, b: str | None = None) -> "Orthogroups":
        """Restrict one or both sides of each anchor to named table columns."""
        for name in (a, b):
            if name is not None and name not in self.species:
                raise ValueError(
                    f"Unknown membership column {name!r}. Use an OrthoFinder species header."
                )
        return replace(self, species_a=a, species_b=b)

    def _lookup(self, gene: str, species: str | None) -> tuple[Membership, ...]:
        hits = self.memberships.get(gene, ())
        return (
            hits if species is None else tuple(h for h in hits if h.species == species)
        )

    def evidence(self, anchor: Anchor) -> Evidence:
        return Evidence(
            self._lookup(anchor.gene_a, self.species_a),
            self._lookup(anchor.gene_b, self.species_b),
        )


def _error(message: str, line: int | None = None) -> FormatError:
    return FormatError(Diagnostic("E_GROUPS", message, line))


def read_orthogroups(
    stream: Iterable[str], *, format: GroupFormat = "auto"
) -> Orthogroups:
    """Read OrthoHMM group lists or OrthoFinder species tables, preserving ambiguity."""
    if format not in ("auto", "orthohmm", "orthofinder"):
        raise ValueError(f"Unknown membership format {format!r}.")
    index: dict[str, list[Membership]] = defaultdict(list)
    seen: set[str] = set()
    species: tuple[str, ...] = ()
    offset = 0
    for line, raw in enumerate(stream, 1):
        text = raw.rstrip("\r\n")
        if not text.strip() or text.lstrip().startswith("#"):
            continue
        if format == "auto":
            format = (
                "orthofinder"
                if text.startswith(("Orthogroup\t", "HOG\t"))
                else "orthohmm"
            )
        if format == "orthofinder":
            cells = fields(text, line, "E_GROUPS")
            if not species:
                if cells[0] == "Orthogroup":
                    if cells[-1] == "Total":
                        raise _error(
                            "Expected OrthoFinder memberships. This looks like a gene-count table.",
                            line,
                        )
                    offset = 1
                elif cells[:3] == ["HOG", "OG", "Gene Tree Parent Clade"]:
                    offset = 3
                    # Some OrthoFinder HOG headers have a final separator.
                    if cells[-1] == "":
                        cells.pop()
                else:
                    raise _error(
                        "Expected an OrthoFinder Orthogroup or HOG header.", line
                    )
                species = tuple(cells[offset:])
                if (
                    not species
                    or any(not s.strip() for s in species)
                    or len(set(species)) != len(species)
                ):
                    raise _error("Expected unique, nonempty species columns.", line)
                continue
            if len(cells) != offset + len(species):
                raise _error("Wrong number of OrthoFinder columns.", line)
            group = cells[0]
            pairs: list[tuple[str, str | None]] = [
                (gene.strip(), name)
                for name, cell in zip(species, cells[offset:], strict=True)
                if cell.strip()
                for gene in cell.split(",")
            ]
        else:
            match = re.fullmatch(r"(\S+):\s+(.+)", text.strip())
            if match is None:
                raise _error(
                    "Expected an OrthoHMM group ID followed by a colon and gene IDs.",
                    line,
                )
            group = match[1]
            pairs = [(gene, None) for gene in match[2].split()]
        if not re.fullmatch(r"\S+", group) or group in seen:
            raise _error("Invalid or repeated group ID.", line)
        if not pairs or any(not gene for gene, _ in pairs):
            raise _error("Empty orthogroup or missing gene ID.", line)
        seen.add(group)
        for gene, column in pairs:
            index[gene].append(Membership(group, column, line))
    if not seen:
        raise _error("No orthogroup memberships.")
    return Orthogroups({gene: tuple(hits) for gene, hits in index.items()}, species)


@dataclass(frozen=True)
class AnnotationSummary(Validation):
    shared: int
    disjoint: int
    ambiguous: int
    unmapped: int


def annotate(
    blocks: Iterable[Block], groups: Orthogroups, output: TextIO
) -> AnnotationSummary:
    """Write one TSV record per anchor, without multiplying or discarding matches."""
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow(
        (*COLUMNS, "memberships_a", "memberships_b", "shared_groups", "status")
    )
    count = 0
    counts: Counter[str] = Counter()
    for block in blocks:
        count += 1
        for a in block.anchors:
            evidence = groups.evidence(a)
            status = evidence.status
            counts[status] += 1
            writer.writerow(
                (
                    *anchor_fields(block.header, a),
                    json.dumps(
                        [asdict(m) for m in evidence.memberships_a], ensure_ascii=False
                    ),
                    json.dumps(
                        [asdict(m) for m in evidence.memberships_b], ensure_ascii=False
                    ),
                    json.dumps(evidence.shared_groups, ensure_ascii=False),
                    status,
                )
            )
    return AnnotationSummary(
        count,
        sum(counts.values()),
        counts["shared"],
        counts["disjoint"],
        counts["ambiguous"],
        counts["unmapped"],
    )
