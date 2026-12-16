"""Compare anchored alternatives without calling a duplication history."""

import csv
from collections import defaultdict
from dataclasses import dataclass, replace
from statistics import fmean
from typing import Iterable, TextIO

from .bed import BedIndex
from .conservation import PartnerScore, _GenomeIndex, _score
from .groups import Orthogroups
from .model import Diagnostic, FormatError
from .multi import Panel, _bh


@dataclass(frozen=True)
class Copy:
    rank: int
    left_flanks: int
    right_flanks: int
    start: int
    membership: str
    score: PartnerScore
    links: tuple[tuple[int, int], ...]

    @property
    def covered(self) -> set[int]:
        return {a for a, b in self.links}


@dataclass(frozen=True)
class Family:
    species: str
    sequence: str
    gene: str
    group: str | None
    copies: tuple[Copy, ...]
    layout: str
    gap: float | None
    test_status: str
    p: float | None = None
    q: float | None = None

    @property
    def matched(self) -> tuple[Copy, ...]:
        return tuple(c for c in self.copies if c.membership in ("shared", "unchecked"))


@dataclass(frozen=True)
class MatrixCell:
    copies: int
    scored: int
    mean: float | None


@dataclass(frozen=True)
class DuplicateSummary:
    reference: str
    species: tuple[str, ...]
    flank: int
    max_gap: int
    families: int
    candidates: int
    matched_families: int
    tests: int

    @property
    def warnings(self) -> tuple[Diagnostic, ...]:
        if not self.families:
            return (
                Diagnostic(
                    "W_NO_DUPLICATES",
                    "No reference locus has multiple anchored targets.",
                ),
            )
        if not self.matched_families:
            return (
                Diagnostic("W_NO_MATCHES", "No candidate set has two eligible copies."),
            )
        return ()


@dataclass(frozen=True)
class DuplicateResult:
    summary: DuplicateSummary
    families: list[Family]
    matrix: dict[str, dict[str, MatrixCell]]
    genes: dict[str, tuple[str, ...]]


def _exact(a: int, b: int) -> float:
    """Two-sided conditional binomial test on discordant reference positions."""
    n = a + b
    if abs(a - b) <= 1:
        return 1.0
    term = total = 1
    for i in range(1, min(a, b) + 1):
        term = term * (n - i + 1) // i
        total += term
    return (2 * total) / (1 << n)


def _layout(copies: tuple[Copy, ...], max_gap: int) -> str:
    if len(copies) < 2:
        return "unresolved"
    steps = [
        (b.rank - a.rank - 1)
        for a, b in zip(copies, copies[1:])
        if a.score.sequence == b.score.sequence
    ]
    if len(steps) == len(copies) - 1 and max(steps) <= max_gap:
        return "tandem_candidate"
    if any(step <= max_gap for step in steps):
        return "mixed"
    return "same_sequence" if len(steps) == len(copies) - 1 else "cross_sequence"


def _assess(family: Family, k: int, max_gap: int) -> Family:
    eligible = family.matched
    values = sorted(
        (c.score.score for c in eligible if c.score.score is not None), reverse=True
    )
    delta = values[0] - values[1] if len(values) > 1 else None
    family = replace(family, layout=_layout(eligible, max_gap), gap=delta)
    if len(eligible) != len(family.copies):
        return replace(family, test_status="membership")
    if len(eligible) != 2:
        return replace(family, test_status="copy_count")
    a, b = eligible
    if a.score.sequence == b.score.sequence and b.rank - a.rank <= 2 * k:
        return replace(family, test_status="overlap")
    if any(min(c.score.focal_flanks, c.score.partner_flanks) < 2 * k for c in eligible):
        return replace(family, test_status="clipped")
    x, y = a.covered, b.covered
    return replace(family, test_status="tested", p=_exact(len(x - y), len(y - x)))


def _lookup(
    groups: Orthogroups | None, bed: BedIndex, species: str, name: str
) -> tuple[str | None, str]:
    if groups is None:
        return None, "unchecked"
    hits = [
        h.group
        for h in groups.memberships.get(name, ())
        if h.species in (None, species)
    ]
    if not hits:
        return None, "unmapped"
    if len(hits) > 1 or len(bed.locations[name]) != 1:
        return None, "ambiguous"
    return hits[0], "assigned"


def duplicates(
    reference: str,
    bed_a: BedIndex,
    panels: Iterable[Panel],
    *,
    groups: Orthogroups | None = None,
    flank: int = 10,
    max_gap: int = 0,
) -> DuplicateResult:
    """One family per reference locus and target with >=2 distinct anchored partners."""
    if flank < 1 or max_gap < 0:
        raise ValueError("Use a positive flank and nonnegative maximum gap.")
    names: list[str] = []
    families = []
    genes: dict[str, dict[str, None]] = defaultdict(dict)
    matrix: dict[str, dict[str, MatrixCell]] = defaultdict(dict)
    for panel in panels:
        name = panel.species
        if not reference or not name or name == reference or name in names:
            raise FormatError(
                Diagnostic("E_PANEL", "Use distinct reference and target names.")
            )
        if (
            groups
            and groups.species
            and (reference not in groups.species or name not in groups.species)
        ):
            raise FormatError(
                Diagnostic("E_GROUPS", f"Missing reference or {name} column.")
            )
        names.append(name)
        # Input columns always denote separate namespaces, even with the same BED.
        try:
            idx = _GenomeIndex(panel.blocks, bed_a, replace(panel.bed), None)
        except FormatError as exc:
            d = exc.diagnostic
            raise FormatError(
                Diagnostic(d.code, f"{name} — {d.message}", d.line, d.block_id)
            ) from None
        assigned: dict[str, dict[tuple[str, str], list[float]]] = defaultdict(
            lambda: defaultdict(list)
        )
        for focal, hits in idx.partners.items():
            if focal[0] != "A" or (groups is None and len(hits) < 2):
                continue
            gene = idx.names[focal]
            group, ref_status = _lookup(groups, bed_a, reference, gene)
            if group:
                genes[group][gene] = None
            window = idx.window(focal, flank)
            # Group incident links by target sequence once for this reference.
            nearby: dict[str, list[tuple[int, int]]] = defaultdict(list)
            for key, dx in window.items():
                if dx:
                    for edge in idx.edges.get(key, ()):
                        partner = idx.rows[edge][1]
                        nearby[partner[1]].append((dx, partner[2]))
            copies = []
            for v in sorted(hits):
                _, seq, rank = v
                target = idx.names[v]
                right, status = _lookup(groups, panel.bed, name, target)
                if "ambiguous" in (status, ref_status):
                    membership = "ambiguous"
                elif "unmapped" in (status, ref_status):
                    membership = "unmapped"
                elif group:
                    membership = "shared" if group == right else "disjoint"
                else:
                    membership = "unchecked"
                links = {
                    (x, j - rank)
                    for x, j in nearby[seq]
                    if j != rank and abs(j - rank) <= flank
                }
                score = _score(
                    target,
                    seq,
                    len(window) - 1,
                    len(idx.window(v, flank)) - 1,
                    links,
                    None,
                )
                if group and membership == "shared":
                    scores = assigned[group][seq, target]
                    if score.score is not None:
                        scores.append(score.score)
                copies.append(
                    Copy(
                        rank,
                        min(flank, focal[2]),
                        min(flank, rank),
                        panel.bed.locations[target][seq].start,
                        membership,
                        score,
                        tuple(sorted(links)),
                    )
                )
            if len(copies) > 1:
                item = Family(name, focal[1], gene, group, tuple(copies), "", None, "")
                families.append(_assess(item, flank, max_gap))
        for group, targets in assigned.items():
            means = [fmean(v) for v in targets.values() if v]
            matrix[group][name] = MatrixCell(
                len(targets), len(means), fmean(means) if means else None
            )
    if not names:
        raise FormatError(Diagnostic("E_PANEL", "At least one target is required."))
    adjusted = _bh({j: f.p for j, f in enumerate(families) if f.p is not None})
    for j, q in adjusted.items():
        families[j] = replace(families[j], q=q)
    summary = DuplicateSummary(
        reference,
        tuple(names),
        flank,
        max_gap,
        len(families),
        sum(len(f.copies) for f in families),
        sum(len(f.matched) >= 2 for f in families),
        len(adjusted),
    )
    return DuplicateResult(
        summary, families, dict(matrix), {g: tuple(ids) for g, ids in genes.items()}
    )


def write_duplicates(
    result: DuplicateResult, out: TextIO, table: str = "copies"
) -> DuplicateSummary:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    if table == "matrix":
        w.writerow(
            "group species reference_loci anchored_copies scored_copies mean".split()
        )
        for group, refs in result.genes.items():
            for species in result.summary.species:
                cell = result.matrix.get(group, {}).get(species, MatrixCell(0, 0, None))
                w.writerow(
                    [group, species, len(refs), cell.copies, cell.scored, cell.mean]
                )
    elif table == "copies":
        w.writerow(
            "sequence gene group species copies eligible layout partner partner_sequence start membership focal_flanks partner_flanks distinct_links forward reverse order score best_gap covered exclusive shared test_status p q".split()
        )
        for f in result.families:
            eligible = f.matched
            for c in f.copies:
                s = c.score
                shared = only = None
                if len(eligible) == 2 and c in eligible:
                    a, b = eligible
                    shared = len(a.covered & b.covered)
                    only = len(c.covered) - shared
                w.writerow(
                    [
                        f.sequence,
                        f.gene,
                        f.group,
                        f.species,
                        len(f.copies),
                        len(eligible),
                        f.layout,
                        s.partner,
                        s.sequence,
                        c.start,
                        c.membership,
                        s.focal_flanks,
                        s.partner_flanks,
                        s.distinct_links,
                        s.forward,
                        s.reverse,
                        s.order,
                        s.score,
                        f.gap,
                        len(c.covered),
                        only,
                        shared,
                        f.test_status,
                        f.p,
                        f.q,
                    ]
                )
    else:
        raise ValueError("Choose copies or matrix.")
    return result.summary
