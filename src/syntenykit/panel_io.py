"""Local manifest handling for the multispecies command."""

from pathlib import Path
from typing import Iterable, Iterator, TextIO, cast
from .multi_plots import heatmap, neighborhood_plot, null_plot, contrast_map
from .bed import read_bed, BedIndex
from .formats import InputFormat, iter_blocks
from .groups import Orthogroups
from .io import read_lines
from .model import FormatError, Diagnostic
from .multi import MultiSummary, Panel, multispecies, write_multispecies
from .tsv import fields

COLUMNS = ["reference", "bed_a", "species", "bed_b", "format", "anchors"]


def run_manifest(
    lines: Iterable[str],
    path: str,
    out: TextIO,
    *,
    table: str,
    view: str | None,
    gene: str,
    target_name: str,
    groups: Orthogroups | None,
    flank: int,
    threshold: float,
    permutations: int,
    seed: int,
    stratum_size: int,
) -> MultiSummary:
    reference, bed, panels, beds = read_manifest(
        lines, path, keep_beds=view == "neighborhood"
    )
    result = multispecies(
        reference,
        bed,
        panels,
        groups=groups,
        flank=flank,
        threshold=threshold,
        permutations=permutations,
        seed=seed,
        stratum_size=stratum_size,
    )
    if view == "heatmap":
        out.write(heatmap(result, gene))
    elif view == "neighborhood":
        out.write(neighborhood_plot(result, gene, beds))
    elif view == "null":
        out.write(null_plot(result))
    elif view == "contrast":
        out.write(contrast_map(result, target_name))
    else:
        return write_multispecies(result, out, table)
    return result.summary


def read_manifest(
    lines: Iterable[str], path: str, *, keep_beds: bool = False
) -> tuple[str, BedIndex, Iterator[Panel], dict[str, BedIndex]]:
    stream = iter(lines)
    if fields(next(stream, ""), 1, "E_MANIFEST") != COLUMNS:
        raise FormatError(
            Diagnostic("E_MANIFEST", "Expected columns " + ", ".join(COLUMNS) + ".", 1)
        )
    root = Path(path).parent
    rows: list[list[str]] = []
    names = set()
    for i, line in enumerate(stream, 2):
        row = fields(line, i, "E_MANIFEST")
        if len(row) != 6 or any(
            not s.strip() or s != s.strip() or "\x00" in s or s == "-" for s in row
        ):
            raise FormatError(
                Diagnostic(
                    "E_MANIFEST",
                    "Expected six nonempty fields and local file paths.",
                    i,
                )
            )
        ref, a, name, b, fmt, data = row
        if rows and row[:2] != rows[0][:2]:
            raise FormatError(
                Diagnostic("E_MANIFEST", "Reference and reference BED must agree.", i)
            )
        if name == ref or name in names or "|" in name:
            raise FormatError(
                Diagnostic("E_MANIFEST", "Use distinct target names without pipes.", i)
            )
        if fmt not in ("jcvi", "mcscanx", "tsv"):
            raise FormatError(
                Diagnostic("E_MANIFEST", "Choose mcscanx, jcvi or tsv.", i)
            )
        names.add(name)
        rows.append(row)
    if not rows:
        raise FormatError(
            Diagnostic("E_MANIFEST", "Include at least one target species.")
        )

    beds: dict[str, BedIndex] = {}

    def panels() -> Iterator[Panel]:
        for _, _, name, b, fmt, data in rows:
            try:
                with read_lines(str(root / b)) as source:
                    target = read_bed(source)
                if keep_beds:
                    beds[name] = target
                with read_lines(str(root / data)) as source:
                    yield Panel(
                        name, target, iter_blocks(source, format=cast(InputFormat, fmt))
                    )
            except FormatError as exc:
                d = exc.diagnostic
                raise FormatError(
                    Diagnostic(d.code, f"{name} — {d.message}", d.line, d.block_id)
                ) from None

    with read_lines(str(root / rows[0][1])) as source:
        bed = read_bed(source)
    return rows[0][0], bed, panels(), beds
