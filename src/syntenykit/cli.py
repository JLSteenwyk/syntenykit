"""Command-line interface shared by the installed script and python -m."""

import argparse
import gzip
import json
import sys
import zlib
from dataclasses import asdict
from importlib.resources import files
from tempfile import SpooledTemporaryFile
from typing import Iterable, Iterator, Sequence, TextIO, cast

from . import (
    BedIndex,
    Block,
    Comparison,
    Conservation,
    Diagnostic,
    FormatError,
    Inspection,
    Stats,
    Validation,
    __version__,
    annotate,
    build_network,
    compare,
    conservation,
    export_tsv,
    filter_blocks,
    inspect_blocks,
    iter_blocks,
    plot,
    read_bed,
    read_orthogroups,
    read_species_map,
    summarize,
    validate,
    write_collinearity,
    write_conservation,
    write_jcvi,
    write_network,
)
from .arguments import (
    COMMANDS,
    OUTPUTS,
    SCHEMA_VERSION,
    UsageError,
    criteria,
    describe,
    parse,
)
from .boundaries import breakpoints, write_boundaries
from .boundary_plots import boundary_map, detail
from .landscape import Landscape, landscape
from .benchmark import Benchmark, benchmark
from .multi import MultiSummary
from .panel_io import run_manifest, read_manifest
from .phylogeny import PhyloSummary, phylogeny, write_phylogeny
from .tree import parse_newick
from .phylo_plots import phylo_plot
from .duplicates import DuplicateSummary, duplicates, write_duplicates
from .duplicate_plots import copy_ribbons, copy_comparison, copy_heatmap, retention_plot
from .io import read_lines, write_output
from .publication import FigureStyle, export_figure
from .svg import PALETTE
from .tracks import Track, neighborhood, stack


def _json(
    command: str | None,
    data: dict[str, object] | None,
    warnings: tuple[Diagnostic, ...] = (),
    error: Diagnostic | None = None,
) -> None:
    print(
        json.dumps(
            {
                "schema_version": SCHEMA_VERSION,
                "tool_version": __version__,
                "command": command,
                "ok": error is None,
                "data": data,
                "warnings": [asdict(w) for w in warnings],
                "errors": [asdict(error)] if error else [],
            }
        )
    )


def _data(
    result: Validation
    | Comparison
    | Landscape
    | MultiSummary
    | Benchmark
    | PhyloSummary
    | DuplicateSummary,
) -> dict[str, object]:
    data = asdict(result)
    if isinstance(result, Stats) and result.unknown_blocks:
        data["unknown_blocks"] = result.unknown_blocks
    return data


def _print_text(text: str) -> None:
    """Keep IDs intact on redirected stdout even under a legacy locale."""
    if hasattr(sys.stdout, "buffer"):
        sys.stdout.buffer.write((text + "\n").encode("utf-8"))
    else:
        print(text)


def _human(result: Validation | Comparison) -> None:
    if isinstance(result, Conservation):
        for row in result.partners:
            score = "undefined" if row.score is None else f"{row.score:.3f}"
            _print_text(
                f"{result.gene} ↔ {row.partner} ({row.sequence})  score={score}  {row.order}  forward={row.forward}  reverse={row.reverse}  flanks={row.focal_flanks}/{row.partner_flanks}"
            )
    elif isinstance(result, Inspection):
        for record in result.records:
            h = record.header
            label = f"Block {h.block_id} (line {h.line})"
            if h.orientation is None:
                _print_text(f"{label}  orientation unknown  N={h.n}")
            else:
                _print_text(
                    f"{label}  {h.sequence_a} & {h.sequence_b}  {h.orientation}  "
                    f"N={h.n}  score={h.score}  e_value={h.e_value}"
                )
            for anchor in record.anchors or ():
                _print_text(
                    f"  {anchor.index}\t{anchor.gene_a}\t{anchor.gene_b}\t{anchor.value}\tline {anchor.line}"
                )
    else:
        _print_text(
            ", ".join(
                f"{key.replace('_', ' ')}={value if value is not None else 'n/a'}"
                for key, value in _data(result).items()
            )
        )


def _analyze(
    args: argparse.Namespace, blocks: Iterable[Block], out: TextIO
) -> Validation | Comparison:
    groups = None
    if (
        args.command
        in ("plot", "annotate", "compare", "stack", "neighborhood", "conservation")
        and args.groups
    ):
        with read_lines(args.groups) as lines:
            membership = read_orthogroups(lines, format=args.groups_format or "auto")
        try:
            groups = membership.for_species(args.species_a, args.species_b)
        except ValueError as exc:
            raise UsageError(str(exc)) from None
    if args.command == "network":
        species = None
        if args.species_map is not None:
            with read_lines(args.species_map) as lines:
                species = read_species_map(lines)
        return write_network(
            build_network(blocks), out, table=args.table, species=species
        )
    if args.command == "compare":
        with read_lines(args.other) as lines:
            second = iter_blocks(lines, format=args.other_format or args.format)
            return compare(
                blocks, filter_blocks(second, criteria(args)), out, groups=groups
            )
    if args.command == "annotate":
        assert groups is not None
        return annotate(blocks, groups, out)
    if args.command in ("plot", "stack", "neighborhood", "conservation"):
        if args.command != "conservation":
            try:
                style = FigureStyle(
                    theme=args.theme,
                    palette=tuple(args.palette.split(","))
                    if args.palette is not None
                    else (),
                    labels=tuple(
                        (pair.partition("=")[0], pair.partition("=")[2])
                        for pair in args.rename or ()
                    ),
                    font=args.font,
                    title=args.title,
                    width_mm=args.width_mm,
                    height_mm=args.height_mm,
                    opacity=args.opacity,
                    gene_gap=getattr(args, "gene_gap", None),
                )
            except ValueError as exc:
                raise UsageError(str(exc)) from None

        def load_bed(path: str | None) -> BedIndex | None:
            if path is None:
                return None
            with read_lines(path) as lines:
                return read_bed(lines)

        if args.command in ("stack", "neighborhood", "conservation"):
            bed = load_bed(args.bed_a)
            assert bed is not None
            try:
                if args.command == "stack":
                    tracks = [
                        Track(
                            args.label[i] if args.label else seq,
                            tuple(seq.split(",")),
                            args.color[i] if args.color else PALETTE[i % len(PALETTE)],
                        )
                        for i, seq in enumerate(args.track)
                    ]
                    return stack(
                        blocks,
                        out,
                        bed_a=bed,
                        tracks=tracks,
                        groups=groups,
                        style=style,
                    )
                if args.command == "conservation":
                    if args.all_genes:
                        return write_conservation(
                            blocks,
                            out,
                            bed_a=bed,
                            bed_b=load_bed(args.bed_b),
                            flank=args.flank,
                            groups=groups,
                        )
                    return conservation(
                        blocks,
                        bed_a=bed,
                        bed_b=load_bed(args.bed_b),
                        gene=args.gene,
                        flank=args.flank,
                        groups=groups,
                    )
                return neighborhood(
                    blocks,
                    out,
                    style=style,
                    bed_a=bed,
                    bed_b=load_bed(args.bed_b),
                    gene=args.gene,
                    flank=args.flank,
                    groups=groups,
                )
            except FormatError:
                raise
            except ValueError as exc:
                raise UsageError(str(exc)) from None
        return plot(
            blocks,
            out,
            kind=args.kind,
            style=style,
            groups=groups,
            bed_a=load_bed(args.bed_a),
            bed_b=load_bed(args.bed_b),
        )
    if args.command == "stats":
        return summarize(blocks)
    if args.command == "inspect":
        return inspect_blocks(blocks, include_anchors=args.anchors)
    if args.command == "export":
        return export_tsv(blocks, out)
    if args.command == "filter":
        if args.format == "tsv":
            return export_tsv(blocks, out)
        if args.format == "jcvi":
            return write_jcvi(blocks, out)
        return write_collinearity(blocks, out)
    raise AssertionError(args.command)


def _execute(args: argparse.Namespace, staged: TextIO) -> None:
    seen = False

    def source(lines: Iterable[str]) -> Iterator[Block]:
        nonlocal seen
        for block in iter_blocks(lines, format=args.format):
            seen = True
            yield block

    result: (
        Validation
        | Comparison
        | Landscape
        | MultiSummary
        | Benchmark
        | PhyloSummary
        | DuplicateSummary
    )
    selected = (
        criteria(args)
        if args.command
        not in (
            "validate",
            "landscape",
            "multispecies",
            "benchmark",
            "duplicates",
            "phylogeny",
        )
        else None
    )
    with read_lines(args.path) as lines:
        if args.command == "phylogeny":
            aliases = {}
            if args.tip_map:
                with read_lines(args.tip_map) as rows:
                    for i, line in enumerate(rows, 1):
                        fields = line.rstrip("\r\n").split("\t")
                        if len(fields) != 2 or not all(fields) or fields[0] in aliases:
                            raise FormatError(
                                Diagnostic(
                                    "E_TIP_MAP",
                                    "Expected unique tree names and manifest names.",
                                    i,
                                )
                            )
                        aliases[fields[0]] = fields[1]
            with read_lines(args.tree) as rows:
                tree = parse_newick("".join(rows), aliases=aliases)
            with read_lines(args.orthogroups) as rows:
                groups = read_orthogroups(rows)
            ref, bed, panels, _ = read_manifest(lines, args.path)
            try:
                analysis = phylogeny(
                    ref,
                    bed,
                    panels,
                    tree=tree,
                    groups=groups,
                    flank=args.flank,
                    rate=args.rate,
                    cutoff=args.cutoff,
                )
                result = analysis.summary
                if args.view:
                    staged.write(phylo_plot(analysis, args.view, args.gene, args.node))
                else:
                    write_phylogeny(analysis, staged, args.table or "genes")
            except FormatError:
                raise
            except ValueError as exc:
                raise UsageError(str(exc)) from None
        elif args.command == "duplicates":
            groups = None
            if args.orthogroups:
                with read_lines(args.orthogroups) as rows:
                    groups = read_orthogroups(rows)
            ref, bed, panels, _ = read_manifest(lines, args.path)
            data_set = duplicates(
                ref, bed, panels, groups=groups, flank=args.flank, max_gap=args.max_gap
            )
            result = data_set.summary
            if args.view == "ribbons":
                staged.write(copy_ribbons(data_set, args.target, args.gene))
            elif args.view == "comparison":
                staged.write(copy_comparison(data_set, args.target))
            elif args.view == "heatmap":
                staged.write(copy_heatmap(data_set))
            elif args.view == "retention":
                staged.write(retention_plot(data_set, args.target))
            else:
                write_duplicates(data_set, staged, args.table)
        elif args.command == "benchmark":
            result, rendered = benchmark(lines, kind=args.kind)
            staged.write(rendered)
        elif args.command == "multispecies":
            groups = None
            if args.orthogroups:
                with read_lines(args.orthogroups) as rows:
                    groups = read_orthogroups(rows)
            result = run_manifest(
                lines,
                args.path,
                staged,
                table=args.table,
                groups=groups,
                flank=args.flank,
                threshold=args.threshold,
                permutations=args.permutations,
                seed=args.seed,
                stratum_size=args.stratum_size,
                view=args.view,
                gene=args.gene,
                target_name=args.target,
            )
        elif args.command in ("landscape", "breakpoints"):
            with read_lines(args.bed_a) as stream:
                bed = read_bed(stream)
            if args.command == "landscape":
                result, rendered = landscape(
                    lines,
                    bed_a=bed,
                    bin_size=args.bin_size,
                    side=args.side,
                    table=args.table,
                )
                staged.write(rendered)
            else:
                assert selected is not None
                other = None
                if args.bed_b:
                    with read_lines(args.bed_b) as stream:
                        other = read_bed(stream)
                scan = breakpoints(
                    filter_blocks(source(lines), selected),
                    bed_a=bed,
                    bed_b=other,
                    support=args.support,
                    gap=args.gap,
                )
                result = scan.summary
                if args.map:
                    staged.write(boundary_map(scan, args.map))
                elif args.detail:
                    staged.write(detail(scan, args.detail))
                else:
                    write_boundaries(scan, staged)
        elif selected is None:
            result = validate(lines, format=args.format)
        else:
            result = _analyze(args, filter_blocks(source(lines), selected), staged)
    warnings = result.warnings
    if seen and isinstance(result, Validation) and not result.blocks:
        warnings = (Diagnostic("W_NO_MATCHES", "No blocks matched the filters."),)

    data = _data(result) if args.json else {}
    artifact = args.command in OUTPUTS and not isinstance(result, Conservation)
    if artifact:
        has_output = staged.tell() != 0
        staged.seek(0)
        if args.json and args.output is None:
            data["content"] = staged.read()
        else:
            if has_output:
                if args.command in (
                    "stack",
                    "plot",
                    "neighborhood",
                    "benchmark",
                    "phylogeny",
                    "duplicates",
                    "multispecies",
                    "landscape",
                    "breakpoints",
                ) and (args.output or "").lower().endswith((".png", ".pdf")):
                    try:
                        image = export_figure(
                            staged.read(),
                            "png" if args.output.lower().endswith(".png") else "pdf",
                            dpi=args.dpi if args.dpi is not None else 300,
                        )
                    except ValueError as exc:
                        raise UsageError(str(exc)) from None
                    with open(args.output, "xb") as dest:
                        dest.write(image)
                else:
                    write_output(staged, args.output)
            data["content"] = None
    if args.json:
        _json(args.command, data, warnings)
    else:
        for warning in warnings:
            print(f"{warning.code}: {warning.message}", file=sys.stderr)
        if not artifact and not isinstance(
            result, (Landscape, MultiSummary, Benchmark, PhyloSummary, DuplicateSummary)
        ):
            _human(result)


def main(argv: Sequence[str] | None = None) -> int:
    tokens = list(sys.argv[1:] if argv is None else argv)
    command = tokens[0] if tokens and tokens[0] in COMMANDS else None
    try:
        args = parse(tokens)
        if args.describe:
            print(json.dumps(describe()))
        elif args.schema:
            schema = (
                files("syntenykit").joinpath("schemas").joinpath(f"{args.command}.json")
            )
            print(schema.read_text(encoding="utf-8"), end="")
        else:
            with SpooledTemporaryFile(
                max_size=2**20, mode="w+t", encoding="utf-8", newline=""
            ) as staged:
                _execute(args, cast(TextIO, staged))
        return 0
    except UsageError as exc:
        status, error = 2, Diagnostic("E_USAGE", str(exc))
    except FormatError as exc:
        status, error = 1, exc.diagnostic
    except (gzip.BadGzipFile, EOFError, zlib.error):
        status, error = 3, Diagnostic("E_GZIP", "Invalid or incomplete gzip input.")
    except FileExistsError:
        status, error = (
            3,
            Diagnostic("E_EXISTS", "Output already exists. Choose a new file."),
        )
    except OSError:
        status, error = 3, Diagnostic("E_IO", "Could not read input or write output.")
    if "--json" in tokens:
        _json(command, None, error=error)
    else:
        location = f" at line {error.line}" if error.line else ""
        print(f"{error.code}{location}: {error.message}", file=sys.stderr)
    return status
