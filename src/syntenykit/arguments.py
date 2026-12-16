"""Shared definitions for help, argument parsing and offline discovery."""

import argparse
from decimal import Decimal, InvalidOperation
from typing import Any, NoReturn, get_args

from . import BlockFilter, __version__
from .plots import Kind


class UsageError(Exception):
    pass


class Parser(argparse.ArgumentParser):
    def error(self, message: str) -> NoReturn:
        raise UsageError(message)


def decimal_limit(token: str) -> Decimal:
    try:
        value = Decimal(token)
    except InvalidOperation:
        raise argparse.ArgumentTypeError("Expected a decimal number.") from None
    if not value.is_finite():
        raise argparse.ArgumentTypeError("Expected a finite number.")
    return value


SCORES = "Conservation TSV from --all-genes, optionally compressed, or - for stdin."
MANIFEST = "Comparison manifest TSV with reference, bed_a, species, bed_b, format and anchors columns. Paths relative to manifest."
BENCHMARKS = "Validation or method comparison JSONL, optionally gzip, or - for stdin."
COMMANDS = {
    "phylogeny": "Weight reference scores and reconstruct candidate ancestral adjacencies.",
    "duplicates": "Compare genomic context among alternative anchored copies.",
    "benchmark": "Plot existing validation or method comparison results.",
    "multispecies": "Score reference loci across targets with optional permutation tests.",
    "breakpoints": "Scan ordered anchor runs for candidate boundaries on side A.",
    "landscape": "Plot mean conservation in physical bins from an all-genes TSV.",
    "conservation": "Measure local gene order for one gene or all anchored loci.",
    "stack": "Stack ordered genome tracks with direct anchor ribbons.",
    "neighborhood": "Show a target gene and its anchored partner windows.",
    "validate": "Check block structure and count anchors.",
    "stats": "Summarize blocks, orientations and gene IDs.",
    "inspect": "List selected block headers and optionally their anchor rows.",
    "filter": "Extract complete matching blocks in the input format.",
    "export": "Export one TSV row per anchor, including source lines and header fields.",
    "plot": "Draw SVG block sizes, dot plots, links, circular maps or sequence matrices.",
    "annotate": "Join anchors to OrthoHMM or OrthoFinder memberships in TSV.",
    "network": "Write an undirected anchor network, components or species profiles.",
    "compare": "Compare two input files by unordered gene or group pairs.",
}
OptionMap = dict[str, dict[str, Any]]
COMMON: OptionMap = {
    "--format": dict(
        choices=["mcscanx", "jcvi", "tsv"],
        default="mcscanx",
        help="Input format. Default mcscanx. Use jcvi for .anchors and tsv for SyntenyKIT exports.",
    ),
    "--json": dict(
        action="store_true", help="Print one JSON response, including on failure."
    ),
    "--schema": dict(
        action="store_true", help="Print the response JSON Schema and exit."
    ),
}
FILTERS: OptionMap = {
    "--block-id": dict(
        type=int, action="append", help="Select a block ID. Repeat for alternatives."
    ),
    "--gene": dict(
        action="append",
        help="Keep blocks containing this gene in either column. Repeatable.",
    ),
    "--sequence": dict(
        action="append", help="Match a sequence label on either side. Repeatable."
    ),
    "--sequence-a": dict(help="Require this sequence on side A."),
    "--sequence-b": dict(help="Require this sequence on side B."),
    "--orientation": dict(
        choices=["plus", "minus", "unknown"], help="Match relative block orientation."
    ),
    "--min-anchors": dict(type=int, default=1, help="Minimum anchor count, inclusive."),
    "--max-anchors": dict(type=int, help="Maximum anchor count, inclusive."),
    "--min-score": dict(type=decimal_limit, help="Minimum block score, inclusive."),
    "--max-e-value": dict(type=decimal_limit, help="Maximum block E-value, inclusive."),
}
GROUPS: OptionMap = {
    "--groups": dict(
        metavar="FILE",
        help="OrthoHMM group list or OrthoFinder membership table. Required for annotate.",
    ),
    "--groups-format": dict(
        choices=["auto", "orthohmm", "orthofinder"],
        help="Membership dialect. Default auto.",
    ),
    "--species-a": dict(
        metavar="NAME", help="Restrict A membership hits to an OrthoFinder column."
    ),
    "--species-b": dict(
        metavar="NAME", help="Restrict B membership hits to an OrthoFinder column."
    ),
}
OUTPUTS = {
    "phylogeny",
    "duplicates",
    "benchmark",
    "multispecies",
    "breakpoints",
    "landscape",
    "conservation",
    "stack",
    "neighborhood",
    "filter",
    "export",
    "plot",
    "annotate",
    "network",
    "compare",
}
INPUT = "UTF-8 MCScanX .collinearity, JCVI .anchors or SyntenyKIT TSV, optionally gzip, or - for plain stdin"
INPUTS = {
    "phylogeny": MANIFEST,
    "duplicates": MANIFEST,
    "benchmark": BENCHMARKS,
    "multispecies": MANIFEST,
    "landscape": SCORES,
}
SCHEMA_VERSION = "1"


def options(name: str) -> OptionMap:
    flags: OptionMap = dict(COMMON)
    if name == "phylogeny":
        del flags["--format"]
        flags["--tree"] = dict(help="Rooted Newick tree.")
        flags["--tip-map"] = dict(
            help="Two-column TSV mapping tree names to manifest names."
        )
        flags["--orthogroups"] = dict(help="OrthoFinder membership TSV.")
        flags["--flank"] = dict(type=int, default=10, help="Genes on each side.")
        flags["--rate"] = dict(
            type=float, default=0.1, help="Symmetric change rate per branch unit."
        )
        flags["--cutoff"] = dict(
            type=float, default=0.8, help="Posterior threshold for consensus calls."
        )
        flags["--table"] = dict(
            choices=["genes", "adjacencies", "paths", "distance", "clades"],
            help="Output table (default genes).",
        )
        flags["--view"] = dict(
            choices=["heatmap", "ancestral", "changes", "distance"],
            help="Draw a figure.",
        )
        flags["--gene"] = dict(help="Center heatmap on a reference gene.")
        flags["--node"] = dict(help="Ancestor for paths (default root).")
        flags["--dpi"] = dict(type=int, help="PNG resolution.")
    if name == "duplicates":
        del flags["--format"]
        flags["--orthogroups"] = dict(
            metavar="FILE", help="OrthoFinder or OrthoHMM memberships."
        )
        flags["--table"] = dict(
            choices=["copies", "matrix"],
            default="copies",
            help="Select copy evidence or group summary.",
        )
        flags["--view"] = dict(
            choices=["ribbons", "comparison", "heatmap", "retention"],
            help="Draw an SVG instead of TSV.",
        )
        flags["--target"] = dict(
            help="Target species for ribbons, comparison or retention."
        )
        flags["--gene"] = dict(help="Reference gene for ribbons.")
        flags["--flank"] = dict(
            type=int, default=10, help="Genes on each side (default 10)."
        )
        flags["--max-gap"] = dict(
            type=int,
            default=0,
            help="Intervening genes allowed between tandem candidates.",
        )
        flags["--dpi"] = dict(type=int, help="PNG resolution.")

    if name == "benchmark":
        del flags["--format"]
        flags["--kind"] = dict(
            choices=["validation", "comparison"],
            default="validation",
            help="JSONL report type. Default validation.",
        )
        flags["--dpi"] = dict(type=int, help="PNG resolution. Default 300.")
    if name == "multispecies":
        del flags["--format"]
        flags["--view"] = dict(
            choices=["heatmap", "neighborhood", "null", "contrast"],
            help="Render a figure in place of TSV.",
        )
        flags["--gene"] = dict(
            help="Unique reference gene for heatmap or neighborhood."
        )
        flags["--target"] = dict(
            help="Target species to highlight in the contrast view."
        )
        flags["--dpi"] = dict(type=int, help="PNG resolution.")
        flags["--orthogroups"] = dict(
            metavar="FILE", help="OrthoFinder table or OrthoHMM memberships."
        )
        flags["--table"] = dict(
            choices=["genes", "groups", "evidence", "null"],
            default="genes",
            help="Select TSV output. Default genes.",
        )
        flags["--flank"] = dict(
            type=int, default=10, help="Genes per flank (default 10)."
        )
        flags["--threshold"] = dict(
            type=float, default=0.5, help="Support cutoff in (0,1]. Default 0.5."
        )
        flags["--permutations"] = dict(
            type=int,
            default=0,
            help="Chromosome and degree preserving shuffles. Default 0.",
        )
        flags["--stratum-size"] = dict(
            type=int,
            default=0,
            help="Shuffle within BED rank bins of this size. Zero uses entire chromosomes.",
        )
        flags["--seed"] = dict(
            type=int, default=0, help="Integer random seed. Default 0."
        )
    if name in ("breakpoints", "landscape"):
        flags["--bed-a"] = dict(help="BED for reference coordinates.")
        flags["--dpi"] = dict(type=int, help="PNG resolution.")
    if name == "breakpoints":
        flags["--bed-b"] = dict(help="Optional partner BED.")
        flags["--support"] = dict(
            type=int, default=4, help="Ordered pairs per flank (default 4, minimum 3)."
        )
        flags["--gap"] = dict(
            type=int, default=10, help="Maximum rank step within a flank (default 10)."
        )
        flags["--map"] = dict(
            metavar="SEQ", help="Draw a map of this reference sequence."
        )
        flags["--detail"] = dict(
            type=int,
            metavar="N",
            help="Draw evidence for candidate N, numbered from 1.",
        )
    if name == "landscape":
        del flags["--format"]
        flags["--table"] = dict(
            action="store_true", help="Write occupied bins and local score dips as TSV."
        )
        flags["--bin-size"] = dict(
            type=int, help="Bin width in bp. Default about 120 bins on longest track."
        )
        flags["--side"] = dict(
            default="A",
            choices=["A", "B"],
            help="Select TSV side. A includes shared AB.",
        )
    if name not in (
        "validate",
        "landscape",
        "multispecies",
        "benchmark",
        "duplicates",
        "phylogeny",
    ):
        flags.update(FILTERS)
    if name == "inspect":
        flags["--anchors"] = dict(action="store_true", help="Include all anchor rows.")
    if name == "network":
        flags["--table"] = dict(
            choices=["edges", "nodes", "components", "profiles", "graphml"],
            default="edges",
            help="Network output. Default edges.",
        )
        flags["--species-map"] = dict(
            metavar="TSV", help="Two-column gene_id and species TSV for profiles."
        )
    if name == "compare":
        flags["--other-format"] = dict(
            choices=COMMON["--format"]["choices"],
            help="Second input dialect. Defaults to --format.",
        )
        flags["--by"] = dict(
            choices=["gene", "group"],
            default="gene",
            help="Compare exact genes or uniquely assigned groups. Default gene.",
        )
    if name in ("plot", "annotate", "compare", "stack", "neighborhood", "conservation"):
        flags.update(GROUPS)
    if name in ("stack", "neighborhood", "conservation"):
        flags["--bed-a"] = dict(
            metavar="BED", help="Combined BED4+ or BED6 with strand."
        )
    if name in ("neighborhood", "conservation"):
        flags["--gene"] = dict(help="Focal anchor gene on either side.")
        flags["--flank"] = dict(
            type=int, default=10, help="Number of neighboring genes on each side."
        )
        flags["--bed-b"] = dict(help="Optional separate BED for B.")
    if name == "conservation":
        flags["--all-genes"] = dict(
            action="store_true",
            help="Score every anchored locus and partner in a TSV. Use instead of --gene.",
        )
    if name == "stack":
        flags["--track"] = dict(
            action="append",
            metavar="SEQ[,SEQ]",
            help="Ordered sequences in one genome. Repeat per track.",
        )
        flags["--label"] = dict(
            action="append", help="Track label. Repeat once per track."
        )
        flags["--color"] = dict(
            action="append", help="Quoted #RRGGBB. Repeat once per track."
        )
    if name == "plot":
        flags["--kind"] = dict(
            choices=list(get_args(Kind)),
            default="sizes",
            help="SVG figure type. Default sizes.",
        )
        flags["--bed-a"] = dict(
            metavar="BED",
            help="BED4+ for column A or both columns. Required for every kind except sizes.",
        )
        flags["--bed-b"] = dict(
            metavar="BED", help="Optional separate BED4+ for column B."
        )
    if name in ("stack", "neighborhood", "plot"):
        flags.update(
            {
                "--theme": dict(
                    choices=["default", "grayscale", "colorblind"],
                    default="default",
                    help="Figure palette.",
                ),
                "--palette": dict(
                    help="Comma-separated #RRGGBB colors. Quote the list."
                ),
                "--rename": dict(
                    action="append",
                    metavar="ID=LABEL",
                    help="Replace one exact visible label. Repeat for multiple IDs.",
                ),
                "--font": dict(help="Local font family."),
                "--title": dict(help="Custom figure title."),
                "--width-mm": dict(type=float, help="Page width in mm."),
                "--height-mm": dict(type=float, help="Page height in mm."),
                "--opacity": dict(
                    type=float, help="Ribbon or map link opacity from 0 to 1."
                ),
                "--dpi": dict(type=int, help="PNG resolution. Default 300."),
            }
        )
        if name != "plot":
            flags["--gene-gap"] = dict(
                type=float, help="Fraction of each gene slot left open (0 to 0.9)."
            )
    if name in OUTPUTS:
        flags["--output"] = dict(
            metavar="FILE",
            help="Write a new file (-o). PNG and PDF figures require the export extra."
            if name
            in (
                "stack",
                "plot",
                "neighborhood",
                "phylogeny",
                "duplicates",
                "benchmark",
                "multispecies",
                "breakpoints",
                "landscape",
            )
            else "Write a new file (-o). Default to stdout (-).",
        )
    return flags


def criteria(args: argparse.Namespace) -> BlockFilter:
    try:
        return BlockFilter(
            block_ids=tuple(args.block_id or ()),
            sequences=tuple(args.sequence or ()),
            genes=()
            if args.command in ("neighborhood", "conservation")
            else tuple(args.gene or ()),
            orientation=args.orientation,
            sequence_a=args.sequence_a,
            sequence_b=args.sequence_b,
            min_anchors=args.min_anchors,
            max_anchors=args.max_anchors,
            min_score=args.min_score,
            max_e_value=args.max_e_value,
        )
    except ValueError as exc:
        raise UsageError(str(exc)) from None


def parse(tokens: list[str]) -> argparse.Namespace:
    parser = Parser(prog="syntenykit", allow_abbrev=False, description=INPUT)
    parser.add_argument(
        "--version", action="version", version=f"syntenykit {__version__}"
    )
    parser.add_argument(
        "--describe", action="store_true", help="Print the JSON command catalogue."
    )
    commands = parser.add_subparsers(dest="command")
    # Requiring both paths on actual comparisons lets argparse accept options
    # between them. Only offline schema requests have no positional arguments.
    arity = "?" if "--schema" in tokens else None
    for name, purpose in COMMANDS.items():
        sub = commands.add_parser(
            name, help=purpose, description=purpose, allow_abbrev=False
        )
        sub.add_argument(
            "path",
            nargs=arity,
            help=INPUTS.get(name, INPUT),
        )
        if name == "compare":
            sub.add_argument(
                "other",
                nargs=arity,
                help="Second result file. The same block filters apply to both inputs.",
            )
        for flag, kwargs in options(name).items():
            names = ("-o", flag) if flag == "--output" else (flag,)
            sub.add_argument(*names, **kwargs)
    args = parser.parse_args(tokens)
    if args.describe and not args.command:
        return args
    if not args.command or args.describe:
        raise UsageError("Choose a command. See syntenykit --help.")
    if args.schema:
        if len(tokens) != 2:
            raise UsageError("Use --schema alone after the command.")
        return args
    if (
        args.command == "benchmark"
        and args.dpi is not None
        and not (args.output or "").lower().endswith(".png")
    ):
        raise UsageError("Use --dpi with a PNG path.")
    if args.command == "phylogeny":
        if not args.tree or not args.orthogroups:
            raise UsageError("Provide --tree and --orthogroups.")
        if (
            args.flank < 1
            or not 0.5 < args.cutoff <= 1
            or not 0 < args.rate < float("inf")
        ):
            raise UsageError("Use a positive flank and rate and cutoff in (0.5,1].")
        if args.view and args.table:
            raise UsageError("Choose a view or table.")
        if (args.gene and args.view != "heatmap") or (
            args.node and args.view != "ancestral"
        ):
            raise UsageError("Use --gene for heatmap or --node for ancestral.")
        if not args.view and (args.output or "").lower().endswith(
            (".svg", ".pdf", ".png")
        ):
            raise UsageError("Choose a view for figure output.")
        if args.dpi is not None and not (args.output or "").lower().endswith(".png"):
            raise UsageError("Use --dpi with PNG.")
    if args.command == "duplicates":
        if args.flank < 1 or args.max_gap < 0:
            raise UsageError("Use a positive flank and nonnegative maximum gap.")
        if (args.table == "matrix" or args.view == "heatmap") and not args.orthogroups:
            raise UsageError("Provide --orthogroups for a matrix or heatmap.")
        if args.view and args.table != "copies":
            raise UsageError("Choose a table or a figure.")
        if bool(args.gene) != (args.view == "ribbons"):
            raise UsageError("Use --gene with --view ribbons.")
        if bool(args.target) != (args.view in ("ribbons", "comparison", "retention")):
            raise UsageError("Use --target with ribbons, comparison or retention.")
        if not args.view and (args.output or "").lower().endswith(
            (".svg", ".pdf", ".png")
        ):
            raise UsageError("Choose a view for figure output.")
        if args.dpi is not None and not (args.output or "").lower().endswith(".png"):
            raise UsageError("Use --dpi with a PNG path.")
    if args.command == "multispecies":
        if bool(args.gene) != (args.view in ("heatmap", "neighborhood")):
            raise UsageError("Use --gene with --view heatmap or neighborhood.")
        if bool(args.target) != (args.view == "contrast"):
            raise UsageError("Use --target with --view contrast.")
        if args.view and args.table != "genes":
            raise UsageError("Choose a table or a figure.")
        if args.view == "null" and not args.permutations:
            raise UsageError("Use --permutations for --view null.")
        if args.view and args.view != "null" and args.permutations:
            raise UsageError("Only the null view uses permutations.")
        if not args.view and (args.output or "").lower().endswith(
            (".png", ".pdf", ".svg")
        ):
            raise UsageError("Select --view for figure output.")
        if args.dpi is not None and not (args.output or "").lower().endswith(".png"):
            raise UsageError("Use --dpi with a PNG path.")
        if (
            args.stratum_size < 0
            or args.stratum_size == 1
            or (args.stratum_size and not args.permutations)
        ):
            raise UsageError("Use --stratum-size >= 2 with --permutations or zero.")
        if not (args.flank > 0 and 0 < args.threshold <= 1 and args.permutations >= 0):
            raise UsageError(
                "Require flank >= 1, threshold in (0,1] and permutations >= 0."
            )
        if args.table == "groups" and not args.orthogroups:
            raise UsageError("Provide --orthogroups for the groups table.")
        if args.table == "null" and not args.permutations:
            raise UsageError("Set --permutations for the null table.")
        if args.table in ("groups", "evidence") and args.permutations:
            raise UsageError("Permutation output requires the genes or null table.")
    if args.command in ("landscape", "breakpoints"):
        if args.dpi is not None and not (args.output or "").lower().endswith(".png"):
            raise UsageError("Use --dpi with a PNG output path.")
        if args.command == "landscape":
            if args.table and (args.output or "").lower().endswith(
                (".svg", ".png", ".pdf")
            ):
                raise UsageError("Choose a TSV path for --table.")
            if args.bin_size is not None and not 1 <= args.bin_size <= 2**53:
                raise UsageError("Use a bin size from 1 to 2^53 bp.")
        else:
            if (
                args.support < 3
                or args.gap < 1
                or (args.detail is not None and args.detail < 1)
            ):
                raise UsageError("Use support >= 3, gap >= 1 and candidate >= 1.")
            if args.map == "" or (args.map and args.detail):
                raise UsageError("Select one map or detail view.")
            if not (args.map or args.detail) and (args.output or "").lower().endswith(
                (".png", ".pdf", ".svg")
            ):
                raise UsageError("Select --map or --detail for figure output.")
    if (
        args.command
        in ("stack", "neighborhood", "conservation", "landscape", "breakpoints")
        and not args.bed_a
    ):
        raise UsageError("Provide --bed-a.")
    if args.command == "stack":
        if len(args.track or []) < 2 or any(
            opt is not None and len(opt) != len(args.track)
            for opt in (args.label, args.color)
        ):
            raise UsageError(
                "Repeat --track at least twice. Supply labels and colors for every track or omit them."
            )
    if args.command in ("neighborhood", "conservation"):
        if args.flank < 0:
            raise UsageError("Provide a nonnegative --flank.")
        if args.command == "neighborhood":
            if not args.gene:
                raise UsageError("Provide --gene.")
        else:
            if (args.gene is not None) == args.all_genes or args.gene == "":
                raise UsageError("Provide either --gene ID or --all-genes.")
            if args.output is not None and not args.all_genes:
                raise UsageError("Use --output with --all-genes.")
    if args.command == "network" and (args.table == "profiles") != (
        args.species_map is not None
    ):
        raise UsageError("Use --table profiles together with --species-map.")
    if args.command == "compare":
        if (args.by == "group") != (args.groups is not None):
            raise UsageError("Use --by group together with --groups.")
    if args.command == "annotate" and args.groups is None:
        raise UsageError("Provide a membership table with --groups.")
    if (
        args.command
        in ("plot", "annotate", "compare", "stack", "neighborhood", "conservation")
        and not args.groups
        and (args.species_a or args.species_b or args.groups_format)
    ):
        raise UsageError("Membership options require --groups.")
    inputs = [
        getattr(args, key, None)
        for key in (
            "path",
            "other",
            "bed_a",
            "bed_b",
            "groups",
            "species_map",
            "tree",
            "tip_map",
            "orthogroups",
        )
    ]
    if "" in inputs or getattr(args, "output", None) == "":
        raise UsageError("Input and output paths must be nonempty.")
    if getattr(args, "output", None) == "-":
        args.output = None
    if inputs.count("-") > 1:
        raise UsageError("Standard input may be used only once.")
    if args.command == "plot":
        if args.kind not in ("links", "dotplot") and args.groups:
            raise UsageError("Use --kind links or dotplot with --groups.")
        if args.kind == "sizes" and (args.bed_a or args.bed_b):
            raise UsageError("BED coordinates require a coordinate plot.")
        if args.kind != "sizes" and not args.bed_a:
            raise UsageError("Coordinate plots require --bed-a.")
    if args.command in ("plot", "stack", "neighborhood"):
        if any("=" not in entry for entry in args.rename or []):
            raise UsageError("Use --rename ID=LABEL.")
        if args.dpi is not None and not (args.output or "").lower().endswith(".png"):
            raise UsageError("Use --dpi with a PNG output path.")
    return args


def examples(name: str) -> list[str]:
    if name == "phylogeny":
        return [
            "syntenykit phylogeny comparisons.tsv --tree species.nwk --orthogroups Orthogroups.tsv -o genes.tsv",
            "syntenykit phylogeny --schema",
        ]
    if name == "duplicates":
        return [
            "syntenykit duplicates comparisons.tsv --orthogroups Orthogroups.tsv -o duplicates.tsv",
            "syntenykit duplicates comparisons.tsv --view ribbons --target Beta --gene G1 -o links.svg",
            "syntenykit duplicates --schema",
        ]
    if name == "benchmark":
        return [
            "syntenykit benchmark docs/validation.jsonl -o validation.svg",
            "syntenykit benchmark docs/comparison.jsonl --kind comparison -o comparison.svg",
            "syntenykit benchmark --schema",
        ]
    if name == "multispecies":
        return [
            "syntenykit multispecies comparisons.tsv --orthogroups Orthogroups.tsv --output conservation.tsv",
            "syntenykit multispecies comparisons.tsv --permutations 999 --seed 2026 --json",
            "syntenykit multispecies --schema",
        ]
    if name == "landscape":
        return [
            "syntenykit landscape conservation.tsv --bed-a genes.bed -o landscape.svg",
            "syntenykit landscape --schema",
        ]
    extra = {
        "breakpoints": " --bed-a genes.bed",
        "conservation": " --gene A.2 --bed-a genes.bed",
        "neighborhood": " --gene A.2 --bed-a genes.bed",
        "stack": " --bed-a genes.bed --track aa1 --track bb1 --track bb2",
        "annotate": " --groups Orthogroups.tsv",
        "compare": " other.anchors --other-format jcvi",
    }.get(name, "")
    return [
        f"syntenykit {name} results.collinearity.gz{extra}",
        f"syntenykit {name} -{extra} --json < results.collinearity",
        *(
            [
                "syntenykit conservation results.collinearity --bed-a genes.bed --all-genes -o conservation.tsv"
            ]
            if name == "conservation"
            else []
        ),
        f"syntenykit {name} --schema",
    ]


def describe() -> dict[str, object]:
    return {
        "tool_version": __version__,
        "schema_version": SCHEMA_VERSION,
        "flags": ["--help", "--version", "--describe"],
        "exit_codes": {
            "0": "valid or informational",
            "1": "invalid content",
            "2": "usage error",
            "3": "I/O or gzip failure",
        },
        "commands": {
            name: {
                "purpose": purpose,
                "input": INPUTS.get(name, INPUT),
                "positionals": ["path", "other"] if name == "compare" else ["path"],
                "required_flags": {
                    "phylogeny": ["--tree", "--orthogroups"],
                    "landscape": ["--bed-a"],
                    "breakpoints": ["--bed-a"],
                    "stack": ["--track", "--bed-a"],
                    "conservation": ["--bed-a"],
                    "neighborhood": ["--gene", "--bed-a"],
                    "annotate": ["--groups"],
                }.get(name, []),
                "choices": {
                    flag: attrs["choices"]
                    for flag, attrs in options(name).items()
                    if "choices" in attrs
                },
                "writes_file": name in OUTPUTS,
                **(
                    {"exactly_one_of": ["--gene", "--all-genes"]}
                    if name == "conservation"
                    else {}
                ),
                "flags": {flag: attrs["help"] for flag, attrs in options(name).items()},
                "examples": examples(name),
            }
            for name, purpose in COMMANDS.items()
        },
    }
