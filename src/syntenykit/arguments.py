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


COMMANDS = {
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
OUTPUTS = {"filter", "export", "plot", "annotate", "network", "compare"}
INPUT = "UTF-8 MCScanX .collinearity, JCVI .anchors or SyntenyKIT TSV, optionally gzip, or - for plain stdin"
SCHEMA_VERSION = "1"


def options(name: str) -> OptionMap:
    flags: OptionMap = dict(COMMON)
    if name != "validate":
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
    if name in ("plot", "annotate", "compare"):
        flags.update(GROUPS)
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
    if name in OUTPUTS:
        flags["--output"] = dict(
            metavar="FILE", help="Write a new file (-o). Default to stdout (-)."
        )
    return flags


def criteria(args: argparse.Namespace) -> BlockFilter:
    try:
        return BlockFilter(
            block_ids=tuple(args.block_id or ()),
            sequences=tuple(args.sequence or ()),
            genes=tuple(args.gene or ()),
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
        sub.add_argument("path", nargs=arity, help=INPUT)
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
        args.command in ("plot", "annotate", "compare")
        and not args.groups
        and (args.species_a or args.species_b or args.groups_format)
    ):
        raise UsageError("Membership options require --groups.")
    inputs = [
        getattr(args, key, None)
        for key in ("path", "other", "bed_a", "bed_b", "groups", "species_map")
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
    return args


def examples(name: str) -> list[str]:
    extra = {
        "annotate": " --groups Orthogroups.tsv",
        "compare": " other.anchors --other-format jcvi",
    }.get(name, "")
    return [
        f"syntenykit {name} results.collinearity.gz{extra}",
        f"syntenykit {name} -{extra} --json < results.collinearity",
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
                "input": INPUT,
                "positionals": ["path", "other"] if name == "compare" else ["path"],
                "required_flags": ["--groups"] if name == "annotate" else [],
                "choices": {
                    flag: attrs["choices"]
                    for flag, attrs in options(name).items()
                    if "choices" in attrs
                },
                "writes_file": name in OUTPUTS,
                "flags": {flag: attrs["help"] for flag, attrs in options(name).items()},
                "examples": examples(name),
            }
            for name, purpose in COMMANDS.items()
        },
    }
