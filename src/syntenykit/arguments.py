"""Shared definitions for help, argument parsing and offline discovery."""

import argparse
from decimal import Decimal, InvalidOperation
from typing import NoReturn

from . import BlockFilter, __version__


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
    "annotate": "Join anchors to OrthoHMM or OrthoFinder memberships and report all candidates in TSV.",
    "plot": "Draw a block-size distribution, anchor dot plot or synteny links as SVG.",
    "validate": "Check block structure and count anchors.",
    "stats": "Summarize blocks, orientations and gene IDs.",
    "inspect": "List selected block headers and optionally their anchor rows.",
    "filter": "Extract complete matching blocks in the input format.",
    "export": "Export one TSV row per anchor, including source lines and header fields.",
}
COMMON: dict[str, dict] = {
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
FILTERS: dict[str, dict] = {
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
GROUPS: dict[str, dict] = {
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
OUTPUTS = {"filter", "export", "plot", "annotate"}
INPUT = "UTF-8 MCScanX .collinearity, JCVI .anchors or SyntenyKIT TSV, optionally gzip, or - for plain stdin"
SCHEMA_VERSION = "1"


def options(name: str) -> dict:
    flags: dict[str, dict] = dict(COMMON)
    if name != "validate":
        flags.update(FILTERS)
    if name == "inspect":
        flags["--anchors"] = dict(action="store_true", help="Include all anchor rows.")
    if name in ("plot", "annotate"):
        flags.update(GROUPS)
    if name == "plot":
        flags["--kind"] = dict(
            choices=["sizes", "dotplot", "links"],
            default="sizes",
            help="SVG figure type. Default sizes.",
        )
        flags["--bed-a"] = dict(
            metavar="BED",
            help="BED4+ for column A or both columns. Required for links and dotplot.",
        )
        flags["--bed-b"] = dict(
            metavar="BED", help="Optional separate BED4+ for column B."
        )
    if name in OUTPUTS:
        flags["--output"] = dict(
            metavar="FILE", help="Write a new file (-o). Default to stdout."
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
    for name, purpose in COMMANDS.items():
        sub = commands.add_parser(
            name, help=purpose, description=purpose, allow_abbrev=False
        )
        sub.add_argument("path", nargs="?", help=INPUT)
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
    if args.path is None:
        raise UsageError("Provide an input path or - for stdin.")
    if args.command == "annotate" and args.groups is None:
        raise UsageError("Provide a membership table with --groups.")
    if (
        args.command in ("plot", "annotate")
        and not args.groups
        and (args.species_a or args.species_b or args.groups_format)
    ):
        raise UsageError("Membership options require --groups.")
    inputs = [getattr(args, key, None) for key in ("path", "bed_a", "bed_b", "groups")]
    if inputs.count("-") > 1:
        raise UsageError("Standard input may be used only once.")
    if args.command == "plot":
        if args.kind == "sizes" and args.groups:
            raise UsageError("Use --kind links or dotplot with --groups.")
        if args.kind == "sizes" and (args.bed_a or args.bed_b):
            raise UsageError("Use --kind links or dotplot with BED coordinates.")
        if args.kind != "sizes" and not args.bed_a:
            raise UsageError("Coordinate plots require --bed-a.")
    return args


def examples(name: str) -> list[str]:
    extra = " --groups Orthogroups.tsv" if name == "annotate" else ""
    return [
        f"syntenykit {name} results.collinearity.gz{extra}",
        f"syntenykit {name} -{extra} --json < results.collinearity",
        f"syntenykit {name} --schema",
    ]


def describe() -> dict:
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
                "flags": {flag: attrs["help"] for flag, attrs in options(name).items()},
                "examples": examples(name),
            }
            for name, purpose in COMMANDS.items()
        },
    }
