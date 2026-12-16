"""Command-line interface shared by the installed script and python -m."""

import argparse
import gzip
import json
import sys
import zlib
from contextlib import contextmanager
from dataclasses import asdict
from importlib.resources import files
from typing import BinaryIO, Iterator, Sequence

from . import Diagnostic, FormatError, __version__, stats, validate

COMMANDS = {
    "validate": ("Check block structure and count anchors.", validate),
    "stats": ("Validate and summarize blocks, orientations and gene IDs.", stats),
}
FLAGS = {
    "--json": "Print one JSON response, including on failure.",
    "--schema": "Print the response JSON Schema and exit.",
}
INPUT = "UTF-8 MCScanX .collinearity file, gzip file, or - for uncompressed stdin"
SCHEMA_VERSION = "1"


class UsageError(Exception):
    pass


class Parser(argparse.ArgumentParser):
    def error(self, message: str) -> None:
        raise UsageError(message)


def _parser() -> Parser:
    parser = Parser(prog="syntenykit", allow_abbrev=False, description=INPUT)
    parser.add_argument(
        "--version", action="version", version=f"syntenykit {__version__}"
    )
    parser.add_argument(
        "--describe", action="store_true", help="Print the JSON command catalogue."
    )
    commands = parser.add_subparsers(dest="command")
    for name, (purpose, _) in COMMANDS.items():
        sub = commands.add_parser(
            name, help=purpose, description=purpose, allow_abbrev=False
        )
        sub.add_argument("path", nargs="?", help=INPUT)
        for flag, help_text in FLAGS.items():
            sub.add_argument(flag, action="store_true", help=help_text)
    return parser


def _describe() -> dict:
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
                "flags": FLAGS,
                "examples": [
                    f"syntenykit {name} results.collinearity.gz",
                    f"syntenykit {name} - --json < results.collinearity",
                    f"syntenykit {name} --schema",
                ],
            }
            for name, (purpose, _) in COMMANDS.items()
        },
    }


@contextmanager
def _open(path: str) -> Iterator[BinaryIO]:
    if path == "-":
        yield sys.stdin.buffer
        return
    with open(path, "rb") as raw:
        magic = raw.peek(2)[:2]
        if magic == b"\x1f\x8b" or path.lower().endswith(".gz"):
            if not magic:
                raise gzip.BadGzipFile("Missing gzip header")
            with gzip.GzipFile(fileobj=raw, mode="rb") as stream:
                yield stream
        else:
            yield raw


def _lines(stream: BinaryIO) -> Iterator[str]:
    for number, line in enumerate(stream, 1):
        try:
            yield line.decode("utf-8")
        except UnicodeDecodeError:
            raise FormatError(
                Diagnostic("E_ENCODING", "Expected UTF-8 text.", number)
            ) from None


def _render(
    command: str | None, machine: bool, result=None, error: Diagnostic | None = None
) -> None:
    warnings = result.warnings if result else ()
    data = asdict(result) if result else None
    if machine:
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
    elif error:
        location = f" at line {error.line}" if error.line else ""
        print(f"{error.code}{location}: {error.message}", file=sys.stderr)
    else:
        for warning in warnings:
            print(f"{warning.code}: {warning.message}", file=sys.stderr)
        print(
            ", ".join(
                f"{key.replace('_', ' ')}={value if value is not None else 'n/a'}"
                for key, value in data.items()
            )
        )


def main(argv: Sequence[str] | None = None) -> int:
    tokens = list(sys.argv[1:] if argv is None else argv)
    machine = "--json" in tokens
    command = tokens[0] if tokens and tokens[0] in COMMANDS else None
    try:
        args = _parser().parse_args(tokens)
        if args.describe and not args.command:
            print(json.dumps(_describe()))
            return 0
        if not args.command or args.describe:
            raise UsageError("Choose validate or stats. See syntenykit --help.")
        command = args.command
        if args.schema:
            if args.path is not None or args.json:
                raise UsageError("Use --schema alone after the command.")
            schema = files("syntenykit").joinpath("schemas", f"{command}.json")
            print(schema.read_text(encoding="utf-8"), end="")
            return 0
        if args.path is None:
            raise UsageError("Provide an input path or - for stdin.")
        with _open(args.path) as stream:
            result = COMMANDS[command][1](_lines(stream))
    except UsageError as exc:
        status = 2
        error = Diagnostic("E_USAGE", str(exc))
    except FormatError as exc:
        status, error = 1, exc.diagnostic
    except (gzip.BadGzipFile, EOFError, zlib.error):
        status, error = 3, Diagnostic("E_GZIP", "Invalid or incomplete gzip input.")
    except OSError:
        status, error = 3, Diagnostic("E_IO", "Could not open or read the input.")
    else:
        _render(command, args.json, result=result)
        return 0
    _render(command, machine, error=error)
    return status
