"""Inspect and analyse existing synteny results offline."""

from importlib.metadata import version

from .bed import BedIndex, Interval, read_bed
from .blocks import (
    BlockFilter,
    InspectedBlock,
    Inspection,
    export_tsv,
    filter_blocks,
    inspect_blocks,
    write_collinearity,
)
from .mcscanx import iter_blocks
from .model import Anchor, Block, Diagnostic, FormatError, Header, Stats, Validation
from .plots import PlotSummary, plot
from .summary import stats, summarize, validate

__version__ = version("syntenykit")
__all__ = [
    "BedIndex",
    "Interval",
    "read_bed",
    "PlotSummary",
    "plot",
    "Anchor",
    "Block",
    "Diagnostic",
    "FormatError",
    "Header",
    "Stats",
    "Validation",
    "iter_blocks",
    "stats",
    "validate",
    "summarize",
    "BlockFilter",
    "Inspection",
    "InspectedBlock",
    "export_tsv",
    "filter_blocks",
    "inspect_blocks",
    "write_collinearity",
]
