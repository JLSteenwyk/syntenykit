"""Inspect and analyse existing synteny results offline."""

from importlib.metadata import version

from .boundaries import breakpoints, write_boundaries, Breakpoints, Boundary, Scan, Link
from .boundary_plots import boundary_map, detail as boundary_detail
from .landscape import landscape, Landscape
from .phylogeny import (
    PhyloResult,
    PhyloSummary,
    phylogeny,
    write_phylogeny,
    neighborhoods,
)
from .tree import Tree, State, parse_newick, reconstruct
from .phylo_plots import phylo_plot
from .benchmark import Benchmark, BenchmarkKind, benchmark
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
from .conservation import (
    Conservation,
    GenomeScore,
    GenomeSummary,
    PartnerScore,
    conservation,
    iter_conservation,
    write_conservation,
)
from .formats import InputFormat, iter_blocks, write_jcvi
from .groups import (
    AnnotationSummary,
    Evidence,
    GroupFormat,
    Membership,
    Orthogroups,
    annotate,
    read_orthogroups,
)
from .multi_plots import heatmap, neighborhood_plot, null_plot, contrast_map
from .duplicates import (
    Copy,
    Family,
    MatrixCell,
    DuplicateSummary,
    DuplicateResult,
    duplicates,
    write_duplicates,
)
from .duplicate_plots import copy_ribbons, copy_comparison, copy_heatmap, retention_plot
from .multi import (
    Panel,
    Cell,
    Profile,
    MultiResult,
    MultiSummary,
    multispecies,
    write_multispecies,
)
from .model import Anchor, Block, Diagnostic, FormatError, Header, Stats, Validation
from .network import Component, Edge, Network, NetworkSummary, Node, build_network
from .network_io import NetworkTable, read_species_map, write_network
from .pairs import Comparison, PairCounts, compare
from .plots import PlotSummary, plot
from .publication import FigureStyle, export_figure
from .summary import stats, summarize, validate
from .tracks import Track, TrackSummary, neighborhood, stack

__version__ = version("syntenykit")
__all__ = [
    "Copy",
    "Family",
    "MatrixCell",
    "DuplicateSummary",
    "DuplicateResult",
    "Tree",
    "State",
    "parse_newick",
    "reconstruct",
    "PhyloSummary",
    "PhyloResult",
    "phylogeny",
    "write_phylogeny",
    "neighborhoods",
    "phylo_plot",
    "duplicates",
    "write_duplicates",
    "copy_ribbons",
    "copy_comparison",
    "copy_heatmap",
    "retention_plot",
    "Benchmark",
    "BenchmarkKind",
    "benchmark",
    "heatmap",
    "neighborhood_plot",
    "null_plot",
    "contrast_map",
    "Panel",
    "Cell",
    "Profile",
    "MultiResult",
    "MultiSummary",
    "multispecies",
    "write_multispecies",
    "breakpoints",
    "write_boundaries",
    "Breakpoints",
    "Boundary",
    "Scan",
    "Link",
    "boundary_map",
    "boundary_detail",
    "landscape",
    "Landscape",
    "GenomeScore",
    "GenomeSummary",
    "iter_conservation",
    "write_conservation",
    "FigureStyle",
    "export_figure",
    "conservation",
    "Conservation",
    "PartnerScore",
    "Track",
    "TrackSummary",
    "stack",
    "neighborhood",
    "Component",
    "Edge",
    "Network",
    "NetworkSummary",
    "Node",
    "build_network",
    "NetworkTable",
    "read_species_map",
    "write_network",
    "Comparison",
    "PairCounts",
    "compare",
    "AnnotationSummary",
    "Evidence",
    "GroupFormat",
    "Membership",
    "Orthogroups",
    "annotate",
    "read_orthogroups",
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
    "InputFormat",
    "write_jcvi",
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
