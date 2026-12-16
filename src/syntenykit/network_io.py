"""Portable network tables, species profiles and GraphML."""

import csv
import json
from collections import Counter
from dataclasses import fields
from typing import Iterable, Literal, TextIO
from xml.sax.saxutils import escape

from .model import Diagnostic, FormatError
from .network import Component, Edge, Network, NetworkSummary, Node
from .svg import INVALID_XML

NetworkTable = Literal["edges", "nodes", "components", "profiles", "graphml"]


def read_species_map(stream: Iterable[str]) -> dict[str, str]:
    """Read a gene_id / species TSV with unique IDs and explicit species labels."""
    species: dict[str, str] = {}
    header = False
    for line, raw in enumerate(stream, 1):
        if not raw.strip():
            continue
        try:
            row = next(csv.reader([raw], delimiter="\t", strict=True))
        except csv.Error:
            raise FormatError(
                Diagnostic("E_SPECIES", "Malformed species TSV quoting.", line)
            ) from None
        if not header:
            if row != ["gene_id", "species"]:
                raise FormatError(
                    Diagnostic(
                        "E_SPECIES",
                        "Expected gene_id and species column headings.",
                        line,
                    )
                )
            header = True
        elif (
            len(row) != 2
            or not row[0].strip()
            or not row[1].strip()
            or row[1] == "component"
            or row[0] in species
        ):
            raise FormatError(
                Diagnostic(
                    "E_SPECIES",
                    "Expected a unique gene ID and a species name other than 'component'.",
                    line,
                )
            )
        else:
            species[row[0]] = row[1]
    if not species:
        raise FormatError(Diagnostic("E_SPECIES", "No species assignments."))
    return species


def _profiles(graph: Network, species: dict[str, str], output: TextIO) -> None:
    names = sorted(set(species.values()))
    counts: Counter[tuple[int, str]] = Counter()
    for node in graph.nodes:
        if node.gene_id not in species:
            raise FormatError(
                Diagnostic("E_SPECIES", f"No species supplied for {node.gene_id}.")
            )
        counts[node.component, species[node.gene_id]] += 1
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    writer.writerow(("component", *names))
    for component in graph.components:
        key = component.component
        writer.writerow((key, *(counts[key, name] for name in names)))


def _graphml(graph: Network, output: TextIO) -> None:
    """Use synthetic XML IDs so punctuation in biological identifiers survives."""
    ids = {node.gene_id: f"n{i}" for i, node in enumerate(graph.nodes)}
    if any(INVALID_XML.search(gene) for gene in ids):
        raise FormatError(
            Diagnostic(
                "E_XML", "A gene ID contains characters forbidden in GraphML. Use TSV."
            )
        )
    output.write(
        '<?xml version="1.0" encoding="UTF-8"?>\n<graphml xmlns="http://graphml.graphdrawing.org/xmlns">\n'
    )
    for domain, record in (("node", Node), ("edge", Edge)):
        for field in fields(record):
            name = field.name
            if name in ("gene_a", "gene_b") or (
                domain == "edge" and name == "component"
            ):
                continue
            kind = "string" if name in ("gene_id", "block_ids") else "long"
            output.write(
                f'  <key id="{name}" for="{domain}" attr.name="{name}" attr.type="{kind}"/>\n'
            )
    output.write('  <graph id="G" edgedefault="undirected">\n')
    for node in graph.nodes:
        output.write(f'    <node id="{ids[node.gene_id]}">')
        output.write(f'<data key="gene_id">{escape(node.gene_id)}</data>')
        output.write(f'<data key="component">{node.component}</data>')
        output.write(f'<data key="degree">{node.degree}</data>')
        output.write(f'<data key="occurrences">{node.occurrences}</data></node>\n')
    for edge in graph.edges:
        output.write(
            f'    <edge source="{ids[edge.gene_a]}" target="{ids[edge.gene_b]}">'
        )
        output.write(f'<data key="anchor_rows">{edge.anchor_rows}</data>')
        output.write(f'<data key="block_ids">{json.dumps(edge.block_ids)}</data>')
        output.write(f'<data key="plus_rows">{edge.plus_rows}</data>')
        output.write(f'<data key="minus_rows">{edge.minus_rows}</data>')
        output.write(f'<data key="unknown_rows">{edge.unknown_rows}</data></edge>\n')
    output.write("  </graph>\n</graphml>\n")


def write_network(
    graph: Network,
    output: TextIO,
    *,
    table: NetworkTable = "edges",
    species: dict[str, str] | None = None,
) -> NetworkSummary:
    """Write a TSV or GraphML document and return the graph summary."""
    if table == "profiles":
        if species is None:
            raise ValueError("Profiles require a species map.")
        _profiles(graph, species, output)
    elif species is not None:
        raise ValueError("Use the profiles table with a species map.")
    elif table == "graphml":
        _graphml(graph, output)
    elif table in ("edges", "nodes", "components"):
        model = {"edges": Edge, "nodes": Node, "components": Component}[table]
        columns = [field.name for field in fields(model)]
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        for item in getattr(graph, table):
            writer.writerow(
                json.dumps(item.block_ids)
                if name == "block_ids"
                else getattr(item, name)
                for name in columns
            )
    else:
        raise ValueError(f"Unknown network table {table}.")
    return graph.summary
