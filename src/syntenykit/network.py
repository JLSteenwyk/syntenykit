"""Undirected anchor networks with deterministic connected components."""

from collections import Counter
from dataclasses import dataclass
from typing import Iterable

from .model import Block, Validation
from .pairs import collect


@dataclass(frozen=True)
class Node:
    gene_id: str
    component: int
    degree: int
    occurrences: int


@dataclass(frozen=True)
class Edge:
    gene_a: str
    gene_b: str
    component: int
    anchor_rows: int
    block_ids: tuple[int, ...]
    plus_rows: int
    minus_rows: int
    unknown_rows: int


@dataclass(frozen=True)
class Component:
    component: int
    nodes: int
    edges: int
    anchor_rows: int
    self_loops: int


@dataclass(frozen=True)
class NetworkSummary(Validation):
    nodes: int
    edges: int
    components: int
    largest_component: int
    self_loops: int


@dataclass(frozen=True)
class Network:
    nodes: tuple[Node, ...]
    edges: tuple[Edge, ...]
    components: tuple[Component, ...]
    summary: NetworkSummary


def _components(neighbors: dict[str, list[str]]) -> dict[str, int]:
    """Number by lexicographically smallest ID, independent of row order."""
    labels: dict[str, int] = {}
    component = 0
    for seed in sorted(neighbors):
        if seed in labels:
            continue
        labels[seed] = component
        stack = [seed]
        while stack:
            for vertex in neighbors[stack.pop()]:
                if vertex not in labels:
                    labels[vertex] = component
                    stack.append(vertex)
        component += 1
    return labels


def build_network(blocks: Iterable[Block]) -> Network:
    """Use exact gene IDs as nodes. A self-loop contributes two to degree."""
    totals, pairs = collect(blocks)
    neighbors: dict[str, list[str]] = {}
    occurrences: Counter[str] = Counter()
    for (a, b), support in pairs.items():
        neighbors.setdefault(a, []).append(b)
        neighbors.setdefault(b, []).append(a)
        occurrences[a] += support.rows
        occurrences[b] += support.rows
    labels = _components(neighbors)
    nodes = tuple(
        Node(g, labels[g], len(neighbors[g]), occurrences[g]) for g in sorted(labels)
    )
    sizes = Counter(labels.values())
    edge_counts: Counter[int] = Counter()
    rows: Counter[int] = Counter()
    loops: Counter[int] = Counter()
    edges = []
    for (a, b), support in sorted(pairs.items()):
        component = labels[a]
        edge_counts[component] += 1
        rows[component] += support.rows
        if a == b:
            loops[component] += 1
        edges.append(
            Edge(
                a,
                b,
                component,
                support.rows,
                tuple(support.block_ids),
                support.plus,
                support.minus,
                support.unknown,
            )
        )
    components = tuple(
        Component(i, sizes[i], edge_counts[i], rows[i], loops[i])
        for i in range(len(sizes))
    )
    summary = NetworkSummary(
        totals.blocks,
        totals.anchor_rows,
        len(nodes),
        len(edges),
        len(components),
        max(sizes.values(), default=0),
        sum(loops.values()),
    )
    return Network(nodes, tuple(edges), components, summary)
