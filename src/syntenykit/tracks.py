"""Rank-based local neighborhoods and explicitly ordered genome tracks."""

import re
from collections import defaultdict
from dataclasses import dataclass
from typing import Iterable, TextIO

from .bed import BedIndex, Interval
from .groups import Orthogroups
from .model import Block, Diagnostic, FormatError, Validation
from .plots import COLORS, _identify, _Point
from .publication import FigureStyle
from .svg import INK, MUTED, Figure, coord, fit, title


@dataclass(frozen=True)
class Locus:
    gene: str
    region: Interval


@dataclass(frozen=True)
class Track:
    label: str
    sequences: tuple[str, ...]
    color: str


@dataclass(frozen=True)
class TrackSummary(Validation):
    panels: int
    repeated_loci: int


def _genes(bed: BedIndex) -> dict[str, list[Locus]]:
    by_seq: dict[str, list[Locus]] = defaultdict(list)
    for gene, entries in bed.locations.items():
        for seq, g in entries.items():
            by_seq[seq].append(Locus(gene, g))
    for row in by_seq.values():
        row.sort(key=lambda locus: (locus.region.start, locus.region.end, locus.gene))
    return by_seq


def _pairs(
    blocks: Iterable[Block], a: BedIndex, b: BedIndex, groups: Orthogroups | None
):
    for block in blocks:
        h = block.header
        for row in block.anchors:
            p = _Point(
                row,
                a.lookup(row.gene_a, h.sequence_a, row),
                b.lookup(row.gene_b, h.sequence_b, row),
                h.orientation or "unknown",
                groups.evidence(row) if groups else None,
            )
            yield Locus(row.gene_a, p.a), Locus(row.gene_b, p.b), p


def _legend(c: Figure, keys: set[str]) -> None:
    present = [k for k in COLORS if k in keys]
    for i, k in enumerate(present):
        x = 360 + (i - (len(present) - 1) / 2) * 164 - 48
        c.add("rect", x=x, y=169, width=19, height=9, rx=4, fill=COLORS[k])
        c.text(x + 28, 179, k.capitalize(), "start", font_size=16, font_weight=700)
    c.line(8, 202, 712, 202, opacity=0.24)


def _glyph(
    c: Figure,
    locus: Locus,
    x: float,
    y: float,
    w: float,
    color: str,
    *,
    focus: bool = False,
    repeated: bool = False,
) -> None:
    h = 11 if focus else 8
    if focus:
        c.add(
            "rect",
            x=x - w / 2 - 4,
            y=y - h - 4,
            width=w + 8,
            height=2 * h + 8,
            rx=6,
            fill="white",
            stroke=INK,
            stroke_width=1.5,
        )
    if locus.region.strand:
        sign = 1 if locus.region.strand == "+" else -1
        a, b = x - sign * w / 2, x + sign * w / 2
        t = b - sign * min(8, w * 0.35)
        node = c.add(
            "path",
            d=f"M{coord(a)} {y - h} H{coord(t)} L{coord(b)} {y} L{coord(t)} {y + h} H{coord(a)} Z",
            fill=color,
        )
    else:
        node = c.add(
            "rect", x=x - w / 2, y=y - h, width=w, height=h * 2, rx=2, fill=color
        )
    node.set("data-gene", locus.gene)
    node.set("data-strand", locus.region.strand or ".")
    title(
        node,
        f"{locus.gene} ({locus.region.sequence} {locus.region.start}–{locus.region.end}, {locus.region.strand or 'strand unknown'})",
    )
    if repeated:
        c.add(
            "circle",
            cx=x,
            cy=y,
            r=min(3.5, w / 4),
            fill="white",
            stroke=INK,
            stroke_width=1.1,
        )


def _ribbon(
    c: Figure,
    p: _Point,
    start: tuple[float, float],
    end: tuple[float, float],
    y: int,
    z: int,
    strong: bool = False,
) -> None:
    x, w = start
    b, v = end
    a, r = coord(x - w / 2), coord(x + w / 2)
    d, e = coord(b - v / 2), coord(b + v / 2)
    mid = (y + z) // 2
    path = f"M{a} {y} C{a} {mid} {d} {mid} {d} {z} H{e} C{e} {mid} {r} {mid} {r} {y} Z"
    node = c.add(
        "path", d=path, fill=COLORS[p.key], fill_opacity=0.76 if strong else 0.42
    )
    _identify(node, p)
    node.set("data-orientation", p.orientation)


def _summary(edges: list[_Point], panels: int, repeated: set[Locus]) -> TrackSummary:
    return TrackSummary(
        len({p.anchor.block_id for p in edges}), len(edges), panels, len(repeated)
    )


def stack(
    blocks: Iterable[Block],
    output: TextIO,
    *,
    bed_a: BedIndex,
    tracks: list[Track],
    groups: Orthogroups | None = None,
    style: FigureStyle = FigureStyle(),
) -> TrackSummary:
    """Group sequences by explicit genome. Draw nonadjacent links in extra panels."""
    if len(tracks) < 2 or len({t.label for t in tracks}) != len(tracks):
        raise ValueError("Provide two or more uniquely labeled tracks.")
    order = {}
    genes = _genes(bed_a)
    layouts = []
    for i, t in enumerate(tracks):
        if (
            not t.sequences
            or not t.label
            or not re.fullmatch("#[0-9A-Fa-f]{6}", t.color)
        ):
            raise ValueError("Each track needs sequences, a label and a #RRGGBB color.")
        for s in t.sequences:
            if s in order or s not in genes:
                raise ValueError(f"Unknown or repeated track sequence {s}.")
            order[s] = i
        row = [g for s in t.sequences for g in genes[s]]
        gap = min(22, 120 / len(t.sequences))
        step = (602 - gap * (len(t.sequences) - 1)) / len(row)
        offsets = {s: k * gap for k, s in enumerate(t.sequences)}
        layouts.append(
            {
                g: (
                    102 + (j + 0.5) * step + offsets[g.region.sequence],
                    min(
                        64,
                        step
                        * (1 - style.gene_gap if style.gene_gap is not None else 0.80),
                    ),
                )
                for j, g in enumerate(row)
            }
        )
    pairs = defaultdict(list)
    neighbors = defaultdict(set)
    edges = []
    for u, v, p in _pairs(blocks, bed_a, bed_a, groups):
        if u.region.sequence not in order or v.region.sequence not in order:
            continue
        i, j = order[u.region.sequence], order[v.region.sequence]
        if i == j:
            continue
        if i > j:
            i, j, u, v = j, i, v, u
        pairs[i, j].append((u, v, p))
        neighbors[u, j].add(v)
        neighbors[v, i].add(u)
        edges.append(p)
    repeated = {g for (g, _), hits in neighbors.items() if len(hits) > 1}
    panels = [list(range(len(tracks)))] + [
        [i, j] for i, j in sorted(pairs) if j - i > 1
    ]
    if not edges:
        return TrackSummary(0, 0, 0, 0)
    height = 175 + sum(172 * (len(panel) - 1) + 155 for panel in panels) + 65
    c = Figure(
        height,
        "Genome stack",
        "Gene order across genomes",
        f"{len(tracks)} tracks    /    {len(edges):,} anchor pairs    /    Genes spaced by rank",
    )
    _legend(c, {p.key for p in edges})
    y = 255
    for index, panel in enumerate(panels):
        if index:
            c.line(8, y - 86, 712, y - 86, opacity=0.25)
            c.caption(8, y - 62, "Nonadjacent comparison")
        for k, (i, j) in enumerate(zip(panel, panel[1:])):
            for u, v, p in pairs[i, j]:
                _ribbon(
                    c, p, layouts[i][u], layouts[j][v], y + k * 172, y + (k + 1) * 172
                )
        for k, i in enumerate(panel):
            t = tracks[i]
            base = y + k * 172
            c.add("rect", x=9, y=base - 23, width=21, height=4, fill=t.color)
            c.text(
                9, base + 5, fit(t.label, 86), "start", font_size=16, font_weight=800
            )
            c.text(
                9,
                base + 25,
                f"{len(layouts[i]):,} genes",
                "start",
                font_size=13,
                fill=MUTED,
            )
            for s in t.sequences:
                first = layouts[i][genes[s][0]]
                last = layouts[i][genes[s][-1]]
                c.line(
                    first[0] - first[1] / 2,
                    base,
                    last[0] + last[1] / 2,
                    base,
                    color=INK,
                    opacity=0.4,
                    width=2,
                )
            for g, (x, w) in layouts[i].items():
                _glyph(c, g, x, base, w, t.color, repeated=g in repeated)
                if w >= 30:
                    label = fit(g.gene, w + 5)
                    if label:
                        c.text(
                            x,
                            base + 27,
                            label,
                            font_size=13,
                            font_weight=700,
                            stroke="white",
                            stroke_width=3,
                            paint_order="stroke",
                        )
        y += 172 * (len(panel) - 1) + 155
    c.line(8, height - 70, 712, height - 70, opacity=0.2)
    c.text(
        8,
        height - 44,
        "Arrows show BED strand. Rectangles indicate unknown strand.",
        "start",
        font_size=16,
        fill=MUTED,
    )
    c.text(
        8,
        height - 17,
        "A ring marks a gene with multiple partners on the same track.",
        "start",
        font_size=16,
        fill=MUTED,
    )
    output.write(style.render(c))
    return _summary(edges, len(panels), repeated)


def _windows(
    blocks: Iterable[Block],
    *,
    gene: str,
    bed_a: BedIndex,
    bed_b: BedIndex | None = None,
    flank: int = 10,
    groups: Orthogroups | None = None,
):
    """One paired window per direct partner, preserving unanchored BED neighbors."""
    if not gene or flank < 0:
        raise ValueError("Specify one gene and a nonnegative flank.")
    bed_b = bed_b or bed_a
    records = list(_pairs(blocks, bed_a, bed_b, groups))
    # A locus can appear on either side of a combined BED. Separate BEDs
    # retain distinct namespaces even for identical coordinates and IDs.
    bside = int(bed_b is not bed_a)
    by_side = [_genes(bed_a)]
    if bside:
        by_side.append(_genes(bed_b))
    hits: dict[tuple[int, Locus], dict[tuple[int, Locus], None]] = defaultdict(dict)
    for u, v, p in records:
        if u.gene == gene:
            hits[0, u][bside, v] = None
        if v.gene == gene:
            hits[bside, v][0, u] = None
    if not hits:
        return None
    if len(hits) > 1:
        raise FormatError(
            Diagnostic(
                "E_FOCAL_GENE",
                f"Multiple anchored loci for {gene}. Select one with sequence or block filters.",
            )
        )
    (side, focal), partners = next(iter(hits.items()))

    def window(idx: int, g: Locus):
        row = by_side[idx][g.region.sequence]
        mid = row.index(g)
        lo = max(mid - flank, 0)
        return {
            locus: pos + lo - mid for pos, locus in enumerate(row[lo : mid + flank + 1])
        }

    left = window(side, focal)
    panels = []
    used = {}
    for other, partner in partners:
        right = window(other, partner)
        joins = []
        for u, v, p in records:
            if side == 0 and other == bside and u in left and v in right:
                joins.append((u, v, p))
            elif other == 0 and side == bside and v in left and u in right:
                joins.append((v, u, p))
            else:
                continue
            used[p.anchor.block_id, p.anchor.index] = p
        panels.append((partner, right, joins))
    return focal, left, panels, used


def neighborhood(
    blocks: Iterable[Block],
    output: TextIO,
    *,
    gene: str,
    bed_a: BedIndex,
    bed_b: BedIndex | None = None,
    flank: int = 10,
    groups: Orthogroups | None = None,
    style: FigureStyle = FigureStyle(),
) -> TrackSummary:
    """One paired window per direct partner, preserving unanchored BED neighbors."""
    data = _windows(
        blocks, gene=gene, bed_a=bed_a, bed_b=bed_b, flank=flank, groups=groups
    )
    if data is None:
        return TrackSummary(0, 0, 0, 0)
    focal, left, panels, used = data
    height = 265 + 277 * len(panels)
    c = Figure(
        height,
        "Membership" if groups else "Gene neighborhood",
        "Around " + gene if len(gene) <= 20 else "Focal gene and partners",
        f"{len(panels)} direct partner{'s' if len(panels) != 1 else ''}    /    Up to {flank} genes on each side    /    Gene order",
    )
    _legend(c, {p.key for p in used.values()})
    extent = max(
        abs(r) for row in [left] + [d for _, d, _ in panels] for r in row.values()
    )
    step = min(130.0, 660 / (2 * extent + 1))
    width = min(
        69.0, (1 - style.gene_gap if style.gene_gap is not None else 0.78) * step
    )

    def pos(rank: int) -> tuple[float, float]:
        return 360 + rank * step, width

    for i, (partner, right, joins) in enumerate(panels):
        y = 275 + 277 * i
        touched: set[Locus] = set()
        for u, v, p in joins:
            touched.update((u, v))
            _ribbon(
                c,
                p,
                pos(left[u]),
                pos(right[v]),
                y,
                y + 116,
                u == focal and v == partner,
            )
        for row, center, base, sign in [
            (left, focal, y, -1),
            (right, partner, y + 116, 1),
        ]:
            c.line(
                pos(min(row.values()))[0] - width / 2,
                base,
                pos(max(row.values()))[0] + width / 2,
                base,
                color=INK,
                opacity=0.34,
                width=2,
            )
            c.text(
                10,
                base + sign * 51 + 5,
                fit(center.region.sequence, 170),
                "start",
                font_size=16,
                font_weight=800,
            )
            c.text(
                710,
                base + sign * 51 + 5,
                f"{min(g.region.start for g in row):,} – {max(g.region.end for g in row):,} bp",
                "end",
                font_size=14,
                fill=MUTED,
            )
            c.text(
                360,
                base + sign * 51 + 5,
                fit(center.gene, 264),
                font_size=17,
                font_weight=800,
            )
            for g, r in row.items():
                x, w = pos(r)
                _glyph(
                    c,
                    g,
                    x,
                    base,
                    w,
                    INK if g == center else MUTED if g in touched else "#C7D1DD",
                    focus=g == center,
                )
                if step >= 39 and g != center:
                    c.text(
                        x,
                        base + sign * 27 + 4,
                        g.gene if len(g.gene) * 10 <= step else f"{r:+}",
                        font_size=13,
                        font_weight=600,
                    )
        c.line(8, y + 211, 712, y + 211, opacity=0.22)
    c.text(
        8,
        height - 16,
        "Outlined genes form the focal pair. Pale genes have no link in this window.",
        "start",
        font_size=16,
        fill=MUTED,
    )
    output.write(style.render(c))
    return _summary(
        list(used.values()), len(panels), {focal} if len(panels) > 1 else set()
    )
