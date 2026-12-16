"""Synteny figures in vector format, with no graphical runtime dependency."""

from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from typing import Iterable, Literal, TextIO
from xml.etree import ElementTree as ET

from .bed import BedIndex, Interval
from .groups import Evidence, Membership, Orthogroups
from .model import Anchor, Block, Validation
from .overview import circular, matrix
from .publication import FigureStyle
from .svg import (
    GOLD,
    INK,
    MUTED,
    ORANGE,
    ROSE,
    TEAL,
    Canvas,
    Figure,
    coord,
    title,
)
from .svg import (
    fit as _fit,
)

Kind = Literal["sizes", "dotplot", "links", "map", "matrix"]
ORIENTATION = {"plus": TEAL, "minus": ORANGE, "unknown": GOLD}
MEMBERSHIP = {"shared": TEAL, "disjoint": ROSE, "ambiguous": GOLD, "unmapped": MUTED}
COLORS = {**ORIENTATION, **MEMBERSHIP}


@dataclass(frozen=True)
class PlotSummary(Validation):
    kind: Kind


def _step(span: int, target: int) -> int:
    """Smallest 1/2/5 step that fits the desired tick count."""
    magnitude = 1
    while True:
        for scale in (1, 2, 5):
            if scale * magnitude * target >= span:
                return scale * magnitude
        magnitude *= 10


def _marker(c: Canvas, x: float, y: float, key: str, r: float) -> ET.Element:
    color = COLORS[key]
    if key == "unmapped":
        return c.add(
            "circle",
            cx=x,
            cy=y,
            r=r,
            stroke=color,
            stroke_width=max(0.6, r / 3),
            fill="white",
        )
    if key == "ambiguous":
        return c.add(
            "path",
            d=f"M{coord(x)} {coord(y - r * 1.4)}l{coord(r * 1.3)} {coord(r * 2.4)}h{coord(-r * 2.6)}Z",
            fill=color,
        )
    if key in ("plus", "shared"):
        return c.add("circle", cx=x, cy=y, r=r, fill=color)
    if key in ("minus", "disjoint"):
        return c.add(
            "path",
            d=f"M{coord(x)} {coord(y - r * 1.3)}l{coord(r * 1.3)} {coord(r * 1.3)} "
            f"{coord(-r * 1.3)} {coord(r * 1.3)} {coord(-r * 1.3)} {coord(-r * 1.3)}Z",
            fill=color,
        )
    return c.add("rect", x=x - r, y=y - r, width=2 * r, height=2 * r, fill=color)


def _totals(result: PlotSummary) -> str:
    return f"{result.anchor_rows:,} anchor pair{'s' if result.anchor_rows != 1 else ''} across {result.blocks:,} block{'s' if result.blocks != 1 else ''}"


def _legend(c: Canvas, counts: Counter[str]) -> None:
    keys = [key for key in COLORS if key in counts]
    for i, key in enumerate(keys):
        x = 360 + (i - (len(keys) - 1) / 2) * 176
        label = f"{key.capitalize()} ({counts[key]:,})"
        left = x - 4 * len(label)
        _marker(c, left, 178, key, 6)
        c.text(
            left + 14,
            183,
            label,
            "start",
            font_size=min(16, 270 / len(label)),
            font_weight=700,
        )


def _sizes(blocks: Iterable[Block]) -> tuple[PlotSummary, Canvas]:
    sizes: Counter[tuple[int, str]] = Counter()
    counts: Counter[str] = Counter()
    for block in blocks:
        orientation = block.header.orientation or "unknown"
        counts[orientation] += 1
        sizes[len(block.anchors), orientation] += 1
    result = PlotSummary(
        sum(counts.values()), sum(n * freq for (n, _), freq in sizes.items()), "sizes"
    )
    if not sizes:
        return result, Canvas(1, "Empty", "")
    lo, hi = min(sizes)[0], max(sizes)[0]
    # Use equal-width classes for compact ranges. For long tails, group by
    # successive powers of two and label every class with inclusive bounds.
    if hi >= lo * 32:
        factor = 2
        while lo * factor**8 <= hi:
            factor *= 2
        edges = [lo]
        while edges[-1] <= hi:
            edges.append(edges[-1] * factor)
    else:
        step = _step(hi - lo + 1, min(14, max(3, 68 // (2 * len(str(hi)) + 1))))
        edges = list(range(lo, hi + step + 1, step))
    bins: list[Counter[str]] = [Counter() for _ in edges[1:]]
    for (size, key), freq in sizes.items():
        bins[bisect_right(edges, size) - 1][key] += freq

    c = Figure(
        298 + 45 * len(bins),
        "Block size",
        "How many pairs make a block?",
        _totals(result),
    )
    _legend(c, counts)
    c.caption(8, 233, "Pairs per block")
    c.caption(599, 233, "Blocks", "end")
    c.caption(710, 233, "Share", "end")
    scale = 350 / max(sum(b.values()) for b in bins)
    for i, bucket in enumerate(bins):
        y = 270 + 45 * i
        lower, upper = edges[i], edges[i + 1] - 1
        label = str(lower) if lower == upper else f"{lower}–{upper}"
        c.text(
            9,
            y + 6,
            label,
            "start",
            font_size=min(18, 245 / len(label)),
            font_weight=600,
        )
        x = 165.0
        c.add("rect", x=x, y=y - 13, width=350, height=26, fill=INK, opacity=0.045)
        for key, color in ORIENTATION.items():
            if bucket[key]:
                width = bucket[key] * scale
                bar = c.add(
                    "rect",
                    x=x,
                    y=y - 13,
                    width=width,
                    height=26,
                    fill=color,
                    data_count=bucket[key],
                    data_orientation=key,
                )
                title(bar, f"{label} anchors · {key} · {bucket[key]} blocks")
                x += width
        n = sum(bucket.values())
        c.text(599, y + 6, f"{n:,}", "end", font_size=18, font_weight=800)
        c.text(710, y + 6, f"{n / result.blocks:.1%}", "end", font_size=18, fill=MUTED)
    c.line(8, y + 38, 710, y + 38, opacity=0.2)
    c.text(
        8,
        y + 62,
        "Each block contributes once. Size counts observed anchor rows.",
        "start",
        font_size=16,
        fill=MUTED,
    )
    return result, c


@dataclass(frozen=True)
class _Point:
    anchor: Anchor
    a: Interval
    b: Interval
    orientation: str
    evidence: Evidence | None

    @property
    def key(self) -> str:
        return self.evidence.status if self.evidence else self.orientation


@dataclass(frozen=True)
class _Segment:
    start: float
    width: float
    length: int


def _segments(bed: BedIndex, sequences: set[str], span: int) -> dict[str, _Segment]:
    """Lay out selected sequences in BED order, proportional to annotated extents."""
    total = sum(bed.ends[name] for name in sequences)
    gap = min(12, span * 0.15 / len(sequences))
    scale = (span - gap * (len(sequences) - 1)) / total
    result = {}
    start = 0.0
    for seq, end in bed.ends.items():
        if seq in sequences:
            result[seq] = _Segment(start, end * scale, end)
            start += end * scale + gap
    return result


def _position(track: dict[str, _Segment], interval: Interval) -> float:
    segment = track[interval.sequence]
    return segment.start + segment.width * interval.midpoint / segment.length


def _units(track: dict[str, _Segment]) -> tuple[int, str]:
    maximum = max(s.length for s in track.values())
    if maximum >= 1_000_000:
        return 1_000_000, "Mb"
    if maximum >= 1_000:
        return 1_000, "kb"
    return 1, "bp"


def _ticks(segment: _Segment, divisor: int) -> Iterable[tuple[float, str]]:
    count = int(segment.width / 75)
    if count < 1:
        return
    step = _step(segment.length, count)
    for n in range(0, segment.length, step):
        pos = segment.width * n / segment.length
        if pos + 24 < segment.width:
            yield segment.start + pos, f"{n / divisor:g}"


def _dotplot(c: Canvas, points: list[_Point], bed_a: BedIndex, bed_b: BedIndex) -> None:
    left, base, span = 137, 674, 448
    top = base - span
    xtrack = _segments(bed_a, {p.a.sequence for p in points}, span)
    ytrack = _segments(bed_b, {p.b.sequence for p in points}, span)
    for horizontal, track in ((True, xtrack), (False, ytrack)):
        divisor, unit = _units(track)
        if horizontal:
            c.text(left + span / 2, 746, f"Column A position ({unit})", font_size=14)
        else:
            c.text(
                35,
                base - span / 2,
                f"Column B position ({unit})",
                font_size=14,
                transform=f"rotate(-90 35 {base - span / 2:g})",
            )
        for name, s in track.items():
            mid = s.start + s.width / 2
            if horizontal:
                x = left + s.start
                c.line(x, base, x + s.width, base, color=INK, width=1.4)
                c.line(x, base, x, top, opacity=0.3)
                c.line(x + s.width, base, x + s.width, top, opacity=0.3)
                c.text(left + mid, 718, _fit(name, s.width), font_weight="bold")
            else:
                y = base - s.start
                c.line(left, y, left, y - s.width, color=INK, width=1.4)
                c.line(left, y, left + span, y, opacity=0.3)
                c.line(left, y - s.width, left + span, y - s.width, opacity=0.3)
                if 14 <= s.width < 75:
                    c.text(
                        left - 10,
                        base - mid + 4,
                        _fit(name, 72),
                        "end",
                        font_weight="bold",
                    )
                else:
                    c.text(
                        67,
                        base - mid,
                        _fit(name, s.width),
                        font_weight="bold",
                        transform=f"rotate(-90 67 {coord(base - mid)})",
                    )
            for pos, label in _ticks(s, divisor):
                if horizontal:
                    c.line(left + pos, base, left + pos, base + 5)
                    c.text(left + pos, base + 21, label)
                else:
                    c.line(left - 5, base - pos, left, base - pos)
                    c.text(left - 10, base - pos + 4, label, "end")
    r = max(1.0, min(4.5, 55 / (len(points) ** 0.5)))
    for point in points:
        x = left + _position(xtrack, point.a)
        y = base - _position(ytrack, point.b)
        node = _marker(c, x, y, point.key, r)
        node.set("data-x", coord(x))
        node.set("data-y", coord(y))
        _identify(node, point)


def _identify(node: ET.Element, point: _Point) -> None:
    a = point.anchor
    node.set("data-block", str(a.block_id))
    node.set("data-row", str(a.index))
    label = (
        f"Block {a.block_id} · {point.orientation} · "
        f"{a.gene_a} ({point.a.sequence}:{point.a.midpoint:g}) ↔ "
        f"{a.gene_b} ({point.b.sequence}:{point.b.midpoint:g})"
    )
    if point.evidence:

        def names(hits: tuple[Membership, ...]) -> str:
            return (
                ", ".join(
                    m.group + (f" [{m.species}]" if m.species else "") for m in hits
                )
                or "–"
            )

        node.set("data-status", point.key)
        label += f" · {point.key} · A {names(point.evidence.memberships_a)} · B {names(point.evidence.memberships_b)}"
    title(node, label)


def _links(c: Canvas, points: list[_Point], bed_a: BedIndex, bed_b: BedIndex) -> None:
    left, span, top, base = 46, 628, 272, 410
    a = _segments(bed_a, {p.a.sequence for p in points}, span)
    b = _segments(bed_b, {p.b.sequence for p in points}, span)
    opacity = max(0.08, min(0.85, 7 / (len(points) ** 0.5)))
    for key, color in COLORS.items():
        gradient = c.add("linearGradient", id=key)
        for offset, alpha in ((0, 1), (0.5, 0.56), (1, 1)):
            ET.SubElement(
                gradient,
                "stop",
                offset=str(offset),
                attrib={"stop-color": color, "stop-opacity": str(alpha)},
            )

    def edge(track: dict[str, _Segment], g: Interval, sign: int) -> str:
        s = track[g.sequence]
        half = max(0.45, s.width * (g.end - g.start) / s.length / 2)
        return coord(left + _position(track, g) + sign * half)

    for p in points:
        xa, xb = edge(a, p.a, -1), edge(b, p.b, -1)
        ra, rb = edge(a, p.a, 1), edge(b, p.b, 1)
        curve = c.add(
            "path",
            d=f"M{xa} {top} C{xa} 340 {xb} 342 {xb} {base} H{rb} C{rb} 342 {ra} 340 {ra} {top} Z",
            fill=f"url(#{p.key})",
            fill_opacity=opacity,
        )
        _identify(curve, p)
    for col, track, y, sign in (("A", a, top, -1), ("B", b, base, 1)):
        divisor, unit = _units(track)
        c.text(16, y + 5, col, font_weight="bold", font_size=15)
        c.text(706, y + 4, unit, "end")
        for name, s in track.items():
            x = left + s.start
            bar = c.add(
                "rect",
                x=x,
                y=y - 3,
                width=s.width,
                height=6,
                rx=2,
                fill=MUTED,
                opacity=0.4,
            )
            title(bar, f"{name} · 0–{s.length:,} bp")
            c.text(
                x + s.width / 2,
                y + sign * 63 + 4,
                _fit(name, s.width),
                font_size=14,
                font_weight="bold",
            )
            for offset, label in _ticks(s, divisor):
                c.line(left + offset, y + sign * 4, left + offset, y + sign * 9)
                c.text(left + offset, y + sign * 21 + 4, label)
        entries = {
            (p.a, p.anchor.gene_a) if col == "A" else (p.b, p.anchor.gene_b)
            for p in points
        }
        last = 3.0
        for interval, gene in sorted(
            entries, key=lambda pair: (_position(track, pair[0]), pair[1])
        ):
            center = left + _position(track, interval)
            s = track[interval.sequence]
            width = max(1.5, s.width * (interval.end - interval.start) / s.length)
            feature = c.add(
                "rect", x=center - width / 2, y=y - 5, width=width, height=10, fill=INK
            )
            title(feature, gene)
            half = len(gene) * 5.5
            if center - half > last and center + half < 715:
                c.text(center, y + sign * 40 + 4, gene, font_size=16, font_weight=700)
                last = center + half + 8


def plot(
    blocks: Iterable[Block],
    output: TextIO,
    *,
    kind: Kind = "sizes",
    bed_a: BedIndex | None = None,
    bed_b: BedIndex | None = None,
    groups: Orthogroups | None = None,
    style: FigureStyle = FigureStyle(),
) -> PlotSummary:
    """Write a standalone SVG. All kinds except sizes require a BED index."""
    if kind == "sizes":
        if bed_a is not None or bed_b is not None or groups is not None:
            raise ValueError(
                "The sizes plot does not use BED intervals or memberships."
            )
        summary, figure = _sizes(blocks)
    elif kind in ("links", "dotplot", "map", "matrix"):
        if kind in ("map", "matrix") and groups is not None:
            raise ValueError("Use links or dotplot for orthogroup evidence.")
        if bed_a is None:
            raise ValueError("Coordinate plots require --bed-a.")
        bed_b = bed_b or bed_a
        points = []
        block_count = 0
        counts: Counter[str] = Counter()
        for block in blocks:
            h = block.header
            key = h.orientation or "unknown"
            block_count += 1
            if groups is None:
                counts[key] += 1
            for anchor in block.anchors:
                evidence = groups.evidence(anchor) if groups is not None else None
                if evidence:
                    counts[evidence.status] += 1
                points.append(
                    _Point(
                        anchor,
                        bed_a.lookup(anchor.gene_a, h.sequence_a, anchor),
                        bed_b.lookup(anchor.gene_b, h.sequence_b, anchor),
                        key,
                        evidence,
                    )
                )
        summary = PlotSummary(block_count, len(points), kind)
        if not points:
            return summary
        if kind == "matrix":
            figure = matrix(points, bed_a, bed_b, _totals(summary))
        elif kind == "map":
            figure = Figure(
                858, "Genome map", "A map of shared gene order", _totals(summary)
            )
            for node, point in circular(figure, points, bed_a, bed_b):
                _identify(node, point)
        else:
            figure = _coordinates(summary, points, bed_a, bed_b, counts, groups)
    else:
        raise ValueError(f"Unknown plot kind {kind}.")
    if summary.blocks:
        output.write(style.render(figure))
    return summary


def _rows(
    c: Figure,
    points: list[_Point],
    bed_a: BedIndex,
    bed_b: BedIndex,
    top: int,
    *,
    inset: bool = False,
) -> None:
    """Stack independent B axes against a single shared A axis."""
    name = points[0].a.sequence
    track = _Segment(0, 524, bed_a.ends[name])
    divisor, unit = _units({name: track})
    rows: dict[str, list[_Point]] = {}
    for point in points:
        rows.setdefault(point.b.sequence, []).append(point)
    names = [s for s in bed_b.ends if s in rows]
    sparse = len(points) <= 12
    step = 108 if sparse else 28
    base = top + step * len(names)
    left = 102

    def x(p: _Point) -> float:
        return left + track.width * p.a.midpoint / track.length

    def axis(y: int, height: int) -> None:
        for pos, label in _ticks(track, divisor):
            c.line(left + pos, y - height, left + pos, y, opacity=0.15)
            c.text(left + pos, y + 21, label, font_size=15, fill=MUTED)

    focus = max(names, key=lambda n: len(rows[n]))
    axis(base, base - top)
    if sparse:
        c.caption(8, top - 10, "B (bp)")
        last = left - 50.0
        for position, count in sorted(Counter(x(p) for p in points).items()):
            if count > 1:
                c.line(
                    position, top, position, base, color=INK, opacity=0.55, width=1.5
                )
                ids = {p.anchor.gene_a for p in points if x(p) == position}
                if len(ids) == 1:
                    label = _fit(ids.pop(), 95)
                    half = 5.5 * len(label)
                    if position - half > last and position + half < 647:
                        c.text(position, top - 10, label, font_size=16, font_weight=800)
                        last = position + half + 8
    else:
        c.caption(8, top - 10, "Partner")
    for i, s in enumerate(names):
        y: float = base - i * step
        highlighted = not sparse and s == focus
        c.add(
            "rect",
            x=left,
            y=y - step + 4,
            width=track.width,
            height=step - 4,
            fill=TEAL if highlighted else INK,
            opacity=0.12 if highlighted else 0.035,
        )
        c.text(8, y - step / 2 + 6, _fit(s, 90), "start", font_size=16, font_weight=800)
        c.text(
            710,
            y - step / 2 + 6,
            f"{len(rows[s]):,}",
            "end",
            font_size=16,
            font_weight=800 if highlighted else 500,
        )
        if sparse:
            c.text(
                left - 6,
                y - step + 16,
                str(bed_b.ends[s]),
                "end",
                font_size=13,
                fill=MUTED,
            )
            c.text(left - 6, y, "0", "end", font_size=13, fill=MUTED)
    c.caption(708, top - 10, "Pairs", "end")
    plotted = []
    for p in points:
        y = (
            base
            - names.index(p.b.sequence) * step
            - 2
            - (step - 8) * p.b.midpoint / bed_b.ends[p.b.sequence]
        )
        if sparse:
            plotted.append((x(p), y, p))
        node = _marker(c, x(p), y, p.key, 7 if sparse else 1.3)
        if not inset:
            node.set("data-x", coord(x(p)))
            node.set("data-y", coord(y))
            _identify(node, p)
    if sparse:
        labels: list[tuple[float, float, float]] = []
        for xx, yy, p in plotted:
            label = _fit(p.anchor.gene_b, 100)
            width = len(label) * 10
            for sign in (1, -1):
                start = xx + 14 if sign == 1 else xx - 14 - width
                end = start + width
                if start < left or end > left + track.width:
                    continue
                if any(
                    abs(yy - y) < 18 and start - 10 < px < end + 10
                    for px, y, _ in plotted
                ):
                    continue
                if any(
                    abs(yy - y) < 20 and start < b and end > a for a, b, y in labels
                ):
                    continue
                c.text(start, yy + 5, label, "start", font_size=16, font_weight=700)
                labels.append((start, end, yy))
                break
    elif len(names) > 1:
        c.line(8, base + 40, 712, base + 40, opacity=0.2)
        c.heading(base + 77, "Inside " + _fit(focus, 205))
        c.text(
            710,
            base + 76,
            f"{len(rows[focus]):,} pairs    /    {len(rows[focus]) / len(points):.1%} of total",
            "end",
            font_size=16,
            fill=MUTED,
        )
        base += 282
        axis(base, 180)
        v = _Segment(0, 180, bed_b.ends[focus])
        scale, vunit = _units({focus: v})
        for pos, label in _ticks(v, scale):
            c.line(left, base - pos, left + track.width, base - pos, opacity=0.2)
            c.text(left - 10, base - pos + 5, label, "end", font_size=15)
        c.text(
            20,
            base - 90,
            f"B ({vunit})",
            font_size=16,
            transform=f"rotate(-90 20 {base - 90})",
        )
        for p in rows[focus]:
            _marker(c, x(p), base - 180 * p.b.midpoint / v.length, p.key, 1.65)
    c.text(
        364,
        base + 55,
        f"Position on {_fit(name, 280)} ({unit})",
        font_size=17,
        font_weight=700,
    )


def _comparison(c: Figure, points: list[_Point], groups: Orthogroups) -> None:
    """Contrast unrestricted evidence with the user's explicit column selection."""
    c.heading(538, "Orthogroup membership")
    all_groups = groups.for_species()
    selected = f"{groups.species_a or 'All'} × {groups.species_b or 'All'}"
    for j, (name, table) in enumerate(
        [("All columns", all_groups), (selected, groups)]
    ):
        x = 15 + 360 * j
        c.caption(x, 581, _fit(name, 230))
        for i, p in enumerate(points):
            y = 615 + 38 * i
            status = table.evidence(p.anchor).status
            c.text(x, y + 5, _fit(p.anchor.gene_a, 100), "start", font_size=16)
            c.text(x + 320, y + 5, _fit(p.anchor.gene_b, 100), "end", font_size=16)
            c.line(x + 115, y, x + 205, y, color=COLORS[status], width=2.5)
            for end in (115, 205):
                node = _marker(c, x + end, y, status, 6)
                title(
                    node, f"{name} · {p.anchor.gene_a} × {p.anchor.gene_b} · {status}"
                )


def _coordinates(
    summary: PlotSummary,
    points: list[_Point],
    bed_a: BedIndex,
    bed_b: BedIndex,
    counts: Counter[str],
    groups: Orthogroups | None,
) -> Figure:
    links = summary.kind == "links"
    n = len(points)
    rows = len({p.b.sequence for p in points})
    single = len({p.a.sequence for p in points}) == 1
    compare = bool(
        groups and (groups.species_a or groups.species_b) and n <= 12 and links
    )
    detail = (
        single and rows <= 12 and (not links or (n <= 12 and rows <= 3 and not compare))
    )
    if not links and rows == 1 and n > 12:
        detail = False
    if compare:
        height = 618 + 38 * n
    elif detail:
        height = (582 if links else 226) + (108 if n <= 12 else 28) * rows + 72
        if n > 12:
            height += 282
    else:
        height = 495 if links else 765
    heading = "Synteny links" if links else "Anchor positions"
    section = (
        "Orthogroups" if groups else "Gene detail" if links else "Chromosome detail"
    )
    subtitle = _totals(summary) + (
        "   /   Pairs by membership" if groups else "   /   Blocks by orientation"
    )
    if compare:
        subtitle = _totals(summary) + "   /   Counts use selected columns"
    c = Figure(height, section, heading, subtitle)
    legend = counts.copy()
    if compare and groups:
        # Include statuses that disappear after filtering without inflating totals.
        unrestricted = groups.for_species()
        for p in points:
            legend.setdefault(unrestricted.evidence(p.anchor).status, 0)
    _legend(c, legend)
    if links:
        _links(c, points, bed_a, bed_b)
        if compare or detail:
            c.line(8, 496, 712, 496, opacity=0.2)
        if compare and groups:
            _comparison(c, points, groups)
        elif detail:
            c.heading(538, "Partner positions (bp)")
    if detail:
        _rows(c, points, bed_a, bed_b, 582 if links else 226, inset=links)
    elif not links:
        _dotplot(c, points, bed_a, bed_b)
    return c
