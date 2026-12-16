"""Synteny figures in vector format, with no graphical runtime dependency."""

from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass
from math import ceil
from typing import Iterable, Literal, TextIO
from xml.etree import ElementTree as ET

from .bed import BedIndex, Interval
from .groups import Evidence, Membership, Orthogroups
from .model import Anchor, Block, Validation
from .svg import BLUE, GOLD, INK, MUTED, ROSE, Canvas, coord, title

Kind = Literal["sizes", "dotplot", "links"]
ORIENTATION = {"plus": BLUE, "minus": ROSE, "unknown": GOLD}
MEMBERSHIP = {"shared": BLUE, "disjoint": ROSE, "ambiguous": GOLD, "unmapped": MUTED}
COLORS = {**ORIENTATION, **MEMBERSHIP}
DASHES = {"minus": "6 3", "disjoint": "7 3", "ambiguous": "3 2 1 2", "unmapped": "1 3"}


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


def _bar_color(key: str) -> str:
    return "url(#minus)" if key == "minus" else COLORS[key]


def _legend(c: Canvas, result: PlotSummary, counts: Counter[str]) -> None:
    if result.kind == "sizes":
        defs = c.add("defs")
        hatch = ET.SubElement(
            defs,
            "pattern",
            id="minus",
            width="7",
            height="7",
            patternUnits="userSpaceOnUse",
            patternTransform="rotate(30)",
        )
        ET.SubElement(hatch, "rect", width="7", height="7", fill=ROSE)
        ET.SubElement(hatch, "rect", width="2", height="7", fill="white", opacity=".55")
    by_group = any(key in MEMBERSHIP for key in counts)
    x = 30
    for key, color in (MEMBERSHIP if by_group else ORIENTATION).items():
        if not counts[key]:
            continue
        if result.kind == "sizes":
            c.add("rect", x=x - 5, y=18, width=13, height=13, fill=_bar_color(key))
        elif result.kind == "dotplot":
            _marker(c, x + 2, 24, key, 5)
        else:
            c.add(
                "path",
                d=f"M{x - 7} 24h20",
                stroke=color,
                stroke_width=2.5,
                stroke_dasharray=DASHES.get(key, "none"),
            )
        label = f"{key.capitalize()} ({counts[key]:,})"
        c.text(x + 19, 29, label, "start", font_size=13)
        x += 170 if by_group else max(118, len(label) * 9 + 32)
    c.line(24, 45, 696, 45, opacity=0.3)
    if by_group:
        return
    totals = f"{result.blocks:,} block{'s' if result.blocks != 1 else ''}  /  {result.anchor_rows:,} anchor{'s' if result.anchor_rows != 1 else ''}"
    c.text(695, 29, totals, "end", font_weight="bold", font_size=13)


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
    c = Canvas(
        370,
        "Block size distribution",
        "Observed anchors per block, stacked by relative orientation. Counts in the legend refer to blocks.",
    )
    _legend(c, result, counts)
    if not sizes:
        return result, c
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

    tick = _step(max(sum(b.values()) for b in bins), 5)
    ymax = tick * ceil(max(sum(b.values()) for b in bins) / tick)
    left, right, top, base = 85, 690, 72, 302
    scale = (base - top) / ymax
    for level in range(0, ymax + 1, tick):
        pos = base - scale * level
        c.line(left, pos, right, pos, opacity=0.18 if level else 0.8)
        c.text(left - 12, pos + 4, f"{level:,}", "end")
    c.text(24, 187, "Blocks", transform="rotate(-90 24 187)", font_size=14)
    width = (right - left) / len(bins)
    w = min(width * 0.74, 88)
    for i, bucket in enumerate(bins):
        x = left + (i + 0.5) * width
        lower, upper = edges[i], edges[i + 1] - 1
        label = str(lower) if lower == upper else f"{lower}–{upper}"
        c.text(x, 323, label)
        y = float(base)
        for key in ORIENTATION:
            if bucket[key]:
                height = scale * bucket[key]
                y -= height
                bar = c.add(
                    "rect",
                    x=x - w / 2,
                    y=y,
                    width=w,
                    height=height,
                    fill=_bar_color(key),
                    data_count=bucket[key],
                )
                title(bar, f"{label} anchors · {key} · {bucket[key]} blocks")
        if bucket:
            c.text(x, y - 6, f"{sum(bucket.values()):,}", font_weight="bold")
    c.text((left + right) / 2, 353, "Anchors per block", font_size=14)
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


def _fit(label: str, width: float) -> str:
    capacity = int(width / 9)
    if len(label) <= capacity:
        return label
    if capacity < 4:
        return ""
    return label[: capacity - 1] + "…"


def _dotplot(c: Canvas, points: list[_Point], bed_a: BedIndex, bed_b: BedIndex) -> None:
    left, base, span = 137, 526, 448
    top = base - span
    xtrack = _segments(bed_a, {p.a.sequence for p in points}, span)
    ytrack = _segments(bed_b, {p.b.sequence for p in points}, span)
    for horizontal, track in ((True, xtrack), (False, ytrack)):
        divisor, unit = _units(track)
        if horizontal:
            c.text(left + span / 2, 598, f"Column A position ({unit})", font_size=14)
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
                c.text(left + mid, 570, _fit(name, s.width), font_weight="bold")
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
    left, span, top, base = 46, 628, 144, 320
    a = _segments(bed_a, {p.a.sequence for p in points}, span)
    b = _segments(bed_b, {p.b.sequence for p in points}, span)
    opacity = max(0.08, min(0.85, 7 / (len(points) ** 0.5)))
    for p in points:
        xa, xb = coord(left + _position(a, p.a)), coord(left + _position(b, p.b))
        curve = c.add(
            "path",
            d=f"M{xa} {top} C{xa} 242 {xb} 222 {xb} {base}",
            fill="none",
            stroke=COLORS[p.key],
            stroke_opacity=opacity,
            stroke_width=2 if len(points) < 150 else 1,
            stroke_dasharray=DASHES.get(p.key, "none"),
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
                y + sign * 72 + 4,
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
            half = len(gene) * 4.5
            if center - half > last and center + half < 715:
                c.text(center, y + sign * 47 + 4, gene, font_style="italic")
                last = center + half + 8


def plot(
    blocks: Iterable[Block],
    output: TextIO,
    *,
    kind: Kind = "sizes",
    bed_a: BedIndex | None = None,
    bed_b: BedIndex | None = None,
    groups: Orthogroups | None = None,
) -> PlotSummary:
    """Write an SVG figure. BED midpoints are required for links and dot plots."""
    if kind == "sizes":
        if bed_a is not None or bed_b is not None or groups is not None:
            raise ValueError(
                "The sizes plot does not use BED intervals or memberships."
            )
        summary, figure = _sizes(blocks)
    elif kind in ("links", "dotplot"):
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
        figure = Canvas(
            620 if kind == "dotplot" else 420,
            "Anchor dot plot" if kind == "dotplot" else "Synteny links",
            "Each mark connects two BED midpoints. Each sequence runs from zero to its last annotated end. "
            + (
                "Legend counts are anchors by orthogroup membership."
                if groups
                else "Legend counts are blocks by relative orientation."
            ),
        )
        _legend(figure, summary, counts)
        if points:
            draw = _dotplot if kind == "dotplot" else _links
            draw(figure, points, bed_a, bed_b)
    else:
        raise ValueError(f"Unknown plot kind {kind}.")
    if summary.blocks:
        output.write(figure.render())
    return summary
