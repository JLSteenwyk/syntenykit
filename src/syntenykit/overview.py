"""Two views of the same ordered sequence pairs."""

from collections import Counter
from math import cos, pi, sin, sqrt
from typing import TYPE_CHECKING, Iterator
from xml.etree import ElementTree as ET

from .bed import BedIndex, Interval
from .svg import INK, MUTED, PALETTE, Figure, coord, fit, title

if TYPE_CHECKING:
    from .plots import _Point


def _ordered(index: BedIndex, selected: set[str]) -> list[str]:
    return [s for s in index.ends if s in selected]


def _xy(angle: float, radius: float) -> str:
    return f"{coord(360 + radius * cos(angle))} {coord(502 + radius * sin(angle))}"


def _sectors(
    names: list[str], bed: BedIndex, sign: int
) -> dict[str, tuple[float, float]]:
    total = sum(bed.ends[s] for s in names)
    gap = min(0.028, 0.5 / len(names))
    available = pi - 0.16 - gap * (len(names) - 1)
    angle = 0.08
    result = {}
    for s in names:
        span = available * bed.ends[s] / total
        result[s] = (-pi / 2 + sign * angle, sign * span / bed.ends[s])
        angle += span + gap
    return result


def circular(
    c: Figure, points: list["_Point"], bed_a: BedIndex, bed_b: BedIndex
) -> Iterator[tuple[ET.Element, "_Point"]]:
    """Scale each side separately, including when a sequence occurs on both."""
    a = _ordered(bed_a, {p.a.sequence for p in points})
    b = _ordered(bed_b, {p.b.sequence for p in points})
    colors = {s: PALETTE[i % len(PALETTE)] for i, s in enumerate(a)}
    left, right = _sectors(a, bed_a, -1), _sectors(b, bed_b, 1)
    counts = Counter((p.a.sequence, p.b.sequence) for p in points)
    density: Counter[tuple[str, str, int]] = Counter()
    bins = 28

    def angle(g: Interval, side: str) -> float:
        track, bed = (left, bed_a) if side == "A" else (right, bed_b)
        start, step = track[g.sequence]
        density[side, g.sequence, int(g.midpoint * bins / bed.ends[g.sequence])] += 1
        return start + step * g.midpoint

    # Draw the largest bundles last. Keep isolated links visible in small inputs.
    for p in sorted(points, key=lambda p: counts[p.a.sequence, p.b.sequence]):
        t, u = angle(p.a, "A"), angle(p.b, "B")
        node = c.add(
            "path",
            d=f"M{_xy(t, 253)} C{_xy(t, 103)} {_xy(u, 103)} {_xy(u, 253)}",
            stroke=colors[p.a.sequence],
            stroke_width=2 if len(points) < 150 else 0.53,
            stroke_opacity=max(0.19, min(0.9, 12 / sqrt(len(points)))),
            fill="none",
        )
        yield node, p

    peak = max(density.values())
    for side, track, bed in [("A", left, bed_a), ("B", right, bed_b)]:
        c.caption(
            10 if side == "A" else 710,
            185,
            f"Column {side}  /  {len(track)} sequence{'s' if len(track) != 1 else ''}",
            "start" if side == "A" else "end",
        )
        last_y = float("-inf")
        for s, (t, step) in track.items():
            span = bed.ends[s] * step
            color = colors[s] if side == "A" else INK
            arc = c.add(
                "path",
                d=f"M{_xy(t, 261)} A261 261 0 0 {int(span > 0)} {_xy(t + span, 261)}",
                stroke=color,
                stroke_width=11,
                fill="none",
            )
            title(arc, f"{side} · {s} · {bed.ends[s]:,} bp")
            for j in range(bins):
                n = density[side, s, j]
                if n:
                    z = t + (j + 0.5) * span / bins
                    bar = c.add(
                        "path",
                        d=f"M{_xy(z, 270)} L{_xy(z, 270 + 28 * n / peak)}",
                        stroke=color,
                        stroke_width=abs(span) * 270 / (bins + 4),
                        stroke_opacity=0.86,
                    )
                    title(bar, f"{s} · bin {j + 1} · {n:,} pairs")
            mid = t + span / 2
            x, y = 360 + 316 * cos(mid), 502 + 316 * sin(mid)
            if y - last_y > 19:
                c.text(
                    x,
                    y + 5,
                    fit(s, min(x, 720 - x, 49) * 1.9),
                    font_size=16,
                    font_weight=800,
                )
                last_y = y
    c.line(8, 829, 712, 829, opacity=0.2)
    c.text(
        9,
        852,
        "Color follows column A. Rim bars count pairs in 28 equal bins per sequence.",
        "start",
        font_size=16,
        fill=MUTED,
    )


def matrix(
    points: list["_Point"], bed_a: BedIndex, bed_b: BedIndex, subtitle: str
) -> Figure:
    a = _ordered(bed_a, {p.a.sequence for p in points})
    b = _ordered(bed_b, {p.b.sequence for p in points})
    counts = Counter((p.a.sequence, p.b.sequence) for p in points)
    peak = max(counts.values(), default=1)
    # Grow vertically with the number of rows. Thin column labels on wide inputs.
    height = 44 * len(a)
    c = Figure(310 + height, "Sequence pairs", "Anchor pairs by sequence", subtitle)
    if not points:
        return c
    dx = 600 / len(b)
    radius = min(21, dx * 0.46)
    x = {s: 100 + dx * (j + 0.5) for j, s in enumerate(b)}
    y = {s: 222 + 44 * i for i, s in enumerate(a)}
    for j, s in enumerate(b):
        if j % max(1, int(48 / dx + 0.999)) == 0:
            c.text(
                x[s], 184, fit(s, min(170, max(48, dx))), font_size=16, font_weight=800
            )
        c.line(x[s], 200, x[s], 200 + height, opacity=0.12)
    for s, yy in y.items():
        c.text(85, yy + 5, fit(s, 80), "end", font_size=16, font_weight=800)
        c.line(95, yy, 705, yy, opacity=0.12)
    colors = {s: PALETTE[i % len(PALETTE)] for i, s in enumerate(a)}
    for (u, v), n in counts.items():
        r = radius * sqrt(n / peak)
        node = c.add(
            "circle",
            cx=x[v],
            cy=y[u],
            r=r,
            fill=colors[u],
            data_count=n,
            data_a=u,
            data_b=v,
        )
        title(node, f"{u} × {v} · {n:,} pairs")
        if 2 * r >= len(str(n)) * 8 + 4:
            c.text(
                x[v],
                y[u] + 4,
                str(n),
                font_size=13,
                font_weight=800,
                fill=INK
                if colors[u] in (PALETTE[0], PALETTE[7], PALETTE[6], PALETTE[8])
                else "white",
            )
    c.caption(8, height + 241, "Anchor pairs")
    for i, n in enumerate(sorted({max(1, peak // d) for d in (25, 5, 2, 1)})):
        xx = 184 + 135 * i
        r = radius * sqrt(n / peak)
        c.add("circle", cx=xx, cy=height + 236, r=r, fill=INK)
        c.text(xx + r + 7, height + 241, f"{n:,}", "start", font_size=15)
    c.line(8, height + 271, 712, height + 271, opacity=0.2)
    c.text(
        8,
        height + 297,
        "Rows show column A. Circle area shows pair count. Blank cells have no pairs.",
        "start",
        font_size=16,
        fill=MUTED,
    )
    return c
