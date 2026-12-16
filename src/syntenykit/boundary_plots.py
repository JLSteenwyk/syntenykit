"""Sequence overview and two-sided evidence views."""

from collections import Counter
from .boundaries import Breakpoints
from .model import Diagnostic, FormatError
from .svg import Figure, BLUE, ROSE, MUTED, INK, fit, title

LABELS = {
    "sequence": "Sequence switch",
    "orientation": "Order reversal",
    "order_jump": "Order jump",
    "support_gap": "Support gap",
}


def boundary_map(result: Breakpoints, sequence: str) -> str:
    links = result.tracks.get(sequence)
    if not links:
        raise FormatError(
            Diagnostic("E_TRACK", "No retained anchors on this sequence.")
        )
    events = [e for e in result.events if e.sequence == sequence]
    counts = Counter(p.target for p in links)
    tracks = list(counts)
    h = 475 + 32 * len(tracks)
    f = Figure(
        h,
        "Breakpoints   /   Overview",
        "Where gene order changes",
        f"{fit(sequence, 140)}   ·   {len(links):,} retained pairs   ·   {len(events):,} candidate boundaries",
    )
    f.heading(201, "Partner sequences")
    f.text(706, 199, "One mark per anchor", "end", fill=MUTED, font_size=14)
    limit = max(1, max(p.start for p in links))
    step = 5 * 10 ** max(0, len(str(limit)) - 2)
    limit = ((limit + step - 1) // step) * step
    unit, div = (
        ("Mb", 1e6) if limit >= 1e6 else ("kb", 1e3) if limit >= 1000 else ("bp", 1)
    )

    def x(position: float) -> float:
        return 160 + 540 * position / limit

    lanes = {s: 244 + 32 * i for i, s in enumerate(tracks)}
    for s, y in lanes.items():
        f.text(8, y + 5, fit(s, 100), "start", font_size=14, font_weight=700)
        f.text(143, y + 5, f"{counts[s]:,}", "end", fill=MUTED)
        f.line(160, y, 700, y, opacity=0.13)
    for p in links:
        y = lanes[p.target]
        title(
            f.add(
                "rect",
                x=x(p.start) - 1,
                y=y - 9,
                width=2,
                height=18,
                fill=BLUE,
                opacity=0.64,
            ),
            f"{p.gene} / {p.partner}",
        )
    f.heading(h - 207, "Candidate boundaries")
    for i, (kind, label) in enumerate(LABELS.items()):
        y = h - 166 + i * 29
        f.text(8, y + 4, label, "start", font_weight=700)
        group = [e for e in events if e.kind == kind]
        f.text(143, y + 4, str(len(group)), "end", fill=MUTED)
        f.line(160, y, 700, y, opacity=0.25)
        for e in group:
            a, b = e.left[-1], e.right[0]
            u = x((a.start + b.start) / 2)
            title(
                f.add(
                    "path",
                    d=f"M{u:.3f} {y - 6}l4 6 -4 6 -4 -6Z",
                    fill=ROSE,
                    opacity=0.8,
                ),
                f"{a.gene} / {b.gene}",
            )
    for j in range(6):
        u = 160 + 108 * j
        f.line(u, 220, u, h - 56, opacity=0.12)
        f.text(u, h - 38, f"{limit * j / 5 / div:.4g}")
    f.text(430, h - 10, f"Position on {fit(sequence, 180)} ({unit})", font_weight=700)
    return f.render()


def detail(result: Breakpoints, candidate: int) -> str:
    if candidate < 1 or candidate > len(result.events):
        raise FormatError(
            Diagnostic("E_CANDIDATE", "Candidate number outside the table.")
        )
    c = result.events[candidate - 1]
    a, b = c.left[-1], c.right[0]
    links = c.left + c.right
    ordered = sorted(links, key=lambda p: (p.target != a.target, p.other_rank))
    k = len(c.left)
    h = 422 + 50 * len(links)
    f = Figure(
        h,
        f"Breakpoints   /   {candidate:02d}",
        LABELS[c.kind] + " candidate",
        f"{fit(c.sequence, 120)}   ·   {a.start:,} – {b.start:,} bp   ·   {k} pairs per side",
    )
    for x, lab in [(8, "Reference order"), (710, "Partner order")]:
        f.caption(x, 204, lab, "start" if x == 8 else "end")
    for x, t, align in [
        (8, "Gene", "start"),
        (205, "Start (bp)", "end"),
        (515, "Start (bp)", "start"),
        (710, "Gene", "end"),
    ]:
        f.text(x, 235, t, align, fill=MUTED)

    def pos(i: int) -> int:
        return 275 + i * 50 + (20 if i >= k else 0)

    for i, p in enumerate(links):
        left = i < k
        color = BLUE if left else ROSE
        y, z = pos(i), pos(ordered.index(p))
        path = f"M225 {y} C332 {y} 388 {z} 495 {z}"
        f.add("path", d=path, stroke="white", stroke_width=8, fill="none")
        f.add(
            "path",
            d=path,
            stroke=color,
            stroke_width=3,
            fill="none",
            opacity=0.77,
            stroke_dasharray="none" if left else "7 4",
        )
        for x, v in [(225, y), (495, z)]:
            f.add("circle", cx=x, cy=v, r=5, fill=color)
        for x, v, g, align in [(8, y, p.gene, "start"), (710, z, p.partner, "end")]:
            f.text(
                x,
                v + 5,
                fit(g, 109),
                align,
                font_style="italic",
                font_weight=700,
                font_size=14,
                fill=color,
            )
        f.text(205, y + 4, f"{p.start:,}", "end", fill=MUTED)
        f.text(515, z + 4, f"{p.other_start:,}", "start", fill=MUTED)
    f.line(8, pos(k) - 35, 216, pos(k) - 35, color=INK, opacity=0.7)
    f.line(8, h - 121, 712, h - 121)
    for j, (t, order, color) in enumerate(
        [(a.target, c.before, BLUE), (b.target, c.after, ROSE)]
    ):
        x = 8 + 360 * j
        f.text(
            x,
            h - 82,
            "Before boundary" if not j else "After boundary",
            "start",
            font_weight=800,
            fill=color,
            font_size=16,
        )
        f.text(x, h - 49, f"{fit(t, 170)}   ·   {order} order", "start", font_size=15)
    return f.render()
