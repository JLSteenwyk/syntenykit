"""Editable copy-comparison plots using SyntenyKIT's ggpubfigs colors."""

from collections import Counter
from statistics import fmean
from .duplicates import DuplicateResult, Family
from .landscape import SCALE
from .model import Diagnostic, FormatError
from .svg import BLUE, ROSE, MUTED, INK, TEAL, Figure, fit, title


def _error(msg: str) -> FormatError:
    return FormatError(Diagnostic("E_DUPLICATES", msg))


def _pairs(data: DuplicateResult, target: str) -> list[Family]:
    rows = [
        f for f in data.families if f.species == target and f.test_status == "tested"
    ]
    if not rows:
        raise _error(
            "No complete, non-overlapping eligible two-copy windows for that target."
        )
    return rows


def copy_ribbons(data: DuplicateResult, target: str, gene: str) -> str:
    rows = [r for r in data.families if r.species == target and r.gene == gene]
    if len(rows) != 1:
        raise _error(
            "Choose one unique reference gene with multiple anchors in this target."
        )
    row = rows[0]
    n = len(row.copies)
    k = data.summary.flank
    if k > 30:
        raise _error("Choose at most 30 genes per flank for ribbons.")
    step = 668 / (2 * k + 1)

    def x(i: int) -> float:
        return 360 + i * step

    h = 260 + n * 278
    f = Figure(
        h,
        "Copies   /   Local links",
        "One gene, multiple contexts",
        f"{fit(data.summary.reference, 116)}   ·   {fit(gene, 128)}   /   {fit(target, 113)}   ·   {n} partners",
    )
    for j, c in enumerate(row.copies):
        s = c.score
        y = 224 + j * 278
        value = "undefined" if s.score is None else f"{s.score:.2f}"
        f.text(
            9,
            y - 23,
            fit(s.partner, 168),
            "start",
            font_size=21,
            font_weight=800,
            font_style="italic",
        )
        f.text(200, y - 23, fit(s.sequence, 115), "start", font_size=15, fill=MUTED)
        f.text(
            710,
            y - 23,
            f"{c.membership}   ·   {s.order}   ·   {value}",
            "end",
            font_size=15,
            font_weight=700,
        )
        for dx, dy in (*c.links, (0, 0)):
            u, v = x(dx), x(dy)
            w = step * 0.32
            color = ROSE if dx == 0 else BLUE if dx < 0 else TEAL
            path = f"M{u - w} {y + 34} C{u - w} {y + 94} {v - w} {y + 94} {v - w} {y + 154} h{2 * w} C{v + w} {y + 94} {u + w} {y + 94} {u + w} {y + 34} Z"
            title(
                f.add("path", d=path, fill=color, opacity=0.46 if dx else 0.85),
                f"{dx:+} to {dy:+}",
            )
        for offset, values, count in [
            (0, {a for a, b in c.links}, s.focal_flanks),
            (154, {b for a, b in c.links}, s.partner_flanks),
        ]:
            # The available offsets can be asymmetric at the end of a contig.
            left = c.left_flanks if offset == 0 else c.right_flanks
            for rank in range(-left, count - left + 1):
                u = x(rank)
                color = ROSE if rank == 0 else INK if rank in values else MUTED
                f.add(
                    "rect",
                    x=u - 0.39 * step,
                    y=y + offset,
                    width=0.78 * step,
                    height=34,
                    rx=2,
                    fill=color,
                    opacity=1 if rank in values or not rank else 0.12,
                )
                if step >= 23 or rank % 5 == 0:
                    f.text(
                        u,
                        y + offset + 22,
                        str(rank),
                        fill="white" if rank in values or not rank else MUTED,
                        font_size=min(12, step * 0.4),
                    )
        f.line(8, y + 217, 712, y + 217, opacity=0.2)
    f.text(
        8,
        h - 47,
        "Reference above each partner. Zero marks the focal pair.",
        "start",
        font_weight=700,
        font_size=15,
    )
    f.text(
        8,
        h - 20,
        "Numbers count genes from the center. Ribbons show all flanking links.",
        "start",
        fill=MUTED,
        font_size=14,
    )
    return f.render()


def copy_comparison(data: DuplicateResult, target: str, limit: int = 10) -> str:
    if limit < 1:
        raise ValueError("Use a positive limit.")
    rows = sorted(
        _pairs(data, target), key=lambda r: (-(r.gap or 0), r.gene, r.sequence)
    )
    n = min(limit, len(rows))
    h = 292 + n * 53
    f = Figure(
        h,
        "Copies   /   Comparison",
        "Unequal neighborhood scores",
        f"{fit(target, 130)}   ·   {n} largest differences among {len(rows):,} pairs",
    )
    for x, t in [
        (8, "Reference"),
        (171, "Lower copy"),
        (468, "Higher copy"),
        (657, "Gap"),
    ]:
        f.text(x, 204, t, "start", font_size=14, font_weight=800)
    for j, r in enumerate(rows[:n]):
        y = 239 + 53 * j
        f.text(
            8,
            y + 6,
            fit(r.gene, 141),
            "start",
            font_weight=800,
            font_style="italic",
            font_size=15,
        )
        ordered = sorted(r.copies, key=lambda c: c.score.score or 0)
        for a, c in enumerate(ordered):
            v = c.score.score or 0
            dx = 1 if a else -1
            col = BLUE if a else ROSE
            x = 362 + dx * 6
            f.line(x, y + 12, x + dx * 187, y + 12, width=7, opacity=0.1)
            f.line(x, y + 12, x + dx * 187 * v, y + 12, width=7, color=col)
            f.text(
                x + dx * 10,
                y - 2,
                f"{v:.2f}",
                "start" if a else "end",
                fill=col,
                font_weight=800,
                font_size=14,
            )
            f.text(
                x + dx * 183,
                y - 2,
                fit(c.score.partner, 121),
                "end" if a else "start",
                font_style="italic",
                font_size=13,
            )
        f.text(690, y + 5, f"{r.gap:.2f}", "end", font_size=16, font_weight=800)
    f.text(
        8,
        h - 24,
        "Both bars run from 0 at the center to 1 at the outer edge.",
        "start",
        fill=MUTED,
        font_size=14,
    )
    return f.render()


def copy_heatmap(data: DuplicateResult, limit: int = 14) -> str:
    names = data.summary.species
    if not 1 <= len(names) <= 5 or limit < 1:
        raise _error("Choose one to five species and a positive row count.")
    groups = [
        g
        for g, cols in data.matrix.items()
        if len(data.genes[g]) == 1 and any(c.copies >= 2 for c in cols.values())
    ]
    groups.sort(key=lambda g: (-len(data.matrix[g]), data.genes[g][0], g))
    if not groups:
        raise _error(
            "No groups with a single anchored reference locus and multiple matched target copies."
        )
    selected = groups[:limit]
    h = 308 + 37 * len(selected)
    f = Figure(
        h,
        "Copies   /   Orthogroups",
        "Copy counts and local order",
        f"{len(selected)} of {len(groups):,} groups   ·   One anchored reference gene per row",
    )
    f.text(8, 183, "Mean score", "start", font_weight=700, font_size=14)
    f.text(136, 183, "0")
    for j, swatch in enumerate(SCALE):
        f.add("rect", x=150 + 26 * j, y=169, width=26, height=15, fill=swatch)
    f.text(372, 183, "1")
    f.text(710, 183, "Count   /   mean score", "end", font_size=14, fill=MUTED)
    w = 546 / len(names)
    f.text(
        8, 222, fit(data.summary.reference, 120), "start", font_weight=800, font_size=14
    )
    for i, t in enumerate(names):
        f.text(164 + w * (i + 0.5), 222, fit(t, w - 10), font_weight=800, font_size=14)
    for j, g in enumerate(selected):
        y = 234 + 37 * j
        f.text(
            8,
            y + 22,
            fit(data.genes[g][0], 141),
            "start",
            font_style="italic",
            font_size=15,
            font_weight=700,
        )
        for i, t in enumerate(names):
            c = data.matrix[g].get(t)
            v = c.mean if c else None
            idx = min(7, int(8 * v)) if v is not None else 0
            x = 164 + i * w
            title(
                f.add(
                    "rect",
                    x=x,
                    y=y,
                    width=w - 4,
                    height=33,
                    fill=SCALE[idx] if v is not None else MUTED,
                    opacity=1 if v is not None else 0.09,
                ),
                f"{g} / {t}",
            )
            value = f"{v:.2f}" if v is not None else "–"
            label = f"{c.copies}   /   {value}" if c else "–"
            f.text(
                x + w / 2,
                y + 22,
                label,
                font_size=15,
                font_weight=800,
                fill="white" if idx >= 4 else INK,
            )
    f.text(
        8,
        h - 27,
        "Counts include only anchored copies with unique shared membership.",
        "start",
        fill=MUTED,
        font_size=14,
    )
    return f.render()


def retention_plot(data: DuplicateResult, target: str) -> str:
    rows = _pairs(data, target)
    n = len(rows)
    k = data.summary.flank
    values = [(r.copies[0].covered, r.copies[1].covered) for r in rows]
    total = n * 2 * k
    both = sum(len(a & b) for a, b in values)
    one = sum(len(a ^ b) for a, b in values)
    f = Figure(
        801,
        "Copies   /   Retention",
        "Where do the neighbors map?",
        f"{fit(target, 140)}   ·   {n:,} copy pairs   ·   {total:,} reference positions",
    )
    f.heading(205, "Links to the two windows")
    x = 9.0
    for j, (label, v, color) in enumerate(
        [
            ("Both", both, TEAL),
            ("One", one, BLUE),
            ("Neither", total - both - one, MUTED),
        ]
    ):
        w = 702 * v / total
        f.add("rect", x=x, y=235, width=w, height=39, fill=color)
        x += w
        u = 9 + 236 * j
        f.add("rect", x=u, y=303, width=11, height=11, fill=color)
        f.text(u + 19, 314, label, "start", font_weight=800, font_size=16)
        f.text(
            u,
            355,
            f"{v / total:.1%}",
            "start",
            font_family="C059, Georgia, serif",
            font_size=28,
        )
        f.text(u + 111, 353, f"{v:,} positions", "start", font_size=13, fill=MUTED)
    f.line(8, 386, 710, 386, opacity=0.25)
    f.heading(438, "Difference in linked neighbors")
    counts = Counter(abs(len(a) - len(b)) for a, b in values)
    peak = max(counts.values())
    bins = 2 * k + 1
    for scale in [0, 0.5, 1]:
        y = 686 - 186 * scale
        f.line(72, y, 704, y, opacity=0.18)
        f.text(60, y + 4, f"{scale * peak / n:.1%}", "end")
    w = 632 / bins
    for i, v in sorted(counts.items()):
        h = 186 * v / peak
        title(
            f.add(
                "rect",
                x=72 + w * i,
                y=686 - h,
                width=w * 0.88,
                height=h,
                fill=BLUE if i else TEAL,
            ),
            f"{i} genes / {v} pairs",
        )
    step = max(1, (bins + 10) // 11)
    for i in range(0, bins, step):
        f.text(72 + w * (i + 0.44), 708, str(i))
    f.text(
        387,
        746,
        "Absolute difference between copies (genes)",
        font_weight=700,
        font_size=15,
    )
    f.text(
        8,
        477,
        f"Share of pairs   ·   Mean gap {fmean(abs(len(a) - len(b)) for a, b in values):.2f} genes",
        "start",
        fill=MUTED,
        font_size=14,
    )
    return f.render()
