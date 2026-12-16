"""Tree-aware views of context and adjacency evidence."""

from collections import Counter
from statistics import fmean, quantiles
from .landscape import SCALE
from .phylogeny import PhyloResult, event, neighborhoods
from .svg import Figure, TEAL, BLUE, ROSE, INK, MUTED, fit


def _heatmap(d: PhyloResult, gene: str | None) -> Figure:
    rows = d.multi.profiles
    if gene:
        hits = [i for i, row in enumerate(rows) if row.gene == gene]
        if len(hits) != 1:
            raise ValueError("Choose a unique reference gene.")
        rows = [r for r in rows if r.sequence == rows[hits[0]].sequence]
        start = max(
            0,
            min(
                len(rows) - 8, next(i for i, r in enumerate(rows) if r.gene == gene) - 4
            ),
        )
        rows = rows[start:]
    rows = rows[:8]
    tree = d.tree
    h = 340 + 56 * len(tree.tips)
    f = Figure(
        h,
        "Phylogeny   /   Context",
        "Conservation across tips",
        f"Reference order in {fit(d.summary.reference, 180)}   ·   {d.summary.flank} genes on either side",
    )
    f.caption(9, 187, "Topology")
    y = {t: 228.0 + i * 56 for i, t in enumerate(tree.tips)}
    level: dict[str, int] = {}
    for u, kids in tree.children.items():
        level[u] = 1 + max(level[v] for v in kids) if kids else 0
        if kids:
            y[u] = (y[kids[0]] + y[kids[-1]]) / 2
    x = {u: 133 - 117 * v / level[tree.root] for u, v in level.items()}
    for u, kids in tree.children.items():
        if kids:
            f.line(x[u], y[kids[0]], x[u], y[kids[-1]], width=2, color=BLUE)
            for v in kids:
                f.line(x[u], y[v], x[v], y[v], width=2, color=BLUE)
    for j, row in enumerate(rows):
        f.text(269 + j * 55, 187, fit(row.group or row.gene, 55), font_weight=700)
    for t in tree.tips:
        f.text(143, y[t] + 5, fit(t, 97), "start", font_size=15, font_weight=700)
        if t == d.summary.reference:
            f.line(243, y[t], 680, y[t], opacity=0.25)
            f.add("rect", x=388, y=y[t] - 13, width=139, height=26, fill="white")
            f.caption(458, y[t] + 5, "Reference", "middle")
            continue
        k = list(d.distances).index(t)
        for j, row in enumerate(rows):
            value = row.cells[k].score
            idx = round(7 * (value or 0))
            f.add(
                "rect",
                x=243 + j * 55,
                y=y[t] - 26,
                width=52,
                height=52,
                rx=4,
                fill=SCALE[idx] if value is not None else "#edf1f4",
            )
            f.text(
                269 + j * 55,
                y[t] + 5,
                "–" if value is None else f"{value:.2f}",
                font_size=14,
                fill="white" if idx >= 4 else INK,
            )
    f.caption(10, h - 72, "Context score")
    for j, col in enumerate(SCALE):
        f.add("rect", x=218 + 33 * j, y=h - 85, width=33, height=16, fill=col)
    f.text(204, h - 72, "0")
    f.text(495, h - 72, "1")
    f.text(680, h - 72, "–   No score", "end", font_size=15)
    f.text(
        9,
        h - 25,
        "Columns follow the reference BED. Branch lengths are omitted.",
        "start",
        font_size=15,
        fill=MUTED,
    )
    return f


def _ancestral(d: PhyloResult, node: str) -> Figure:
    if not d.tree.children.get(node):
        raise ValueError("Choose an internal node.")
    parts = neighborhoods(d.characters, node, d.summary.cutoff)
    paths = sorted([p for s, p in parts if s == "path"], key=lambda p: (-len(p), p))
    probs = {c.pair: c.states[node].presence for c in d.characters}
    f = Figure(
        790,
        "Phylogeny   /   Ancestral order",
        "Candidate gene orders",
        f"{fit(node, 160)}   ·   {len(paths)} linear components   ·   {len(parts) - len(paths)} conflicts",
    )
    f.caption(9, 188, "Longest paths")
    f.text(
        706, 188, "Labels above links give P(adjacent)", "end", fill=MUTED, font_size=15
    )
    for i, path in enumerate(paths[:6]):
        y = 244 + 80 * i
        f.text(9, y + 5, f"{len(path)}", "start", font_size=19, font_weight=700)
        for j, g in enumerate(path[:6]):
            x = 87 + j * 109
            if j:
                a, b = sorted((path[j - 1], g))
                prob = probs[a, b]
                f.line(x - 77, y, x - 32, y, color=TEAL, width=4)
                f.text(x - 54, y - 13, f"{prob:.2f}", font_size=14, fill=MUTED)
            f.add(
                "rect",
                x=x - 34,
                y=y - 18,
                width=68,
                height=36,
                rx=6,
                fill=BLUE if i % 2 == 0 else INK,
            )
            f.text(x, y + 5, fit(g, 65), font_size=15, fill="white", font_weight=700)
        if len(path) > 6:
            f.text(692, y + 4, "…", font_size=22)
    if not paths:
        f.text(360, 405, "No linear paths meet the cutoff.", font_size=19)
    f.line(9, 708, 710, 708, opacity=0.4)
    f.text(
        9,
        741,
        f"Path size at left   ·   Up to six groups shown   ·   Consensus cutoff {d.summary.cutoff:g}",
        "start",
        font_size=16,
    )
    f.text(
        9,
        770,
        "Either direction is possible. Each path is a separate hypothesis.",
        "start",
        font_size=15,
        fill=MUTED,
    )
    return f


def _changes(d: PhyloResult) -> Figure:
    tree = d.tree
    rows = [
        (u, v, Counter(event(tree, c, v, d.summary.cutoff) for c in d.characters))
        for u, kids in reversed(tree.children.items())
        for v in kids
    ]
    peak = max([1] + [max(c["gain"], c["loss"]) for _, _, c in rows])
    h = 302 + 36 * len(rows)
    f = Figure(
        h,
        "Phylogeny   /   Branches",
        "Candidate changes",
        f"{len(d.characters)} adjacency pairs   ·   Minimum changes and model agree at cutoff {d.summary.cutoff:g}",
    )
    for x, label in [
        (9, "Parent"),
        (115, "Child"),
        (300, "Losses"),
        (495, "Gains"),
        (605, "Unresolved"),
    ]:
        f.caption(x, 191, label)
    f.line(427, 204, 427, h - 92, opacity=0.45)
    for i, (u, v, c) in enumerate(rows):
        y = 224 + i * 36
        f.text(9, y + 5, fit(u, 100), "start", font_size=14, fill=MUTED)
        f.text(115, y + 5, fit(v, 106), "start", font_weight=700, font_size=15)
        for k, col, sign in (("gain", TEAL, 1), ("loss", ROSE, -1)):
            w = 141 * c[k] / peak
            endpoint = 427 + sign * w
            if w:
                f.line(427, y, endpoint, y, color=col, width=16)
            f.text(
                endpoint + sign * 8,
                y + 5,
                str(c[k]),
                "end" if sign < 0 else "start",
                font_size=14,
                font_weight=700,
            )
        f.text(701, y + 5, str(c["unknown"] + c["uncertain"]), "end", font_size=15)
    f.line(8, h - 82, 712, h - 82, opacity=0.35)
    f.text(
        9,
        h - 50,
        "Unresolved includes ambiguous calls and branches with missing evidence.",
        "start",
        font_size=15,
    )
    f.text(
        9,
        h - 23,
        "Stable pairs are omitted. Counts describe differences between endpoints.",
        "start",
        font_size=15,
        fill=MUTED,
    )
    return f


def _distance(d: PhyloResult) -> Figure:
    tips = sorted(d.distances, key=lambda t: round(d.distances[t], 12))
    h = 565 + 33 * len(tips)
    f = Figure(
        h,
        "Phylogeny   /   Distance",
        "Context by tree distance",
        f"Distance from {fit(d.summary.reference, 160)}   ·   {'Edge count' if d.summary.unit_edges else 'Sum of branch lengths'} along the path",
    )
    f.caption(10, 185, "Mean score")
    f.text(700, 185, "Shared distances can overlap", "end", font_size=15, fill=MUTED)
    peak = max(d.distances.values())
    for j in range(5):
        y = 428 - j * 53
        f.line(65, y, 689, y, opacity=0.2)
        f.text(53, y + 4, f"{j / 4:.2f}", "end", font_size=14)
        f.text(65 + 153 * j, 456, f"{peak * j / 4:.3g}", font_size=14)
    for x, name in [
        (9, "Target"),
        (177, "Distance"),
        (309, "Loci"),
        (402, "Mean"),
        (509, "Middle 50%"),
    ]:
        f.caption(x, 513, name)
    for i, t in enumerate(tips):
        v = d.scores[t]
        dist = d.distances[t]
        y = 547 + i * 33
        f.text(9, y, fit(t, 155), "start", font_weight=700, font_size=16)
        f.text(259, y, f"{dist:.3g}", "end", font_size=15)
        f.text(350, y, str(len(v)), "end", font_size=15)
        f.text(453, y, f"{fmean(v):.3f}" if v else "–", "end", font_size=15)
        if v:
            f.add(
                "circle",
                cx=65 + 612 * (dist / peak),
                cy=428 - 212 * fmean(v),
                r=7,
                fill=TEAL,
                fill_opacity=0.6,
                stroke=INK,
                stroke_width=1.4,
            )
            a, _, b = quantiles(v, method="inclusive") if len(v) > 1 else v * 3
            f.line(510, y - 5, 701, y - 5, opacity=0.15)
            f.line(510 + 191 * a, y - 5, 510 + 191 * b, y - 5, width=9, color=TEAL)
            f.add("circle", cx=510 + 191 * fmean(v), cy=y - 5, r=5, fill=INK)
    f.text(
        9,
        h - 17,
        "Bars span the quartiles on a 0–1 scale. Related tips share evolutionary history.",
        "start",
        font_size=15,
        fill=MUTED,
    )
    return f


def phylo_plot(
    data: PhyloResult, view: str, gene: str | None = None, node: str | None = None
) -> str:
    if view == "heatmap":
        return _heatmap(data, gene).render()
    if view == "ancestral":
        return _ancestral(data, node or data.tree.root).render()
    if view == "changes":
        return _changes(data).render()
    if view == "distance":
        return _distance(data).render()
    raise ValueError("Unknown phylogeny view.")
