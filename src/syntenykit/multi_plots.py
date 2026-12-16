"""SVG views of multi-target evidence. All sampling choices are explicit."""

import re
from collections import Counter
from statistics import fmean
from .bed import BedIndex
from .landscape import SCALE
from .model import Diagnostic, FormatError
from .multi import MultiResult, Profile
from .svg import Figure, fit, INK, BLUE, MUTED, ROSE, TEAL, title
from .tracks import _genes


def _focus(result: MultiResult, gene: str) -> tuple[list[Profile], int]:
    matches = [r for r in result.profiles if r.gene == gene]
    if len(matches) != 1:
        raise FormatError(
            Diagnostic("E_GENE", "Select a unique reference gene in the BED.")
        )
    seq = [r for r in result.profiles if r.sequence == matches[0].sequence]
    return seq, seq.index(matches[0])


def heatmap(result: MultiResult, gene: str) -> str:
    seq, i = _focus(result, gene)
    rows = seq[max(i - 8, 0) : i + 9]
    s = result.summary
    if len(s.species) > 6:
        raise FormatError(
            Diagnostic("E_PANEL", "The heatmap supports up to six targets.")
        )
    width = 456 / len(s.species)
    h = 304 + len(rows) * 31
    f = Figure(
        h,
        "Multispecies   /   Scores",
        "Conservation by gene",
        f"{fit(s.reference, 120)}   ·   {fit(seq[i].sequence, 100)}   ·   {len(rows)} loci   ·   {s.flank} genes per flank",
    )
    for j, swatch in enumerate(SCALE):
        f.add("rect", x=42 + j * 23, y=169, width=23, height=14, fill=swatch)
    f.text(28, 181, "0", "end")
    f.text(236, 181, "1", "start")
    f.text(
        710,
        181,
        "?   ambiguous        –   missing        ×   undefined",
        "end",
        fill=MUTED,
        font_size=14,
    )
    f.caption(8, 227, "Gene")
    for j, t in enumerate(s.species):
        f.text(
            152 + width * (j + 0.5),
            227,
            fit(t, width - 4),
            font_size=14,
            font_weight=800,
        )
    f.text(665, 227, "Mean", font_weight=800, font_size=14)
    for n, r in enumerate(rows):
        y = 241 + 31 * n
        if r.gene == gene:
            f.add("rect", x=8, y=y, width=4, height=28, fill=ROSE)
        f.text(
            20,
            y + 19,
            fit(r.gene, 129),
            "start",
            font_style="italic",
            font_weight=800 if r.gene == gene else 400,
            font_size=14,
        )
        for j, c in enumerate(r.cells):
            x = 152 + j * width
            v = c.score
            idx = 0 if v is None else min(int(8 * v), 7)
            color = SCALE[idx] if v is not None else MUTED
            title(
                f.add(
                    "rect",
                    x=x,
                    y=y,
                    width=width - 3,
                    height=28,
                    fill=color,
                    opacity=1 if v is not None else 0.08,
                ),
                f"{r.gene} / {s.species[j]} / {c.status}",
            )
            label = (
                f"{v:.2f}"
                if v is not None
                else {"missing": "–", "ambiguous": "?", "undefined": "×"}[c.status]
            )
            f.text(
                x + width / 2,
                y + 19,
                label,
                fill="white" if idx >= 4 else INK,
                font_size=14,
                font_weight=700,
            )
        f.text(
            665,
            y + 19,
            f"{r.mean:.2f}" if r.mean is not None else "–",
            font_weight=800,
            font_size=14,
        )
    f.text(
        8,
        h - 22,
        "Each mean uses only scored comparisons. Genes follow reference BED order.",
        "start",
        fill=MUTED,
        font_size=14,
    )
    return f.render()


def neighborhood_plot(result: MultiResult, gene: str, beds: dict[str, BedIndex]) -> str:
    seq, i = _focus(result, gene)
    focal = seq[i]
    window = seq[max(0, i - 4) : i + 5]
    ranks = {r.gene: 5 + seq.index(r) - i for r in window}
    s = result.summary
    h = 244 + 144 * (len(s.species) + 1)
    f = Figure(
        h,
        "Multispecies   /   Neighborhood",
        "Gene order around " + fit(gene, 126),
        "Numbers mark reference positions. Each row runs from low to high coordinates.",
    )
    palette = [BLUE, BLUE, BLUE, BLUE, ROSE, TEAL, TEAL, TEAL, TEAL]
    for j, name in enumerate((s.reference, *s.species)):
        y = 204 + 144 * j
        f.text(8, y, fit(name, 170), "start", font_size=20, font_weight=800)
        if not j:
            target = focal.sequence
            labels = [(r.gene, ranks[r.gene] - 5, ranks[r.gene]) for r in window]
            info = "Reference"
        else:
            cell = focal.cells[j - 1]
            if cell.score is None or not cell.partner or not cell.sequence:
                f.text(
                    710,
                    y,
                    cell.status.capitalize() + " focal anchor",
                    "end",
                    fill=MUTED,
                )
                continue
            target = cell.sequence
            other = _genes(beds[name])[target]
            center = next(p for p, g in enumerate(other) if g.gene == cell.partner)
            mappings = {
                (r.cells[j - 1].sequence, r.cells[j - 1].partner): ranks[r.gene]
                for r in window
                if r.cells[j - 1].status == "scored"
            }
            labels = [
                (other[p].gene, p - center, mappings.get((target, other[p].gene), 0))
                for p in range(max(0, center - 4), min(len(other), center + 5))
            ]
            info = f"{cell.order}   ·   score {cell.score:.2f}"
        f.text(189, y, fit(target, 128), "start", font_size=15, fill=MUTED)
        f.text(710, y, info, "end", fill=MUTED, font_size=16)
        f.line(43, y + 52, 675, y + 52, opacity=0.36, width=2)
        for g, offset, n in labels:
            x = 359 + 79 * offset
            color = palette[n - 1] if n else MUTED
            title(
                f.add(
                    "rect",
                    x=x - 25,
                    y=y + 33,
                    width=50,
                    height=38,
                    rx=6,
                    fill=color,
                    opacity=1 if n else 0.12,
                ),
                g,
            )
            f.text(
                x,
                y + 59,
                str(n) if n else "–",
                font_weight=800,
                font_size=19,
                fill="white" if n else INK,
            )
            f.text(x, y + 96, fit(g, 79), font_style="italic", font_size=13)
        f.line(8, y + 117, 710, y + 117, opacity=0.2)
    f.text(
        8,
        h - 29,
        f"–   No unique link to a displayed reference gene. Scores use {s.flank} genes per flank.",
        "start",
        fill=MUTED,
        font_size=14,
    )
    return f.render()


def null_plot(result: MultiResult) -> str:
    if len(result.distribution) < 2:
        raise FormatError(
            Diagnostic("E_NO_TESTS", "No tested genes for null distribution.")
        )
    obs, *values = result.distribution
    s = result.summary
    avg = fmean(values)
    label = f"Bins of {s.stratum_size} genes" if s.stratum_size else "Whole chromosomes"
    f = Figure(
        800,
        "Multispecies   /   Randomization",
        "How much order survives?",
        f"{s.tested:,} reference loci   ·   {s.permutations:,} shuffles   ·   {label}",
    )
    f.heading(207, "Genome mean across tested genes")
    for y, name, x, c in [(270, "Observed", obs, BLUE), (334, "Shuffled", avg, ROSE)]:
        f.text(8, y + 5, name, "start", font_size=16, font_weight=700)
        f.line(129, y, 591, y, opacity=0.15)
        f.line(129, y, 129 + 462 * x, y, width=4, color=c)
        f.add("circle", cx=129 + 462 * x, cy=y, r=7, fill=c)
        f.text(710, y + 6, f"{x:.4f}", "end", font_size=17, font_weight=700, fill=c)
    for j in range(6):
        f.text(129 + j * 92.4, 375, f"{j / 5:.1f}", fill=MUTED)
    f.line(8, 411, 710, 411, opacity=0.3)
    f.heading(461, "Shuffled means in detail")
    lo, hi = min(values), max(values)
    if hi == lo:
        lo, hi = max(0, lo - 0.005), min(1, hi + 0.005)
    n = 18
    counts = Counter(min(n - 1, int(n * (v - lo) / (hi - lo))) for v in values)
    peak = max(counts.values())
    for y, count in [(505, peak), (680, 0)]:
        f.line(74, y, 674, y, opacity=0.25)
        f.text(60, y + 4, str(count), "end")
    f.text(8, 594, "Shuffles", "start", font_weight=700)
    for j in range(n):
        height = 175 * counts[j] / peak
        title(
            f.add(
                "rect",
                x=74 + j * 600 / n,
                y=680 - height,
                width=600 / n - 2,
                height=height,
                fill=ROSE,
            ),
            f"{counts[j]} permutations",
        )
    for j in range(5):
        f.text(74 + j * 150, 712, f"{lo + (hi - lo) * j / 4:.5f}")
    f.text(374, 750, "Mean conservation score", font_weight=700, font_size=15)
    return f.render()


def contrast_map(result: MultiResult, target: str) -> str:
    s = result.summary
    if target not in s.species or len(s.species) < 3:
        raise FormatError(
            Diagnostic("E_PANEL", "Select one of at least three target species.")
        )
    tracks = Counter(
        r.sequence for r in result.profiles if r.informative == len(s.species)
    )
    counts = Counter(
        r.sequence
        for r in result.profiles
        if r.informative == len(s.species) and target in r.low_in
    )
    if not tracks:
        raise FormatError(Diagnostic("E_NO_EVIDENCE", "No complete profiles."))
    tracks_order = sorted(
        tracks,
        key=lambda name: tuple(
            (0, int(t)) if t.isdecimal() and len(t) < 12 else (1, t)
            for t in re.split(r"(\d+)", name)
        ),
    )
    h = 302 + 23 * len(tracks)
    f = Figure(
        h,
        "Multispecies   /   Contrast",
        "Lower scores in " + fit(target, 137),
        f"{fit(s.reference, 120)}   ·   {sum(counts.values()):,} of {sum(tracks.values()):,} complete profiles   ·   {len(s.species)} targets",
    )
    f.text(
        8,
        178,
        f"{fit(target, 120)} ≤ {s.threshold / 2:g} and at least two other targets ≥ {s.threshold:g}",
        "start",
        font_size=15,
        fill=MUTED,
    )
    f.text(8, 223, "Track", "start", font_weight=800)
    f.text(705, 223, "Low / complete", "end", font_weight=800)
    for j in range(5):
        x = 101.0 + 117 * j
        f.text(x, 223, f"{25 * j}%", font_weight=700)
        f.line(x, 236, x, h - 56, opacity=0.15)
    for j, t in enumerate(tracks_order):
        y = 251 + j * 23
        n = tracks[t]
        x = 101 + 468 * counts[t] / n
        f.text(8, y + 4, fit(t, 85), "start", font_weight=800)
        f.line(101, y, 569, y, opacity=0.09)
        f.line(101, y, x, y, color=BLUE, width=3, opacity=0.67)
        f.add("circle", cx=x, cy=y, r=5, fill=BLUE)
        f.text(705, y + 4, f"{counts[t]:,} / {n:,}", "end", fill=MUTED)
    f.text(
        335,
        h - 20,
        "Share of complete profiles meeting both cutoffs",
        font_weight=700,
        font_size=14,
    )
    return f.render()
