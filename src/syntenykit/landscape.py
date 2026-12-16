"""Plot physical bins of locus-weighted conservation from the directed table."""

import csv
from io import StringIO
from collections import defaultdict
from dataclasses import dataclass, replace
from statistics import mean
from typing import Iterable

from .bed import BedIndex
from .model import Diagnostic, FormatError
from .svg import Figure, INK, MUTED, fit, title

# ggpubfigs cividis_eight, reversed to make high scores dark.
SCALE = (
    "#ffea46",
    "#dbc761",
    "#b3a772",
    "#8e8a79",
    "#6c6e72",
    "#4b546c",
    "#16396d",
    "#00204d",
)


@dataclass(frozen=True)
class Landscape:
    loci: int
    scored: int
    sequences: int
    bin_size: int
    flank: int
    troughs: int = 0

    @property
    def warnings(self) -> tuple[Diagnostic, ...]:
        return ()


def bins(
    lines: Iterable[str], bed: BedIndex, size: int, side: str
) -> tuple[Landscape, dict[str, dict[int, list[float]]]]:
    stream = iter(lines)
    header = next(stream, "").rstrip("\r\n").split("\t")
    required = {
        "side",
        "gene",
        "sequence",
        "partner_side",
        "partner",
        "partner_sequence",
        "score",
        "flank",
    }
    if not required.issubset(header) or len(set(header)) != len(header):
        raise FormatError(
            Diagnostic("E_SCORES", "Expected a conservation --all-genes TSV header.", 1)
        )
    loci: dict[tuple[str, str], list[float]] = defaultdict(list)
    seen = set()
    k = None
    shared = None
    for i, line in enumerate(stream, 2):
        fields = line.rstrip("\r\n").split("\t")
        d = dict(zip(header, fields))
        try:
            if len(fields) != len(header) or any(
                not d[f] for f in required - {"score"}
            ):
                raise ValueError
            a, b = d["side"], d["partner_side"]
            if (a, b) not in (("A", "B"), ("B", "A"), ("AB", "AB")):
                raise ValueError
            key = tuple(
                d[f]
                for f in ("side", "sequence", "gene", "partner_sequence", "partner")
            )
            if key in seen:
                raise ValueError
            seen.add(key)
            flank = int(d["flank"])
            if flank < 0 or k not in (None, flank) or shared not in (None, a == "AB"):
                raise ValueError
            shared = a == "AB"
            k = flank
            score = float(d["score"]) if d["score"] else None
            if score is not None and not 0 <= score <= 1:
                raise ValueError
        except ValueError:
            raise FormatError(
                Diagnostic(
                    "E_SCORES",
                    "Invalid, duplicate or inconsistent conservation row.",
                    i,
                )
            ) from None
        if a != side and not (shared and side == "A"):
            continue
        seq, gene = d["sequence"], d["gene"]
        if seq not in bed.locations.get(gene, {}):
            raise FormatError(
                Diagnostic("E_COORDINATE", f"Missing BED entry for {gene} on {seq}.", i)
            )
        values = loci[seq, gene]
        if score is not None:
            values.append(score)
    data: dict[str, dict[int, list[float]]] = defaultdict(lambda: defaultdict(list))
    n = 0
    for (seq, gene), scores in loci.items():
        row = data[seq]
        if scores:
            n += 1
            loc = bed.locations[gene][seq]
            row[(loc.start + loc.end) // (2 * size)].append(mean(scores))
    if not n or k is None:
        raise FormatError(
            Diagnostic("E_NO_SCORES", "No defined scores on the selected side.")
        )
    return Landscape(len(loci), n, len(data), size, k), data


def landscape(
    lines: Iterable[str],
    *,
    bed_a: BedIndex,
    bin_size: int | None = None,
    side: str = "A",
    table: bool = False,
) -> tuple[Landscape, str]:
    if side not in ("A", "B") or (bin_size is not None and not 1 <= bin_size <= 2**53):
        raise ValueError("Use a positive bin size and side A or B.")
    size = bin_size or max(1, (max(bed_a.ends.values()) + 119) // 120)
    result, data = bins(iter(lines), bed_a, size, side)
    seqs = [s for s in bed_a.ends if s in data]
    low = set()
    output = StringIO()
    writer = csv.writer(output, delimiter="\t", lineterminator="\n")
    if table:
        writer.writerow(
            ["sequence", "start", "end", "scored_loci", "mean", "local_drop", "trough"]
        )
    for seq in seqs:
        track = data[seq]
        means = {j: mean(values) for j, values in track.items()}
        for j, v in sorted(means.items()):
            drop = None
            if all(len(track.get(i, [])) >= 3 for i in (j - 1, j, j + 1)):
                drop = min(means[j - 1], means[j + 1]) - v
                if drop >= 0.20 - 1e-12:
                    low.add((seq, j))
            if table:
                writer.writerow(
                    [
                        seq,
                        j * size,
                        (j + 1) * size,
                        len(track[j]),
                        v,
                        drop,
                        int((seq, j) in low),
                    ]
                )
    result = replace(result, troughs=len(low))
    if table:
        return result, output.getvalue()
    limit = max((bed_a.ends[s] + size - 1) // size for s in seqs)
    if limit > 10000:
        raise FormatError(
            Diagnostic(
                "E_RESOLUTION", "Increase --bin-size to at most 10,000 bins per track."
            )
        )
    width = 511 / limit
    unit, scale = (
        ("Mb", 1_000_000)
        if limit * size >= 1_000_000
        else ("kb", 1000)
        if limit * size >= 1000
        else ("bp", 1)
    )
    h = 330 + len(seqs) * 22
    f = Figure(
        h,
        "Conservation   /   Landscape",
        "Gene order across the genome",
        f"{result.scored:,} scored loci   ·   {result.flank} genes per flank   ·   {size / scale:g} {unit} bins",
    )
    f.caption(8, 181, "Mean score")
    for j, c in enumerate(SCALE):
        f.add("rect", x=164 + 32 * j, y=166, width=32, height=16, fill=c)
    f.text(154, 180, "0", "end")
    f.text(430, 180, "1", "start")
    f.add("rect", x=500, y=166, width=26, height=16, fill=MUTED, opacity=0.10)
    f.text(536, 180, "No scored loci", "start")
    for x, t in ((8.0, "Track"), (609, "Loci"), (672, "Mean")):
        f.text(x, 222, t, "start", font_weight=800)
    for i, s in enumerate(seqs):
        y = 235 + 22 * i
        row = data[s]
        f.text(8, y + 12, fit(s, 74), "start", font_weight=700)
        f.add(
            "rect",
            x=82,
            y=y,
            width=width * ((bed_a.ends[s] + size - 1) // size),
            height=15,
            fill=MUTED,
            opacity=0.10,
        )
        values = [x for group in row.values() for x in group]
        f.text(634, y + 12, f"{len(values):,}", "end", fill=MUTED)
        f.text(
            706,
            y + 12,
            f"{mean(values):.2f}" if values else "–",
            "end",
            font_weight=700,
        )
        for j, points in sorted(row.items()):
            v = mean(points)
            mark = f.add(
                "rect",
                x=82 + j * width,
                y=y,
                width=width,
                height=15,
                fill=SCALE[min(7, int(8 * v))],
            )
            title(
                mark,
                f"{s} [{j * size}, {(j + 1) * size}) bp · n={len(points)} · {v:.3f}",
            )
            if (s, j) in low:
                title(
                    f.add(
                        "path",
                        d=f"M{82 + (j + 0.5) * width:.3f} {y + 3}l-4 -7h8Z",
                        fill=INK,
                        stroke="white",
                        stroke_width=0.7,
                    ),
                    f"Local drop on {s}, bin {j + 1}",
                )
    f.add("path", d="M505 211l-4 -7h8Z", fill=INK)
    f.text(517, 213, f"{len(low)} local dips", "start")
    y = h - 85
    f.line(82, y, 593, y)
    ticks = min(5, limit)
    for j in range(ticks + 1):
        x = 82 + j * 511 / ticks
        f.line(x, y, x, y + 6)
        f.text(x, y + 23, f"{limit * size * j / ticks / scale:.4g}")
    f.text(337, y + 54, f"Position along sequence ({unit})", font_weight=700)
    return result, f.render()
