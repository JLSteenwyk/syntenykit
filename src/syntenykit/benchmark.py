"""Plot aggregate validation or method-comparison JSONL without running a caller."""

import json
from dataclasses import dataclass
from typing import Iterable, Literal

from .model import Diagnostic, FormatError
from .svg import BLUE, MUTED, ROSE, Figure, fit

BenchmarkKind = Literal["validation", "comparison"]


@dataclass(frozen=True)
class Benchmark:
    kind: BenchmarkKind
    datasets: int
    rows: int

    @property
    def warnings(self) -> tuple[Diagnostic, ...]:
        return ()


@dataclass(frozen=True)
class _Row:
    name: str
    note: str
    first: float
    second: float


def _count(x: object) -> int:
    if type(x) is not int or not 0 < x <= 2**53:
        raise ValueError
    return x


def _metric(x: object, minimum: int = 0) -> float:
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not minimum <= x <= 1:
        raise ValueError
    return float(x)


def _error(line: int | None, message: str) -> FormatError:
    return FormatError(Diagnostic("E_BENCHMARK", message, line))


def _rows(
    lines: Iterable[str], kind: BenchmarkKind
) -> tuple[int, list[_Row], list[_Row]]:
    top: list[_Row] = []
    bottom: list[_Row] = []
    seen: set[str] = set()
    current = ""
    header = 0
    flanks: set[int] = set()
    for number, line in enumerate(lines, 1):
        if not line.strip():
            continue
        try:
            row = json.loads(line)
            if not isinstance(row, dict):
                raise ValueError
            if (
                kind == "comparison"
                and "files" in row
                and "dataset" not in row
                and not seen
            ):
                for key in ("files", "blocks", "anchors"):
                    _count(row[key])
                continue
            if "dataset" in row:
                if header and not flanks and kind == "validation":
                    raise _error(header, "Dataset has no flank records.")
                label = row["dataset"]
                if not isinstance(label, str) or not label.strip() or label in seen:
                    raise ValueError
                seen.add(label)
                current = {"yeast": "Fission yeasts", "mammal": "Human–mouse"}.get(
                    label, label
                )
                flanks.clear()
                header = number
                if kind == "validation":
                    if "results" in row or "flank" in row:
                        raise ValueError
                    continue
            if not current:
                raise ValueError
            if kind == "comparison":
                if "dataset" not in row:
                    raise ValueError
                total, inside = _count(row["pairs"]), _count(row["inside"])
                if inside >= total:
                    raise ValueError
                a, b = row["results"]["10"], row["results"]["2"]
                top.append(
                    _Row(
                        current,
                        f"{total:,} pairs",
                        _metric(a["pearson"], -1),
                        _metric(b["pearson"], -1),
                    )
                )
                bottom.append(
                    _Row(
                        current,
                        f"{inside:,} inside · {total - inside:,} outside",
                        _metric(a["outside"]),
                        _metric(a["inside"]),
                    )
                )
            else:
                k = _count(row["flank"])
                if k in flanks:
                    raise ValueError
                flanks.add(k)
                top.append(
                    _Row(
                        current,
                        f"{k} per flank · {_count(row['n']):,} pairs",
                        _metric(row["shuffled_mean"]),
                        _metric(row["mean"]),
                    )
                )
                distance = row.get("by_distance", {})
                if not isinstance(distance, dict):
                    raise ValueError
                if distance:
                    edge, interior = distance["edge"], distance["interior"]
                    bottom.append(
                        _Row(
                            current,
                            f"{k} per flank · {_count(edge['n']):,} / {_count(interior['n']):,}",
                            _metric(edge["mean"]),
                            _metric(interior["mean"]),
                        )
                    )
        except FormatError:
            raise
        except (ValueError, TypeError, KeyError, RecursionError):
            raise _error(
                number, f"Invalid {kind} record. Check dataset, counts and metrics."
            ) from None
    if not top or (kind == "validation" and not flanks):
        raise _error(header or None, "Expected a dataset with benchmark measurements.")
    return len(seen), top, bottom


def _point(f: Figure, x: float, y: float, first: bool) -> None:
    if first:
        f.add("path", d=f"M{x:.3f} {y - 7}l7 7 -7 7 -7 -7Z", fill=ROSE)
    else:
        f.add("circle", cx=x, cy=y, r=6, fill=BLUE)


def _panel(
    f: Figure,
    y: int,
    heading: str,
    labels: tuple[str, str],
    rows: list[_Row],
    step: int,
) -> int:
    f.heading(y, heading, 24)
    for j, label in enumerate(labels):
        x = 233.0 + j * 240
        _point(f, x, y + 32, j == 0)
        f.text(
            x + 15,
            y + 37,
            label,
            "start",
            font_size=14,
            font_weight=700,
            fill=ROSE if not j else BLUE,
        )
    signed = any(min(r.first, r.second) < 0 for r in rows)
    ticks = 4 if signed else 5
    start = y + 55
    end = start + step * len(rows)
    for i in range(ticks + 1):
        x = 245 + i * 410 / ticks
        f.line(x, start, x, end, opacity=0.15)
        f.text(
            x,
            end + 22,
            f"{(2 * i / ticks - 1 if signed else i / ticks):.1f}",
            fill=MUTED,
        )
    for index, r in enumerate(rows):
        cy = start + (index + 0.5) * step
        f.text(8, cy - 2, fit(r.name, 170), "start", font_size=15, font_weight=800)
        f.text(
            8,
            cy + 15,
            r.note,
            "start",
            fill=MUTED,
            font_size=min(12, 310 / len(r.note)),
        )
        a, b = [245 + 410 * ((v + 1) / 2 if signed else v) for v in (r.first, r.second)]
        f.line(a, cy, b, cy, width=2, opacity=0.45)
        for first, u, value, sign in [(True, a, r.first, -1), (False, b, r.second, 1)]:
            direction = sign if a <= b else -sign
            yy = cy + sign * 6 if abs(a - b) < 15 else cy
            _point(f, u, yy, first)
            f.text(
                u + direction * 11,
                yy + 4,
                f"{value:.3f}",
                "end" if direction < 0 else "start",
                fill=ROSE if first else BLUE,
                font_weight=800,
            )
    return end + 50


def benchmark(
    lines: Iterable[str], *, kind: BenchmarkKind = "validation"
) -> tuple[Benchmark, str]:
    """Return a summary and an editable paired-dot plot from benchmark JSONL."""
    if kind not in ("validation", "comparison"):
        raise ValueError("Choose validation or comparison.")
    count, top, bottom = _rows(lines, kind)
    validation = kind == "validation"
    step = 51 if validation else 84
    height = 195 + (155 if bottom else 0) + step * (len(top) + len(bottom)) + 111
    f = Figure(
        height,
        "Benchmarks   /   " + kind,
        "How much order persists?" if validation else "How do the methods compare?",
        "Mean conservation by dataset and number of genes per flank."
        if validation
        else "Agreement with Ensembl GOC and support in MCScanX blocks.",
    )
    y = _panel(
        f,
        195,
        "Observed and shuffled pairs"
        if validation
        else "Pearson correlation with Ensembl GOC",
        ("Shuffled", "Observed")
        if validation
        else ("10 genes per flank", "2 genes per flank"),
        top,
        step,
    )
    if bottom:
        f.line(8, y, 710, y, opacity=0.24)
        _panel(
            f,
            y + 50,
            "Distance to the nearest alignment boundary"
            if validation
            else "Mean score at 10 genes per flank",
            ("Under 250 kb", "250 kb or farther")
            if validation
            else ("Outside blocks", "Inside blocks"),
            bottom,
            step,
        )
    return Benchmark(kind, count, len(top) + len(bottom)), f.render()
