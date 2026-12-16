"""Optional figure styling and binary export of SyntenyKIT SVG output."""

import re
from dataclasses import dataclass
from typing import Literal
from xml.etree import ElementTree as ET

from .svg import GOLD, INK, MUTED, ORANGE, PALETTE, ROSE, TEAL, Canvas

# Okabe–Ito hues, with darker accents for small marks.
SAFE = (
    "#D55E00",
    "#CC79A7",
    "#0072B2",
    "#009E73",
    "#E69F00",
    "#332288",
    "#56B4E9",
    "#F0E442",
)


@dataclass(frozen=True)
class FigureStyle:
    theme: Literal["default", "colorblind", "grayscale"] = "default"
    palette: tuple[str, ...] = ()
    labels: tuple[tuple[str, str], ...] = ()
    font: str | None = None
    title: str | None = None
    width_mm: float | None = None
    height_mm: float | None = None
    opacity: float | None = None
    gene_gap: float | None = None

    def __post_init__(self) -> None:
        if any(not source or not label for source, label in self.labels) or len(
            dict(self.labels)
        ) != len(self.labels):
            raise ValueError(
                "Each label needs a unique original ID and nonempty replacement."
            )
        if self.theme not in ("default", "colorblind", "grayscale"):
            raise ValueError("Unknown figure theme.")
        if self.palette and (
            self.theme != "default"
            or len(self.palette) < 2
            or any(not re.fullmatch("#[0-9a-fA-F]{6}", c) for c in self.palette)
        ):
            raise ValueError(
                "Provide at least two #RRGGBB colors with the default theme."
            )
        if any(
            x is not None and not 1 <= x <= 2000
            for x in (self.width_mm, self.height_mm)
        ):
            raise ValueError("Dimensions must be between 1 and 2000 mm.")
        if self.opacity is not None and not 0 <= self.opacity <= 1:
            raise ValueError("Opacity must be between zero and one.")
        if self.gene_gap is not None and not 0 <= self.gene_gap <= 0.9:
            raise ValueError("Gene gap must be between zero and 0.9.")
        if self.title is not None and not 1 <= len(self.title) <= 100:
            raise ValueError("Use a title of 1 to 100 characters.")
        if self.font is not None and not re.fullmatch(r"[\w ,.-]{1,100}", self.font):
            raise ValueError("Expected a font family name.")

    def _colors(self) -> dict[str, str]:
        if self.palette:
            keys = (
                TEAL,
                ORANGE,
                ROSE,
                GOLD,
                MUTED,
                *[c for c in PALETTE if c not in (TEAL, ORANGE, GOLD)],
            )
            return {k: self.palette[i % len(self.palette)] for i, k in enumerate(keys)}
        if self.theme == "colorblind":
            colors = {k: SAFE[i % len(SAFE)] for i, k in enumerate(PALETTE)}
            colors.update(
                {TEAL: "#0072B2", ORANGE: "#D55E00", ROSE: "#CC79A7", GOLD: "#E69F00"}
            )
            return colors
        return {}

    def render(self, canvas: Canvas) -> str:
        root = canvas.root
        ratio = float(root.attrib["viewBox"].split()[3]) / canvas.width
        if self.width_mm or self.height_mm:
            width = self.width_mm or (self.height_mm or 180) / ratio
            root.set("width", f"{width:g}mm")
            root.set("height", f"{self.height_mm or width * ratio:g}mm")
        if self == FigureStyle():
            return canvas.render()
        colors = self._colors()
        gray = {
            TEAL: "#222222",
            ORANGE: "#999999",
            ROSE: "#555555",
            GOLD: "#AAAAAA",
            MUTED: "#707070",
            INK: "#111111",
        }
        labels = dict(self.labels)
        for node in root.iter():
            if node.tag == "text" and node.text in labels:
                node.text = labels[node.text]
            if self.font and "font-family" in node.attrib:
                node.set("font-family", self.font)
            if self.title:
                if node is root.find("title"):
                    node.text = self.title
                if (
                    node.tag == "text"
                    and node.get("y") == "103"
                    and node.get("x") == "8"
                ):
                    node.text = self.title
                    node.set("font-size", str(min(39, 1000 / len(self.title))))
            for attr in ("fill", "stroke", "stop-color"):
                old = node.get(attr, "")
                if old in colors:
                    node.set(attr, colors[old])
                elif self.theme == "grayscale" and re.fullmatch("#[a-fA-F0-9]{6}", old):
                    value = round(
                        sum(
                            w * int(old[i : i + 2], 16)
                            for i, w in [(1, 0.299), (3, 0.587), (5, 0.114)]
                        )
                    )
                    node.set(attr, gray.get(old, "#" + f"{value:02x}" * 3))
            if (
                self.opacity is not None
                and node.tag == "path"
                and "data-block" in node.attrib
                and "data-x" not in node.attrib
            ):
                node.set(
                    "stroke-opacity" if node.get("fill") == "none" else "fill-opacity",
                    str(self.opacity),
                )
        return canvas.render()


def export_figure(svg: str, format: Literal["png", "pdf"], *, dpi: int = 300) -> bytes:
    """Convert trusted, locally generated SyntenyKIT SVG with optional CairoSVG."""
    if format not in ("png", "pdf") or not 72 <= dpi <= 1200:
        raise ValueError("Use png or pdf and 72–1200 dpi.")
    root = ET.fromstring(svg)
    dims = [float(root.attrib[k].removesuffix("mm")) for k in ("width", "height")]
    if format == "png" and (
        max(dims) * dpi / 25.4 > 32760
        or dims[0] * dims[1] * (dpi / 25.4) ** 2 > 80000000
    ):
        raise ValueError("PNG is too large. Reduce the dimensions or DPI.")
    try:
        import cairosvg  # type: ignore[import]
    except (ImportError, OSError) as exc:
        raise ValueError(
            "PNG and PDF require syntenykit[export] and the Cairo library."
        ) from exc
    convert = cairosvg.svg2png if format == "png" else cairosvg.svg2pdf
    return convert(bytestring=svg.encode("utf-8"), dpi=dpi)
