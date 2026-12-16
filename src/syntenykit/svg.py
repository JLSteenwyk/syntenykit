"""Editable SVG primitives for figures at 180 mm print width."""

import re
from xml.etree import ElementTree as ET

# ggpubfigs / pypubfigs contrast_three and cividis_eight (Steenwyk & Rokas 2021).
# https://doi.org/10.1128/MRA.00871-21
BLUE, ROSE, GOLD = "#004488", "#BB5566", "#DDAA33"
INK, MUTED = "#00204D", "#4B546C"
INVALID_XML = re.compile("[\x00-\x08\x0b\x0c\x0e-\x1f\ufffe\uffff]")


def coord(value: float) -> str:
    return f"{value:.3f}".rstrip("0").rstrip(".")


def title(node: ET.Element, text: str) -> None:
    ET.SubElement(node, "title").text = text


class Canvas:
    width = 720

    def __init__(self, height: int, name: str, description: str):
        self.root = ET.Element(
            "svg",
            {
                "xmlns": "http://www.w3.org/2000/svg",
                "width": "180mm",
                "height": f"{height / 4:g}mm",
                "viewBox": f"0 0 {self.width} {height}",
                "role": "img",
                "font-family": "DejaVu Sans, sans-serif",
                "font-size": "12",
                "fill": INK,
            },
        )
        title(self.root, name)
        ET.SubElement(self.root, "desc").text = description
        self.add("rect", width=self.width, height=height, fill="white")

    def add(self, tag: str, **attrs: str | float) -> ET.Element:
        return ET.SubElement(
            self.root,
            tag,
            {
                k.replace("_", "-"): (coord(v) if isinstance(v, float) else str(v))
                for k, v in attrs.items()
            },
        )

    def text(
        self,
        x: float,
        y: float,
        label: str,
        align: str = "middle",
        **attrs: str | float,
    ) -> None:
        self.add("text", x=x, y=y, text_anchor=align, **attrs).text = label

    def line(
        self,
        x1: float,
        y1: float,
        x2: float,
        y2: float,
        *,
        color: str = MUTED,
        opacity: float = 1,
        width: float = 1,
    ) -> None:
        self.add(
            "line",
            x1=x1,
            y1=y1,
            x2=x2,
            y2=y2,
            stroke=color,
            stroke_opacity=opacity,
            stroke_width=width,
        )

    def render(self) -> str:
        # Input IDs are opaque. Escape markup and replace control characters XML cannot encode.
        return (
            INVALID_XML.sub("\ufffd", ET.tostring(self.root, encoding="unicode")) + "\n"
        )
