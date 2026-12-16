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


# ggpubfigs sequence colors. Reuse the same ordering in both overview plots.
TEAL, ORANGE = "#009988", "#EE7733"
PALETTE = (
    ORANGE,
    "#AA4499",
    "#0077BB",
    TEAL,
    "#CC6677",
    "#332288",
    "#44AA99",
    GOLD,
    "#CC79A7",
    "#277F8E",
    "#785EF0",
    "#AA3377",
)


def fit(label: str, width: float) -> str:
    capacity = int(width / 10)
    if len(label) <= capacity:
        return label
    if capacity < 4:
        return ""
    return label[: capacity - 1] + "…"


class Figure(Canvas):
    """Shared typography and margins for standalone figures."""

    def __init__(self, height: int, section: str, heading: str, subtitle: str):
        super().__init__(height, heading, subtitle)
        self.root.set("font-family", "Lato, Arial, sans-serif")
        self.add("rect", x=8, y=8, width=25, height=4, fill=TEAL)
        self.add("rect", x=33, y=8, width=10, height=4, fill=ORANGE)
        self.caption(8, 38, "SyntenyKIT")
        self.caption(710, 38, section, "end")
        self.line(8, 53, 712, 53, color=INK, opacity=0.55)
        self.heading(103, heading, 39)
        self.text(9, 137, subtitle, "start", font_size=17, fill=MUTED)

    def caption(self, x: float, y: float, label: str, align: str = "start") -> None:
        self.text(
            x,
            y,
            label.upper(),
            align,
            font_size=13,
            font_weight=800,
            letter_spacing=1.8,
        )

    def heading(self, y: float, label: str, size: int = 26) -> None:
        self.text(
            8, y, label, "start", font_family="C059, Georgia, serif", font_size=size
        )
