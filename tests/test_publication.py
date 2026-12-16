import json
from io import StringIO
from xml.etree import ElementTree as ET
import pytest
from test_blocks import FIXTURE, SAMPLE, run
import syntenykit as sk

BED = FIXTURE.with_name("genes.bed")
ARGS = ("neighborhood", FIXTURE, "--gene", "A.2", "--bed-a", BED)


def test_styling():
    svg = run(
        *ARGS,
        "--title",
        "Test & <result>",
        "--rename",
        "A.2=Query",
        "--gene-gap",
        ".45",
        "--font",
        "DejaVu Sans",
        "--width-mm",
        "100",
        "--height-mm",
        "120",
        "--theme",
        "grayscale",
        "--opacity",
        "0.23",
    ).stdout
    root = ET.fromstring(svg)
    assert root.attrib["width"] == "100mm" and root.attrib["height"] == "120mm"
    assert root.attrib["font-family"] == "DejaVu Sans"
    assert root[0].text == "Test & <result>"
    assert "Query" in list(root.itertext())
    assert {e.attrib["fill-opacity"] for e in root.findall(".//*[@data-block]")} == {
        "0.23"
    }
    assert not any("#009988" in str(e.attrib) for e in root.iter())
    out = StringIO()
    sk.neighborhood(
        sk.iter_blocks(StringIO(SAMPLE)),
        out,
        gene="A.2",
        bed_a=sk.read_bed(BED.read_text().splitlines()),
        style=sk.FigureStyle(palette=("#010203", "#66CC99")),
    )
    assert "#010203" in out.getvalue() and "#66CC99" in out.getvalue()


@pytest.mark.parametrize(
    "args",
    [
        ["--palette", "red"],
        ["--width-mm", "nan"],
        ["--dpi", "0"],
        ["--opacity", "1.1"],
        ["--gene-gap", "-1"],
    ],
)
def test_reject_invalid_style(args):
    assert (
        json.loads(run(*ARGS, *args, "--json", status=2).stdout)["errors"][0]["code"]
        == "E_USAGE"
    )


def test_binary_export(tmp_path):
    pytest.importorskip("cairosvg")
    for suffix, magic in [(".pdf", b"%PDF"), (".png", b"\x89PNG")]:
        path = tmp_path / ("local figure" + suffix)
        args = (*ARGS, "--theme", "colorblind", "-o", path, "--json")
        assert json.loads(run(*args).stdout)["data"]["content"] is None
        original = path.read_bytes()
        assert original.startswith(magic)
        assert (
            json.loads(run(*args, status=3).stdout)["errors"][0]["code"] == "E_EXISTS"
        )
        assert path.read_bytes() == original
