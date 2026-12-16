import json
import xml.etree.ElementTree as ET
from io import StringIO

import jsonschema
import pytest
from test_blocks import FIXTURE, SAMPLE, run

import syntenykit as sk

BED = FIXTURE.with_name("genes.bed")
COORDS = BED.read_text(encoding="utf-8")
NS = {"svg": "http://www.w3.org/2000/svg"}


@pytest.mark.parametrize("kind", ["sizes", "links", "dotplot", "matrix", "map"])
def test_svg_cli_and_api(kind):
    args = ["plot", FIXTURE, "--kind", kind]
    bed = None
    if kind != "sizes":
        args.extend(["--bed-a", BED])
        bed = sk.read_bed(StringIO(COORDS))
    output = StringIO()
    result = sk.plot(sk.iter_blocks(StringIO(SAMPLE)), output, kind=kind, bed_a=bed)
    assert (result.anchor_rows, result.blocks) == (5, 2)
    svg = run(*args).stdout
    assert svg.decode() == output.getvalue()
    assert svg == run(*args).stdout
    root = ET.fromstring(svg)
    assert root.find("svg:desc", NS).text
    assert root.attrib["width"] == "180mm"
    if kind == "matrix":
        cells = root.findall(".//*[@data-count]")
        assert {
            (c.get("data-a"), c.get("data-b")): int(c.get("data-count")) for c in cells
        } == {("aa1", "bb1"): 3, ("aa1", "bb2"): 2}
        assert (
            float(cells[0].get("r")) / float(cells[1].get("r"))
        ) ** 2 == pytest.approx(1.5, rel=1e-4)
    elif kind == "sizes":
        assert (
            sum(int(b.attrib["data-count"]) for b in root.findall(".//*[@data-count]"))
            == 2
        )
    else:
        assert len(root.findall(".//*[@data-block]")) == 5
        assert "aa1" in "".join(root.itertext())
    response = json.loads(run(*args, "--json").stdout)
    assert response["data"]["content"] == svg.decode()
    jsonschema.validate(response, json.loads(run("plot", "--schema").stdout))


@pytest.mark.parametrize(
    "invalid", ["", "aa1 a 50 A.2", "aa1 99 0 A.2", "aa1 -1 50 A.2", COORDS * 2]
)
def test_invalid_bed(invalid):
    with pytest.raises(sk.FormatError) as exc:
        sk.read_bed(StringIO(invalid))
    assert exc.value.diagnostic.code == "E_BED"


def test_mapping_checks(tmp_path):
    partial = tmp_path / "partial.bed"
    partial.write_text(COORDS.replace("C.7", "C.07"))
    args = ["plot", FIXTURE, "--kind", "links"]
    assert run(*args, status=2).stderr
    response = json.loads(run(*args, "--bed-a", partial, "--json", status=1).stdout)
    error = response["errors"][0]
    assert (error["code"], error["block_id"], error["line"]) == ("E_COORDINATE", 1, 9)
    # Selecting a single block only requires its own coordinates.
    assert run(*args, "--bed-a", partial, "--block-id", "0").stdout


def test_dotplot_uses_bed_midpoints_and_escapes_ids():
    sample = SAMPLE.replace("A.2", 'α<&"').replace("aa1", "<seq>")
    bed = sk.read_bed(StringIO(COORDS.replace("A.2", 'α<&"').replace("aa1", "<seq>")))
    output = StringIO()
    sk.plot(
        sk.iter_blocks(StringIO(sample)), output, kind="dotplot", bed_a=bed, bed_b=bed
    )
    root = ET.fromstring(output.getvalue())
    assert 'α<&"' in "".join(root.itertext())
    anchors = root.findall(".//*[@data-block]")
    xs = [float(p.attrib["data-x"]) for p in anchors]
    assert xs[1] == xs[3] and xs[0] < xs[1] < xs[2] < xs[-1]
    assert (xs[1] - xs[0]) / (xs[2] - xs[0]) == pytest.approx(
        (335 - 140) / (587.5 - 140), abs=0.0001
    )


def test_binned_distribution_counts_long_tail():
    data = []
    sizes = (1, 2, 4, 5, 7, 11, 13, 512)
    for i, size in enumerate(sizes):
        data.append(f"## Alignment {i}: score=1 e_value=0 N={size} a&b plus")
        data.extend(f"{i}-{j}: a{j} b{j} 0" for j in range(size))
    out = StringIO()
    result = sk.plot(sk.iter_blocks(data), out)
    root = ET.fromstring(out.getvalue())
    bars = root.findall(".//*[@data-count]")
    assert result.anchor_rows == sum(sizes)
    assert sum(int(bar.attrib["data-count"]) for bar in bars) == len(sizes)
    assert len(bars) > 2


def test_jcvi_requires_unique_coordinates_without_sequence_labels():
    ambiguous = sk.read_bed(StringIO(COORDS + "elsewhere\t0\t10\tA.2\n"))
    with pytest.raises(sk.FormatError) as exc:
        sk.plot(
            sk.iter_blocks(["###", "A.2 B.2 100"], format="jcvi"),
            StringIO(),
            kind="dotplot",
            bed_a=ambiguous,
        )
    assert (
        exc.value.diagnostic.code == "E_COORDINATE" and exc.value.diagnostic.line == 2
    )


@pytest.mark.parametrize("kind", ["map", "matrix"])
def test_overview_sides_and_validation(kind):
    args = ["plot", FIXTURE, "--kind", kind]
    assert run(*args, status=2).stderr
    assert run(
        *args,
        "--bed-a",
        BED,
        "--groups",
        FIXTURE.with_name("Orthogroups.tsv"),
        status=2,
    ).stderr
    assert not run(*args, "--bed-a", BED, "--block-id", "99").stdout
    # A sequence label can appear on both sides with different extents.
    sample = SAMPLE.replace("bb1", "aa1").replace("bb2", "aa1")
    second = sk.read_bed(
        StringIO(
            COORDS.replace("aa1", "other").replace("bb1", "aa1").replace("bb2", "aa1")
        )
    )
    output = StringIO()
    sk.plot(
        sk.iter_blocks(StringIO(sample)),
        output,
        kind=kind,
        bed_a=sk.read_bed(StringIO(COORDS)),
        bed_b=second,
    )
    root = ET.fromstring(output.getvalue())
    if kind == "matrix":
        assert root.find(".//*[@data-count]").attrib["data-count"] == "5"
    else:
        assert "A · aa1 · 950 bp" in "".join(root.itertext())
        assert "B · aa1 · 535 bp" in "".join(root.itertext())
        assert len(root.findall(".//*[@data-block]")) == 5


def test_detail_enlarges_most_populated_row_once():
    blocks = list(sk.iter_blocks(StringIO(SAMPLE)))
    out = StringIO()
    sk.plot(blocks * 3, out, kind="dotplot", bed_a=sk.read_bed(StringIO(COORDS)))
    root = ET.fromstring(out.getvalue())
    assert "Inside bb1" in "".join(root.itertext())
    assert "60.0%" in "".join(root.itertext())
    assert len(root.findall(".//*[@data-block]")) == 15


def test_species_selection_compares_memberships():
    svg = run(
        "plot",
        FIXTURE,
        "--kind",
        "links",
        "--bed-a",
        BED,
        "--groups",
        FIXTURE.with_name("Orthogroups.tsv"),
        "--species-a",
        "Alpha",
        "--species-b",
        "Beta",
    ).stdout
    root = ET.fromstring(svg)
    labels = "".join(root.itertext())
    assert "All columns · A.2 × C.8 · ambiguous" in labels
    assert "Alpha × Beta · A.2 × C.8 · shared" in labels
    assert [e.get("data-status") for e in root.findall(".//*[@data-block]")] == [
        "shared",
        "shared",
        "disjoint",
        "shared",
        "unmapped",
    ]
