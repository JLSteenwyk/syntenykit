from io import StringIO
from xml.etree import ElementTree as ET
import json
import pytest
import jsonschema
import syntenykit as sk
from test_blocks import run, FIXTURE, SAMPLE

BED = FIXTURE.with_name("genes.bed")
DATA = BED.read_text()


def invoke(name, *args):
    response = json.loads(run(name, FIXTURE, "--bed-a", BED, *args, "--json").stdout)
    jsonschema.validate(response, json.loads(run(name, "--schema").stdout))
    return response["data"]


def test_order_and_nonadjacent():
    d = invoke(
        "stack",
        "--track",
        "aa1",
        "--track",
        "bb1",
        "--track",
        "bb2",
        "--color",
        "#112233",
        "--color",
        "#445566",
        "--color",
        "#778899",
    )
    root = ET.fromstring(d["content"])
    assert d["anchor_rows"] == 5 and d["panels"] == 2
    assert root.find('.//*[@data-gene="A.1"]').get("fill") == "#112233"
    assert len(root.findall(".//*[@data-block]")) == 5
    assert "NONADJACENT" in d["content"]
    merged = invoke("stack", "--track", "bb2,bb1", "--track", "aa1")
    assert merged["repeated_loci"] == 1 and merged["anchor_rows"] == 5


@pytest.mark.parametrize(
    "gene,flank,count,panels",
    [
        ("A.2", 0, 2, 2),
        ("A.2", 1, 4, 2),
        ("A.2", 10, 5, 2),
        ("C.8", 0, 1, 1),
        ("missing", 1, 0, 0),
    ],
)
def test_windows(gene, flank, count, panels):
    d = invoke("neighborhood", "--gene", gene, "--flank", str(flank))
    assert (d["anchor_rows"], d["panels"]) == (count, panels)
    out = StringIO()
    sk.neighborhood(
        sk.iter_blocks(StringIO(SAMPLE)),
        out,
        bed_a=sk.read_bed(StringIO(DATA)),
        gene=gene,
        flank=flank,
    )
    assert d["content"] == out.getvalue()


def test_order_unanchored_and_strands():
    bed = sk.read_bed(
        StringIO("aa1 240 250 Extra 0 -\n" + DATA.replace("A.2", "A.2 0 +"))
    )
    out = StringIO()
    sk.neighborhood(
        sk.iter_blocks(StringIO(SAMPLE)), out, bed_a=bed, gene="A.2", flank=1
    )
    root = ET.fromstring(out.getvalue())
    assert root.find('.//*[@data-gene="Extra"]').get("data-strand") == "-"
    assert root.find('.//*[@data-gene="A.2"]').get("data-strand") == "+"
    assert root.find('.//*[@data-gene="B.2"]').get("data-strand") == "."
    assert root.find('.//*[@data-gene="A.1"]') is None


def test_evidence_and_errors(tmp_path):
    data = invoke(
        "neighborhood",
        "--gene",
        "A.2",
        "--groups",
        FIXTURE.with_name("Orthogroups.tsv"),
    )
    assert data["content"].count('data-status="ambiguous"') == 2
    for name, args in [
        ("stack", ["--track", "aa1"]),
        ("neighborhood", ["--gene", "A.2", "--flank", "-1"]),
    ]:
        assert run(name, FIXTURE, "--bed-a", BED, *args, status=2).stderr
    bad = tmp_path / "bad"
    bad.write_text(SAMPLE.replace("B.2", "A.2"))
    extra = tmp_path / "more"
    extra.write_text(DATA + "bb1 35 55 A.2\n")
    assert (
        json.loads(
            run(
                "neighborhood",
                bad,
                "--bed-a",
                extra,
                "--gene",
                "A.2",
                "--json",
                status=1,
            ).stdout
        )["errors"][0]["code"]
        == "E_FOCAL_GENE"
    )


def test_long_gene_names_preserved_with_offsets():
    long_id = "long_shared_prefix_gene_10001"
    alt = "long_shared_prefix_gene_10002"
    out = StringIO()
    sk.neighborhood(
        sk.iter_blocks(StringIO(SAMPLE.replace("A.1", long_id).replace("A.3", alt))),
        out,
        gene="A.2",
        bed_a=sk.read_bed(StringIO(DATA.replace("A.1", long_id).replace("A.3", alt))),
    )
    root = ET.fromstring(out.getvalue())
    assert root.find(f'.//*[@data-gene="{long_id}"]') is not None
    labels = [e.text for e in root.findall("{*}text")]
    assert "-1" in labels and "+1" in labels
