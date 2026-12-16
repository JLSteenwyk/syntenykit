import gzip
import json
from pathlib import Path
from xml.etree import ElementTree as ET

import jsonschema
import pytest

import syntenykit as sk
from test_blocks import run

DOCS = Path(__file__).parents[1] / "docs"


@pytest.mark.parametrize("kind,count", [("validation", 9), ("comparison", 4)])
def test_public_reports(kind, count, tmp_path):
    path = DOCS / (kind + ".jsonl")
    summary, svg = sk.benchmark(
        path.read_text(encoding="utf-8").splitlines(), kind=kind
    )
    assert summary == sk.Benchmark(kind, 2, count)
    labels = list(ET.fromstring(svg).itertext())
    assert "Human–mouse" in labels and "Fission yeasts" in labels
    assert ("0.860" if kind == "comparison" else "0.527") in labels
    args = ["benchmark", path, "--kind", kind]
    assert run(*args).stdout.decode() == svg
    schema = json.loads(run("benchmark", "--schema").stdout)
    response = json.loads(run(*args, "--json").stdout)
    jsonschema.validate(response, schema)
    assert response["data"]["content"] == svg
    gz = tmp_path / "report name.gz"
    gz.write_bytes(gzip.compress(path.read_bytes()))
    assert run("benchmark", gz, "--kind", kind).stdout.decode() == svg
    out = tmp_path / "figure.svg"
    run(*args, "-o", out)
    assert out.read_bytes() == svg.encode()
    run(*args, "-o", out, status=3)


@pytest.mark.parametrize(
    "bad",
    [
        "{}",
        "[]",
        "null",
        "broken",
        '{"flank":2,"n":3,"mean":1.1,"shuffled_mean":0}',
        '{"flank":2,"n":3,"mean":NaN,"shuffled_mean":0}',
    ],
)
def test_invalid_measurement(bad):
    with pytest.raises(sk.FormatError) as err:
        sk.benchmark(['{"dataset":"Test"}', bad])
    assert err.value.diagnostic.line == 2
    assert err.value.diagnostic.code == "E_BENCHMARK"


def test_custom_signed_and_equal_values():
    report = {
        "dataset": "A & B",
        "pairs": 40,
        "inside": 20,
        "results": {
            "2": {"pearson": -0.5},
            "10": {"pearson": 0.75, "inside": 0.1, "outside": 0.1},
        },
    }
    s, svg = sk.benchmark([json.dumps(report)], kind="comparison")
    assert s.rows == 2 and "A &amp; B" in svg and "-0.500" in svg
    ET.fromstring(svg)


def test_failure_leaves_no_output(tmp_path):
    path = tmp_path / "invalid.jsonl"
    path.write_text('{"dataset":"X"}\n{"flank":2,"n":3,"mean":1,"shuffled_mean":0}\n{}')
    dest = tmp_path / "out.svg"
    result = json.loads(run("benchmark", path, "--json", "-o", dest, status=1).stdout)
    assert result["errors"][0]["line"] == 3 and not dest.exists()
    run("benchmark", path, "--dpi", "300", status=2)


def test_gallery_exports():
    pytest.importorskip("cairosvg")
    gallery = DOCS.parent / "examples" / "gallery"
    for i in range(1, 22):
        svg = (gallery / f"figure-{i:02}.svg").read_text(encoding="utf-8")
        assert sk.export_figure(svg, "png", dpi=72).startswith(b"\x89PNG")
        assert sk.export_figure(svg, "pdf").startswith(b"%PDF")


def test_validation_stdin_and_png(tmp_path):
    source = (DOCS / "validation.jsonl").read_bytes()
    assert run("benchmark", "-", stdin=source).stdout == (
        DOCS.parent / "examples/gallery/figure-13.svg"
    ).read_bytes().replace(b"\r\n", b"\n")
    pytest.importorskip("cairosvg")
    path = tmp_path / "validation.png"
    run("benchmark", "-", "--dpi", "100", "-o", path, stdin=source)
    assert path.read_bytes().startswith(b"\x89PNG")
