import json
from io import StringIO

import jsonschema
import pytest
from test_blocks import FIXTURE, SAMPLE, run

import syntenykit as sk

JCVI = FIXTURE.with_suffix(".anchors")
PAIRS = JCVI.read_text(encoding="utf-8")


@pytest.mark.parametrize("path,fmt", [(FIXTURE, "mcscanx"), (JCVI, "jcvi")])
def test_roundtrip(path, fmt):
    source = path.read_text(encoding="utf-8")
    records = list(sk.iter_blocks(StringIO(source), format=fmt))
    tsv = run("export", path, "--format", fmt).stdout
    assert list(sk.iter_blocks(StringIO(tsv.decode()), format="tsv")) == records
    assert run("export", "-", "--format", "tsv", stdin=tsv).stdout == tsv
    for command in ("validate", "stats", "inspect"):
        flags = ["--anchors"] if command == "inspect" else []
        original = json.loads(
            run(command, path, "--format", fmt, *flags, "--json").stdout
        )
        reopened = json.loads(
            run(command, "-", "--format", "tsv", *flags, "--json", stdin=tsv).stdout
        )
        assert reopened == original
        jsonschema.validate(original, json.loads(run(command, "--schema").stdout))


def test_jcvi_unknowns():
    blocks = list(sk.iter_blocks(StringIO(PAIRS), format="jcvi"))
    assert [b.header.n for b in blocks] == [3, 2]
    assert blocks[0].anchors[1].value == "78L"
    assert blocks[0].header.orientation is None
    assert blocks[1].header.sequence_a is None
    assert sk.stats(StringIO(PAIRS), format="jcvi").unknown_blocks == 2
    data = json.loads(run("stats", JCVI, "--format", "jcvi", "--json").stdout)["data"]
    assert (data["plus_blocks"], data["minus_blocks"], data["unknown_blocks"]) == (
        0,
        0,
        2,
    )
    assert (
        run("filter", JCVI, "--format", "jcvi", "--block-id", "1").stdout.decode()
        == PAIRS[PAIRS.rindex("###") :]
    )
    assert (
        b"Unknown (2)"
        in run(
            "plot",
            JCVI,
            "--format",
            "jcvi",
            "--kind",
            "links",
            "--bed-a",
            FIXTURE.with_name("genes.bed"),
        ).stdout
    )
    with pytest.raises(sk.FormatError):
        sk.write_collinearity(blocks, StringIO())


@pytest.mark.parametrize(
    ("data", "line"),
    [
        ("a b 2", 1),
        ("###\n###", 1),
        ("###\na b 2\n###", 3),
        ("###\na b", 2),
        ("###\na b NaN", 2),
        ("###\na b 2LL", 2),
        ("###\na b 2 extra", 2),
    ],
)
def test_invalid_jcvi(data, line):
    with pytest.raises(sk.FormatError) as exc:
        sk.validate(StringIO(data), format="jcvi")
    assert exc.value.diagnostic.line == line


def test_tsv_validates_physical_lines_and_provenance():
    tsv = StringIO()
    sk.export_tsv(sk.iter_blocks(StringIO(SAMPLE)), tsv)
    lines = tsv.getvalue().splitlines(keepends=True)
    for data, line in [
        (lines[1:], 1),
        (lines[:3], 2),
        (lines[:5], 5),
        (lines[:2] + lines[1:], 3),
        ([lines[0], lines[1].replace("120.0", "inf")] + lines[2:], 2),
        (lines[:2] + [lines[2].replace("120.0", "119")] + lines[3:], 3),
        (lines[:2] + [lines[2].replace("B.2", "bad gene")] + lines[3:], 3),
    ]:
        with pytest.raises(sk.FormatError) as exc:
            sk.stats(data, format="tsv")
        assert exc.value.diagnostic.line == line
    assert sk.validate(lines[:1], format="tsv").warnings
    with pytest.raises(ValueError):
        list(sk.iter_blocks(lines, format="bad"))


def test_quote_roundtrip():
    source = SAMPLE.replace("A.1", '"Q<"&α')
    blocks = list(sk.iter_blocks(StringIO(source)))
    dest = StringIO()
    sk.export_tsv(blocks, dest)
    assert blocks == list(sk.iter_blocks(StringIO(dest.getvalue()), format="tsv"))


def test_long_quoted_tsv_field_roundtrip():
    import csv

    limit = csv.field_size_limit()
    gene = 'A."' + "Q" * 150000
    source = SAMPLE.replace("A.2", gene)
    blocks = list(sk.iter_blocks(StringIO(source)))
    dest = StringIO()
    sk.export_tsv(blocks, dest)
    assert list(sk.iter_blocks(StringIO(dest.getvalue()), format="tsv")) == blocks
    assert csv.field_size_limit() == limit


def test_invalid_quoting_is_located():
    with pytest.raises(sk.FormatError) as exc:
        sk.stats(['"bad\tquote\n'], format="tsv")
    assert exc.value.diagnostic.code == "E_TSV" and exc.value.diagnostic.line == 1
