import csv
import gzip
import json
import subprocess
from decimal import Decimal
from io import StringIO
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

import syntenykit as sk

FIXTURE = Path(__file__).parent / "fixtures" / "two_blocks.collinearity"
SAMPLE = FIXTURE.read_text(encoding="utf-8")


def test_inspection_and_filters():
    criteria = sk.BlockFilter(genes=("C.7",), min_score=Decimal("80"))
    blocks = sk.filter_blocks(sk.iter_blocks(StringIO(SAMPLE)), criteria)
    result = sk.inspect_blocks(blocks, include_anchors=True)
    assert (result.blocks, result.anchor_rows) == (1, 2)
    (record,) = result.records
    assert record.header.block_id == 1
    assert [a.gene_a for a in record.anchors] == ["A.2", "A.4"]
    assert (
        sk.inspect_blocks(sk.iter_blocks(StringIO(SAMPLE))).records[0].anchors is None
    )


def test_tsv_preserves_tokens_and_gaps():
    data = SAMPLE.replace("1e-30", "+1.00e-9999").replace("0-  1:", "0-  7:")
    out = StringIO()
    totals = sk.export_tsv(sk.iter_blocks(StringIO(data)), out)
    assert totals == sk.Validation(2, 5)
    rows = list(csv.DictReader(StringIO(out.getvalue()), delimiter="\t"))
    assert rows[0] == {
        "block_id": "0",
        "header_line": "3",
        "score": "120.0",
        "e_value": "1e-20",
        "n": "3",
        "sequence_a": "aa1",
        "sequence_b": "bb1",
        "orientation": "plus",
        "row_index": "0",
        "row_line": "4",
        "gene_a": "A.1",
        "gene_b": "B.1",
        "value": "+1.00e-9999",
    }
    assert rows[1]["row_index"] == "7"
    assert rows[-1]["row_line"] == "9"


def run(*args, stdin=None, status=0):
    proc = subprocess.run(["syntenykit", *args], input=stdin, capture_output=True)
    assert proc.returncode == status, proc
    return proc


@pytest.mark.parametrize(
    ("flags", "ids"),
    [
        (["--block-id", "1", "--block-id", "0"], [0, 1]),
        (["--gene", "A.2"], [0, 1]),
        (["--gene", "a.2"], []),
        (["--gene", "B.2", "--gene", "C.8", "--min-anchors", "3"], [0]),
        (["--sequence", "bb2", "--orientation", "minus"], [1]),
        (["--sequence", "aa1", "--max-anchors", "2"], [1]),
        (["--min-score", "120", "--max-e-value", "1e-20"], [0]),
        (["--max-e-value", "1e-400"], []),
    ],
)
def test_select(flags, ids):
    data = json.loads(run("inspect", FIXTURE, *flags, "--anchors", "--json").stdout)
    assert [item["header"]["block_id"] for item in data["data"]["records"]] == ids
    if not ids:
        assert data["warnings"][0]["code"] == "W_NO_MATCHES"


def test_filter_and_export(tmp_path):
    path = tmp_path / "space in filename.gz"
    path.write_bytes(gzip.compress(SAMPLE.encode()))
    proc = run("filter", path, "--block-id", "1")
    assert not proc.stderr
    (block,) = sk.iter_blocks(StringIO(proc.stdout.decode()))
    assert (block.header.block_id, block.anchors[0].gene_b) == (1, "C.8")
    out = tmp_path / "output file.tsv"
    response = json.loads(run("export", path, "--output", out, "--json").stdout)
    assert response["data"]["content"] is None
    assert out.read_bytes() == run("export", "-", stdin=SAMPLE.encode()).stdout
    assert run("export", path, "-o", path, status=3).stderr
    assert gzip.decompress(path.read_bytes()) == SAMPLE.encode()


@pytest.mark.parametrize("command", ["inspect", "export", "filter"])
def test_validate_entire_input(command, tmp_path):
    broken = SAMPLE.rsplit("\n", 2)[0].encode()
    args = [command, "-", "--block-id", "0"]
    out = tmp_path / "result"
    if command != "inspect":
        args.extend(["--output", out])
    assert run(*args, stdin=broken, status=1).stdout == b""
    assert not out.exists()
    failure = json.loads(run(*args, "--json", stdin=broken, status=1).stdout)
    assert failure["errors"][0]["code"] == "E_ANCHOR_COUNT"
    validator = Draft202012Validator(json.loads(run(command, "--schema").stdout))
    validator.check_schema(validator.schema)
    validator.validate(failure)
    validator.validate(json.loads(run(command, FIXTURE, "--json").stdout))


@pytest.mark.parametrize(
    "flags",
    [
        ["--min-anchors", "4", "--max-anchors", "3"],
        ["--min-anchors", "0"],
        ["--min-score", "NaN"],
        ["--max-e-value", "1e"],
        ["--block-id", "-1"],
    ],
)
def test_filter_usage(flags):
    response = json.loads(run("inspect", FIXTURE, *flags, "--json", status=2).stdout)
    assert response["errors"][0]["code"] == "E_USAGE"


def test_streaming_and_gzip_destination(tmp_path):
    # Force the CLI staging buffer onto disk and check byte-for-byte preservation.
    fields = "a" * 2050
    rows = [f"0-{i}: {fields} b{i} 0" for i in range(520)]
    sample = (
        "## Alignment 0: score=1 e_value=0 N=520 a&b plus\n" + "\n".join(rows)
    ).encode()
    out = tmp_path / "anchors.tsv.gz"
    proc = run("export", "-", "-o", out, stdin=sample)
    assert not proc.stdout and not proc.stderr
    assert gzip.decompress(out.read_bytes()) == run("export", "-", stdin=sample).stdout
