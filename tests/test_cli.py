import gzip
import os
import json
import subprocess
import sys
from dataclasses import asdict
from io import StringIO
from pathlib import Path

import jsonschema
import pytest

import syntenykit as sk

FIXTURE = Path(__file__).parent / "fixtures" / "two_blocks.collinearity"
SAMPLE = FIXTURE.read_text(encoding="utf-8")
EXPECTED = {
    "schema_version": "1",
    "tool_version": sk.__version__,
    "command": "stats",
    "ok": True,
    "data": {
        "blocks": 2,
        "anchor_rows": 5,
        "distinct_gene_ids": 9,
        "plus_blocks": 1,
        "minus_blocks": 1,
        "min_anchors": 2,
        "max_anchors": 3,
        "mean_anchors": 2.5,
    },
    "warnings": [],
    "errors": [],
}


def invoke(*args, status=0, stdin=None, prefix=("syntenykit",)):
    result = subprocess.run([*prefix, *args], input=stdin, capture_output=True)
    assert result.returncode == status, result
    assert not result.stderr
    return json.loads(result.stdout)


def test_reference_and_truncation(tmp_path):
    assert invoke("stats", FIXTURE, "--json") == EXPECTED
    path = tmp_path / "missing row.collinearity"
    path.write_text(SAMPLE.rsplit("\n", 2)[0] + "\n", encoding="utf-8")
    for command in ("validate", "stats"):
        assert invoke(command, path, "--json", status=1) == {
            **EXPECTED,
            "command": command,
            "ok": False,
            "data": None,
            "errors": [
                {
                    "code": "E_ANCHOR_COUNT",
                    "message": "Block 1 declares 2 anchors but contains 1.",
                    "line": 7,
                    "block_id": 1,
                }
            ],
        }


@pytest.mark.parametrize("command", ["validate", "stats"])
def test_interfaces(command, tmp_path):
    schema = invoke(command, "--schema")
    jsonschema.Draft202012Validator.check_schema(schema)
    validator = jsonschema.Draft202012Validator(schema)
    response = invoke(command, FIXTURE, "--json")
    validator.validate(response)
    api = getattr(sk, command)(StringIO(SAMPLE))
    assert response["data"] == asdict(api)
    assert response == invoke(
        command, FIXTURE, "--json", prefix=(sys.executable, "-m", "syntenykit")
    )
    assert response == invoke(command, FIXTURE, "--json")
    for status, args, content, code in [
        (1, ["-"], b"# comment\n", "E_EMPTY"),
        (1, ["-"], b"# comment\n\xff", "E_ENCODING"),
        (2, [], None, "E_USAGE"),
        (2, ["--bad"], None, "E_USAGE"),
        (3, [tmp_path / "absent"], None, "E_IO"),
        (3, [tmp_path], None, "E_IO"),
    ]:
        failure = invoke(command, *args, "--json", status=status, stdin=content)
        validator.validate(failure)
        assert failure["errors"][0]["code"] == code
        assert str(tmp_path) not in json.dumps(failure)
    empty = invoke(command, "-", "--json", stdin=PREAMBLE.encode())
    validator.validate(empty)
    assert empty["warnings"][0]["code"] == "W_NO_BLOCKS"


def test_input_modes(tmp_path):
    padded = "\r\n".join(
        "  " + line.replace("=", " = ").replace("&", " & ").replace("\t", "  ") + "\t"
        for line in SAMPLE.splitlines()
    )
    assert invoke("stats", "-", "--json", stdin=padded.encode()) == EXPECTED
    path = tmp_path / "example file.gz"
    path.write_bytes(gzip.compress(SAMPLE.encode()))
    assert invoke("stats", path, "--json") == EXPECTED
    for bad in [b"", b"garbage", path.read_bytes()[:-4]]:
        path.write_bytes(bad)
        result = invoke("stats", path, "--json", status=3)
        assert result["errors"][0]["code"] == "E_GZIP"


def test_discovery():
    catalogue = invoke("--describe")
    assert set(catalogue["commands"]) == {
        p.stem
        for p in (FIXTURE.parents[2] / "src" / "syntenykit" / "schemas").glob("*.json")
    }
    assert set(catalogue["exit_codes"]) == set("0123")
    assert invoke("unknown", "--json", status=2)["command"] is None
    assert (
        subprocess.check_output(["syntenykit", "--version"]).strip()
        == f"syntenykit {sk.__version__}".encode()
    )
    assert b"anchor rows=5" in subprocess.check_output(
        ["syntenykit", "validate", FIXTURE]
    )


PREAMBLE = "".join(SAMPLE.splitlines(keepends=True)[:2])


def test_empty_result():
    result = sk.stats(StringIO(PREAMBLE))
    assert result == sk.Stats(0, 0, 0, 0, 0, None, None, None)
    assert result.warnings[0].code == "W_NO_BLOCKS"


def test_self_comparison():
    text = """# comment

## Alignment 9: score=+12. e_value=0 N=2 chr.X&chr.X minus
9-0: α.1 α.1 1e-9999
# comment
9-1: Α.1 α.2 .5"""
    (block,) = sk.iter_blocks(StringIO(text))
    assert block.header.sequence_a == block.header.sequence_b == "chr.X"
    assert block.anchors[0].value == "1e-9999"
    assert block.anchors[1].line == 6
    assert sk.stats(StringIO(text)) == sk.Stats(1, 2, 3, 0, 1, 2, 2, 2.0)


@pytest.mark.parametrize(
    "text,code,line",
    [
        ("", "E_EMPTY", None),
        ("# MATCH_SIZE: 2", "E_EMPTY", None),
        ("## Alignment", "E_HEADER", 1),
        ("1-0: a b 0", "E_ORPHAN", 1),
        (SAMPLE.replace("N=3", "N=2"), "E_ANCHOR_COUNT", 3),
        (SAMPLE.replace("N=3", "N=0"), "E_HEADER", 3),
        (SAMPLE.replace("plus", "forward"), "E_HEADER", 3),
        (SAMPLE.replace("120.0", "nan"), "E_HEADER", 3),
        (SAMPLE.replace("1e-20", "1e-"), "E_HEADER", 3),
        (SAMPLE.replace("1e-30", "Infinity"), "E_ROW", 4),
        (SAMPLE.replace("0-  1", "0-  0"), "E_DUPLICATE_ROW", 5),
        (SAMPLE.replace("0-  1", "2-  1"), "E_BLOCK_ID", 5),
        (SAMPLE.replace("Alignment 1", "Alignment 0"), "E_DUPLICATE_BLOCK", 7),
        (SAMPLE + "unrecognized", "E_ROW", 10),
    ],
)
def test_invalid_content(text, code, line):
    for function in [sk.validate, sk.stats]:
        with pytest.raises(sk.FormatError) as caught:
            function(StringIO(text))
        issue = caught.value.diagnostic
        assert (issue.code, issue.line) == (code, line)


def test_unicode_inspection_in_ascii_environment():
    result = subprocess.run(
        ["syntenykit", "inspect", "-", "--anchors"],
        input=SAMPLE.replace("A.1", "α.1").encode(),
        capture_output=True,
        env={**os.environ, "PYTHONIOENCODING": "ascii"},
    )
    assert result.returncode == 0 and not result.stderr
    assert "α.1" in result.stdout.decode("utf-8")


def test_usage_and_output_conventions():
    anchors = FIXTURE.with_suffix(".anchors")
    assert (
        invoke("compare", anchors, "--format", "jcvi", anchors, "--json")["data"][
            "jaccard"
        ]
        == 1
    )
    assert (
        invoke("annotate", FIXTURE, "--groups", "", "--json", status=2)["errors"][0][
            "code"
        ]
        == "E_USAGE"
    )
    assert invoke("export", FIXTURE, "--json", "-o", "-") == invoke(
        "export", FIXTURE, "--json"
    )


def test_every_command_reports_invalid_inputs_and_usage():
    for command in invoke("--describe")["commands"]:
        extra = {
            "phylogeny": [
                "--tree",
                FIXTURE.with_name("species.nwk"),
                "--orthogroups",
                FIXTURE.with_name("Orthogroups.tsv"),
            ],
            "breakpoints": ["--bed-a", FIXTURE.with_name("genes.bed")],
            "landscape": ["--bed-a", FIXTURE.with_name("genes.bed")],
            "stack": [
                "--bed-a",
                FIXTURE.with_name("genes.bed"),
                "--track",
                "aa1",
                "--track",
                "bb1",
            ],
            "conservation": [
                "--bed-a",
                FIXTURE.with_name("genes.bed"),
                "--gene",
                "A.2",
            ],
            "neighborhood": [
                "--bed-a",
                FIXTURE.with_name("genes.bed"),
                "--gene",
                "A.2",
            ],
            "compare": [FIXTURE],
            "annotate": ["--groups", FIXTURE.with_name("Orthogroups.tsv")],
        }.get(command, [])
        schema = invoke(command, "--schema")
        validator = jsonschema.Draft202012Validator(schema)
        for failure in (
            invoke(command, "--json", status=2),
            invoke(
                command, "-", *extra, "--json", stdin=b"## Alignment broken\n", status=1
            ),
        ):
            validator.validate(failure)
            assert not failure["ok"] and failure["data"] is None
