import csv
import gzip
import json
import random
from io import StringIO
import pytest
import jsonschema
import syntenykit as sk
from test_blocks import run, FIXTURE, SAMPLE

BED = FIXTURE.with_name("genes.bed")
ARGS = ["conservation", FIXTURE, "--bed-a", BED, "--all-genes"]


def test_table_round_trip(tmp_path):
    bed = sk.read_bed(BED.read_text().splitlines())
    out = StringIO()
    summary = sk.write_conservation(sk.iter_blocks(StringIO(SAMPLE)), out, bed_a=bed)
    assert summary == sk.GenomeSummary(2, 5, 10, 9, 10, 10)
    raw = run(*ARGS).stdout
    assert raw.decode() == out.getvalue()
    response = json.loads(run(*ARGS, "--json").stdout)
    jsonschema.validate(response, json.loads(run("conservation", "--schema").stdout))
    assert response["data"]["content"] == raw.decode()
    table = list(csv.DictReader(StringIO(raw.decode()), delimiter="\t"))
    assert [(r["partner"], r["score"]) for r in table if r["gene"] == "A.2"] == [
        ("B.2", "0.8"),
        ("C.8", "0.5"),
    ]
    assert all(r["side"] == "AB" and not r["shared"] for r in table)
    path = tmp_path / "all scores.tsv.gz"
    assert (
        json.loads(run(*ARGS, "-o", path, "--json").stdout)["data"]["content"] is None
    )
    assert gzip.decompress(path.read_bytes()) == raw
    assert run(*ARGS, "-o", path, status=3).stderr


def test_multiple_namespaces_and_repeated_rows():
    left = sk.read_bed(["same 0 5 x", "same 6 7 y"])
    right = sk.read_bed(["same 0 5 x", "same 6 7 y"])

    def blocks():
        return sk.iter_blocks(["###", "x x 1", "x x 2", "y y 1"], format="jcvi")

    rows = list(sk.iter_conservation(blocks(), bed_a=left, bed_b=right))
    assert [(r.side, r.partner_side, r.gene) for r in rows] == [
        ("A", "B", "x"),
        ("B", "A", "x"),
        ("A", "B", "y"),
        ("B", "A", "y"),
    ]
    assert all(r.result.score == 1 and r.result.distinct_links == 1 for r in rows)
    assert len(list(sk.iter_conservation(blocks(), bed_a=left))) == 2


def test_repeated_gene_on_two_sequences():
    bed = sk.read_bed((BED.read_text().replace("C.7", "A.1")).splitlines())
    rows = sk.iter_conservation(
        sk.iter_blocks(StringIO(SAMPLE.replace("C.7", "A.1"))), bed_a=bed
    )
    assert [r.sequence for r in rows if r.gene == "A.1"] == ["aa1", "bb2"]


@pytest.mark.parametrize("flank", [0, 1, 4, 100])
def test_equivalence_including_overlaps_and_duplicates(flank):
    rng = random.Random(982)
    ids = [f"g{i}" for i in range(16)]
    bed = sk.read_bed(f"seq {i} {i + 1} {g}" for i, g in enumerate(ids))
    groups = sk.read_orthogroups(["OG1: g1 g2 g3", "OG2: g3 g4 g5"])
    links = [f"{rng.choice(ids)} {rng.choice(ids)} 1" for _ in range(55)]
    blocks = list(sk.iter_blocks(["###", *links, "###", *links[:4]], format="jcvi"))
    kwargs = dict(bed_a=bed, flank=flank, groups=groups)
    rows = list(sk.iter_conservation(iter(blocks), **kwargs))
    assert rows
    for gene in ids:
        assert (
            tuple(r.result for r in rows if r.gene == gene)
            == sk.conservation(blocks, gene=gene, **kwargs).partners
        )


def test_selection_and_failures(tmp_path):
    data = json.loads(run(*ARGS, "--block-id", "1", "--flank", "0", "--json").stdout)[
        "data"
    ]
    assert data["comparisons"] == 4 and data["scored"] == 0
    assert (
        json.loads(run(*ARGS, "--block-id", "999", "--json").stdout)["data"][
            "comparisons"
        ]
        == 0
    )
    for flags in [["--gene", "A.2"], ["--flank", "-1"]]:
        assert run(*ARGS, *flags, status=2).stderr
    assert run(*ARGS[:-1], status=2).stderr
    assert run(*ARGS[:-1], "--gene", "A.2", "--output", "-", status=2).stderr
    broken = tmp_path / "broken"
    broken.write_text("\n".join(SAMPLE.splitlines()[:-1]))
    output = tmp_path / "scores"
    response = json.loads(
        run("conservation", broken, *ARGS[2:], "-o", output, "--json", status=1).stdout
    )
    assert response["errors"][0]["code"] == "E_ANCHOR_COUNT"
    assert not output.exists()
