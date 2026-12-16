import csv
import json
import random
import subprocess
import sys
from io import StringIO
from pathlib import Path
from xml.etree import ElementTree as ET

import jsonschema
import pytest
import syntenykit as sk
from syntenykit.duplicates import _exact
from tools.simulate_duplicates import simulate, benchmark, SCENARIOS

FIX = Path(__file__).parent / "fixtures"


def test_controls():
    assert not simulate("single", random.Random(0)).run().families
    w = simulate("whole_genome", random.Random(0)).run()
    assert w.summary.tests == 41 and w.summary.candidates == 122
    assert all(
        f.gap == 0 and all(c.score.score == 1 for c in f.copies) for f in w.families
    )
    assert all(f.p == f.q == 1 for f in w.families if f.test_status == "tested")
    assert all(
        f.copies[1].score.order == "reverse"
        for f in simulate("reversal", random.Random(0)).run().families
    )
    tandem = simulate("tandem", random.Random(0)).run().families[0]
    assert (
        tandem.layout == "tandem_candidate"
        and tandem.test_status == "overlap"
        and tandem.p is None
    )
    scattered = simulate("dispersed", random.Random(0)).run().families[0]
    assert scattered.layout == "cross_sequence" and scattered.gap == 1
    assert scattered.p == scattered.q == 2 / 2**20
    assert (
        simulate("annotation_error", random.Random(0))
        .run()
        .families[0]
        .copies[1]
        .score.score
        is None
    )


def test_conditional_test():
    assert _exact(3, 3) == _exact(0, 0) == 1
    assert _exact(1, 9) == _exact(9, 1) == 22 / 1024
    assert _exact(2, 6) == 74 / 256


def test_all_scenarios_repeatable():
    results = list(benchmark(2))
    assert [r["scenario"] for r in results] == list(SCENARIOS)
    assert results == list(benchmark(2))
    for r in results:
        c = r["counts"]
        assert sum(c[k] for k in ("tp", "fp", "fn", "tn")) == 122
    assert (
        next(r for r in results if r["scenario"] == "fragmented")["counts"]["clipped"]
        == 2
    )


def test_matches_directed_score_and_deduplicates():
    ex = simulate("loss", random.Random(8))
    a, b = sk.read_bed(ex.reference), sk.read_bed(ex.target)
    blocks = list(sk.iter_blocks(ex.links + ex.links[1:], format="jcvi"))
    by_gene = {
        (r.gene, r.result.partner): r.result
        for r in sk.iter_conservation(blocks, bed_a=a, bed_b=b)
        if r.side == "A"
    }
    result = sk.duplicates("R", a, [sk.Panel("X", b, blocks)])
    assert len(result.families) == len(ex.truth)
    for f in result.families:
        assert len(f.copies) == 2
        for c in f.copies:
            assert c.score == by_gene[f.gene, c.score.partner]


def simple(rows, groups=None, **kwargs):
    bed = sk.read_bed([f"chr {i} {i + 1} g{i}" for i in range(12)])
    links = sk.iter_blocks(["###", *[f"g{i} g{j} 1" for i, j in rows]], format="jcvi")
    return sk.duplicates(
        "A", bed, [sk.Panel("B", bed, links)], groups=groups, flank=1, **kwargs
    )


def test_spacing_and_overlap():
    links = [(5, 2), (5, 4)]
    assert simple(links).families[0].layout == "same_sequence"
    assert simple(links, max_gap=1).families[0].layout == "tandem_candidate"
    assert simple(links).families[0].test_status == "overlap"
    assert simple([(5, 2), (5, 5)]).families[0].test_status == "tested"
    assert simple(links + [(5, 7)]).families[0].test_status == "copy_count"


def test_evidence_filter_preserves_all_alternatives():
    groups = sk.read_orthogroups(
        ["Orthogroup\tA\tB", "OG\tg5\tg1, g3, g4", "H\t\tg3, g7"]
    )
    r = simple([(5, 1), (5, 3), (5, 4), (5, 7), (5, 10)], groups)
    f = r.families[0]
    assert [c.membership for c in f.copies] == [
        "shared",
        "ambiguous",
        "shared",
        "disjoint",
        "unmapped",
    ]
    assert len(f.matched) == 2 and r.summary.tests == 0
    assert r.matrix["OG"]["B"].copies == 2
    out = StringIO()
    sk.write_duplicates(r, out)
    assert len(out.getvalue().splitlines()) == 6
    ET.fromstring(sk.copy_heatmap(r))
    with pytest.raises(sk.FormatError):
        sk.copy_ribbons(r, "B", "not-found")


def test_group_counts_target_once():
    groups = sk.read_orthogroups(["OG: g1 g3 g4 g5"])
    r = simple([(1, 3), (1, 4), (5, 3)], groups)
    assert r.matrix["OG"]["B"].copies == 2
    assert len(r.genes["OG"]) == 2


def invoke(*args, status=0):
    ret = subprocess.run(
        [sys.executable, "-m", "syntenykit", "duplicates", *args, "--json"],
        capture_output=True,
    )
    assert ret.returncode == status and not ret.stderr, ret
    obj = json.loads(ret.stdout)
    jsonschema.validate(
        obj,
        json.loads(
            (FIX.parents[1] / "src/syntenykit/schemas/duplicates.json").read_text()
        ),
    )
    return obj


def test_cli(tmp_path):
    root = tmp_path / "spaced name"
    simulate("segmental", random.Random(7)).save(root)
    m = root / "manifest.tsv"
    assert invoke(m)["data"]["families"] == 21
    for view, args in [
        ("comparison", []),
        ("retention", []),
        ("ribbons", ["--gene", "r25"]),
    ]:
        path = root / (view + ".svg")
        invoke(m, "--view", view, "--target", "Target", *args, "-o", path)
        ET.parse(path)
        invoke(m, "--view", view, "--target", "Target", *args, "-o", path, status=3)
    for args in [
        ["--view", "heatmap"],
        ["--max-gap", "-1"],
        ["--view", "ribbons"],
        ["--flank", "0"],
        ["--table", "matrix"],
    ]:
        invoke(m, *args, status=2)
    path = root / "bad.tsv"
    (root / "links.anchors").write_text("###\nbroken\n")
    err = invoke(m, "--output", path, status=1)["errors"][0]
    assert err["line"] == 2 and not path.exists()


def test_matrix():
    args = [FIX / "comparisons.tsv", "--orthogroups", FIX / "Orthogroups.tsv"]
    cells = list(
        csv.DictReader(
            invoke(*args, "--table", "matrix")["data"]["content"].splitlines(),
            delimiter="\t",
        )
    )
    assert [
        (r["species"], r["anchored_copies"]) for r in cells if r["group"] == "OG1"
    ] == [("Beta", "2"), ("Gamma", "0")]
    ET.fromstring(invoke(*args, "--view", "heatmap")["data"]["content"])
