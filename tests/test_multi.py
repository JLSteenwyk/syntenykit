import csv
from io import StringIO
import json
from pathlib import Path
import random
import subprocess
import sys
from xml.etree import ElementTree as ET

import jsonschema
import pytest
import syntenykit as sk
from syntenykit.multi import _Index, _bh, _ranks

FIX = Path(__file__).parent / "fixtures"
MAN = FIX / "comparisons.tsv"
BED = sk.read_bed([f"chr{i // 10} {i * 11} {i * 11 + 3} g{i}" for i in range(20)])


def panel(name, links):
    return sk.Panel(
        name,
        BED,
        list(
            sk.iter_blocks(["###", *[f"g{i} g{j} 1" for i, j in links]], format="jcvi")
        ),
    )


def panels():
    return [
        panel("A", [(i, i) for i in range(20)]),
        panel("B", [(i, i // 10 * 10 + 9 - i % 10) for i in range(20)]),
        panel(
            "C",
            [(i, i) for i in (0, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19)]
            + [(1, 7), (1, 8), (2, 7)],
        ),
    ]


def test_reciprocity_missing_and_group_means():
    groups = sk.read_orthogroups(
        ["Orthogroup\tRef\tA", "one\tg0, g1\tg1", "two\tg2\t", "three\tg2\t"]
    )
    r = sk.multispecies("Ref", BED, panels(), groups=groups, flank=3)
    x, y, z, w = r.profiles[:4]
    assert x.cells[0].score == x.cells[1].score == 1
    assert x.cells[1].order == "reverse"
    assert x.low_in == ("C",) and x.supported == 2 and x.informative == 3
    assert x.cells[2].score == 0
    assert y.cells[2].status == z.cells[2].status == "ambiguous"
    assert z.membership == "ambiguous" and z.group is None
    assert w.cells[2].status == "missing" and w.mean == 1 and w.informative == 2
    out = StringIO()
    sk.write_multispecies(r, out, "groups")
    g = list(csv.DictReader(out.getvalue().splitlines(), delimiter="\t"))
    assert len(g) == 1 and float(g[0]["mean"]) == pytest.approx(2 / 3)
    assert all(p.p is None for p in r.profiles)


def test_nonunique_and_undefined():
    other = sk.read_bed(["y 0 2 p"])
    singleton = sk.Panel(
        "D", other, sk.iter_blocks(["###", "g0 p 1", "g0 p 1"], format="jcvi")
    )
    result = sk.multispecies("Ref", BED, [singleton, panels()[0]], permutations=5)
    assert result.profiles[0].cells[0].status == "undefined"
    assert result.summary.tested == 0 and result.summary.warnings
    with pytest.raises(sk.FormatError):
        sk.null_plot(result)


def test_seed_resolution_adjustment_and_figures():
    kw = dict(flank=3, seed=7, permutations=19)
    r = sk.multispecies("Ref", BED, panels(), **kw)
    assert r == sk.multispecies("Ref", BED, panels(), **kw)
    assert len(r.distribution) == 20
    for row in r.profiles:
        assert 1 / 20 <= row.p <= row.q <= 1
        assert row.effect == pytest.approx(row.mean - row.null_mean)
    assert _bh({0: 0.01, 1: 0.04, 2: 0.03, 3: 0.9}) == pytest.approx(
        {0: 0.04, 1: 0.04 * 4 / 3, 2: 0.04 * 4 / 3, 3: 0.9}
    )
    for txt in [
        sk.heatmap(r, "g0"),
        sk.neighborhood_plot(r, "g0", dict.fromkeys("ABC", BED)),
        sk.null_plot(r),
        sk.contrast_map(r, "C"),
    ]:
        ET.fromstring(txt)


def test_strata_preserve_degree_chromosome_and_density():
    p = panel("other", [(i, i) for i in range(20)] + [(0, 1), (0, 2), (11, 13)])
    idx = _Index(BED, _ranks(BED), p, 4, 5)
    for seed in range(8):
        moved = idx.shuffled(random.Random(seed))
        for start in range(0, 20, 5):
            assert sorted(moved[start : start + 5]) == idx.positions[start : start + 5]
        assert set(moved[1:3]) == {1, 2}
        assert moved[13] == 3
    tied = sk.multispecies(
        "ref", BED, panels()[:2], flank=19, stratum_size=2, permutations=3
    )
    assert tied.summary.stratum_size == 2


def run(*args, code=0):
    p = subprocess.run(
        [sys.executable, "-m", "syntenykit", "multispecies", *args, "--json"],
        capture_output=True,
    )
    assert p.returncode == code and not p.stderr, p
    obj = json.loads(p.stdout)
    schema = json.loads(
        (FIX.parents[1] / "src/syntenykit/schemas/multispecies.json").read_text()
    )
    jsonschema.validate(obj, schema)
    return obj


@pytest.mark.parametrize("table", ["genes", "evidence", "groups", "null"])
def test_cli_tables(table):
    args = [MAN, "--table", table, "--orthogroups", FIX / "Orthogroups.tsv"]
    if table in ("genes", "null"):
        args += ["--permutations", "9", "--seed", "99", "--stratum-size", "3"]
    data = run(*args)["data"]
    assert data["informative_loci"] == 3 and data["content"]
    if table == "null":
        assert len(data["content"].splitlines()) == 11


def test_validation_and_staging(tmp_path):
    bad = tmp_path / "bad manifest.tsv"
    head, a, b = MAN.read_text().splitlines()
    for row in [
        a,
        b.replace("Alpha", "Delta"),
        b.replace("jcvi", "xyz"),
        b.replace("genes.bed", "-"),
    ]:
        bad.write_text("\n".join([head, a, row]))
        assert run(bad, code=1)["errors"][0]["line"] == 3
    bad.write_text(MAN.read_text())
    run(bad, code=3)
    for args in [
        ["--threshold", "nan"],
        ["--permutations", "-1"],
        ["--table", "groups"],
        ["--view", "null"],
        ["--stratum-size", "1"],
    ]:
        run(MAN, *args, code=2)
    out = tmp_path / "view.svg"
    run(MAN, "--view", "heatmap", "--gene", "unknown", "-o", out, code=1)
    assert not out.exists()
    run(MAN, "--view", "neighborhood", "--gene", "A.1", "-o", out)
    ET.parse(out)
    run(MAN, "--view", "neighborhood", "--gene", "A.1", "-o", out, code=3)


def test_permutation_oracle_and_ties():
    sets = panels()[:2]
    result = sk.multispecies("Ref", BED, sets, flank=3, seed=35, permutations=7)
    rng = random.Random(35)
    null = []
    for repeat in range(7):
        values = []
        for item in sets:
            ids = list(range(20))
            for i in [0, 10]:
                order = ids[i : i + 10]
                rng.shuffle(order)
                ids[i : i + 10] = order
            links = [
                (int(a.gene_a[1:]), ids[int(a.gene_b[1:])])
                for a in item.blocks[0].anchors
            ]
            pairs = sk.iter_conservation(
                panel(item.species, links).blocks,
                bed_a=BED,
                bed_b=sk.read_bed(
                    f"chr{i // 10} {i * 11} {i * 11 + 3} g{i}" for i in range(20)
                ),
                flank=3,
            )
            values.append(
                {row.gene: row.result.score for row in pairs if row.side == "A"}
            )
        null.append(
            [(values[0][r.gene] + values[1][r.gene]) / 2 for r in result.profiles]
        )
    for i, r in enumerate(result.profiles):
        assert r.null_mean == pytest.approx(sum(v[i] for v in null) / 7)
        assert r.p == (1 + sum(v[i] >= r.mean for v in null)) / 8
    unchanged = sk.multispecies(
        "ref", BED, [panel(name, [(0, 0)]) for name in ("P", "Q")], permutations=7
    )
    assert unchanged.profiles[0].p == unchanged.profiles[0].q == 1


def test_bad_target_reports_species():
    with pytest.raises(sk.FormatError, match="Beta") as err:
        sk.multispecies("ref", BED, [panels()[0], panel("Beta", [(0, 500)])])
    assert err.value.diagnostic.line == 2
