import json
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree as ET

import jsonschema
import pytest
import syntenykit as sk


def simulate(order, skip=(), extra=(), **kwargs):
    n = len(order)
    a = sk.read_bed(f"x {i} {i + 1} a{i}" for i in range(n))
    b = sk.read_bed(
        f"{seq} {i} {i + 1} b{i}"
        for seq in ("y", "z")
        for i in range(n)
        if (seq == "z") == isinstance(order[i], str)
    )
    rows = [f"a{i} b{j} 1" for i, j in enumerate(order) if i not in skip]
    blocks = sk.iter_blocks(["###", *rows, *extra], format="jcvi")
    return sk.breakpoints(blocks, bed_a=a, bed_b=b, **kwargs)


def test_collinear_and_reverse_controls():
    for order in [list(range(40)), list(reversed(range(40)))]:
        assert not simulate(order).events
    assert not simulate(list(range(7)), skip=[2]).events


@pytest.mark.parametrize("length", [4, 6, 9, 10, 11, 20])
def test_inversion(length):
    order = list(range(30 + length))
    order[15 : 15 + length] = reversed(order[15 : 15 + length])
    scan = simulate(order)
    assert [(e.kind, e.right[0].rank) for e in scan.events] == [
        ("orientation", 15),
        ("orientation", 15 + length),
    ]
    for svg in [sk.boundary_map(scan, "x"), sk.boundary_detail(scan, 1)]:
        ET.fromstring(svg)


def test_switch_jump_gap():
    assert simulate([*range(10), *map(str, range(10, 20))]).events[0].kind == "sequence"
    assert simulate([*range(10, 20), *range(10)]).events[0].kind == "order_jump"
    g = simulate(list(range(40)), skip=range(10, 20))
    assert len(g.events) == 1 and g.events[0].kind == "support_gap"
    assert not simulate(list(range(40)), skip=range(10, 20), gap=11).events


def test_duplicate_and_ambiguous():
    r = simulate(list(range(12)), extra=["a0 b0 2", "a1 b2 1"])
    assert (r.summary.anchor_rows, r.summary.retained, r.summary.excluded) == (
        14,
        10,
        2,
    )
    with pytest.raises(sk.FormatError):
        sk.boundary_detail(r, 1)


HEADER = "side gene sequence partner_side partner partner_sequence flank score".replace(
    " ", "\t"
)


def test_weighting_and_empty_bins():
    bed = sk.read_bed(["x 0 2 a", "x 2 4 b", "x 20 24 c"])
    rows = [
        HEADER,
        "A a x B f y 10 0",
        "A a x B g y 10 1",
        "A b x B h y 10 1",
        "A c x B i y 10 ",
    ]
    lines = [s.replace(" ", "\t") for s in rows]
    stats, svg = sk.landscape(lines, bed_a=bed, bin_size=10)
    assert stats.loci == 3 and stats.scored == 2 and "n=2 · 0.750" in svg
    for value in ("nan", "1.2", "inf", "-1", ""):
        with pytest.raises(sk.FormatError):
            sk.landscape([HEADER, lines[1][:-1] + value], bed_a=bed)
    for row in [lines[1], lines[2].replace("10", "11"), lines[2].replace("x", "z")]:
        with pytest.raises(sk.FormatError):
            sk.landscape([HEADER, lines[1], row], bed_a=bed)


def test_commands(tmp_path):
    base = Path(__file__).parent / "fixtures"
    bed = base / "genes.bed"
    data = base / "two_blocks.collinearity"
    run = [sys.executable, "-m", "syntenykit"]
    scores = tmp_path / "all genes.tsv.gz"
    subprocess.check_call(
        [*run, "conservation", data, "--bed-a", bed, "--all-genes", "-o", scores]
    )
    for command, path in [("breakpoints", data), ("landscape", scores)]:
        args = [*run, command, path, "--bed-a", bed, "--json"]
        output = json.loads(subprocess.check_output(args))
        schema = json.loads(subprocess.check_output([*run, command, "--schema"]))
        jsonschema.validate(output, schema)
        if command == "landscape":
            ET.fromstring(output["data"]["content"])
        else:
            assert output["data"]["candidates"] == 0
        assert (
            subprocess.run([*args, "-o", scores], capture_output=True).returncode == 3
        )


def test_trough_requires_dense_neighbors():
    bed = sk.read_bed(f"x {i} {i + 1} a{i}" for i in range(9))
    rows = [HEADER] + [
        f"A\ta{i}\tx\tB\tp{i}\ty\t2\t{[0.9, 0.5, 0.7][i // 3]}" for i in range(9)
    ]
    summary, table = sk.landscape(rows, bed_a=bed, bin_size=3, table=True)
    assert summary.troughs == 1 and table.splitlines()[2].endswith("\t1")
    assert sk.landscape(rows[:-1], bed_a=bed, bin_size=3)[0].troughs == 0
