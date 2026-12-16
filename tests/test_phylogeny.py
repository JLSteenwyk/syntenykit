from itertools import product
from math import exp, prod
from pathlib import Path
from xml.etree import ElementTree
from io import StringIO
import json
import runpy
import subprocess
import sys

import jsonschema
import pytest

import syntenykit as sk
from syntenykit.phylogeny import Character, event, infer, positions
from syntenykit.panel_io import read_manifest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize(
    "text",
    [
        "(a,a);",
        "(A:1,B);",
        "(a:0,b:2);",
        "(a:-1,b:2);",
        "(a:1e999,b:2);",
        "(a,b)",
        "(a,b);(c,d);",
        "(a);",
        "(,b);",
        "(a,b)a;",
    ],
)
def test_invalid_newick(text):
    with pytest.raises(sk.FormatError):
        sk.parse_newick(text)


def test_mapping_and_weights():
    tree = sk.parse_newick("('A a'[a]:1,(B:2,C:2)X:4)R;", aliases={"A a": "A"})
    assert tree.distance("A", "B") == 7
    assert tree.weights(tree.tips) == pytest.approx(
        {"A": 1 / 9, "B": 4 / 9, "C": 4 / 9}
    )
    assert tree.weights(("A", "C")) == pytest.approx({"A": 1 / 7, "C": 6 / 7})
    with pytest.raises(sk.FormatError):
        sk.parse_newick("(A,B);", aliases={"C": "D"})


def test_all_binary_assignments():
    tree = sk.parse_newick("((A:1,B:2)X:1,C:3)R;")
    edges = [(u, v) for u, kids in tree.children.items() for v in kids]
    p = {v: (1 - exp(-0.2 * tree.lengths[v])) / 2 for u, v in edges}
    for values in product([0, 1, None], repeat=3):
        obs = dict(zip(tree.tips, values))
        states = sk.reconstruct(tree, obs)
        configs = []
        for bits in product([0, 1], repeat=5):
            z = dict(zip(tree.children, bits))
            if any(z[t] != val for t, val in obs.items() if val is not None):
                continue
            cost = sum(z[u] != z[v] for u, v in edges)
            w = prod(p[v] if z[u] != z[v] else 1 - p[v] for u, v in edges)
            configs.append((z, cost, w))
        best = min(c for z, c, w in configs)
        total = sum(w for z, c, w in configs)
        for v, state in states.items():
            assert state.presence == pytest.approx(
                sum(w * z[v] for z, c, w in configs) / total
            )
            opts = {z[v] for z, c, w in configs if c == best}
            assert state.parsimony == (
                "uncertain" if len(opts) > 1 else "present" if 1 in opts else "absent"
            )
        for u, v in edges:
            for a, b, val in [(0, 1, states[v].gain), (1, 0, states[v].loss)]:
                assert val == pytest.approx(
                    sum(w for z, c, w in configs if (z[u], z[v]) == (a, b)) / total
                )
            events = {z[v] - z[u] for z, c, w in configs if c == best}
            assert states[v].change == (
                "uncertain"
                if len(events) > 1
                else {0: "stable", 1: "gain", -1: "loss"}[events.pop()]
            )


def test_missing_conflicts_and_duplicates():
    tree = sk.parse_newick("(A,B,C)R;")
    track = {"g": ("s", 0), "h": ("s", 1)}
    chars = infer(tree, dict(A=track, B=track, C={**track, "g": ("t", 0)}), 0.1)
    assert event(tree, chars[0], "C", 0.8) == "unknown"
    assert not infer(tree, dict(A=track, B={}, C={}), 0.1)
    s = sk.reconstruct(tree, dict(A=1, B=1, C=1))
    triangle = [Character(pair, {}, s) for pair in [("a", "b"), ("a", "c"), ("b", "c")]]
    assert sk.neighborhoods(triangle, "R", 0.8) == [("conflict", ("a", "b", "c"))]
    bed = sk.read_bed(StringIO("s\t0\t1\ta\ns\t1\t2\tb\ns\t2\t3\tc\n"))
    groups = sk.read_orthogroups(
        StringIO("Orthogroup\tA\tB\nX\ta\tj\nY\tb, d\tk\nZ\tc\tl\n")
    )
    assert positions(bed, groups, "A") == {"X": ("s", 0), "Z": ("s", 2)}


def test_simulated_inputs(tmp_path):
    sim = runpy.run_path(str(ROOT / "tools" / "simulate_phylogeny.py"))
    folder = tmp_path / "case"
    sim["save"](folder, 2026)
    path = folder / "comparisons.tsv"
    with path.open() as stream, (folder / "groups.tsv").open() as membership:
        ref, bed, panels, _ = read_manifest(stream, str(path))
        data = sk.phylogeny(
            ref,
            bed,
            panels,
            tree=sim["TREE"],
            groups=sk.read_orthogroups(membership),
            rate=0.5,
        )
    assert data.summary.characters == 193
    assert ("path", tuple(f"G{i:03}" for i in range(2, 10))) in sk.neighborhoods(
        data.characters, "Root", 0.8
    )
    args = [sys.executable, "-m", "syntenykit", "phylogeny"]
    schema = json.loads(subprocess.check_output([*args, "--schema"]))

    def run(*extra, status=0):
        p = subprocess.run(
            [
                *args,
                path,
                "--tree",
                folder / "species.nwk",
                "--orthogroups",
                folder / "groups.tsv",
                "--rate",
                ".5",
                "--json",
                *extra,
            ],
            capture_output=True,
        )
        assert p.returncode == status, p.stderr
        r = json.loads(p.stdout)
        jsonschema.validate(r, schema)
        return r["data"]

    for table in ["genes", "clades", "adjacencies", "distance", "paths"]:
        out = StringIO()
        sk.write_phylogeny(data, out, table)
        assert run("--table", table)["content"] == out.getvalue()
    for view in ["heatmap", "changes", "ancestral", "distance"]:
        content = run("--view", view)["content"]
        assert sk.phylo_plot(data, view) == content
        ElementTree.fromstring(content)
    assert run("--cutoff", "nan", status=2) is None
    (folder / "species.nwk").write_text("(Aster,Birch);")
    assert run(status=1) is None
    for mode in ("complete", "fragments", "missing"):
        result = sim["evaluate"](2, mode)
        assert 0 < result["metrics"]["consensus"]["recovery"] < 1
