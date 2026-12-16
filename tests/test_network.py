import csv
import json
from io import StringIO
from xml.etree import ElementTree as ET

import jsonschema
import pytest
from test_blocks import FIXTURE, SAMPLE, run

import syntenykit as sk

MAP = FIXTURE.with_name("species.tsv")
JCVI = FIXTURE.with_suffix(".anchors")
REPEATS = """## Alignment 8: score=1 e_value=0 N=3 id&id plus
8-0: B A 1
8-1: A B 1
8-2: D D 0
## Alignment 3: score=4 e_value=1 N=2 id&id minus
3-0: B A 0
3-1: C B 0
"""


def blocks(text=SAMPLE):
    return sk.iter_blocks(StringIO(text))


def test_network_summary_and_support():
    graph = sk.build_network(blocks())
    assert graph.summary == sk.NetworkSummary(2, 5, 9, 5, 4, 3, 0)
    assert [n.gene_id for n in graph.nodes if n.degree == 2] == ["A.2"]
    repeated = sk.build_network(blocks(REPEATS))
    assert repeated.summary == sk.NetworkSummary(2, 5, 4, 3, 2, 3, 1)
    assert sum(n.degree for n in repeated.nodes) == 6
    assert sum(n.occurrences for n in repeated.nodes) == 10
    edge = repeated.edges[0]
    assert (edge.gene_a, edge.gene_b) == ("A", "B")
    assert (edge.anchor_rows, edge.block_ids, edge.plus_rows, edge.minus_rows) == (
        3,
        (8, 3),
        2,
        1,
    )
    assert repeated.components[-1].nodes == 1


@pytest.mark.parametrize(
    "table", ["nodes", "edges", "components", "profiles", "graphml"]
)
def test_network_tables(table):
    extra = ["--species-map", MAP] if table == "profiles" else []
    args = ["network", FIXTURE, "--table", table, *extra]
    raw = run(*args).stdout.decode()
    result = json.loads(run(*args, "--json").stdout)
    jsonschema.validate(result, json.loads(run("network", "--schema").stdout))
    assert raw == result["data"]["content"]
    assert run(*args).stdout.decode() == raw
    if table == "graphml":
        root = ET.fromstring(raw)
        assert len(root.findall(".//{*}node")) == 9
        assert len(root.findall(".//{*}edge")) == 5
        assert root.find("{*}graph").attrib["edgedefault"] == "undirected"
    else:
        rows = list(csv.DictReader(StringIO(raw), delimiter="\t"))
        assert (
            len(rows) == {"nodes": 9, "edges": 5, "components": 4, "profiles": 4}[table]
        )
        if table == "profiles":
            assert rows[1] == {
                "component": "1",
                "Alpha": "1",
                "Beta": "1",
                "Gamma": "1",
            }


def test_missing_species_never_inferred(tmp_path):
    assert run("network", FIXTURE, "--table", "profiles", status=2).stderr
    path = tmp_path / "map.tsv"
    for data in [
        "gene_id\tspecies\nA.1\tAlpha\n",
        "gene_id\tspecies\nA.1\tX\nA.1\tY\n",
        "",
    ]:
        path.write_text(data)
        response = json.loads(
            run(
                "network",
                FIXTURE,
                "--table",
                "profiles",
                "--species-map",
                path,
                "--json",
                status=1,
            ).stdout
        )
        assert response["errors"][0]["code"] == "E_SPECIES"


def test_compare():
    other = SAMPLE.replace("A.4", "New").replace("plus", "minus")
    summary = sk.compare(blocks(), blocks(other))
    assert (
        summary.shared_pairs,
        summary.left_only_pairs,
        summary.right_only_pairs,
    ) == (4, 1, 1)
    assert summary.jaccard == pytest.approx(4 / 6)
    assert summary.agree == 1 and summary.opposite == 3
    result = json.loads(
        run("compare", FIXTURE, JCVI, "--other-format", "jcvi", "--json").stdout
    )
    jsonschema.validate(result, json.loads(run("compare", "--schema").stdout))
    data = result["data"]
    assert data["shared_pairs"] == data["unresolved"] == 5
    assert data["jaccard"] == 1.0
    assert sk.compare(blocks(REPEATS), blocks(REPEATS)).unresolved == 1


def test_projection_preserves_exclusion_counts():
    groups = FIXTURE.with_name("Orthogroups.tsv")
    result = json.loads(
        run(
            "compare", FIXTURE, FIXTURE, "--groups", groups, "--by", "group", "--json"
        ).stdout
    )
    summary = result["data"]
    assert summary["left"] == {
        "blocks": 2,
        "anchor_rows": 5,
        "distinct_pairs": 2,
        "ambiguous": 2,
        "unmapped": 1,
    }
    assert summary["shared_pairs"] == 2
    assert result["warnings"][0]["code"] == "W_EXCLUDED"
    assert "OG0" in summary["content"] and "OG1" not in summary["content"]


def test_empty_and_invalid_comparisons():
    empty = SAMPLE.split("## Alignment")[0]
    assert sk.compare(blocks(empty), blocks(empty)).jaccard is None
    proc = run(
        "compare",
        FIXTURE,
        "-",
        "--json",
        stdin=SAMPLE.rsplit("\n", 2)[0].encode(),
        status=1,
    )
    assert json.loads(proc.stdout)["data"] is None
    assert run("compare", "-", "-", status=2).stderr
    assert run("compare", FIXTURE, status=2).stderr
    assert run("network", FIXTURE, "--block-id", "99", "--json").stdout


def test_graphml_escapes_opaque_ids_and_retains_support():
    graph = sk.build_network(blocks(REPEATS.replace("B A", 'α<&" A')))
    out = StringIO()
    sk.write_network(graph, out, table="graphml")
    ns = {"g": "http://graphml.graphdrawing.org/xmlns"}
    root = ET.fromstring(out.getvalue())
    genes = [d.text for d in root.findall(".//g:data[@key='gene_id']", ns)]
    assert 'α<&"' in genes
    assert (
        sum(int(d.text) for d in root.findall(".//g:data[@key='anchor_rows']", ns)) == 5
    )
