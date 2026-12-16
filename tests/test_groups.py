import csv
import json
from io import StringIO
from xml.etree import ElementTree as ET

import jsonschema
import pytest
from test_blocks import FIXTURE, SAMPLE, run

import syntenykit as sk

ORTHOHMM = FIXTURE.with_name("orthohmm_orthogroups.txt")
ORTHOFINDER = FIXTURE.with_name("Orthogroups.tsv")


@pytest.mark.parametrize(
    "path,fmt", [(ORTHOHMM, "orthohmm"), (ORTHOFINDER, "orthofinder")]
)
def test_annotate(path, fmt):
    data = path.read_text(encoding="utf-8")
    groups = sk.read_orthogroups(StringIO(data), format=fmt)
    assert sk.read_orthogroups(StringIO(data)) == groups
    out = StringIO()
    counts = sk.annotate(sk.iter_blocks(StringIO(SAMPLE)), groups, out)
    assert counts == sk.AnnotationSummary(2, 5, 1, 1, 2, 1)
    records = list(csv.DictReader(StringIO(out.getvalue()), delimiter="\t"))
    assert [r["status"] for r in records] == [
        "shared",
        "ambiguous",
        "disjoint",
        "ambiguous",
        "unmapped",
    ]
    assert json.loads(records[1]["shared_groups"]) == ["OG1"]
    assert [m["group"] for m in json.loads(records[1]["memberships_a"])] == [
        "OG1",
        "OG5",
    ]
    assert json.loads(records[-1]["memberships_b"]) == []
    response = json.loads(run("annotate", FIXTURE, "--groups", path, "--json").stdout)
    assert response["data"]["content"] == out.getvalue()
    jsonschema.validate(response, json.loads(run("annotate", "--schema").stdout))


def test_species_disambiguation():
    data = json.loads(
        run(
            "annotate",
            FIXTURE,
            "--groups",
            ORTHOFINDER,
            "--species-a",
            "Alpha",
            "--species-b",
            "Beta",
            "--json",
        ).stdout
    )["data"]
    assert data["shared"] == 3 and data["ambiguous"] == 0
    assert run(
        "annotate", FIXTURE, "--groups", ORTHOHMM, "--species-a", "Alpha", status=2
    ).stderr
    assert run("annotate", FIXTURE, status=2).stderr
    assert run("annotate", "-", "--groups", "-", status=2).stderr


@pytest.mark.parametrize("kind", ["links", "dotplot"])
def test_evidence_plot(kind):
    svg = run(
        "plot",
        FIXTURE,
        "--bed-a",
        FIXTURE.with_name("genes.bed"),
        "--kind",
        kind,
        "--groups",
        ORTHOFINDER,
    ).stdout
    root = ET.fromstring(svg)
    statuses = [p.attrib["data-status"] for p in root.findall(".//*[@data-block]")]
    assert statuses == ["shared", "ambiguous", "disjoint", "ambiguous", "unmapped"]
    assert "OG5" in "".join(root.itertext())


@pytest.mark.parametrize(
    "data,line",
    [
        ("", None),
        ("count A B", 1),
        ("OG0:", 1),
        ("OG0: a\nOG0: b", 2),
        ("Orthogroup\tAlpha\tAlpha\nOG1\ta\tb", 1),
        ("Orthogroup\tAlpha\tBeta\nOG1\ta", 2),
        ("Orthogroup\tAlpha\nOG1\ta,,b", 2),
        ("Orthogroup\tAlpha\nOG1\t", 2),
    ],
)
def test_invalid_groups(data, line):
    with pytest.raises(sk.FormatError) as caught:
        sk.read_orthogroups(StringIO(data))
    assert (caught.value.diagnostic.code, caught.value.diagnostic.line) == (
        "E_GROUPS",
        line,
    )


def test_hierarchical_orthogroups():
    data = "HOG\tOG\tGene Tree Parent Clade\tA\tB\t\nN0.HOG1\tOG1\tn0\ta, b\t\n"
    groups = sk.read_orthogroups(StringIO(data))
    assert groups.memberships["b"] == (sk.Membership("N0.HOG1", "A", 2),)


def test_reject_orthofinder_gene_count_table():
    table = "Orthogroup\tAlpha\tBeta\tTotal\nOG1\t1\t2\t3\n"
    with pytest.raises(sk.FormatError) as exc:
        sk.read_orthogroups(StringIO(table))
    assert exc.value.diagnostic.code == "E_GROUPS" and exc.value.diagnostic.line == 1


def test_large_group_cell():
    names = [f"gene_{i}" for i in range(15000)]
    groups = sk.read_orthogroups(["Orthogroup\tAlpha\n", "OG1\t" + ", ".join(names)])
    assert groups.memberships[names[-1]][0].group == "OG1"
