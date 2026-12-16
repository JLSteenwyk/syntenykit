import itertools
import json
from dataclasses import asdict
from io import StringIO

import jsonschema
import pytest
from test_blocks import FIXTURE, SAMPLE, run

import syntenykit as sk

BED = FIXTURE.with_name("genes.bed")


def score(links, flank=2):
    bed = sk.read_bed(f"{s} {i} {i + 1} {s}{i}" for s in "AB" for i in range(5))
    pairs = [(2, 2)] + links
    blocks = sk.iter_blocks(
        [f"## Alignment 0: score=1 e_value=0 N={len(pairs)} A&B plus"]
        + [f"0-{i}: A{x} B{y} 0" for i, (x, y) in enumerate(pairs)]
    )
    return sk.conservation(blocks, gene="A2", bed_a=bed, flank=flank).partners[0]


@pytest.mark.parametrize(
    "links,order,n",
    [
        ([(0, 0), (1, 1), (3, 3), (4, 4)], "forward", 4),
        ([(0, 4), (1, 3), (3, 1), (4, 0)], "reverse", 4),
        ([(0, 0), (0, 1), (0, 1), (1, 0)], "forward", 1),
        ([(1, 1), (3, 1)], "tie", 1),
        ([], "unsupported", 0),
    ],
)
def test_score(links, order, n):
    row = score(links)
    assert row.order == order and row.score == n / 4
    assert row.distinct_links == len(set(links))
    assert score(links, 0).score is None


def test_exhaustive_order():
    # Independent brute-force oracle on all 24 arrangements.
    for perm in itertools.permutations([0, 1, 3, 4]):
        links = list(zip([0, 1, 3, 4], perm))
        row = score(links)
        for sign, actual in [(1, row.forward), (-1, row.reverse)]:
            best = 0
            for size in range(1, 5):
                for subset in itertools.combinations(links, size):
                    ys = [sign * y for x, y in sorted((*subset, (2, 2)))]
                    if ys == sorted(ys):
                        best = size
            assert actual == best


def test_conservation_schema_and_api():
    groups = FIXTURE.with_name("Orthogroups.tsv")
    args = [
        "conservation",
        FIXTURE,
        "--gene",
        "A.2",
        "--bed-a",
        BED,
        "--groups",
        groups,
        "--json",
    ]
    response = json.loads(run(*args).stdout)
    jsonschema.validate(response, json.loads(run("conservation", "--schema").stdout))
    result = sk.conservation(
        sk.iter_blocks(StringIO(SAMPLE)),
        gene="A.2",
        bed_a=sk.read_bed(BED.read_text().splitlines()),
        groups=sk.read_orthogroups(groups.read_text().splitlines()),
    )
    assert response["data"] == json.loads(json.dumps(asdict(result)))
    assert [p.score for p in result.partners] == [0.8, 0.5]
    assert result.partners[0].membership == dict(
        ambiguous=1, shared=1, disjoint=1, unmapped=0
    )
    assert json.loads(run(*args, "--flank", "-1", status=2).stdout)["data"] is None
    assert score([(0, 0), (0, 1)]).multi_partner_loci == 1
