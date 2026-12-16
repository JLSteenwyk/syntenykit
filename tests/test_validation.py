"""The independent benchmark must run with no external data in CI."""

import gzip
from collections import Counter

from tools import validate_conservation as bench


def test_reference_positions(tmp_path):
    path = tmp_path / "net.gz"
    with gzip.open(path, "wt") as stream:
        stream.write(
            "net chr1 3000\n fill 100 300 chr9 - 500 200 id 42\n   fill 120 150 chr5 + 100 60 id 43\n fill 700 300 chr9 + 900 100 id 44\n"
        )
    fills = bench.top_fills(path)

    def ref(x, y):
        return bench.reference(
            bench.Gene("chr1", x, x + 1, "a", "+"),
            bench.Gene("chr9", y, y + 1, "b", "+"),
            fills,
        )

    assert ref(120, 500) == ("reverse", 20, ("chr1", 100))
    assert ref(399, 699)[0] == "reverse"
    assert ref(400, 699)[0] is None
    assert ref(100, 700)[0] is None
    assert ref(700, 900)[0] == "forward"


def test_filter_and_deduplicate(tmp_path):
    path = tmp_path / "jp"
    path.write_text("a\tx|y\nb\ty\nc\tNONE\nd\tz\n")
    assert bench.pairs(path, True) == [("d", "z")]
    path.write_text("header\n1\t-\t9606\tX\n1\t-\t10090\tY\n2\t-\t9606\tA\n")
    assert bench.pairs(path, False) == [("X", "Y")]
    with gzip.open(path, "wt") as f:
        for i, end in enumerate((10, 20)):
            f.write(f"0\tNM_{i}\tchr1\t-\t2\t{end}\t2\t8\t1\t2,\t8,\t0\tX\n")
    assert bench.mammal(path) == [bench.Gene("chr1", 2, 20, "X", "-")]
    path.write_text(
        "II\tDB\tgene\t1\t20\t.\t+\t.\tID=id1;so_term_name=protein_coding_gene\n"
    )
    assert bench.fungal(path) == [bench.Gene("II", 0, 20, "id1", "+")]


def test_benchmark_independent_oracle_and_null():
    a = [bench.Gene(str(i // 5), i, i + 1, str(i), "+") for i in range(10)]
    b = [bench.Gene(str(i // 4), i, i + 1, str(i), "-") for i in range(10)]
    links = {i: 9 - i for i in range(10)}

    def counts(mapping):
        return Counter((a[i].chrom, b[j].chrom) for i, j in mapping.items())

    shuffled = bench.shuffle(a, b, links, 0)
    assert counts(links) == counts(shuffled)
    assert sorted(shuffled.values()) == sorted(links.values())
    assert bench.window(a, 4, 3) == [1, 2, 3, 4]
    result = bench.summarize(a, b, links, None, 2, 3)
    assert result["direction"]["reverse_correct"] == result["orders"]["reverse"]
    assert result["direction"]["eligible"] == 10
    # The pair 5 to 4 is isolated by the two chromosome boundaries.
    assert result["orders"] == {"reverse": 9, "unsupported": 1}
