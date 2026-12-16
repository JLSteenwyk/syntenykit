"""External method comparison. See docs/comparison.md for exact dependencies."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from statistics import mean, median, correlation
from time import perf_counter
import subprocess
import sys
from tempfile import TemporaryDirectory

import syntenykit as sk
from jcvi.compara.base import AnchorFile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import validate_conservation as bench  # noqa: E402


def checked(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Expected the documented source snapshot for {path}")
    return path


def goc(work, repos, a, b, links):
    source = checked(
        repos
        / "ensembl-compara/modules/Bio/EnsEMBL/Compara/RunnableDB/OrthologQM/GeneOrderConservation.pm",
        "2eaa119955d99d2dafc0b7b3fb75e97779413b9e75556403f3de5d3672e653e9",
    ).read_text()
    # Reuse the upstream scoring methods verbatim, without eHive database I/O.
    (work / "scoring.pl").write_text(
        source[
            source.index("sub _calculate_goc {") : source.index(
                "sub parsed_homologies {"
            )
        ]
        + "\n1;\n"
    )
    lines = []
    for prefix, genes in (("a", a), ("b", b)):
        for i, g in enumerate(genes):
            if g.strand not in ("+", "-"):
                raise ValueError(g)
            partner = f"\tb{links[i]}" if prefix == "a" and i in links else ""
            lines.append(f"{prefix}{i}\t{prefix}{g.chrom}\t{i}\t{g.strand}{partner}\n")
    proc = subprocess.run(
        ["perl", str(HERE / "goc.pl")],
        cwd=work,
        check=True,
        input="".join(lines),
        capture_output=True,
        text=True,
    )
    values = [float(x) / 100 for x in proc.stdout.splitlines()]
    assert len(values) == len(links)
    return dict(zip(sorted(links), values)), median(
        map(float, proc.stderr.splitlines())
    )


def blocks(work, repos, a, b, links):
    with (work / "hits.tsv").open("w") as out:
        print("ofID1 ofID2 chr1 chr2 ord1 ord2 score".replace(" ", "\t"), file=out)
        for x, y in links.items():
            print(
                f"A_{x}",
                f"B_{y}",
                a[x].chrom,
                b[y].chrom,
                x + 1,
                y + 1,
                1,
                sep="\t",
                file=out,
            )
    wrapper = checked(
        repos / "GENESPACE/R/run_mcscanx.R",
        "a1881b27cb2b9c51360dc634e352344343ae438583cec939aafed0acf4eb6a96",
    )
    parser = checked(
        repos / "syntenet/R/04_synteny_detection.R",
        "07320dbb99344663f1d4f834943d3183fa6ec253213499d75894149f0c4a0929",
    )
    subprocess.run(
        ["Rscript", HERE / "blocks.R", wrapper, parser, repos / "MCScanX/MCScanX_h"],
        cwd=work,
        check=True,
    )
    with (work / "run.collinearity").open() as stream:
        rows = [
            (str(p.block_id), p.gene_a, p.gene_b.removesuffix("xxxx"))
            for block in sk.iter_blocks(stream)
            for p in block.anchors
        ]
    for filename in ("wrapper.tsv", "edges.tsv"):
        with (work / filename).open() as stream:
            other = list(csv.reader(stream, delimiter="\t"))
        if rows != list(map(tuple, other)):
            raise AssertionError(filename)
    return len(set(r[0] for r in rows)), len(rows), {int(r[1][2:]) for r in rows}


def jcvi(repos):
    total = rows = files = 0
    for path in sorted((repos / "jcvi/tests/compara").rglob("*.anchors")):
        parsed = AnchorFile(str(path)).blocks
        with path.open() as stream:
            ours = [
                [(p.gene_a, p.gene_b, p.value) for p in b.anchors]
                for b in sk.iter_blocks(stream, format="jcvi")
            ]
        if ours != [[tuple(r) for r in block] for block in parsed]:
            raise AssertionError(path)
        files += 1
        total += len(ours)
        rows += sum(map(len, ours))
    assert files > 0
    return dict(files=files, blocks=total, anchors=rows)


def run(root, repos, yeast):
    if yeast:
        a, b = bench.fungal(root / "pm"), bench.fungal(root / "ja.gz")
    else:
        a, b = bench.mammal(root / "hg38.gz"), bench.mammal(root / "mm39.gz")
    ix, iy = bench.index(a), bench.index(b)
    links = {
        ix[x]: iy[y]
        for x, y in bench.pairs(root / ("jp" if yeast else "mgi"), yeast)
        if x in ix and y in iy
    }
    with TemporaryDirectory(dir=".") as temp:
        work = Path(temp).resolve()
        external, seconds = goc(work, repos, a, b, links)
        nblocks, nrows, inside = blocks(work, repos, a, b, links)

    def bed(prefix, genes):
        return sk.read_bed(
            f"{g.chrom} {g.start} {g.end} {prefix}{i:09d}" for i, g in enumerate(genes)
        )

    args = dict(bed_a=bed("A", a), bed_b=bed("B", b))
    data = list(
        sk.iter_blocks(
            ["###"] + [f"A{i:09d} B{j:09d} 1" for i, j in links.items()], format="jcvi"
        )
    )
    results = {}
    for k in (2, 10):
        times = []
        for _ in range(3):
            start = perf_counter()
            scores = {
                int(x.gene[1:]): x.result
                for x in sk.iter_conservation(data, flank=k, **args)
                if x.side == "A"
            }
            times.append(perf_counter() - start)
        assert len(scores) == len(links)
        expected = list(bench.evaluate(a, b, links, k, False))
        for i, s, o in expected:
            if (scores[i].score, scores[i].order) != (s, o):
                raise AssertionError(i)
        subset = sorted(links)[:: len(links) // 20][:20]
        start = perf_counter()
        for i in subset:
            result = sk.conservation(data, gene=f"A{i:09d}", flank=k, **args)
            if result.partners != (scores[i],):
                raise AssertionError(i)
        elapsed = perf_counter() - start
        values = {i: r.score for i, r in scores.items()}
        results[k] = dict(
            mean=mean(values.values()),
            pearson=correlation(
                [external[i] for i in links], list(values[i] for i in links)
            ),
            inside=mean(values[i] for i in inside),
            outside=mean(values[i] for i in links if i not in inside),
            batch_seconds=median(times),
            single_20_seconds=elapsed,
        )
    return dict(
        dataset="yeast" if yeast else "mammal",
        pairs=len(links),
        goc_mean=mean(external.values()),
        goc_seconds=seconds,
        blocks=nblocks,
        anchors=nrows,
        inside=len(inside),
        results=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("repos", type=Path)
    opts = parser.parse_args()
    repo = opts.repos.resolve()
    bench.inputs(opts.data)
    print(json.dumps(jcvi(repo)), flush=True)
    for yeast in (True, False):
        print(json.dumps(run(opts.data, repo, yeast)), flush=True)
