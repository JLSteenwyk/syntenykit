"""Install the built wheel offline and exercise it outside the source tree."""

import json
import os
import subprocess
import tempfile
import venv
from importlib.metadata import version
from pathlib import Path


def check(directory: Path) -> None:
    root = Path(__file__).resolve().parents[1]
    wheel = root / "dist" / f"syntenykit-{version('syntenykit')}-py3-none-any.whl"
    fixture = root / "tests" / "fixtures" / "two_blocks.collinearity"
    venv.create(directory, with_pip=True)
    windows = os.name == "nt"
    scripts = directory / ("Scripts" if windows else "bin")
    python = scripts / ("python.exe" if windows else "python")
    cli = scripts / ("syntenykit.exe" if windows else "syntenykit")
    env = dict(os.environ)
    env.pop("PYTHONPATH", None)

    def run(*args):
        return subprocess.check_output(args, cwd=directory, env=env)

    run(python, "-m", "pip", "install", "--no-index", wheel)
    run(python, "-m", "pip", "check")
    for prefix in [(cli,), (python, "-m", "syntenykit")]:
        catalogue = json.loads(run(*prefix, "--describe"))
        assert catalogue["schema_version"] == "1"
        for name in catalogue["commands"]:
            assert (
                json.loads(run(*prefix, name, "--schema"))["properties"]["command"][
                    "const"
                ]
                == name
            )
        for kind in ("dotplot", "map", "matrix", "links"):
            assert b"<svg" in run(
                *prefix,
                "plot",
                fixture,
                "--kind",
                kind,
                "--bed-a",
                fixture.with_name("genes.bed"),
            )
        for cmd, args in [
            ("stack", ["--track", "aa1", "--track", "bb1"]),
            ("neighborhood", ["--gene", "A.2", "--flank", "1"]),
        ]:
            assert b"<svg" in run(
                *prefix, cmd, fixture, "--bed-a", fixture.with_name("genes.bed"), *args
            )
        assert b"Block 1" in run(*prefix, "inspect", fixture, "--gene", "C.7")
        assert run(*prefix, "filter", fixture, "--orientation", "minus").startswith(
            b"## Alignment 1"
        )
        assert len(run(*prefix, "export", fixture).splitlines()) == 6

        for kind in ("comparison", "validation"):
            assert b"<svg" in run(
                *prefix, "benchmark", root / "docs" / (kind + ".jsonl"), "--kind", kind
            )

        def data(*args):
            return json.loads(run(*prefix, *args, "--json"))["data"]

        assert [
            r["score"]
            for r in data(
                "conservation",
                fixture,
                "--gene",
                "A.2",
                "--bed-a",
                fixture.with_name("genes.bed"),
            )["partners"]
        ] == [0.8, 0.5]
        assert (
            data(
                "conservation",
                fixture,
                "--bed-a",
                fixture.with_name("genes.bed"),
                "--all-genes",
            )["comparisons"]
            == 10
        )
        bed = fixture.with_name("genes.bed")
        assert data("breakpoints", fixture, "--bed-a", bed)["candidates"] == 0
        scores = directory / "scores.tsv"
        scores.write_bytes(
            run(*prefix, "conservation", fixture, "--bed-a", bed, "--all-genes")
        )
        assert data("landscape", scores, "--bed-a", bed)["scored"] == 9
        assert (
            data("multispecies", fixture.with_name("comparisons.tsv"))[
                "informative_loci"
            ]
            == 3
        )
        assert data("duplicates", fixture.with_name("comparisons.tsv"))["families"] == 2
        assert (
            data(
                "phylogeny",
                fixture.with_name("comparisons.tsv"),
                "--tree",
                fixture.with_name("species.nwk"),
                "--orthogroups",
                fixture.with_name("Orthogroups.tsv"),
            )["tips"]
            == 3
        )
        anchors = fixture.with_suffix(".anchors")
        groups = fixture.with_name("Orthogroups.tsv")
        assert data("stats", anchors, "--format", "jcvi")["unknown_blocks"] == 2
        assert data("annotate", fixture, "--groups", groups)["ambiguous"] == 2
        assert data("network", fixture)["components"] == 4
        assert (
            data("compare", fixture, anchors, "--other-format", "jcvi")["shared_pairs"]
            == 5
        )
        tsv = directory / "export.tsv"
        tsv.write_bytes(run(*prefix, "export", fixture))
        assert data("stats", tsv, "--format", "tsv") == data("stats", fixture)
        for command in ("validate", "stats"):
            response = json.loads(run(*prefix, command, fixture, "--json"))
            expected = {"blocks": 2, "anchor_rows": 5}
            if command == "stats":
                expected.update(
                    distinct_gene_ids=9,
                    plus_blocks=1,
                    minus_blocks=1,
                    min_anchors=2,
                    max_anchors=3,
                    mean_anchors=2.5,
                )
            assert response["ok"] and response["data"] == expected
    print(f"Verified {wheel.name} in a clean environment")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as temp:
        check(Path(temp))
