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
        assert b"<svg" in run(
            *prefix,
            "plot",
            fixture,
            "--kind",
            "dotplot",
            "--bed-a",
            fixture.with_name("genes.bed"),
        )
        assert b"Block 1" in run(*prefix, "inspect", fixture, "--gene", "C.7")
        assert run(*prefix, "filter", fixture, "--orientation", "minus").startswith(
            b"## Alignment 1"
        )
        assert len(run(*prefix, "export", fixture).splitlines()) == 6
        assert (
            json.loads(
                run(
                    *prefix,
                    "stats",
                    fixture.with_suffix(".anchors"),
                    "--format",
                    "jcvi",
                    "--json",
                )
            )["data"]["unknown_blocks"]
            == 2
        )
        assert (
            json.loads(
                run(
                    *prefix,
                    "annotate",
                    fixture,
                    "--groups",
                    fixture.with_name("Orthogroups.tsv"),
                    "--json",
                )
            )["data"]["ambiguous"]
            == 2
        )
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
