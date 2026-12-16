"""Install the built wheel offline and exercise it outside the source tree."""

import json
import os
import subprocess
import tempfile
import venv
from pathlib import Path


def check(directory: Path) -> None:
    root = Path(__file__).resolve().parents[1]
    (wheel,) = (root / "dist").glob("syntenykit-*-py3-none-any.whl")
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
        assert json.loads(run(*prefix, "--describe"))["schema_version"] == "1"
        for command in ("validate", "stats"):
            schema = json.loads(run(*prefix, command, "--schema"))
            assert schema["properties"]["command"]["const"] == command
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
