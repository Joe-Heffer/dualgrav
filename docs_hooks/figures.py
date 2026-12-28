"""MkDocs hook: draw the figures and add them to the site.

Generated results are not committed, so the site build draws them itself.
They are drawn once per process. Restart `mkdocs serve` after changing a script.
"""

import subprocess
import sys
import tempfile
from itertools import chain
from pathlib import Path
from typing import Any

from mkdocs.structure.files import File

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
OUTPUTS = {
    "animation_data.py": (
        "animation.json",
        *(
            f"animation_{kick}_{population}.png"
            for kick in ("uniform", "breathing", "mixed")
            for population in ("cold", "hot")
        ),
    ),
    "self_gravity_figure.py": (
        "self_gravity_errors.png",
        "self_gravity_errors.json",
    ),
    "explain_figures.py": (
        "explain_slice.png",
        "explain_selection.png",
        "explain_populations.png",
        "explain_toy.png",
        "explain_first_pass.png",
        "explain_figures.json",
    ),
    "toy_reference_table.py": (
        "toy_reference.csv",
        "toy_reference.png",
        "toy_reference.json",
    ),
}
_output: tempfile.TemporaryDirectory[str] | None = None


def on_files(files: Any, config: Any) -> Any:
    """Run the figure scripts and add what they write under `figures/`."""
    global _output
    if _output is None:
        output = tempfile.TemporaryDirectory()
        for script in OUTPUTS:
            subprocess.run(
                [sys.executable, str(SCRIPTS / script), "--output-dir", output.name],
                check=True,
            )
        _output = output
    for name in chain.from_iterable(OUTPUTS.values()):
        files.append(
            File.generated(
                config, f"figures/{name}", abs_src_path=str(Path(_output.name, name))
            )
        )
    return files
