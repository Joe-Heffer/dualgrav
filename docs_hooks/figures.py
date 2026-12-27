"""MkDocs hook: draw the explanatory figures and add them to the site.

Generated results are not committed, so the site build draws them itself.
They are drawn once per process. Restart `mkdocs serve` after changing the script.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

from mkdocs.structure.files import File

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "explain_figures.py"
NAMES = (
    "explain_slice.png",
    "explain_selection.png",
    "explain_populations.png",
    "explain_toy.png",
    "explain_figures.json",
)
_output = None


def on_files(files, config):
    """Run the figure script and add what it writes under `figures/`."""
    global _output
    if _output is None:
        output = tempfile.TemporaryDirectory()
        subprocess.run(
            [sys.executable, str(SCRIPT), "--output-dir", output.name], check=True
        )
        _output = output
    for name in NAMES:
        files.append(
            File.generated(
                config, f"figures/{name}", abs_src_path=str(Path(_output.name, name))
            )
        )
    return files
