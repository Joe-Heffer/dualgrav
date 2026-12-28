"""Reproduce the early table for a weak breathing kick, at a faster setting.

The tolerances are those of docs/methods/toy-models.md, under "Realistic breathing".
Never loosen them here.
"""

import sys
from dataclasses import replace
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import realistic_breathing as study


@pytest.fixture(scope="module")
def rows():
    """Return the main case, with fewer particles and output times."""
    patch = pytest.MonkeyPatch()
    patch.setattr(study, "GRID", replace(study.GRID, n_v=1201, t_output=10.0))
    patch.setattr(study, "N_PARTICLES", 100_000)
    yield study.run(study.SHARED, kicked=True)
    patch.undo()


def test_every_early_share_is_reproduced(rows):
    planned = [row for row in study.compare_early(rows) if row["planned"]]
    assert len(planned) == 12
    assert [row for row in planned if not row["matches"]] == []


def test_breathing_gradients_are_reproduced(rows):
    gradients = study.compare_gradients(rows)
    assert len(gradients) == 2
    assert all(row["matches"] for row in gradients)
