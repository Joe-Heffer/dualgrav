"""Early figures for selection, smoothing and the best population."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from errors_table import baseline_rows, disturbance_errors, port_rows, star_noise


def test_early_figures_are_reproduced():
    """The tolerances were fixed in docs/methods/errors-and-selection.md."""
    rows = port_rows()
    assert len(rows) == 11
    assert [row["quantity"] for row in rows if not row["matches"]] == []


def test_best_population_late_after_a_uniform_kick(monkeypatch):
    """At 400 pc the early totals were 0.035 at 16 km/s and 0.073 at 25 km/s."""
    sigmas = (12.0, 16.0, 20.0, 25.0)
    monkeypatch.setattr("errors_table.SIGMAS_KMS", sigmas)
    monkeypatch.setattr("errors_table.HEIGHTS", (400.0,))
    monkeypatch.setattr("errors_table.WINDOWS", ((600.0, 1000.0),))
    monkeypatch.setattr("errors_table.BASELINE_ESTIMATORS", ("jeans_central",))
    errors = {
        ("uniform", sigma): disturbance_errors(("uniform", sigma)) for sigma in sigmas
    }
    monkeypatch.setattr("errors_table.KICKS", ("uniform",))
    rows = {row["sigma_kms"]: row for row in baseline_rows(errors)}
    assert [sigma for sigma, row in rows.items() if row["best"]] == [16.0]
    assert abs(float(rows[16.0]["total"]) - 0.035) < 0.005
    assert abs(float(rows[25.0]["total"]) - 0.073) < 0.005


def test_noise_grows_with_dispersion():
    noise = [star_noise(sigma, 400.0) for sigma in (12.0, 25.0, 45.0)]
    assert np.all(np.diff(noise) > 0)
