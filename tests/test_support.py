"""Checks on time windows, settings and run records."""

import json

import numpy as np
import pytest

from dualgrav.metrics import observed_order, windowed_rms
from dualgrav.provenance import run_metadata
from dualgrav.simulation import Grid


def test_window_limits_and_kick_time():
    times = np.array([0.0, 50.0, 100.0, 200.0])
    errors = np.array([[99.0], [3.0], [4.0], [5.0]])
    assert windowed_rms(errors, times, (0, 100)) == pytest.approx([3.0])
    assert windowed_rms(errors, times, (50, 200)) == pytest.approx([np.sqrt(12.5)])
    with pytest.raises(ValueError, match="no snapshots"):
        windowed_rms(errors, times, (300, 600))


def test_grid_rejects_uneven_times():
    with pytest.raises(ValueError, match="whole number"):
        Grid(dt=0.3)


def test_metadata_records_inputs():
    record = json.loads(json.dumps(run_metadata({"sigma_kms": 12.0}, seed=7)))
    assert record["parameters"] == {"sigma_kms": 12.0}
    assert record["random_seed"] == 7
    assert "git_commit" in record


@pytest.mark.parametrize("power", [1, 2, 4])
def test_observed_order_of_a_known_power_law(power):
    exact = np.array([[1.0], [2.0], [3.0]])
    results = [exact + exact**2 * step**power for step in (0.4, 0.2, 0.1)]
    assert observed_order(*results) == pytest.approx([power])
