"""The toy model must reproduce independently calculated errors.

Never change a value or tolerance here to make a test pass.
"""

import pytest

from dualgrav.disturbances import breathing_kick, uniform_kick
from dualgrav.estimators import ESTIMATORS, acceleration_error
from dualgrav.metrics import windowed_rms
from dualgrav.populations import COLD_SIGMA_KMS, HOT_SIGMA_KMS
from dualgrav.potentials import DiscHaloPotential
from dualgrav.simulation import simulate
from dualgrav.units import KMS_TO_PC_PER_MYR

HEIGHTS = [400.0, 800.0]
TOLERANCE = 0.002  # km/s/Myr
COLUMNS = [("least_squares", "cold"), ("least_squares", "hot")]
COLUMNS += [("jeans_raw", "cold"), ("jeans_raw", "hot")]
# RMS errors in km/s/Myr, in the order of COLUMNS.
REFERENCE = {
    ("uniform", 400.0, (0, 100)): (0.236, 0.177, 0.293, 0.176),
    ("uniform", 400.0, (100, 300)): (0.181, 0.074, 0.215, 0.071),
    ("uniform", 400.0, (300, 600)): (0.083, 0.020, 0.091, 0.012),
    ("breathing", 400.0, (0, 100)): (0.257, 0.154, 0.282, 0.158),
    ("breathing", 400.0, (100, 300)): (0.144, 0.034, 0.154, 0.028),
    ("breathing", 400.0, (300, 600)): (0.057, 0.015, 0.051, 0.006),
    ("uniform", 800.0, (100, 300)): (0.208, 0.120, 0.289, 0.128),
    ("breathing", 800.0, (100, 300)): (0.310, 0.109, 0.408, 0.117),
}


@pytest.fixture(scope="module")
def errors():
    """Return times, and errors by (kick, population, estimator)."""
    potential = DiscHaloPotential()
    truth = potential.acceleration(HEIGHTS)
    result = {}
    for kick_name, kick in [
        ("uniform", uniform_kick()),
        ("breathing", breathing_kick()),
    ]:
        for population, sigma in [("cold", COLD_SIGMA_KMS), ("hot", HOT_SIGMA_KMS)]:
            snapshots = simulate(sigma, kick, potential, HEIGHTS)
            for name in ESTIMATORS:
                result[kick_name, population, name] = acceleration_error(
                    snapshots, truth, name
                )
    return snapshots.times, result


@pytest.mark.parametrize(("case", "expected"), REFERENCE.items(), ids=str)
def test_rms_errors_match_reference(errors, case, expected):
    times, by_case = errors
    kick, height, window = case
    actual = [
        windowed_rms(by_case[kick, population, estimator], times, window)[
            HEIGHTS.index(height)
        ]
        for estimator, population in COLUMNS
    ]
    assert actual == pytest.approx(expected, abs=TOLERANCE)


def test_true_acceleration_matches_reference():
    actual = DiscHaloPotential().acceleration(HEIGHTS) / KMS_TO_PC_PER_MYR
    assert actual == pytest.approx([-1.536, -1.831], abs=0.0005)
