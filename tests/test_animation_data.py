"""Checks of the frames for the animations on the site."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

from animation_data import atlas, densities, number_density, origins

from dualgrav.disturbances import no_kick
from dualgrav.potentials import DiscHaloPotential
from dualgrav.simulation import Grid


def test_steady_population_does_not_change_between_frames():
    potential = DiscHaloPotential()
    z, v = np.linspace(-800, 800, 41), np.linspace(-90, 90, 181)
    traced = origins(z, v, potential, Grid(t_max=100.0))
    nu = number_density(densities(traced, no_kick, 12.0, potential))
    # The share of the peak at t = 0 follows exp(-Φ/σ²), and stays there.
    np.testing.assert_allclose(nu, np.broadcast_to(nu[0], nu.shape), atol=1e-4)
    assert nu[0].max() == 1.0


def test_atlas_puts_positive_velocity_at_the_top_of_each_frame():
    f = np.zeros((13, 2, 3))
    f[12, 1, 0] = 0.25  # the last frame, the larger velocity, the first height
    image = atlas(f, "#000000")
    assert image.shape == (4, 33, 4)
    assert image[2, 3, 3] == 128
    assert np.count_nonzero(image[..., 3]) == 1
