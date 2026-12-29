import numpy as np
from numpy.typing import NDArray

def evolve_particles_c(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    weight: NDArray[np.float64],
    history: NDArray[np.float64],
    halo_density: float,
    dt: float,
    n_steps: int,
    z_max: float,
    edge_limit: float,
    forcing_kind: int,
    f_amp: float,
    f_freq: float,
    f_inv_h: float,
    f_phase: float,
    f_ramp: float,
) -> int: ...
def trace_back_history_c(
    z_all: NDArray[np.float64],
    v_all: NDArray[np.float64],
    disc_history: NDArray[np.float64],
    halo_density: float,
    dt: float,
    every: int,
    n_outputs: int,
    z_max: float,
    forcing_kind: int,
    f_amp: float,
    f_freq: float,
    f_inv_h: float,
    f_phase: float,
    f_ramp: float,
) -> None: ...
def leapfrog_dischalo_c(
    z: NDArray[np.float64],
    v: NDArray[np.float64],
    surface_density: float,
    scale_height: float,
    halo_density: float,
    dt: float,
    n_steps: int,
) -> None: ...
def trace_back_dischalo_forced_c(
    z_all: NDArray[np.float64],
    v_all: NDArray[np.float64],
    surface_density: float,
    scale_height: float,
    halo_density: float,
    dt: float,
    every: int,
    n_outputs: int,
    f_amp: float,
    f_freq: float,
    f_inv_h: float,
    f_phase: float,
    f_ramp: float,
) -> None: ...
def noisy_score_c(
    size: NDArray[np.float64],
    error: NDArray[np.float64],
    pos: NDArray[np.uint8],
    thresholds: NDArray[np.float64],
    tpr: NDArray[np.float64],
    fpr: NDArray[np.float64],
) -> None: ...
