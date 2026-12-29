"""Tests of how the compiled kernels run."""

import os
import subprocess
import sys

FORK_AFTER_KERNEL = """
import multiprocessing
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from dualgrav.dynamics import leapfrog
from dualgrav.potentials import DiscHaloPotential


def work(_):
    z = np.linspace(-500.0, 500.0, 8000)
    return leapfrog(z, z * 0.01, DiscHaloPotential(), 0.5, 10)[0]


here = work(0)
with ProcessPoolExecutor(2, multiprocessing.get_context("fork")) as pool:
    for there in pool.map(work, range(2)):
        np.testing.assert_array_equal(there, here)
"""


def test_workers_forked_after_a_kernel_has_run_do_not_hang() -> None:
    """OpenMP threads of the parent once deadlocked the forked workers."""
    subprocess.run(
        [sys.executable, "-c", FORK_AFTER_KERNEL],
        check=True,
        timeout=120,
        env={**os.environ, "OMP_NUM_THREADS": "4"},
    )
