"""Check the numerical accuracy of the Stage 1 spiral-force runs, fixed potential.

Compares each set of settings with a finer grid, for ``jeans_central`` in the 16, 19
and 21 km/s populations. It uses no held-out parameter. The held-out
settings are checked at 95 and 105 Myr, either side of the held-out run at 100 Myr.
Writes ``results/stage1_forcing_convergence/``.
"""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from stage1_held_out import HELD_OUT_SETTINGS
from stage1_training_design import (
    STRESS_SETTINGS,
    TRAINING_SETTINGS,
    _run_parallel_worker,
)

from dualgrav.estimators import jeans_central
from dualgrav.provenance import run_metadata
from dualgrav.simulation import Grid

LIMIT = 0.002
SIGMAS_KMS = (16.0, 19.0, 21.0)


def _cases() -> list[tuple[str, float, float, Grid, Grid]]:
    """Return a name, amplitude, period, grid and finer grid for each case."""
    cases: list[tuple[str, float, float, Grid, Grid]] = []
    # Snapshots every 100 Myr keep the long runs quick.
    for name, base, periods in (
        ("training", TRAINING_SETTINGS.forced, (110.0,)),
        ("held-out", HELD_OUT_SETTINGS.forced, (95.0, 105.0)),
    ):
        grid = replace(base, t_output=100.0)
        fine = replace(grid, v_max=360.0, n_v=7201, dz=0.25)
        cases += [(name, 0.10, period, grid, fine) for period in periods]
    stress = replace(STRESS_SETTINGS.forced, t_output=50.0)
    fine = replace(stress, n_v=7201, dz=0.25, dt=0.25)
    cases += [("stress", 0.20, period, stress, fine) for period in (110.0, 130.0)]
    return cases


def _accelerations(task: tuple[float, float, Grid]) -> NDArray[np.float64]:
    """Return estimates by population, time from 100 Myr, and height."""
    amplitude, period, grid = task
    key = ("fixed", "forcing", amplitude, period)
    _, (snapshots, times, _) = _run_parallel_worker((key, grid, 1, 5.0))
    return np.array(
        [
            jeans_central(s.f, s.velocities, s.dz)[times >= 100.0]
            for s in (snapshots[sigma] for sigma in SIGMAS_KMS)
        ]
    )


def main() -> None:
    """Run every case and its finer partner, and write the largest changes."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir", type=Path, default=Path("results/stage1_forcing_convergence")
    )
    args = parser.parse_args()
    cases = _cases()
    tasks = [(amp, per, g) for _, amp, per, *grids in cases for g in grids]
    # The longest runs first, so that they do not hold up the end.
    order = sorted(
        range(len(tasks)), key=lambda i: -tasks[i][2].n_v * tasks[i][2].t_max
    )
    with ProcessPoolExecutor(4) as pool:
        done = dict(
            zip(order, pool.map(_accelerations, [tasks[i] for i in order]), strict=True)
        )
    rows = []
    for i, (name, amplitude, period, grid, fine) in enumerate(cases):
        change = float(np.max(np.abs(done[2 * i] - done[2 * i + 1])))
        rows.append(
            {
                "settings": name,
                "amplitude": amplitude,
                "period_myr": period,
                "largest_change_kms_myr": change,
                "within_limit": change < LIMIT,
                "grid": asdict(grid),
                "finer_grid": asdict(fine),
            }
        )
        print(f"{name:9} {amplitude:.2f} {period:5.0f} Myr  {change:.5f}")
    payload = {
        "limit_kms_myr": LIMIT,
        "rows": rows,
        "provenance": run_metadata(parameters={"sigmas": SIGMAS_KMS}, seed=None),
    }
    args.output_dir.mkdir(parents=True, exist_ok=True)
    out_path = args.output_dir / "stage1_forcing_convergence.json"
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
