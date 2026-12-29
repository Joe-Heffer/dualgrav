"""How many processors this process may use."""

import math
import os
from pathlib import Path

CGROUP = Path("/sys/fs/cgroup")


def _quota(root: Path) -> float | None:
    """Return the CPU time limit of a Linux container, in processors, or None."""
    try:
        if (root / "cpu.max").is_file():  # cgroup version 2
            quota, period = (root / "cpu.max").read_text().split()
        else:  # version 1
            quota = (root / "cpu" / "cpu.cfs_quota_us").read_text()
            period = (root / "cpu" / "cpu.cfs_period_us").read_text()
        # Version 2 writes "max" and version 1 writes -1 where there is no limit.
        processors = int(quota) / int(period)
    except (OSError, ValueError, ZeroDivisionError):
        return None
    return processors if processors > 0 else None


def available_cpus(cgroup: Path = CGROUP) -> int:
    """Return the number of processors to run on, at least 1.

    ``os.cpu_count`` gives every processor of the machine. A batch system can
    pin a process to some of them, and a container can limit its processor time.
    This takes the smaller of the two limits.

    Args:
        cgroup: Folder that holds the limits of the container.
    """
    if hasattr(os, "sched_getaffinity"):
        count = len(os.sched_getaffinity(0))
    else:
        count = os.cpu_count() or 1
    quota = _quota(cgroup)
    if quota is not None:
        count = min(count, math.ceil(quota))
    return max(count, 1)
