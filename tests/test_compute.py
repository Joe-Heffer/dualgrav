"""Tests of the count of usable processors."""

import os
from pathlib import Path

import pytest

from dualgrav.compute import available_cpus


def test_no_limit_gives_the_processors_of_the_process(tmp_path: Path) -> None:
    (tmp_path / "cpu.max").write_text("max 100000\n")
    count = available_cpus(tmp_path)
    assert count == available_cpus(tmp_path / "absent")
    assert 1 <= count <= (os.cpu_count() or 1)


@pytest.mark.parametrize("limit", ["50000 100000", "100000 100000"])
def test_a_quota_of_one_processor_or_less_gives_one(tmp_path: Path, limit: str) -> None:
    (tmp_path / "cpu.max").write_text(limit)
    assert available_cpus(tmp_path) == 1


def test_the_quota_of_cgroup_version_1_is_read(tmp_path: Path) -> None:
    (tmp_path / "cpu").mkdir()
    (tmp_path / "cpu" / "cpu.cfs_quota_us").write_text("100000\n")
    (tmp_path / "cpu" / "cpu.cfs_period_us").write_text("100000\n")
    assert available_cpus(tmp_path) == 1
