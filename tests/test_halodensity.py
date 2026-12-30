"""Tests for the conversion from acceleration error to dark matter density error."""

import json
import sys
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import dark_matter_error
from dark_matter_error import density_rows, density_tables, input_reasons
from stage1_training_design import SETTINGS

from dualgrav.calibration import agreement_probability, combined_error_bound
from dualgrav.halodensity import halo_density_error, visible_matter_density_error
from dualgrav.potentials import DiscHaloPotential
from dualgrav.units import KMS_TO_PC_PER_MYR


@pytest.mark.parametrize("height", [-800.0, -400.0, 400.0, 800.0])
def test_extra_halo_is_read_back(height):
    """The pull of a denser halo, taken as an error, must give the extra density."""
    true, dense = DiscHaloPotential(), DiscHaloPotential(halo_density=0.0104)
    error = dense.acceleration(height) - true.acceleration(height)
    assert halo_density_error(error, height) == pytest.approx(0.002, rel=1e-12)


@pytest.mark.parametrize("height", [-400.0, 400.0, 800.0])
def test_visible_error_matches_the_pull_of_the_extra_matter(height):
    true, heavy = DiscHaloPotential(), DiscHaloPotential(surface_density=56.4)
    error = heavy.acceleration(height) - true.acceleration(height)
    assert visible_matter_density_error(3.4, height, 250.0) == pytest.approx(
        float(halo_density_error(error, height)), rel=1e-12
    )


def test_limits_of_the_visible_error():
    # Far above the disc all of the matter is below, so the error is δΣ / 2z.
    assert visible_matter_density_error(3.4, 1e5, 250.0) == pytest.approx(
        3.4 / 2e5, rel=1e-12
    )
    # Near the plane it is the error in the density there, which is δΣ / 2h.
    assert visible_matter_density_error(3.4, 0.01, 250.0) == pytest.approx(
        3.4 / 500, rel=1e-8
    )
    assert visible_matter_density_error(0.0, 400.0, 250.0) == 0.0


def test_bad_input_is_refused():
    with pytest.raises(ValueError, match="height cannot be 0"):
        halo_density_error(0.1, 0.0)
    with pytest.raises(ValueError, match="height cannot be 0"):
        visible_matter_density_error(1.0, 0.0, 250.0)
    with pytest.raises(ValueError, match="must be positive"):
        visible_matter_density_error(1.0, 400.0, 0.0)
    with pytest.raises(ValueError, match="must not be negative"):
        visible_matter_density_error(-1.0, 400.0, 250.0)


def test_agreement_probability_broadcasts_and_validates():
    np.testing.assert_allclose(
        agreement_probability([-0.2, 0.0, 0.2], 0.0, 0.1), [0.0, 1.0, 0.0]
    )
    with pytest.raises(ValueError, match="must not be negative"):
        agreement_probability([0.0], [0.1], -0.1)
    with pytest.raises(ValueError, match="must not be negative"):
        agreement_probability([0.0], [-0.1], 0.1)


def test_combined_bound_limits():
    ones = np.ones(20)
    # A Gaussian alone gives 1.96 standard errors.
    assert combined_error_bound(0 * ones, 2 * ones, ones, 0.95) == pytest.approx(
        2 * 1.959964, rel=1e-6
    )
    # With no Gaussian error it is the percentile, whatever the signs.
    errors = np.arange(1.0, 21.0) * np.where(np.arange(20) % 2, 1, -1)
    assert combined_error_bound(errors, 0 * ones, ones, 0.95) == pytest.approx(19.0)
    # Cases with no weight do not count, even if their error is huge.
    weight = (np.abs(errors) <= 10).astype(float)
    assert combined_error_bound(errors, 0 * ones, weight, 0.90) == pytest.approx(9.0)
    assert combined_error_bound(
        [1.0, 1e30], [0.0, 0.0], [1.0, 0.0], 0.95
    ) == pytest.approx(1.0)
    # Scalar and 2D inputs work like 1D inputs.
    assert combined_error_bound(0.0, 2.0, 1.0, 0.95) == pytest.approx(
        2 * 1.959964, rel=1e-6
    )
    assert combined_error_bound(
        np.zeros((2, 2)), np.full((2, 2), 2.0), np.ones((2, 2)), 0.95
    ) == pytest.approx(2 * 1.959964, rel=1e-6)
    # A large error with a small Gaussian one is only ever exceeded on one side.
    assert combined_error_bound([-100.0], [1.0], [1.0], 0.95) == pytest.approx(
        101.644854, rel=1e-6
    )


def test_combined_bound_against_random_errors():
    rng = np.random.default_rng(5)
    errors, sizes = np.array([0.0, 1.0, -3.0]), np.array([1.0, 0.5, 2.0])
    weight = np.array([0.5, 0.3, 0.2])
    case = rng.choice(3, size=400_000, p=weight)
    drawn = np.abs(errors[case] + sizes[case] * rng.standard_normal(case.size))
    bound = combined_error_bound(errors, sizes, weight, 0.95)
    # The binomial standard error of the share is 0.00034, and this is five of them.
    assert np.mean(drawn <= bound) == pytest.approx(0.95, abs=0.0018)


@pytest.mark.parametrize(
    ("arguments", "message"),
    [
        (([1.0], [1.0, 2.0], [1.0], 0.9), "same shape"),
        (([1.0], [-1.0], [1.0], 0.9), "negative"),
        (([1.0], [1.0], [0.0], 0.9), "zero"),
        (([1.0], [1.0], [1.0], 1.0), "between 0 and 1"),
    ],
)
def test_combined_bound_refuses_bad_input(arguments, message):
    with pytest.raises(ValueError, match=message):
        combined_error_bound(*arguments)


def _records() -> list[dict[str, float | str]]:
    """Return cases in the fixed potential whose pull is wrong by 10%."""
    model = DiscHaloPotential()
    return [
        {
            "pair": "16v21",
            "kind": kind,
            "height_pc": str(int(height)),
            "grad_kms_kpc": 1.0,
            "true_pull_kms_myr": -float(model.acceleration(height)) / KMS_TO_PC_PER_MYR,
            "window_err_model9": error,
            "window_model9_error": 0.02,
            "window_difference": 0.0,
            "window_difference_error": 0.04,
        }
        for kind, error in (("steady", 0.5), ("uniform", 0.1), ("breathing", -0.1))
        for height in (400.0, 800.0)
    ]


def test_tables_give_each_term_and_the_sum():
    tables = density_tables(_records())["16v21"]
    assert set(tables) == {"35000", "200000"}
    assert set(tables["35000"]) == {"400", "800"}
    group = tables["35000"]["400"]["all"]
    # The steady case is not one that the rule scores.
    assert group["n_cases"] == 2
    row = group["mckee_2015"][0]
    pull = -float(DiscHaloPotential().acceleration(400.0))
    size = float(halo_density_error(-0.1 * pull, 400.0))
    assert row["disequilibrium"] == pytest.approx(size)
    assert row["disequilibrium_max"] == pytest.approx(size)
    assert row["sampling"] == pytest.approx(1.959964 * 0.2 * size, rel=1e-6)
    assert row["visible_matter"] == pytest.approx(
        1.959964 * 3.4 * np.tanh(1.6) / 800, rel=1e-6
    )
    assert row["disequilibrium"] < row["disequilibrium_and_sampling"] < row["all_terms"]
    # Only the visible matter depends on the source, and only sampling on the stars.
    assert group["read_2014"][0]["visible_matter"] == pytest.approx(
        row["visible_matter"] * 4.9 / 3.4
    )
    more = tables["200000"]["400"]["all"]["mckee_2015"][0]
    assert more["sampling"] == pytest.approx(row["sampling"] * np.sqrt(35 / 200))
    assert more["visible_matter"] == pytest.approx(row["visible_matter"])


def test_no_case_that_agrees_gives_no_bound():
    rows = [r | {"window_difference": 0.5} for r in _records()]
    rows = [
        r | {"window_difference_error": 0.0} for r in rows if r["height_pc"] == "400"
    ]
    row = density_rows(rows, 400.0, 35_000, 3.4)[0]
    assert row["agreeing_fraction"] == 0.0
    assert row["all_terms"] is None
    assert row["disequilibrium_max"] is None


@pytest.mark.parametrize("split", ["train", "held_out"])
def test_both_splits_are_converted_alike(split, tmp_path, monkeypatch):
    settings = asdict(SETTINGS["held_out"])
    # The two Stage 1 scripts record their settings in different places.
    parameters = (
        {"split": split, "settings": settings}
        if split == "train"
        else {"split": split, **settings}
    )
    source = {"records": _records(), "provenance": {"parameters": parameters}}
    path = tmp_path / "stage1.json"
    path.write_text(json.dumps(source), encoding="utf-8")
    argv = ["dark_matter_error", "--input", str(path), "--output-dir", str(tmp_path)]
    monkeypatch.setattr(sys, "argv", argv)
    dark_matter_error.main()
    result = json.loads((tmp_path / f"dark_matter_error_{split}.json").read_text())
    assert result["split"] == split
    assert result["tables"] == density_tables(_records())


def test_unsuitable_inputs_are_refused(tmp_path, monkeypatch):
    coarse = {"split": "train", "settings": asdict(SETTINGS["coarse"])}
    source = {"records": _records(), "provenance": {"parameters": coarse}}
    assert input_reasons(source) == ["The runs did not use the held-out settings."]
    old = [{k: v for k, v in r.items() if k != "true_pull_kms_myr"} for r in _records()]
    assert len(input_reasons({"records": old, "provenance": {"parameters": {}}})) == 3
    no_model9 = [
        {k: v for k, v in r.items() if k != "window_model9_error"} for r in _records()
    ]
    held_out = {"split": "train", "settings": asdict(SETTINGS["held_out"])}
    assert (
        len(
            input_reasons(
                {"records": no_model9, "provenance": {"parameters": held_out}}
            )
        )
        == 1
    )
    assert input_reasons({"records": [], "provenance": {"parameters": held_out}}) == [
        "The file has no records."
    ]
    path = tmp_path / "coarse.json"
    path.write_text(json.dumps(source), encoding="utf-8")
    monkeypatch.setattr(sys, "argv", ["dark_matter_error", "--input", str(path)])
    with pytest.raises(SystemExit):
        dark_matter_error.main()
