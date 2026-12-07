import numpy as np
import pytest

from src.config import BlackHoleParams
from src.horizons import (
    condition_number,
    ergosphere_radius,
    horizons_analytical,
    horizons_numerical,
    precision_audit,
)


def test_numerical_kerr_horizons_match_analytical_roots():
    params = BlackHoleParams(M=1.0, a=0.5)

    numerical = horizons_numerical(params, theory="kerr")
    analytical = horizons_analytical(params, theory="kerr")

    assert numerical["converged"]
    assert numerical["iterations"] > 0
    assert numerical["r_plus"] == pytest.approx(analytical[0], abs=1e-12)
    assert numerical["r_minus"] == pytest.approx(analytical[1], abs=1e-12)


def test_kerr_ergosphere_meets_horizon_at_poles_and_expands_at_equator():
    params = BlackHoleParams(M=1.0, a=0.5)
    angles = np.array([0.0, np.pi / 2])

    radii = ergosphere_radius(angles, params, theory="kerr")
    horizon = horizons_analytical(params, theory="kerr")[0]

    assert radii[0] == pytest.approx(horizon)
    assert radii[1] > radii[0]


def test_positive_4degb_coupling_reduces_outer_horizon_radius():
    kerr = BlackHoleParams(M=1.0, a=0.5)
    four_degb = BlackHoleParams(M=1.0, a=0.5, alpha=0.1)

    kerr_result = horizons_numerical(kerr, theory="kerr")
    four_degb_result = horizons_numerical(four_degb, theory="4degb")

    assert kerr_result["converged"]
    assert four_degb_result["converged"]
    assert four_degb_result["r_plus"] < kerr_result["r_plus"]


def test_float32_stable_horizon_avoids_discriminant_cancellation():
    params = BlackHoleParams(M=1.0, a=1 - 1e-7)

    audit = precision_audit(params)
    stable = audit["float32"]["stable"]
    unstable = audit["float32"]["unstable"]

    assert stable["absolute_error"] < unstable["absolute_error"]
    assert stable["relative_error"] < 1e-6
    assert unstable["relative_error"] > 1e-5
    assert unstable["bits_lost"] > stable["bits_lost"]


def test_4degb_ergosphere_is_found_numerically():
    params = BlackHoleParams(M=1.0, a=0.5, alpha=0.1)
    horizons = horizons_numerical(params, theory="4degb")

    radii = ergosphere_radius(np.array([0.0, np.pi / 2]), params, theory="4degb")

    assert radii[0] == pytest.approx(horizons["r_plus"], abs=1e-10)
    assert radii[1] > radii[0]


def test_condition_number_diverges_at_a_horizon():
    params = BlackHoleParams(M=1.0, a=0.5)
    horizon = horizons_analytical(params)[0]

    assert condition_number(horizon, params) == float("inf")