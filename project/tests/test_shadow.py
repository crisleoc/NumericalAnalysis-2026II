import numpy as np
import pytest

from src.config import BlackHoleParams
from src.horizons import horizons_numerical
from src.shadow import compute_isco, shadow_contour


def _mean_shadow_radius(params, theory="kerr"):
    x, y = shadow_contour(params, np.pi / 2, theory=theory, n_points=160)
    return float(np.mean(np.hypot(x, y)))


def test_schwarzschild_shadow_is_circle_and_isco_is_six_masses():
    params = BlackHoleParams(M=1.0, a=0.0, Q=0.0, alpha=0.0)

    x, y = shadow_contour(params, np.pi / 2, n_points=80)

    np.testing.assert_allclose(np.hypot(x, y), 3 * np.sqrt(3), atol=1e-9)
    assert compute_isco(params) == pytest.approx(6.0)


def test_rotating_shadow_is_shifted_and_asymmetric():
    params = BlackHoleParams(M=1.0, a=0.5)
    x, y = shadow_contour(params, np.pi / 2, n_points=120)

    assert len(x) == len(y) == 240
    assert abs(np.mean(x)) > 0.1
    assert abs(np.max(x) + np.min(x)) > 0.1
    assert np.min(y) < 0 < np.max(y)


def test_positive_4degb_coupling_reduces_mean_shadow_radius():
    kerr = BlackHoleParams(M=1.0, a=0.5)
    four_degb = BlackHoleParams(M=1.0, a=0.5, alpha=0.1)

    assert _mean_shadow_radius(four_degb, "4degb") < _mean_shadow_radius(kerr)


def test_kerr_isco_matches_known_prograde_and_retrograde_values():
    params = BlackHoleParams(M=1.0, a=0.5)

    assert compute_isco(params, prograde=True) == pytest.approx(4.2330, abs=1e-3)
    assert compute_isco(params, prograde=False) == pytest.approx(7.5546, abs=1e-3)


def test_numerical_isco_for_kerr_newman_and_4degb_is_outside_horizon():
    cases = (
        (BlackHoleParams(a=0.5, Q=0.2), "kerr_newman"),
        (BlackHoleParams(a=0.5, alpha=0.1), "4degb"),
    )
    for params, theory in cases:
        radius = compute_isco(params, theory)
        horizon = horizons_numerical(params, theory)["r_plus"]
        assert np.isfinite(radius)
        assert radius > horizon
