import mpmath as mp
import numpy as np
import pytest

from src.config import BlackHoleParams
from src.metrics import delta, g_tt, sigma


def test_kerr_newman_and_4degb_recover_kerr_when_charge_and_alpha_vanish():
    params = BlackHoleParams(M=1.0, a=0.5, Q=0.0, alpha=0.0)
    radii = np.array([1.7, 2.0, 3.5])

    kerr = delta(radii, params, "kerr")
    assert np.allclose(delta(radii, params, "kerr_newman"), kerr)
    assert np.allclose(delta(radii, params, "4degb"), kerr)


def test_4degb_small_alpha_uses_safe_kerr_newman_limit():
    radii = np.array([1.7, 2.0, 3.5])
    kerr = BlackHoleParams(M=1.0, a=0.5)
    nearly_zero_alpha = BlackHoleParams(M=1.0, a=0.5, alpha=1e-14)

    assert np.allclose(
        delta(radii, nearly_zero_alpha, "4degb"),
        delta(radii, kerr, "kerr"),
        rtol=1e-12,
        atol=1e-12,
    )


def test_scalar_and_array_inputs_preserve_numpy_precision():
    params = BlackHoleParams(M=1.0, a=0.5)
    scalar = sigma(2.0, np.pi / 2, params, precision="float32")
    array = delta(np.array([2.0, 3.0], dtype=np.float32), params, precision="float32")

    assert isinstance(scalar, np.float32)
    assert isinstance(array, np.ndarray)
    assert array.dtype == np.float32
    assert scalar == pytest.approx(4.0)
    assert np.allclose(array, np.array([0.25, 3.25], dtype=np.float32))


def test_precision_results_are_consistent_away_from_singularities():
    params = BlackHoleParams(M=1.2, a=0.4, Q=0.2, alpha=0.1)
    radii = np.array([2.3, 3.1])
    angles = np.array([0.4, 1.1])

    values32 = g_tt(radii, angles, params, "4degb", "float32")
    values64 = g_tt(radii, angles, params, "4degb", "float64")
    values128 = g_tt(radii, angles, params, "4degb", "float128")

    assert values32.dtype == np.float32
    assert values64.dtype == np.float64
    assert values128.dtype == object
    assert np.allclose(values32, values64, rtol=2e-6, atol=1e-7)
    assert np.allclose(
        values64,
        np.array([float(value) for value in values128]),
        rtol=1e-14,
        atol=1e-14,
    )
    assert mp.mp.dps == 15


def test_kerr_stable_form_retains_near_extremal_difference():
    params = BlackHoleParams(M=1.0, a=0.9999)

    stable_value = delta(1.0, params, precision="float32", stable=True)
    direct_value = delta(1.0, params, precision="float32", stable=False)

    with mp.workdps(34):
        rounded_spin = mp.mpf(str(np.float32(params.a)))
        reference = -(1 - rounded_spin) * (1 + rounded_spin)
        stable_error = abs(mp.mpf(str(stable_value)) - reference)
        direct_error = abs(mp.mpf(str(direct_value)) - reference)

    assert stable_error < direct_error


def test_g_tt_uses_sigma_and_delta_definitions():
    params = BlackHoleParams(M=1.0, a=0.5)
    radius = 3.0
    angle = np.pi / 2

    assert sigma(radius, angle, params) == pytest.approx(9.0)
    assert delta(radius, params) == pytest.approx(3.25)
    assert g_tt(radius, angle, params) == pytest.approx(-1 / 3)


def test_4degb_rejects_zero_radius_when_alpha_is_nonzero():
    params = BlackHoleParams(alpha=0.1)

    with pytest.raises(ValueError, match="r debe ser distinto de cero"):
        delta(0.0, params, "4degb")