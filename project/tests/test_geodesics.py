import numpy as np
import pytest

from src.config import BlackHoleParams, GeodesicConstants
from src.geodesics import (
    compute_invariants_drift,
    integrate_rk4,
    integrate_symplectic,
)
from src.metrics import delta


def _bound_schwarzschild_initial_state():
    params = BlackHoleParams(M=1.0, a=0.0)
    constants = GeodesicConstants(E=0.96, L=3.8, Q_carter=0.0, mu=1.0)
    radius = 8.0
    radial_potential = (
        constants.E**2 * radius**4
        - delta(radius, params)
        * (constants.mu**2 * radius**2 + constants.L**2)
    )
    assert radial_potential > 0
    state = np.array([radius, np.pi / 2, 0.0, np.sqrt(radial_potential), 0.0])
    return state, constants, params


def test_long_symplectic_orbit_conserves_hamiltonian():
    state, constants, params = _bound_schwarzschild_initial_state()
    kwargs = {"d_lam": 0.002, "n_steps": 6000}

    symplectic = integrate_symplectic(state, constants, params, **kwargs)
    symplectic_error = np.max(
        np.abs(symplectic["H_hist"] - symplectic["H_hist"][0])
    )

    assert len(symplectic["lam"]) == 6001
    assert np.all(np.isfinite(symplectic["r"]))
    assert symplectic_error < 6e-4


def test_integrators_return_expected_trajectory_histories():
    state, constants, params = _bound_schwarzschild_initial_state()

    trajectory = integrate_rk4(state, constants, params, n_steps=12)

    for key in ("lam", "r", "theta", "phi", "E_hist", "Q_hist", "H_hist"):
        assert trajectory[key].shape == (13,)
    assert trajectory["E_hist"][0] == pytest.approx(constants.E)
    assert np.all(np.isfinite(trajectory["E_hist"]))
    assert trajectory["Q_hist"][0] == pytest.approx(constants.Q_carter)


def test_invariant_drift_uses_absolute_change_when_initial_carter_is_zero():
    constants = GeodesicConstants(E=2.0, L=1.0, Q_carter=0.0)
    trajectory = {
        "E_hist": np.array([2.0, 2.1, 1.9]),
        "Q_hist": np.array([0.0, 0.02, -0.01]),
    }

    drift = compute_invariants_drift(trajectory, constants)

    np.testing.assert_allclose(drift["delta_E"], [0.0, 0.05, 0.05])
    np.testing.assert_allclose(drift["delta_Q"], [0.0, 0.02, 0.01])


def test_integrator_rejects_state_with_wrong_layout():
    with pytest.raises(ValueError, match="state0 debe ser"):
        integrate_rk4(np.zeros(4), GeodesicConstants(1.0, 1.0, 0.0), BlackHoleParams())