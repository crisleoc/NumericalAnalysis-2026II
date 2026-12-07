from typing import Dict

import numpy as np

from src.config import BlackHoleParams, GeodesicConstants, TheoryType
from src.metrics import delta


def _validate(
    state0: np.ndarray,
    params: BlackHoleParams,
    d_lam: float,
    n_steps: int,
    theory: TheoryType,
) -> np.ndarray:
    params.validate()
    if theory not in ("kerr", "kerr_newman", "4degb"):
        raise ValueError(f"Teoría no soportada: {theory}")
    state = np.asarray(state0, dtype=float)
    if state.shape != (5,) or not np.all(np.isfinite(state)):
        raise ValueError("state0 debe ser [r, theta, phi, p_r, p_theta].")
    if (
        state[0] <= 0
        or not np.isfinite(d_lam)
        or d_lam <= 0
        or not isinstance(n_steps, (int, np.integer))
        or n_steps <= 0
    ):
        raise ValueError("r, d_lam y n_steps deben ser positivos.")
    return state


def _delta_derivative(
    r: float, params: BlackHoleParams, theory: TheoryType
) -> float:
    m, q, alpha = params.M, params.Q, params.alpha
    if theory != "4degb" or alpha == 0:
        return 2 * (r - m)
    if r == 0:
        raise ValueError("r debe ser distinto de cero para 4degb.")
    radicand = 1 + 8 * alpha * m / r**3 - 4 * alpha * q**2 / r**4
    root = np.sqrt(radicand)
    root_prime = (-24 * alpha * m / r**4 + 16 * alpha * q**2 / r**5) / (2 * root)
    return (
        2 * r - 4 * m / (1 + root)
        + 2 * (2 * m * r - q**2) * root_prime / (1 + root) ** 2
    )


def _radial_potential(r: float, constants: GeodesicConstants,
                      params: BlackHoleParams, theory: TheoryType) -> tuple[float, float]:
    e, l, q, mu, a = (
        constants.E, constants.L, constants.Q_carter, constants.mu, params.a
    )
    d = float(delta(r, params, theory))
    p = e * (r**2 + a**2) - a * l
    term = mu**2 * r**2 + (l - a * e) ** 2 + q
    radial = p**2 - d * term
    derivative = (
        4 * e * r * p
        - _delta_derivative(r, params, theory) * term
        - 2 * d * mu**2 * r
    )
    return radial, derivative


def _polar_potential(theta: float, constants: GeodesicConstants,
                     params: BlackHoleParams) -> tuple[float, float]:
    e, l, q, mu, a = (
        constants.E, constants.L, constants.Q_carter, constants.mu, params.a
    )
    sine, cosine = np.sin(theta), np.cos(theta)
    if abs(sine) < 1e-14:
        if l != 0:
            raise ValueError("La coordenada theta está en una singularidad axial.")
        angular_term = 0.0
        angular_derivative = 0.0
    else:
        angular_term = l**2 / sine**2
        angular_derivative = 2 * l**2 * cosine / sine**3
    polar = q - cosine**2 * (a**2 * (mu**2 - e**2) + angular_term)
    derivative = (
        2 * a**2 * (mu**2 - e**2) * sine * cosine
        + angular_derivative
    )
    return polar, derivative


def _phi_rate(r: float, theta: float, constants: GeodesicConstants,
              params: BlackHoleParams, theory: TheoryType) -> float:
    e, l, a = constants.E, constants.L, params.a
    d = float(delta(r, params, theory))
    scale = max(r**2, params.M**2)
    if abs(d) <= 8 * np.finfo(float).eps * scale:
        raise ValueError("La coordenada phi es singular en el horizonte.")
    sine = np.sin(theta)
    if abs(sine) < 1e-14:
        if l != 0:
            raise ValueError("La coordenada theta está en una singularidad axial.")
        azimuthal_term = 0.0
    else:
        azimuthal_term = l / sine**2
    p = e * (r**2 + a**2) - a * l
    return a * p / d + azimuthal_term - a * e


def _energy_from_radial_state(r: float, p_r: float, constants: GeodesicConstants,
                              params: BlackHoleParams, theory: TheoryType) -> float:
    e, l, q, mu, a = constants.E, constants.L, constants.Q_carter, constants.mu, params.a
    d, radius_factor = float(delta(r, params, theory)), r**2 + a**2
    quadratic = radius_factor**2 - d * a**2
    linear = 2 * a * l * (d - radius_factor)
    constant = a**2 * l**2 - d * (mu**2 * r**2 + l**2 + q) - p_r**2
    if abs(quadratic) < np.finfo(float).tiny:
        return -constant / linear if linear else np.nan
    discriminant = linear**2 - 4 * quadratic * constant
    if discriminant < 0:
        return np.nan
    root = np.sqrt(discriminant)
    candidates = ((-linear + root) / (2 * quadratic), (-linear - root) / (2 * quadratic))
    return min(candidates, key=lambda value: abs(value - e))


def _rhs(state: np.ndarray, constants: GeodesicConstants,
         params: BlackHoleParams, theory: TheoryType) -> np.ndarray:
    r, theta, _, p_r, p_theta = state
    _, radial_prime = _radial_potential(r, constants, params, theory)
    _, polar_prime = _polar_potential(theta, constants, params)
    return np.array([
        p_r,
        p_theta,
        _phi_rate(r, theta, constants, params, theory),
        radial_prime / 2,
        polar_prime / 2,
    ])


def _trajectory(
    states: np.ndarray,
    constants: GeodesicConstants,
    params: BlackHoleParams,
    theory: TheoryType,
    d_lam: float,
) -> Dict[str, np.ndarray]:
    radial, theta, phi = states[:, 0], states[:, 1], states[:, 2]
    p_r, p_theta = states[:, 3], states[:, 4]
    q_hist, h_hist, e_hist = (np.empty(len(states)) for _ in range(3))
    for i, (r, angle, pr, ptheta) in enumerate(zip(radial, theta, p_r, p_theta)):
        polar, _ = _polar_potential(angle, constants, params)
        q_hist[i] = ptheta**2 + constants.Q_carter - polar
        e_hist[i] = _energy_from_radial_state(r, pr, constants, params, theory)
        radial_potential, _ = _radial_potential(r, constants, params, theory)
        h_hist[i] = 0.5 * (pr**2 - radial_potential + ptheta**2 - polar)
    return {
        "lam": np.arange(len(states), dtype=float) * d_lam,
        "r": radial.copy(),
        "theta": theta.copy(),
        "phi": phi.copy(),
        "E_hist": e_hist,
        "Q_hist": q_hist,
        "H_hist": h_hist,
    }


def _integrate(
    state0: np.ndarray,
    constants: GeodesicConstants,
    params: BlackHoleParams,
    theory: TheoryType,
    d_lam: float,
    n_steps: int,
    symplectic: bool,
) -> Dict[str, np.ndarray]:
    state = _validate(state0, params, d_lam, n_steps, theory)
    states = np.empty((n_steps + 1, 5), dtype=float)
    states[0] = state

    for step in range(n_steps):
        if symplectic:
            r, theta, phi, p_r, p_theta = state
            phi_before = _phi_rate(r, theta, constants, params, theory)
            _, radial_prime = _radial_potential(r, constants, params, theory)
            _, polar_prime = _polar_potential(theta, constants, params)
            p_r += 0.25 * d_lam * radial_prime
            p_theta += 0.25 * d_lam * polar_prime
            r += d_lam * p_r
            theta += d_lam * p_theta
            _, radial_prime = _radial_potential(r, constants, params, theory)
            _, polar_prime = _polar_potential(theta, constants, params)
            p_r += 0.25 * d_lam * radial_prime
            p_theta += 0.25 * d_lam * polar_prime
            phi += 0.5 * d_lam * (
                phi_before + _phi_rate(r, theta, constants, params, theory)
            )
            state = np.array([r, theta, phi, p_r, p_theta])
        else:
            k1 = _rhs(state, constants, params, theory)
            k2 = _rhs(state + 0.5 * d_lam * k1, constants, params, theory)
            k3 = _rhs(state + 0.5 * d_lam * k2, constants, params, theory)
            k4 = _rhs(state + d_lam * k3, constants, params, theory)
            state = state + d_lam * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        states[step + 1] = state

    return _trajectory(states, constants, params, theory, d_lam)


def integrate_rk4(
    state0: np.ndarray,
    constants: GeodesicConstants,
    params: BlackHoleParams,
    theory: TheoryType = "kerr",
    d_lam: float = 0.05,
    n_steps: int = 1000,
) -> dict:
    """Integra las ecuaciones geodésicas con Runge-Kutta clásico de orden 4."""
    return _integrate(state0, constants, params, theory, d_lam, n_steps, False)


def integrate_symplectic(
    state0: np.ndarray,
    constants: GeodesicConstants,
    params: BlackHoleParams,
    theory: TheoryType = "kerr",
    d_lam: float = 0.05,
    n_steps: int = 1000,
) -> dict:
    """Integra con Störmer-Verlet en el parámetro regularizado de Mino."""
    return _integrate(state0, constants, params, theory, d_lam, n_steps, True)


def compute_invariants_drift(
    trajectory: dict, constants: GeodesicConstants
) -> Dict[str, np.ndarray]:
    """Calcula deriva relativa; para una constante inicial cero devuelve deriva absoluta."""
    output = {}
    for key, initial in (("E_hist", constants.E), ("Q_hist", constants.Q_carter)):
        values = np.asarray(trajectory[key], dtype=float)
        difference = np.abs(values - initial)
        output["delta_E" if key == "E_hist" else "delta_Q"] = (
            difference / abs(initial) if initial != 0 else difference
        )
    return output
