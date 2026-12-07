import math
from typing import Tuple

import numpy as np
from scipy.optimize import brentq, root

from src.config import BlackHoleParams, TheoryType
from src.horizons import horizons_numerical
from src.metrics import delta


def _delta_prime(r: float, params: BlackHoleParams, theory: TheoryType) -> float:
    m, q, alpha = params.M, params.Q, params.alpha
    if theory != "4degb" or alpha == 0:
        return 2 * (r - m)
    radicand = 1 + 8 * alpha * m / r**3 - 4 * alpha * q**2 / r**4
    s = np.sqrt(radicand)
    sp = (-24 * alpha * m / r**4 + 16 * alpha * q**2 / r**5) / (2 * s)
    return 2 * r - 4 * m / (1 + s) + 2 * (2 * m * r - q**2) * sp / (1 + s) ** 2


def _delta_second(r: float, params: BlackHoleParams, theory: TheoryType) -> float:
    if theory != "4degb" or params.alpha == 0:
        return 2.0
    step = max(abs(r), params.M) * 1e-4
    return (
        float(delta(r + step, params, theory))
        - 2 * float(delta(r, params, theory))
        + float(delta(r - step, params, theory))
    ) / step**2


def _impact_parameters(
    r: float, params: BlackHoleParams, theory: TheoryType
) -> Tuple[float, float]:
    a = params.a
    d, dp = float(delta(r, params, theory)), _delta_prime(r, params, theory)
    if abs(dp) <= np.finfo(float).tiny or abs(a) <= np.finfo(float).tiny:
        raise ValueError("No se pueden obtener parámetros de impacto en este radio.")
    p = 4 * r * d / dp
    xi = (r**2 + a**2 - p) / a
    eta = p**2 / d - (xi - a) ** 2
    return xi, eta


def shadow_contour(
    params: BlackHoleParams,
    theta_0: float,
    theory: TheoryType = "kerr",
    n_points: int = 200,
) -> Tuple[np.ndarray, np.ndarray]:
    """Calcula el contorno celeste a partir de órbitas esféricas de fotones."""
    params.validate()
    if theory not in ("kerr", "kerr_newman", "4degb"):
        raise ValueError(f"Teoría no soportada: {theory}")
    if not 0 < theta_0 < np.pi:
        raise ValueError("theta_0 debe estar estrictamente entre 0 y pi.")
    if n_points < 8:
        raise ValueError("n_points debe ser al menos 8.")

    horizons = horizons_numerical(params, theory)
    if not horizons["converged"]:
        raise ValueError("No se encontró un horizonte exterior.")
    r_plus = float(horizons["r_plus"])
    mass, spin = params.M, params.a

    if spin == 0:
        def spherical_condition(r: float) -> float:
            return r * _delta_prime(r, params, theory) - 4 * float(delta(r, params, theory))

        upper = max(12 * mass, 8 * math.sqrt(abs(params.alpha)), 8 * abs(params.Q))
        r_ph = brentq(spherical_condition, r_plus * (1 + 1e-8), upper)
        impact = r_ph**2 / math.sqrt(float(delta(r_ph, params, theory)))
        angles = np.linspace(0, 2 * np.pi, n_points, endpoint=False)
        return impact * np.cos(angles), impact * np.sin(angles)

    theta_sine = math.sin(theta_0)
    theta_cosine = math.cos(theta_0)
    cotangent = theta_cosine / theta_sine
    scale = max(mass, abs(spin), abs(params.Q), math.sqrt(abs(params.alpha)))
    lower = r_plus + scale * 1e-9
    upper = max(12 * mass, r_plus + 8 * scale, 8 * math.sqrt(abs(params.alpha)))

    def screen_height_squared(r: float) -> float:
        xi, eta = _impact_parameters(r, params, theory)
        return eta + spin**2 * theta_cosine**2 - xi**2 * cotangent**2

    grid = np.linspace(lower, upper, max(4000, 40 * n_points))
    with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
        heights = np.array([screen_height_squared(r) for r in grid])
    visible = np.flatnonzero(np.isfinite(heights) & (heights >= 0))
    if visible.size < 2:
        raise ValueError("No se halló un intervalo visible de órbitas de fotones.")
    segments = np.split(visible, np.flatnonzero(np.diff(visible) > 1) + 1)
    segment = max(segments, key=len)
    first, last = int(segment[0]), int(segment[-1])
    root_xtol = max(np.finfo(float).tiny, mass * 1e-12)
    r_min, r_max = grid[first], grid[last]
    if first > 0 and heights[first - 1] < 0:
        r_min = brentq(screen_height_squared, grid[first - 1], grid[first], xtol=root_xtol)
    if last < len(grid) - 1 and heights[last + 1] < 0:
        r_max = brentq(screen_height_squared, grid[last], grid[last + 1], xtol=root_xtol)

    radii = np.linspace(r_min, r_max, n_points)
    impacts = np.array([_impact_parameters(r, params, theory) for r in radii])
    xi, eta = impacts[:, 0], impacts[:, 1]
    height = np.sqrt(np.maximum(
        eta + spin**2 * theta_cosine**2 - xi**2 * cotangent**2, 0
    ))
    x_top = -xi / theta_sine
    return np.concatenate((x_top, x_top[::-1])), np.concatenate((height, -height[::-1]))


def _kerr_isco(params: BlackHoleParams, prograde: bool) -> float:
    m, a = params.M, params.a
    spin = a / m
    if spin > 1:
        raise ValueError("Kerr requiere a/M <= 1 para un agujero negro.")
    z1 = 1 + (1 - spin**2) ** (1 / 3) * (
        (1 + spin) ** (1 / 3) + (1 - spin) ** (1 / 3)
    )
    z2 = math.sqrt(3 * spin**2 + z1**2)
    sign = 1 if prograde else -1
    return m * (3 + z2 - sign * math.sqrt((3 - z1) * (3 + z1 + 2 * z2)))


def compute_isco(
    params: BlackHoleParams,
    theory: TheoryType = "kerr",
    prograde: bool = True,
) -> float:
    """Calcula el ISCO de Kerr con Bardeen y resuelve el caso general numéricamente."""
    params.validate()
    if theory not in ("kerr", "kerr_newman", "4degb"):
        raise ValueError(f"Teoría no soportada: {theory}")
    if theory == "kerr":
        return _kerr_isco(params, prograde)

    horizons = horizons_numerical(params, theory)
    if not horizons["converged"]:
        raise ValueError("No se encontró un horizonte para calcular el ISCO.")
    r_horizon = float(horizons["r_plus"])
    direction = 1 if prograde else -1
    reference = _kerr_isco(BlackHoleParams(M=params.M, a=min(params.a, params.M)), prograde)
    r0 = max(reference, 1.05 * r_horizon)
    root_term = r0**1.5 - 3 * params.M * math.sqrt(r0) + 2 * direction * params.a * math.sqrt(params.M)
    root_term = max(root_term, 1e-12)
    denom = r0**0.75 * math.sqrt(root_term)
    e0 = (r0**1.5 - 2 * params.M * math.sqrt(r0) + direction * params.a * math.sqrt(params.M)) / denom
    l0 = direction * math.sqrt(params.M) * (
        r0**2 - direction * 2 * params.a * math.sqrt(params.M * r0) + params.a**2
    ) / denom

    def equations(values: np.ndarray) -> np.ndarray:
        r, energy, angular_momentum = values
        d = float(delta(r, params, theory))
        dp, dpp = _delta_prime(r, params, theory), _delta_second(r, params, theory)
        p = energy * (r**2 + params.a**2) - params.a * angular_momentum
        a_term = r**2 + (angular_momentum - params.a * energy) ** 2
        radial = p**2 - d * a_term
        first = 4 * energy * r * p - dp * a_term - 2 * r * d
        second = 4 * energy * p + 8 * energy**2 * r**2 - dpp * a_term - 4 * r * dp - 2 * d
        return np.array([radial / params.M**4, first / params.M**3, second / params.M**2])

    for factor in (1.0, 1.1, 1.25, 1.5):
        trial_r = max(r0 * factor, 1.05 * r_horizon)
        result = root(equations, [trial_r, e0, l0])
        r, energy, angular_momentum = result.x
        if (
            result.success
            and r > r_horizon
            and energy > 0
            and direction * angular_momentum > 0
            and np.linalg.norm(equations(result.x)) < 1e-6
        ):
            return float(r)
    raise ValueError("No se pudo resolver el ISCO para estos parámetros.")
