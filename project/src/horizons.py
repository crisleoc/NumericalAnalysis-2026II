import math
from typing import Dict, Optional, Tuple, Union

import mpmath as mp
import numpy as np
from scipy.optimize import brentq

from src.config import BlackHoleParams, PrecisionType, TheoryType, get_numpy_dtype
from src.metrics import delta, g_tt

HorizonValue = Union[float, np.generic, mp.mpf]
HorizonPair = Tuple[HorizonValue, HorizonValue]


def _mp(value: object) -> mp.mpf:
    return value if isinstance(value, mp.mpf) else mp.mpf(str(value))


def _check_precision(precision: PrecisionType) -> None:
    if precision != "float128":
        get_numpy_dtype(precision)


def horizons_analytical(
    params: BlackHoleParams,
    theory: TheoryType = "kerr",
    precision: PrecisionType = "float64",
    stable: bool = True,
) -> Optional[HorizonPair]:
    """Calcula los horizontes de Kerr o Kerr-Newman."""
    params.validate()
    _check_precision(precision)
    if theory not in ("kerr", "kerr_newman"):
        raise ValueError("Solo Kerr y Kerr-Newman tienen raíces analíticas.")

    if precision == "float128":
        with mp.workdps(34):
            m, a, q = map(_mp, (params.M, params.a, params.Q))
            disc = (m - a) * (m + a) - q**2 if stable else m**2 - a**2 - q**2
            if disc < 0:
                return None
            root = mp.sqrt(disc)
            return m + root, (a**2 + q**2) / (m + root) if stable else m - root

    dtype = get_numpy_dtype(precision)
    m, a, q = dtype(params.M), dtype(params.a), dtype(params.Q)
    # Preserve the input parameter difference before rounding the discriminant.
    disc = dtype((params.M - params.a) * (params.M + params.a) - params.Q**2) if stable else m**2 - a**2 - q**2
    if disc < 0:
        return None
    root = np.sqrt(disc)
    r_plus = m + root
    r_minus = (a**2 + q**2) / r_plus if stable else m - root
    return r_plus, r_minus


def horizons_numerical(
    params: BlackHoleParams,
    theory: TheoryType = "4degb",
    precision: PrecisionType = "float64",
    method: str = "brent",
) -> Dict[str, Union[float, bool, int]]:
    """Encuentra los dos ceros de Delta con el método de Brent."""
    params.validate()
    _check_precision(precision)
    if theory not in ("kerr", "kerr_newman", "4degb"):
        raise ValueError(f"Teoría no soportada: {theory}")
    if method != "brent":
        raise ValueError("El único método implementado es 'brent'.")

    result = {"r_plus": float("nan"), "r_minus": float("nan"),
              "converged": False, "iterations": 0}
    seed_theory = "kerr_newman" if theory == "4degb" else theory
    if theory != "4degb" or params.alpha == 0:
        seeds = horizons_analytical(params, seed_theory, precision)
        if seeds is None:
            return result
        if seeds[0] == seeds[1]:
            return {"r_plus": float(seeds[0]), "r_minus": float(seeds[1]),
                    "converged": True, "iterations": 0}
        m = float(params.M)
        upper = max(4 * m, m + 2 * abs(params.a) + 2 * abs(params.Q))
        f = lambda r: float(delta(r, params, theory, precision))
        inner, info_inner = brentq(f, 0, m, xtol=max(m * 1e-13, 1e-14), full_output=True)
        outer, info_outer = brentq(f, m, upper, xtol=max(m * 1e-13, 1e-14), full_output=True)
        return {"r_plus": outer, "r_minus": inner,
                "converged": info_inner.converged and info_outer.converged,
                "iterations": info_inner.iterations + info_outer.iterations}

    scale = max(params.M, abs(params.a), abs(params.Q), math.sqrt(abs(params.alpha)))
    lower, upper = scale * 1e-9, scale * 16
    near_mass = [
        params.M + direction * scale * 10**exp
        for exp in np.linspace(-12, 0, 100)
        for direction in (-1, 1)
        if params.M + direction * scale * 10**exp > 0
    ]
    samples = np.unique(np.concatenate((
        np.geomspace(lower, upper, 3001),
        np.linspace(lower, upper, 3001),
        np.asarray([params.M] + near_mass),
    )))

    def f(radius: float) -> float:
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            return float(delta(radius, params, theory, precision))

    roots, previous, iterations = [], None, 0
    for radius in samples:
        try:
            value = f(float(radius))
        except (ValueError, FloatingPointError, ZeroDivisionError):
            previous = None
            continue
        if not math.isfinite(value):
            previous = None
            continue
        if value == 0:
            roots.append((float(radius), 0))
        elif previous is not None and previous[1] * value < 0:
            root, info = brentq(f, previous[0], float(radius),
                                xtol=max(scale * 1e-13, 1e-14), full_output=True)
            roots.append((root, info.iterations))
        previous = (float(radius), value)

    unique = []
    for root, count in sorted(roots):
        if not unique or abs(root - unique[-1][0]) > scale * 1e-9:
            unique.append((root, count))
            iterations += count
    if len(unique) < 2:
        return result
    return {"r_plus": unique[-1][0], "r_minus": unique[0][0],
            "converged": True, "iterations": iterations}


def ergosphere_radius(
    theta: Union[float, np.ndarray],
    params: BlackHoleParams,
    theory: TheoryType = "kerr",
    precision: PrecisionType = "float64",
) -> Union[float, np.generic, np.ndarray, mp.mpf]:
    """Calcula el radio de la ergosfera."""
    params.validate()
    _check_precision(precision)
    if theory not in ("kerr", "kerr_newman", "4degb"):
        raise ValueError(f"Teoría no soportada: {theory}")

    if theory != "4degb":
        if precision == "float128":
            angles = np.asarray(theta, dtype=object)
            output = np.empty(angles.shape, dtype=object)
            with mp.workdps(34):
                m, a, q = map(_mp, (params.M, params.a, params.Q))
                for index in np.ndindex(angles.shape):
                    angle = _mp(angles[index])
                    disc = m**2 - a**2 * mp.cos(angle)**2 - q**2
                    if disc < 0:
                        raise ValueError("No existe una ergosfera real.")
                    output[index] = m + mp.sqrt(disc)
            return output[()] if output.ndim == 0 else output
        dtype = get_numpy_dtype(precision)
        angle = np.asarray(theta, dtype=dtype)
        m, a, q = dtype(params.M), dtype(params.a), dtype(params.Q)
        disc = m**2 - a**2 * np.cos(angle)**2 - q**2
        if np.any(disc < 0):
            raise ValueError("No existe una ergosfera real.")
        return m + np.sqrt(disc)

    horizons = horizons_numerical(params, theory, precision)
    if not horizons["converged"]:
        raise ValueError("No se encontró un horizonte exterior para 4degb.")
    horizon = float(horizons["r_plus"])
    angles = np.asarray(theta, dtype=object if precision == "float128" else get_numpy_dtype(precision))
    output = np.empty(angles.shape, dtype=object if precision == "float128" else angles.dtype)
    for index in np.ndindex(angles.shape):
        angle = float(angles[index])
        f = lambda r: float(g_tt(r, angle, params, theory, precision))
        lo, flo = horizon, f(horizon)
        if abs(flo) <= 1e-12:
            output[index] = lo
            continue
        if flo < 0:
            raise ValueError("No se encontró una raíz exterior de g_tt.")
        hi = max(2 * lo, 2 * params.M)
        for _ in range(60):
            fhi = f(hi)
            if math.isfinite(fhi) and flo * fhi < 0:
                output[index] = brentq(f, lo, hi, xtol=max(params.M * 1e-13, 1e-14))
                break
            hi *= 2
        else:
            raise ValueError("No se pudo acotar la raíz exterior de g_tt.")
    return output[()] if output.ndim == 0 else output


def condition_number(r: float, params: BlackHoleParams, theory: TheoryType = "kerr") -> float:
    """Calcula K = |r Delta'(r) / Delta(r)|."""
    params.validate()
    value = float(delta(r, params, theory))
    scale = max(params.M**2, r**2, params.a**2, params.Q**2, np.finfo(float).tiny)
    if abs(value) <= 8 * np.finfo(float).eps * scale:
        return float("inf")
    if theory != "4degb" or params.alpha == 0:
        derivative = 2 * (r - params.M)
    else:
        step = np.finfo(float).eps ** (1 / 3) * max(abs(r), params.M)
        if r <= step:
            derivative = (float(delta(r + step, params, theory)) - value) / step
        else:
            derivative = (float(delta(r + step, params, theory))
                          - float(delta(r - step, params, theory))) / (2 * step)
    return abs(r * derivative / value)


def precision_audit(params: BlackHoleParams, theory: TheoryType = "kerr") -> Dict[str, object]:
    """Compara r_plus de float32/64 con una referencia mpmath de 34 dígitos."""
    roots128 = horizons_analytical(params, theory, "float128")
    if roots128 is None:
        raise ValueError("No hay horizontes reales para auditar.")
    reference = roots128[0]
    audit = {"reference_r_plus": reference}
    for precision, bits in (("float32", 24), ("float64", 53)):
        audit[precision] = {}
        for stable in (True, False):
            roots = horizons_analytical(params, theory, precision, stable)
            if roots is None:
                raise ValueError(f"No hay horizontes reales en {precision}.")
            value = float(roots[0])
            with mp.workdps(34):
                error = abs(_mp(value) - reference)
                relative = error / abs(reference) if reference else mp.inf
                lost = 0.0 if relative == 0 else min(bits, max(0.0, bits + math.log2(float(relative))))
            audit[precision]["stable" if stable else "unstable"] = {
                "value": value, "absolute_error": float(error),
                "relative_error": float(relative), "bits_lost": lost,
            }
    return audit
