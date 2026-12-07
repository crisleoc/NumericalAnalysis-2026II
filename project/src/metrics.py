from typing import Callable, Union

import mpmath as mp
import numpy as np

from src.config import (
    BlackHoleParams,
    PrecisionType,
    TheoryType,
    get_numpy_dtype,
)

MetricResult = Union[float, np.generic, np.ndarray, mp.mpf]
_SUPPORTED_THEORIES = ("kerr", "kerr_newman", "4degb")


def _validate_options(theory: TheoryType, precision: PrecisionType) -> None:
    if theory not in _SUPPORTED_THEORIES:
        raise ValueError(f"Teoría no soportada: {theory}")
    if precision != "float128":
        get_numpy_dtype(precision)


def _to_mpf(value: object) -> mp.mpf:
    if isinstance(value, mp.mpf):
        return value
    return mp.mpf(str(value))


def _mp_map(
    function: Callable[..., mp.mpf], *values: Union[float, np.ndarray]
) -> MetricResult:
    arrays = np.broadcast_arrays(
        *(np.asarray(value, dtype=object) for value in values)
    )
    result = np.empty(arrays[0].shape, dtype=object)
    with mp.workdps(34):
        for index in np.ndindex(result.shape):
            result[index] = function(
                *(_to_mpf(array[index]) for array in arrays)
            )
    if result.ndim == 0:
        return result[()]
    return result


def _delta_mp_value(r: mp.mpf, params: BlackHoleParams, theory: TheoryType,
                    stable: bool) -> mp.mpf:
    m = _to_mpf(params.M)
    a = _to_mpf(params.a)
    q = _to_mpf(params.Q)
    alpha = _to_mpf(params.alpha)

    if theory == "4degb" and alpha != 0:
        if r == 0:
            raise ValueError("r debe ser distinto de cero para la teoría 4degb.")
        radicand = 1 + 8 * alpha * m / r**3 - 4 * alpha * q**2 / r**4
        root = mp.sqrt(radicand)
        if stable:
            return r**2 + a**2 - 2 * (2 * m * r - q**2) / (1 + root)
        return r**2 + a**2 + r**4 / (2 * alpha) * (1 - root)

    if stable:
        value = (r - m) ** 2 - (m - a) * (m + a)
    else:
        value = r**2 - 2 * m * r + a**2
    if theory == "kerr_newman" or theory == "4degb":
        value += q**2
    return value


def sigma(
    r: Union[float, np.ndarray],
    theta: Union[float, np.ndarray],
    params: BlackHoleParams,
    precision: PrecisionType = "float64",
) -> MetricResult:
    """Calcula Sigma = r^2 + a^2 cos(theta)^2."""
    _validate_options("kerr", precision)
    if precision == "float128":
        a = str(params.a)
        return _mp_map(
            lambda radius, angle: radius**2
            + _to_mpf(a) ** 2 * mp.cos(angle) ** 2,
            r,
            theta,
        )

    dtype = get_numpy_dtype(precision)
    radius = np.asarray(r, dtype=dtype)
    angle = np.asarray(theta, dtype=dtype)
    spin = dtype(params.a)
    return radius**2 + spin**2 * np.cos(angle) ** 2


def delta(
    r: Union[float, np.ndarray],
    params: BlackHoleParams,
    theory: TheoryType = "kerr",
    precision: PrecisionType = "float64",
    stable: bool = True,
) -> MetricResult:
    """Calcula Delta para Kerr, Kerr-Newman o 4DEGB."""
    _validate_options(theory, precision)
    if precision == "float128":
        return _mp_map(
            lambda radius: _delta_mp_value(radius, params, theory, stable),
            r,
        )

    dtype = get_numpy_dtype(precision)
    radius = np.asarray(r, dtype=dtype)
    m = dtype(params.M)
    a = dtype(params.a)
    q = dtype(params.Q)
    alpha = dtype(params.alpha)

    if theory == "4degb" and alpha != 0:
        if np.any(radius == 0):
            raise ValueError("r debe ser distinto de cero para la teoría 4degb.")
        radicand = 1 + 8 * alpha * m / radius**3 - 4 * alpha * q**2 / radius**4
        root = np.sqrt(radicand)
        if stable:
            return radius**2 + a**2 - 2 * (
                2 * m * radius - q**2
            ) / (1 + root)
        return radius**2 + a**2 + radius**4 / (2 * alpha) * (1 - root)

    if stable:
        value = (radius - m) ** 2 - (m - a) * (m + a)
    else:
        value = radius**2 - 2 * m * radius + a**2
    if theory == "kerr_newman" or theory == "4degb":
        value = value + q**2
    return value


def g_tt(
    r: Union[float, np.ndarray],
    theta: Union[float, np.ndarray],
    params: BlackHoleParams,
    theory: TheoryType = "kerr",
    precision: PrecisionType = "float64",
    stable: bool = True,
) -> MetricResult:
    """Calcula g_tt = -(Delta - a^2 sin(theta)^2) / Sigma."""
    _validate_options(theory, precision)
    if precision == "float128":
        a = str(params.a)
        return _mp_map(
            lambda radius, angle: -(
                _delta_mp_value(radius, params, theory, stable)
                - _to_mpf(a) ** 2 * mp.sin(angle) ** 2
            )
            / (radius**2 + _to_mpf(a) ** 2 * mp.cos(angle) ** 2),
            r,
            theta,
        )

    dtype = get_numpy_dtype(precision)
    radius = np.asarray(r, dtype=dtype)
    angle = np.asarray(theta, dtype=dtype)
    spin = dtype(params.a)
    return -(
        delta(radius, params, theory, precision, stable)
        - spin**2 * np.sin(angle) ** 2
    ) / sigma(radius, angle, params, precision)