from dataclasses import dataclass
from typing import Literal

import mpmath as mp
import numpy as np

TheoryType = Literal["kerr", "kerr_newman", "4degb"]
PrecisionType = Literal["float32", "float64", "float128"]


@dataclass(frozen=True)
class BlackHoleParams:
    """Parámetros físicos del agujero negro en unidades geométricas (G = c = 1)."""

    M: float = 1.0
    a: float = 0.5
    Q: float = 0.0
    alpha: float = 0.0

    def validate(self) -> None:
        if self.M <= 0:
            raise ValueError("La masa M debe ser estrictamente positiva.")
        if self.a < 0:
            raise ValueError("El parámetro de rotación a debe ser >= 0.")


@dataclass(frozen=True)
class GeodesicConstants:
    """Constantes de movimiento para una trayectoria geodésica."""

    E: float
    L: float
    Q_carter: float
    mu: float = 0.0


def get_numpy_dtype(precision: PrecisionType):
    """Devuelve el tipo NumPy para float32 o float64."""
    if precision == "float32":
        return np.float32
    if precision == "float64":
        return np.float64
    raise ValueError(
        f"Precisión NumPy no soportada directamente: {precision}. "
        "Usa mpmath para float128."
    )


def configure_mpmath_quad() -> None:
    """Configura mpmath a 34 dígitos decimales (equivalente a IEEE 754 binary128)."""
    mp.mp.dps = 34