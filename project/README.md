# Simulación Cómputo-Visual de Horizontes y Análisis Numérico (MVP)

## Convenciones Generales
- **Unidades**: Geométricas ($G = c = 1$). Por defecto $M = 1.0$.
- **Coordenadas**: Boyer-Lindquist $(t, r, \theta, \phi)$.
- **Teorías soportadas (`theory`)**: `"kerr"`, `"kerr_newman"`, `"4degb"`.
- **Precisiones soportadas (`precision`)**: `"float32"`, `"float64"`, `"float128"` (vía `mpmath` con 34 dígitos).
- **Regla de diseño**: Cada módulo contiene funciones puras, tipadas y autocontenidas (< 250 líneas), acompañadas de pruebas unitarias en `tests/`.

---

## Contrato de Interfaces por Módulo

### Etapa 1 — `src/metrics.py`
Implementa $\Sigma(r, \theta)$, $\Delta(r)$ y $g_{tt}(r, \theta)$ con soporte de precisión configurable y reformulación algebraica estable $(M-a)(M+a)$ para evitar cancelación catastrófica.

- `sigma(r, theta, params: BlackHoleParams, precision: PrecisionType = "float64") -> float | np.ndarray`
- `delta(r, params: BlackHoleParams, theory: TheoryType = "kerr", precision: PrecisionType = "float64", stable: bool = True) -> float | np.ndarray`
- `g_tt(r, theta, params: BlackHoleParams, theory: TheoryType = "kerr", precision: PrecisionType = "float64", stable: bool = True) -> float | np.ndarray`

### Etapa 2 — `src/horizons.py`
Calcula horizonte de eventos ($r_+$), horizonte de Cauchy ($r_-$), ergosfera ($r_{\text{erg}}(\theta)$) y audita el error numérico y el número de condición $K$.

- `horizons_analytical(params: BlackHoleParams, theory: TheoryType = "kerr", precision: PrecisionType = "float64", stable: bool = True) -> tuple[float, float] | None`
  *(Devuelve `(r_plus, r_minus)` o `None` si el discriminante es negativo; solo válido para `"kerr"` y `"kerr_newman"`.)*
- `horizons_numerical(params: BlackHoleParams, theory: TheoryType = "4degb", precision: PrecisionType = "float64", method: str = "brent") -> dict`
  *(Devuelve `{"r_plus": float, "r_minus": float, "converged": bool, "iterations": int}`.)*
- `ergosphere_radius(theta, params: BlackHoleParams, theory: TheoryType = "kerr", precision: PrecisionType = "float64") -> float | np.ndarray`
- `condition_number(r: float, params: BlackHoleParams, theory: TheoryType = "kerr") -> float`
- `precision_audit(params: BlackHoleParams, theory: TheoryType = "kerr") -> dict`
  *(Compara `float32` y `float64` frente a la referencia `float128` y devuelve errores absolutos/relativos y bits perdidos.)*

### Etapa 3 — `src/geodesics.py`
Integra las ecuaciones geodésicas de primer orden en Boyer-Lindquist y mide la deriva de las constantes de movimiento.

- `integrate_rk4(state0: np.ndarray, constants: GeodesicConstants, params: BlackHoleParams, theory: TheoryType = "kerr", d_lam: float = 0.05, n_steps: int = 1000) -> dict`
- `integrate_symplectic(state0: np.ndarray, constants: GeodesicConstants, params: BlackHoleParams, theory: TheoryType = "kerr", d_lam: float = 0.05, n_steps: int = 1000) -> dict`
  *(Ambos devuelven `{"lam": np.ndarray, "r": np.ndarray, "theta": np.ndarray, "phi": np.ndarray, "E_hist": np.ndarray, "Q_hist": np.ndarray}`.)*
  `state0` sigue el orden `[r, theta, phi, p_r, p_theta]`; `lam` es el parámetro de Mino regularizado. La trayectoria también incluye `H_hist` como diagnóstico de conservación del Hamiltoniano.
- `compute_invariants_drift(trajectory: dict, constants: GeodesicConstants) -> dict`
  *(Devuelve `{"delta_E": np.ndarray, "delta_Q": np.ndarray}` con la variación relativa respecto al valor inicial; si el valor inicial es cero, devuelve la variación absoluta.)*

### Etapa 4 — `src/shadow.py`
Calcula el contorno de la sombra celeste $(X, Y)$ y el radio de la órbita circular estable más interna ($r_{\text{ISCO}}$).

- `shadow_contour(params: BlackHoleParams, theta_0: float, theory: TheoryType = "kerr", n_points: int = 200) -> tuple[np.ndarray, np.ndarray]`
  *(Devuelve `(X, Y)` en el plano celeste del observador.)*
- `compute_isco(params: BlackHoleParams, theory: TheoryType = "kerr", prograde: bool = True) -> float`
  *(Usa la fórmula exacta de Kerr y resuelve numéricamente las condiciones de estabilidad marginal para Kerr-Newman y 4DEGB.)*

### Etapa 5 — `app.py`
Aplicación interactiva en Streamlit que conecta los módulos anteriores con controles para $(M, a, Q, \alpha, \theta_0)$ y selector de precisión.

## Instalación y ejecución

En Windows PowerShell, desde la raíz del proyecto:

```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m pytest
python -m streamlit run app.py
```

La aplicación tiene cuatro pestañas:

- **Geometría espaciotemporal**: sección polar de los horizontes, la ergosfera y la escala radial del ISCO. Usa `src/metrics.py`, `src/horizons.py` y `src/shadow.py`.
- **Sombra y geodésicas**: compara la sombra de la teoría seleccionada con Kerr y grafica una trayectoria de prueba integrada por RK4 y Störmer-Verlet. Usa `src/shadow.py` y `src/geodesics.py`.
- **Auditoría IEEE 754**: compara errores de `float32`/`float64` (formulación estable e ingenua) frente a `float128`, y muestra la deriva de energía de ambos integradores. Usa `src/horizons.py` y `src/geodesics.py`.
- **Simulación 3D**: representa los horizontes, la ergosfera y una geodésica ligada inclinada en coordenadas pseudo-cartesianas oblatadas; permite cambiar la perspectiva de la cámara. Usa `src/horizons.py` y `src/geodesics.py`.

Los controles están en la barra lateral. La precisión seleccionable en el panel es `float32` o `float64`; la auditoría muestra además la referencia de 34 dígitos de `mpmath`.

## Deploy en Streamlit Community Cloud

La aplicación se despliega desde GitHub y se actualiza automáticamente con cada push a la rama configurada.

1. Publica el repositorio en GitHub.
2. Entra a [share.streamlit.io](https://share.streamlit.io/) y conecta tu cuenta de GitHub.
3. Selecciona **Create app** y configura:
   - **Repository:** `crisleoc/NumericalAnalysis-2026II`
   - **Branch:** `main`
   - **Main file path:** `project/app.py`
   - **Python version:** `3.11`
4. Selecciona **Deploy**.

Las dependencias se instalan desde `project/requirements.txt`, ubicado junto a `app.py`. El workflow de GitHub Actions ejecuta las pruebas del proyecto con Python 3.11 al cambiar archivos de `project/`.