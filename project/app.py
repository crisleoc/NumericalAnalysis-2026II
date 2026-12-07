from typing import Dict, Optional, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import streamlit as st
from matplotlib.patches import Patch
from scipy.optimize import root

from src.config import BlackHoleParams, GeodesicConstants
from src.geodesics import compute_invariants_drift, integrate_rk4, integrate_symplectic
from src.horizons import ergosphere_radius, horizons_analytical, horizons_numerical, precision_audit
from src.metrics import delta
from src.shadow import compute_isco, shadow_contour

THEORIES = ("kerr", "kerr_newman", "4degb")


@st.cache_data(show_spinner=False)
def _cached_horizons(
    params: BlackHoleParams, theory: str, precision: str, stable: bool
) -> Optional[Tuple[float, float]]:
    if theory == "4degb":
        result = horizons_numerical(params, theory, precision)
        if not result["converged"]:
            return None
        return float(result["r_plus"]), float(result["r_minus"])
    roots = horizons_analytical(params, theory, precision, stable)
    if roots is None:
        return None
    return float(roots[0]), float(roots[1])


@st.cache_data(show_spinner=False)
def _cached_shadow(
    params: BlackHoleParams, theta_0: float, theory: str, n_points: int
) -> Tuple[np.ndarray, np.ndarray]:
    return shadow_contour(params, theta_0, theory, n_points)


@st.cache_data(show_spinner=False)
def _cached_isco(params: BlackHoleParams, theory: str) -> float:
    return compute_isco(params, theory)


@st.cache_data(show_spinner=False)
def _cached_ergosphere(
    params: BlackHoleParams, theory: str, precision: str, sample_count: int
) -> np.ndarray:
    angles = np.linspace(0, 2 * np.pi, sample_count)
    polar_angles = np.arccos(np.cos(angles))
    return np.asarray(ergosphere_radius(polar_angles, params, theory, precision), dtype=float)


def _demo_initial_state(
    params: BlackHoleParams, theory: str, precision: str, stable: bool
) -> Tuple[np.ndarray, GeodesicConstants]:
    # Try a bound massive orbit first, then fall back to an outward null ray.
    for energy, angular_momentum, particle_mass, radius_factor in (
        (0.98, 3.5 * params.M, 1.0, 10.0),
        (0.99, 2.0 * params.M, 1.0, 10.0),
        (0.1, 0.0, 0.0, 8.0),
    ):
        constants = GeodesicConstants(energy, angular_momentum, 0.0, particle_mass)
        radius = radius_factor * params.M
        radial_delta = float(delta(radius, params, theory, precision, stable))
        p = energy * (radius**2 + params.a**2) - params.a * angular_momentum
        radial_potential = p**2 - radial_delta * (
            particle_mass**2 * radius**2 + (angular_momentum - params.a * energy) ** 2
        )
        if radial_potential > 0:
            return (
                np.array([radius, np.pi / 2, 0.0, np.sqrt(radial_potential), 0.0]),
                constants,
            )
    raise ValueError("No se pudo construir una geodésica de prueba para estos parámetros.")


@st.cache_data(show_spinner=False)
def _cached_geodesic_pair(
    params: BlackHoleParams, theory: str, precision: str, stable: bool
) -> Tuple[Dict[str, np.ndarray], Dict[str, np.ndarray], GeodesicConstants]:
    state, constants = _demo_initial_state(params, theory, precision, stable)
    step = 0.0002 / max(params.M, 0.5)
    settings = {"theory": theory, "d_lam": step, "n_steps": 600}
    rk4 = integrate_rk4(state, constants, params, **settings)
    symplectic = integrate_symplectic(state, constants, params, **settings)
    return rk4, symplectic, constants


@st.cache_data(show_spinner=False)
def _cached_3d_orbit(
    params: BlackHoleParams, theory: str, precision: str, stable: bool
) -> Tuple[Dict[str, np.ndarray], GeodesicConstants]:
    horizons = _cached_horizons(params, theory, precision, stable)
    if horizons is None:
        raise ValueError("No hay horizontes reales para esta combinación de parámetros.")

    radius = max(6 * params.M, horizons[0] + 4 * params.M)
    carter = 0.1 * params.M**2
    particle_mass = 1.0
    step = 1e-5 * params.M

    def circular_conditions(values: np.ndarray) -> np.ndarray:
        energy, angular_momentum = values
        metric_delta = float(delta(radius, params, theory, precision, stable))
        delta_prime = (
            float(delta(radius + step, params, theory, precision, stable))
            - float(delta(radius - step, params, theory, precision, stable))
        ) / (2 * step)
        p = energy * (radius**2 + params.a**2) - params.a * angular_momentum
        radial_term = (
            particle_mass**2 * radius**2
            + (angular_momentum - params.a * energy) ** 2
            + carter
        )
        return np.array(
            [
                (p**2 - metric_delta * radial_term) / params.M**4,
                (
                    4 * energy * radius * p
                    - delta_prime * radial_term
                    - 2 * metric_delta * particle_mass**2 * radius
                )
                / params.M**3,
            ]
        )

    solution = root(circular_conditions, [0.93, 3.0 * params.M])
    if not solution.success or np.linalg.norm(circular_conditions(solution.x)) > 1e-6:
        raise ValueError("No se pudo construir una órbita circular de prueba.")

    constants = GeodesicConstants(
        float(solution.x[0]),
        float(solution.x[1]),
        carter,
        particle_mass,
    )
    state = np.array([radius, np.pi / 2, 0.0, 0.0, np.sqrt(carter)])
    trajectory = integrate_symplectic(
        state,
        constants,
        params,
        theory=theory,
        d_lam=0.002 / params.M,
        n_steps=1500,
    )
    return trajectory, constants


def _oblate_surface(
    radius: np.ndarray, polar_angles: np.ndarray, azimuths: np.ndarray, spin: float
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    theta, phi = np.meshgrid(polar_angles, azimuths, indexing="ij")
    radial = np.broadcast_to(np.asarray(radius)[:, None], theta.shape)
    cylindrical_radius = np.sqrt(radial**2 + spin**2) * np.sin(theta)
    return (
        cylindrical_radius * np.cos(phi),
        cylindrical_radius * np.sin(phi),
        radial * np.cos(theta),
    )


def _format_radius(value: Optional[float]) -> str:
    return "No disponible" if value is None or not np.isfinite(value) else f"{value:.6g}"


st.set_page_config(page_title="Black Hole Simulation MVP", layout="wide")
st.title("Simulación de agujeros negros rotatorios")
st.caption("Horizontes, sombra, geodésicas y precisión numérica en unidades geométricas (G = c = 1).")

with st.sidebar:
    st.header("Parámetros físicos")
    theory = st.selectbox(
        "Teoría", THEORIES, format_func=lambda value: value.replace("_", " ").upper()
    )
    mass = st.slider("Masa M", 0.5, 2.0, 1.0, 0.05)
    spin = st.slider("Espín a", 0.0, float(mass), min(0.5, float(mass)), 0.01)
    charge = st.slider("Carga Q", 0.0, float(mass), 0.0, 0.01)
    alpha = st.slider("Acoplamiento alpha", 0.0, float(mass**2), 0.0, 0.01)
    inclination_deg = st.slider("Inclinación theta_0 (grados)", 1, 179, 60)
    precision = st.selectbox("Precisión", ("float32", "float64"), index=1)
    stable = st.toggle("Formulación algebraica estable", value=True)
    st.caption("Q y alpha solo afectan a las teorías que los incluyen.")

params = BlackHoleParams(M=mass, a=spin, Q=charge, alpha=alpha)
theta_0 = np.deg2rad(inclination_deg)

geometry_tab, shadow_tab, audit_tab, simulation_3d_tab = st.tabs(
    [
        "Geometría espaciotemporal",
        "Sombra y geodésicas",
        "Auditoría IEEE 754",
        "Simulación 3D",
    ]
)

with geometry_tab:
    st.subheader(f"Geometría: {theory}")
    horizons = _cached_horizons(params, theory, precision, stable)
    if horizons is None:
        st.warning("No hay dos horizontes reales para esta combinación de parámetros.")
    else:
        r_plus, r_minus = horizons
        angles = np.linspace(0, 2 * np.pi, 181)
        try:
            ergosphere = _cached_ergosphere(params, theory, precision, len(angles))
        except ValueError as error:
            ergosphere = None
            st.error(str(error))
        try:
            r_isco = _cached_isco(params, theory)
        except ValueError as error:
            r_isco = None
            st.error(str(error))

        figure, axis = plt.subplots(subplot_kw={"projection": "polar"}, figsize=(7, 6))
        if ergosphere is not None:
            axis.plot(angles, ergosphere, color="darkorange", label="Ergosfera")
        axis.plot(angles, np.full_like(angles, r_plus), color="navy", label="Horizonte exterior")
        if np.isfinite(r_minus):
            axis.plot(angles, np.full_like(angles, r_minus), "--", color="steelblue", label="Horizonte interior")
        if r_isco is not None:
            axis.plot(angles, np.full_like(angles, r_isco), ":", color="seagreen", label="ISCO (escala radial)")
        axis.set_title("Sección meridional en coordenadas polares")
        axis.legend(loc="upper right", bbox_to_anchor=(1.35, 1.1))
        st.pyplot(figure, clear_figure=True)
        plt.close(figure)

        erg_equator = (
            float(ergosphere_radius(np.pi / 2, params, theory, precision))
            if ergosphere is not None
            else None
        )
        columns = st.columns(4)
        columns[0].metric("Horizonte exterior r+", _format_radius(r_plus))
        columns[1].metric("Horizonte interior r-", _format_radius(r_minus))
        columns[2].metric("Ergosfera ecuatorial", _format_radius(erg_equator))
        columns[3].metric("ISCO", _format_radius(r_isco))

with shadow_tab:
    st.subheader("Contorno de sombra")
    left, right = st.columns((1.2, 1))
    with left:
        try:
            x_selected, y_selected = _cached_shadow(params, theta_0, theory, 160)
            kerr_reference = BlackHoleParams(M=mass, a=spin)
            x_kerr, y_kerr = _cached_shadow(kerr_reference, theta_0, "kerr", 160)
            figure, axis = plt.subplots(figsize=(7, 5))
            axis.plot(x_selected, y_selected, label=theory, color="darkorange")
            axis.plot(x_kerr, y_kerr, "--", label="Kerr clásico", color="navy")
            axis.set_aspect("equal", adjustable="datalim")
            axis.set_xlabel("X")
            axis.set_ylabel("Y")
            axis.grid(alpha=0.25)
            axis.legend()
            st.pyplot(figure, clear_figure=True)
            plt.close(figure)
        except ValueError as error:
            st.error(f"No se pudo calcular la sombra: {error}")

    with right:
        st.subheader("Geodésica de prueba")
        try:
            rk4, symplectic, constants = _cached_geodesic_pair(
                params, theory, precision, stable
            )
            figure, axis = plt.subplots(figsize=(6, 5))
            for trajectory, label in ((rk4, "RK4"), (symplectic, "Störmer-Verlet")):
                axis.plot(
                    trajectory["r"] * np.cos(trajectory["phi"]),
                    trajectory["r"] * np.sin(trajectory["phi"]),
                    label=label,
                )
            axis.set_aspect("equal", adjustable="datalim")
            axis.set_xlabel("x = r cos(phi)")
            axis.set_ylabel("y = r sin(phi)")
            axis.grid(alpha=0.25)
            axis.legend()
            st.pyplot(figure, clear_figure=True)
            plt.close(figure)
            st.caption(
                f"Constantes de prueba: E={constants.E:g}, L={constants.L:g}, "
                f"mu={constants.mu:g}."
            )
        except ValueError as error:
            st.error(f"No se pudo integrar la geodésica: {error}")

with audit_tab:
    st.subheader("Cancelación cerca del límite extremal")
    audit_params = BlackHoleParams(M=mass, a=mass * (1 - 1e-7))
    audit = precision_audit(audit_params, "kerr")
    columns = st.columns(3)
    columns[0].metric("Referencia float128, r+", f"{float(audit['reference_r_plus']):.12g}")
    selected_result = audit[precision]["stable" if stable else "unstable"]
    columns[1].metric("Error relativo seleccionado", f"{selected_result['relative_error']:.3e}")
    columns[2].metric("Bits perdidos", f"{selected_result['bits_lost']:.3f}")

    rows = []
    for dtype in ("float32", "float64"):
        for mode in ("stable", "unstable"):
            record = audit[dtype][mode]
            rows.append({
                "Precisión": dtype,
                "Formulación": mode,
                "r+": record["value"],
                "Error absoluto": record["absolute_error"],
                "Error relativo": record["relative_error"],
                "Bits perdidos": record["bits_lost"],
            })
    st.dataframe(pd.DataFrame(rows), hide_index=True)

    figure, axis = plt.subplots(figsize=(7, 3.5))
    labels = [f"{row['Precisión']} {row['Formulación']}" for row in rows]
    errors = [max(row["Error relativo"], np.finfo(float).tiny) for row in rows]
    axis.bar(labels, errors, color=["#d95f02", "#7570b3", "#1b9e77", "#666666"])
    axis.set_yscale("log")
    axis.set_ylabel("Error relativo de r+")
    axis.tick_params(axis="x", rotation=20)
    axis.grid(axis="y", alpha=0.25)
    st.pyplot(figure, clear_figure=True)
    plt.close(figure)

    st.subheader("Deriva de energía: RK4 frente a Störmer-Verlet")
    try:
        rk4, symplectic, constants = _cached_geodesic_pair(
            params, theory, precision, stable
        )
        rk4_drift = compute_invariants_drift(rk4, constants)["delta_E"]
        symplectic_drift = compute_invariants_drift(symplectic, constants)["delta_E"]
        figure, axis = plt.subplots(figsize=(8, 3.5))
        axis.plot(rk4["lam"], rk4_drift, label="RK4")
        axis.plot(symplectic["lam"], symplectic_drift, label="Störmer-Verlet")
        axis.set_xlabel("Parametro regularizado lambda")
        axis.set_ylabel("Deriva relativa delta E")
        axis.grid(alpha=0.25)
        axis.legend()
        st.pyplot(figure, clear_figure=True)
        plt.close(figure)
    except ValueError as error:
        st.error(f"No se pudo calcular la deriva: {error}")

with simulation_3d_tab:
    st.subheader("Superficies y geodésica en 3D")
    view_left, view_right = st.columns(2)
    with view_left:
        elevation = st.slider("Elevación de cámara", 5, 85, 25)
    with view_right:
        azimuth = st.slider("Azimut de cámara", 0, 360, 45)

    horizons = _cached_horizons(params, theory, precision, stable)
    if horizons is None:
        st.warning("No hay dos horizontes reales para mostrar en 3D.")
    else:
        try:
            trajectory, constants = _cached_3d_orbit(
                params, theory, precision, stable
            )
            polar_angles = np.linspace(0, np.pi, 48)
            azimuths = np.linspace(0, 2 * np.pi, 72)
            ergo_radii = np.asarray(
                ergosphere_radius(polar_angles, params, theory, precision),
                dtype=float,
            )
            figure = plt.figure(figsize=(10, 8))
            axis = figure.add_subplot(111, projection="3d")

            for horizon_radius, is_outer in (
                (horizons[0], True),
                (horizons[1], False),
            ):
                if horizon_radius > 0:
                    surface = _oblate_surface(
                        np.full_like(polar_angles, horizon_radius),
                        polar_angles,
                        azimuths,
                        params.a,
                    )
                    if is_outer:
                        axis.plot_surface(
                            *surface,
                            color="#168BFF",
                            alpha=0.28,
                            linewidth=0,
                            shade=False,
                        )
                        axis.plot_wireframe(
                            *surface,
                            color="#75D7FF",
                            linewidth=0.7,
                            alpha=0.95,
                            rstride=4,
                            cstride=8,
                        )
                    else:
                        axis.plot_wireframe(
                            *surface,
                            color="#FF2D95",
                            linewidth=1.5,
                            alpha=1.0,
                            rstride=3,
                            cstride=6,
                        )

            ergo_surface = _oblate_surface(
                ergo_radii, polar_angles, azimuths, params.a
            )
            axis.plot_surface(
                *ergo_surface,
                color="darkorange",
                alpha=0.18,
                linewidth=0,
            )

            radial = trajectory["r"]
            theta = trajectory["theta"]
            phi = trajectory["phi"]
            cylindrical_radius = np.sqrt(radial**2 + params.a**2) * np.sin(theta)
            orbit_x = cylindrical_radius * np.cos(phi)
            orbit_y = cylindrical_radius * np.sin(phi)
            orbit_z = radial * np.cos(theta)
            axis.plot(orbit_x, orbit_y, orbit_z, color="crimson", linewidth=2)
            equatorial_angles = np.linspace(0, 2 * np.pi, 240)
            for horizon_radius, color, style in (
                (horizons[0], "#75D7FF", "-"),
                (horizons[1], "#FF2D95", "--"),
            ):
                if horizon_radius > 0:
                    ring_radius = np.sqrt(horizon_radius**2 + params.a**2)
                    axis.plot(
                        ring_radius * np.cos(equatorial_angles),
                        ring_radius * np.sin(equatorial_angles),
                        np.zeros_like(equatorial_angles),
                        color=color,
                        linestyle=style,
                        linewidth=2,
                    )

            axis.legend(
                handles=[
                    Patch(
                        facecolor="#168BFF",
                        alpha=0.4,
                        edgecolor="#75D7FF",
                        label="Horizonte exterior",
                    ),
                    Patch(
                        facecolor="none",
                        edgecolor="#FF2D95",
                        label="Horizonte interior",
                    ),
                    Patch(facecolor="darkorange", alpha=0.5, label="Ergosfera"),
                    Patch(facecolor="crimson", label="Geodésica"),
                ],
                loc="upper left",
            )
            extent = max(
                float(np.max(np.abs(np.concatenate((orbit_x, orbit_y, orbit_z))))),
                2.2 * params.M,
            )
            axis.set_xlim(-extent, extent)
            axis.set_ylim(-extent, extent)
            axis.set_zlim(-extent, extent)
            axis.set_box_aspect((1, 1, 1))
            axis.view_init(elev=elevation, azim=azimuth)
            axis.set_xlabel("x")
            axis.set_ylabel("y")
            axis.set_zlabel("z")
            axis.set_title(f"{theory.replace('_', ' ').upper()} — trayectoria 3D")

            inset = figure.add_axes([0.69, 0.67, 0.25, 0.25])
            section = np.linspace(0, np.pi, 160)
            for horizon_radius, color, style, label in (
                (horizons[0], "#168BFF", "-", "Exterior r+"),
                (horizons[1], "#FF2D95", "--", "Interior r-"),
            ):
                if horizon_radius > np.finfo(float).eps:
                    section_x = (
                        np.sqrt(horizon_radius**2 + params.a**2) * np.sin(section)
                    )
                    section_z = horizon_radius * np.cos(section)
                    inset.plot(
                        np.concatenate((section_x, -section_x[::-1])),
                        np.concatenate((section_z, section_z[::-1])),
                        color=color,
                        linestyle=style,
                        linewidth=2,
                        label=label,
                    )
                else:
                    inset.scatter([0], [0], color=color, label=label)
            inset.set_aspect("equal", adjustable="box")
            inset.set_title("Detalle de horizontes", fontsize=9)
            inset.set_xlabel("x", fontsize=8)
            inset.set_ylabel("z", fontsize=8)
            inset.tick_params(labelsize=7)
            inset.grid(alpha=0.25)
            inset.legend(fontsize=7, loc="upper right")
            st.pyplot(figure, clear_figure=True)
            plt.close(figure)
            st.caption(
                "La trayectoria usa una órbita ligada inclinada integrada con "
                "Störmer-Verlet. La conversión a coordenadas pseudo-cartesianas "
                "oblatadas es una visualización, no una incrustación de la geometría "
                "espacial curva."
            )
            st.caption(
                f"Órbita de prueba: E={constants.E:.5g}, L={constants.L:.5g}, "
                f"Q_Carter={constants.Q_carter:.5g}."
            )
        except ValueError as error:
            st.error(f"No se pudo construir la simulación 3D: {error}")
