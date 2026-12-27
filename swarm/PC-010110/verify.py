#!/usr/bin/env python3
"""Independent checks of the new calculations and saved tables in PC-010110.

Run after regenerating the data, or use the supplied JSON files. This script
does not import the production solvers. Run with the thread settings in §6.
"""

import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent


def load(name):
    data = json.loads((HERE / name).read_text())

    def check_finite(value):
        if isinstance(value, dict):
            for element in value.values():
                check_finite(element)
        elif isinstance(value, list):
            for element in value:
                check_finite(element)
        elif isinstance(value, float) and not math.isfinite(value):
            raise ValueError(f"{name} contains a non-finite value")

    check_finite(data)
    return data


def close(actual, target, tol, description):
    error = float(np.max(np.abs(np.asarray(actual) - np.asarray(target))))
    if not error <= tol:
        raise ValueError(f"{description}: error {error:.4g} exceeds {tol:.4g}")
    return error


def normal_jacobian(X, tau):
    """Use conserved E=N(X) and differentiate the flow, without label differences."""

    def lapse_derivatives(x):
        half_gauss = 0.5 * np.exp(-(x**2) / 2)
        return 1 - half_gauss, x * half_gauss, (1 - x**2) * half_gauss

    E, Ex, _ = lapse_derivatives(X)

    def rhs(s, y):
        x, u, J, V, _ = y  # u=dx/dtau, J=dx/dX, V=du/dX, last coordinate=dt/dX
        n, nx, nxx = lapse_derivatives(x)
        du = -(E**2) * nx / n**3
        dV = -2 * E * Ex * nx / n**3 - E**2 * (nxx / n**3 - 3 * nx**2 / n**4) * J
        return u, du, V, dV, Ex / n**2 - 2 * E * nx * J / n**3

    sol = solve_ivp(rhs, (0, tau), [X, 0.0, 1.0, 0.0, 0.0], rtol=1e-12, atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    x, u, J, _, tX = sol.y[:, -1]
    n = lapse_derivatives(x)[0]
    return np.array([u**2 - E**2 / n**2, u * J - E * tX, J**2 - n**2 * tX**2])


def check_slicing(slicing):
    errors = []
    for key, label in (("center", 0.0), ("off_center", 0.5)):
        reference = normal_jacobian(label, 0.5)
        close(reference[:2], [-1.0, 0.0], 1e-11, "normalization and orthogonality")
        if label == 0.0:
            close(reference[2], math.cos(0.5) ** 2, 1e-11, "central Jacobi field")
            close(slicing["synchronous_center_exact"], reference[2], 1e-11, "center")
        for row in slicing[key]:
            close([row["X"], row["tau"]], [label, 0.5], 1e-14, "normal label and time")
            approx = np.array([row[k] for k in ("g_tautau", "g_tauX", "g_XX")])
            errors.append(
                close(
                    approx,
                    reference,
                    0.25 * row["step"] ** 2,
                    "finite difference vs variational ODE",
                )
            )
        print(
            f"Normal at X={label:g}: g_XX={reference[2]:.10f}, "
            f"finest max component error={errors[-1]:.3e}"
        )


def fourier_endpoint(W, beta):
    """Integrate the transported angle using a finite sum of analytic moments.

    If z=exp(i theta), the flow maps z to (A z+B)/(C z+D). Its Taylor
    coefficients above degree 2W integrate to zero against this density.
    """
    r = np.tanh(beta)
    q = np.exp(1j * np.pi / 3)
    A, B, C, D = q - r * r, r * (1 - q), r * (q - 1), 1 - r * r * q
    weights = np.array([1 - abs(k) / (W + 1) for k in range(-W, W + 1)])
    S = weights @ weights
    z = B / D
    coef = (A * D - B * C) / D**2
    for k in range(1, 2 * W + 1):
        moment = np.exp(1j * k * np.pi / 3) * (weights[k:] @ weights[:-k]) / S
        z += coef * moment
        coef *= -C / D
    return float(np.angle(z))


def momentum_check(L, beta, P, W, times):
    """Independent spectral evolution in the empty block, dimension L/2.

    With k_n=pi/2+a(n+1/2), the diagonal is A sin(a(n+1/2))/a
    and link n,n+1 is -(B/2) sin(a(n+1))/a. The first angular
    moment is obtained directly from adjacent Fourier coefficients.
    """
    a = 2 * np.pi / L
    n = np.arange(L // 2)
    diagonal = np.cosh(2 * beta) * np.sin(a * (n + 0.5)) / a
    off = -np.sinh(2 * beta) * np.sin(a * (n[1:])) / (2 * a)
    amplitude = np.maximum(1 - abs(n - P) / (W + 1), 0) * np.exp(-1j * n * np.pi / 3)
    amplitude /= np.linalg.norm(amplitude)
    # The initial time derivative is obtained directly from the tridiagonal
    # Hamiltonian, independently of the site-space calculation.
    velocity = -1j * diagonal * amplitude
    velocity[:-1] -= 1j * off * amplitude[1:]
    velocity[1:] -= 1j * off * amplitude[:-1]
    z0 = np.vdot(amplitude[1:], amplitude[:-1])
    dz0 = np.vdot(velocity[1:], amplitude[:-1]) + np.vdot(amplitude[1:], velocity[:-1])
    if beta == 0.0:
        c = amplitude[:, None] * np.exp(-1j * np.outer(diagonal, times))
    else:
        ev, U = eigh_tridiagonal(diagonal, off)
        if ev[0] <= 0:
            raise ValueError("Unexpected level crossing")
        c = U @ ((U.T @ amplitude)[:, None] * np.exp(-1j * np.outer(ev, times)))
    z = np.sum(c[:-1, :] * np.conjugate(c[1:, :]), axis=0)
    return np.unwrap(np.angle(z)), float(np.imag(dz0 / z0))


def check_matched(data):
    biggest_spectral, biggest_integral = 0.0, 0.0
    for row in data["graphs"]:
        L = row["L"]
        if not row["cycle_verified"]:
            raise ValueError("Graph is not the cycle")
        close(row["max_abs_delta_C"], 0.0, 1e-11, "vacuum C")
        close(row["max_abs_delta_MI_all_pairs"], 0.0, 1e-11, "vacuum MI")
        close(row["max_relative_edge_error"], 0.0, 1e-11, "cycle spacing")

        def mutual_information(r):
            c = abs(math.sin(np.pi * r / 2) / (L * math.sin(np.pi * r / L)))
            p = 0.5 + c
            return 2 * (math.log(2) + p * math.log(p) + (1 - p) * math.log(1 - p))

        third = 3 if L >= 6 else 2
        gap = mutual_information(1) - mutual_information(third)
        close(row["min_MI_gap_second_to_third"], gap, 1e-11, "MI neighbor gap")

    for trial in data["runs"]:
        L = trial["L"]
        for key, beta in (("flat", 0.0), ("deformed", math.log(3) / 2)):
            row = trial[key]
            P, W = row["P"], row["W"]
            if not (P**2 <= L < (P + 1) ** 2 and W**3 <= L < (W + 1) ** 3):
                raise ValueError("Unexpected packet scaling")
            times = np.linspace(0, np.pi / 3, 17)
            close(row["times"], times, 1e-14, "saved times")
            close(row["beta"], beta, 1e-14, "profile")
            close(row["max_norm_error"], 0.0, 1e-9, "unitarity")
            spectral, initial_speed = momentum_check(L, beta, P, W, times)
            close(initial_speed, row["initial_angular_speed"], 1e-10, "launch speed")
            if key == "deformed":
                tangent_gap = spectral[-1] - spectral[0] - initial_speed * times[-1]
                print(f"L={L}: deformed gap from straight line at measured speed {tangent_gap:.8f} rad")
            error = close(spectral, row["centers"], 1e-9, "Fourier vs site evolution")
            biggest_spectral = max(biggest_spectral, error)
            cont = fourier_endpoint(W, beta)
            diff = np.angle(np.exp(1j * (cont - row["continuum_packet_endpoint_rad"])))
            biggest_integral = max(biggest_integral, close(diff, 0.0, 1e-12, "angular moments"))
            ray = solve_ivp(
                lambda t, y: np.cosh(2 * beta) - np.sinh(2 * beta) * np.cos(y),
                (0, times[-1]),
                [np.pi / 3],
                t_eval=times,
                rtol=1e-12,
                atol=1e-14,
            )
            close(ray.y[0], row["rays"], 1e-10, "point flow")
            close(
                row["max_ray_error_rad"], np.max(np.abs(spectral - ray.y[0])), 1e-9, "maximum error"
            )
            close(
                row["abs_endpoint_gap_from_product_rad"],
                abs(spectral[-1] - 2 * np.pi / 3),
                1e-9,
                "product endpoint",
            )
            close(
                row["endpoint_lattice_minus_continuum_packet_rad"]
                + row["endpoint_continuum_packet_minus_point_ray_rad"],
                spectral[-1] - ray.y[0, -1],
                1e-9,
                "signed error decomposition",
            )
    print(f"Site vs Fourier centers, max error {biggest_spectral:.3e} rad")
    print(f"Continuum angular integral vs finite moment sum, max error {biggest_integral:.3e} rad")


def check_original_runs(results, refinements, diagnostics):
    one = results["exp1_1d_lapse"]
    for mode in ("wavepacket_bound", "wavepacket_travel"):
        for row in one[mode].values():
            ref = (
                row["sample_x_wp_over_Lc"][0]
                + row["initial_centroid_velocity"] * row["T_end"] / row["Lc"]
            )
            close(
                row["final_x_matched_product_minus_xc_over_Lc"],
                ref,
                1e-12,
                "matched product endpoint",
            )
    scalar = results["exp3_2d_scalar"]
    test = scalar["unit_test_vs_eigh"]
    close([test["max_abs_err_Gphi"], test["max_abs_err_Gpi"]], 0.0, 1e-11, "resolvent")
    for row in scalar["lensing"]["spatial_only"]:
        close(row["dtheta_product"], row["dtheta_cont_geo"], 1e-11, "unit-lapse control")
    for row in scalar["lensing"]["lapse_only"]:
        close(row["dtheta_product"], 0.0, 1e-12, "flat product reference")
    for row in refinements["lensing_2d"]["lapse_only"]:
        close(row["product"], 0.0, 1e-12, "refined flat product reference")
    rays = diagnostics["schwarzschild_and_sinc"]["weak_field_null_b10"]
    close(
        rays["ratio_product_over_full"],
        rays["dtheta_product"] / rays["dtheta_full"],
        1e-13,
        "null ray ratio",
    )
    print("Product reference, resolvent and ray controls passed")


def main():
    check_slicing(load("slicing_data.json"))
    check_matched(load("matched_data.json"))
    check_original_runs(
        load("results_data.json"), load("refinements_data.json"), load("diagnostics_data.json")
    )
    print("Numerical checks passed")


if __name__ == "__main__":
    main()
