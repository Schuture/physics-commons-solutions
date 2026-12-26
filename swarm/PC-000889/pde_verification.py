#!/usr/bin/env python3
"""
Reduced, dimensionless split-step Fourier checks of the linear spectrum
and moving-obstacle force. The photon equation is nonlinear. The reservoir
equation retains the linearization about the uniform state. KS damping is
omitted. These examples check mechanisms, not specific experimental numbers.

No code is imported from drag_and_backscattering.py for the PDE evolution itself;
dimensionless units are used internally:
  length unit: l_0,  time unit: t_0,  hbar = m = 1,  n_0 = 1.
Equations:
  i d_t psi = [-0.5 lapl + V_D(r - v t) + g_K |psi|^2 + dT - mu_0
               + 0.5j * (Gamma_c * dR)] psi
  d_t dR    = -gamma_R * dR - kappa * (|psi|^2 - 1)
  d_t dT    = (D_th lapl - gamma_0) dT + (mu_T * gamma_0) * (|psi|^2 - 1)
where dT = (g_T/hbar)*(T - T_ss), dR = delta_n_R / n_0, mu_0 = g_K.
(For lossless cases, kappa = gamma_R = Gamma_c = 0 and dR = 0.)

"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np


def _make_grid_1d(L: float, N: int):
    dx = L / N
    x = np.linspace(-0.5 * L, 0.5 * L, N, endpoint=False)
    k = 2.0 * math.pi * np.fft.fftfreq(N, d=dx)
    return x, dx, k


def _make_grid_2d(L: float, N: int):
    dx = L / N
    x = np.linspace(-0.5 * L, 0.5 * L, N, endpoint=False)
    k = 2.0 * math.pi * np.fft.fftfreq(N, d=dx)
    X, Y = np.meshgrid(x, x, indexing="ij")
    KX, KY = np.meshgrid(k, k, indexing="ij")
    return X, Y, dx, KX, KY


def evolve_1d_quench(
    k_mode: float,
    g_K: float,
    mu_T: float,
    gamma_0: float,
    D_th: float,
    kappa: float,
    gamma_R: float,
    Gamma_c: float,
    t_end: float,
    dt: float,
    N: int = 128,
    n_periods: int = 4,
    amp: float = 1e-4,
):
    """Split-step pseudospectral evolution of a weak cosine density perturbation at k_mode."""
    L = n_periods * 2.0 * math.pi / k_mode
    x, dx, k = _make_grid_1d(L, N)
    # Exact initial perturbation: small density ripple amp * cos(k_mode * x)
    psi = np.sqrt(1.0 + amp * np.cos(k_mode * x)).astype(np.complex128)
    dR = np.zeros(N, dtype=np.float64)
    dT = np.zeros(N, dtype=np.float64)

    lin_psi = np.exp(-0.5j * (k**2) * dt)
    gRk = gamma_R
    gTk = gamma_0 + D_th * (k**2)
    expR = math.exp(-gRk * dt) if gRk > 0 else 1.0
    expT = np.exp(-gTk * dt)
    facR = (1.0 - expR) / gRk if gRk > 0 else dt
    facT = np.where(gTk * dt > 1e-8, (1.0 - expT) / np.where(gTk > 0, gTk, 1.0), dt)

    n_steps = int(round(t_end / dt))
    ts = np.empty(n_steps + 1)
    ck = np.empty(n_steps + 1)
    cos_basis = np.cos(k_mode * x)
    ts[0] = 0.0
    ck[0] = 2.0 * np.mean((np.abs(psi) ** 2 - 1.0) * cos_basis)

    has_R = kappa != 0.0 and Gamma_c != 0.0
    has_T = mu_T != 0.0 and gamma_0 > 0.0

    def nl_step(psi_arr, dR_arr, dT_arr, half_dt):
        pot = g_K * (np.abs(psi_arr) ** 2 - 1.0) + dT_arr
        gain = 0.5 * Gamma_c * dR_arr if has_R else 0.0
        return psi_arr * np.exp((-1j * pot + gain) * half_dt)

    for s in range(1, n_steps + 1):
        # Half nonlinear on psi
        psi = nl_step(psi, dR, dT, 0.5 * dt)
        # Full kinetic on psi
        psi = np.fft.ifft(np.fft.fft(psi) * lin_psi)
        # Exponential reservoir and heat update with the density after the kinetic step.
        dn = np.abs(psi) ** 2 - 1.0
        if has_R:
            dR = dR * expR - kappa * dn * facR
        if has_T:
            dn_k = np.fft.fft(dn)
            dT_k = np.fft.fft(dT) * expT + (mu_T * gamma_0) * dn_k * facT
            dT = np.fft.ifft(dT_k).real
        # Half nonlinear on psi
        psi = nl_step(psi, dR, dT, 0.5 * dt)
        ts[s] = s * dt
        ck[s] = 2.0 * np.mean((np.abs(psi) ** 2 - 1.0) * cos_basis)

    return ts, ck


def exact_eigenvalues_dimless(k, g_K, mu_T, gamma_0, D_th, kappa, gamma_R, Gamma_c):
    """Independent 4x4 dimensionless matrix eigenvalue check."""
    eps = 0.5 * k**2
    idx = ["u", "v"]
    if kappa != 0.0 and Gamma_c != 0.0:
        idx.append("R")
    if mu_T != 0.0 and gamma_0 > 0.0:
        idx.append("T")
    n = len(idx)
    M = np.zeros((n, n), dtype=np.complex128)
    M[0, 0] = eps + g_K
    M[0, 1] = g_K
    M[1, 0] = -g_K
    M[1, 1] = -eps - g_K
    if "R" in idx:
        iR = idx.index("R")
        M[0, iR] = 0.5j * Gamma_c
        M[1, iR] = 0.5j * Gamma_c
        M[iR, 0] = -1j * kappa
        M[iR, 1] = -1j * kappa
        M[iR, iR] = -1j * gamma_R
    if "T" in idx:
        iT = idx.index("T")
        M[0, iT] = 1.0
        M[1, iT] = -1.0
        M[iT, 0] = 1j * mu_T * gamma_0
        M[iT, 1] = 1j * mu_T * gamma_0
        M[iT, iT] = -1j * (gamma_0 + D_th * k**2)
    return np.linalg.eigvals(M)


def fit_damped_cos(ts: np.ndarray, y: np.ndarray, w_guess: complex) -> tuple[float, float, float]:
    """Fit y(t) ~ exp(gam*t) * (A cos(w*t) + B sin(w*t)) with linear amplitudes and a frequency search initialized at the linearized mode."""
    from scipy.optimize import minimize

    # Scale to the largest absolute sample used for the fit.
    scale = max(float(np.max(np.abs(y))), 1e-30)
    yn = y / scale

    def loss(params):
        wr, wi = params
        e = np.exp(np.clip(wi * ts, -50, 50))
        if abs(wr) < 1e-10:
            X = e[:, None]
        else:
            X = np.column_stack([e * np.cos(wr * ts), e * np.sin(wr * ts)])
        coef, _, _, _ = np.linalg.lstsq(X, yn, rcond=None)
        res = yn - X @ coef
        return float(np.mean(res**2))

    # For pure exponential mode, fit log|y| directly
    if abs(w_guess.real) < 1e-8:
        mask = np.abs(yn) > 1e-6
        slope, _ = np.polyfit(ts[mask], np.log(np.abs(yn[mask])), 1)
        return 0.0, float(slope), float(math.sqrt(loss([0.0, slope])))

    res = minimize(
        loss,
        [abs(w_guess.real), w_guess.imag],
        method="Nelder-Mead",
        options={"xatol": 1e-7, "fatol": 1e-14, "maxiter": 600},
    )
    return float(abs(res.x[0])), float(res.x[1]), float(math.sqrt(res.fun))


def drag_1d_linear_theory(
    v: float,
    V0: float,
    sigma_D: float,
    g_K: float,
    mu_T: float,
    gamma_0: float,
    D_th: float,
    kappa: float,
    gamma_R: float,
    Gamma_c: float,
    L: float,
    k_max_modes: int = 2048,
) -> float:
    """
    Exact discrete-box 1D linear-response drag force (matching periodic box L):
      F_lin = -(1/L) sum_{k != 0} k |V_D(k)|^2 Im[chi_nn(k, k*v)]
    where V_D(k) = sqrt(2 pi) sigma_D V0 exp(-0.5 k^2 sigma_D^2).
    """
    ms = np.arange(1, k_max_modes + 1, dtype=np.float64)
    ks = 2.0 * math.pi * ms / L
    w = ks * v
    eps = 0.5 * ks**2
    U_R = g_K + (mu_T * gamma_0 / (gamma_0 + D_th * ks**2 - 1j * w) if (mu_T != 0 and gamma_0 > 0) else 0.0)
    U_I = (-0.5 * Gamma_c * kappa / (gamma_R - 1j * w)) if (kappa != 0 and Gamma_c != 0) else 0.0
    den = w**2 - eps**2 - 2.0 * eps * U_R - 2j * w * U_I
    chi = 2.0 * eps / den
    Vk2 = (math.sqrt(2.0 * math.pi) * sigma_D * V0) ** 2 * np.exp(-((ks * sigma_D) ** 2))
    # Factor 2 for +/- k symmetry
    return float(-(2.0 / L) * np.sum(ks * Vk2 * chi.imag))


def evolve_1d_moving_defect(
    v: float,
    V0: float,
    sigma_D: float,
    g_K: float,
    mu_T: float,
    gamma_0: float,
    D_th: float,
    kappa: float,
    gamma_R: float,
    Gamma_c: float,
    L: float,
    N: int,
    dt: float,
    t_end: float,
    t_ramp: float,
    gamma_sponge: float = 0.0,
) -> dict:
    """
    Nonlinear photon 1D split-step Fourier PDE for a moving Gaussian defect V_D(x - v t)
    ramped smoothly over t_ramp. Directly measures drag force F(t) = -int |psi|^2 d_x V_D dx.
    """
    x, dx, k = _make_grid_1d(L, N)
    psi = np.ones(N, dtype=np.complex128)
    dR = np.zeros(N, dtype=np.float64)
    dT = np.zeros(N, dtype=np.float64)

    lin_psi = np.exp(-0.5j * (k**2) * dt)
    gTk = gamma_0 + D_th * (k**2)
    expR = math.exp(-gamma_R * dt) if gamma_R > 0 else 1.0
    expT = np.exp(-gTk * dt)
    facR = (1.0 - expR) / gamma_R if gamma_R > 0 else dt
    facT = np.where(gTk * dt > 1e-8, (1.0 - expT) / np.where(gTk > 0, gTk, 1.0), dt)

    has_R = kappa != 0.0 and Gamma_c != 0.0
    has_T = mu_T != 0.0 and gamma_0 > 0.0
    n_steps = int(round(t_end / dt))
    # Sponge layer near box edge x = +-L/2 (only if requested to absorb waves)
    if gamma_sponge > 0.0:
        w_sp = 0.08 * L
        sponge = gamma_sponge * np.exp(-(((0.5 * L - np.abs(x)) / w_sp) ** 2))
    else:
        sponge = 0.0

    # Place defect initially at x=0 with periodic wrap.
    def defect_and_grad(t_now: float):
        ramp = 0.5 * (1.0 - math.cos(math.pi * min(t_now / t_ramp, 1.0))) if t_ramp > 0 else 1.0
        # Periodic minimum-image distance to x_d(t)
        xd = (v * t_now + 0.5 * L) % L - 0.5 * L
        d = (x - xd + 0.5 * L) % L - 0.5 * L
        Vd = ramp * V0 * np.exp(-0.5 * (d / sigma_D) ** 2)
        dVd = -Vd * d / (sigma_D**2)
        return Vd, dVd

    fs = []
    ts_avg = []
    for s in range(1, n_steps + 1):
        t_mid = (s - 0.5) * dt
        Vd, _ = defect_and_grad(t_mid)
        pot = Vd + g_K * (np.abs(psi) ** 2 - 1.0) + dT
        gain = (0.5 * Gamma_c * dR if has_R else 0.0) - sponge
        psi = psi * np.exp((-1j * pot + gain) * (0.5 * dt))
        psi = np.fft.ifft(np.fft.fft(psi) * lin_psi)
        dn = np.abs(psi) ** 2 - 1.0
        if has_R:
            dR = dR * expR - kappa * dn * facR
        if has_T:
            dT = np.fft.ifft(np.fft.fft(dT) * expT + (mu_T * gamma_0) * np.fft.fft(dn) * facT).real
        pot = Vd + g_K * (np.abs(psi) ** 2 - 1.0) + dT
        gain = (0.5 * Gamma_c * dR if has_R else 0.0) - sponge
        psi = psi * np.exp((-1j * pot + gain) * (0.5 * dt))
        if s * dt >= 0.6 * t_end:
            # Drag opposing defect motion along +x: F_drag = -F_{fluid->def} = -int |psi|^2 d_x V_D dx
            # Evaluate the gradient and the post-step density at the same time.
            _, dVd = defect_and_grad(s * dt)
            f_now = float(-np.sum((np.abs(psi) ** 2) * dVd) * dx)
            fs.append(f_now)
            ts_avg.append(s * dt)

    return {
        "F_mean": float(np.mean(fs)),
        "F_std": float(np.std(fs)),
        "F_last": float(fs[-1]),
        "t_window": [float(ts_avg[0]), float(ts_avg[-1])],
    }


def evolve_2d_moving_defect(
    v: float,
    V0: float,
    sigma_D: float,
    g_K: float,
    mu_T: float,
    gamma_0: float,
    D_th: float,
    kappa: float,
    gamma_R: float,
    Gamma_c: float,
    L: float,
    N: int,
    dt: float,
    t_end: float,
    t_ramp: float,
) -> dict:
    """Nonlinear photon 2D split-step Fourier PDE for a moving Gaussian defect V_D(x - v t, y)."""
    X, Y, dx, KX, KY = _make_grid_2d(L, N)
    K2 = KX**2 + KY**2
    psi = np.ones((N, N), dtype=np.complex128)
    dR = np.zeros((N, N), dtype=np.float64)
    dT = np.zeros((N, N), dtype=np.float64)

    lin_psi = np.exp(-0.5j * K2 * dt)
    gTk = gamma_0 + D_th * K2
    expR = math.exp(-gamma_R * dt) if gamma_R > 0 else 1.0
    expT = np.exp(-gTk * dt)
    facR = (1.0 - expR) / gamma_R if gamma_R > 0 else dt
    facT = np.where(gTk * dt > 1e-8, (1.0 - expT) / np.where(gTk > 0, gTk, 1.0), dt)

    has_R = kappa != 0.0 and Gamma_c != 0.0
    has_T = mu_T != 0.0 and gamma_0 > 0.0
    n_steps = int(round(t_end / dt))
    dA = dx * dx
    inv_2s2 = 0.5 / (sigma_D**2)
    inv_s2 = 1.0 / (sigma_D**2)

    fs = []
    for s in range(1, n_steps + 1):
        t_mid = (s - 0.5) * dt
        ramp = 0.5 * (1.0 - math.cos(math.pi * min(t_mid / t_ramp, 1.0))) if t_ramp > 0 else 1.0
        xd = (v * t_mid + 0.5 * L) % L - 0.5 * L
        dx_d = (X - xd + 0.5 * L) % L - 0.5 * L
        Vd = ramp * V0 * np.exp(-inv_2s2 * (dx_d**2 + Y**2))
        pot = Vd + g_K * (np.abs(psi) ** 2 - 1.0) + dT
        gain = 0.5 * Gamma_c * dR if has_R else 0.0
        psi *= np.exp((-1j * pot + gain) * (0.5 * dt))
        psi = np.fft.ifft2(np.fft.fft2(psi) * lin_psi)
        dn = np.abs(psi) ** 2 - 1.0
        if has_R:
            dR = dR * expR - kappa * dn * facR
        if has_T:
            dT = np.fft.ifft2(np.fft.fft2(dT) * expT + (mu_T * gamma_0) * np.fft.fft2(dn) * facT).real
        pot = Vd + g_K * (np.abs(psi) ** 2 - 1.0) + dT
        gain = 0.5 * Gamma_c * dR if has_R else 0.0
        psi *= np.exp((-1j * pot + gain) * (0.5 * dt))
        if s * dt >= 0.65 * t_end:
            # The potential in the evolution is at the midpoint. For the
            # recorded force, match the time of the density at the end of the step.
            x_end = (v * s * dt + 0.5 * L) % L - 0.5 * L
            dx_end = (X - x_end + 0.5 * L) % L - 0.5 * L
            ramp_end = 0.5 * (1 - math.cos(math.pi * min(s * dt / t_ramp, 1))) if t_ramp > 0 else 1.0
            V_end = ramp_end * V0 * np.exp(-inv_2s2 * (dx_end**2 + Y**2))
            dVd_x = -V_end * dx_end * inv_s2
            # Drag opposing defect motion along +x: F_drag = -int |psi|^2 d_x V_D dA
            fs.append(float(-np.sum((np.abs(psi) ** 2) * dVd_x) * dA))

    return {
        "F_mean": float(np.mean(fs)),
        "F_std": float(np.std(fs)),
        "max_dn": float(np.max(np.abs(np.abs(psi) ** 2 - 1.0))),
    }


def drag_2d_box_linear_theory(
    v: float,
    V0: float,
    sigma_D: float,
    g_K: float,
    mu_T: float,
    gamma_0: float,
    D_th: float,
    kappa: float,
    gamma_R: float,
    Gamma_c: float,
    L: float,
    N: int,
) -> float:
    """Exact discrete-torus 2D linear-response drag matching periodic box (L, N)."""
    dx = L / N
    k = 2.0 * math.pi * np.fft.fftfreq(N, d=dx)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    K2 = KX**2 + KY**2
    w = KX * v
    eps = 0.5 * K2
    U_R = g_K + (mu_T * gamma_0 / (gamma_0 + D_th * K2 - 1j * w) if (mu_T != 0 and gamma_0 > 0) else 0.0)
    U_I = (-0.5 * Gamma_c * kappa / (gamma_R - 1j * w)) if (kappa != 0 and Gamma_c != 0) else 0.0
    den = w**2 - eps**2 - 2.0 * eps * U_R - 2j * w * U_I
    with np.errstate(divide="ignore", invalid="ignore"):
        chi = np.where(K2 > 0, 2.0 * eps / den, 0.0)
    Vk2 = (2.0 * math.pi * sigma_D**2 * V0) ** 2 * np.exp(-K2 * sigma_D**2)
    return float(-(1.0 / L**2) * np.sum(KX * Vk2 * chi.imag))


def main():
    out_dir = Path(__file__).resolve().parent
    results = {
        "model_note": (
            "Dimensionless periodic photon equation with a linearized reservoir, "
            "one thermal pole and no KS damping. Forces use coincident density "
            "and gradient times. A null relative error denotes a vanishing reference."
        )
    }

    # === 1. 1D Quench verification of exact linearized eigenfrequencies ===
    print("=== 1. 1D NONLINEAR PDE QUENCH VS EXACT LINEARIZED SPECTRUM ===")
    quench_cases = [
        (
            "lossless_GP",
            dict(
                k_mode=0.5,
                g_K=1.0,
                mu_T=0.0,
                gamma_0=0.0,
                D_th=0.0,
                kappa=0.0,
                gamma_R=0.0,
                Gamma_c=0.0,
                t_end=25.0,
                dt=0.02,
            ),
        ),
        (
            "WC_overdamped",
            dict(
                k_mode=0.5,
                g_K=1.0,
                mu_T=0.0,
                gamma_0=0.0,
                D_th=0.0,
                kappa=10.0,
                gamma_R=20.0,
                Gamma_c=6.0,
                t_end=15.0,
                dt=0.01,
            ),
        ),
        (
            "retarded_lossless_unstable",
            dict(
                k_mode=1.0,
                g_K=0.0,
                mu_T=1.0,
                gamma_0=0.1,
                D_th=0.0,
                kappa=0.0,
                gamma_R=0.0,
                Gamma_c=0.0,
                t_end=30.0,
                dt=0.02,
            ),
        ),
        (
            "retarded_RH_below",
            dict(
                k_mode=1.0,
                g_K=0.0,
                mu_T=1.0,
                gamma_0=0.1,
                D_th=0.0,
                kappa=1.0,
                gamma_R=20.0,
                Gamma_c=10.0,
                t_end=50.0,
                dt=0.01,
            ),
        ),
        (
            "retarded_RH_above",
            dict(
                k_mode=1.0,
                g_K=0.0,
                mu_T=3.0,
                gamma_0=0.1,
                D_th=0.0,
                kappa=1.0,
                gamma_R=20.0,
                Gamma_c=10.0,
                t_end=50.0,
                dt=0.01,
            ),
        ),
    ]
    # At k=1 the *adiabatic* margin crosses zero at mu_T=1.55.
    # The finite-reservoir eigenvalues for the actual runs are computed below.
    q_res = {}
    for name, kw in quench_cases:
        eigs = exact_eigenvalues_dimless(
            kw["k_mode"],
            kw["g_K"],
            kw["mu_T"],
            kw["gamma_0"],
            kw["D_th"],
            kw["kappa"],
            kw["gamma_R"],
            kw["Gamma_c"],
        )
        # Dominant photonic mode (largest Im among modes with significant photonic weight; for WC_overdamped use Re=0 slowest or dominant Re!=0)
        if name == "WC_overdamped":
            # In WC with g_K=1, k=0.5, eps=0.125, Gamma_eff=3: purely imaginary Goldstone mode is slowest (max Im)
            target = eigs[int(np.argmax(eigs.imag))]
        elif "RH" in name or "unstable" in name:
            # Dominant growing/slowest oscillating mode (Re > 0)
            pos = eigs[eigs.real > 1e-4]
            target = pos[int(np.argmax(pos.imag))]
        else:
            target = eigs[int(np.argmax(eigs.real))]
        ts, ck = evolve_1d_quench(**kw)
        # Skip initial transient for multi-mode cases so dominant mode dominates fit
        i0 = int(0.4 * len(ts)) if ("RH" in name or name == "WC_overdamped" or "unstable" in name) else 0
        wr_f, wi_f, rmse = fit_damped_cos(ts[i0:], ck[i0:], target)
        q_res[name] = {
            "exact_omega_re": float(abs(target.real)),
            "exact_omega_im": float(target.imag),
            "pde_omega_re": wr_f,
            "pde_omega_im": wi_f,
            "fit_rel_rmse": rmse,
            "re_abs_err": float(abs(wr_f - abs(target.real))),
            "re_rel_err": (float(abs(wr_f / abs(target.real) - 1)) if abs(target.real) > 1e-8 else None),
            "im_abs_err": float(abs(wi_f - target.imag)),
        }
        print(
            f"  {name:28s}: exact=({abs(target.real):.5f}, {target.imag:+.5f}i), PDE=({wr_f:.5f}, {wi_f:+.5f}i), rmse={rmse:.2e}"
        )
    results["quench_1d"] = q_res

    # 2. Time-dependent 1D drag, including the negative thermal wake.
    print("\n=== 2. 1D MOVING-DEFECT DRAG: NONLINEAR PDE VS LINEAR THEORY ===")
    V0_1d = 0.005
    sigma_1d = 1.0
    # A large periodic box is used for the finite-time lossless controls.
    d1_cases = [
        (
            "ideal_M0.5",
            dict(
                v=0.5,
                g_K=0.0,
                mu_T=0.0,
                gamma_0=0.0,
                D_th=0.0,
                kappa=0.0,
                gamma_R=0.0,
                Gamma_c=0.0,
                L=256.0,
                N=512,
                dt=0.02,
                t_end=35.0,
                t_ramp=6.0,
                gamma_sponge=0.0,
            ),
        ),
        (
            "ideal_M1.5",
            dict(
                v=1.5,
                g_K=0.0,
                mu_T=0.0,
                gamma_0=0.0,
                D_th=0.0,
                kappa=0.0,
                gamma_R=0.0,
                Gamma_c=0.0,
                L=256.0,
                N=512,
                dt=0.02,
                t_end=35.0,
                t_ramp=6.0,
                gamma_sponge=0.0,
            ),
        ),
        (
            "lossless_GP_M0.5",
            dict(
                v=0.5,
                g_K=1.0,
                mu_T=0.0,
                gamma_0=0.0,
                D_th=0.0,
                kappa=0.0,
                gamma_R=0.0,
                Gamma_c=0.0,
                L=256.0,
                N=512,
                dt=0.02,
                t_end=45.0,
                t_ramp=10.0,
                gamma_sponge=0.0,
            ),
        ),
        (
            "lossless_GP_M1.5",
            dict(
                v=1.5,
                g_K=1.0,
                mu_T=0.0,
                gamma_0=0.0,
                D_th=0.0,
                kappa=0.0,
                gamma_R=0.0,
                Gamma_c=0.0,
                L=256.0,
                N=512,
                dt=0.02,
                t_end=35.0,
                t_ramp=6.0,
                gamma_sponge=0.0,
            ),
        ),
        # Retarded thermo-optic with reservoir damping at v=0.1
        (
            "retarded_wake_v0.1",
            dict(
                v=0.1,
                g_K=0.0,
                mu_T=0.8,
                gamma_0=0.1,
                D_th=0.05,
                kappa=1.0,
                gamma_R=20.0,
                Gamma_c=10.0,
                L=128.0,
                N=256,
                dt=0.02,
                t_end=80.0,
                t_ramp=5.0,
                gamma_sponge=0.0,
            ),
        ),
        # Same retarded case at v=0.5 (static c_s=0.894)
        (
            "retarded_fast_v0.5",
            dict(
                v=0.5,
                g_K=0.0,
                mu_T=0.8,
                gamma_0=0.1,
                D_th=0.05,
                kappa=1.0,
                gamma_R=20.0,
                Gamma_c=10.0,
                L=128.0,
                N=256,
                dt=0.02,
                t_end=60.0,
                t_ramp=5.0,
                gamma_sponge=0.0,
            ),
        ),
        # Non-retarded dissipative GP (same Gamma_eff=0.5, instantaneous g_K=0.8) at v=0.5
        (
            "WC_dissipative_v0.5",
            dict(
                v=0.5,
                g_K=0.8,
                mu_T=0.0,
                gamma_0=0.0,
                D_th=0.0,
                kappa=1.0,
                gamma_R=20.0,
                Gamma_c=10.0,
                L=128.0,
                N=256,
                dt=0.02,
                t_end=60.0,
                t_ramp=5.0,
                gamma_sponge=0.0,
            ),
        ),
    ]
    d1_res = {}
    for name, kw in d1_cases:
        pde = evolve_1d_moving_defect(V0=V0_1d, sigma_D=sigma_1d, **kw)
        L_th = kw["L"] if kw["kappa"] > 0.0 else 512.0
        if kw["kappa"] == 0.0 and kw["gamma_0"] == 0.0:
            # Continuum lossless GP response, k_star=2*sqrt(v^2-g_K)
            # for v>sqrt(g_K), from the positive energy shell k*v=w_B(k).
            v_c = kw["v"]
            if kw["g_K"] == 0.0:
                f_lin = 4.0 * math.pi * (sigma_1d**2) * (V0_1d**2) * math.exp(-4.0 * (v_c * sigma_1d) ** 2)
            elif v_c <= math.sqrt(kw["g_K"]):
                f_lin = 0.0
            else:
                k_star = 2.0 * math.sqrt(v_c**2 - kw["g_K"])
                eps_s = 0.5 * k_star**2
                w_s = k_star * v_c
                wp_s = (0.5 * k_star**3 + kw["g_K"] * k_star) / w_s
                Vk2_s = 2.0 * math.pi * (sigma_1d**2) * (V0_1d**2) * math.exp(-((k_star * sigma_1d) ** 2))
                f_lin = k_star * Vk2_s * eps_s / (w_s * abs(wp_s - v_c))
        else:
            f_lin = drag_1d_linear_theory(
                kw["v"],
                V0_1d,
                sigma_1d,
                kw["g_K"],
                kw["mu_T"],
                kw["gamma_0"],
                kw["D_th"],
                kw["kappa"],
                kw["gamma_R"],
                kw["Gamma_c"],
                L=L_th,
                k_max_modes=1024,
            )
        diff = abs(pde["F_mean"] - f_lin)
        rel_err = float(diff / abs(f_lin)) if f_lin != 0 else None
        d1_res[name] = {**pde, "F_linear_theory": f_lin, "abs_err": float(diff), "rel_err": rel_err}
        print(
            f"  {name:22s}: PDE={pde['F_mean']:+.6e} (std {pde['F_std']:.1e}), lin={f_lin:+.6e}, rel_err={rel_err}"
        )
    results["drag_1d"] = d1_res

    # === 3. 2D Nonlinear PDE moving-defect drag + full convergence table (N, L, dt) ===
    print("\n=== 3. 2D NONLINEAR PDE MOVING-DEFECT CONVERGENCE (retarded_wake_2d, v=0.1) ===")
    V0_2d = 0.005
    sigma_2d = 1.5
    kw_2d_wake = dict(v=0.1, g_K=0.0, mu_T=0.8, gamma_0=0.2, D_th=0.1, kappa=1.0, gamma_R=10.0, Gamma_c=6.0)
    conv_2d = {}
    for L, N, dt in [
        (32.0, 48, 0.08),
        (32.0, 64, 0.04),
        (48.0, 96, 0.04),
        (48.0, 128, 0.02),
        (64.0, 128, 0.02),
    ]:
        pde = evolve_2d_moving_defect(
            V0=V0_2d, sigma_D=sigma_2d, L=L, N=N, dt=dt, t_end=35.0, t_ramp=4.0, **kw_2d_wake
        )
        flin = drag_2d_box_linear_theory(V0=V0_2d, sigma_D=sigma_2d, L=L, N=N, **kw_2d_wake)
        rel_err = abs(pde["F_mean"] - flin) / max(abs(flin), 1e-12)
        tag = f"L{int(L)}_N{N}_dt{dt}"
        conv_2d[tag] = {**pde, "F_linear_2d": flin, "rel_err": float(rel_err)}
        print(
            f"  {tag:20s}: PDE={pde['F_mean']:+.6e}, lin2D={flin:+.6e}, rel_err={rel_err:.4f}, max_dn={pde['max_dn']:.4f}"
        )
    results["drag_2d_convergence"] = conv_2d

    # Compare 2D nonlinear PDE at v = 0.5 (below static c_s = sqrt(0.8) = 0.894!) for 3 models:
    print("\n=== 4. 2D NONLINEAR PDE COMPARISON AT v = 0.5 (subsonic to static c_s = 0.894) ===")
    comp_2d = {}
    for cname, extra in [
        (
            "WC_dissipative_g0.8",
            dict(g_K=0.8, mu_T=0.0, gamma_0=0.0, D_th=0.0, kappa=1.0, gamma_R=10.0, Gamma_c=6.0),
        ),
        (
            "retarded_TO_mu0.8",
            dict(g_K=0.0, mu_T=0.8, gamma_0=0.2, D_th=0.1, kappa=1.0, gamma_R=10.0, Gamma_c=6.0),
        ),
        (
            "WC_ideal_g0.0",
            dict(g_K=0.0, mu_T=0.0, gamma_0=0.0, D_th=0.0, kappa=1.0, gamma_R=10.0, Gamma_c=6.0),
        ),
    ]:
        pde = evolve_2d_moving_defect(
            v=0.5, V0=V0_2d, sigma_D=sigma_2d, L=48.0, N=96, dt=0.03, t_end=30.0, t_ramp=4.0, **extra
        )
        flin = drag_2d_box_linear_theory(v=0.5, V0=V0_2d, sigma_D=sigma_2d, L=48.0, N=96, **extra)
        rel_err = abs(pde["F_mean"] - flin) / max(abs(flin), 1e-12)
        comp_2d[cname] = {**pde, "F_linear_2d": flin, "rel_err": float(rel_err)}
        print(f"  {cname:22s}: PDE={pde['F_mean']:+.6e}, lin2D={flin:+.6e}, rel_err={rel_err:.4f}")
    results["drag_2d_subsonic_comparison"] = comp_2d

    # === 5. 1D convergence table for retarded_wake_v0.1 ===
    print("\n=== 5. 1D CONVERGENCE TABLE (retarded_wake_v0.1) ===")
    conv_1d = {}
    for L, N, dt in [(64.0, 128, 0.04), (128.0, 256, 0.02), (256.0, 512, 0.01), (256.0, 1024, 0.005)]:
        pde = evolve_1d_moving_defect(
            v=0.1,
            V0=V0_1d,
            sigma_D=sigma_1d,
            g_K=0.0,
            mu_T=0.8,
            gamma_0=0.1,
            D_th=0.05,
            kappa=1.0,
            gamma_R=20.0,
            Gamma_c=10.0,
            L=L,
            N=N,
            dt=dt,
            t_end=80.0,
            t_ramp=5.0,
            gamma_sponge=0.0,
        )
        flin = drag_1d_linear_theory(
            0.1, V0_1d, sigma_1d, 0.0, 0.8, 0.1, 0.05, 1.0, 20.0, 10.0, L=L, k_max_modes=1024
        )
        tag = f"L{int(L)}_N{N}_dt{dt}"
        conv_1d[tag] = {**pde, "F_linear_1d": flin, "rel_err": float(abs(pde["F_mean"] - flin) / abs(flin))}
        print(
            f"  {tag:22s}: PDE={pde['F_mean']:+.6e}, lin1D={flin:+.6e}, rel_err={conv_1d[tag]['rel_err']:.5f}"
        )
    results["drag_1d_convergence"] = conv_1d

    # Fixed grids: vary only observation time and the size of the 1D perturbation.
    t_check = {}
    for V in (0.005, 0.0005):
        L, N, dt = 128.0, 256, 0.02
        for end in (80.0, 160.0):
            pde = evolve_1d_moving_defect(
                0.1, V, sigma_1d, 0.0, 0.8, 0.1, 0.05, 1.0, 20.0, 10.0, L, N, dt, end, 5.0
            )
            lin = drag_1d_linear_theory(0.1, V, sigma_1d, 0.0, 0.8, 0.1, 0.05, 1.0, 20.0, 10.0, L)
            t_check[f"1d_V{V}_end{int(end)}"] = {
                **pde,
                "F_linear": lin,
                "rel_err": abs(pde["F_mean"] / lin - 1),
            }
    L, N, dt = 48.0, 96, 0.04
    pde = evolve_2d_moving_defect(
        V0=V0_2d, sigma_D=sigma_2d, L=L, N=N, dt=dt, t_end=100.0, t_ramp=4.0, **kw_2d_wake
    )
    lin = drag_2d_box_linear_theory(V0=V0_2d, sigma_D=sigma_2d, L=L, N=N, **kw_2d_wake)
    t_check["2d_V0.005_end100"] = {**pde, "F_linear": lin, "rel_err": abs(pde["F_mean"] / lin - 1)}
    results["wake_time_check"] = t_check

    (out_dir / "pde_results.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(f"\nSaved {out_dir / 'pde_results.json'}")


if __name__ == "__main__":
    main()
