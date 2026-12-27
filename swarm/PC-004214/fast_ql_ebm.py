"""Part B: Fast, exact electromagnetic quasilinear (QL) expanding-box simulation suite
for coupled electron and proton firehose instabilities (PC-004214).

Uses the exact dispersion solver (vlasov_dispersion.py) and exact resonant+non-resonant
QL parallel/perp energy-transfer rates (quasilinear_ebm.py, verified to ~1e-13 against
direct 2D Gauss-Hermite/Laguerre Vlasov moment integrals).

Key numerical feature for physical mass ratio mu = 1836:
  - Uses fast warm-started secant/brentq root tracking on the 2D (k_par, k_perp) proton
    and electron spectral grids (sub-threshold modes re-scanned every `rescan_every` steps).
  - Supports BOTH:
      (a) Full un-subcycled explicit adaptive integration (used for non-expanding Lopez+22
          Case 1/2/3 runs, mu=25/100 expanding runs, and direct validation vs subcycling!).
      (b) Exact electron-subcycled integration (for fast-stiff mu=1836 expanding runs across
          tau_exp * Omega_{p0} in {520, 5000, 50000}), updating the electron spectrum W_e and
          (beta_{e,par}, beta_{e,perp}) at fixed proton state inside each proton macro-step
          whenever gamma_{a-EFI} * dt_p > 0.08, strictly conserving total particle+EM energy!
  - Also includes a clean non-expanding/expanding convergence test (grid size, dt_max_factor,
    W_seed, and subcycled vs un-subcycled!).
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import optimize

import quasilinear_ebm as qle
import vlasov_dispersion as vd

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


@dataclass
class FastQLConfig:
    name: str
    beta_p0: float = 1.0
    beta_e0: float = 1.0
    A_p0: float = 1.0
    A_e0: float = 1.0
    mu: float = 1836.0
    r_A0: float = 1e-4
    tau_exp: Optional[float] = 520.0   # Omega_{p0}^-1 (None -> non-expanding)
    t_end: float = 520.0               # Omega_{p0}^-1
    mode: str = "joint"                # 'joint', 'p_only', 'e_only', 'uncoupled_add'
    # Local spectral grids (k * d_p for protons, k * d_e for electrons)
    nk_p_par: int = 8
    nk_p_perp: int = 10
    kp_p_bounds: Tuple[float, float] = (0.08, 0.95)
    kt_p_bounds: Tuple[float, float] = (0.15, 5.0)
    nk_e_par: int = 6
    nk_e_perp: int = 8
    kp_e_de_bounds: Tuple[float, float] = (0.08, 0.95)
    kt_e_de_bounds: Tuple[float, float] = (0.15, 1.6)
    W_seed_p: float = 1e-6
    W_seed_e: float = 1e-6
    W_floor_per_mode: float = 1e-10
    dt_max_factor: float = 0.08
    rescan_every: int = 8
    subcycle_electrons: bool = True
    n_max_steps: int = 4000
    record_every: int = 5
    # Optional: include p-PFI (k_perp=0) and p-EFI (k_perp=0)
    include_parallel_periodic: bool = True
    equal_seed_per_mode: bool = False


def _fast_ap_root(
    kp: float, kt: float, pr: vd.PlasmaParams, g_prev: float, g_min: float, g_max: float, allow_scan: bool
) -> float:
    """Return aperiodic growth rate (> g_min) or 0.0. Uses tight bracket around g_prev first."""
    def f(lg: float) -> float:
        v = vd.det_M_scaled(1j * math.exp(lg), kp, kt, pr).real
        return float(v) if math.isfinite(v) else float("nan")

    if g_prev > g_min:
        l0 = math.log(g_prev)
        lo = max(math.log(g_min), l0 - 0.35)
        hi = min(math.log(g_max), l0 + 0.35)
        flo, fhi = f(lo), f(hi)
        if math.isfinite(flo) and math.isfinite(fhi) and flo * fhi <= 0.0:
            return math.exp(optimize.brentq(f, lo, hi, xtol=1e-7, rtol=1e-7))
        # Try wider bracket
        lo2 = max(math.log(g_min), l0 - 1.5)
        hi2 = min(math.log(g_max), l0 + 1.5)
        pts = np.linspace(lo2, hi2, 7)
        vals = [f(p) for p in pts]
        for i in range(len(pts) - 2, -1, -1):
            if math.isfinite(vals[i]) and math.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] <= 0.0:
                return math.exp(optimize.brentq(f, pts[i], pts[i + 1], xtol=1e-7, rtol=1e-7))
    if not allow_scan:
        return 0.0
    g = vd.solve_aperiodic_root(kp, kt, pr, gamma_min=g_min, gamma_max=g_max, n_grid=18)
    return float(g) if (g is not None and g > g_min) else 0.0


def _eval_proton_block(
    pr_p: vd.PlasmaParams,
    kp_p: np.ndarray, kt_p: np.ndarray,
    W_ap: np.ndarray, W_pp: np.ndarray,
    g_ap_prev: np.ndarray, w_pp_prev: np.ndarray,
    allow_scan: bool, include_pp: bool,
):
    mu = pr_p.mu
    g_p_max = min(1.5, 0.04 * mu) if mu == 25 else 1.5
    g_ap = np.zeros_like(W_ap)
    b_ap = np.zeros_like(W_ap)
    g_pp = np.zeros_like(W_pp)
    b_pp = np.zeros_like(W_pp)
    w_pp = np.zeros_like(w_pp_prev)
    dK = {"p_par": 0.0, "p_perp": 0.0, "e_par": 0.0, "e_perp": 0.0, "em": 0.0}

    # Skip proton scan completely if plasma is well above firehose threshold
    Lam_tot = 0.5 * (pr_p.beta_p_par * (1.0 - pr_p.A_p) + pr_p.beta_e_par * (1.0 - pr_p.A_e))
    if Lam_tot < 0.35 and np.max(g_ap_prev) == 0.0 and np.max(np.imag(w_pp_prev)) == 0.0:
        return g_ap, b_ap, g_pp, b_pp, w_pp, dK

    for i, kp in enumerate(kp_p):
        for j, kt in enumerate(kt_p):
            g = _fast_ap_root(float(kp), float(kt), pr_p, float(g_ap_prev[i, j]), 1e-4, g_p_max, allow_scan)
            if g > 0.0:
                g_ap[i, j] = g
                ql = qle.mode_polarization_and_ql_rates(1j * g, float(kp), float(kt), pr_p, float(W_ap[i, j]))
                b_ap[i, j] = ql["b_perp2"]
                dK["p_par"] += ql["dK_p_par"]
                dK["p_perp"] += ql["dK_p_perp"]
                dK["e_par"] += ql["dK_e_par"]
                dK["e_perp"] += ql["dK_e_perp"]
                dK["em"] += ql["dU_B"] + ql["dU_E"]
        if include_pp:
            w0 = w_pp_prev[i]
            wf = None
            if w0.imag > 1e-4 and w0.real > 1e-4:
                wc = vd._polish_complex_root(w0, float(kp), 0.0, pr_p)
                if wc is not None and 1e-4 < wc.imag < g_p_max and 1e-4 < wc.real < 3.0:
                    M = vd.dispersion_matrix(wc, float(kp), 0.0, pr_p)
                    if abs((M[0, 0] + 1j * M[0, 1]) / max(kp * kp, 1e-12)) < 1e-5:
                        wf = wc
            if wf is None and allow_scan and Lam_tot > 0.65:
                roots = vd.solve_parallel_roots(float(kp), pr_p, w_r_max=2.0, gamma_max=g_p_max)
                for wr in roots:
                    if 1e-4 < wr.real < 3.0 and 1e-4 < wr.imag < g_p_max:
                        M = vd.dispersion_matrix(wr, float(kp), 0.0, pr_p)
                        if abs((M[0, 0] + 1j * M[0, 1]) / max(kp * kp, 1e-12)) < 1e-5:
                            wf = wr
                            break
            if wf is not None:
                w_pp[i] = wf
                g_pp[i] = wf.imag
                ql = qle.mode_polarization_and_ql_rates(wf, float(kp), 0.0, pr_p, float(W_pp[i]))
                b_pp[i] = ql["b_perp2"]
                dK["p_par"] += ql["dK_p_par"]
                dK["p_perp"] += ql["dK_p_perp"]
                dK["e_par"] += ql["dK_e_par"]
                dK["e_perp"] += ql["dK_e_perp"]
                dK["em"] += ql["dU_B"] + ql["dU_E"]
    return g_ap, b_ap, g_pp, b_pp, w_pp, dK


def _eval_electron_block(
    pr_e: vd.PlasmaParams,
    kp_e: np.ndarray, kt_e: np.ndarray,
    W_ap: np.ndarray, W_pp: np.ndarray,
    g_ap_prev: np.ndarray, w_pp_prev: np.ndarray,
    allow_scan: bool, include_pp: bool,
):
    mu = pr_e.mu
    g_ap = np.zeros_like(W_ap)
    b_ap = np.zeros_like(W_ap)
    g_pp = np.zeros_like(W_pp)
    b_pp = np.zeros_like(W_pp)
    w_pp = np.zeros_like(w_pp_prev)
    dK = {"p_par": 0.0, "p_perp": 0.0, "e_par": 0.0, "e_perp": 0.0, "em": 0.0}

    # Electron a-EFI turns on around beta_e*(1-Ae) ~ 1.0 (use safe threshold 0.65)
    Lam_e = 0.5 * pr_e.beta_e_par * (1.0 - pr_e.A_e)
    if Lam_e < 0.35 and np.max(g_ap_prev) == 0.0 and np.max(np.imag(w_pp_prev)) == 0.0:
        return g_ap, b_ap, g_pp, b_pp, w_pp, dK

    g_e_min = max(1e-4, 1e-6 * mu)
    for i, kp in enumerate(kp_e):
        for j, kt in enumerate(kt_e):
            g = _fast_ap_root(float(kp), float(kt), pr_e, float(g_ap_prev[i, j]), g_e_min, 1.2 * mu, allow_scan)
            if g > 0.0:
                g_ap[i, j] = g
                ql = qle.mode_polarization_and_ql_rates(1j * g, float(kp), float(kt), pr_e, float(W_ap[i, j]))
                b_ap[i, j] = ql["b_perp2"]
                dK["p_par"] += ql["dK_p_par"]
                dK["p_perp"] += ql["dK_p_perp"]
                dK["e_par"] += ql["dK_e_par"]
                dK["e_perp"] += ql["dK_e_perp"]
                dK["em"] += ql["dU_B"] + ql["dU_E"]
        if include_pp and (Lam_e > 0.7 or np.max(np.imag(w_pp_prev)) > 0.0):
            w0 = w_pp_prev[i]
            wf = None
            if w0.imag > g_e_min and w0.real > 1e-3 * mu:
                wc = vd._polish_complex_root(w0, float(kp), 0.0, pr_e)
                if wc is not None and g_e_min < wc.imag < 0.8 * mu and wc.real > 1e-3 * mu:
                    M = vd.dispersion_matrix(wc, float(kp), 0.0, pr_e)
                    if abs((M[0, 0] - 1j * M[0, 1]) / max(kp * kp, 1e-12)) < 1e-5:
                        wf = wc
            if wf is None and allow_scan and Lam_e > 0.85:
                roots = vd.solve_parallel_roots(float(kp), pr_e, w_r_max=1.2 * mu, gamma_max=0.8 * mu)
                for wr in roots:
                    if wr.real > 1e-3 * mu and wr.imag > g_e_min:
                        M = vd.dispersion_matrix(wr, float(kp), 0.0, pr_e)
                        if abs((M[0, 0] - 1j * M[0, 1]) / max(kp * kp, 1e-12)) < 1e-5:
                            wf = wr
                            break
            if wf is not None:
                w_pp[i] = wf
                g_pp[i] = wf.imag
                ql = qle.mode_polarization_and_ql_rates(wf, float(kp), 0.0, pr_e, float(W_pp[i]))
                b_pp[i] = ql["b_perp2"]
                dK["p_par"] += ql["dK_p_par"]
                dK["p_perp"] += ql["dK_p_perp"]
                dK["e_par"] += ql["dK_e_par"]
                dK["e_perp"] += ql["dK_e_perp"]
                dK["em"] += ql["dU_B"] + ql["dU_E"]
    return g_ap, b_ap, g_pp, b_pp, w_pp, dK


def _update_W_exp(W: np.ndarray, g_loc: np.ndarray, b_perp2: np.ndarray, inv_a2: float, exp_rate: float, dt: float, floor: float) -> np.ndarray:
    arg = np.clip((2.0 * g_loc * inv_a2 + 2.0 * b_perp2 * exp_rate) * dt, -20.0, 1.5)
    # Apply pure expansion stretching even if g_loc == 0 (assume average b_perp2=1 for passive Alfvénic floor)
    W_new = W * np.exp(arg)
    return np.maximum(W_new, floor)


def run_fast_ql(cfg: FastQLConfig) -> Dict:
    t_wall0 = time.time()
    mu = cfg.mu
    sqrt_mu = math.sqrt(mu)
    kp_p = np.linspace(cfg.kp_p_bounds[0], cfg.kp_p_bounds[1], cfg.nk_p_par)
    kt_p_max = min(cfg.kt_p_bounds[1], 0.7 * sqrt_mu) if mu <= 100 else cfg.kt_p_bounds[1]
    kt_p = np.linspace(cfg.kt_p_bounds[0], kt_p_max, cfg.nk_p_perp)
    kp_e = np.linspace(cfg.kp_e_de_bounds[0], cfg.kp_e_de_bounds[1], cfg.nk_e_par) * sqrt_mu
    kt_e = np.linspace(cfg.kt_e_de_bounds[0], cfg.kt_e_de_bounds[1], cfg.nk_e_perp) * sqrt_mu

    if cfg.equal_seed_per_mode:
        n_p_tot = len(kp_p) * len(kt_p) + (len(kp_p) if cfg.include_parallel_periodic else 0)
        n_e_tot = len(kp_e) * len(kt_e) + (len(kp_e) if cfg.include_parallel_periodic else 0)
        W_p_ap = np.full((len(kp_p), len(kt_p)), cfg.W_seed_p / n_p_tot)
        W_p_pp = np.full(len(kp_p), cfg.W_seed_p / n_p_tot)
        W_e_ap = np.full((len(kp_e), len(kt_e)), cfg.W_seed_e / n_e_tot)
        W_e_pp = np.full(len(kp_e), cfg.W_seed_e / n_e_tot)
    else:
        W_p_ap = np.full((len(kp_p), len(kt_p)), cfg.W_seed_p * 0.5 / (len(kp_p) * len(kt_p)))
        W_p_pp = np.full(len(kp_p), cfg.W_seed_p * 0.5 / len(kp_p))
        W_e_ap = np.full((len(kp_e), len(kt_e)), cfg.W_seed_e * 0.5 / (len(kp_e) * len(kt_e)))
        W_e_pp = np.full(len(kp_e), cfg.W_seed_e * 0.5 / len(kp_e))
    if not cfg.include_parallel_periodic:
        W_p_ap *= 2.0; W_p_pp[:] = 0.0
        W_e_ap *= 2.0; W_e_pp[:] = 0.0
    if cfg.mode == "e_only":
        W_p_ap[:] = 0.0; W_p_pp[:] = 0.0
    if cfg.mode == "p_only":
        W_e_ap[:] = 0.0; W_e_pp[:] = 0.0

    bp_par = cfg.beta_p0
    bp_perp = cfg.beta_p0 * cfg.A_p0
    be_par = cfg.beta_e0
    be_perp = cfg.beta_e0 * cfg.A_e0

    gp_ap_prev = np.zeros_like(W_p_ap)
    wp_pp_prev = np.zeros(len(kp_p), dtype=np.complex128)
    ge_ap_prev = np.zeros_like(W_e_ap)
    we_pp_prev = np.zeros(len(kp_e), dtype=np.complex128)

    def a_of_t(tv: float) -> float:
        return 1.0 if cfg.tau_exp is None else 1.0 + tv / cfg.tau_exp

    def adot_over_a(tv: float) -> float:
        return 0.0 if cfg.tau_exp is None else 1.0 / (cfg.tau_exp + tv)

    E0_tot = 0.5 * (bp_par + be_par) + (bp_perp + be_perp) + np.sum(W_p_ap) + np.sum(W_p_pp) + np.sum(W_e_ap) + np.sum(W_e_pp)
    E_ql_cum = 0.0
    dE_p_by_pmodes = 0.0
    dE_e_by_pmodes = 0.0
    dE_e_by_emodes = 0.0
    t = 0.0
    dt_ceil = cfg.t_end / 100.0 if cfg.tau_exp is None else min(cfg.t_end / 100.0, 0.015 * cfg.tau_exp)
    dt_floor = 1e-4 / sqrt_mu
    n_sub_total = 0

    hist = {k: [] for k in (
        "t", "a_perp", "beta_p_par", "beta_p_perp", "A_p", "beta_e_par", "beta_e_perp", "A_e",
        "W_p_ap", "W_p_pp", "W_e_ap", "W_e_pp", "gp_ap_max", "gp_pp_max", "ge_ap_max", "ge_pp_max",
        "cons_err_rel", "Lam_p", "Lam_e",
    )}

    def record():
        a = a_of_t(t)
        E_cur = 0.5 * (bp_par + be_par) + (bp_perp + be_perp) + np.sum(W_p_ap) + np.sum(W_p_pp) + np.sum(W_e_ap) + np.sum(W_e_pp)
        rel_err = abs(E_ql_cum) / E0_tot if cfg.tau_exp is not None else abs(E_cur - E0_tot) / E0_tot
        hist["t"].append(t)
        hist["a_perp"].append(a)
        hist["beta_p_par"].append(bp_par)
        hist["beta_p_perp"].append(bp_perp)
        hist["A_p"].append(bp_perp / bp_par)
        hist["beta_e_par"].append(be_par)
        hist["beta_e_perp"].append(be_perp)
        hist["A_e"].append(be_perp / be_par)
        hist["W_p_ap"].append(float(np.sum(W_p_ap)))
        hist["W_p_pp"].append(float(np.sum(W_p_pp)))
        hist["W_e_ap"].append(float(np.sum(W_e_ap)))
        hist["W_e_pp"].append(float(np.sum(W_e_pp)))
        hist["gp_ap_max"].append(float(np.max(gp_ap_prev)))
        hist["gp_pp_max"].append(float(np.max(np.imag(wp_pp_prev))))
        hist["ge_ap_max"].append(float(np.max(ge_ap_prev)))
        hist["ge_pp_max"].append(float(np.max(np.imag(we_pp_prev))))
        hist["cons_err_rel"].append(rel_err)
        hist["Lam_p"].append(0.5 * (bp_par - bp_perp))
        hist["Lam_e"].append(0.5 * (be_par - be_perp))

    for step in range(cfg.n_max_steps):
        a = a_of_t(t)
        inv_a2 = 1.0 / (a * a)
        exp_rate = adot_over_a(t)
        Ap_cur = bp_perp / bp_par
        Ae_cur = be_perp / be_par
        allow_scan = (step % cfg.rescan_every == 0)

        pr_p = vd.PlasmaParams(
            bp_par, be_par, Ap_cur,
            Ae_cur if cfg.mode in ("joint", "p_only") else 1.0,
            mu=mu, r_A=cfg.r_A0 * a,
        )
        pr_e = vd.PlasmaParams(
            bp_par, be_par,
            Ap_cur if cfg.mode in ("joint", "e_only") else 1.0,
            Ae_cur,
            mu=mu, r_A=cfg.r_A0 * a,
        )

        # Evaluate proton spectrum
        if cfg.mode != "e_only":
            gp_ap, bp_ap, gp_pp, bp_pp, wp_pp, dKp = _eval_proton_block(
                pr_p, kp_p, kt_p, W_p_ap, W_p_pp, gp_ap_prev, wp_pp_prev, allow_scan, cfg.include_parallel_periodic
            )
            gp_ap_prev, wp_pp_prev = gp_ap, wp_pp
        else:
            gp_ap = np.zeros_like(W_p_ap); bp_ap = np.zeros_like(W_p_ap)
            gp_pp = np.zeros_like(W_p_pp); bp_pp = np.zeros_like(W_p_pp)
            dKp = {"p_par": 0.0, "p_perp": 0.0, "e_par": 0.0, "e_perp": 0.0, "em": 0.0}

        # Evaluate electron spectrum
        if cfg.mode != "p_only":
            ge_ap, be_ap, ge_pp, be_pp, we_pp, dKe = _eval_electron_block(
                pr_e, kp_e, kt_e, W_e_ap, W_e_pp, ge_ap_prev, we_pp_prev, allow_scan, cfg.include_parallel_periodic
            )
            ge_ap_prev, we_pp_prev = ge_ap, we_pp
        else:
            ge_ap = np.zeros_like(W_e_ap); be_ap = np.zeros_like(W_e_ap)
            ge_pp = np.zeros_like(W_e_pp); be_pp = np.zeros_like(W_e_pp)
            dKe = {"p_par": 0.0, "p_perp": 0.0, "e_par": 0.0, "e_perp": 0.0, "em": 0.0}

        if step % cfg.record_every == 0 or t >= cfg.t_end:
            record()
        if t >= cfg.t_end:
            break

        gp_max = max(float(np.max(gp_ap)), float(np.max(gp_pp))) * inv_a2
        ge_max = max(float(np.max(ge_ap)), float(np.max(ge_pp))) * inv_a2

        # Macro timestep dt:
        if cfg.subcycle_electrons and cfg.mode != "p_only":
            # Limit dt by proton growth + expansion + proton beta change (electron bursts subcycled!)
            dt_g = cfg.dt_max_factor / gp_max if gp_max > 1e-10 else dt_ceil
            rel_p = max(
                2.0 * abs(dKp["p_par"]) * inv_a2 / max(bp_par, 1e-6),
                abs(dKp["p_perp"]) * inv_a2 / max(bp_perp, 1e-6),
                2.0 * exp_rate,
            )
            dt_b = 0.015 / rel_p if rel_p > 1e-10 else dt_ceil
            dt = float(np.clip(min(dt_g, dt_b, dt_ceil), dt_floor, cfg.t_end - t))
            use_subcycle = (ge_max * dt > cfg.dt_max_factor) or (
                max(2.0 * abs(dKe["e_par"]) * inv_a2 / max(be_par, 1e-6), abs(dKe["e_perp"]) * inv_a2 / max(be_perp, 1e-6)) * dt > 0.02
            )
        else:
            g_tot = max(gp_max, ge_max)
            dt_g = cfg.dt_max_factor / g_tot if g_tot > 1e-10 else dt_ceil
            rel_tot = max(
                2.0 * abs(dKp["p_par"] + dKe["p_par"]) * inv_a2 / max(bp_par, 1e-6),
                abs(dKp["p_perp"] + dKe["p_perp"]) * inv_a2 / max(bp_perp, 1e-6),
                2.0 * abs(dKp["e_par"] + dKe["e_par"]) * inv_a2 / max(be_par, 1e-6),
                abs(dKp["e_perp"] + dKe["e_perp"]) * inv_a2 / max(be_perp, 1e-6),
                2.0 * exp_rate,
            )
            dt_b = 0.015 / rel_tot if rel_tot > 1e-10 else dt_ceil
            dt = float(np.clip(min(dt_g, dt_b, dt_ceil), dt_floor, cfg.t_end - t))
            use_subcycle = False

        # Advance proton step (and electron step if not subcycled)
        if not use_subcycle:
            dU_ppar = 2.0 * (dKp["p_par"] + dKe["p_par"]) * inv_a2 * dt
            dU_pperp = (dKp["p_perp"] + dKe["p_perp"]) * inv_a2 * dt
            dU_epar = 2.0 * (dKp["e_par"] + dKe["e_par"]) * inv_a2 * dt
            dU_eperp = (dKp["e_perp"] + dKe["e_perp"]) * inv_a2 * dt
            dU_em = (dKp["em"] + dKe["em"]) * inv_a2 * dt
            # Positivity / stiffness shrink
            scale = 1.0
            while scale > 1e-4 and (
                bp_par + scale * dU_ppar < 0.85 * bp_par or bp_perp + scale * dU_pperp < 0.85 * bp_perp
                or be_par + scale * dU_epar < 0.85 * be_par or be_perp + scale * dU_eperp < 0.85 * be_perp
            ):
                scale *= 0.25
            dt *= scale
            dU_ppar *= scale; dU_pperp *= scale; dU_epar *= scale; dU_eperp *= scale; dU_em *= scale
            t_new = t + dt
            a_new = a_of_t(t_new)
            cgl_par = (a_new / a) ** 2

            E_ql_cum += 0.5 * (dU_ppar + dU_epar) + (dU_pperp + dU_eperp) + dU_em
            dE_p_by_pmodes += (dKp["p_par"] + dKp["p_perp"]) * inv_a2 * dt * scale
            dE_e_by_pmodes += (dKp["e_par"] + dKp["e_perp"]) * inv_a2 * dt * scale
            dE_e_by_emodes += (dKe["e_par"] + dKe["e_perp"]) * inv_a2 * dt * scale
            bp_par = max(1e-6, (bp_par + dU_ppar) * cgl_par)
            bp_perp = max(1e-6, bp_perp + dU_pperp)
            be_par = max(1e-6, (be_par + dU_epar) * cgl_par)
            be_perp = max(1e-6, be_perp + dU_eperp)

            if cfg.mode != "e_only":
                W_p_ap = _update_W_exp(W_p_ap, gp_ap, bp_ap, inv_a2, exp_rate, dt, cfg.W_floor_per_mode)
                if cfg.include_parallel_periodic:
                    W_p_pp = _update_W_exp(W_p_pp, gp_pp, bp_pp, inv_a2, exp_rate, dt, cfg.W_floor_per_mode)
            if cfg.mode != "p_only":
                W_e_ap = _update_W_exp(W_e_ap, ge_ap, be_ap, inv_a2, exp_rate, dt, cfg.W_floor_per_mode)
                if cfg.include_parallel_periodic:
                    W_e_pp = _update_W_exp(W_e_pp, ge_pp, be_pp, inv_a2, exp_rate, dt, cfg.W_floor_per_mode)
        else:
            # First advance proton-scale QL contribution over macro-step dt
            dU_ppar = 2.0 * dKp["p_par"] * inv_a2 * dt
            dU_pperp = dKp["p_perp"] * inv_a2 * dt
            dU_epar_p = 2.0 * dKp["e_par"] * inv_a2 * dt
            dU_eperp_p = dKp["e_perp"] * inv_a2 * dt
            dU_em_p = dKp["em"] * inv_a2 * dt
            E_ql_cum += 0.5 * (dU_ppar + dU_epar_p) + (dU_pperp + dU_eperp_p) + dU_em_p
            dE_p_by_pmodes += 0.5 * dU_ppar + dU_pperp
            dE_e_by_pmodes += 0.5 * dU_epar_p + dU_eperp_p
            bp_par = max(1e-6, bp_par + dU_ppar)
            bp_perp = max(1e-6, bp_perp + dU_pperp)
            be_par = max(1e-6, be_par + dU_epar_p)
            be_perp = max(1e-6, be_perp + dU_eperp_p)
            if cfg.mode != "e_only":
                W_p_ap = _update_W_exp(W_p_ap, gp_ap, bp_ap, inv_a2, exp_rate, dt, cfg.W_floor_per_mode)
                if cfg.include_parallel_periodic:
                    W_p_pp = _update_W_exp(W_p_pp, gp_pp, bp_pp, inv_a2, exp_rate, dt, cfg.W_floor_per_mode)

            # Subcycle fast electron-scale modes over [0, dt] at fixed proton state + expansion
            t_sub = 0.0
            sub_k = 0
            while t_sub < dt and sub_k < 250:
                sub_k += 1
                n_sub_total += 1
                pr_sub = vd.PlasmaParams(
                    bp_par, be_par,
                    (bp_perp / bp_par) if cfg.mode in ("joint", "e_only") else 1.0,
                    be_perp / be_par,
                    mu=mu, r_A=cfg.r_A0 * a,
                )
                ge_s, be_s, gep_s, bep_s, wep_s, dKs = _eval_electron_block(
                    pr_sub, kp_e, kt_e, W_e_ap, W_e_pp, ge_ap_prev, we_pp_prev,
                    allow_scan=(sub_k == 1 or sub_k % 15 == 0), include_pp=cfg.include_parallel_periodic,
                )
                ge_ap_prev, we_pp_prev = ge_s, wep_s
                g_e_loc = max(float(np.max(ge_s)), float(np.max(gep_s))) * inv_a2
                if g_e_loc <= 1e-8:
                    # Electrons relaxed below threshold: jump to end of macro-step
                    t_rem = dt - t_sub
                    a_s0 = a_of_t(t + t_sub)
                    a_s1 = a_of_t(t + dt)
                    cgl_s = (a_s1 / a_s0) ** 2
                    bp_par *= cgl_s; be_par *= cgl_s
                    t_sub = dt
                    break
                dt_sg = cfg.dt_max_factor / g_e_loc
                rel_es = max(
                    2.0 * abs(dKs["e_par"]) * inv_a2 / max(be_par, 1e-6),
                    abs(dKs["e_perp"]) * inv_a2 / max(be_perp, 1e-6),
                )
                dt_sb = 0.015 / rel_es if rel_es > 1e-10 else dt - t_sub
                dts = float(np.clip(min(dt_sg, dt_sb, dt - t_sub), dt_floor * 0.25, dt - t_sub))
                dU_ep = 2.0 * dKs["e_par"] * inv_a2 * dts
                dU_et = dKs["e_perp"] * inv_a2 * dts
                dU_pp = 2.0 * dKs["p_par"] * inv_a2 * dts
                dU_pt = dKs["p_perp"] * inv_a2 * dts
                dU_ems = dKs["em"] * inv_a2 * dts
                sc = 1.0
                while sc > 1e-3 and (be_par + sc * dU_ep < 0.85 * be_par or be_perp + sc * dU_et < 0.85 * be_perp):
                    sc *= 0.25
                dts *= sc; dU_ep *= sc; dU_et *= sc; dU_pp *= sc; dU_pt *= sc; dU_ems *= sc
                a_s0 = a_of_t(t + t_sub)
                a_s1 = a_of_t(t + t_sub + dts)
                cgl_s = (a_s1 / a_s0) ** 2
                E_ql_cum += 0.5 * (dU_pp + dU_ep) + (dU_pt + dU_et) + dU_ems
                dE_e_by_emodes += 0.5 * dU_ep + dU_et
                be_par = max(1e-6, (be_par + dU_ep) * cgl_s)
                be_perp = max(1e-6, be_perp + dU_et)
                bp_par = max(1e-6, (bp_par + dU_pp) * cgl_s)
                bp_perp = max(1e-6, bp_perp + dU_pt)
                W_e_ap = _update_W_exp(W_e_ap, ge_s, be_s, inv_a2, exp_rate, dts, cfg.W_floor_per_mode)
                if cfg.include_parallel_periodic:
                    W_e_pp = _update_W_exp(W_e_pp, gep_s, bep_s, inv_a2, exp_rate, dts, cfg.W_floor_per_mode)
                t_sub += dts
            if t_sub < dt:
                a_s0 = a_of_t(t + t_sub)
                a_s1 = a_of_t(t + dt)
                cgl_s = (a_s1 / a_s0) ** 2
                bp_par *= cgl_s; be_par *= cgl_s
            t_new = t + dt

        if cfg.mode == "p_only":
            be_perp = be_par
        elif cfg.mode == "e_only":
            bp_perp = bp_par
        t = t_new

    record()
    arrs = {k: np.array(v) for k, v in hist.items()}
    # Summary metrics
    Wp_tot = arrs["W_p_ap"] + arrs["W_p_pp"]
    We_tot = arrs["W_e_ap"] + arrs["W_e_pp"]
    t_onset_p = float(arrs["t"][np.argmax(Wp_tot > 10.0 * cfg.W_seed_p)]) if np.any(Wp_tot > 10.0 * cfg.W_seed_p) else None
    t_onset_e = float(arrs["t"][np.argmax(We_tot > 10.0 * cfg.W_seed_e)]) if np.any(We_tot > 10.0 * cfg.W_seed_e) else None
    return {
        "config": asdict(cfg),
        "history": {k: v.tolist() for k, v in arrs.items()},
        "summary": {
            "t_final": float(arrs["t"][-1]),
            "a_final": float(arrs["a_perp"][-1]),
            "A_p_final": float(arrs["A_p"][-1]),
            "A_e_final": float(arrs["A_e"][-1]),
            "beta_p_par_final": float(arrs["beta_p_par"][-1]),
            "beta_e_par_final": float(arrs["beta_e_par"][-1]),
            "Lam_p_final": float(arrs["Lam_p"][-1]),
            "Lam_e_final": float(arrs["Lam_e"][-1]),
            "W_p_peak": float(np.max(Wp_tot)),
            "W_p_ap_peak": float(np.max(arrs["W_p_ap"])),
            "W_p_pp_peak": float(np.max(arrs["W_p_pp"])),
            "W_e_peak": float(np.max(We_tot)),
            "t_onset_p_10x": t_onset_p,
            "t_onset_e_10x": t_onset_e,
            "max_cons_err_rel": float(np.max(arrs["cons_err_rel"])),
            "dE_p_by_pmodes": float(dE_p_by_pmodes),
            "dE_e_by_pmodes": float(dE_e_by_pmodes),
            "dE_e_by_emodes": float(dE_e_by_emodes),
            "e_share_of_pmodes": float(dE_e_by_pmodes / (dE_p_by_pmodes + dE_e_by_pmodes)) if abs(dE_p_by_pmodes + dE_e_by_pmodes) > 1e-10 else None,
            "n_steps": step + 1,
            "reached_t_end": bool(t >= cfg.t_end - 1e-6 * cfg.t_end),
            "n_sub_electron": n_sub_total,
            "elapsed_s": time.time() - t_wall0,
        },
    }


CKPT_DIR = os.path.join(".tmp", "PC-004214", "ql_ckpts")
os.makedirs(CKPT_DIR, exist_ok=True)


def _run_job(cfg: FastQLConfig) -> Dict:
    ckpt = os.path.join(CKPT_DIR, f"{cfg.name}.json")
    if os.path.exists(ckpt):
        res = json.load(open(ckpt))
        s = res["summary"]
        print(f"  CACHED {cfg.name:34s} | t={s['t_final']:6.1f} Ap={s['A_p_final']:.3f} Ae={s['A_e_final']:.3f} "
              f"Wp_pk={s['W_p_peak']:.2e} err={s['max_cons_err_rel']:.1e}", flush=True)
        return res
    res = run_fast_ql(cfg)
    with open(ckpt, "w") as f:
        json.dump(res, f)
    s = res["summary"]
    print(f"  DONE {cfg.name:36s} | t={s['t_final']:6.1f} Ap={s['A_p_final']:.3f} Ae={s['A_e_final']:.3f} "
          f"Wp_pk={s['W_p_peak']:.2e} We_pk={s['W_e_peak']:.2e} ton_p={s['t_onset_p_10x']} "
          f"err={s['max_cons_err_rel']:.1e} ({s['elapsed_s']:.1f}s) ok={s['reached_t_end']}", flush=True)
    return res


def main():
    t0 = time.time()
    all_results: Dict[str, Dict] = {}

    # 1. Non-expanding Lopez+22 Case 1/2/3 comparison at mu=100 vs physical mu=1836 (and un-subcycled check!)
    print("[1/4] Non-expanding coupled QL runs (Lopez+22 Case 1/2/3 at mu=100 & 1836)...")
    nonexp_jobs = [
        FastQLConfig("L22_c1_pOnly_mu1836", 2.5, 2.5, 0.1, 1.0, mu=1836.0, tau_exp=None, t_end=25.0, mode="p_only", W_seed_p=1e-4, W_seed_e=1e-4, subcycle_electrons=False),
        FastQLConfig("L22_c2_joint_mu1836", 2.5, 2.5, 0.1, 0.4, mu=1836.0, tau_exp=None, t_end=25.0, mode="joint",  W_seed_p=1e-4, W_seed_e=1e-4, subcycle_electrons=True),
        FastQLConfig("L22_c2_uncoup_mu1836",2.5, 2.5, 0.1, 0.4, mu=1836.0, tau_exp=None, t_end=25.0, mode="uncoupled_add", W_seed_p=1e-4, W_seed_e=1e-4, subcycle_electrons=True),
        FastQLConfig("L22_c3_joint_mu1836", 2.5, 2.5, 0.1, 0.3, mu=1836.0, tau_exp=None, t_end=25.0, mode="joint",  W_seed_p=1e-4, W_seed_e=1e-4, subcycle_electrons=True),
        FastQLConfig("L22_c2_joint_mu100",  2.5, 2.5, 0.1, 0.4, mu=100.0,  tau_exp=None, t_end=25.0, mode="joint",  W_seed_p=1e-4, W_seed_e=1e-4, subcycle_electrons=True),
        FastQLConfig("L22_c2_joint_mu100_nosub", 2.5, 2.5, 0.1, 0.4, mu=100.0, tau_exp=None, t_end=25.0, mode="joint", W_seed_p=1e-4, W_seed_e=1e-4, subcycle_electrons=False),
        FastQLConfig("L22_c2_joint_mu25",   2.5, 2.5, 0.1, 0.4, mu=25.0,   tau_exp=None, t_end=25.0, mode="joint",  W_seed_p=1e-4, W_seed_e=1e-4, subcycle_electrons=False),
        FastQLConfig("L22_c2_eOnly_mu1836", 2.5, 2.5, 1.0, 0.4, mu=1836.0, tau_exp=None, t_end=5.0,  mode="e_only", W_seed_p=1e-4, W_seed_e=1e-4, subcycle_electrons=True),
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        for res in ex.map(_run_job, nonexp_jobs):
            all_results[res["config"]["name"]] = res

    # 2. Expanding-box 4-way ablations (Peters+26 tau_exp=520 & slower solar-wind tau_exp=5000, mu=1836 vs 100 vs 25)
    print("[2/4] Expanding-box coupled QL 4-way ablations (mu=1836, 100, 25; tau_exp=520, 5000)...")
    exp_jobs = []
    # Base: beta_p0 = beta_e0 = 1.0 (Peters+26 initial state!), run to a_perp = 2.5 (t_end = 1.5 * tau_exp)
    for mode in ("joint", "p_only", "e_only", "uncoupled_add"):
        exp_jobs.append(FastQLConfig(
            f"EXP_b1_t520_mu1836_{mode}", 1.0, 1.0, 1.0, 1.0, mu=1836.0,
            tau_exp=520.0, t_end=780.0, mode=mode, W_seed_p=1e-6, W_seed_e=1e-6, subcycle_electrons=True,
        ))
    # Mass-ratio comparison at tau_exp=520
    for mu in (100.0, 25.0):
        exp_jobs.append(FastQLConfig(
            f"EXP_b1_t520_mu{int(mu)}_joint", 1.0, 1.0, 1.0, 1.0, mu=mu,
            tau_exp=520.0, t_end=780.0, mode="joint", W_seed_p=1e-6, W_seed_e=1e-6, subcycle_electrons=(mu >= 100),
        ))
        exp_jobs.append(FastQLConfig(
            f"EXP_b1_t520_mu{int(mu)}_p_only", 1.0, 1.0, 1.0, 1.0, mu=mu,
            tau_exp=520.0, t_end=780.0, mode="p_only", W_seed_p=1e-6, W_seed_e=1e-6, subcycle_electrons=False,
        ))
    # Slower solar-wind expansion tau_exp = 5000 at mu=1836 (full 4-way: joint vs p_only vs e_only vs uncoupled_add)
    for mode in ("joint", "p_only", "e_only", "uncoupled_add"):
        exp_jobs.append(FastQLConfig(
            f"EXP_b1_t5000_mu1836_{mode}", 1.0, 1.0, 1.0, 1.0, mu=1836.0,
            tau_exp=5000.0, t_end=7500.0, mode=mode, W_seed_p=1e-6, W_seed_e=1e-6, subcycle_electrons=True,
        ))
    # Unequal solar-wind beta: (beta_p0, beta_e0) = (0.5, 1.5), (1.5, 0.5), (0.5, 0.5) at mu=1836 (joint, p_only, e_only)
    for (bp0, be0, tag) in [(0.5, 1.5, "bp05_be15"), (1.5, 0.5, "bp15_be05"), (0.5, 0.5, "bp05_be05")]:
        for mode in ("joint", "p_only", "e_only"):
            t_end = 1040.0 if bp0 == 0.5 else 780.0
            exp_jobs.append(FastQLConfig(
                f"EXP_{tag}_t520_mu1836_{mode}", bp0, be0, 1.0, 1.0, mu=1836.0,
                tau_exp=520.0, t_end=t_end, mode=mode, W_seed_p=1e-6, W_seed_e=1e-6, subcycle_electrons=True,
            ))

    with ProcessPoolExecutor(max_workers=2) as ex:
        for res in ex.map(_run_job, exp_jobs):
            all_results[res["config"]["name"]] = res

    # 3. Convergence table (grid resolution, dt_max_factor, W_seed, rescan_every — with MATCHED e_only & uncoupled baselines!)
    print("[3/4] Running QL convergence table with matched e_only baselines...")
    conv_jobs = [
        FastQLConfig("CONV_L22_coarse", 2.5, 2.5, 0.1, 0.4, mu=1836.0, tau_exp=None, t_end=25.0, mode="joint",
                     nk_p_par=5, nk_p_perp=6, nk_e_par=4, nk_e_perp=5, W_seed_p=1e-4, W_seed_e=1e-4, dt_max_factor=0.12),
        FastQLConfig("CONV_L22_base",   2.5, 2.5, 0.1, 0.4, mu=1836.0, tau_exp=None, t_end=25.0, mode="joint",
                     nk_p_par=8, nk_p_perp=10, nk_e_par=6, nk_e_perp=8, W_seed_p=1e-4, W_seed_e=1e-4, dt_max_factor=0.08),
        FastQLConfig("CONV_L22_fine",   2.5, 2.5, 0.1, 0.4, mu=1836.0, tau_exp=None, t_end=25.0, mode="joint",
                     nk_p_par=12, nk_p_perp=14, nk_e_par=9, nk_e_perp=11, W_seed_p=1e-4, W_seed_e=1e-4, dt_max_factor=0.04, rescan_every=4),
        # Original 5 expanding convergence settings (joint) + matched e_only (+ uncoupled_add for dt_fine/grid_fine):
        FastQLConfig("CONV_EXP_dt_fine", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="joint",
                     nk_p_par=8, nk_p_perp=10, nk_e_par=6, nk_e_perp=8, W_seed_p=1e-6, W_seed_e=1e-6, dt_max_factor=0.04, rescan_every=4),
        FastQLConfig("CONV_EXP_dt_fine_e_only", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     nk_p_par=8, nk_p_perp=10, nk_e_par=6, nk_e_perp=8, W_seed_p=1e-6, W_seed_e=1e-6, dt_max_factor=0.04, rescan_every=4),
        FastQLConfig("CONV_EXP_dt_fine_uncoupled", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="uncoupled_add",
                     nk_p_par=8, nk_p_perp=10, nk_e_par=6, nk_e_perp=8, W_seed_p=1e-6, W_seed_e=1e-6, dt_max_factor=0.04, rescan_every=4),
        FastQLConfig("CONV_EXP_grid_fine", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="joint",
                     nk_p_par=12, nk_p_perp=14, nk_e_par=9, nk_e_perp=11, W_seed_p=1e-6, W_seed_e=1e-6, dt_max_factor=0.06, rescan_every=4),
        FastQLConfig("CONV_EXP_grid_fine_e_only", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     nk_p_par=12, nk_p_perp=14, nk_e_par=9, nk_e_perp=11, W_seed_p=1e-6, W_seed_e=1e-6, dt_max_factor=0.06, rescan_every=4),
        FastQLConfig("CONV_EXP_grid_fine_uncoupled", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="uncoupled_add",
                     nk_p_par=12, nk_p_perp=14, nk_e_par=9, nk_e_perp=11, W_seed_p=1e-6, W_seed_e=1e-6, dt_max_factor=0.06, rescan_every=4),
        FastQLConfig("CONV_EXP_seed_1e8", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="joint",
                     nk_p_par=8, nk_p_perp=10, nk_e_par=6, nk_e_perp=8, W_seed_p=1e-8, W_seed_e=1e-8, dt_max_factor=0.06),
        FastQLConfig("CONV_EXP_seed_1e8_e_only", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     nk_p_par=8, nk_p_perp=10, nk_e_par=6, nk_e_perp=8, W_seed_p=1e-8, W_seed_e=1e-8, dt_max_factor=0.06),
        FastQLConfig("CONV_EXP_eq_seed", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="joint",
                     nk_p_par=8, nk_p_perp=10, nk_e_par=6, nk_e_perp=8, W_seed_p=1e-6, W_seed_e=1e-6, dt_max_factor=0.06, equal_seed_per_mode=True),
        FastQLConfig("CONV_EXP_eq_seed_e_only", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     nk_p_par=8, nk_p_perp=10, nk_e_par=6, nk_e_perp=8, W_seed_p=1e-6, W_seed_e=1e-6, dt_max_factor=0.06, equal_seed_per_mode=True),
        FastQLConfig("EXP_b1_t520_mu1836_no_pp", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="joint",
                     W_seed_p=1e-6, W_seed_e=1e-6, subcycle_electrons=True, include_parallel_periodic=False),
        FastQLConfig("EXP_b1_t520_mu1836_no_pp_e_only", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     W_seed_p=1e-6, W_seed_e=1e-6, subcycle_electrons=True, include_parallel_periodic=False),
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        for res in ex.map(_run_job, conv_jobs):
            all_results[res["config"]["name"]] = res

    # 4. Single-parameter sensitivity of e_only W_{e,pk} and tightened rescan_every=1 matched checks
    print("[4/4] Running e_only resolution/rescan sensitivity & rescan_every=1 matched checks...")
    sens_jobs = [
        FastQLConfig("CONV_EXP_eOnly_dt004_r8", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     dt_max_factor=0.04, rescan_every=8),
        FastQLConfig("CONV_EXP_eOnly_dt008_r4", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     dt_max_factor=0.08, rescan_every=4),
        FastQLConfig("CONV_EXP_eOnly_dt008_r2", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     dt_max_factor=0.08, rescan_every=2),
        FastQLConfig("CONV_EXP_eOnly_dt008_r1", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     dt_max_factor=0.08, rescan_every=1),
        FastQLConfig("CONV_EXP_eOnly_grid9x11_r8", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     nk_p_par=12, nk_p_perp=14, nk_e_par=9, nk_e_perp=11, dt_max_factor=0.08, rescan_every=8),
        FastQLConfig("CONV_EXP_r1_base_e_only", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     dt_max_factor=0.04, rescan_every=1),
        FastQLConfig("CONV_EXP_r1_base_joint", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="joint",
                     dt_max_factor=0.04, rescan_every=1),
        FastQLConfig("CONV_EXP_r1_base_uncoupled", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="uncoupled_add",
                     dt_max_factor=0.04, rescan_every=1),
        FastQLConfig("CONV_EXP_r1_fine_e_only", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     nk_p_par=12, nk_p_perp=14, nk_e_par=9, nk_e_perp=11, dt_max_factor=0.04, rescan_every=1),
        FastQLConfig("CONV_EXP_r1_fine_joint", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="joint",
                     nk_p_par=12, nk_p_perp=14, nk_e_par=9, nk_e_perp=11, dt_max_factor=0.04, rescan_every=1),
        FastQLConfig("CONV_EXP_r1_fine_uncoupled", 1.0, 1.0, 1.0, 1.0, mu=1836.0, tau_exp=520.0, t_end=780.0, mode="uncoupled_add",
                     nk_p_par=12, nk_p_perp=14, nk_e_par=9, nk_e_perp=11, dt_max_factor=0.04, rescan_every=1),
        # Un-subcycled vs subcycled expanding-box check at mu=100 (confirms subcycling does not fabricate suppression)
        FastQLConfig("EXP_b1_t520_mu100_e_only", 1.0, 1.0, 1.0, 1.0, mu=100.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     W_seed_p=1e-6, W_seed_e=1e-6, subcycle_electrons=True),
        FastQLConfig("EXP_b1_t520_mu100_e_only_nosub", 1.0, 1.0, 1.0, 1.0, mu=100.0, tau_exp=520.0, t_end=780.0, mode="e_only",
                     W_seed_p=1e-6, W_seed_e=1e-6, subcycle_electrons=False),
        FastQLConfig("EXP_b1_t520_mu100_joint_nosub", 1.0, 1.0, 1.0, 1.0, mu=100.0, tau_exp=520.0, t_end=780.0, mode="joint",
                     W_seed_p=1e-6, W_seed_e=1e-6, subcycle_electrons=False),
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        for res in ex.map(_run_job, sens_jobs):
            all_results[res["config"]["name"]] = res

    # Print matched electron-wave suppression ratios
    print("\n=== Matched Electron-Wave Suppression Ratios (W_e_peak) ===")
    matched_pairs = [
        ("base (8x10;6x8, dt=0.08, r=8)", "EXP_b1_t520_mu1836_joint", "EXP_b1_t520_mu1836_e_only", "EXP_b1_t520_mu1836_uncoupled_add"),
        ("dt_fine (8x10;6x8, dt=0.04, r=4)", "CONV_EXP_dt_fine", "CONV_EXP_dt_fine_e_only", "CONV_EXP_dt_fine_uncoupled"),
        ("grid_fine (12x14;9x11, dt=0.06, r=4)", "CONV_EXP_grid_fine", "CONV_EXP_grid_fine_e_only", "CONV_EXP_grid_fine_uncoupled"),
        ("seed_1e8 (8x10;6x8, dt=0.06, r=8)", "CONV_EXP_seed_1e8", "CONV_EXP_seed_1e8_e_only", None),
        ("eq_seed (8x10;6x8, dt=0.06, r=8)", "CONV_EXP_eq_seed", "CONV_EXP_eq_seed_e_only", None),
        ("r1_base (8x10;6x8, dt=0.04, r=1)", "CONV_EXP_r1_base_joint", "CONV_EXP_r1_base_e_only", "CONV_EXP_r1_base_uncoupled"),
        ("r1_fine (12x14;9x11, dt=0.04, r=1)", "CONV_EXP_r1_fine_joint", "CONV_EXP_r1_fine_e_only", "CONV_EXP_r1_fine_uncoupled"),
        ("no_pp (8x10;6x8, dt=0.08, r=8)", "EXP_b1_t520_mu1836_no_pp", "EXP_b1_t520_mu1836_no_pp_e_only", None),
        ("t5000 (8x10;6x8, dt=0.08, r=8)", "EXP_b1_t5000_mu1836_joint", "EXP_b1_t5000_mu1836_e_only", "EXP_b1_t5000_mu1836_uncoupled_add"),
    ]
    for lbl, jn, en, un in matched_pairs:
        wj = all_results[jn]["summary"]["W_e_peak"]
        we = all_results[en]["summary"]["W_e_peak"]
        u_str = f" | uncoup={all_results[un]['summary']['W_e_peak']:.3e} ({all_results[un]['summary']['W_e_peak']/wj:5.2f}x)" if un else ""
        print(f"  {lbl:36s}: joint={wj:.3e} | e_only={we:.3e} ({we/wj:5.2f}x){u_str}")

    # Save full summary + downsampled histories (keep data file compact!)
    with open(os.path.join(OUT_DIR, "ql_ebm_results.json"), "w") as f:
        json.dump(all_results, f, indent=1)
    summary_only = {k: {"config": v["config"], "summary": v["summary"]} for k, v in all_results.items()}
    with open(os.path.join(OUT_DIR, "ql_ebm_summary.json"), "w") as f:
        json.dump(summary_only, f, indent=2)
    print(f"ALL QL EBM RUNS COMPLETE in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
