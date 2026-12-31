"""Reproducible numerical experiments, convergence checks, and figures for PC-011196.

Run with:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py

Outputs (all compact, placed alongside this script):
    results_summary.json
    convergence_tables.json
    fig1_hochberg_audit.png
    fig2_gillespie_and_colored_ou.png
    fig3_mixing_rd_allencahn.png
    fig4_hb_and_soai_phase.png
    fig5_master_feasibility_window.png
"""

from __future__ import annotations

import json
import math
import os
import time

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp
from scipy.stats import norm

import chiral_theory as ct

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# Experiment 1: Exact reproduction & audit of Hochberg et al. (2023) PCCP 25, 31583
# ---------------------------------------------------------------------------

@njit(cache=False)
def _hochberg_em_batch(kd, kmd, ka, kma, k1, km1, Ain, kf,
                       A0, L0, D0, P0, g, xi, dt, n_steps, n_runs, seed):
    np.random.seed(seed)
    sqrt_dt = math.sqrt(dt)
    d_wins = 0
    ee_sum = 0.0
    for _ in range(n_runs):
        A = A0
        L = L0
        D = D0
        P = P0
        for step in range(n_steps):
            # Early exit once strongly saturated in either homochiral branch
            if step >= 500 and (step & 63) == 0:
                if (L + D) > 0.0 and abs(L - D) > 0.95 * (L + D):
                    break
            # 10 independent Wiener increments
            z_aL = np.random.randn() * sqrt_dt
            z_aD = np.random.randn() * sqrt_dt
            z_maL = np.random.randn() * sqrt_dt
            z_maD = np.random.randn() * sqrt_dt
            z_dL = np.random.randn() * sqrt_dt
            z_dD = np.random.randn() * sqrt_dt
            z_mdL = np.random.randn() * sqrt_dt
            z_mdD = np.random.randn() * sqrt_dt
            z_1 = np.random.randn() * sqrt_dt
            z_m1 = np.random.randn() * sqrt_dt

            raL = ka * (1.0 - g) * A * L
            raD = ka * A * D
            rmaL = kma * (1.0 - 2.0 * g) * L * L
            rmaD = kma * D * D
            rdL = kd * A
            rdD = kd * A
            rmdL = kmd * (1.0 - g) * L
            rmdD = kmd * D
            r1 = k1 * L * D
            rm1 = km1 * P

            dA_det = -raL - raD + rmaL + rmaD - rdL - rdD + rmdL + rmdD + kf * (Ain - A)
            dL_det = raL - rmaL + rdL - rmdL - r1 + rm1 - kf * L
            dD_det = raD - rmaD + rdD - rmdD - r1 + rm1 - kf * D
            dP_det = r1 - rm1 - kf * P

            n_aL = xi * raL * z_aL
            n_aD = xi * raD * z_aD
            n_maL = xi * rmaL * z_maL
            n_maD = xi * rmaD * z_maD
            n_dL = xi * rdL * z_dL
            n_dD = xi * rdD * z_dD
            n_mdL = xi * rmdL * z_mdL
            n_mdD = xi * rmdD * z_mdD
            n_1 = xi * r1 * z_1
            n_m1 = xi * rm1 * z_m1

            A = A + dA_det * dt + (-n_aL - n_aD + n_maL + n_maD - n_dL - n_dD + n_mdL + n_mdD)
            L = L + dL_det * dt + (n_aL - n_maL + n_dL - n_mdL - n_1 + n_m1)
            D = D + dD_det * dt + (n_aD - n_maD + n_dD - n_mdD - n_1 + n_m1)
            P = P + dP_det * dt + (n_1 - n_m1)

            if A < 0.0: A = 0.0
            if L < 0.0: L = 0.0
            if D < 0.0: D = 0.0
            if P < 0.0: P = 0.0
        if D > L:
            d_wins += 1
        tot = L + D
        if tot > 0.0:
            ee_sum += (L - D) / tot
    return d_wins, ee_sum / n_runs


def run_hochberg_audit():
    print("[1/6] Running Hochberg et al. (2023) audit & convergence...", flush=True)
    p2 = ct.hochberg_2023_params(2)
    p3 = ct.hochberg_2023_params(3)
    a2 = ct.hochberg_linear_analysis(p2)
    a3 = ct.hochberg_linear_analysis(p3)

    # Controlled reversibility test: Table 2 lowered ka (100->1, kma=1e-3);
    # instead raise kma (1e-3->1e-1, ka=100) so Keq=1e3 WITHOUT slowing ka!
    p3_alt = dict(p2, name="Alt_Keq1e3_high_kma", kma=1e-1)
    a3_alt = ct.hochberg_linear_analysis(p3_alt)

    # Reproduce Table 2 & Table 3 at g = 1e-12 (same ratio invariance checked too!)
    g_test = 1e-12
    ratio_scan = [0.1, 0.25, 0.5, 1.0, 2.0, 3.162, 5.0, 10.0]  # xi / g
    sim_results = {"table2": [], "table3": [], "alt_high_kma": []}
    for key, p, t_end, dt in [("table2", p2, 40.0, 0.02),
                              ("table3", p3, 2500.0, 0.5),
                              ("alt_high_kma", p3_alt, 40.0, 0.02)]:
        ana = ct.hochberg_linear_analysis(p)
        n_steps = int(round(t_end / dt))
        print(f"   EM {key}: n_steps={n_steps}, dt={dt}", flush=True)
        for idx, r in enumerate(ratio_scan):
            xi = r * g_test
            n_runs = 2000
            dw, _ = _hochberg_em_batch(
                p["kd"], p["kmd"], p["ka"], p["kma"], p["k1"], p["km1"],
                p["Ain"], p["kf"], p["A0"], p["L0"], p["D0"], p["P0"],
                g_test, xi, dt, n_steps, n_runs, 1000 + idx * 17 + (100 if key == "table3" else 0)
            )
            pD = dw / n_runs
            se = math.sqrt(pD * (1.0 - pD) / n_runs)
            pD_t0 = float(norm.cdf(ana["t0"]["snr_th_unit"] / r))
            pD_ss = float(norm.cdf(ana["ss"]["snr_th_unit"] / r))
            sim_results[key].append(dict(xi_over_g=r, pD_sim=pD, se=se,
                                         pD_theory_t0=pD_t0, pD_theory_ss=pD_ss,
                                         n_runs=n_runs))

    # Convergence table for Table 2 at xi/g = 1.0 (dt and n_runs, + one finer beyond!)
    conv_dt = []
    for dt in [0.05, 0.02, 0.005, 0.001]:
        n_steps = int(round(30.0 / dt))
        dw, _ = _hochberg_em_batch(
            p2["kd"], p2["kmd"], p2["ka"], p2["kma"], p2["k1"], p2["km1"],
            p2["Ain"], p2["kf"], p2["A0"], p2["L0"], p2["D0"], p2["P0"],
            g_test, g_test, dt, n_steps, 2000, 4242
        )
        pD = dw / 2000.0
        conv_dt.append(dict(dt=dt, t_end=30.0, n_runs=2000, pD=pD,
                            se=math.sqrt(pD * (1.0 - pD) / 2000.0)))

    conv_n = []
    for n_runs in [200, 1000, 4000, 16000]:
        dw, _ = _hochberg_em_batch(
            p2["kd"], p2["kmd"], p2["ka"], p2["kma"], p2["k1"], p2["km1"],
            p2["Ain"], p2["kf"], p2["A0"], p2["L0"], p2["D0"], p2["P0"],
            g_test, 10.0 * g_test, 0.02, 1500, n_runs, 5151
        )
        pD = dw / n_runs
        conv_n.append(dict(dt=0.02, n_runs=n_runs, pD=pD,
                           se=math.sqrt(pD * (1.0 - pD) / n_runs)))

    # Scale-invariance check across g = 1e-8, 1e-10, 1e-12 (safe in float64)
    # vs g = 1e-16 (demonstrates IEEE-754 cancellation in 1 - g!)
    scale_check = {}
    for g_sc_lbl, g_sc in [("1e-8", 1e-8), ("1e-10", 1e-10), ("1e-12", 1e-12), ("1e-16", 1e-16)]:
        dw_sc, _ = _hochberg_em_batch(
            p2["kd"], p2["kmd"], p2["ka"], p2["kma"], p2["k1"], p2["km1"],
            p2["Ain"], p2["kf"], p2["A0"], p2["L0"], p2["D0"], p2["P0"],
            g_sc, g_sc, 0.02, 1500, 2000, 7777
        )
        scale_check[f"pD_g{g_sc_lbl}"] = dw_sc / 2000.0

    # Also test Hochberg Table 2 with true Landau-Lifshitz shared vs independent delta T(t)
    # at V = 1 L, 1e4 L, 1e8 L, 1e14 L (dH_dag = 75 kJ/mol, water)
    ll_audit = []
    for V_L in [1e-3, 1.0, 1e4, 1e8, 1e12, 1e14, 1e16]:
        th = ct.ll_thermal_xi(75.0e3, V_L * 1e-3, T=ct.T_REF, cv=ct.CV_WATER, alpha_th=ct.ALPHA_TH_WATER)
        g_p = ct.g_from_dE(1e-10)
        snr_white_wrong = g_p / th["sigma0_frac"] * a2["ss"]["snr_th_unit"]
        snr_ll_indep = (g_p / th["sigma0_frac"]
                        * (abs(a2["ss"]["h_per_g"]) / a2["ss"]["sig_th_per_xi"])
                        * math.sqrt(1.0 + 1.0 / (a2["ss"]["lam"] * th["tau_T_s"])))
        ll_audit.append(dict(V_L=V_L, L_m=th["L_m"], tau_T_s=th["tau_T_s"],
                             sigma0_frac=th["sigma0_frac"], xi_phys_s12=th["xi_phys_s12"],
                             pD_hochberg_no_tauT=float(norm.cdf(snr_white_wrong)),
                             pD_LL_indep_OU=float(norm.cdf(snr_ll_indep))))

    return dict(analytic_t2=a2, analytic_t3=a3, analytic_alt_high_kma=a3_alt,
                sim_results=sim_results, conv_dt=conv_dt, conv_n=conv_n,
                scale_check=scale_check,
                ll_audit=ll_audit)


# ---------------------------------------------------------------------------
# Experiment 2: Exact Gillespie SSA (CME shot noise) vs Theorem 1
#   (both quenched step & slow linear ramp!) + colored-OU verification
# ---------------------------------------------------------------------------

@njit(cache=False)
def _gillespie_frank_step(ka_V, kma_V, kd, kmd, k1_V, kf, Ain_V,
                          g, n_L0, n_D0, n_A0, n_P0, n_target, n_runs, seed):
    """Exact Gillespie SSA for reversible open-flow Frank model (biased D-favored)."""
    np.random.seed(seed)
    d_wins = 0
    for _ in range(n_runs):
        A = n_A0
        L = n_L0
        D = n_D0
        P = n_P0
        for _step in range(20000000):
            if abs(L - D) >= n_target:
                break
            r1 = ka_V * (1.0 - g) * A * L   # A+L -> 2L
            r2 = ka_V * A * D               # A+D -> 2D
            r3 = kma_V * (1.0 - 2.0 * g) * L * (L - 1) if L >= 2 else 0.0
            r4 = kma_V * D * (D - 1) if D >= 2 else 0.0
            r5 = kd * A                     # A -> L
            r6 = kd * A                     # A -> D
            r7 = kmd * (1.0 - g) * L        # L -> A
            r8 = kmd * D                    # D -> A
            r9 = k1_V * L * D               # L+D -> P
            r10 = kf * Ain_V                # -> A
            r11 = kf * A
            r12 = kf * L
            r13 = kf * D
            r14 = kf * P
            rtot = r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10 + r11 + r12 + r13 + r14
            if rtot <= 0.0:
                break
            u = np.random.random() * rtot
            if u < r1:
                A -= 1; L += 1
            elif u < r1 + r2:
                A -= 1; D += 1
            elif u < r1 + r2 + r3:
                L -= 1; A += 1
            elif u < r1 + r2 + r3 + r4:
                D -= 1; A += 1
            elif u < r1 + r2 + r3 + r4 + r5:
                A -= 1; L += 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6:
                A -= 1; D += 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7:
                L -= 1; A += 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8:
                D -= 1; A += 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9:
                L -= 1; D -= 1; P += 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10:
                A += 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10 + r11:
                A -= 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10 + r11 + r12:
                L -= 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10 + r11 + r12 + r13:
                D -= 1
            else:
                P -= 1
        if D > L:
            d_wins += 1
    return d_wins


@njit(cache=False)
def _pitchfork_sde_batch(lam, r_ramp, u_cub, h, sigma, t_start, t_end, dt, n_runs, seed):
    np.random.seed(seed)
    sqrt_dt = math.sqrt(dt)
    n_steps = int(round((t_end - t_start) / dt))
    wins = 0
    for _ in range(n_runs):
        z = 0.0
        if r_ramp > 0.0:
            # Start in exact stationary OU equilibrium at t_start < 0
            lam0 = r_ramp * t_start
            if lam0 < 0.0:
                z = -h / lam0 + sigma / math.sqrt(-2.0 * lam0) * np.random.randn()
        t = t_start
        for _ in range(n_steps):
            lt = r_ramp * t if r_ramp > 0.0 else lam
            z = z + (lt * z - u_cub * z * z * z + h) * dt + sigma * sqrt_dt * np.random.randn()
            t += dt
        if z > 0.0:
            wins += 1
    return wins


@njit(cache=False)
def _colored_ou_batch(lam, h, sigma0, tau_T, t_end, dt, n_runs, seed):
    np.random.seed(seed)
    c_ou = math.exp(-dt / tau_T)
    s_ou = sigma0 * math.sqrt(1.0 - c_ou * c_ou)
    n_steps = int(round(t_end / dt))
    wins = 0
    var_sum = 0.0
    z_sum = 0.0
    for _ in range(n_runs):
        z = 0.0
        eta = sigma0 * np.random.randn()
        for _ in range(n_steps):
            eta = c_ou * eta + s_ou * np.random.randn()
            z = z + (lam * z + h + eta) * dt
        if z > 0.0:
            wins += 1
        z_sum += z
        var_sum += z * z
    mean_z = z_sum / n_runs
    var_z = var_sum / n_runs - mean_z * mean_z
    return wins, mean_z, var_z


def run_gillespie_and_colored_ou():
    print("[2/6] Running exact Gillespie SSA, slow-ramp SDE, and colored-OU tests...", flush=True)
    # Exact Gillespie SSA on a clean reversible open-flow Frank model:
    # Choose moderate kf, ka, k1 so racemic SS has A ~ 0.1, L=D ~ 0.1, P ~ 0.1 -> fast exact SSA!
    # Choose moderate kf, ka, k1 so racemic SS has A ~ 0.07, L=D ~ 0.17, P ~ 0.29 -> fast exact SSA!
    p = dict(name="SSA_Frank", kd=0.01, kmd=0.005, ka=4.0, kma=0.02,
             k1=1.0, km1=0.0, Ain=1.0, kf=0.1,
             A0=0.1, L0=0.1, D0=0.1, P0=0.1)
    ana = ct.hochberg_linear_analysis(p)
    ss = ana["ss"]
    # Note: at g=0.025, linear-in-g agrees with exact rates to ~1%; km1=0 matches SSA reactions exactly.
    g_ssa = 0.025
    gillespie_rows = []
    for idx, Omega in enumerate([5.0e2, 2.0e3, 8.0e3, 3.2e4, 6.4e4]):
        n_A0 = int(round(ss["A"] * Omega))
        n_L0 = int(round(ss["x"] * Omega))
        n_D0 = n_L0
        n_P0 = int(round(ss["P"] * Omega))
        n_target = max(40, int(round(0.4 * n_L0)))
        n_runs = 2000 if Omega <= 1.0e4 else 1000
        dw = _gillespie_frank_step(
            p["ka"] / Omega, p["kma"] / Omega, p["kd"], p["kmd"],
            p["k1"] / Omega, p["kf"], p["Ain"] * Omega,
            g_ssa, n_L0, n_D0, n_A0, n_P0, n_target, n_runs, 2000 + idx
        )
        pD_sim = dw / n_runs
        se = math.sqrt(pD_sim * (1.0 - pD_sim) / n_runs)
        snr_th = g_ssa * math.sqrt(Omega) * ss["snr_shot_unit"]
        pD_th = float(norm.cdf(snr_th))
        gillespie_rows.append(dict(Omega=Omega, n_L0=n_L0, g=g_ssa, n_runs=n_runs,
                                    lam_ss=ss["lam"], snr_theory=snr_th, pD_theory=pD_th,
                                    pD_sim=pD_sim, se=se))

    # Slow-ramp theorem check (exact Kondepudi-Nelson formula; weak u_cub keeps saturation post-bifurcation)
    ramp_rows = []
    for idx, r_ramp in enumerate([0.04, 0.01, 0.0025]):
        h, sig = 0.08, 0.35
        t_start = -4.0 / math.sqrt(r_ramp)
        t_end = 4.0 / math.sqrt(r_ramp)
        dt = 0.02
        n_runs = 6000
        w = _pitchfork_sde_batch(0.0, r_ramp, 1e-4, h, sig, t_start, t_end, dt, n_runs, 3100 + idx)
        p_sim = w / n_runs
        p_th = ct.p_sel_ramp(h, sig, r_ramp)
        ramp_rows.append(dict(r_ramp=r_ramp, u_cub=1e-4, dt=dt, n_runs=n_runs,
                              p_sim=p_sim, se=math.sqrt(p_sim * (1 - p_sim) / n_runs),
                              p_theory=p_th,
                              snr_theory=h / sig * (4 * math.pi / r_ramp) ** 0.25))

    # Colored-OU theorem check across lam * tau_T in [0.05, 20]
    ou_rows = []
    lam_ou, h_ou, sig0_ou = 0.2, 0.35, 0.5
    for idx, lt in enumerate([0.05, 0.2, 1.0, 5.0, 20.0]):
        tau_T = lt / lam_ou
        t_end = 15.0  # lam*t = 3.0 (finite-t exact formula checked!)
        dt = min(0.005, 0.05 * tau_T)
        n_runs = 6000
        w, mz, vz = _colored_ou_batch(lam_ou, h_ou, sig0_ou, tau_T, t_end, dt, n_runs, 4100 + idx)
        vz_th = ct.var_colored_ou(sig0_ou, lam_ou, tau_T, t_end)
        mz_th = h_ou / lam_ou * math.expm1(lam_ou * t_end)
        p_th = float(norm.cdf(mz_th / math.sqrt(vz_th)))
        p_asymp = float(norm.cdf(ct.snr_colored_ou_asymp(h_ou, sig0_ou, lam_ou, tau_T)))
        p_sim = w / n_runs
        ou_rows.append(dict(lam_tauT=lt, tau_T=tau_T, dt=dt, n_runs=n_runs,
                            p_sim=p_sim, se=math.sqrt(p_sim * (1 - p_sim) / n_runs),
                            p_theory_finite_t=p_th, p_theory_asymp=p_asymp,
                            var_sim=vz, var_theory=vz_th))

    # Convergence check for colored-OU at lam*tau_T = 1.0 over dt
    ou_conv_dt = []
    for dt in [0.05, 0.01, 0.002]:
        w, mz, vz = _colored_ou_batch(0.2, 0.35, 0.5, 5.0, 15.0, dt, 8000, 4900)
        vz_th = ct.var_colored_ou(0.5, 0.2, 5.0, 15.0)
        ou_conv_dt.append(dict(dt=dt, var_sim=vz, var_theory=vz_th,
                               rel_err=(vz - vz_th) / vz_th, p_sim=w / 8000.0))

    return dict(gillespie_rows=gillespie_rows, ramp_rows=ramp_rows,
                ou_rows=ou_rows, ou_conv_dt=ou_conv_dt)


# ---------------------------------------------------------------------------
# Experiment 3: Imperfect mixing (1D/2D reaction-diffusion & M-compartment)
#   + Allen-Cahn bias-driven domain wall velocity check
# ---------------------------------------------------------------------------

@njit(cache=False)
def _rd_1d_linear_batch(M, L, lam, D_eff, h, D_shot, t_end, dt, n_runs, seed):
    np.random.seed(seed)
    dx = L / M
    Vc = dx
    c_diff = D_eff / (dx * dx)
    sig_cell = math.sqrt(D_shot / Vc) * math.sqrt(dt)
    n_steps = int(round(t_end / dt))
    local_wins = 0
    global_wins = 0
    var_local_sum = 0.0
    mean_local_sum = 0.0
    alpha = np.zeros(M)
    anew = np.zeros(M)
    for _ in range(n_runs):
        for j in range(M):
            alpha[j] = 0.0
        for _ in range(n_steps):
            for j in range(M):
                jm = M - 1 if j == 0 else j - 1
                jp = 0 if j == M - 1 else j + 1
                lap = c_diff * (alpha[jm] - 2.0 * alpha[j] + alpha[jp])
                anew[j] = alpha[j] + (lap + lam * alpha[j] + h) * dt + sig_cell * np.random.randn()
            for j in range(M):
                alpha[j] = anew[j]
        gbar = 0.0
        for j in range(M):
            if alpha[j] > 0.0:
                local_wins += 1
            mean_local_sum += alpha[j]
            var_local_sum += alpha[j] * alpha[j]
            gbar += alpha[j]
        if gbar > 0.0:
            global_wins += 1
    tot_loc = n_runs * M
    ml = mean_local_sum / tot_loc
    vl = var_local_sum / tot_loc - ml * ml
    return local_wins / tot_loc, global_wins / n_runs, ml, vl


def _allen_cahn_wall_speed(Nx, L, lam, u, h, D_eff, t_end, dt):
    """Deterministic 1D Allen-Cahn semi-implicit spectral integration to measure wall speed."""
    dx = L / Nx
    x = np.linspace(0.0, L, Nx, endpoint=False)
    alpha0 = math.sqrt(lam / u)
    xi = math.sqrt(D_eff / lam)
    # Two walls symmetrically placed at L/4 and 3L/4 (so periodic BCs hold identically)
    # Inside (L/4, 3L/4) is the minority -alpha0 phase; h > 0 pushes walls inward!
    alpha = alpha0 * (np.tanh((L * 0.25 - x) / (math.sqrt(2.0) * xi))
                      + np.tanh((x - L * 0.75) / (math.sqrt(2.0) * xi)) + 1.0)
    k = 2.0 * np.pi * np.fft.rfftfreq(Nx, d=dx)
    lin_fac = 1.0 / (1.0 + dt * D_eff * k * k)
    n_steps = int(round(t_end / dt))

    def wall_pos(a):
        # Find zero crossing in [0, L/2]
        half = Nx // 2
        sub = a[:half]
        idx = int(np.where((sub[:-1] >= 0) & (sub[1:] < 0))[0][0])
        frac = sub[idx] / (sub[idx] - sub[idx + 1])
        return (idx + frac) * dx

    x0 = wall_pos(alpha)
    t_mid = n_steps // 2
    x_mid = x0
    for s in range(n_steps):
        rhs = alpha + dt * (lam * alpha - u * alpha * alpha * alpha + h)
        alpha = np.fft.irfft(np.fft.rfft(rhs) * lin_fac, n=Nx)
        if s == t_mid:
            x_mid = wall_pos(alpha)
    x1 = wall_pos(alpha)
    v_meas = (x1 - x_mid) / ((n_steps - 1 - t_mid) * dt)
    return v_meas


def run_mixing_and_allencahn():
    print("[3/6] Running 1D reaction-diffusion mixing & Allen-Cahn wall-velocity tests...", flush=True)
    lam, h, D_shot, t_end = 0.2, 0.04, 1.0, 12.0
    L = 20.0
    M = 32
    rd_rows = []
    for idx, D_eff in enumerate([0.05, 0.5, 2.0, 10.0, 40.0]):
        dx = L / M
        dt_stab = 0.2 * dx * dx / max(D_eff, 1e-6)
        dt = min(0.01, dt_stab)
        n_runs = 1500
        ploc, pglo, ml, vl = _rd_1d_linear_batch(M, L, lam, D_eff, h, D_shot, t_end, dt, n_runs, 6100 + idx)
        V_eff = ct.v_eff_periodic_box(lam, D_eff, t_end, L, M, dim=1)
        # Exact theoretical local variance
        var_0 = D_shot / L * math.expm1(2.0 * lam * t_end) / (2.0 * lam)
        vl_th = var_0 * (L / V_eff)
        mu_th = h / lam * math.expm1(lam * t_end)
        ploc_th = float(norm.cdf(mu_th / math.sqrt(vl_th)))
        pglo_th = float(norm.cdf(mu_th / math.sqrt(var_0)))
        rd_rows.append(dict(D_eff=D_eff, Da_mix=lam * L * L / D_eff, dt=dt, M=M,
                            V_eff_m=V_eff, V_eff_over_L=V_eff / L,
                            p_local_sim=ploc, p_local_th=ploc_th,
                            p_global_sim=pglo, p_global_th=pglo_th,
                            var_sim=vl, var_th=vl_th))

    # Grid & dt convergence for RD at D_eff = 2.0 (continuum comparison too!)
    rd_conv = []
    for M_c in [16, 32, 64, 128]:
        dx = L / M_c
        dt = min(0.005, 0.2 * dx * dx / 2.0)
        V_eff_c = ct.v_eff_periodic_box(lam, 2.0, t_end, L, M_c, dim=1)
        rd_conv.append(dict(M=M_c, dx=dx, dt=dt, V_eff_m=V_eff_c))
    # Continuum unbounded limit:
    V_eff_inf = ct.v_eff_continuum(2.0, t_end, dim=1)

    # Allen-Cahn wall velocity verification + convergence in Nx & dt
    lam_ac, u_ac, D_ac, h_ac, L_ac = 1.0, 1.0, 1.0, 0.02, 60.0
    v_th = ct.allen_cahn_wall_velocity(h_ac, lam_ac, u_ac, D_ac)
    ac_conv = []
    for Nx, dt in [(128, 0.05), (256, 0.02), (512, 0.005), (1024, 0.002)]:
        vm = _allen_cahn_wall_speed(Nx, L_ac, lam_ac, u_ac, h_ac, D_ac, 80.0, dt)
        ac_conv.append(dict(Nx=Nx, dt=dt, v_meas=vm, v_theory=v_th, rel_err=(vm - v_th) / v_th))
    # Bias sweep (t_end = 80 keeps walls well separated: max travel 0.106*80 = 8.5 < L/4 = 15)
    ac_bias = []
    for hh in [0.005, 0.01, 0.02, 0.05]:
        vm = _allen_cahn_wall_speed(512, L_ac, lam_ac, u_ac, hh, D_ac, 80.0, 0.005)
        vt = ct.allen_cahn_wall_velocity(hh, lam_ac, u_ac, D_ac)
        ac_bias.append(dict(h=hh, v_meas=vm, v_theory=vt, rel_err=(vm - vt) / vt))

    return dict(rd_rows=rd_rows, rd_conv=rd_conv, V_eff_continuum_1D=V_eff_inf,
                ac_conv=ac_conv, ac_bias=ac_bias)


# ---------------------------------------------------------------------------
# Experiment 4: Soai reaction (Trapp 2020 measured parameters) + Gillespie SSA
# ---------------------------------------------------------------------------

@njit(cache=False)
def _soai_solve_mRmS(R_tot, S_tot, K_hom, K_het):
    C = R_tot + S_tot
    a_q = 4.0 * K_hom + 2.0 * K_het
    m0 = (-2.0 + math.sqrt(4.0 + 4.0 * a_q * C)) / (2.0 * a_q)
    mR = m0 * (R_tot / (0.5 * C)) if C > 0.0 else 0.0
    mS = m0 * (S_tot / (0.5 * C)) if C > 0.0 else 0.0
    for _ in range(12):
        f1 = mR * (1.0 + 2.0 * K_hom * mR + K_het * mS) - R_tot
        f2 = mS * (1.0 + 2.0 * K_hom * mS + K_het * mR) - S_tot
        if abs(f1) + abs(f2) < 1e-13 * max(C, 1e-12):
            break
        j11 = 1.0 + 4.0 * K_hom * mR + K_het * mS
        j12 = K_het * mR
        j21 = K_het * mS
        j22 = 1.0 + 4.0 * K_hom * mS + K_het * mR
        det = j11 * j22 - j12 * j21
        mR = max(mR - (j22 * f1 - j12 * f2) / det, 0.0)
        mS = max(mS - (-j21 * f1 + j11 * f2) / det, 0.0)
    return mR, mS


@njit(cache=False)
def _gillespie_soai_ml2(Omega, K_hom, K_het, k_cat, A, Z, C_prod, k0_bg, g, n_runs, seed):
    np.random.seed(seed)
    N0 = int(round(C_prod * Omega))
    m0, _ = _soai_solve_mRmS(0.5 * C_prod, 0.5 * C_prod, K_hom, K_het)
    kf = (k_cat * A * Z * (2.0 * K_hom * m0 * m0) + k0_bg * A * Z) / C_prod
    r_wins = 0
    for _ in range(n_runs):
        nR = N0 // 2
        nS = N0 - nR
        for _step in range(5000000):
            ntot = nR + nS
            if ntot <= 0 or abs(nR - nS) >= int(0.35 * ntot):
                break
            mR, mS = _soai_solve_mRmS(nR / Omega, nS / Omega, K_hom, K_het)
            r1 = k_cat * (1.0 + 0.5 * g) * A * Z * (K_hom * mR * mR) * Omega
            r2 = k_cat * (1.0 - 0.5 * g) * A * Z * (K_hom * mS * mS) * Omega
            r3 = 0.5 * k0_bg * A * Z * Omega
            r5 = kf * nR
            r6 = kf * nS
            rtot = r1 + r2 + 2.0 * r3 + r5 + r6
            u = np.random.random() * rtot
            if u < r1 + r3:
                nR += 1
            elif u < r1 + r2 + 2.0 * r3:
                nS += 1
            elif u < r1 + r2 + 2.0 * r3 + r5:
                nR -= 1
            else:
                nS -= 1
        if nR > nS:
            r_wins += 1
    return r_wins / n_runs


def run_soai_analysis():
    print("[4/6] Running Soai ML2 analysis (Trapp 2020 calibrated) + Gillespie SSA...", flush=True)
    soai_rows = []
    for ratio in [2.0, 4.0, 10.0]:
        for dE_label, dE in [("pved_low_1e-11", 1e-11),
                             ("pved_high_1e-10", 1e-10),
                             ("soai_exp_1e-5", 1e-5)]:
            res = ct.soai_ml2_analyze(K_het_over_hom=ratio, g=ct.g_from_dE(dE))
            res["dE_label"] = dE_label
            res["dE_J_mol"] = dE
            soai_rows.append(res)

    # Exact Gillespie SSA check of open-flow Soai ML2 (R=2, Omega=8e6 -> N0=16000)
    s2 = [r for r in soai_rows if r["K_het_over_hom"] == 2.0 and r["dE_label"] == "pved_high_1e-10"][0]
    h_u = 0.5 * s2["r_cat_tot"] / 0.002
    sig_open_u = math.sqrt(2.0 * (s2["r_cat_tot"] + s2["r_bg"]) / (0.002 ** 2))
    snr_open_u = h_u / sig_open_u * math.sqrt(2.0 / s2["lam_ee"])
    soai_ssa = []
    for idx, g_t in enumerate([0.01, 0.02, 0.032]):
        p_ssa = _gillespie_soai_ml2(8e6, s2["K_hom"], s2["K_het"], s2["k_cat"],
                                    0.025, 0.040, 0.002, 1e-6, g_t, 1200, 300 + idx)
        se = math.sqrt(p_ssa * (1.0 - p_ssa) / 1200.0)
        snr_th = g_t * math.sqrt(8e6) * snr_open_u
        soai_ssa.append(dict(Omega=8e6, N0=16000, g=g_t, n_runs=1200,
                             snr_theory=snr_th, pR_sim=p_ssa, se=se,
                             pR_theory=float(norm.cdf(snr_th))))
    return soai_rows, soai_ssa


# ---------------------------------------------------------------------------
# Experiment 5: Higgs-Blackmond (2025) 1-comp & 2-comp with Yu 2024 + Deng 2024
#   + Steen 2013 racemization + direct Monte Carlo verification of 2-comp shot noise!
# ---------------------------------------------------------------------------

@njit(cache=False)
def _gillespie_hb_cstr(Omega, C0, phi, k1b, k2b, khomo, R, K, g,
                       nA0, nL0, nD0, nLL0, nDD0, n_target_diff, n_runs, seed):
    np.random.seed(seed)
    k1f, k2f = K * k1b, K * k2b
    khet = R * khomo
    k1b_O, k2b_O = k1b / Omega, k2b / Omega
    k1f_O, k2f_O = k1f / Omega, k2f / Omega
    kh_O, khet_O = khomo / Omega, khet / Omega
    r_in = 0.5 * phi * C0 * Omega
    l_wins = 0
    for _ in range(n_runs):
        A, L, D, LL, DD = nA0, nL0, nD0, nLL0, nDD0
        for _step in range(15000000):
            if abs(L - D) >= n_target_diff and abs(LL - DD) >= max(20, n_target_diff // 2):
                break
            r1 = (1.0 - g) * (k1b_O * LL + k2b_O * DD) * L
            r2 = (k2b_O * LL + k1b_O * DD) * D
            r3 = (k1f_O * LL + k2f_O * DD) * A
            r4 = (k2f_O * LL + k1f_O * DD) * A
            r5 = kh_O * L * (L - 1) if L >= 2 else 0.0
            r6 = kh_O * D * (D - 1) if D >= 2 else 0.0
            r7 = 2.0 * khet_O * L * D
            r8 = r_in
            r9 = r_in
            r10 = phi * A
            r11 = phi * L
            r12 = phi * D
            r13 = phi * LL
            r14 = phi * DD
            rtot = r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10 + r11 + r12 + r13 + r14
            u = np.random.random() * rtot
            if u < r1: A += 1; L -= 1
            elif u < r1 + r2: A += 1; D -= 1
            elif u < r1 + r2 + r3: A -= 1; L += 1
            elif u < r1 + r2 + r3 + r4: A -= 1; D += 1
            elif u < r1 + r2 + r3 + r4 + r5: L -= 2; LL += 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6: D -= 2; DD += 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7: L -= 1; D -= 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8: L += 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9: D += 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10: A -= 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10 + r11: L -= 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10 + r11 + r12: D -= 1
            elif u < r1 + r2 + r3 + r4 + r5 + r6 + r7 + r8 + r9 + r10 + r11 + r12 + r13: LL -= 1
            else: DD -= 1
        if L + 2 * LL > D + 2 * DD:
            l_wins += 1
    return l_wins / n_runs


@njit(cache=False)
def _comp2_exact_rk4(eps_m, R, chi):
    """Exact adaptive-step RK4 integration of Compartment 2 ODE:
    dL/dt = -2*L^2 - 2*R*L*D, dD/dt = -2*D^2 - 2*R*L*D, dLL/dt = L^2, dDD/dt = D^2
    until remaining monomer L+D reaches target = 1 - chi (or 1e-7 for chi=1).
    Returns (eps_d_new, hom_moles_per_monomer)."""
    if abs(eps_m) < 1e-12:
        s = 1.0 - chi
        Gp = (1.0 + R) * (1.0 - (s ** (2.0 / (1.0 + R)) if s > 0.0 else 0.0)) / chi
        return Gp * eps_m, chi / (2.0 * (1.0 + R))
    L = 0.5 * (1.0 + eps_m)
    D = 0.5 * (1.0 - eps_m)
    LL = 0.0
    DD = 0.0
    target = 1e-7 if chi >= 1.0 - 1e-12 else (1.0 - chi)
    for _ in range(50000):
        u = L + D
        if u <= target:
            break
        # Natural timescale dt ~ 0.01 / ((1+R)*u), capped to land cleanly on target
        rate_u = 2.0 * (L * L + D * D + 2.0 * R * L * D)
        dt = min(0.01 / ((1.0 + R) * u), (u - target) / rate_u)
        # RK4 step
        k1L = -2.0 * L * L - 2.0 * R * L * D
        k1D = -2.0 * D * D - 2.0 * R * L * D
        k1LL = L * L
        k1DD = D * D

        Lm = L + 0.5 * dt * k1L
        Dm = D + 0.5 * dt * k1D
        k2L = -2.0 * Lm * Lm - 2.0 * R * Lm * Dm
        k2D = -2.0 * Dm * Dm - 2.0 * R * Lm * Dm
        k2LL = Lm * Lm
        k2DD = Dm * Dm

        Lm = L + 0.5 * dt * k2L
        Dm = D + 0.5 * dt * k2D
        k3L = -2.0 * Lm * Lm - 2.0 * R * Lm * Dm
        k3D = -2.0 * Dm * Dm - 2.0 * R * Lm * Dm
        k3LL = Lm * Lm
        k3DD = Dm * Dm

        Le = L + dt * k3L
        De = D + dt * k3D
        k4L = -2.0 * Le * Le - 2.0 * R * Le * De
        k4D = -2.0 * De * De - 2.0 * R * Le * De
        k4LL = Le * Le
        k4DD = De * De

        L += (dt / 6.0) * (k1L + 2.0 * k2L + 2.0 * k3L + k4L)
        D += (dt / 6.0) * (k1D + 2.0 * k2D + 2.0 * k3D + k4D)
        LL += (dt / 6.0) * (k1LL + 2.0 * k2LL + 2.0 * k3LL + k4LL)
        DD += (dt / 6.0) * (k1DD + 2.0 * k2DD + 2.0 * k3DD + k4DD)
        if abs((L + D) - target) <= 1e-11:
            break
    return (LL - DD) / (LL + DD), (LL + DD)


@njit(cache=False)
def _hb2_mc_pairing_check_kernel(rng, N_m, R, chi, eps_m, fixed_init, n_runs):
    n_rem = int(round((1.0 - chi) * N_m))
    eps_d_sum = 0.0
    eps_d_sq = 0.0
    for _ in range(n_runs):
        if fixed_init:
            nL = int(round(0.5 * (1.0 + eps_m) * N_m))
            nD = N_m - nL
        else:
            pL = 0.5 * (1.0 + eps_m)
            nL = rng.binomial(N_m, pL)
            nD = N_m - nL
        nLL = 0
        nDD = 0
        while nL + nD > n_rem and nL + nD >= 2:
            wLL = 0.5 * nL * (nL - 1)
            wDD = 0.5 * nD * (nD - 1)
            whet = R * nL * nD
            wtot = wLL + wDD + whet
            if wtot <= 0.0:
                break
            u = rng.random() * wtot
            if u < wLL:
                nL -= 2
                nLL += 1
            elif u < wLL + wDD:
                nD -= 2
                nDD += 1
            else:
                nL -= 1
                nD -= 1
        if nLL + nDD > 0:
            ed = (nLL - nDD) / (nLL + nDD)
        else:
            ed = 0.0
        eps_d_sum += ed
        eps_d_sq += ed * ed
    m = eps_d_sum / n_runs
    v = eps_d_sq / n_runs - m * m
    return m, v


def _hb2_mc_pairing_check(N_m, R, chi, eps_m, fixed_init, n_runs, seed):
    """Exact Monte Carlo verification of Compartment 2 Z2 conservation at conversion chi in (0, 1]
    (using NumPy Generator.binomial inside Numba to avoid legacy Numba binomial bias)."""
    return _hb2_mc_pairing_check_kernel(np.random.default_rng(seed), N_m, R, chi, eps_m, fixed_init, n_runs)


@njit(cache=False)
def _hb2_mc_full_cycle_kernel(rng, N_mon, N_dim, k1b_C, k2b_C, k_bg, R, tau_eff, chi, g,
                              n_cycles, n_runs):
    gamma0 = k_bg + 0.5 * (k1b_C + k2b_C)
    t1 = tau_eff / gamma0
    f = chi * N_mon * math.exp(-tau_eff) / (2.0 * (1.0 + R) * N_dim)
    p_ret = 1.0 - f
    wins = 0
    for _ in range(n_runs):
        nLL = N_dim // 2
        nDD = N_dim - nLL
        for _cyc in range(n_cycles):
            tot_dim = nLL + nDD
            if tot_dim <= 0:
                break
            frac_LL = nLL / tot_dim
            frac_DD = nDD / tot_dim
            gamL = (1.0 - g) * (k_bg + k1b_C * frac_LL + k2b_C * frac_DD)
            gamD = (k_bg + k2b_C * frac_LL + k1b_C * frac_DD)
            pL = 0.5 * math.exp(-gamL * t1)
            pD = 0.5 * math.exp(-gamD * t1)
            # Exact unbiased trinomial draw via NumPy Generator.binomial
            nL = rng.binomial(N_mon, pL)
            pD_cond = pD / (1.0 - pL) if pL < 1.0 else 0.0
            if pD_cond > 1.0:
                pD_cond = 1.0
            nD = rng.binomial(N_mon - nL, pD_cond)
            n_rem = int(round((1.0 - chi) * (nL + nD)))
            nLL_new = 0
            nDD_new = 0
            while nL + nD > n_rem and nL + nD >= 2:
                wLL = 0.5 * nL * (nL - 1)
                wDD = 0.5 * nD * (nD - 1)
                whet = R * nL * nD
                wtot = wLL + wDD + whet
                if wtot <= 0.0:
                    break
                u = rng.random() * wtot
                if u < wLL:
                    nL -= 2
                    nLL_new += 1
                elif u < wLL + wDD:
                    nD -= 2
                    nDD_new += 1
                else:
                    nL -= 1
                    nD -= 1
            nLL_ret = rng.binomial(nLL, p_ret)
            nDD_ret = rng.binomial(nDD, p_ret)
            nLL = nLL_ret + nLL_new
            nDD = nDD_ret + nDD_new
            if abs(nLL - nDD) > 0.6 * (nLL + nDD):
                break
        if nLL > nDD:
            wins += 1
    return wins / n_runs


def _hb2_mc_full_cycle(N_mon, N_dim, k1b_C, k2b_C, k_bg, R, tau_eff, chi, g,
                       n_cycles, n_runs, seed):
    """End-to-end molecule-by-molecule MC of the mass-balanced catalyst-retaining
    two-compartment cycle (using unbiased NumPy Generator.binomial inside Numba)."""
    return _hb2_mc_full_cycle_kernel(
        np.random.default_rng(seed), N_mon, N_dim, k1b_C, k2b_C, k_bg, R, tau_eff, chi, g, n_cycles, n_runs
    )


@njit(cache=False)
def _hb2_mc_full_cycle_krac_kernel(rng, N_mon, N_dim, k1b_C, k2b_C, k_bg, k_rac, R, tau_eff, chi, g,
                                   n_cycles, n_runs, init_ee=0.0):
    gamma0 = k_bg + 0.5 * (k1b_C + k2b_C)
    t1 = tau_eff / gamma0
    f = chi * N_mon * math.exp(-tau_eff) / (2.0 * (1.0 + R) * N_dim)
    p_ret = 1.0 - f
    wins = 0
    ee_end_sum = 0.0
    nLL0 = int(round(0.5 * (1.0 + init_ee) * N_dim))
    nDD0 = N_dim - nLL0
    for _ in range(n_runs):
        nLL = nLL0
        nDD = nDD0
        for _cyc in range(n_cycles):
            tot_dim = nLL + nDD
            if tot_dim <= 0:
                break
            frac_LL = nLL / tot_dim
            frac_DD = nDD / tot_dim
            gamL = (1.0 - g) * (k_bg + k1b_C * frac_LL + k2b_C * frac_DD)
            gamD = (k_bg + k2b_C * frac_LL + k1b_C * frac_DD)
            gam_bar = 0.5 * (gamL + gamD)
            dgam = 0.5 * (gamD - gamL)
            mu = math.hypot(dgam, k_rac)
            if mu * t1 < 1e-12:
                pL = 0.5 * math.exp(-gamL * t1)
                pD = 0.5 * math.exp(-gamD * t1)
            else:
                e_plus = math.exp(-(gam_bar + k_rac - mu) * t1)
                e_m2 = math.exp(-2.0 * mu * t1)
                aL = (k_rac + dgam) / mu
                aD = (k_rac - dgam) / mu
                pL = 0.25 * e_plus * ((1.0 + aL) + e_m2 * (1.0 - aL))
                pD = 0.25 * e_plus * ((1.0 + aD) + e_m2 * (1.0 - aD))
            nL = rng.binomial(N_mon, pL)
            pD_cond = pD / (1.0 - pL) if pL < 1.0 else 0.0
            if pD_cond > 1.0:
                pD_cond = 1.0
            nD = rng.binomial(N_mon - nL, pD_cond)
            n_rem = int(round((1.0 - chi) * (nL + nD)))
            nLL_new = 0
            nDD_new = 0
            while nL + nD > n_rem and nL + nD >= 2:
                wLL = 0.5 * nL * (nL - 1)
                wDD = 0.5 * nD * (nD - 1)
                whet = R * nL * nD
                wtot = wLL + wDD + whet
                if wtot <= 0.0:
                    break
                u = rng.random() * wtot
                if u < wLL:
                    nL -= 2
                    nLL_new += 1
                elif u < wLL + wDD:
                    nD -= 2
                    nDD_new += 1
                else:
                    nL -= 1
                    nD -= 1
            nLL_ret = rng.binomial(nLL, p_ret)
            nDD_ret = rng.binomial(nDD, p_ret)
            nLL = nLL_ret + nLL_new
            nDD = nDD_ret + nDD_new
            if init_ee == 0.0 and abs(nLL - nDD) > 0.6 * (nLL + nDD):
                break
        if nLL > nDD:
            wins += 1
        if nLL + nDD > 0:
            ee_end_sum += (nLL - nDD) / (nLL + nDD)
    return wins / n_runs, ee_end_sum / n_runs


def _hb2_mc_full_cycle_krac(N_mon, N_dim, k1b_C, k2b_C, k_bg, k_rac, R, tau_eff, chi, g,
                            n_cycles, n_runs, seed, init_ee=0.0):
    """End-to-end molecule-by-molecule MC of the mass-balanced catalyst-retaining cycle
    WITH exact Compartment 1 monomer racemization k_rac >= 0 (2-state CTMC survival/flip
    probabilities pL, pD in overflow-safe form; unbiased NumPy Generator.binomial)."""
    return _hb2_mc_full_cycle_krac_kernel(
        np.random.default_rng(seed), N_mon, N_dim, k1b_C, k2b_C, k_bg, k_rac, R, tau_eff, chi, g,
        n_cycles, n_runs, init_ee
    )


@njit(cache=False)
def _hb2_rev_comp1_ssa_kernel(rng, N_mon, N_dim, kb_bg_v, kb_1_v, kb_2_v, PL0_v, K_rac_v,
                              k_rem_v, t1_v, R_v, chi_v, n_cycles, n_runs, init_ee):
    """Exact discrete-molecule Gillespie SSA of mechanistic reversible Compartment 1
    (L/D + PL <-> pyr + PM from pyr(0)=PM(0)=0, optional in-situ pyr sink k_rem) coupled
    to Compartment 2 stochastic pairing and mass-balanced catalyst retention."""
    Omega = N_mon / 0.10
    ee_sum = 0.0
    ee_sq = 0.0
    nLL_init = int(round(0.5 * N_dim * (1.0 + init_ee)))
    for _ in range(n_runs):
        nLL = nLL_init
        nDD = N_dim - nLL
        for _c in range(n_cycles):
            n_cur = nLL + nDD
            if n_cur <= 0:
                break
            LL_c = 0.10 * (nLL / n_cur)
            DD_c = 0.10 * (nDD / n_cur)
            kLb = kb_bg_v + kb_1_v * LL_c + kb_2_v * DD_c
            kDb = kb_bg_v + kb_2_v * LL_c + kb_1_v * DD_c
            rLb = kLb * PL0_v
            rDb = kDb * PL0_v
            cLf = (kLb / (2.0 * K_rac_v)) / Omega
            cDf = (kDb / (2.0 * K_rac_v)) / Omega
            nL = rng.binomial(N_mon, 0.5)
            nD = N_mon - nL
            n_pyr = 0
            n_PM = 0
            t = 0.0
            while t < t1_v:
                a1 = rLb * nL
                a2 = rDb * nD
                a3 = cLf * n_pyr * n_PM
                a4 = cDf * n_pyr * n_PM
                a5 = k_rem_v * n_pyr
                atot = a1 + a2 + a3 + a4 + a5
                if atot <= 0.0:
                    break
                u1 = rng.random()
                if u1 <= 0.0:
                    u1 = 1e-16
                dt = -math.log(u1) / atot
                if t + dt >= t1_v:
                    break
                t += dt
                u2 = rng.random() * atot
                if u2 < a1:
                    nL -= 1; n_pyr += 1; n_PM += 1
                elif u2 < a1 + a2:
                    nD -= 1; n_pyr += 1; n_PM += 1
                elif u2 < a1 + a2 + a3:
                    nL += 1; n_pyr -= 1; n_PM -= 1
                elif u2 < a1 + a2 + a3 + a4:
                    nD += 1; n_pyr -= 1; n_PM -= 1
                else:
                    n_pyr -= 1
            n_surv = nL + nD
            n_pairs = int(round(0.5 * chi_v * n_surv))
            new_LL = 0
            new_DD = 0
            for _p in range(n_pairs):
                if nL + nD < 2:
                    break
                wLL = 0.5 * nL * (nL - 1)
                wDD = 0.5 * nD * (nD - 1)
                wLD = R_v * nL * nD
                wtot = wLL + wDD + wLD
                if wtot <= 0.0:
                    break
                u = rng.random() * wtot
                if u < wLL:
                    nL -= 2; new_LL += 1
                elif u < wLL + wDD:
                    nD -= 2; new_DD += 1
                else:
                    nL -= 1; nD -= 1
            n_new = new_LL + new_DD
            n_ret = N_dim - n_new
            if n_ret <= 0:
                nLL = new_LL; nDD = new_DD
            else:
                p_ret = min(1.0, n_ret / n_cur)
                nLL = rng.binomial(nLL, p_ret) + new_LL
                nDD = rng.binomial(nDD, p_ret) + new_DD
        ee = (nLL - nDD) / (nLL + nDD)
        ee_sum += ee
        ee_sq += ee * ee
    mean = ee_sum / n_runs
    se = math.sqrt(max(0.0, ee_sq / n_runs - mean * mean) / n_runs)
    return mean, se


def _hb2_rev_comp1_ssa(N_mon, N_dim, kb_bg_v, kb_1_v, kb_2_v, PL0_v, K_rac_v, k_rem_v,
                       t1_v, R_v, chi_v, n_cycles, n_runs, init_ee, seed):
    return _hb2_rev_comp1_ssa_kernel(
        np.random.default_rng(seed), N_mon, N_dim, kb_bg_v, kb_1_v, kb_2_v, PL0_v, K_rac_v,
        k_rem_v, t1_v, R_v, chi_v, n_cycles, n_runs, init_ee
    )


@njit(cache=False)
def _hb2_discrete_cycle_mc(rho, beta_g, sig_cyc, n_cycles, n_runs, seed):
    np.random.seed(seed)
    wins = 0
    for _ in range(n_runs):
        eps = 0.0
        for _ in range(n_cycles):
            eps = rho * eps + beta_g + sig_cyc * np.random.randn()
            if eps > 0.99: eps = 0.99
            elif eps < -0.99: eps = -0.99
        if eps > 0.0:
            wins += 1
    return wins / n_runs


def run_hb_analysis():
    print("[5/6] Running Higgs-Blackmond (2025) 1-comp & mass-balanced 2-comp analysis...", flush=True)
    from scipy.optimize import brentq
    yu = ct.yu_2024_transamination_params()
    dg = ct.deng_2024_ligation_params()
    st = ct.steen_2013_racemization_params()
    pp = yu["catalysts"]["LL-Pro-Pro"]
    pv = yu["catalysts"]["LL-Pro-Val"]
    khomo_25 = dg["rows"]["pD7.5_25C"]["k_homo"]
    khomo_5 = dg["rows"]["pD9.5_5C"]["k_homo"]

    # 1. Verify exact s_c = 3 universality Theorem for 1-comp destructive CSTR (k_bg = 0, K -> 0)
    sc_theorem = []
    for R in [1.27, 2.13, 3.0, 4.0]:
        for K in [1e-2, 1e-3, 1e-4, 1e-5]:
            sc, phi_opt = ct.hb_cstr_sc(R, K, pp["k1b"], khomo_25, C0=0.1, k_bg=0.0, k_rac=0.0)
            sc_theorem.append(dict(R=R, K=K, s_c=sc, phi_opt=phi_opt))

    # 2. 1-comp destructive CSTR: NO k_bg vs WITH measured k_bg (Yu 2024 Table 2 entry 1)
    cstr_cases = []
    for label, k_bg, k_rac, K, C0, dE in [
        ("PP_Deng25_nobg_K1e-4_0.1M_1e-10", 0.0, 0.0, 1e-4, 0.1, 1e-10),
        ("PP_Deng25_nobg_K1e-4_0.1M_AlaPVED", 0.0, 0.0, 1e-4, 0.1, ct.PVED_BENCHMARKS["alanine_quack2022"]),
        ("PP_Deng25_nobg_aqRac_K1e-4_0.1M_1e-10", 0.0, st["k_Glx_aq_s"], 1e-4, 0.1, 1e-10),
        ("PP_Deng25_nobg_sedRac_K1e-4_0.1M_1e-10", 0.0, st["k_Ala_sed_s"], 1e-4, 0.1, 1e-10),
        ("PP_Deng25_nobg_sedRac_K1e-4_0.01M_1e-10", 0.0, st["k_Ala_sed_s"], 1e-4, 0.01, 1e-10),
        ("PP_Deng25_withbg_K1e-4_0.1M_1e-10", yu["k_bg"], 0.0, 1e-4, 0.1, 1e-10),
        ("PP_Deng25_withbg_K1e-4_1.0M_1e-10", yu["k_bg"], 0.0, 1e-4, 1.0, 1e-10),
        ("PP_Deng25_withbg_K1e-4_3.0M_1e-10", yu["k_bg"], 0.0, 1e-4, 3.0, 1e-10),
        ("PP_Deng25_withbg_K1e-4_5.0M_1e-10", yu["k_bg"], 0.0, 1e-4, 5.0, 1e-10),
        ("PP_Deng25_withbg_PLrac_0.1M_1e-10", yu["k_bg"], yu["k_rac_cat"], 1e-4, 0.1, 1e-10),
    ]:
        best = None
        for phi in np.geomspace(1e-5, 5e-1, 120) * C0 * khomo_25:
            m = ct.hb_cstr_analyze(C0, phi, pp["k1b"], pp["k2b"], khomo_25,
                                   R=1.27, K=K, k_bg=k_bg, k_rac=k_rac, g=ct.g_from_dE(dE))
            if m is not None and (best is None or m["Vmin_L"] < best["Vmin_L"]):
                best = m
        cstr_cases.append(dict(label=label, k_bg=k_bg, k_rac=k_rac, K=K, C0=C0, dE=dE,
                               breaks=(best is not None), result=best))

    # Find exact minimum C0 for PP + Deng25 WITH measured k_bg to break symmetry at K=1e-4
    C0_min_with_bg = None
    for C0_try in np.geomspace(1.0, 10.0, 90):
        found = False
        for phi in np.geomspace(1e-3, 1e-1, 40) * C0_try * khomo_25:
            if ct.hb_cstr_analyze(C0_try, phi, pp["k1b"], pp["k2b"], khomo_25,
                                  R=1.27, K=1e-4, k_bg=yu["k_bg"], k_rac=0.0) is not None:
                found = True
                break
        if found:
            C0_min_with_bg = float(C0_try)
            break

    # 3. Mass-balanced 2-compartment cycling HB WITH MEASURED k_bg!
    # 3a. Show why strict full replacement (f=1, C_dim = C_hom_new) fails at C_mon=0.10 M
    f1_full_replace = {}
    for chi_val in [1.0, 0.94]:
        C_dim_01 = chi_val * 0.10 * math.exp(-1.0) / (2.0 * 2.27)
        r01 = ct.hb_2comp_exact_cycle(0.10, C_dim_01, pp["k1b"], pp["k2b"], yu["k_bg"],
                                      khomo_25, 1.27, 1.0, k_rac=st["k_Ala_sed_s"],
                                      chi=chi_val, g=ct.g_from_dE(1e-10))
        def _f1_rho(C_mon_try):
            Cd = chi_val * C_mon_try * math.exp(-1.0) / (2.0 * 2.27)
            return ct.hb_2comp_exact_cycle(C_mon_try, Cd, pp["k1b"], pp["k2b"], yu["k_bg"],
                                            khomo_25, 1.27, 1.0, k_rac=st["k_Ala_sed_s"],
                                            chi=chi_val, g=ct.g_from_dE(1e-10))["rho"] - 1.0
        c_min = float(brentq(_f1_rho, 0.10, 5.0))
        f1_full_replace[f"chi_{chi_val:.2f}"] = dict(
            C_dim_at_010M=C_dim_01, rho_at_010M=r01["rho"], amplifies_at_010M=r01["amplifies"],
            C_mon_min_M=c_min, C_dim_min_M=chi_val * c_min * math.exp(-1.0) / (2.0 * 2.27),
        )

    # 3b. Monte Carlo check of Compartment 2 Z2 conservation at BOTH chi=1.00 and chi=0.94
    mc_pairing = []
    for chi_val in [1.0, 0.94]:
        for idx, (R_val, N_m) in enumerate([(1.0, 2000), (1.27, 2000), (2.13, 2000), (3.0, 2000), (4.0, 2000)]):
            s = 1.0 - chi_val
            Gp = (1.0 + R_val) * (1.0 - (s ** (2.0 / (1.0 + R_val)) if s > 0 else 0.0)) / chi_val
            if s > 0.0:
                if abs(R_val - 3.0) < 1e-8:
                    Vv = -0.5 * N_m * s * math.log(s)
                else:
                    Vv = (2.0 * N_m / (3.0 - R_val)) * (s - s ** (4.0 / (1.0 + R_val)))
                N_hom = chi_val * N_m / (2.0 * (1.0 + R_val))
                v_cond_th = Vv / (4.0 * N_hom * N_hom)
            else:
                v_cond_th = 0.0
            N_fix = 400 if chi_val == 1.0 else N_m
            _, v_cond = _hb2_mc_pairing_check(N_fix, R_val, chi_val, 0.0, True, 8000, 8000 + int(100 * chi_val) + idx)
            _, v_bin = _hb2_mc_pairing_check(N_m, R_val, chi_val, 0.0, False, 8000, 8100 + int(100 * chi_val) + idx)
            v_formula = (Gp ** 2) / N_m + v_cond_th
            m1, _ = _hb2_mc_pairing_check(4000, R_val, chi_val, 0.02, False, 4000, 8200 + int(100 * chi_val) + idx)
            mc_pairing.append(dict(
                chi=chi_val, R=R_val, N_m=N_m,
                var_cond_mc=v_cond, var_cond_formula=v_cond_th,
                var_mc_binom=v_bin, var_formula_binom=v_formula,
                rel_err=(v_bin - v_formula) / v_formula,
                G_slope_mc=m1 / 0.02, G_slope_formula=Gp,
            ))

    # 3c. End-to-end molecule-by-molecule MC verification of the mass-balanced cycle!
    mc_full_cycle = []
    k1b_C = pp["k1b"] * 0.10
    k2b_C = pp["k2b"] * 0.10
    for chi_val in [1.0, 0.94]:
        ref = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                      khomo_25, 1.27, 1.0, k_rac=0.0, k_rac_dim=0.0,
                                      chi=chi_val, g=1.0, include_bleed_noise=True)
        N_mol = 2000
        # For N_mon = N_dim = N_mol, V_eff = N_mol / (0.10 * N_A) so sig_cyc = sig_cyc_unit * sqrt(0.10 / N_mol)
        sig_N = ref["sig_cyc_unit"] * math.sqrt(0.10 / N_mol)
        for idx, snr_t in enumerate([0.5, 1.0, 2.0]):
            g_t = snr_t * sig_N / (ref["beta_cyc"] * math.sqrt((ref["rho"] + 1.0) / (ref["rho"] - 1.0)))
            p_mc = _hb2_mc_full_cycle(N_mol, N_mol, k1b_C, k2b_C, yu["k_bg"], 1.27, 1.0,
                                      chi_val, g_t, 250, 2500, 8500 + int(100 * chi_val) + idx)
            se = math.sqrt(p_mc * (1.0 - p_mc) / 2500.0)
            p_th = float(norm.cdf(snr_t))
            mc_full_cycle.append(dict(chi=chi_val, N_mol=N_mol, snr_target=snr_t, g_test=g_t,
                                      rho=ref["rho"], f=ref["f"], p_mc=p_mc, se=se, p_th=p_th))

    # 3d. Full mass-balanced 2-compartment table across chi in {1.0, 0.94}, catalysts, R, PVED biases
    comp2_cases = []
    for chi_val in [1.0, 0.94]:
        for cat_name, cat in [("LL-Pro-Pro", pp), ("LL-Pro-Val", pv)]:
            for R_label, R_val, kh in [("Deng25C_R1.27", 1.27, khomo_25),
                                       ("Deng5C_R2.13", 2.13, khomo_5),
                                       ("DengValVal_R3.0", 3.0, khomo_5),
                                       ("DengMax_R4.0", 4.0, khomo_5)]:
                for dE_label, dE in [("Ala_6e-13", ct.PVED_BENCHMARKS["alanine_quack2022"]),
                                     ("PVED_1e-11", 1e-11),
                                     ("PVED_1e-10", 1e-10)]:
                    res = ct.hb_2comp_exact_cycle(
                        C_mon=0.10, C_dim=0.10, k1b=cat["k1b"], k2b=cat["k2b"],
                        k_bg=yu["k_bg"], khomo=kh, R=R_val, tau_eff=1.0,
                        k_rac=st["k_Ala_sed_s"], k_rac_dim=st["k_Ala_sed_s"],
                        chi=chi_val, g=ct.g_from_dE(dE), D_eff=ct.D_MOL_WATER,
                        include_bleed_noise=True,
                    )
                    res_nb = ct.hb_2comp_exact_cycle(
                        C_mon=0.10, C_dim=0.10, k1b=cat["k1b"], k2b=cat["k2b"],
                        k_bg=yu["k_bg"], khomo=kh, R=R_val, tau_eff=1.0,
                        k_rac=st["k_Ala_sed_s"], k_rac_dim=st["k_Ala_sed_s"],
                        chi=chi_val, g=ct.g_from_dE(dE), D_eff=ct.D_MOL_WATER,
                        include_bleed_noise=False,
                    )
                    res.update(catalyst=cat_name, R_label=R_label, R=R_val,
                               dE_label=dE_label, dE_J_mol=dE,
                               Vmin_no_bleed_L=res_nb.get("Vmin_L"),
                               D_req_no_bleed_m2_s=res_nb.get("D_req_m2_s"))
                    if res["amplifies"]:
                        res["Vmax_turb_1e6_L"] = 1e3 * ct.v_eff_continuum(1e-6, res["t_sat_s"], dim=3)
                        res["Vmax_turb_1e4_L"] = 1e3 * ct.v_eff_continuum(1e-4, res["t_sat_s"], dim=3)
                    comp2_cases.append(res)

    # 3e. Pure 2nd-order self-ligation time sensitivity (chi=0.94, C2=C_surv/f=0.483 M in V2=f*V)
    k_tot_25 = khomo_25 * 2.27
    f_94 = 0.94 * 0.10 * math.exp(-1.0) / (2.0 * 2.27 * 0.10)
    C2_94 = 0.10 * math.exp(-1.0) / f_94
    t2_2nd_s = 0.94 / (0.06 * k_tot_25 * C2_94)
    comp2_2nd_order_check = ct.hb_2comp_exact_cycle(
        0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25, 1.27, 1.0,
        k_rac=st["k_Ala_sed_s"], k_rac_dim=st["k_Ala_sed_s"],
        chi=0.94, g=ct.g_from_dE(1e-10), include_bleed_noise=True, t2_override_s=t2_2nd_s
    )
    comp2_2nd_order_check["C2_M"] = C2_94
    comp2_2nd_order_check["t2_2nd_d"] = t2_2nd_s / 86400.0

    # 3f. Racemization sweep (both monomer-only and joint monomer+dimer racemization)
    rac_sweep = []
    for mode, dim_coupled in [("monomer_only", False), ("monomer_and_dimer", True)]:
        for R_val, kh in [(1.27, khomo_25), (2.13, khomo_5)]:
            for k_rac in np.geomspace(1e-14, 3e-5, 32):
                kd = float(k_rac) if dim_coupled else 0.0
                r = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"],
                                            yu["k_bg"], kh, R_val, 1.0,
                                            k_rac=float(k_rac), k_rac_dim=kd,
                                            chi=1.0, g=ct.g_from_dE(1e-10))
                rac_sweep.append(dict(mode=mode, R=R_val, k_rac=float(k_rac),
                                      amplifies=r["amplifies"], rho=r["rho"],
                                      Vmin_L=r.get("Vmin_L"), t_sat_s=r.get("t_sat_s")))

    # 3g. Verify discrete-cycle exact SNR formula via AR(1) Monte Carlo at mass-balanced rho
    base = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                   khomo_25, 1.27, 1.0, k_rac=0.0, k_rac_dim=0.0,
                                   chi=1.0, g=ct.g_from_dE(1e-10))
    cyc_mc = []
    for idx, snr_t in enumerate([0.2, 0.5, 1.0, 1.5, 2.326, 3.0]):
        sig = 1.0e-3
        beta_g = snr_t * sig / math.sqrt((base["rho"] + 1.0) / (base["rho"] - 1.0))
        p_sim = _hb2_discrete_cycle_mc(base["rho"], beta_g, sig, 350, 8000, 9100 + idx)
        p_th = float(norm.cdf(snr_t))
        cyc_mc.append(dict(snr_target=snr_t, rho=base["rho"], p_sim=p_sim,
                           se=math.sqrt(p_sim * (1 - p_sim) / 8000.0), p_th=p_th))

    # 3h. tau_eff sweep for both chi=1.00 and chi=0.94 (LL-Pro-Pro, R=1.27, C_mon=C_dim=0.10 M)
    tau_sweep = []
    for chi_val in [1.0, 0.94]:
        for tau_eff in [0.7, 0.8, 0.85, 1.0, 1.5, 2.0]:
            r = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                        khomo_25, 1.27, tau_eff,
                                        k_rac=st["k_Ala_sed_s"], k_rac_dim=st["k_Ala_sed_s"],
                                        chi=chi_val, g=ct.g_from_dE(1e-10))
            r["tau_eff"] = tau_eff
            if r["amplifies"]:
                r11 = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                              khomo_25, 1.27, tau_eff,
                                              k_rac=st["k_Ala_sed_s"], k_rac_dim=st["k_Ala_sed_s"],
                                              chi=chi_val, g=ct.g_from_dE(1e-11))
                rala = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                               khomo_25, 1.27, tau_eff,
                                               k_rac=st["k_Ala_sed_s"], k_rac_dim=st["k_Ala_sed_s"],
                                               chi=chi_val, g=ct.g_from_dE(ct.PVED_BENCHMARKS["alanine_quack2022"]))
                r["Vmin_1e11_L"] = r11["Vmin_L"]
                r["t_sat_1e11_s"] = r11["t_sat_s"]
                r["Vmax_mol_1e11_L"] = r11["Vmax_mix_L"]
                r["Vmin_Ala_L"] = rala["Vmin_L"]
                r["t_sat_Ala_s"] = rala["t_sat_s"]
                r["Vmax_mol_Ala_L"] = rala["Vmax_mix_L"]
                r["Vmax_turb_1e6_L"] = 1e3 * ct.v_eff_continuum(1e-6, r["t_sat_s"], dim=3)
            tau_sweep.append(r)

    # 3i. Exact critical racemization rates (monomer-only, dimer-only, and joint) for chi=1.00 and 0.94
    k_rac_max = {}
    for chi_val in [1.0, 0.94]:
        k_rac_max[f"chi_{chi_val:.2f}"] = {}
        for R_val, kh in [(1.27, khomo_25), (2.13, khomo_5), (3.0, khomo_5), (4.0, khomo_5)]:
            def _f_mon(lr):
                return ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                                kh, R_val, 1.0, k_rac=10**lr, k_rac_dim=0.0,
                                                chi=chi_val)["rho"] - 1.0
            def _f_dim(lr):
                return ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                                kh, R_val, 1.0, k_rac=0.0, k_rac_dim=10**lr,
                                                chi=chi_val)["rho"] - 1.0
            def _f_both(lr):
                return ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                                kh, R_val, 1.0, k_rac=10**lr, k_rac_dim=10**lr,
                                                chi=chi_val)["rho"] - 1.0
            k_rac_max[f"chi_{chi_val:.2f}"][f"R={R_val}"] = dict(
                k_mon_max=float(10 ** brentq(_f_mon, -12, -3)),
                k_dim_max=float(10 ** brentq(_f_dim, -12, -3)),
                k_both_max=float(10 ** brentq(_f_both, -12, -3)),
            )

    # 3j. Thermal-barrier sensitivity table at R=1.27, tau_eff=1.0, 1e-10 J/mol
    thermal_barrier_sweep = []
    for chi_val in [1.0, 0.94]:
        for dH_kJ in [25.0, 50.0, 75.0, 120.0]:
            rt = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                         khomo_25, 1.27, 1.0,
                                         k_rac=st["k_Ala_sed_s"], k_rac_dim=st["k_Ala_sed_s"],
                                         chi=chi_val, g=ct.g_from_dE(1e-10), dH_dag=dH_kJ * 1e3)
            thermal_barrier_sweep.append(dict(
                chi=chi_val, dH_kJ_mol=dH_kJ, Vmin_L=rt["Vmin_L"],
                xi_LL=rt["xi_LL_at_Vmin"], xi_max_99=rt["xi_max_99"],
                lam_tauT=rt["lam_eff"] * rt["tau_T_at_Vmin"],
                snr_th_LL=rt["snr_th_LL_at_Vmin"],
            ))

    # 3k. Exact nonlinear fixed points, full nonlinear saturation trajectories, & fixed-bleed self-amplification
    def _comp1_nl(eps_d, k1b_v, k2b_v, kbg_v, Cdim_v, tau_v, krac_v):
        gam0 = kbg_v + 0.5 * (k1b_v + k2b_v) * Cdim_v
        t1_v = tau_v / gam0
        dgam = 0.5 * (k2b_v - k1b_v) * Cdim_v * eps_d
        mu = math.hypot(dgam, krac_v)
        if mu * t1_v < 1e-12:
            return dgam * t1_v, math.exp(-gam0 * t1_v)
        ch = math.cosh(mu * t1_v)
        sh = math.sinh(mu * t1_v)
        ps = math.exp(-(gam0 + krac_v) * t1_v) * (ch + (krac_v / mu) * sh)
        return (dgam / mu) * sh / (ch + (krac_v / mu) * sh), ps

    nonlinear_fixed_points = []
    for chi_val in [1.0, 0.94]:
        for R_val, kh in [(1.27, khomo_25), (2.13, khomo_5), (3.0, khomo_5), (4.0, khomo_5)]:
            r_lin = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], kh,
                                            R_val, 1.0, k_rac=st["k_Ala_sed_s"],
                                            k_rac_dim=st["k_Ala_sed_s"], chi=chi_val,
                                            g=ct.g_from_dE(1e-10))
            dim_dec = math.exp(-2.0 * st["k_Ala_sed_s"] * r_lin["t_cyc_s"])
            eps_fp = 0.5
            for _ in range(800):
                em, ps = _comp1_nl(eps_fp, pp["k1b"], pp["k2b"], yu["k_bg"], 0.10, 1.0, st["k_Ala_sed_s"])
                ed_new, hom_m = _comp2_exact_rk4(em, R_val, chi_val)
                f_n = 0.10 * ps * hom_m / 0.10
                eps_next = (1.0 - f_n) * dim_dec * eps_fp + f_n * ed_new
                if abs(eps_next - eps_fp) < 1e-11:
                    eps_fp = eps_next
                    break
                eps_fp = eps_next
            # Exact nonlinear trajectory from eps_rms to 0.50 and 0.90*eps_fp
            eps0 = r_lin["beta_cyc"] * ct.g_from_dE(1e-10) / (r_lin["rho"] - 1.0) / ct.Z_99
            eps = eps0
            n_to_05 = None
            n_to_90fp = None
            for n_step in range(1, 5000):
                if abs(eps) < 1e-4:
                    eps = r_lin["rho"] * eps
                else:
                    em_s, ps_s = _comp1_nl(eps, pp["k1b"], pp["k2b"], yu["k_bg"], 0.10, 1.0, st["k_Ala_sed_s"])
                    ed_s, hom_s = _comp2_exact_rk4(em_s, R_val, chi_val)
                    f_s = 0.10 * ps_s * hom_s / 0.10
                    eps = (1.0 - f_s) * dim_dec * eps + f_s * ed_s
                if n_to_05 is None and eps >= 0.50:
                    n_to_05 = n_step
                if n_to_90fp is None and eps >= 0.90 * eps_fp:
                    n_to_90fp = n_step
                    break
            # Fixed-bleed fraction f0 self-amplification
            f0 = r_lin["f"]
            Cd = 0.10
            eps_fb = eps_fp
            for _ in range(800):
                em_f, ps_f = _comp1_nl(eps_fb, pp["k1b"], pp["k2b"], yu["k_bg"], Cd, 1.0, st["k_Ala_sed_s"])
                ed_f, hom_f = _comp2_exact_rk4(em_f, R_val, chi_val)
                C_new = 0.10 * ps_f * hom_f
                Cd_next = (1.0 - f0) * Cd + C_new
                eps_next = ((1.0 - f0) * Cd * dim_dec * eps_fb + C_new * ed_f) / Cd_next
                if abs(Cd_next - Cd) < 1e-11 and abs(eps_next - eps_fb) < 1e-11:
                    Cd, eps_fb = Cd_next, eps_next
                    break
                Cd, eps_fb = Cd_next, eps_next
            nonlinear_fixed_points.append(dict(
                chi=chi_val, R=R_val, eps_d_star=eps_fp, eps_m_star=em,
                C_hom_new_star_M=0.10 * ps * hom_m,
                n_sat_linear=r_lin["n_sat"], n_sat_nl_05=n_to_05,
                n_sat_nl_90fp=n_to_90fp,
                t_sat_nl_90fp_yr=(n_to_90fp * r_lin["t_cyc_s"] / ct.YR_S) if n_to_90fp else None,
                fixed_bleed_C_dim_star_M=Cd, fixed_bleed_eps_d_star=eps_fb,
            ))

    # 3l. Unseparated heterodimer (LD+DL) residual catalytic activity cutoff
    heterodimer_activity_cutoffs = []
    k_cat_avg = 0.5 * (pp["k1b"] + pp["k2b"])
    for chi_val in [1.0, 0.94]:
        for R_val, kh in [(1.27, khomo_25), (2.13, khomo_5), (3.0, khomo_5), (4.0, khomo_5)]:
            def _f_het(alpha):
                kbg_eff = yu["k_bg"] + alpha * k_cat_avg * R_val * 0.10
                return ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], kbg_eff, kh,
                                                R_val, 1.0, k_rac=st["k_Ala_sed_s"],
                                                k_rac_dim=st["k_Ala_sed_s"], chi=chi_val)["rho"] - 1.0
            a_max = float(brentq(_f_het, 0.0, 5.0))
            r10 = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"],
                                          yu["k_bg"] + 0.10 * k_cat_avg * R_val * 0.10, kh,
                                          R_val, 1.0, k_rac=st["k_Ala_sed_s"],
                                          k_rac_dim=st["k_Ala_sed_s"], chi=chi_val,
                                          g=ct.g_from_dE(1e-10))
            heterodimer_activity_cutoffs.append(dict(
                chi=chi_val, R=R_val, C_het_M=0.10 * R_val,
                alpha_het_max=a_max,
                rho_at_10pct=r10["rho"], Vmin_at_10pct_L=r10.get("Vmin_L"),
            ))

    # 3m. Discrete-cycle 1D and 3D Fourier mixing verification vs continuous-time V_eff
    r_ref = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                    1.27, 1.0, k_rac=st["k_Ala_sed_s"],
                                    k_rac_dim=st["k_Ala_sed_s"], chi=1.0, g=ct.g_from_dE(1e-10))
    N_sat_i = int(round(r_ref["n_sat"]))
    t_sat_i = N_sat_i * r_ref["t_cyc_s"]
    L_mix = 20.0
    w0_d = (r_ref["rho"] ** (2 * N_sat_i) - 1.0) / (r_ref["rho"] ** 2 - 1.0)
    # 1D (M=256)
    q1 = np.arange(256)
    mu1 = 2.0 * (ct.D_MOL_WATER / ((L_mix / 256) ** 2)) * (1.0 - np.cos(2.0 * np.pi * q1 / 256))
    g1 = r_ref["rho"] * np.exp(-mu1 * r_ref["t_cyc_s"])
    w1 = np.where(np.abs(g1 - 1.0) > 1e-8, (g1 ** (2 * N_sat_i) - 1.0) / (g1 * g1 - 1.0), float(N_sat_i))
    V_disc_1D = L_mix / float(np.sum(w1 / w0_d))
    V_cont_1D = ct.v_eff_periodic_box(r_ref["lam_eff"], ct.D_MOL_WATER, t_sat_i, L_mix, 256, dim=1)
    # 3D (M=32^3)
    q3 = np.arange(32)
    l3 = 2.0 * (ct.D_MOL_WATER / ((L_mix / 32) ** 2)) * (1.0 - np.cos(2.0 * np.pi * q3 / 32))
    mu3 = (l3[:, None, None] + l3[None, :, None] + l3[None, None, :]).ravel()
    g3 = r_ref["rho"] * np.exp(-mu3 * r_ref["t_cyc_s"])
    w3 = np.where(np.abs(g3 - 1.0) > 1e-8, (g3 ** (2 * N_sat_i) - 1.0) / (g3 * g3 - 1.0), float(N_sat_i))
    V_disc_3D_L = 1e3 * (L_mix ** 3) / float(np.sum(w3 / w0_d))
    V_cont_3D_L = 1e3 * ct.v_eff_periodic_box(r_ref["lam_eff"], ct.D_MOL_WATER, t_sat_i, L_mix, 32, dim=3)
    discrete_cycle_mixing_check = dict(
        L_m=L_mix, N_sat=N_sat_i,
        V_disc_1D_m=V_disc_1D, V_cont_1D_m=V_cont_1D,
        rel_diff_1D=(V_disc_1D - V_cont_1D) / V_cont_1D,
        V_disc_3D_L=V_disc_3D_L, V_cont_3D_L=V_cont_3D_L,
        rel_diff_3D=(V_disc_3D_L - V_cont_3D_L) / V_cont_3D_L,
    )

    # 3n. Direct 14-reaction Gillespie SSA check of 2D eigenvector projection in HB 1-comp CSTR
    k1b_s, k2b_s, kh_s, R_s, K_s, C0_s = 1.0, 10.0, 1.0, 1.27, 1e-4, 1.0
    best_s = max([m for phi_try in np.geomspace(1e-4, 0.5, 80)
                  if (m := ct.hb_cstr_analyze(C0_s, float(phi_try), k1b_s, k2b_s, kh_s, R_s, K_s, g=1.0)) is not None],
                 key=lambda m: m["lam"])
    Om_s = 12800.0
    nA_s, nL_s, nLL_s = int(round(best_s["A"] * Om_s)), int(round(best_s["x"] * Om_s)), int(round(best_s["h"] * Om_s))
    hb_cstr_gillespie_ssa = []
    for idx, g_t in enumerate([0.01, 0.02, 0.04]):
        p_ssa = _gillespie_hb_cstr(Om_s, C0_s, best_s["phi"], k1b_s, k2b_s, kh_s, R_s, K_s, g_t,
                                   nA_s, nL_s, nL_s, nLL_s, nLL_s, int(0.45 * nL_s), 1200, 400 + idx)
        se = math.sqrt(p_ssa * (1.0 - p_ssa) / 1200.0)
        snr_th = g_t * math.sqrt(Om_s) * best_s["snr_shot_unit"]
        hb_cstr_gillespie_ssa.append(dict(
            Omega=Om_s, nL0=nL_s, nLL0=nLL_s, g=g_t, n_runs=1200,
            snr_theory=snr_th, pL_sim=p_ssa, se=se, pL_theory=float(norm.cdf(snr_th)),
        ))

    # 3o. Initial-condition (Binomial pool & startup-from-zero) and monomer-dilution checks
    g10_ref = ct.g_from_dE(1e-10)
    init_cond_checks = {}
    for chi_val in [1.0, 0.94]:
        r_ss = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                       1.27, 1.0, k_rac=st["k_Ala_sed_s"],
                                       k_rac_dim=st["k_Ala_sed_s"], chi=chi_val, g=g10_ref)
        var_dyn = (r_ss["sig_cyc_unit"] ** 2) / (r_ss["rho"] ** 2 - 1.0)
        fac_bin = 1.0 + (1.0 / 0.10) / var_dyn
        Vmin_bin = r_ss["Vmin_L"] * fac_bin
        Dreq_bin = (Vmin_bin * 1e-3) ** (2.0 / 3.0) / (8.0 * math.pi * r_ss["t_sat_s"])
        # Exact linear mean/variance propagation starting from C_dim(0) = 0 under fixed bleed f0
        f0 = r_ss["f"]
        C_new = f0 * 0.10
        s = 1.0 - chi_val
        Gp = 2.27 * (1.0 - (s ** (2.0 / 2.27) if s > 0.0 else 0.0)) / chi_val
        C_surv = 0.10 * math.exp(-1.0)
        v_lig = ((2.0 / (3.0 - 1.27)) * (s - s ** (4.0 / 2.27)) * (2.27 ** 2) / (chi_val * chi_val * C_surv)) if s > 0.0 else 0.0
        v_m = math.exp(1.0) / 0.10
        C_n, mu_D, var_D = 0.0, 0.0, 0.0
        for _ in range(700):
            if C_n > 0.0:
                gam0_n = yu["k_bg"] + 0.5 * (pp["k1b"] + pp["k2b"]) * C_n
                Fp_n = 0.5 * (pp["k2b"] - pp["k1b"]) * C_n / gam0_n
                rho_D = (1.0 - f0) + (C_new / C_n) * Gp * Fp_n
            else:
                rho_D = 0.0
            mu_D = rho_D * mu_D + C_new * Gp * 0.5
            var_D = (rho_D ** 2) * var_D + (C_new ** 2) * (Gp * Gp * v_m + v_lig) + f0 * (1.0 - f0) * C_n
            C_n = (1.0 - f0) * C_n + C_new
        snr_st = mu_D / math.sqrt(var_D)
        Vmin_st = (ct.Z_99 / (g10_ref * snr_st)) ** 2 / ct.N_A
        # Exact minimum retained C_dim at [PL]=0.10 M
        def _f_cdim(cd):
            return ct.hb_2comp_exact_cycle(0.10, cd, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                            1.27, 1.0, k_rac=st["k_Ala_sed_s"],
                                            k_rac_dim=st["k_Ala_sed_s"], chi=chi_val)["rho"] - 1.0
        C_dim_min = float(brentq(_f_cdim, 0.01, 0.10))
        init_cond_checks[f"chi_{chi_val:.2f}"] = dict(
            Vmin_eps0_L=r_ss["Vmin_L"],
            Vmin_binom_init_L=Vmin_bin, D_req_binom_init=Dreq_bin, binom_factor=fac_bin,
            Vmin_startup_zero_L=Vmin_st, startup_factor=Vmin_st / r_ss["Vmin_L"],
            Vmax_mol_L=r_ss["Vmax_mix_L"], C_dim_min_M=C_dim_min,
        )

    dilute_monomer_sweep = []
    for C_mon_v in [0.10, 0.05, 0.02, 0.01, 0.005]:
        rd = ct.hb_2comp_exact_cycle(C_mon_v, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                     1.27, 1.0, k_rac=st["k_Ala_sed_s"],
                                     k_rac_dim=st["k_Ala_sed_s"], chi=0.94, g=g10_ref)
        dilute_monomer_sweep.append(dict(
            C_mon_M=C_mon_v, f=rd["f"], rho=rd["rho"], t_sat_yr=rd["t_sat_s"] / ct.YR_S,
            Vmin_L=rd["Vmin_L"], Vmax_mol_L=rd["Vmax_mix_L"], D_req_m2_s=rd["D_req_m2_s"],
        ))

    # 3p. Measured temperature phase window (Deng pD 7.5 at 5C, 25C, 60C + Steen k_rac(T))
    temp_window_pD75 = []
    for key in ["pD7.5_5C", "pD7.5_25C", "pD7.5_60C"]:
        row = dg["rows"][key]
        T_K = row["T_C"] + 273.15
        st_T = ct.steen_2013_racemization_params(T_K)
        g_T = ct.g_from_dE(1e-10, T=T_K)
        arr_c1 = math.exp(-(75.0e3 / ct.R_GAS) * (1.0 / T_K - 1.0 / 298.15))
        rt = ct.hb_2comp_exact_cycle(
            0.10, 0.10, pp["k1b"] * arr_c1, pp["k2b"] * arr_c1, yu["k_bg"] * arr_c1,
            row["k_homo"], row["s"], tau_eff=1.0,
            k_rac=st_T["k_Ala_sed_s"], k_rac_dim=st_T["k_Ala_sed_s"],
            chi=row["yield_f"], g=g_T, t2_override_s=row["t_d"] * 86400.0,
        )
        temp_window_pD75.append(dict(
            label=key, T_C=row["T_C"], R=row["s"], chi=row["yield_f"], t2_d=row["t_d"],
            k_rac_T=st_T["k_Ala_sed_s"], g_T=g_T, f=rt["f"], rho=rt["rho"],
            t_cyc_d=rt["t_cyc_s"] / 86400.0, t_sat_yr=rt["t_sat_s"] / ct.YR_S,
            Vmin_L=rt["Vmin_L"], Vmax_mol_L=rt["Vmax_mix_L"], D_req_m2_s=rt["D_req_m2_s"],
        ))

    # 3q. Pathway-specific TS-PVED audit (ground_state vs ts_k2b-only vs Comp 2 ligation-only)
    gam0_25 = yu["k_bg"] + 0.5 * (pp["k1b"] + pp["k2b"]) * 0.10
    frac_k2b = (0.5 * pp["k2b"] * 0.10) / gam0_25
    pved_pathway_audit = dict(frac_k2b=frac_k2b, cases={})
    for chi_val in [1.0, 0.94]:
        r_gs = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                       1.27, 1.0, k_rac=st["k_Ala_sed_s"],
                                       k_rac_dim=st["k_Ala_sed_s"], chi=chi_val, g=g10_ref)
        Vmin_k2b = r_gs["Vmin_L"] / (frac_k2b ** 2)
        Dreq_k2b = (Vmin_k2b * 1e-3) ** (2.0 / 3.0) / (8.0 * math.pi * r_gs["t_sat_s"])
        s = 1.0 - chi_val
        beta2_chi = (((1.0 + 1.27) / (2.0 * 0.27 * chi_val)) * (s ** (2.0 / 2.27) - s)) if s > 0.0 else 0.0
        if beta2_chi > 0.0:
            ratio_c2 = beta2_chi / (r_gs["G_prime"] * r_gs["beta_1"])
            Vmin_c2 = r_gs["Vmin_L"] / (ratio_c2 ** 2)
            Dreq_c2 = (Vmin_c2 * 1e-3) ** (2.0 / 3.0) / (8.0 * math.pi * r_gs["t_sat_s"])
        else:
            ratio_c2, Vmin_c2, Dreq_c2 = 0.0, None, None
        pved_pathway_audit["cases"][f"chi_{chi_val:.2f}"] = dict(
            Vmin_gs_L=r_gs["Vmin_L"], Vmax_mol_L=r_gs["Vmax_mix_L"],
            Vmin_ts_k2b_L=Vmin_k2b, D_req_ts_k2b=Dreq_k2b,
            beta2_comp2_only=beta2_chi, ratio_comp2_to_comp1=ratio_c2,
            Vmin_comp2_only_L=Vmin_c2, D_req_comp2_only=Dreq_c2,
        )

    # 3r. Seasonal sinusoidal environmental temperature swings at FIXED t1 (anchored at R(25C)=1.27)
    Ts_r = np.array([278.15, 298.15, 333.15])
    Rs_r = np.array([1.44, 1.27, 1.11])
    slope_R_vh, _ = np.polyfit(1.0 / Ts_r, np.log(Rs_r), 1)
    t1_fixed = 1.0 / gam0_25
    t_cyc_fixed = t1_fixed + 3.0 * 86400.0
    n_per_yr = int(round(ct.YR_S / t_cyc_fixed))

    def _seas_cycle(T_K, chi_v):
        arr = math.exp(-(75.0e3 / ct.R_GAS) * (1.0 / T_K - 1.0 / 298.15))
        k1b_T, k2b_T, kbg_T = pp["k1b"] * arr, pp["k2b"] * arr, yu["k_bg"] * arr
        g0_T = kbg_T + 0.5 * (k1b_T + k2b_T) * 0.10
        tau_T = g0_T * t1_fixed
        R_T = 1.27 * math.exp(slope_R_vh * (1.0 / T_K - 1.0 / 298.15))
        kr_T = ct.steen_2013_racemization_params(T_K)["k_Ala_sed_s"]
        g_T = ct.g_from_dE(1e-10, T=T_K)
        p_s = math.exp(-tau_T)
        C_s = 0.10 * p_s
        f_T = min(chi_v * C_s / (2.0 * (1.0 + R_T) * 0.10), 1.0)
        fr_T = -math.expm1(-2.0 * kr_T * t1_fixed) / (2.0 * kr_T) if kr_T * t1_fixed > 1e-10 else t1_fixed * (1.0 - kr_T * t1_fixed)
        Fp = 0.5 * (k2b_T - k1b_T) * 0.10 * fr_T
        b1 = 0.5 * g0_T * fr_T
        s_v = 1.0 - chi_v
        Gp = (1.0 + R_T) * (1.0 - s_v ** (2.0 / (1.0 + R_T))) / chi_v if s_v > 0.0 else (1.0 + R_T)
        rho = (1.0 - f_T) * math.exp(-2.0 * kr_T * t_cyc_fixed) + f_T * Gp * Fp
        bg_v = f_T * Gp * b1 * g_T
        rexp = g0_T + 4.0 * kr_T
        dec2 = math.exp(-2.0 * (g0_T + 2.0 * kr_T) * t1_fixed)
        Iv = 0.25 * 0.10 * dec2 + (0.25 * g0_T + kr_T) * 0.10 * dec2 * math.expm1(rexp * t1_fixed) / rexp
        vm = 4.0 * Iv / (C_s * C_s)
        if s_v > 0.0:
            Vv_u = (2.0 / (3.0 - R_T)) * (s_v - s_v ** (4.0 / (1.0 + R_T))) if abs(R_T - 3.0) > 1e-8 else -0.5 * s_v * math.log(s_v)
            vl = Vv_u * ((1.0 + R_T) ** 2) / (chi_v * chi_v * C_s)
        else:
            vl = 0.0
        vt = (f_T ** 2) * ((Gp ** 2) * vm + vl) + f_T * (1.0 - f_T) / 0.10 + ((1.0 - f_T) ** 2) * (-math.expm1(-4.0 * kr_T * t_cyc_fixed)) / 0.10
        return rho, bg_v, vt

    seasonal_temp_swing = {}
    for chi_val in [1.0, 0.94]:
        def _rg(dT_a):
            return math.exp(sum(math.log(_seas_cycle(298.15 + dT_a * math.sin(2.0 * math.pi * k / n_per_yr), chi_val)[0])
                                for k in range(n_per_yr)) / n_per_yr)
        dT_max = float(brentq(lambda x: _rg(x) - 1.0, 0.0, 15.0))
        rows_s = []
        for dT_a in [0.0, 2.0, 5.0, 8.0, 10.0]:
            rg = _rg(dT_a)
            if rg <= 1.0:
                rows_s.append(dict(dT_K=dT_a, rho_geom=rg, amplifies=False))
                continue
            mu_s, var_s = 0.0, 0.0
            n_tot = 40 * n_per_yr
            for cyc in range(n_tot):
                rk, bgk, vtk = _seas_cycle(298.15 + dT_a * math.sin(2.0 * math.pi * (cyc % n_per_yr) / n_per_yr), chi_val)
                mu_s = rk * mu_s + bgk
                var_s = (rk * rk) * var_s + vtk
            Vmin_s = (ct.Z_99 / (mu_s / math.sqrt(var_s))) ** 2 / ct.N_A
            eps_r = math.sqrt(var_s / (ct.N_A * Vmin_s)) / (rg ** n_tot)
            t_sat_s = (math.log(0.5 / eps_r) / math.log(rg)) * t_cyc_fixed
            rows_s.append(dict(dT_K=dT_a, rho_geom=rg, amplifies=True,
                               t_sat_yr=t_sat_s / ct.YR_S, Vmin_L=Vmin_s,
                               Vmax_mol_L=1e3 * ct.v_eff_continuum(ct.D_MOL_WATER, t_sat_s, dim=3)))
        seasonal_temp_swing[f"chi_{chi_val:.2f}"] = dict(dT_seas_max_K=dT_max, rows=rows_s)

    # 3s. Finite-N convergence table for end-to-end molecule-by-molecule MC (chi=0.94, SNR=1.0)
    r94_0 = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                    1.27, 1.0, k_rac=0.0, k_rac_dim=0.0, chi=0.94, g=1.0)
    hb2_mc_N_conv = []
    for idx, N_m in enumerate([1000, 2000, 4000, 8000]):
        sig_N = r94_0["sig_cyc_unit"] * math.sqrt(0.10 / N_m)
        g_t = sig_N / (r94_0["beta_cyc"] * math.sqrt((r94_0["rho"] + 1.0) / (r94_0["rho"] - 1.0)))
        nr = 2500 if N_m <= 4000 else 1500
        p_mc = _hb2_mc_full_cycle(N_m, N_m, k1b_C, k2b_C, yu["k_bg"], 1.27, 1.0, 0.94, g_t, 280, nr, 7500 + idx)
        hb2_mc_N_conv.append(dict(N_mol=N_m, g=g_t, n_runs=nr, p_mc=p_mc,
                                  se=math.sqrt(p_mc * (1.0 - p_mc) / nr),
                                  p_theory=float(norm.cdf(1.0))))

    # 3t. Measured Yu (2024) catalyst-system racemization audit (k_rac_cat = 1.514e-5 s^-1)
    from scipy.linalg import expm
    from scipy.optimize import fsolve
    kr_yu = yu["k_rac_cat"]
    ks_sed = st["k_Ala_sed_s"]

    measured_krac_cat_cases = []
    for cat_name, cat in [("LL-Pro-Pro", pp), ("LL-Pro-Val", pv)]:
        for chi_val in [1.0, 0.94]:
            for R_val, kh in [(1.27, khomo_25), (2.13, khomo_5), (3.0, khomo_5), (4.0, khomo_5)]:
                for kdim_lbl, kdim_val in [("sed_Ala", ks_sed), ("zero", 0.0), ("k_rac_cat", kr_yu)]:
                    r_m = ct.hb_2comp_exact_cycle(
                        0.10, 0.10, cat["k1b"], cat["k2b"], yu["k_bg"], kh, R_val, 1.0,
                        k_rac=kr_yu, k_rac_dim=kdim_val, chi=chi_val, g=g10_ref,
                    )
                    measured_krac_cat_cases.append(dict(
                        catalyst=cat_name, chi=chi_val, R=R_val, k_rac_dim_mode=kdim_lbl,
                        k_rac_mon=kr_yu, k_rac_dim=kdim_val,
                        f=r_m["f"], F_prime=r_m["F_prime"], G_prime=r_m["G_prime"],
                        rho_raw=r_m["rho_raw"], rho=r_m["rho"], amplifies=r_m["amplifies"],
                        Vmin_L=r_m.get("Vmin_L"),
                        t_sat_yr=(r_m["t_sat_s"] / ct.YR_S) if r_m["amplifies"] else None,
                        D_req_m2_s=r_m.get("D_req_m2_s"),
                    ))

    # Exact tau_eff -> infinity upper bound at k_rac = k_rac_cat (LL-Pro-Pro, C_dim=0.10 M)
    Fp_max_yu = 0.5 * (pp["k2b"] - pp["k1b"]) * 0.10 / (2.0 * kr_yu)
    tau_inf_bounds = []
    for chi_val in [1.0, 0.94]:
        s_v = 1.0 - chi_val
        for R_val in [1.27, 2.13, 3.0, 4.0]:
            Gp_v = (1.0 + R_val) * (1.0 - (s_v ** (2.0 / (1.0 + R_val)) if s_v > 0.0 else 0.0)) / chi_val
            tau_inf_bounds.append(dict(chi=chi_val, R=R_val, F_prime_max=Fp_max_yu,
                                       G_prime=Gp_v, rho_raw_max=Gp_v * Fp_max_yu))
    tau_sweep_yu_R127 = []
    for chi_val in [1.0, 0.94]:
        for tau_v in [0.5, 1.0, 2.0, 5.0, 10.0]:
            r_t = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                          1.27, tau_v, k_rac=kr_yu, k_rac_dim=ks_sed, chi=chi_val)
            tau_sweep_yu_R127.append(dict(chi=chi_val, tau_eff=tau_v, f=r_t["f"],
                                          F_prime=r_t["F_prime"], rho_raw=r_t["rho_raw"],
                                          rho=r_t["rho"], amplifies=r_t["amplifies"]))

    # Coupled-ODE deconvolution of Yu (2024) Table 2 (23% conv, 15% ee at 6 h) WITH constant k_rac_cat
    t6_s = 6.0 * 3600.0
    def _res_deconv(v):
        k1b_d, k2b_d = v
        kL_d = yu["k_bg"] + 0.10 * k1b_d
        kD_d = yu["k_bg"] + 0.10 * k2b_d
        M_d = np.array([[-(kL_d + kr_yu), kr_yu], [kr_yu, -(kD_d + kr_yu)]])
        y_d = expm(M_d * t6_s) @ np.array([0.5, 0.5])
        return [(1.0 - (y_d[0] + y_d[1])) - 0.23, ((y_d[0] - y_d[1]) / (y_d[0] + y_d[1])) - 0.15]
    k1b_dec, k2b_dec = [float(x) for x in fsolve(_res_deconv, [1.0e-5, 2.0e-4])]
    Fp_max_dec = 0.5 * (k2b_dec - k1b_dec) * 0.10 / (2.0 * kr_yu)
    deconv_rows = []
    for chi_val in [1.0, 0.94]:
        for R_val, kh in [(1.27, khomo_25), (2.13, khomo_5), (3.0, khomo_5), (4.0, khomo_5)]:
            r_dc = ct.hb_2comp_exact_cycle(0.10, 0.10, k1b_dec, k2b_dec, yu["k_bg"], kh, R_val, 1.0,
                                           k_rac=kr_yu, k_rac_dim=ks_sed, chi=chi_val, g=g10_ref)
            deconv_rows.append(dict(chi=chi_val, R=R_val, rho=r_dc["rho"], rho_raw=r_dc["rho_raw"],
                                    rho_raw_max_tau_inf=r_dc["G_prime"] * Fp_max_dec,
                                    amplifies=r_dc["amplifies"], Vmin_L=r_dc.get("Vmin_L")))
    table2_deconvolution = dict(k1b=k1b_dec, k2b=k2b_dec, s_cat=k2b_dec / k1b_dec,
                                F_prime_max=Fp_max_dec, rows=deconv_rows)

    # Exact monomer-racemization cutoffs WITH retained dimer at sediment Ala (2.30e-11 s^-1)
    cutoffs_with_sed_dim = {}
    for cat_name, cat in [("LL-Pro-Pro", pp), ("LL-Pro-Val", pv)]:
        cutoffs_with_sed_dim[cat_name] = {}
        for chi_val in [1.0, 0.94]:
            cutoffs_with_sed_dim[cat_name][f"chi_{chi_val:.2f}"] = {}
            for R_val, kh in [(1.27, khomo_25), (2.13, khomo_5), (3.0, khomo_5), (4.0, khomo_5)]:
                r_low = ct.hb_2comp_exact_cycle(0.10, 0.10, cat["k1b"], cat["k2b"], yu["k_bg"], kh,
                                                R_val, 1.0, k_rac=ks_sed, k_rac_dim=ks_sed, chi=chi_val)
                if not r_low["amplifies"]:
                    cutoffs_with_sed_dim[cat_name][f"chi_{chi_val:.2f}"][f"R={R_val}"] = dict(
                        k_mon_max=None, suppression_factor_vs_yu=None, amplifies_at_sed_Ala=False
                    )
                else:
                    def _f_ms(lr):
                        return ct.hb_2comp_exact_cycle(0.10, 0.10, cat["k1b"], cat["k2b"], yu["k_bg"], kh,
                                                        R_val, 1.0, k_rac=10**lr, k_rac_dim=ks_sed,
                                                        chi=chi_val)["rho"] - 1.0
                    km = float(10 ** brentq(_f_ms, -12.0, -3.0))
                    cutoffs_with_sed_dim[cat_name][f"chi_{chi_val:.2f}"][f"R={R_val}"] = dict(
                        k_mon_max=km, suppression_factor_vs_yu=kr_yu / km, amplifies_at_sed_Ala=True
                    )

    # Intermediate monomer-racemization suppression table at R=1.27, tau_eff=1.0, g=4.034e-14
    suppression_sweep_R127 = []
    for chi_val in [1.0, 0.94]:
        for lbl_k, kr_v in [("sed_Ala", ks_sed), ("1e-7", 1e-7), ("5e-7", 5e-7),
                            ("1e-6", 1e-6), ("2e-6", 2e-6), ("2.5e-6", 2.5e-6),
                            ("Yu_PL_PP", kr_yu)]:
            r_s = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                          1.27, 1.0, k_rac=kr_v, k_rac_dim=ks_sed, chi=chi_val,
                                          g=g10_ref, include_bleed_noise=True)
            r_s_nb = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                             1.27, 1.0, k_rac=kr_v, k_rac_dim=ks_sed, chi=chi_val,
                                             g=g10_ref, include_bleed_noise=False)
            suppression_sweep_R127.append(dict(
                chi=chi_val, label=lbl_k, k_rac_mon=kr_v, k_rac_dim=ks_sed,
                rho=r_s["rho"], rho_raw=r_s["rho_raw"], amplifies=r_s["amplifies"],
                Vmin_L=r_s.get("Vmin_L"), Vmin_no_bleed_L=r_s_nb.get("Vmin_L"),
                t_sat_yr=(r_s["t_sat_s"] / ct.YR_S) if r_s["amplifies"] else None,
                Vmax_mol_L=r_s.get("Vmax_mix_L"), D_req_m2_s=r_s.get("D_req_m2_s"),
                snr_th_LL=r_s.get("snr_th_LL_at_Vmin"), dT_cool_K=r_s.get("dT_cool_K"),
            ))

    # C_dim scaling at R=1.27 under fixed vs catalyst-proportional k_rac_cat
    C_dim_scaling_yu = {}
    for chi_val in [1.0, 0.94]:
        def _f_cd_fix(cd):
            return ct.hb_2comp_exact_cycle(0.10, cd, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                            1.27, 1.0, k_rac=kr_yu, k_rac_dim=ks_sed, chi=chi_val)["rho"] - 1.0
        cd_fix = float(brentq(_f_cd_fix, 0.10, 5.0))
        rho_prop_05 = ct.hb_2comp_exact_cycle(0.10, 0.50, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                              1.27, 1.0, k_rac=kr_yu * 5.0, k_rac_dim=ks_sed, chi=chi_val)["rho"]
        rho_prop_50 = ct.hb_2comp_exact_cycle(0.10, 5.00, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                              1.27, 1.0, k_rac=kr_yu * 50.0, k_rac_dim=ks_sed, chi=chi_val)["rho"]
        C_dim_scaling_yu[f"chi_{chi_val:.2f}"] = dict(
            C_dim_min_fixed_krac_M=cd_fix,
            rho_prop_krac_at_0p5M=rho_prop_05,
            rho_prop_krac_at_5p0M=rho_prop_50,
        )

    # End-to-end molecule-by-molecule MC verification WITH monomer racemization k_rac > 0
    r_k1e6 = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                     1.27, 1.0, k_rac=1.0e-6, k_rac_dim=0.0, chi=0.94, g=1.0)
    N_mk = 2000
    sig_Nk = r_k1e6["sig_cyc_unit"] * math.sqrt(0.10 / N_mk)
    mc_krac_amplifying = []
    for idx, snr_t in enumerate([0.5, 1.0, 2.0]):
        g_t = snr_t * sig_Nk / (r_k1e6["beta_cyc"] * math.sqrt((r_k1e6["rho"] + 1.0) / (r_k1e6["rho"] - 1.0)))
        p_mc, _ = _hb2_mc_full_cycle_krac(N_mk, N_mk, k1b_C, k2b_C, yu["k_bg"], 1.0e-6, 1.27, 1.0,
                                          0.94, g_t, 450, 2000, 9600 + idx, 0.0)
        mc_krac_amplifying.append(dict(
            k_rac_mon=1.0e-6, chi=0.94, N_mol=N_mk, n_runs=2000, snr_target=snr_t,
            g_test=g_t, rho=r_k1e6["rho"], p_mc=p_mc,
            se=math.sqrt(p_mc * (1.0 - p_mc) / 2000.0), p_th=float(norm.cdf(snr_t)),
        ))

    mc_krac_decay = []
    for chi_val in [1.0, 0.94]:
        r_dec = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                        1.27, 1.0, k_rac=kr_yu, k_rac_dim=0.0, chi=chi_val, g=0.0)
        _, ee_end = _hb2_mc_full_cycle_krac(4000, 4000, k1b_C, k2b_C, yu["k_bg"], kr_yu, 1.27, 1.0,
                                            chi_val, 0.0, 25, 2000, 9700 + int(100 * chi_val), 0.20)
        mc_krac_decay.append(dict(
            k_rac_mon=kr_yu, chi=chi_val, N_mol=4000, n_cycles=25, n_runs=2000, init_ee=0.20,
            rho=r_dec["rho"], ee_mc_end=ee_end, ee_linear_theory=0.20 * (r_dec["rho"] ** 25),
        ))

    # Mechanistic reversible Compartment 1 ODE (L/D + PL <-> pyr + PM, starting from pyr(0)=PM(0)=0):
    # Quantifies in-situ pyr + PM back-reaction even under perfect inter-compartment separation
    # and zero direct aldimine-ketimine racemization.
    from scipy.optimize import minimize_scalar
    PL0_rev = 0.10
    kb_bg_rev, kb_1_rev, kb_2_rev = yu["k_bg"] / PL0_rev, pp["k1b"] / PL0_rev, pp["k2b"] / PL0_rev
    t1_rev = 1.0 / gam0_25

    def _sim_comp1_rev(eps_d_v, K_rac_v, k_rem_v=0.0, L0_v=0.05, D0_v=0.05,
                       pyr0_v=0.0, PM0_v=0.0, PL_init=0.10, const_PL=True, t_end_v=t1_rev,
                       k_rem_PM_v=0.0, k_scav_v=0.0):
        LL_v = 0.5 * 0.10 * (1.0 + eps_d_v)
        DD_v = 0.5 * 0.10 * (1.0 - eps_d_v)
        kLb_v = kb_bg_rev + kb_1_rev * LL_v + kb_2_rev * DD_v
        kDb_v = kb_bg_rev + kb_2_rev * LL_v + kb_1_rev * DD_v
        kLf_v = kLb_v / (2.0 * K_rac_v)
        kDf_v = kDb_v / (2.0 * K_rac_v)
        def _rhs(_t, y):
            L_c, D_c, PL_c, pyr_c, PM_c = y
            rL_c = kLb_v * L_c * PL_c - kLf_v * pyr_c * PM_c
            rD_c = kDb_v * D_c * PL_c - kDf_v * pyr_c * PM_c
            r_sc = k_scav_v * PL_c * PM_c
            dPL_c = 0.0 if const_PL else -(rL_c + rD_c) - r_sc
            return [-rL_c, -rD_c, dPL_c, (rL_c + rD_c) - k_rem_v * pyr_c,
                    (rL_c + rD_c) - k_rem_PM_v * PM_c - r_sc]
        sol_r = solve_ivp(_rhs, (0.0, t_end_v), [L0_v, D0_v, PL_init, pyr0_v, PM0_v], rtol=1e-11, atol=1e-14)
        return [float(x) for x in sol_r.y[:, -1]]

    eps_lin_r = 1e-4
    Gp94_127 = 2.27 * (1.0 - 0.06 ** (2.0 / 2.27)) / 0.94
    rev_comp1_constPL = []
    for K_rac_v in [0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 10.0]:
        L1_r, D1_r, _, _, _ = _sim_comp1_rev(eps_lin_r, K_rac_v, const_PL=True)
        Cs_r = L1_r + D1_r
        Fp_r = ((L1_r - D1_r) / Cs_r) / eps_lin_r
        f100_r = Cs_r / (2.0 * 2.27 * 0.10)
        f94_r = 0.94 * f100_r
        # Exact peak F'(0) across t in [0.1*t1, 10*t1] via bounded scalar optimization in log(t/t1)
        def _neg_Fp(log_m):
            Lt_r, Dt_r, _, _, _ = _sim_comp1_rev(eps_lin_r, K_rac_v, const_PL=True, t_end_v=math.exp(log_m) * t1_rev)
            return -(((Lt_r - Dt_r) / (Lt_r + Dt_r)) / eps_lin_r)
        opt_pk = minimize_scalar(_neg_Fp, bounds=(math.log(0.1), math.log(10.0)), method="bounded", options={"xatol": 1e-4})
        Fp_pk = float(-opt_pk.fun)
        rev_comp1_constPL.append(dict(
            K_rac=K_rac_v, C_surv_M=Cs_r, F_prime_t1=Fp_r,
            rho_100=(1.0 - f100_r) + f100_r * 2.27 * Fp_r,
            rho_94=(1.0 - f94_r) + f94_r * Gp94_127 * Fp_r,
            t_peak_over_t1=float(math.exp(opt_pk.x)),
            F_prime_peak=Fp_pk,
            rho_raw_max_100=2.27 * Fp_pk, rho_raw_max_94=Gp94_127 * Fp_pk,
        ))
    # Critical K_rac for rho > 1 at t1 = 1/gam0 (const PL) and required in-situ pyr (or dual pyr+PM) sink at K_rac = 1.0
    K_rac_crit_constPL = {}
    k_rem_min_K1 = {}
    k_rem_dual_min_K1 = {}
    for chi_lbl, Gp_c in [("chi_1.00", 2.27), ("chi_0.94", Gp94_127)]:
        def _f_Kcrit(lK):
            L1_c, D1_c, _, _, _ = _sim_comp1_rev(eps_lin_r, 10.0 ** lK, const_PL=True)
            return Gp_c * (((L1_c - D1_c) / (L1_c + D1_c)) / eps_lin_r) - 1.0
        K_rac_crit_constPL[chi_lbl] = float(10.0 ** brentq(_f_Kcrit, -0.5, 2.0))
        def _f_krem(lk):
            L1_c, D1_c, _, _, _ = _sim_comp1_rev(eps_lin_r, 1.0, k_rem_v=10.0 ** lk, const_PL=True)
            return Gp_c * (((L1_c - D1_c) / (L1_c + D1_c)) / eps_lin_r) - 1.0
        kr_m = float(10.0 ** brentq(_f_krem, -8.0, -2.0))
        k_rem_min_K1[chi_lbl] = dict(k_rem_s=kr_m, ratio_to_gam0=kr_m / gam0_25, t_half_h=math.log(2.0) / kr_m / 3600.0)
        def _f_krem_dual(lk):
            kv = 10.0 ** lk
            L1_c, D1_c, _, _, _ = _sim_comp1_rev(eps_lin_r, 1.0, k_rem_v=kv, k_rem_PM_v=kv, const_PL=True)
            return Gp_c * (((L1_c - D1_c) / (L1_c + D1_c)) / eps_lin_r) - 1.0
        kr_d = float(10.0 ** brentq(_f_krem_dual, -8.0, -2.0))
        k_rem_dual_min_K1[chi_lbl] = dict(k_rem_s=kr_d, ratio_to_gam0=kr_d / gam0_25, t_half_h=math.log(2.0) / kr_d / 3600.0)
    # Stoichiometric PL (100 mM PL consumed with Ala) irreversible upper limit at t1=1/gam0
    Ls_inf, Ds_inf, _, _, _ = _sim_comp1_rev(eps_lin_r, 1e6, const_PL=False)
    Fp_stoich_inf = ((Ls_inf - Ds_inf) / (Ls_inf + Ds_inf)) / eps_lin_r
    # Sacrificial PL + PM -> C scavenging (finite PL_init) at K_rac = 1.0, t1 = 1/gam0
    sacrificial_PL_PM_scav = []
    for PL_i in [0.10, 0.15, 0.20]:
        for k_sc in [0.0, 1.0e-4, 1.0e-3, 1.0e-2]:
            Ls_c, Ds_c, PL_e, _, _ = _sim_comp1_rev(eps_lin_r, 1.0, PL_init=PL_i, const_PL=False, k_scav_v=k_sc)
            Fp_sc = ((Ls_c - Ds_c) / (Ls_c + Ds_c)) / eps_lin_r
            sacrificial_PL_PM_scav.append(dict(
                PL0_M=PL_i, k_scav_M1s1=k_sc, C_surv_M=Ls_c + Ds_c, PL_end_M=PL_e,
                rho_raw_100=2.27 * Fp_sc, rho_raw_94=Gp94_127 * Fp_sc,
            ))
    # Exact discrete-molecule Gillespie SSA verification of reversible Comp 1 + Comp 2 + bleed (25 cycles)
    def _comp2_exact_nl_ode(L0_n, D0_n, R_n, chi_n):
        u_tgt = (1e-7 if chi_n >= 1.0 else (1.0 - chi_n)) * (L0_n + D0_n)
        def _rhs2(_t, y):
            L2, D2, LL2, DD2 = y
            rLL, rDD, rLD = 0.5 * L2 * L2, 0.5 * D2 * D2, R_n * L2 * D2
            return [-2.0 * rLL - rLD, -2.0 * rDD - rLD, rLL, rDD]
        def _ev2(_t, y):
            return (y[0] + y[1]) - u_tgt
        _ev2.terminal = True
        _ev2.direction = -1
        sol2 = solve_ivp(_rhs2, (0.0, 1e8), [L0_n, D0_n, 0.0, 0.0], events=_ev2, rtol=1e-11, atol=1e-14)
        return float(sol2.y[2, -1]), float(sol2.y[3, -1])

    rev_comp1_gillespie_ssa = []
    for lbl_s, chi_s, krem_s, seed_s in [
        ("K1_no_sink_chi1.00", 1.0, 0.0, 7800),
        ("K1_no_sink_chi0.94", 0.94, 0.0, 7794),
        ("K1_sink6e-5_chi1.00", 1.0, 6.0e-5, 8800),
        ("K1_sink6e-5_chi0.94", 0.94, 6.0e-5, 8794),
    ]:
        LL_p, DD_p = 0.05 * 1.20, 0.05 * 0.80
        for _ in range(25):
            eps_c = (LL_p - DD_p) / (LL_p + DD_p)
            L1_n, D1_n, _, _, _ = _sim_comp1_rev(eps_c, 1.0, k_rem_v=krem_s, const_PL=True)
            nLL_n, nDD_n = _comp2_exact_nl_ode(L1_n, D1_n, 1.27, chi_s)
            f_n = (nLL_n + nDD_n) / 0.10
            LL_p = (1.0 - f_n) * LL_p + nLL_n
            DD_p = (1.0 - f_n) * DD_p + nDD_n
        ee_ode_nl = (LL_p - DD_p) / (LL_p + DD_p)
        ee_ssa_m, ee_ssa_se = _hb2_rev_comp1_ssa(2000, 2000, kb_bg_rev, kb_1_rev, kb_2_rev, PL0_rev,
                                                 1.0, krem_s, t1_rev, 1.27, chi_s, 25, 600, 0.20, seed_s)
        rev_comp1_gillespie_ssa.append(dict(
            label=lbl_s, chi=chi_s, k_rem_s=krem_s, N_mol=2000, n_cycles=25, n_runs=600,
            init_ee=0.20, ee_ssa=float(ee_ssa_m), se=float(ee_ssa_se), ee_nl_ode=float(ee_ode_nl),
            z_score=float((ee_ssa_m - ee_ode_nl) / ee_ssa_se) if ee_ssa_se > 0 else 0.0,
        ))
    # 6h L-Ala ee check: pyr(0)=PM(0)=0 vs Yu Fig. 4 (50 mM each)
    L6_0, D6_0, _, _, _ = _sim_comp1_rev(1.0, 1.0, L0_v=0.10, D0_v=0.0, const_PL=True, t_end_v=6.0 * 3600.0)
    L6_f4, D6_f4, _, _, _ = _sim_comp1_rev(1.0, 0.25, L0_v=0.05, D0_v=0.0, pyr0_v=0.05, PM0_v=0.05,
                                           PL_init=0.05, const_PL=False, t_end_v=6.0 * 3600.0)
    reversible_comp1_ode = dict(
        const_PL_sweep=rev_comp1_constPL,
        K_rac_crit_constPL=K_rac_crit_constPL,
        k_rem_min_at_K1=k_rem_min_K1,
        k_rem_dual_min_at_K1=k_rem_dual_min_K1,
        sacrificial_PL_PM_scavenging=sacrificial_PL_PM_scav,
        rev_comp1_gillespie_ssa=rev_comp1_gillespie_ssa,
        stoich_PL_Kinf_rho_raw_100=2.27 * Fp_stoich_inf,
        stoich_PL_Kinf_rho_raw_94=Gp94_127 * Fp_stoich_inf,
        ee_6h_LAla_pyr0_K1=(L6_0 - D6_0) / (L6_0 + D6_0),
        ee_6h_Fig4_50mM_K025=(L6_f4 - D6_f4) / (L6_f4 + D6_f4),
    )

    # All four Yu (2024) Table 2 catalysts (LL-Pro-Pro, LL-Pro-Val, LL-Pro-Lys, LL-Pro-Glu)
    all_yu_catalysts = []
    for cname, cat_d in yu["catalysts"].items():
        for R_val, kh in [(1.27, khomo_25), (2.13, khomo_5), (4.0, khomo_5)]:
            r_sd = ct.hb_2comp_exact_cycle(0.10, 0.10, cat_d["k1b"], cat_d["k2b"], yu["k_bg"], kh, R_val, 1.0,
                                           k_rac=ks_sed, k_rac_dim=ks_sed, chi=1.0)
            r_yu = ct.hb_2comp_exact_cycle(0.10, 0.10, cat_d["k1b"], cat_d["k2b"], yu["k_bg"], kh, R_val, 1.0,
                                           k_rac=kr_yu, k_rac_dim=ks_sed, chi=1.0)
            all_yu_catalysts.append(dict(
                catalyst=cname, s_raw=cat_d["s_raw"], s_cat=cat_d["s_cat"], R=R_val,
                rho_sed_Ala=r_sd["rho"], amplifies_sed_Ala=r_sd["amplifies"],
                rho_Yu_krac=r_yu["rho"], amplifies_Yu_krac=r_yu["amplifies"],
            ))

    # Experimental heterodimer catalytic activity from Yu (2024) Table 1 entries 1, 21, 23:
    # none: 9.2% yield; LL-Pro-Val: 25% yield; LD-Pro-Val: 22% yield (3.4% ee L)
    y_none_t1, y_LL_t1, y_LD_t1 = 0.092, 0.25, 0.22
    yu_table1_ld_pro_val = dict(
        yield_none=y_none_t1, yield_LL_PV=y_LL_t1, yield_LD_PV=y_LD_t1,
        alpha_het_linear=(y_LD_t1 - y_none_t1) / (y_LL_t1 - y_none_t1),
        alpha_het_first_order=(-math.log(1.0 - y_LD_t1) + math.log(1.0 - y_none_t1))
                              / (-math.log(1.0 - y_LL_t1) + math.log(1.0 - y_none_t1)),
    )

    # Detailed-balance PVED sensitivity on monomer racemization (k_LD=(1-g)*k_rac, k_DL=k_rac)
    db_racemization_sensitivity = []
    for chi_val in [1.0, 0.94]:
        for kr_v in [ks_sed, 1.0e-6, 2.0e-6, 2.5e-6]:
            r_u = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"], khomo_25,
                                          1.27, 1.0, k_rac=kr_v, k_rac_dim=ks_sed, chi=chi_val, g=g10_ref)
            fac_db = 1.0 + 2.0 * kr_v / gam0_25
            db_racemization_sensitivity.append(dict(
                chi=chi_val, k_rac_mon=kr_v, beta_db_factor=fac_db,
                Vmin_unbiased_L=r_u["Vmin_L"], Vmin_detailed_balance_L=r_u["Vmin_L"] / (fac_db ** 2),
            ))

    # Finite-N convergence table for molecule-by-molecule MC WITH k_rac = 1.0e-6 s^-1 (chi=0.94, SNR=1.0)
    hb2_mc_krac_N_conv = []
    for idx, N_m in enumerate([1000, 2000, 4000, 8000]):
        sig_N = r_k1e6["sig_cyc_unit"] * math.sqrt(0.10 / N_m)
        g_t = sig_N / (r_k1e6["beta_cyc"] * math.sqrt((r_k1e6["rho"] + 1.0) / (r_k1e6["rho"] - 1.0)))
        nr = 2500 if N_m <= 4000 else 1500
        p_mc, _ = _hb2_mc_full_cycle_krac(N_m, N_m, k1b_C, k2b_C, yu["k_bg"], 1.0e-6, 1.27, 1.0,
                                          0.94, g_t, 500, nr, 9800 + idx, 0.0)
        hb2_mc_krac_N_conv.append(dict(N_mol=N_m, k_rac_mon=1.0e-6, g=g_t, n_runs=nr, p_mc=p_mc,
                                       se=math.sqrt(p_mc * (1.0 - p_mc) / nr),
                                       p_theory=float(norm.cdf(1.0))))

    yu_racemization_audit = dict(
        k_rac_cat=kr_yu,
        measured_krac_cat_cases=measured_krac_cat_cases,
        tau_inf_bounds=tau_inf_bounds,
        tau_sweep_yu_R127=tau_sweep_yu_R127,
        table2_deconvolution=table2_deconvolution,
        cutoffs_with_sed_dim=cutoffs_with_sed_dim,
        suppression_sweep_R127=suppression_sweep_R127,
        C_dim_scaling_yu=C_dim_scaling_yu,
        mc_krac_amplifying=mc_krac_amplifying,
        mc_krac_decay=mc_krac_decay,
        reversible_comp1_ode=reversible_comp1_ode,
        all_yu_catalysts=all_yu_catalysts,
        yu_table1_ld_pro_val=yu_table1_ld_pro_val,
        db_racemization_sensitivity=db_racemization_sensitivity,
    )

    return dict(yu=yu, deng=dg, steen=st, sc_theorem=sc_theorem,
                cstr_cases=cstr_cases, C0_min_with_bg=C0_min_with_bg,
                f1_full_replace=f1_full_replace,
                mc_pairing=mc_pairing, mc_full_cycle=mc_full_cycle,
                comp2_cases=comp2_cases, comp2_2nd_order_check=comp2_2nd_order_check,
                rac_sweep=rac_sweep, cyc_mc=cyc_mc, tau_sweep=tau_sweep,
                k_rac_max=k_rac_max, thermal_barrier_sweep=thermal_barrier_sweep,
                nonlinear_fixed_points=nonlinear_fixed_points,
                heterodimer_activity_cutoffs=heterodimer_activity_cutoffs,
                discrete_cycle_mixing_check=discrete_cycle_mixing_check,
                hb_cstr_gillespie_ssa=hb_cstr_gillespie_ssa,
                init_cond_checks=init_cond_checks,
                dilute_monomer_sweep=dilute_monomer_sweep,
                temp_window_pD75=temp_window_pD75,
                pved_pathway_audit=pved_pathway_audit,
                seasonal_temp_swing=seasonal_temp_swing,
                hb2_mc_N_conv=hb2_mc_N_conv,
                hb2_mc_krac_N_conv=hb2_mc_krac_N_conv,
                yu_racemization_audit=yu_racemization_audit)


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def make_figures(exp1, exp2, exp3, exp4, exp5):
    print("[6/6] Generating figures...", flush=True)
    plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3})

    # Fig 1: Hochberg et al. (2023) audit + LL thermal noise scaling
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    ax = axes[0]
    for key, label, col, mk in [
        ("table2", "Table 2 ($K_{eq}=10^5, k_a=100$)", "#1f77b4", "o"),
        ("table3", "Table 3 ($K_{eq}=10^3, k_a=1$)", "#2ca02c", "s"),
        ("alt_high_kma", "Alt ($K_{eq}=10^3, k_{-a}=0.1$)", "#d62728", "^"),
    ]:
        rows = exp1["sim_results"][key]
        x = [r["xi_over_g"] for r in rows]
        y = [r["pD_sim"] for r in rows]
        ye = [2 * r["se"] for r in rows]
        yt = [r["pD_theory_t0"] for r in rows]
        ax.errorbar(x, y, yerr=ye, fmt=mk, color=col, ms=5, capsize=2, label=label + " (EM)")
        ax.plot(x, yt, "-", color=col, alpha=0.7, lw=1.3)
    ax.axvline(3.162, color="k", ls="--", lw=1.0, alpha=0.6, label=r"Hochberg Fig. 5 ($\xi/g=10^{0.5}$)")
    ax.axhline(0.99, color="gray", ls=":", lw=1.0)
    ax.set_xscale("log")
    ax.set_xlabel(r"Noise-to-bias ratio $\xi / g$ (s$^{1/2}$)")
    ax.set_ylabel(r"Selection probability $p_D$")
    ax.set_ylim(0.45, 1.03)
    ax.set_title("Hochberg (2023): EM vs Theorem 1 ($t=0$)")
    ax.legend(fontsize=7.5, loc="lower left")

    ax = axes[1]
    Vs = [r["V_L"] for r in exp1["ll_audit"]]
    ax.plot(Vs, [r["pD_hochberg_no_tauT"] for r in exp1["ll_audit"]], "o-", label=r"Without $\sqrt{2\tau_T}$ (scales $V^{-1/2}$)")
    ax.plot(Vs, [r["pD_LL_indep_OU"] for r in exp1["ll_audit"]], "s-", label=r"Landau–Lifshitz indep. OU ($\tau_T \propto V^{2/3}$)")
    ax.axhline(0.99, color="gray", ls=":", lw=1.0)
    ax.axvline(exp1["analytic_t2"]["Vmin_ss_L_1e10"], color="#d62728", ls="--", lw=1.1, label=r"Shot-noise $V_{\min}$ (SS, $g=4\times10^{-14}$)")
    ax.set_xscale("log")
    ax.set_xlabel("Reactor volume $V$ (L)")
    ax.set_ylabel(r"Selection probability $p_D$")
    ax.set_ylim(0.45, 1.03)
    ax.set_title(r"Table 2 at $g=4\times10^{-14}$: Thermal vs Shot Noise")
    ax.legend(fontsize=7.5, loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_hochberg_audit.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Gillespie SSA, slow ramp, and colored-OU verification
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.8))
    ax = axes[0]
    g_rows = exp2["gillespie_rows"]
    xs = [r["snr_theory"] for r in g_rows]
    ax.errorbar(xs, [r["pD_sim"] for r in g_rows], yerr=[2 * r["se"] for r in g_rows],
                fmt="o", color="#1f77b4", ms=6, capsize=3, label="Exact Gillespie SSA")
    sgrid = np.linspace(0, max(xs) * 1.1, 200)
    ax.plot(sgrid, norm.cdf(sgrid), "k-", lw=1.3, label=r"$\Phi(\mathrm{SNR})$ (Thm. 1)")
    ax.set_xlabel(r"Predicted $\mathrm{SNR}_{\mathrm{step}}$")
    ax.set_ylabel(r"Selection probability $p_D$")
    ax.set_title("CME Shot Noise (Frank Model)")
    ax.legend(fontsize=8)

    ax = axes[1]
    r_rows = exp2["ramp_rows"]
    rx = [r["snr_theory"] for r in r_rows]
    ax.errorbar(rx, [r["p_sim"] for r in r_rows], yerr=[2 * r["se"] for r in r_rows],
                fmt="s", color="#2ca02c", ms=6, capsize=3, label="Slow-ramp SDE")
    sgrid = np.linspace(0, max(rx) * 1.1, 200)
    ax.plot(sgrid, norm.cdf(sgrid), "k-", lw=1.3, label=r"$\Phi(\mathrm{SNR}_{\mathrm{ramp}})$")
    ax.set_xlabel(r"Predicted $\mathrm{SNR}_{\mathrm{ramp}}$")
    ax.set_ylabel(r"Selection probability $P_{\mathrm{sel}}$")
    ax.set_title("Kondepudi–Nelson (1983) Slow Ramp")
    ax.legend(fontsize=8)

    ax = axes[2]
    o_rows = exp2["ou_rows"]
    lts = [r["lam_tauT"] for r in o_rows]
    ax.errorbar(lts, [r["p_sim"] for r in o_rows], yerr=[2 * r["se"] for r in o_rows],
                fmt="^", color="#d62728", ms=6, capsize=3, label="OU-SDE simulation")
    ax.plot(lts, [r["p_theory_finite_t"] for r in o_rows], "k-", lw=1.3, label="Exact finite-$t$ formula")
    ax.plot(lts, [r["p_theory_asymp"] for r in o_rows], "--", color="gray", lw=1.1, label=r"Asymptotic $\sqrt{1+1/(\lambda\tau_T)}$")
    ax.set_xscale("log")
    ax.set_xlabel(r"Dimensionless memory $\lambda \tau_T$")
    ax.set_ylabel(r"Selection probability $P_{\mathrm{sel}}$")
    ax.set_title("Colored-OU Thermal Noise")
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_gillespie_and_colored_ou.png"), dpi=160)
    plt.close(fig)

    # Fig 3: 1D RD imperfect mixing & Allen-Cahn wall speed
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    ax = axes[0]
    rd = exp3["rd_rows"]
    Da = [r["Da_mix"] for r in rd]
    ax.plot(Da, [r["p_local_sim"] for r in rd], "o", color="#1f77b4", ms=6, label="Local patch (SPDE)")
    ax.plot(Da, [r["p_local_th"] for r in rd], "-", color="#1f77b4", lw=1.3, label="Local (Fourier Thm.)")
    ax.plot(Da, [r["p_global_sim"] for r in rd], "s", color="#2ca02c", ms=6, label="Global mean (SPDE)")
    ax.plot(Da, [r["p_global_th"] for r in rd], "--", color="#2ca02c", lw=1.3, label="Global (Fourier Thm.)")
    ax.set_xscale("log")
    ax.set_xlabel(r"Mixing Damköhler number $\mathrm{Da}_{\mathrm{mix}} = \lambda L^2 / D_{\mathrm{eff}}$")
    ax.set_ylabel(r"Selection probability $P_{\mathrm{sel}}$")
    ax.set_title("1D Imperfect Mixing Crossover ($M=32$)")
    ax.legend(fontsize=7.5)

    ax = axes[1]
    ab = exp3["ac_bias"]
    hs = [r["h"] for r in ab]
    ax.plot(hs, [r["v_meas"] for r in ab], "o", color="#d62728", ms=6, label="Allen–Cahn spectral PDE")
    ax.plot(hs, [r["v_theory"] for r in ab], "k-", lw=1.3, label=r"$\frac{3}{\sqrt{2}}\frac{h}{\lambda\alpha_0}\sqrt{D\lambda}$")
    ax.set_xlabel("Bias amplitude $h$")
    ax.set_ylabel("Domain-wall speed $v_{\\mathrm{bias}}$")
    ax.set_title("Bias-Driven Domain-Wall Velocity")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_mixing_rd_allencahn.png"), dpi=160)
    plt.close(fig)

    # Fig 4: HB 1-comp s_c universality + 2-comp rho(k_rac) threshold + 2-comp V_min vs racemization
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.2))
    ax = axes[0]
    for R_val, mk in [(1.27, "o"), (2.13, "s"), (3.0, "^"), (4.0, "d")]:
        sub = [r for r in exp5["sc_theorem"] if r["R"] == R_val]
        ax.plot([r["K"] for r in sub], [r["s_c"] for r in sub], mk + "-", ms=5, label=f"$R = {R_val}$")
    ax.axhline(3.0, color="k", ls="--", lw=1.2, label=r"Exact limit $s_c \to 3$")
    ax.axhline(exp5["yu"]["catalysts"]["LL-Pro-Pro"]["s_cat"], color="#d62728", ls=":", lw=1.3,
               label=r"Yu (2024) Pro–Pro ($s_{\mathrm{cat}}=4.88$)")
    ax.set_xscale("log")
    ax.set_xlabel(r"Equilibrium constant $K = k_{1f}/k_{1b}$")
    ax.set_ylabel(r"Critical ratio $s_c = (k_{2b}/k_{1b})_c$")
    ax.set_title(r"(a) HB 1-Comp CSTR ($k_{\mathrm{bg}}=0$): $R$-Independence")
    ax.legend(fontsize=7.0)

    ax = axes[1]
    pp_fig = exp5["yu"]["catalysts"]["LL-Pro-Pro"]
    kh25_f = exp5["deng"]["rows"]["pD7.5_25C"]["k_homo"]
    kh5_f = exp5["deng"]["rows"]["pD9.5_5C"]["k_homo"]
    ks_f = exp5["steen"]["k_Ala_sed_s"]
    kr_grid = np.geomspace(1e-8, 3.5e-5, 90)
    ax.axhspan(0.93, 1.0, color="#f8d7da", alpha=0.40, label=r"No amplification ($\rho \leq 1$)")
    ax.axhline(1.0, color="k", ls="-", lw=1.0)
    for R_val, kh_f, col in [(1.27, kh25_f, "#1f77b4"), (2.13, kh5_f, "#2ca02c"), (4.0, kh5_f, "#9467bd")]:
        rhos_100 = [ct.hb_2comp_exact_cycle(0.10, 0.10, pp_fig["k1b"], pp_fig["k2b"], exp5["yu"]["k_bg"],
                                            kh_f, R_val, 1.0, k_rac=float(kr), k_rac_dim=ks_f, chi=1.0)["rho"]
                    for kr in kr_grid]
        rhos_94 = [ct.hb_2comp_exact_cycle(0.10, 0.10, pp_fig["k1b"], pp_fig["k2b"], exp5["yu"]["k_bg"],
                                           kh_f, R_val, 1.0, k_rac=float(kr), k_rac_dim=ks_f, chi=0.94)["rho"]
                   for kr in kr_grid]
        ax.plot(kr_grid, rhos_100, "-", color=col, lw=1.5, label=f"$R={R_val}$ ($\\chi=1.00$)")
        ax.plot(kr_grid, rhos_94, "--", color=col, lw=1.2, alpha=0.85, label=f"$R={R_val}$ ($\\chi=0.94$)")
    ax.axvline(exp5["yu"]["k_rac_cat"], color="#d62728", ls=":", lw=1.6,
               label=r"Yu (2024) PL+PP ($1.51\times 10^{-5}$)")
    # Mark R=1.27 failure directly
    ax.scatter([exp5["yu"]["k_rac_cat"]], [0.9576], color="#d62728", s=45, zorder=6)
    ax.annotate(r"$R=1.27$: $\rho=0.958\text{–}0.959$", xy=(exp5["yu"]["k_rac_cat"], 0.9576),
                xytext=(1.0e-6, 0.947), fontsize=7.0, color="#a00000",
                arrowprops=dict(arrowstyle="->", color="#a00000", lw=0.9))
    ax.set_xscale("log")
    ax.set_xlim(1e-8, 3.5e-5)
    ax.set_ylim(0.942, 1.072)
    ax.set_xlabel(r"Monomer racemization $k_{\mathrm{rac,mon}}$ (s$^{-1}$)")
    ax.set_ylabel(r"Per-cycle multiplier $\rho$")
    ax.set_title(r"(b) HB 2-Comp Multiplier $\rho$ vs $k_{\mathrm{rac,mon}}$")
    ax.legend(fontsize=5.8, loc="lower left", ncol=1, framealpha=0.92)

    ax = axes[2]
    k_cut_100 = exp5["yu_racemization_audit"]["cutoffs_with_sed_dim"]["LL-Pro-Pro"]["chi_1.00"]["R=1.27"]["k_mon_max"]
    k_cut_94 = exp5["yu_racemization_audit"]["cutoffs_with_sed_dim"]["LL-Pro-Pro"]["chi_0.94"]["R=1.27"]["k_mon_max"]
    ax.axvspan(k_cut_100, 4e-5, color="#f8d7da", alpha=0.40, label=r"$R=1.27$ no amp. ($>3.0\times 10^{-6}$)")
    for R_val, col in [(1.27, "#1f77b4"), (2.13, "#2ca02c")]:
        sub_m = [r for r in exp5["rac_sweep"] if r["mode"] == "monomer_only" and r["R"] == R_val and r["amplifies"]]
        sub_b = [r for r in exp5["rac_sweep"] if r["mode"] == "monomer_and_dimer" and r["R"] == R_val and r["amplifies"]]
        ax.plot([r["k_rac"] for r in sub_m], [r["Vmin_L"] for r in sub_m], "o-", color=col, ms=3.2,
                label=f"Monomer only, $R={R_val}$")
        ax.plot([r["k_rac"] for r in sub_b], [r["Vmin_L"] for r in sub_b], "s--", color=col, ms=3.2, alpha=0.8,
                label=f"Monomer+dimer, $R={R_val}$")
    ax.axvline(exp5["steen"]["k_Glx_aq_s"], color="gray", ls="--", lw=1.0, label="Free aq. Glx (25°C)")
    ax.axvline(exp5["steen"]["k_Ala_sed_s"], color="orange", ls="--", lw=1.0, label="Sediment Ala (25°C)")
    ax.axvline(k_cut_94, color="#17becf", ls="-.", lw=1.0, label=r"$\chi=0.94$ cutoff ($2.66\times 10^{-6}$)")
    ax.axvline(exp5["yu"]["k_rac_cat"], color="#d62728", ls=":", lw=1.5,
               label=r"Yu (2024) PL+PP ($1.51\times 10^{-5}$)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-14, 3.5e-5)
    ax.set_xlabel(r"Racemization rate constant $k_{\mathrm{rac}}$ (s$^{-1}$)")
    ax.set_ylabel(r"Conditional $V_{\min}$ (L) for 99% ($g=4\times10^{-14}$)")
    ax.set_title(r"(c) Conditional $V_{\min}$ (Below Cutoff)")
    ax.legend(fontsize=5.9, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_hb_and_soai_phase.png"), dpi=160)
    plt.close(fig)

    # Fig 5: Master Feasibility Window (Volume vs Duration / Timescale) across ALL networks!
    fig, ax = plt.subplots(figsize=(11.6, 5.4))
    t_grid_s = np.geomspace(1e1, 1e14, 400)
    V_max_mol = 1e3 * (8 * math.pi * ct.D_MOL_WATER * t_grid_s) ** 1.5
    V_max_turb6 = 1e3 * (8 * math.pi * 1e-6 * t_grid_s) ** 1.5
    V_max_turb4 = 1e3 * (8 * math.pi * 1e-4 * t_grid_s) ** 1.5
    ax.fill_between(t_grid_s / ct.YR_S, V_max_mol, 1e22, color="#dddddd", alpha=0.35, label="Above molecular diffusion $V_{\\max,\\mathrm{mol}}$")
    ax.plot(t_grid_s / ct.YR_S, V_max_mol, "k-", lw=1.6, label=r"$V_{\max}$ ($D_{\mathrm{mol}}=10^{-9}\ \mathrm{m^2/s}$)")
    ax.plot(t_grid_s / ct.YR_S, V_max_turb6, "k--", lw=1.2, label=r"$V_{\max}$ ($D_{\mathrm{turb}}=10^{-6}\ \mathrm{m^2/s}$)")
    ax.plot(t_grid_s / ct.YR_S, V_max_turb4, "k:", lw=1.2, label=r"$V_{\max}$ ($D_{\mathrm{turb}}=10^{-4}\ \mathrm{m^2/s}$)")
    ax.axhline(1.3e21, color="#003366", ls="-.", lw=1.0, alpha=0.7, label=r"Earth ocean ($1.3\times10^{21}$ L)")
    ax.axhline(1e-2, color="#666666", ls=":", lw=0.9, alpha=0.7)

    # Plot points for each network at g = 4.034e-14 (1e-10 J/mol) and Ala PVED
    # Soai (R=2, 1e-10)
    s_pt = [r for r in exp4 if r["K_het_over_hom"] == 2.0 and r["dE_label"] == "pved_high_1e-10"][0]
    ax.scatter([s_pt["t_sat_s"] / ct.YR_S], [s_pt["Vmin_L"]], s=90, marker="^", color="#9467bd", zorder=5,
               label=r"Soai (Trapp 2020, $10^{-10}$ J/mol)")
    # Hochberg Table 2 SS
    ax.scatter([exp1["analytic_t2"]["t_sat_ss_s"] / ct.YR_S], [exp1["analytic_t2"]["Vmin_ss_L_1e10"]],
               s=90, marker="D", color="#8c564b", zorder=5, label=r"Hochberg Table 2 SS ($10^{-10}$ J/mol)")
    # Kondepudi & Nelson (1985) benchmark (4e9 L lake, 1e4 yr, g=1e-17)
    ax.scatter([1.0e4], [4.0e9], s=95, marker="*", color="#ff7f0e", zorder=5,
               label=r"Kondepudi–Nelson (1985) ($g\sim 10^{-17}$, well-mixed)")
    # HB 1-comp no k_bg
    hb1 = [c["result"] for c in exp5["cstr_cases"] if c["label"] == "PP_Deng25_nobg_K1e-4_0.1M_1e-10"][0]
    ax.scatter([hb1["t_sat_s"] / ct.YR_S], [hb1["Vmin_L"]], s=95, marker="s", color="#2ca02c", zorder=5,
               label=r"HB 1-comp ($k_{\mathrm{bg}}=0$, $10^{-10}$ J/mol)")
    # HB 1-comp Ala PVED
    hb1a = [c["result"] for c in exp5["cstr_cases"] if c["label"] == "PP_Deng25_nobg_K1e-4_0.1M_AlaPVED"][0]
    ax.scatter([hb1a["t_sat_s"] / ct.YR_S], [hb1a["Vmin_L"]], s=95, marker="s", facecolors="none", edgecolors="#2ca02c", lw=1.8, zorder=5,
               label=r"HB 1-comp ($k_{\mathrm{bg}}=0$, Ala PVED)")
    # Mass-balanced HB 2-comp with measured k_bg (conditional on suppressed k_rac < 2.7-3.0e-6 s^-1)
    for R_lbl, chi_v, mk, col, desc in [
        ("Deng25C_R1.27", 1.0, "o", "#1f77b4", r"HB 2-comp ($R=1.27, \chi=1.0, 10^{-10}$; supp. $k_{\mathrm{rac}}$)"),
        ("Deng25C_R1.27", 0.94, "v", "#17becf", r"HB 2-comp ($R=1.27, \chi=0.94, 10^{-10}$; supp. $k_{\mathrm{rac}}$)"),
        ("Deng5C_R2.13", 1.0, "P", "#d62728", r"HB 2-comp ($R=2.13, \chi=1.0, 10^{-10}$; supp. $k_{\mathrm{rac}}$)"),
    ]:
        c2 = [r for r in exp5["comp2_cases"] if r["catalyst"] == "LL-Pro-Pro" and r["R_label"] == R_lbl and r["chi"] == chi_v and r["dE_label"] == "PVED_1e-10"][0]
        ax.scatter([c2["t_sat_s"] / ct.YR_S], [c2["Vmin_L"]], s=95, marker=mk, color=col, zorder=5, label=desc)
        if chi_v == 1.0:
            c2a = [r for r in exp5["comp2_cases"] if r["catalyst"] == "LL-Pro-Pro" and r["R_label"] == R_lbl and r["chi"] == chi_v and r["dE_label"] == "Ala_6e-13"][0]
            ax.scatter([c2a["t_sat_s"] / ct.YR_S], [c2a["Vmin_L"]], s=95, marker=mk, facecolors="none", edgecolors=col, lw=1.8, zorder=5,
                       label=f"  same, Ala PVED ($6\\times10^{{-13}}$ J/mol)")

    ax.text(
        0.02, 0.93,
        "Note: HB 2-comp points assume monomer racemization suppressed\n"
        r"below $2.66\text{–}3.01\times 10^{-6}\ \mathrm{s}^{-1}$ (evaluated at sediment Ala $2.3\times 10^{-11}\ \mathrm{s}^{-1}$)." + "\n"
        r"At Yu (2024) measured PL+PP $1.51\times 10^{-5}\ \mathrm{s}^{-1}$, $R=1.27$ does not amplify ($\rho\approx 0.96$).",
        transform=ax.transAxes, fontsize=7.3, verticalalignment="top",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#fff8e1", edgecolor="#d62728", alpha=0.92),
    )

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-6, 3e6)
    ax.set_ylim(1e-4, 1e22)
    ax.set_xlabel(r"Amplification duration $t_{\mathrm{sat}}$ (yr)")
    ax.set_ylabel(r"Minimum shot-noise volume $V_{\min}$ / mixing volume $V_{\max}$ (L)")
    ax.set_title("Master Feasibility Map: 99% PVED Sign Selection vs Mixing & Shot Noise")
    ax.legend(fontsize=7.0, loc="upper left", bbox_to_anchor=(1.01, 1.0), borderaxespad=0.0, ncol=1)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig5_master_feasibility_window.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def main():
    t0 = time.time()
    exp1 = run_hochberg_audit()
    exp2 = run_gillespie_and_colored_ou()
    exp3 = run_mixing_and_allencahn()
    exp4, exp4_ssa = run_soai_analysis()
    exp5 = run_hb_analysis()
    make_figures(exp1, exp2, exp3, exp4, exp5)

    def clean(obj):
        if isinstance(obj, dict):
            return {str(k): clean(v) for k, v in obj.items()}
        if isinstance(obj, (list, tuple)):
            return [clean(v) for v in obj]
        if isinstance(obj, (np.floating, np.integer)):
            return obj.item()
        if isinstance(obj, (np.bool_,)):
            return bool(obj)
        if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
            return str(obj)
        return obj

    summary = dict(
        hochberg_audit=dict(
            analytic_t2=exp1["analytic_t2"],
            analytic_t3=exp1["analytic_t3"],
            analytic_alt_high_kma=exp1["analytic_alt_high_kma"],
            sim_results=exp1["sim_results"],
            scale_check=exp1["scale_check"],
            ll_audit=exp1["ll_audit"],
        ),
        gillespie_and_ou=dict(
            gillespie_rows=exp2["gillespie_rows"],
            ramp_rows=exp2["ramp_rows"],
            ou_rows=exp2["ou_rows"],
        ),
        mixing_and_allencahn=dict(
            rd_rows=exp3["rd_rows"],
            V_eff_continuum_1D=exp3["V_eff_continuum_1D"],
            ac_bias=exp3["ac_bias"],
        ),
        soai_ml2=exp4,
        soai_gillespie_ssa=exp4_ssa,
        hb_2025=dict(
            yu=exp5["yu"],
            deng=exp5["deng"],
            steen=exp5["steen"],
            sc_theorem=exp5["sc_theorem"],
            cstr_cases=exp5["cstr_cases"],
            C0_min_with_bg=exp5["C0_min_with_bg"],
            f1_full_replace=exp5["f1_full_replace"],
            mc_pairing=exp5["mc_pairing"],
            mc_full_cycle=exp5["mc_full_cycle"],
            comp2_cases=exp5["comp2_cases"],
            comp2_2nd_order_check=exp5["comp2_2nd_order_check"],
            rac_sweep=exp5["rac_sweep"],
            cyc_mc=exp5["cyc_mc"],
            tau_sweep=exp5["tau_sweep"],
            k_rac_max=exp5["k_rac_max"],
            thermal_barrier_sweep=exp5["thermal_barrier_sweep"],
            nonlinear_fixed_points=exp5["nonlinear_fixed_points"],
            heterodimer_activity_cutoffs=exp5["heterodimer_activity_cutoffs"],
            discrete_cycle_mixing_check=exp5["discrete_cycle_mixing_check"],
            hb_cstr_gillespie_ssa=exp5["hb_cstr_gillespie_ssa"],
            init_cond_checks=exp5["init_cond_checks"],
            dilute_monomer_sweep=exp5["dilute_monomer_sweep"],
            temp_window_pD75=exp5["temp_window_pD75"],
            pved_pathway_audit=exp5["pved_pathway_audit"],
            seasonal_temp_swing=exp5["seasonal_temp_swing"],
            yu_racemization_audit=exp5["yu_racemization_audit"],
        ),
        runtime_s=time.time() - t0,
    )
    conv = dict(
        hochberg_dt=exp1["conv_dt"],
        hochberg_n_runs=exp1["conv_n"],
        colored_ou_dt=exp2["ou_conv_dt"],
        rd_1d_grid=exp3["rd_conv"],
        allen_cahn_grid_dt=exp3["ac_conv"],
        hb2_mc_N_conv=exp5["hb2_mc_N_conv"],
        hb2_mc_krac_N_conv=exp5["hb2_mc_krac_N_conv"],
    )
    with open(os.path.join(OUT_DIR, "results_summary.json"), "w") as f:
        json.dump(clean(summary), f, indent=2)
    with open(os.path.join(OUT_DIR, "convergence_tables.json"), "w") as f:
        json.dump(clean(conv), f, indent=2)

    print(f"\nDONE in {time.time() - t0:.2f} s. Wrote JSON + 5 PNG figures to {OUT_DIR}")


if __name__ == "__main__":
    main()
