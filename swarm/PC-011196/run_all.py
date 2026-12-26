"""Reproducible numerical experiments, convergence checks, and figures for PC-011196.

Run with:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011196/run_all.py

Outputs (all compact, placed in submission/PC-011196/):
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
# Experiment 4: Soai reaction (Trapp 2020 measured parameters)
# ---------------------------------------------------------------------------

def run_soai_analysis():
    print("[4/6] Running Soai ML2 analysis (Trapp 2020 calibrated)...", flush=True)
    soai_rows = []
    for ratio in [2.0, 4.0, 10.0]:
        for dE_label, dE in [("pved_low_1e-11", 1e-11),
                             ("pved_high_1e-10", 1e-10),
                             ("soai_exp_1e-5", 1e-5)]:
            res = ct.soai_ml2_analyze(K_het_over_hom=ratio, g=ct.g_from_dE(dE))
            res["dE_label"] = dE_label
            res["dE_J_mol"] = dE
            soai_rows.append(res)
    return soai_rows


# ---------------------------------------------------------------------------
# Experiment 5: Higgs-Blackmond (2025) 1-comp & 2-comp with Yu 2024 + Deng 2024
#   + Steen 2013 racemization + direct Monte Carlo verification of 2-comp shot noise!
# ---------------------------------------------------------------------------

@njit(cache=False)
def _hb2_mc_pairing_check(N_m, R, eps_m, fixed_init, n_runs, seed):
    """Exact Monte Carlo verification of Compartment 2 Z2 conservation (fixed_init=True -> Var_cond=0)
    and amplified Binomial input variance (fixed_init=False -> N_m*Var -> (1+R)^2) & G'(0)=R+1."""
    np.random.seed(seed)
    eps_d_sum = 0.0
    eps_d_sq = 0.0
    for _ in range(n_runs):
        if fixed_init:
            nL = N_m // 2
            nD = N_m - nL
        else:
            pL = 0.5 * (1.0 + eps_m)
            nL = 0
            if N_m <= 2000:
                for _ in range(N_m):
                    if np.random.random() < pL:
                        nL += 1
            else:
                nL = int(round(N_m * pL + math.sqrt(N_m * pL * (1.0 - pL)) * np.random.randn()))
                if nL < 0: nL = 0
                if nL > N_m: nL = N_m
            nD = N_m - nL
        nLL = 0
        nDD = 0
        while nL + nD >= 2:
            wLL = 0.5 * nL * (nL - 1)
            wDD = 0.5 * nD * (nD - 1)
            whet = R * nL * nD
            wtot = wLL + wDD + whet
            if wtot <= 0.0:
                break
            u = np.random.random() * wtot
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
    print("[5/6] Running Higgs-Blackmond (2025) 1-comp & 2-comp measured-rate analysis...", flush=True)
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

    # 3. 2-compartment cycling HB WITH MEASURED k_bg!
    # Monte Carlo check of Compartment 2 Z2 conservation (fixed_init -> Var_cond=0)
    # and Binomial variance amplification (Var -> (1+R)^2 / N_m) + slope G'(0) = R+1!
    mc_pairing = []
    for idx, (R_val, N_m) in enumerate([(1.0, 2000), (1.27, 2000), (2.13, 2000), (3.0, 2000), (4.0, 2000)]):
        _, v_cond = _hb2_mc_pairing_check(400, R_val, 0.0, True, 4000, 8000 + idx)
        _, v_bin = _hb2_mc_pairing_check(N_m, R_val, 0.0, False, 8000, 8100 + idx)
        v_formula = ((1.0 + R_val) ** 2) / N_m
        m1, _ = _hb2_mc_pairing_check(4000, R_val, 0.02, False, 4000, 8200 + idx)
        mc_pairing.append(dict(R=R_val, N_m=N_m, var_cond_fixed_init=v_cond,
                               var_mc_binom=v_bin, var_formula_binom=v_formula,
                               rel_err=(v_bin - v_formula) / v_formula,
                               G_slope_mc=m1 / 0.02, G_slope_formula=R_val + 1.0))

    # Full 2-compartment table across catalysts, R, PVED biases, and racemization
    comp2_cases = []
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
                    k_rac=st["k_Ala_sed_s"], g=ct.g_from_dE(dE), D_eff=ct.D_MOL_WATER
                )
                res.update(catalyst=cat_name, R_label=R_label, R=R_val,
                           dE_label=dE_label, dE_J_mol=dE)
                if res["amplifies"]:
                    # Also compute turbulent shallow-pool mixing volume (D_turb = 1e-6, 1e-4 m^2/s)
                    res["Vmax_turb_1e6_L"] = 1e3 * ct.v_eff_continuum(1e-6, res["t_sat_s"], dim=3)
                    res["Vmax_turb_1e4_L"] = 1e3 * ct.v_eff_continuum(1e-4, res["t_sat_s"], dim=3)
                comp2_cases.append(res)

    # Racemization sweep for 2-compartment LL-Pro-Pro, R=1.27 & R=2.13, g=4.034e-14
    rac_sweep = []
    for R_val, kh in [(1.27, khomo_25), (2.13, khomo_5)]:
        for k_rac in np.geomspace(1e-14, 3e-5, 25):
            r = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"],
                                        yu["k_bg"], kh, R_val, 1.0,
                                        k_rac=float(k_rac), g=ct.g_from_dE(1e-10))
            rac_sweep.append(dict(R=R_val, k_rac=float(k_rac), amplifies=r["amplifies"],
                                  rho=r["rho"],
                                  Vmin_L=r.get("Vmin_L"), t_sat_s=r.get("t_sat_s")))

    # Verify discrete-cycle exact SNR formula via Monte Carlo
    base = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                   khomo_25, 1.27, 1.0, k_rac=0.0, g=ct.g_from_dE(1e-10))
    cyc_mc = []
    for idx, snr_t in enumerate([0.2, 0.5, 1.0, 1.5, 2.326, 3.0]):
        sig = 1.0e-3
        beta_g = snr_t * sig / math.sqrt((base["rho"] + 1.0) / (base["rho"] - 1.0))
        p_sim = _hb2_discrete_cycle_mc(base["rho"], beta_g, sig, 60, 8000, 9100 + idx)
        p_th = float(norm.cdf(snr_t))
        cyc_mc.append(dict(snr_target=snr_t, p_sim=p_sim,
                           se=math.sqrt(p_sim * (1 - p_sim) / 8000.0), p_th=p_th))

    # Optimize tau_eff in [0.7, 2.0] for LL-Pro-Pro + Deng 25C (R=1.27) at C_mon=C_dim=0.10 M
    # across PVED scales (including slow-bifurcation tuning right above rho = 1.0!)
    tau_sweep = []
    for tau_eff in [0.7, 0.8, 0.85, 1.0, 1.5, 2.0]:
        r = ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"], yu["k_bg"],
                                    khomo_25, 1.27, tau_eff, k_rac=st["k_Ala_sed_s"],
                                    g=ct.g_from_dE(1e-10))
        r["tau_eff"] = tau_eff
        r["Vmin_1e11_L"] = r["Vmin_L"] * 100.0 if r["amplifies"] else None
        r["Vmin_Ala_L"] = r["Vmin_L"] * (ct.g_from_dE(1e-10) / ct.g_from_dE(ct.PVED_BENCHMARKS["alanine_quack2022"])) ** 2 if r["amplifies"] else None
        if r["amplifies"]:
            r["Vmax_turb_1e6_L"] = 1e3 * ct.v_eff_continuum(1e-6, r["t_sat_s"], dim=3)
        tau_sweep.append(r)

    # Exact k_rac_max where rho = 1 for R=1.27 and R=2.13 (tau_eff=1.0, C_dim=0.10 M)
    k_rac_max = {}
    for R_val, kh in [(1.27, khomo_25), (2.13, khomo_5), (3.0, khomo_5), (4.0, khomo_5)]:
        from scipy.optimize import brentq
        def f_rho(lr):
            return ct.hb_2comp_exact_cycle(0.10, 0.10, pp["k1b"], pp["k2b"],
                                            yu["k_bg"], kh, R_val, 1.0, k_rac=10**lr)["rho"] - 1.0
        k_rac_max[f"R={R_val}"] = float(10 ** brentq(f_rho, -10, -3))

    return dict(yu=yu, deng=dg, steen=st, sc_theorem=sc_theorem,
                cstr_cases=cstr_cases, C0_min_with_bg=C0_min_with_bg,
                mc_pairing=mc_pairing, comp2_cases=comp2_cases,
                rac_sweep=rac_sweep, cyc_mc=cyc_mc, tau_sweep=tau_sweep,
                k_rac_max=k_rac_max)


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
    ax.set_title("Slow Ramp Through Bifurcation")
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

    # Fig 4: HB 1-comp s_c universality + 2-comp racemization sweep
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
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
    ax.set_title(r"HB (2025) 1-Comp CSTR ($k_{\mathrm{bg}}=0$): $R$-Independence")
    ax.legend(fontsize=7.5)

    ax = axes[1]
    for R_val, col in [(1.27, "#1f77b4"), (2.13, "#2ca02c")]:
        sub = [r for r in exp5["rac_sweep"] if r["R"] == R_val and r["amplifies"]]
        ax.plot([r["k_rac"] for r in sub], [r["Vmin_L"] for r in sub], "o-", color=col, ms=4,
                label=f"2-comp Pro–Pro, $R={R_val}$")
    ax.axvline(exp5["steen"]["k_Glx_aq_s"], color="gray", ls="--", lw=1.0, label="Free aq. Glx (25°C)")
    ax.axvline(exp5["steen"]["k_Ala_sed_s"], color="orange", ls="--", lw=1.0, label="Sediment Ala (25°C)")
    ax.axvline(exp5["yu"]["k_rac_cat"], color="#d62728", ls=":", lw=1.2, label="Yu (2024) PL+PP")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(r"Racemization rate constant $k_{\mathrm{rac}}$ (s$^{-1}$)")
    ax.set_ylabel(r"Shot-noise $V_{\min}$ (L) for 99% ($g=4\times10^{-14}$)")
    ax.set_title(r"HB 2-Comp (with measured $k_{\mathrm{bg}}$) vs Racemization")
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_hb_and_soai_phase.png"), dpi=160)
    plt.close(fig)

    # Fig 5: Master Feasibility Window (Volume vs Duration / Timescale) across ALL networks!
    fig, ax = plt.subplots(figsize=(8.8, 5.2))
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
    # HB 1-comp no k_bg
    hb1 = [c["result"] for c in exp5["cstr_cases"] if c["label"] == "PP_Deng25_nobg_K1e-4_0.1M_1e-10"][0]
    ax.scatter([hb1["t_sat_s"] / ct.YR_S], [hb1["Vmin_L"]], s=95, marker="s", color="#2ca02c", zorder=5,
               label=r"HB 1-comp ($k_{\mathrm{bg}}=0$, $10^{-10}$ J/mol)")
    # HB 1-comp Ala PVED
    hb1a = [c["result"] for c in exp5["cstr_cases"] if c["label"] == "PP_Deng25_nobg_K1e-4_0.1M_AlaPVED"][0]
    ax.scatter([hb1a["t_sat_s"] / ct.YR_S], [hb1a["Vmin_L"]], s=95, marker="s", facecolors="none", edgecolors="#2ca02c", lw=1.8, zorder=5,
               label=r"HB 1-comp ($k_{\mathrm{bg}}=0$, Ala PVED)")
    # HB 2-comp with measured k_bg (R=1.27, 25C, and R=2.13, 5C)
    for R_lbl, mk, col, desc in [
        ("Deng25C_R1.27", "o", "#1f77b4", r"HB 2-comp + $k_{\mathrm{bg}}$ ($R=1.27, 10^{-10}$)"),
        ("Deng5C_R2.13", "P", "#d62728", r"HB 2-comp + $k_{\mathrm{bg}}$ ($R=2.13, 10^{-10}$)"),
    ]:
        c2 = [r for r in exp5["comp2_cases"] if r["catalyst"] == "LL-Pro-Pro" and r["R_label"] == R_lbl and r["dE_label"] == "PVED_1e-10"][0]
        ax.scatter([c2["t_sat_s"] / ct.YR_S], [c2["Vmin_L"]], s=95, marker=mk, color=col, zorder=5, label=desc)
        c2a = [r for r in exp5["comp2_cases"] if r["catalyst"] == "LL-Pro-Pro" and r["R_label"] == R_lbl and r["dE_label"] == "Ala_6e-13"][0]
        ax.scatter([c2a["t_sat_s"] / ct.YR_S], [c2a["Vmin_L"]], s=95, marker=mk, facecolors="none", edgecolors=col, lw=1.8, zorder=5,
                   label=f"  same, Ala PVED ($6\\times10^{{-13}}$ J/mol)")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1e-6, 3e6)
    ax.set_ylim(1e-4, 1e22)
    ax.set_xlabel(r"Amplification duration $t_{\mathrm{sat}}$ (yr)")
    ax.set_ylabel(r"Minimum shot-noise volume $V_{\min}$ / mixing volume $V_{\max}$ (L)")
    ax.set_title("Master Feasibility Map: 99% PVED Sign Selection vs Mixing & Shot Noise")
    ax.legend(fontsize=7.2, loc="upper left", ncol=1)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig5_master_feasibility_window.png"), dpi=160)
    plt.close(fig)


def main():
    t0 = time.time()
    exp1 = run_hochberg_audit()
    exp2 = run_gillespie_and_colored_ou()
    exp3 = run_mixing_and_allencahn()
    exp4 = run_soai_analysis()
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
        hb_2025=dict(
            yu=exp5["yu"],
            deng=exp5["deng"],
            steen=exp5["steen"],
            sc_theorem=exp5["sc_theorem"],
            cstr_cases=exp5["cstr_cases"],
            C0_min_with_bg=exp5["C0_min_with_bg"],
            mc_pairing=exp5["mc_pairing"],
            comp2_cases=exp5["comp2_cases"],
            rac_sweep=exp5["rac_sweep"],
            cyc_mc=exp5["cyc_mc"],
            tau_sweep=exp5["tau_sweep"],
            k_rac_max=exp5["k_rac_max"],
        ),
        runtime_s=time.time() - t0,
    )
    conv = dict(
        hochberg_dt=exp1["conv_dt"],
        hochberg_n_runs=exp1["conv_n"],
        colored_ou_dt=exp2["ou_conv_dt"],
        rd_1d_grid=exp3["rd_conv"],
        allen_cahn_grid_dt=exp3["ac_conv"],
    )
    with open(os.path.join(OUT_DIR, "results_summary.json"), "w") as f:
        json.dump(clean(summary), f, indent=2)
    with open(os.path.join(OUT_DIR, "convergence_tables.json"), "w") as f:
        json.dump(clean(conv), f, indent=2)

    print(f"\nDONE in {time.time() - t0:.2f} s. Wrote JSON + 5 PNG figures to {OUT_DIR}")


if __name__ == "__main__":
    main()
