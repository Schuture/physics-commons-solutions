#!/usr/bin/env python3
"""Extended sensitivity & spatiotemporal propagation audits for PC-014239 (~5 min on 1 core).

Covers:
  1. EAST #75609 curvature-penalized joint (ne, a/Ln) spline homotopy (continuous Pareto frontier
     from exact Hermite limit to smooth monotone a/Ln within <=1.7% ne error and <=0.02 R/Ln error).
  2. EAST #75609 LFS Shafranov R-vs-rho mapping factor (1.058x on [0.28, 0.49]) and fine-grid
     convergence check (N_r=90, dt=0.10 ms, n_picard=25) on Int_aLn_ne vs Herm_lnne.
  3. ADITYA-U #36136 spatiotemporal propagation audit: causal finite-speed inward-propagating
     flattening fronts (v_n = 15..200 m/s vs synchronous v_n = inf) and self-consistent 1D
     diffusive particle-transport gas puffs (D_n = 0.8, 1.5, 3.0 m^2/s) in QLKNN10D & FluidITGTEM.
  4. EAST #75609 multi-channel interior ECE validation at rho=0.21 (comparing all stored
     reconstructions against data/east_fig3_Te_rho0.21.csv) and time-resolved FTC audit on [0.28, 0.49].
  5. ADITYA-U #36136 Ohmic-heating audit: frozen-j0 causal fronts, fine-grid (N_r=90, dt=0.05 ms,
     p=25) convergence, and coupled 1D Spitzer resistive current-diffusion PDE (mu_0 d(sigma E)/dt =
     (1/r) d(r dE/dr)/dr) verified in the high-sigma limit and on EAST #75609 (tau_J01 = 580 ms).
  6. Generates figures/fig5_pareto_and_causal.png and results/extended_checks.json (+ CSVs).
"""
import json
import os
import time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import PchipInterpolator
from scipy.linalg import cho_factor, cho_solve

import qlknn_model as qm
import simulate_cold_pulse as sc
import supplement_checks as sup

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
OUT = os.path.join(ROOT, "results")
FIGS = os.path.join(ROOT, "figures")
os.makedirs(OUT, exist_ok=True)
os.makedirs(FIGS, exist_ok=True)


def run_east_homotopy(qlk, fluid_cal):
    """Curvature-penalized joint (ne, a/Ln) spline homotopy for EAST #75609."""
    print("=== 1. EAST #75609 Curvature-Penalized Joint (ne, a/Ln) Spline Homotopy ===")
    Te0_e, make_Ti0_e, _, _, _, Tbc59_e, _, _, _ = sc.make_smooth_east_profiles()
    Ti0_e = make_Ti0_e(0.50, 0.45)
    R_e, a_e, B_e, Ip_e = 1.87, 0.45, 2.24, 4.5e5

    rhos = np.array([0.08, 0.28, 0.49, 0.72, 0.86])
    t_grid = np.linspace(-5.0, 105.0, 221)
    ne_raw = {}; aLn_raw = {}
    for rr in rhos:
        dfn = pd.read_csv(os.path.join(DATA, f"east_fig3_ne_rho{rr:.2f}.csv"))
        dfa = pd.read_csv(os.path.join(DATA, f"east_fig3_aLn_rho{rr:.2f}.csv"))
        ne_raw[rr] = np.interp(t_grid, dfn.t_ms.values,
                               pd.Series(dfn.iloc[:, 1].values).rolling(5, center=True, min_periods=1).mean().values * 1e19)
        aLn_raw[rr] = np.interp(t_grid, dfa.t_ms.values,
                                pd.Series(dfa.iloc[:, 1].values).rolling(5, center=True, min_periods=1).mean().values)

    ne_base = np.array([ne_raw[rr][t_grid < 0].mean() for rr in rhos])
    aLn_base = np.array([aLn_raw[rr][t_grid < 0].mean() for rr in rhos])
    ramp = np.where(t_grid <= 0.0, 0.0, 1.0 - np.exp(-np.maximum(t_grid, 0.0) / 0.8))
    ne_ramped = ne_base[:, None] + (np.vstack([ne_raw[rr] for rr in rhos]) - ne_base[:, None]) * ramp[None, :]
    aLn_ramped = aLn_base[:, None] + (np.vstack([aLn_raw[rr] for rr in rhos]) - aLn_base[:, None]) * ramp[None, :]

    M = 87
    rho_g = np.linspace(0.0, 0.86, M)
    h = rho_g[1] - rho_g[0]
    ki = [int(round(r / h)) for r in rhos]
    H_n = np.zeros((5, M)); H_g = np.zeros((6, M)); D2 = np.zeros((M - 2, M))
    for i, k in enumerate(ki):
        H_n[i, k] = 1.0
    H_g[0, 0] = -1.0 / h; H_g[0, 1] = 1.0 / h
    for i, k in enumerate(ki):
        if k == M - 1:
            H_g[i + 1, k - 2] = 0.5 / h; H_g[i + 1, k - 1] = -2.0 / h; H_g[i + 1, k] = 1.5 / h
        else:
            H_g[i + 1, k - 1] = -0.5 / h; H_g[i + 1, k + 1] = 0.5 / h
    for i in range(M - 2):
        D2[i, i] = 1.0 / (h ** 2); D2[i, i + 1] = -2.0 / (h ** 2); D2[i, i + 2] = 1.0 / (h ** 2)

    w_n = np.array([1.0, 1.0, 1.0, 1.0, 0.25]) / (0.01 ** 2)
    w_g = np.array([4.0, 1.0, 1.0, 1.0, 1.0, 0.5]) / (0.025 ** 2)
    W_n = np.diag(w_n); W_g = np.diag(w_g)
    Yn = np.log(ne_base); Yg = np.concatenate([[0.0], aLn_base])
    Yna = np.log(ne_ramped); Yga = np.vstack([np.zeros((1, len(t_grid))), aLn_ramped])

    rows = []
    fluid_lams = {1e-3, 1.0, 3.0, 10.0}
    for lam in [1e-3, 1e-2, 0.1, 0.3, 1.0, 3.0, 10.0]:
        A = H_n.T @ W_n @ H_n + H_g.T @ W_g @ H_g + (lam * h) * (D2.T @ D2)
        cf = cho_factor(A)
        fb = cho_solve(cf, H_n.T @ (w_n * Yn) + H_g.T @ (w_g * Yg))
        Fa = cho_solve(cf, H_n.T @ (w_n[:, None] * Yna) + H_g.T @ (w_g[:, None] * Yga))

        ne_err = float(np.max(np.abs(np.exp(fb[ki[:4]]) / ne_base[:4] - 1.0)) * 100.0)
        An_err = float(np.max(np.abs((R_e / a_e) * ((H_g[1:] @ fb)[:3] - aLn_base[:3]))))
        An_prof = -(R_e / a_e) * np.gradient(fb, h)
        gm = (rho_g >= 0.28) & (rho_g <= 0.49)
        An_gap_max = float(An_prof[gm].max())
        An_436 = float(np.interp(0.436, rho_g, An_prof))
        An_49 = float(np.interp(0.49, rho_g, An_prof))

        cache = {}
        def make_ne_f(fb=fb, Fa=Fa, cache=cache):
            def ne_f(rho, t_ms):
                key = (len(rho), float(rho[-1]))
                if key not in cache:
                    cache[key] = (
                        np.exp(np.interp(rho, rho_g, fb)),
                        np.vstack([np.exp(np.interp(rho, rho_g, Fa[:, j])) for j in range(len(t_grid))]),
                    )
                b, d = cache[key]
                if t_ms <= 0:
                    return np.maximum(b, 1e17)
                j = int(np.clip(np.searchsorted(t_grid, t_ms), 1, len(t_grid) - 1))
                w = (t_ms - t_grid[j - 1]) / (t_grid[j] - t_grid[j - 1])
                return np.maximum((1.0 - w) * d[j - 1] + w * d[j], 1e17)
            return ne_f

        ne_f = make_ne_f()
        sim = sc.simulate_1d_transport(
            a_e, R_e, B_e, Ip_e, 0.59, Te0_e, ne_f, Ti0_fn=Ti0_e,
            q0=1.0, q95=5.55, Zeff=1.8, A_i=2.0, t_end_ms=65.0, dt_ms=0.25, N_r=45,
            Te_bc_fn=Tbc59_e, chi_bg_const=0.35, qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
            n_picard=25, relax=0.25,
        )
        sm = sc.summarize_sim(sim, obs_rho=0.08, t_win=65.0)
        row = {
            "lambda": lam, "max_ne_err_pct_rho072": ne_err, "max_An_err_rho049": An_err,
            "An_gap_max": An_gap_max, "An_436": An_436, "An_49": An_49,
            "qlk_max_dTe_pct": sm["max_dTe_pct"], "qlk_t_peak_ms": sm["t_peak_ms"],
            "qlk_mean_28_35_pct": sm["mean_28_35_pct"], "qlk_min_dTe_pct": sm["min_dTe_pct"],
            "qlk_TEM43": sm["tem_frac_43_t0"], "qlk_res": sm["max_picard_res"],
            "fluid_max_dTe_pct": None, "fluid_mean_28_35_pct": None, "fluid_TEM43": None,
        }
        if lam in fluid_lams:
            simf = sc.simulate_1d_transport(
                a_e, R_e, B_e, Ip_e, 0.59, Te0_e, ne_f, Ti0_fn=Ti0_e,
                q0=1.0, q95=5.55, Zeff=1.8, A_i=2.0, t_end_ms=65.0, dt_ms=0.25, N_r=45,
                Te_bc_fn=Tbc59_e, chi_bg_const=0.35, fluid=fluid_cal, use_fluid=True,
                ohmic_mode="fixed", dndt_mode="enthalpy", n_picard=25, relax=0.25,
            )
            smf = sc.summarize_sim(simf, obs_rho=0.08, t_win=65.0)
            row["fluid_max_dTe_pct"] = smf["max_dTe_pct"]
            row["fluid_mean_28_35_pct"] = smf["mean_28_35_pct"]
            row["fluid_TEM43"] = smf["tem_frac_43_t0"]
            row["fluid_res"] = smf["max_picard_res"]
        rows.append(row)
        fl_s = f" | Fluid={row['fluid_max_dTe_pct']:+.2f}% (mean {row['fluid_mean_28_35_pct']:+.2f}%)" if row["fluid_max_dTe_pct"] is not None else ""
        print(f"  lam={lam:6.3g} | ne_err={ne_err:4.2f}%, An_err={An_err:5.3f} | An_gap={An_gap_max:.2f} | "
              f"QLK={sm['max_dTe_pct']:+6.3f}%@{sm['t_peak_ms']:5.2f}ms (mean {sm['mean_28_35_pct']:+6.3f}%){fl_s}")

    pd.DataFrame(rows).to_csv(os.path.join(OUT, "east_homotopy_pareto.csv"), index=False)
    return rows


def run_east_lfs_and_finegrid(qlk):
    """LFS R-vs-rho mapping factor check and fine-grid (N_r=90, dt=0.1 ms, p=25) convergence."""
    print("\n=== 2. EAST #75609 LFS Geometric Factor & Fine-Grid Convergence ===")
    Te0_e, make_Ti0_e, ne_fac_e, An_ov_e, _, Tbc59_e, _, _, _ = sc.make_smooth_east_profiles()
    ne_herm_fac, ne_int_fac, _ = sc.make_east_alt_reconstructions()
    Ti0_e = make_Ti0_e(0.50, 0.45)
    R_e, a_e, B_e, Ip_e = 1.87, 0.45, 2.24, 4.5e5

    lfs_rows = []
    an_fn = An_ov_e(True)
    for mult in [1.000, 1.058, 1.100, 1.150, 1.250]:
        sim = sc.simulate_1d_transport(
            a_e, R_e, B_e, Ip_e, 0.59, Te0_e, ne_fac_e(1.0, True), Ti0_fn=Ti0_e,
            q0=1.0, q95=5.55, Zeff=1.8, A_i=2.0, t_end_ms=65.0, dt_ms=0.25, N_r=45,
            Te_bc_fn=Tbc59_e, chi_bg_const=0.35, qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
            n_picard=25, relax=0.25, An_override_fn=(lambda rf, tm, m=mult: m * an_fn(rf, tm)),
        )
        sm = sc.summarize_sim(sim, obs_rho=0.08, t_win=65.0)
        i436 = int(np.argmin(np.abs(sim["rho_f"] - 0.436)))
        row = {
            "test": f"directAn_x{mult:.3f}", "An_mult": mult, "N_r": 45, "dt_ms": 0.25,
            "An_436_t0": float(sim["An"][0, i436]), "max_dTe_pct": sm["max_dTe_pct"],
            "t_peak_ms": sm["t_peak_ms"], "mean_28_35_pct": sm["mean_28_35_pct"],
            "min_dTe_pct": sm["min_dTe_pct"], "TEM43": sm["tem_frac_43_t0"], "res": sm["max_picard_res"],
        }
        lfs_rows.append(row)
        print(f"  An_mult={mult:.3f} (An436={row['An_436_t0']:.2f}): max={sm['max_dTe_pct']:+6.3f}%@{sm['t_peak_ms']:5.2f}ms | mean[28,35]={sm['mean_28_35_pct']:+6.3f}% | TEM43={sm['tem_frac_43_t0']:.2f}")

    fg_rows = []
    for lbl, nef in [("Int_aLn_ne_N90_dt0.1", ne_int_fac(1.0, True)), ("Herm_lnne_N90_dt0.1", ne_herm_fac(1.0, True))]:
        sim = sc.simulate_1d_transport(
            a_e, R_e, B_e, Ip_e, 0.59, Te0_e, nef, Ti0_fn=Ti0_e,
            q0=1.0, q95=5.55, Zeff=1.8, A_i=2.0, t_end_ms=65.0, dt_ms=0.10, N_r=90,
            Te_bc_fn=Tbc59_e, chi_bg_const=0.35, qlk=qlk, ohmic_mode="fixed", dndt_mode="enthalpy",
            n_picard=25, relax=0.25,
        )
        sm = sc.summarize_sim(sim, obs_rho=0.08, t_win=65.0)
        i436 = int(np.argmin(np.abs(sim["rho_f"] - 0.436)))
        row = {
            "test": lbl, "An_mult": 1.0, "N_r": 90, "dt_ms": 0.10,
            "An_436_t0": float(sim["An"][0, i436]), "max_dTe_pct": sm["max_dTe_pct"],
            "t_peak_ms": sm["t_peak_ms"], "mean_28_35_pct": sm["mean_28_35_pct"],
            "min_dTe_pct": sm["min_dTe_pct"], "TEM43": sm["tem_frac_43_t0"], "res": sm["max_picard_res"],
        }
        fg_rows.append(row)
        print(f"  {lbl:22s}: max={sm['max_dTe_pct']:+6.3f}%@{sm['t_peak_ms']:5.2f}ms | mean[28,35]={sm['mean_28_35_pct']:+6.3f}% | min={sm['min_dTe_pct']:+6.2f}% | res={sm['max_picard_res']:.2e}")

    pd.DataFrame(lfs_rows + fg_rows).to_csv(os.path.join(OUT, "east_lfs_and_finegrid.csv"), index=False)
    return {"lfs_scaling": lfs_rows, "fine_grid": fg_rows}


def run_aditya_spatiotemporal(qlk, fluid_cal):
    """ADITYA-U #36136 causal finite-speed inward fronts & 1D diffusive gas puffs."""
    print("\n=== 3. ADITYA-U #36136 Spatiotemporal Propagation Audit ===")
    dfa = pd.read_csv(os.path.join(DATA, "aditya_fig1_profiles.csv"))
    R_a, a_a, B_a, Ip_a = 0.75, 0.25, 1.2, 1.5e5
    Te0_a = PchipInterpolator(dfa.rho.values, dfa.Te_before_eV.values, extrapolate=True)
    neb_a = PchipInterpolator(dfa.rho.values, dfa.ne_before_1e19.values * 1e19, extrapolate=True)
    nea_a = PchipInterpolator(dfa.rho.values, dfa.ne_after_1e19.values * 1e19, extrapolate=True)
    Tbc_a = lambda t: float(Te0_a(0.85)) * (1.0 - 0.25 * (1.0 - np.exp(-max(t, 0.0) / 0.5)) * np.exp(-max(t, 0.0) / 6.0))

    rows = []
    # (a) Causal finite-speed inward-propagating flattening fronts
    for uf, mtag in [(False, "QLKNN10D"), (True, "FluidITGTEM")]:
        for vn in [15.0, 25.0, 50.0, 100.0, 200.0, np.inf]:
            def make_causal_ne(vn=vn):
                def ne_fn(rho, t_ms):
                    if t_ms <= 0:
                        return neb_a(rho)
                    if np.isinf(vn):
                        t_loc = np.full_like(rho, t_ms, dtype=np.float64)
                    else:
                        delay_ms = np.maximum(0.85 - rho, 0.0) * a_a / vn * 1e3
                        t_loc = np.maximum(t_ms - delay_ms, 0.0)
                    f = (1.0 - np.exp(-t_loc / 0.5)) * np.exp(-np.maximum(t_loc - 1.0, 0.0) / 8.0)
                    return (1.0 - f) * neb_a(rho) + f * nea_a(rho)
                return ne_fn
            sim = sc.simulate_1d_transport(
                a_a, R_a, B_a, Ip_a, 0.85, Te0_a, make_causal_ne(), Ti_Te_0=1.0 / 3.0,
                q0=1.0, q95=4.0, Zeff=2.0, A_i=1.0, t_end_ms=14.0, dt_ms=0.1, N_r=45,
                Te_bc_fn=Tbc_a, chi_bg_const=0.5, qlk=qlk, fluid=(fluid_cal if uf else None),
                use_fluid=uf, ohmic_mode="fixed", dndt_mode="enthalpy",
            )
            sm = sc.summarize_sim(sim, obs_rho=0.05, t_win=14.0)
            row = {
                "family": "synchronous" if np.isinf(vn) else "causal_front",
                "model": mtag, "param_name": "v_n_ms", "param_val": (None if np.isinf(vn) else float(vn)),
                "max_dTe0_pct": sm["max_dTe0_pct"], "max_dTe0_eV": sm["max_dTe0_eV"],
                "t_peak_ms": sm["t_peak_ms"], "min_dTe_pct": sm["min_dTe_pct"], "t_half_ne_ms": None,
            }
            rows.append(row)
            vlbl = "inf(sync)" if np.isinf(vn) else f"{vn:5.1f}m/s"
            print(f"  [{mtag:11s} v_n={vlbl:>9s}] dTe0={sm['max_dTe0_pct']:+5.2f}% ({sm['max_dTe0_eV']:+4.1f}eV)@{sm['t_peak_ms']:4.2f}ms | min={sm['min_dTe_pct']:+5.2f}%")

    # (b) Self-consistent 1D diffusive particle-transport gas puff
    def make_diffusive_ne(D_n=1.5, rho_dep=0.78, w_dep=0.10, dbar_target=0.25):
        N = 101
        r = np.linspace(0.0, a_a, N); dr = r[1] - r[0]; r_f = 0.5 * (r[:-1] + r[1:]); rho = r / a_a
        n0 = np.maximum(neb_a(rho), 5e17)
        qf0 = -D_n * (n0[1:] - n0[:-1]) / dr
        S0 = np.zeros_like(n0)
        S0[0] = r_f[0] * qf0[0] / (0.125 * dr * dr)
        S0[1:-1] = (r_f[1:] * qf0[1:] - r_f[:-1] * qf0[:-1]) / (r[1:-1] * dr)
        g_prof = np.exp(-0.5 * ((rho - rho_dep) / w_dep) ** 2); g_prof[-1] = 0.0
        dt = 0.05e-3; n_steps = int(round(14.0 / 0.05)); t_arr = np.arange(n_steps + 1) * 0.05

        def evolve_ne(amp):
            n = n0.copy(); hist = np.zeros((n_steps + 1, N)); hist[0] = n0
            for k in range(1, n_steps + 1):
                s_t = 1.0 if (0.0 < t_arr[k] <= 1.0) else 0.0
                S = S0 + amp * s_t * g_prof
                lo = np.zeros(N - 1); dg = np.zeros(N); up = np.zeros(N - 1); rh = np.zeros(N)
                c0 = r_f[0] * D_n / (0.125 * dr * dr * dr)
                dg[0] = 1.0 / dt + c0; up[0] = -c0; rh[0] = n[0] / dt + S[0]
                ri = r[1:-1]; cl = r_f[:-1] * D_n / (ri * dr * dr); cr = r_f[1:] * D_n / (ri * dr * dr)
                lo[:-1] = -cl; up[1:] = -cr; dg[1:-1] = 1.0 / dt + cl + cr; rh[1:-1] = n[1:-1] / dt + S[1:-1]
                dg[-1] = 1.0; rh[-1] = n0[-1]
                n = np.maximum(sc.tridiag_solve(lo, dg, up, rh), 5e17)
                hist[k] = n
            return hist

        h1 = evolve_ne(1e22)
        dbar_unit = (h1.mean(axis=1).max() - n0.mean()) / n0.mean()
        hist = evolve_ne(1e22 * (dbar_target / max(dbar_unit, 1e-9)))
        dbar = (hist.mean(axis=1) - n0.mean()) / n0.mean()
        t_ne_pk = float(t_arr[np.argmax(dbar)])
        after = np.where((t_arr > t_ne_pk) & (dbar <= 0.5 * dbar.max()))[0]
        t_half = float(t_arr[after[0]] - t_ne_pk) if len(after) else None

        def ne_fn(rho_q, t_ms):
            if t_ms <= 0:
                return np.interp(rho_q, rho, n0)
            j = int(np.clip(np.searchsorted(t_arr, t_ms), 1, len(t_arr) - 1))
            w = (t_ms - t_arr[j - 1]) / (t_arr[j] - t_arr[j - 1])
            return np.interp(rho_q, rho, (1.0 - w) * hist[j - 1] + w * hist[j])
        return ne_fn, t_half

    for D_n in [0.8, 1.5, 3.0]:
        ne_diff, t_half = make_diffusive_ne(D_n=D_n)
        for uf, mtag in [(False, "QLKNN10D"), (True, "FluidITGTEM")]:
            sim = sc.simulate_1d_transport(
                a_a, R_a, B_a, Ip_a, 0.85, Te0_a, ne_diff, Ti_Te_0=1.0 / 3.0,
                q0=1.0, q95=4.0, Zeff=2.0, A_i=1.0, t_end_ms=14.0, dt_ms=0.1, N_r=45,
                Te_bc_fn=Tbc_a, chi_bg_const=0.5, qlk=qlk, fluid=(fluid_cal if uf else None),
                use_fluid=uf, ohmic_mode="fixed", dndt_mode="enthalpy",
            )
            sm = sc.summarize_sim(sim, obs_rho=0.05, t_win=14.0)
            row = {
                "family": "diffusive_puff", "model": mtag, "param_name": "D_n_m2s", "param_val": float(D_n),
                "max_dTe0_pct": sm["max_dTe0_pct"], "max_dTe0_eV": sm["max_dTe0_eV"],
                "t_peak_ms": sm["t_peak_ms"], "min_dTe_pct": sm["min_dTe_pct"], "t_half_ne_ms": t_half,
            }
            rows.append(row)
            print(f"  [{mtag:11s} D_n={D_n:3.1f}m2/s] dTe0={sm['max_dTe0_pct']:+5.2f}% ({sm['max_dTe0_eV']:+4.1f}eV)@{sm['t_peak_ms']:4.2f}ms | t_half={t_half:.2f}ms")

    pd.DataFrame(rows).to_csv(os.path.join(OUT, "aditya_causal_and_diffusive.csv"), index=False)
    return rows


def run_aditya_diffusive_frozenj(qlk, fluid_cal):
    """Verify ADITYA-U 1D diffusive gas-puff timing under physical frozen-j0 Spitzer heating."""
    print("\n=== 5. ADITYA-U #36136 1D Diffusive Puff under Frozen-j0 Spitzer Heating ===")
    dfa = pd.read_csv(os.path.join(DATA, "aditya_fig1_profiles.csv"))
    R_a, a_a, B_a = 0.75, 0.25, 1.2
    Te0_a = PchipInterpolator(dfa.rho.values, dfa.Te_before_eV.values, extrapolate=True)
    neb_a = PchipInterpolator(dfa.rho.values, dfa.ne_before_1e19.values * 1e19, extrapolate=True)
    Tbc_a = lambda t: float(Te0_a(0.85)) * (1.0 - 0.25 * (1.0 - np.exp(-max(t, 0.0) / 0.5)) * np.exp(-max(t, 0.0) / 6.0))

    def make_diffusive_ne(D_n=1.5, rho_dep=0.78, w_dep=0.10, dbar_target=0.25):
        N = 101
        r = np.linspace(0.0, a_a, N); dr = r[1] - r[0]; r_f = 0.5 * (r[:-1] + r[1:]); rho = r / a_a
        n0 = np.maximum(neb_a(rho), 5e17)
        qf0 = -D_n * (n0[1:] - n0[:-1]) / dr
        S0 = np.zeros_like(n0)
        S0[0] = r_f[0] * qf0[0] / (0.125 * dr * dr)
        S0[1:-1] = (r_f[1:] * qf0[1:] - r_f[:-1] * qf0[:-1]) / (r[1:-1] * dr)
        g_prof = np.exp(-0.5 * ((rho - rho_dep) / w_dep) ** 2); g_prof[-1] = 0.0
        dt = 0.05e-3; n_steps = int(round(14.0 / 0.05)); t_arr = np.arange(n_steps + 1) * 0.05
        def evolve_ne(amp):
            n = n0.copy(); hist = np.zeros((n_steps + 1, N)); hist[0] = n0
            for k in range(1, n_steps + 1):
                s_t = 1.0 if (0.0 < t_arr[k] <= 1.0) else 0.0
                S = S0 + amp * s_t * g_prof
                lo = np.zeros(N - 1); dg = np.zeros(N); up = np.zeros(N - 1); rh = np.zeros(N)
                c0 = r_f[0] * D_n / (0.125 * dr * dr * dr)
                dg[0] = 1.0 / dt + c0; up[0] = -c0; rh[0] = n[0] / dt + S[0]
                ri = r[1:-1]; cl = r_f[:-1] * D_n / (ri * dr * dr); cr = r_f[1:] * D_n / (ri * dr * dr)
                lo[:-1] = -cl; up[1:] = -cr; dg[1:-1] = 1.0 / dt + cl + cr; rh[1:-1] = n[1:-1] / dt + S[1:-1]
                dg[-1] = 1.0; rh[-1] = n0[-1]
                n = np.maximum(sc.tridiag_solve(lo, dg, up, rh), 5e17)
                hist[k] = n
            return hist
        h1 = evolve_ne(1e22)
        dbar_unit = (h1.mean(axis=1).max() - n0.mean()) / n0.mean()
        hist = evolve_ne(1e22 * (dbar_target / max(dbar_unit, 1e-9)))
        def ne_fn(rho_q, t_ms):
            if t_ms <= 0:
                return np.interp(rho_q, rho, n0)
            j = int(np.clip(np.searchsorted(t_arr, t_ms), 1, len(t_arr) - 1))
            w = (t_ms - t_arr[j - 1]) / (t_arr[j] - t_arr[j - 1])
            return np.interp(rho_q, rho, (1.0 - w) * hist[j - 1] + w * hist[j])
        return ne_fn

    rows = []
    for D_n in [0.8, 1.5, 3.0]:
        nef = make_diffusive_ne(D_n=D_n)
        for uf, mtag in [(False, "QLKNN10D"), (True, "FluidITGTEM")]:
            sim = sup.sim_frozen_j(
                a_a, R_a, B_a, 0.85, Te0_a, nef, lambda r: Te0_a(r) / 3.0,
                1.0, 4.0, 2.0, 1.0, 14.0, 0.1, 45, Tbc_a, 0.5,
                qlk=qlk, fluid=(fluid_cal if uf else None), use_fluid=uf,
            )
            t = sim["t_ms"]; Te0 = sim["Te"][:, 0]
            d = (Te0 / Te0[0] - 1.0) * 100.0
            row = {
                "model": mtag, "D_n_m2s": float(D_n), "ohmic_mode": "frozen_j0",
                "max_dTe0_pct": float(d.max()), "max_dTe0_eV": float(Te0.max() - Te0[0]),
                "t_peak_ms": float(t[np.argmax(d)]), "min_dTe0_pct": float(d.min()),
            }
            rows.append(row)
            print(f"  [frozen_j0 {mtag:11s} D_n={D_n:3.1f}] dTe0={row['max_dTe0_pct']:+5.2f}%@{row['t_peak_ms']:4.2f}ms | min={row['min_dTe0_pct']:+5.2f}%")
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "aditya_diffusive_frozenj.csv"), index=False)
    return rows


def run_east_rho021_and_time_ftc():
    """Multi-channel EAST #75609 validation at rho=0.21 and time-resolved FTC audit on [0.28, 0.49]."""
    print("\n=== 4. EAST #75609 Multi-Channel rho=0.21 ECE Validation & Time-Resolved FTC ===")
    R_e, a_e = 1.87, 0.45
    R_a = R_e / a_e

    # Experimental rho=0.08 and rho=0.21 ECE channels from Fig. 3
    exp_ch = {}
    for rr in (0.08, 0.21):
        df = pd.read_csv(os.path.join(DATA, f"east_fig3_Te_rho{rr:.2f}.csv"))
        t = df.t_ms.values; y = df.iloc[:, 1].values
        base = float(y[t < 0].mean())
        m28 = float((y[(t >= 28.0) & (t <= 35.0)].mean() / base - 1.0) * 100.0)
        w = (t >= 0.0) & (t <= 65.0)
        pk_idx = int(np.argmax(y[w]))
        pk = float((y[w][pk_idx] / base - 1.0) * 100.0)
        tpk = float(t[w][pk_idx])
        exp_ch[f"rho_{rr:.2f}"] = {"base_eV": base, "mean_28_35_pct": m28, "peak_pct": pk, "t_peak_ms": tpk}
    exp_ratio = exp_ch["rho_0.21"]["mean_28_35_pct"] / exp_ch["rho_0.08"]["mean_28_35_pct"]
    print(f"  Exp rho=0.08: mean[28,35]={exp_ch['rho_0.08']['mean_28_35_pct']:+.2f}%, peak={exp_ch['rho_0.08']['peak_pct']:+.2f}%@{exp_ch['rho_0.08']['t_peak_ms']:.1f}ms")
    print(f"  Exp rho=0.21: mean[28,35]={exp_ch['rho_0.21']['mean_28_35_pct']:+.2f}%, peak={exp_ch['rho_0.21']['peak_pct']:+.2f}%@{exp_ch['rho_0.21']['t_peak_ms']:.1f}ms (ratio 21/08 = {exp_ratio:.2f})")

    # Compare all stored reconstructions in results/east_recon_traces.npz
    z = np.load(os.path.join(OUT, "east_recon_traces.npz"))
    t_sim = z["t_ms"]; rho = z["rho"]
    i08 = int(np.argmin(np.abs(rho - 0.08)))
    i21 = int(np.argmin(np.abs(rho - 0.21)))
    m28 = (t_sim >= 28.0) & (t_sim <= 35.0)
    ch_rows = []
    tags = [
        "directAn_p25", "Int_aLn_ne_p25", "PCHIP_ne_p25", "Herm_lnne_p25",
        "Herm_shift_1p5pct_p25", "Fluid_directAn", "Fluid_Int_aLn_ne",
        "Fluid_PCHIP_ne", "Fluid_Herm_lnne",
    ]
    for tag in tags:
        k = f"{tag}__Te"
        if k not in z:
            continue
        Te = z[k]
        d08 = (Te[:, i08] / Te[0, i08] - 1.0) * 100.0
        d21 = (Te[:, i21] / Te[0, i21] - 1.0) * 100.0
        m08 = float(d08[m28].mean()); m21 = float(d21[m28].mean())
        rat = float(m21 / m08) if abs(m08) > 0.2 else None
        row = {
            "case": tag,
            "rho08_max_pct": float(d08.max()), "rho08_t_peak_ms": float(t_sim[np.argmax(d08)]),
            "rho08_mean_28_35_pct": m08,
            "rho21_max_pct": float(d21.max()), "rho21_t_peak_ms": float(t_sim[np.argmax(d21)]),
            "rho21_mean_28_35_pct": m21, "ratio_21_over_08": rat,
        }
        ch_rows.append(row)
        rs = f"{rat:+.2f}" if rat is not None else "  n/a"
        print(f"  {tag:24s} | 0.08: {m08:+6.2f}% (pk {d08.max():+5.2f}%) | 0.21: {m21:+6.2f}% (pk {d21.max():+5.2f}%@{row['rho21_t_peak_ms']:5.2f}ms) | ratio={rs}")
    pd.DataFrame(ch_rows).to_csv(os.path.join(OUT, "east_rho021_validation.csv"), index=False)

    # Time-resolved FTC consistency on [0.28, 0.49] from t=-2 to 60 ms
    tg = np.array([-2.0, 5.0, 10.0, 15.0, 20.0, 30.0, 45.0, 60.0])
    ne_t = {}; aLn_t = {}
    for rr in (0.28, 0.49):
        dfn = pd.read_csv(os.path.join(DATA, f"east_fig3_ne_rho{rr:.2f}.csv"))
        dfa = pd.read_csv(os.path.join(DATA, f"east_fig3_aLn_rho{rr:.2f}.csv"))
        ne_t[rr] = np.interp(tg, dfn.t_ms.values, pd.Series(dfn.iloc[:, 1].values).rolling(5, center=True, min_periods=1).mean().values)
        aLn_t[rr] = np.interp(tg, dfa.t_ms.values, pd.Series(dfa.iloc[:, 1].values).rolling(5, center=True, min_periods=1).mean().values)

    ftc_rows = []
    for j, tm in enumerate(tg):
        sec = float(-R_a * np.log(ne_t[0.49][j] / ne_t[0.28][j]) / (0.49 - 0.28))
        g28 = float(-R_a * aLn_t[0.28][j])
        g49 = float(-R_a * aLn_t[0.49][j])
        ex = float(sec - max(g28, g49))
        ftc_rows.append({"t_ms": float(tm), "secant_R_Ln": sec, "R_Ln_028": g28, "R_Ln_049": g49,
                         "endpoint_avg": 0.5 * (g28 + g49), "excess_above_max_endpoint": ex})
    pd.DataFrame(ftc_rows).to_csv(os.path.join(OUT, "east_time_ftc.csv"), index=False)
    exs = [r["excess_above_max_endpoint"] for r in ftc_rows]
    print(f"  Time-resolved [0.28, 0.49] FTC secant excess above max endpoint across t=-2..60 ms: min={min(exs):+.2f}, max={max(exs):+.2f}")
    return {"exp_channels": exp_ch, "exp_ratio_21_over_08": float(exp_ratio),
            "rho021_reconstructions": ch_rows, "time_resolved_ftc_028_049": ftc_rows}


def sim_ohmic_current_diffusion(
    a_m, R_m, B0_T, r_bc_frac, Te0_fn, ne_fn, Ti0_fn, q0, q95, Zeff, A_i,
    t_end_ms, dt_ms, N_r, Te_bc_fn, chi_bg, qlk, fluid=None, use_fluid=False,
    dndt_mode="enthalpy", ohmic_mode="diff_constIp", n_picard=25, relax=0.25,
    sigma_scale=1.0,
):
    """Coupled 1D (Te, Ti) + cylindrical Spitzer resistive current-diffusion solver.

    Solves mu_0 * d(sigma_par * E_phi)/dt = (1/r) d/dr (r dE_phi/dr) self-consistently
    with energy transport, where P_ohm(r,t)/P_ohm0(r) = (sigma(r,t)/sigma0(r)) * (E_phi/E0)^2.
      - 'fixed':           P_ohm(r,t) = P_ohm0(r)
      - 'frozen_j0':       P_ohm(r,t)/P_ohm0(r) = (Te/Te0)^(-3/2)
      - 'diff_constIp':    conservative Neumann BC dE_phi/dr|_{r_bc} = 0 (conserves total Ip)
      - 'diff_constVloop': Dirichlet BC E_phi(r_bc, t) = E0
    """
    r_bc = r_bc_frac * a_m
    r = np.linspace(0.0, r_bc, N_r)
    dr = r[1] - r[0]
    r_f = 0.5 * (r[:-1] + r[1:])
    rho = r / a_m; rho_f = r_f / a_m
    q = q0 + (q95 - q0) * (rho / 0.95) ** 2
    smag = np.gradient(np.log(q), np.maximum(rho, 1e-3)) * np.maximum(rho, 1e-3); smag[0] = 0.0
    Te0 = np.maximum(Te0_fn(rho), 10.0)
    Ti0 = np.maximum(Ti0_fn(rho), 10.0)
    ne0 = np.maximum(ne_fn(rho, 0.0), 1e16)
    tr0 = sc.compute_qlk_transport(r, a_m, R_m, B0_T, ne0, Te0, Ti0, q, smag, Zeff=Zeff, A_i=A_i,
                                   qlk=qlk, fluid=fluid, use_fluid=use_fluid)
    chi_e_bg = chi_bg + tr0["chi_e_neo"]
    chi_i_bg = chi_bg + tr0["chi_i_neo"]

    def flux_div(np_, cf, Tp):
        nf = 0.5 * (np_[:-1] + np_[1:])
        qf = -nf * cf * (Tp[1:] - Tp[:-1]) / dr
        d = np.zeros_like(Tp)
        d[0] = (r_f[0] * qf[0]) / (0.125 * dr * dr)
        d[1:-1] = (r_f[1:] * qf[1:] - r_f[:-1] * qf[:-1]) / (r[1:-1] * dr)
        return d

    chi_e0 = tr0["chi_e_turb"] + chi_e_bg
    chi_i0 = tr0["chi_i_turb"] + chi_i_bg
    _, nu_ei0 = qm.calc_nu_star(ne0, Te0, q, R_m, np.maximum(r, 1e-3), Zeff=Zeff)
    nu_eq0 = 1.5 * ne0 * (2.0 * qm.M_E / (A_i * qm.M_PROTON)) * nu_ei0
    S_e0 = flux_div(ne0, chi_e0, Te0) + nu_eq0 * (Te0 - Ti0)
    S_i0 = flux_div(ne0, chi_i0, Ti0) - nu_eq0 * (Te0 - Ti0)
    S_e_pos = np.maximum(S_e0, 0.0)
    S_e_res = S_e0 - S_e_pos

    mu0 = 4.0e-7 * np.pi
    calc_sigma = lambda T: sigma_scale * (np.maximum(T, 5.0) ** 1.5) / (5.2e-5 * Zeff * 15.0)
    sig0 = calc_sigma(Te0)
    E_rel = np.ones(N_r, dtype=np.float64)
    j_rel = sig0 * E_rel

    dt = dt_ms * 1e-3
    n_steps = int(round(t_end_ms / dt_ms))
    t_arr = np.arange(n_steps + 1) * dt_ms
    Te = Te0.copy(); Ti = Ti0.copy(); ne_prev = ne0.copy()
    chi_e_cur = chi_e0.copy(); chi_i_cur = chi_i0.copy()
    Te_h = np.zeros((n_steps + 1, N_r)); Te_h[0] = Te0
    E_h = np.zeros((n_steps + 1, N_r)); E_h[0] = 1.0
    j_h = np.zeros((n_steps + 1, N_r)); j_h[0] = 1.0
    max_res = 0.0

    def solve_E_diff(j_prev, sig_new, bc_type):
        lo = np.zeros(N_r - 1); dg = np.zeros(N_r); up = np.zeros(N_r - 1); rh = np.zeros(N_r)
        cap = mu0 * sig_new / dt
        c0 = r_f[0] / (0.125 * dr * dr * dr)
        dg[0] = cap[0] + c0; up[0] = -c0; rh[0] = mu0 * j_prev[0] / dt
        ri = r[1:-1]
        cl = r_f[:-1] / (ri * dr * dr); cr = r_f[1:] / (ri * dr * dr)
        lo[:-1] = -cl; up[1:] = -cr
        dg[1:-1] = cap[1:-1] + cl + cr
        rh[1:-1] = mu0 * j_prev[1:-1] / dt
        if bc_type == "constIp":
            V_end = 0.5 * (r[-1] ** 2 - r_f[-1] ** 2)
            cend = r_f[-1] / (V_end * dr)
            lo[-1] = -cend; dg[-1] = cap[-1] + cend; rh[-1] = mu0 * j_prev[-1] / dt
        else:
            lo[-1] = 0.0; dg[-1] = 1.0; rh[-1] = 1.0
        return sc.tridiag_solve(lo, dg, up, rh)

    for k in range(1, n_steps + 1):
        t_ms = t_arr[k]
        ne_new = np.maximum(ne_fn(rho, t_ms), 1e16)
        Tbc_e = float(Te_bc_fn(t_ms))
        Tbc_i = float(Ti0[-1] * (Tbc_e / Te0[-1]))
        Te_old = Te.copy(); Ti_old = Ti.copy()
        Te_g = Te_old.copy(); Ti_g = Ti_old.copy()
        ce_p = chi_e_cur.copy(); ci_p = chi_i_cur.copy()
        j_old = j_rel.copy()
        dndt = (ne_new - ne_prev) / dt
        if dndt_mode == "enthalpy":
            diag_dn = -dndt
            int_r = np.zeros(N_r - 1); int_r[0] = -0.125 * dr * dr * dndt[0]
            int_r[1:] = int_r[0] - np.cumsum(r[1:-1] * dr * dndt[1:-1])
            Gn = np.interp(r, r_f, int_r / r_f)
            adv_e = np.zeros(N_r); adv_e[1:-1] = -2.5 * Gn[1:-1] * np.gradient(Te_old, dr)[1:-1]
            adv_i = np.zeros(N_r); adv_i[1:-1] = -2.5 * Gn[1:-1] * np.gradient(Ti_old, dr)[1:-1]
        else:
            diag_dn = np.zeros(N_r); adv_e = np.zeros(N_r); adv_i = np.zeros(N_r)
        for _ in range(n_picard):
            tr = sc.compute_qlk_transport(r, a_m, R_m, B0_T, ne_new, Te_g, Ti_g, q, smag, Zeff=Zeff, A_i=A_i,
                                          qlk=qlk, fluid=fluid, use_fluid=use_fluid)
            chi_e_cur = relax * (tr["chi_e_turb"] + chi_e_bg) + (1.0 - relax) * ce_p
            chi_i_cur = relax * (tr["chi_i_turb"] + chi_i_bg) + (1.0 - relax) * ci_p
            _, nu_ei = qm.calc_nu_star(ne_new, Te_g, q, R_m, np.maximum(r, 1e-3), Zeff=Zeff)
            nu_eq = 1.5 * ne_new * (2.0 * qm.M_E / (A_i * qm.M_PROTON)) * nu_ei
            sig_g = calc_sigma(Te_g)
            if ohmic_mode == "fixed":
                P_fac = np.ones(N_r); E_new = np.ones(N_r)
            elif ohmic_mode == "frozen_j0":
                P_fac = np.clip((Te_g / Te0) ** -1.5, 0.2, 5.0); E_new = (Te_g / Te0) ** -1.5
            elif ohmic_mode == "diff_constIp":
                E_new = solve_E_diff(j_old, sig_g, "constIp")
                P_fac = np.clip((sig_g / sig0) * (E_new ** 2), 0.1, 10.0)
            elif ohmic_mode == "diff_constVloop":
                E_new = solve_E_diff(j_old, sig_g, "constVloop")
                P_fac = np.clip((sig_g / sig0) * (E_new ** 2), 0.1, 10.0)
            else:
                raise ValueError(ohmic_mode)
            S_e = S_e_pos * P_fac + S_e_res

            def step_one(T_o, cf, S_, To, Tbc, adv):
                nf = 0.5 * (ne_new[:-1] + ne_new[1:])
                cf_ = nf * cf / dr
                lo = np.zeros(N_r - 1); dg = np.zeros(N_r); up = np.zeros(N_r - 1); rh = np.zeros(N_r)
                cap = 1.5 * ne_new / dt
                c0 = r_f[0] * cf_[0] / (0.125 * dr * dr)
                dg[0] = cap[0] + c0 + nu_eq[0] + diag_dn[0]; up[0] = -c0
                rh[0] = cap[0] * T_o[0] + S_[0] + nu_eq[0] * To[0] + adv[0]
                ri = r[1:-1]; cl = r_f[:-1] * cf_[:-1] / (ri * dr); cr = r_f[1:] * cf_[1:] / (ri * dr)
                lo[:-1] = -cl; up[1:] = -cr
                dg[1:-1] = cap[1:-1] + cl + cr + nu_eq[1:-1] + diag_dn[1:-1]
                rh[1:-1] = cap[1:-1] * T_o[1:-1] + S_[1:-1] + nu_eq[1:-1] * To[1:-1] + adv[1:-1]
                dg[-1] = 1.0; rh[-1] = Tbc
                return np.clip(sc.tridiag_solve(lo, dg, up, rh), 5.0, 2e4)

            Tn_e = step_one(Te_old, chi_e_cur, S_e, Ti_g, Tbc_e, adv_e)
            Tn_i = step_one(Ti_old, chi_i_cur, S_i0, Tn_e, Tbc_i, adv_i)
            res = float(np.max(np.abs(Tn_e - Te_g) / np.maximum(Te_g, 50.0)))
            Te_g = Tn_e; Ti_g = Tn_i; ce_p = chi_e_cur; ci_p = chi_i_cur
            if res < 1e-4:
                break
        max_res = max(max_res, res)
        Te = Te_g; Ti = Ti_g; ne_prev = ne_new
        if ohmic_mode in ("diff_constIp", "diff_constVloop"):
            E_rel = E_new; j_rel = calc_sigma(Te) * E_rel
        Te_h[k] = Te; E_h[k] = E_rel; j_h[k] = j_rel / sig0

    w_I = np.zeros(N_r); w_I[0] = 0.125 * dr ** 2; w_I[1:-1] = r[1:-1] * dr; w_I[-1] = 0.5 * (r[-1] ** 2 - r_f[-1] ** 2)
    Ip_rel = np.sum((j_h * sig0) * w_I[None, :], axis=1) / np.sum(sig0 * w_I)
    return {"t_ms": t_arr, "rho": rho, "Te": Te_h, "E_rel": E_h, "j_rel": j_h, "Ip_rel": Ip_rel, "max_res": max_res}


def run_aditya_ohmic_audit(qlk, fluid_cal):
    """Audit ADITYA-U Ohmic heating: frozen-j0 causal fronts, fine-grid check & 1D resistive current diffusion."""
    print("\n=== 6. ADITYA-U #36136 Ohmic-Heating Audit & 1D Resistive Current Diffusion ===")
    dfa = pd.read_csv(os.path.join(DATA, "aditya_fig1_profiles.csv"))
    R_a, a_a, B_a = 0.75, 0.25, 1.2
    Te0_a = PchipInterpolator(dfa.rho.values, dfa.Te_before_eV.values, extrapolate=True)
    neb_a = PchipInterpolator(dfa.rho.values, dfa.ne_before_1e19.values * 1e19, extrapolate=True)
    nea_a = PchipInterpolator(dfa.rho.values, dfa.ne_after_1e19.values * 1e19, extrapolate=True)
    def ne_a(rho, t_ms):
        if t_ms <= 0:
            return neb_a(rho)
        f = (1.0 - np.exp(-t_ms / 0.5)) * np.exp(-max(t_ms - 1.0, 0.0) / 8.0)
        return (1.0 - f) * neb_a(rho) + f * nea_a(rho)
    Tbc_a = lambda t: float(Te0_a(0.85)) * (1.0 - 0.25 * (1.0 - np.exp(-max(t, 0.0) / 0.5)) * np.exp(-max(t, 0.0) / 6.0))

    # (a) ADITYA-U Ohmic-mode comparison (fixed vs frozen_j0 vs 1D current diffusion, n_picard=25)
    ohmic_rows = []
    for uf, mtag in [(False, "QLKNN10D"), (True, "FluidITGTEM")]:
        specs = [
            ("fixed",           True,  "enthalpy"),
            ("frozen_j0",       True,  "enthalpy"),
            ("diff_constIp",    True,  "enthalpy"),
            ("diff_constVloop", True,  "enthalpy"),
        ]
        if not uf:
            specs.append(("diff_constIp", False, "none"))
        for om, use_p, dm in specs:
            nef = ne_a if use_p else (lambda r, t: neb_a(r))
            sim = sim_ohmic_current_diffusion(
                a_a, R_a, B_a, 0.85, Te0_a, nef, lambda r: Te0_a(r) / 3.0,
                1.0, 4.0, 2.0, 1.0, 14.0, 0.1, 45, Tbc_a, 0.5,
                qlk=qlk, fluid=(fluid_cal if uf else None), use_fluid=uf,
                dndt_mode=dm, ohmic_mode=om, n_picard=25, relax=0.25,
            )
            t = sim["t_ms"]; d0 = (sim["Te"][:, 0] / sim["Te"][0, 0] - 1.0) * 100.0
            im = int(np.argmax(d0)); i1 = int(round(1.0 / 0.1)); i4 = int(round(4.0 / 0.1))
            lbl = om if use_p else f"{om}_nopulse"
            row = {
                "model": mtag, "ohmic_mode": lbl, "N_r": 45, "dt_ms": 0.1, "n_picard": 25,
                "max_dTe0_pct": float(d0[im]), "max_dTe0_eV": float(sim["Te"][im, 0] - sim["Te"][0, 0]),
                "t_peak_ms": float(t[im]), "min_dTe0_pct": float(d0.min()),
                "dTe0_4ms_pct": float(d0[i4]), "dTe0_14ms_pct": float(d0[-1]),
                "E_bc_1ms": float(sim["E_rel"][i1, -1]), "E_bc_4ms": float(sim["E_rel"][i4, -1]),
                "Ip_rel_end": float(sim["Ip_rel"][-1]), "max_res": sim["max_res"],
            }
            ohmic_rows.append(row)
            print(f"  [{mtag:11s} {lbl:20s}] max={row['max_dTe0_pct']:+6.2f}%@{row['t_peak_ms']:5.2f}ms | "
                  f"min={row['min_dTe0_pct']:+5.2f}% | Ebc(1ms)={row['E_bc_1ms']:.2f}, Ip_end={row['Ip_rel_end']:.4f}")

    # (b) Fine-grid convergence (N_r=90, dt=0.05 ms, p=25) & asymptotic high-sigma check
    fg_conv = []
    for om in ("fixed", "frozen_j0"):
        s_fg = sim_ohmic_current_diffusion(
            a_a, R_a, B_a, 0.85, Te0_a, ne_a, lambda r: Te0_a(r) / 3.0,
            1.0, 4.0, 2.0, 1.0, 12.0, 0.05, 90, Tbc_a, 0.5,
            qlk=qlk, ohmic_mode=om, n_picard=25, relax=0.25,
        )
        d0 = (s_fg["Te"][:, 0] / s_fg["Te"][0, 0] - 1.0) * 100.0
        im = int(np.argmax(d0))
        fg_conv.append({
            "model": "QLKNN10D", "ohmic_mode": om, "N_r": 90, "dt_ms": 0.05, "n_picard": 25,
            "max_dTe0_pct": float(d0[im]), "t_peak_ms": float(s_fg["t_ms"][im]),
            "min_dTe0_pct": float(d0.min()), "max_res": s_fg["max_res"],
        })
        print(f"  [ADITYA fine-grid N90 dt0.05 {om:9s}] max={d0[im]:+6.3f}%@{s_fg['t_ms'][im]:5.2f}ms")

    # Solver verification: sigma x 1e4 -> frozen_j0, and EAST #75609 PCHIP (tau_J01 = 580 ms)
    s_fj15 = sim_ohmic_current_diffusion(
        a_a, R_a, B_a, 0.85, Te0_a, ne_a, lambda r: Te0_a(r) / 3.0,
        1.0, 4.0, 2.0, 1.0, 12.0, 0.1, 45, Tbc_a, 0.5,
        qlk=qlk, ohmic_mode="frozen_j0", n_picard=15, relax=0.25,
    )
    s_hi15 = sim_ohmic_current_diffusion(
        a_a, R_a, B_a, 0.85, Te0_a, ne_a, lambda r: Te0_a(r) / 3.0,
        1.0, 4.0, 2.0, 1.0, 12.0, 0.1, 45, Tbc_a, 0.5,
        qlk=qlk, ohmic_mode="diff_constIp", n_picard=15, relax=0.25, sigma_scale=1e4,
    )
    asymp_err_eV = float(np.max(np.abs(s_hi15["Te"] - s_fj15["Te"])))
    Te0_e, make_Ti0_e, ne_fac_e, _, _, Tbc59_e, _, _, _ = sc.make_smooth_east_profiles()
    east_ver = {}
    for om in ("frozen_j0", "diff_constIp"):
        se = sim_ohmic_current_diffusion(
            0.45, 1.87, 2.24, 0.59, Te0_e, ne_fac_e(1.0, True), make_Ti0_e(0.50, 0.45),
            1.0, 5.55, 1.8, 2.0, 65.0, 0.25, 45, Tbc59_e, 0.35,
            qlk=qlk, ohmic_mode=om, n_picard=15, relax=0.25,
        )
        i08 = int(np.argmin(np.abs(se["rho"] - 0.08)))
        d08 = (se["Te"][:, i08] / se["Te"][0, i08] - 1.0) * 100.0
        m28 = (se["t_ms"] >= 28.0) & (se["t_ms"] <= 35.0)
        east_ver[om] = {
            "max_dTe_pct": float(d08.max()), "t_peak_ms": float(se["t_ms"][np.argmax(d08)]),
            "mean_28_35_pct": float(d08[m28].mean()), "Ip_rel_end": float(se["Ip_rel"][-1]),
        }
    print(f"  Verification: high-sigma vs frozen_j0 max|dT|={asymp_err_eV:.4f} eV | "
          f"EAST frozen_j0={east_ver['frozen_j0']['max_dTe_pct']:+.2f}% vs diff_constIp={east_ver['diff_constIp']['max_dTe_pct']:+.2f}%")

    # (c) Causal finite-speed fronts under physical frozen-j0 Spitzer heating
    causal_fj = []
    for uf, mtag in [(False, "QLKNN10D"), (True, "FluidITGTEM")]:
        for vn in [50.0, 100.0, 200.0]:
            def make_c_fj(vn=vn):
                def fn(rho, t_ms):
                    if t_ms <= 0:
                        return neb_a(rho)
                    delay = np.maximum(0.85 - rho, 0.0) * a_a / vn * 1e3
                    tl = np.maximum(t_ms - delay, 0.0)
                    f = (1.0 - np.exp(-tl / 0.5)) * np.exp(-np.maximum(tl - 1.0, 0.0) / 8.0)
                    return (1.0 - f) * neb_a(rho) + f * nea_a(rho)
                return fn
            s = sup.sim_frozen_j(
                a_a, R_a, B_a, 0.85, Te0_a, make_c_fj(), lambda r: Te0_a(r) / 3.0,
                1.0, 4.0, 2.0, 1.0, 14.0, 0.1, 45, Tbc_a, 0.5,
                qlk=qlk, fluid=(fluid_cal if uf else None), use_fluid=uf, dndt_mode="enthalpy",
            )
            d0 = (s["Te"][:, 0] / s["Te"][0, 0] - 1.0) * 100.0
            im = int(np.argmax(d0))
            row = {
                "model": mtag, "v_n_ms": float(vn), "ohmic_mode": "frozen_j0",
                "max_dTe0_pct": float(d0[im]), "max_dTe0_eV": float(s["Te"][im, 0] - s["Te"][0, 0]),
                "t_peak_ms": float(s["t_ms"][im]), "min_dTe0_pct": float(d0.min()),
            }
            causal_fj.append(row)
            print(f"  [frozen_j0 causal {mtag:11s} v_n={vn:5.1f}] dTe0={row['max_dTe0_pct']:+5.2f}%@{row['t_peak_ms']:4.2f}ms")

    pd.DataFrame(ohmic_rows).to_csv(os.path.join(OUT, "aditya_ohmic_audit.csv"), index=False)
    pd.DataFrame(causal_fj).to_csv(os.path.join(OUT, "aditya_causal_frozenj.csv"), index=False)
    return {
        "ohmic_modes": ohmic_rows,
        "fine_grid_convergence": fg_conv,
        "verification": {"aditya_high_sigma_max_dT_eV": asymp_err_eV, "east_pchip_check": east_ver},
        "causal_frozenj": causal_fj,
    }


def make_fig5(hom_rows, ad_rows, ad_fj_diff, ad_ohmic):
    dfh = pd.DataFrame(hom_rows)
    dfa = pd.DataFrame(ad_rows)
    df_fj_d = pd.DataFrame(ad_fj_diff)
    df_fj_c = pd.DataFrame(ad_ohmic["causal_frozenj"])
    df_ohm = pd.DataFrame(ad_ohmic["ohmic_modes"])

    fig, axs = plt.subplots(1, 2, figsize=(12.6, 4.6))

    # Panel (a): EAST continuous Pareto frontier (max ne error vs [28, 35] ms mean dTe)
    axs[0].axhspan(2.37, 3.47, color="gray", alpha=0.18, label="EAST Fig. 3 [28, 35] ms range (+2.87% mean)")
    axs[0].axhline(2.87, color="k", ls=":", lw=1.2)
    axs[0].axhline(0.0, color="gray", lw=0.6)
    axs[0].plot(dfh.max_ne_err_pct_rho072, dfh.qlk_mean_28_35_pct, "C0-o", lw=2.0, ms=6,
                label="QLKNN10D ($p=25$): [28, 35] ms mean")
    axs[0].plot(dfh.max_ne_err_pct_rho072, dfh.qlk_max_dTe_pct, "C0--s", lw=1.4, ms=4.5, alpha=0.8,
                label="QLKNN10D ($p=25$): peak $\\Delta T_e(0.08)$")
    dfh_f = dfh.dropna(subset=["fluid_mean_28_35_pct"])
    axs[0].plot(dfh_f.max_ne_err_pct_rho072, dfh_f.fluid_mean_28_35_pct, "C2-^", lw=1.8, ms=6,
                label="FluidITGTEM: [28, 35] ms mean")
    ann_xytext = {
        1e-3: (0.04, 0.25),
        0.3: (0.48, -0.85),
        1.0: (1.72, 1.35),
        3.0: (1.85, -1.75),
        10.0: (2.15, -3.25),
    }
    for _, r in dfh.iterrows():
        if r["lambda"] in ann_xytext:
            tx, ty = ann_xytext[r["lambda"]]
            axs[0].annotate(f"$\\lambda={r['lambda']:g}$\n($A_{{n,\\max}}={r['An_gap_max']:.2f}$)",
                            (r["max_ne_err_pct_rho072"], r["qlk_mean_28_35_pct"]),
                            xytext=(tx, ty),
                            arrowprops=dict(arrowstyle="-", color="C0", lw=0.7, alpha=0.65),
                            fontsize=6.8, color="C0")
    axs[0].set_xlim(-0.15, 2.95); axs[0].set_ylim(-7.2, 4.0)
    axs[0].set_xlabel("Max $n_e$ knot misfit on $\\rho\\leq 0.72$ (%)  [all $R/L_n$ knots $\\leq 0.07$]")
    axs[0].set_ylabel("Core $\\Delta T_e(0.08) / T_{e0}$ (%)")
    axs[0].set_title("(a) EAST #75609 continuous reconstruction Pareto frontier")
    axs[0].legend(fontsize=6.9, loc="lower left")

    # Panel (b): ADITYA-U peak amplitude vs peak time across propagation AND Ohmic-heating models
    axs[1].axvspan(3.0, 4.0, color="gray", alpha=0.20, label="Measured peak window (3–4 ms)")
    for mdl, mk, col in [("QLKNN10D", "o", "C0"), ("FluidITGTEM", "^", "C1")]:
        sub_s = dfa[(dfa.model == mdl) & (dfa.family == "synchronous")]
        sub_c = dfa[(dfa.model == mdl) & (dfa.family == "causal_front")]
        sub_d = dfa[(dfa.model == mdl) & (dfa.family == "diffusive_puff")]
        sub_fj_s = df_ohm[(df_ohm.model == mdl) & (df_ohm.ohmic_mode == "frozen_j0")]
        sub_fj_c = df_fj_c[df_fj_c.model == mdl].sort_values("t_peak_ms")
        sub_fj_d = df_fj_d[df_fj_d.model == mdl].sort_values("t_peak_ms")

        axs[1].scatter(sub_s.t_peak_ms, sub_s.max_dTe0_pct, marker="*", s=135, c=col, edgecolors="k", lw=0.6, zorder=6,
                       label=f"{mdl}: sync fixed-$P$ ({sub_s.t_peak_ms.iloc[0]:.1f} ms)")
        axs[1].scatter(sub_fj_s.t_peak_ms, sub_fj_s.max_dTe0_pct, marker="*", s=145, facecolors="none", edgecolors=col, lw=1.6, zorder=7,
                       label=f"{mdl}: sync frozen-$j_0$ ({sub_fj_s.t_peak_ms.iloc[0]:.1f} ms)")
        sc_pos = sub_c[sub_c.t_peak_ms > 0.5]
        axs[1].plot(sc_pos.t_peak_ms, sc_pos.max_dTe0_pct, f"{col}--{mk}", ms=4.8, lw=1.4,
                    label=f"{mdl}: causal front fixed-$P$")
        axs[1].plot(sub_fj_c.t_peak_ms, sub_fj_c.max_dTe0_pct, f"{col}:{mk}", ms=4.8, mfc="none", lw=1.4,
                    label=f"{mdl}: causal front frozen-$j_0$")
        axs[1].plot(sub_d.t_peak_ms, sub_d.max_dTe0_pct, f"{col}-{mk}", ms=5.2, lw=1.6, alpha=0.85,
                    label=f"{mdl}: 1D diffusive ($D_n=0.8$–$3.0$)")
    # Annotate key points
    q_d = dfa[(dfa.model == "QLKNN10D") & (dfa.family == "diffusive_puff")]
    for dn_lbl, xoff, yoff in [(0.8, -0.78, 0.14), (1.5, 0.14, 0.04), (3.0, 0.14, -0.05)]:
        rr = q_d[q_d.param_val == dn_lbl].iloc[0]
        axs[1].annotate(f"$D_n={dn_lbl}$", (rr.t_peak_ms, rr.max_dTe0_pct),
                        xytext=(rr.t_peak_ms + xoff, rr.max_dTe0_pct + yoff), fontsize=6.5, color="C0")
    axs[1].text(6.15, 0.35, "Exp. Fig. 1(b): ~10–13% $\\langle T_e\\rangle$\n(1D current diff.: no 3–4 ms peak)",
                fontsize=6.6, color="k", bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="gray", alpha=0.88))
    axs[1].set_xlim(0.5, 9.4); axs[1].set_ylim(-0.25, 5.45)
    axs[1].set_xlabel("Core $T_e(0)$ peak time $t_{\\rm peak}$ (ms)")
    axs[1].set_ylabel("Peak $\\Delta T_e(0)/T_{e0}$ (%)")
    axs[1].set_title("(b) ADITYA-U #36136: propagation & Ohmic-heating dependence")
    axs[1].legend(fontsize=5.8, loc="upper right", ncol=2)

    plt.tight_layout()
    plt.savefig(os.path.join(FIGS, "fig5_pareto_and_causal.png"), dpi=160, bbox_inches="tight")
    plt.close()


def main():
    t0 = time.time()
    qlk = qm.QLKNN10D()
    with open(os.path.join(OUT, "summary.json")) as f:
        summ = json.load(f)
    fluid_cal = qm.FluidITGTEM(C_QL=summ["exp2_east_smbi"]["fluid_C_QL_calibrated"])

    hom = run_east_homotopy(qlk, fluid_cal)
    lfs_fg = run_east_lfs_and_finegrid(qlk)
    ad = run_aditya_spatiotemporal(qlk, fluid_cal)
    r21_ftc = run_east_rho021_and_time_ftc()
    ad_fj = run_aditya_diffusive_frozenj(qlk, fluid_cal)
    ad_ohmic = run_aditya_ohmic_audit(qlk, fluid_cal)
    make_fig5(hom, ad, ad_fj, ad_ohmic)

    with open(os.path.join(OUT, "extended_checks.json"), "w") as f:
        json.dump({
            "runtime_s": float(time.time() - t0),
            "east_homotopy_pareto": hom,
            "east_lfs_and_finegrid": lfs_fg,
            "aditya_spatiotemporal": ad,
            "east_rho021_and_time_ftc": r21_ftc,
            "aditya_diffusive_frozenj": ad_fj,
            "aditya_ohmic_audit": ad_ohmic,
        }, f, indent=2)
    print(f"\nDONE extended_checks + fig5 in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
