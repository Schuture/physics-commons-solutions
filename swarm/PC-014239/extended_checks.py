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
  5. Generates figures/fig5_pareto_and_causal.png and results/extended_checks.json (+ CSVs).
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


def make_fig5(hom_rows, ad_rows):
    dfh = pd.DataFrame(hom_rows)
    dfa = pd.DataFrame(ad_rows)

    fig, axs = plt.subplots(1, 2, figsize=(12.2, 4.5))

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

    # Panel (b): ADITYA-U peak amplitude vs peak time across spatiotemporal propagation models
    axs[1].axvspan(3.0, 4.0, color="gray", alpha=0.20, label="Measured peak window (3-4 ms)")
    for mdl, mk, col in [("QLKNN10D", "o", "C0"), ("FluidITGTEM", "^", "C1")]:
        sub_s = dfa[(dfa.model == mdl) & (dfa.family == "synchronous")]
        sub_c = dfa[(dfa.model == mdl) & (dfa.family == "causal_front")]
        sub_d = dfa[(dfa.model == mdl) & (dfa.family == "diffusive_puff")]
        axs[1].scatter(sub_s.t_peak_ms, sub_s.max_dTe0_pct, marker="*", s=130, c=col, edgecolors="k", lw=0.6, zorder=6,
                       label=f"{mdl}: synchronous $f(t)$")
        # Plot causal fronts with nonzero reversal (t_peak > 0.5 ms)
        sc_pos = sub_c[sub_c.t_peak_ms > 0.5]
        axs[1].plot(sc_pos.t_peak_ms, sc_pos.max_dTe0_pct, f"{col}--{mk}", ms=5.5, lw=1.5,
                    label=f"{mdl}: causal front (finite $v_n$)")
        axs[1].plot(sub_d.t_peak_ms, sub_d.max_dTe0_pct, f"{col}-{mk}", ms=6.0, lw=1.8, alpha=0.85,
                    label=f"{mdl}: 1D diffusive puff ($D_n = 0.8$ to $3.0$)")
    # Annotate key points on QLKNN curves
    q_c = dfa[(dfa.model == "QLKNN10D") & (dfa.family == "causal_front")]
    for vn_lbl, xoff, yoff in [(50.0, 0.10, 0.15), (100.0, 0.12, 0.05), (200.0, 0.12, 0.05)]:
        rr = q_c[q_c.param_val == vn_lbl].iloc[0]
        axs[1].annotate(f"{int(vn_lbl)} m/s", (rr.t_peak_ms, rr.max_dTe0_pct),
                        xytext=(rr.t_peak_ms + xoff, rr.max_dTe0_pct + yoff), fontsize=6.8, color="C0")
    q_d = dfa[(dfa.model == "QLKNN10D") & (dfa.family == "diffusive_puff")]
    for dn_lbl, xoff, yoff in [(0.8, -0.58, 0.15), (1.5, 0.12, 0.04), (3.0, 0.12, -0.05)]:
        rr = q_d[q_d.param_val == dn_lbl].iloc[0]
        axs[1].annotate(f"$D_n={dn_lbl}$", (rr.t_peak_ms, rr.max_dTe0_pct),
                        xytext=(rr.t_peak_ms + xoff, rr.max_dTe0_pct + yoff), fontsize=6.8, color="C0")
    axs[1].set_xlim(0.5, 6.8); axs[1].set_ylim(-0.25, 4.7)
    axs[1].set_xlabel("Core $T_e(0)$ peak time $t_{\\rm peak}$ (ms)")
    axs[1].set_ylabel("Peak $\\Delta T_e(0)/T_{e0}$ (%)")
    axs[1].set_title("(b) ADITYA-U #36136: synchronous vs. causal front vs. diffusive puff")
    axs[1].legend(fontsize=6.5, loc="upper right")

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
    make_fig5(hom, ad)

    with open(os.path.join(OUT, "extended_checks.json"), "w") as f:
        json.dump({
            "runtime_s": float(time.time() - t0),
            "east_homotopy_pareto": hom,
            "east_lfs_and_finegrid": lfs_fg,
            "aditya_spatiotemporal": ad,
            "east_rho021_and_time_ftc": r21_ftc,
            "aditya_diffusive_frozenj": ad_fj,
        }, f, indent=2)
    print(f"\nDONE extended_checks + fig5 in {time.time() - t0:.1f} s.")


if __name__ == "__main__":
    main()
