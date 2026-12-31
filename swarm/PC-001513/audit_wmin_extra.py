#!/usr/bin/env python3
"""Supplementary W_min & angular-geometry verification audit for PC-001513:
1. High-resolution angular quadrature convergence (N_mu = 32, 64, 128) for W_min
   zero-crossing thresholds and 33-snapshot 3D Fornax helping counts (quantifying
   discrete GL-weight snapping of W_act vs W_min_target).
2. Deeper nu_x decoupling ablation (R_nux / R_nu = 1.00, 0.90, 0.85) for both
   forward and oblique minor-sector placement across W_min = 0.10, 0.35, 0.70
   (showing how species-resolved minor-sector occupancy p_x controls (Lx/Le)_crit).
2B. Exact split-interval continuum-angle quadrature (W_act == W_min_target to
    < 1e-15, zero GL snapping) across W_min = 0.10..0.70 for BGK, FD, and Swap.
2C. Fixed-L stalled shock radius Rs and emitted <E_nue> hardening across
    W_min = 0.10, 0.35, 0.70 at both enhancing and near-threshold states.
2D. Energy-grid convergence (NE = 48, 96, 192, 384) and exact E_th-split
    continuum-energy quadrature for gt26_fd_2f across W_min = 0.10..0.70,
    quantifying the S(E_th+) GL-node-snapping bias at production NE = 48.
2E. Exact universal ELN-conservation angular-ratio identity (W_mix,e / W_mix,x)
    and smooth continuous forward-peaked exponential angular crossings
    (g_x == g_e, g_x == g_eb, and deeper forward-peaked nu_x with k_x > k_eb > k_e,
    demonstrating ect_power_2f vs ect_box_2f separation on smooth crossings).
3. Fine-Rs (0.2 km) continuum-Rs direct BG93 tau_nue=2/3 verification of borderline
   Fornax snapshots at W_min = 0.10 and 0.70 (resolving coarse-Rs discretization).
4. Fixed-spectra Mdot-invariance verification at W_min = 0.10 and 0.70 across
   Mdot = 0.10, 0.35, 0.80 Msun/s under fine-Rs tau_nue=2/3 and gain-layer r_FFC.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import math
import os
import time

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar

import physics_bg as pb
import analyze_pc001513 as an


def _fine_lcrit_tau23_worker(job):
    """Fine-Rs (0.2 km) bounded peak BG93 solver for tau_nue = 2/3 at arbitrary W_min."""
    key, Mdot_msun, sc, leb_r, lx_r, ee, eeb, ex, wt = job
    R_nu = 4.0e6
    M_pns = 1.4 * pb.M_SUN
    Mdot = Mdot_msun * pb.M_SUN
    E, wE = pb.build_energy_grid(100.0, 48)
    mu0_cone = math.sqrt(1.0 - (R_nu / (2.0 * R_nu)) ** 2)
    xm, wxm = np.polynomial.legendre.leggauss(32)
    mu = 0.5 * (1.0 - mu0_cone) * xm + 0.5 * (1.0 + mu0_cone)
    wmu = 0.5 * (1.0 - mu0_cone) * wxm

    se_u, seb_u, sx_u = an.build_source_spectra(E, wE, 1.0, leb_r, lx_r, ee, eeb, ex)
    pk_u = an.eval_ffc_radial_factor(se_u, seb_u, sx_u, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=ee / 3.15, W_min=wt)
    q0_u = pb.specific_heating_per_gram(E, wE, pk_u["u_e0_norm"], pk_u["u_eb0_norm"], Ye=0.5, use_wm=True)
    q1_u = pb.specific_heating_per_gram(E, wE, pk_u["u_e_norm"], pk_u["u_eb_norm"], Ye=0.5, use_wm=True)
    kap0, kap1 = pk_u["kap0"], pk_u["kap1"]
    last = [None]

    def _solve_rs(rs_km):
        Rs = rs_km * 1e5
        f = lambda L52: an._integrate_bc_residual(
            Rs, M_pns, Mdot, R_nu, q0_u * L52 * 1e52, q1_u * L52 * 1e52, kap0, kap1, bc_mode="tau_23"
        )
        br = None
        if last[0] is not None:
            a, b = max(0.2, last[0] * 0.8), min(25.0, last[0] * 1.25)
            va, vb = f(a), f(b)
            if math.isfinite(va) and math.isfinite(vb) and va * vb <= 0.0:
                br = (a, b)
        if br is None:
            Ls = np.geomspace(0.2, 25.0, 16)
            vp = f(float(Ls[0]))
            for i in range(len(Ls) - 1):
                vc = f(float(Ls[i + 1]))
                if math.isfinite(vp) and math.isfinite(vc) and vp * vc <= 0.0:
                    br = (float(Ls[i]), float(Ls[i + 1]))
                    break
                vp = vc
        L = float(brentq(f, br[0], br[1], xtol=1e-5, rtol=1e-5))
        last[0] = L
        return L

    coarse = [125.0, 134.0, 142.0, 148.0, 151.5, 153.08, 155.0, 162.0, 175.0]
    best_L, best_r = max((_solve_rs(r), r) for r in coarse)
    opt = minimize_scalar(
        lambda r: -_solve_rs(r),
        bounds=(max(100.0, best_r - 7.0), min(200.0, best_r + 7.0)),
        method="bounded",
        options={"xatol": 0.2},
    )
    if -float(opt.fun) > best_L:
        best_L, best_r = -float(opt.fun), float(opt.x)
    return key, (float(best_L), float(best_r))


def _gain_lcrit_worker(job):
    """Gain-layer r_FFC direct BG93 rho=1e11 solver for Mdot-invariance at arbitrary W_min."""
    key, Mdot_msun, sc, rmode, wt = job
    R_nu = 4.0e6
    M_pns = 1.4 * pb.M_SUN
    E, wE = pb.build_energy_grid(100.0, 48)
    mu0_cone = math.sqrt(1.0 - (R_nu / (2.0 * R_nu)) ** 2)
    xm, wxm = np.polynomial.legendre.leggauss(32)
    mu = 0.5 * (1.0 - mu0_cone) * xm + 0.5 * (1.0 + mu0_cone)
    wmu = 0.5 * (1.0 - mu0_cone) * wxm
    res = an.find_Lcrit_for_config(
        M_pns, Mdot_msun * pb.M_SUN, R_nu, E, wE, mu, wmu,
        sc, 0.4, 0.90, 0.70, 12.0, 14.5, 16.2,
        r_ffc_mode=rmode, bc_mode="rho_1e11", W_min=wt,
    )
    return key, float(res["L_crit_52"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--angave-dir", default="submission/data_angave")
    ap.add_argument("--out-dir", default="submission")
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    t0 = time.time()
    R_nu = 4.0e6
    r_eval = 2.0 * R_nu
    E, wE = pb.build_energy_grid(100.0, 48)
    mu0_cone = math.sqrt(1.0 - (R_nu / r_eval) ** 2)
    df_snap = an.load_princeton_angave_snapshots(args.angave_dir)
    sig_e = pb.sigma_cc(E, "nue", use_wm=True)
    sig_eb = pb.sigma_cc(E, "nuebar", use_wm=True)

    # 1. N_mu = 32, 64, 128 convergence across W_min (BGK, FD, Swap)
    print("=== Extra Audit 1: Angular Quadrature N_mu = 32, 64, 128 vs W_min ===")
    ablation_rows = []
    nmu_summary = {}
    for nmu in [32, 64, 128]:
        xm, wxm = np.polynomial.legendre.leggauss(nmu)
        mu = 0.5 * (1.0 - mu0_cone) * xm + 0.5 * (1.0 + mu0_cone)
        wmu = 0.5 * (1.0 - mu0_cone) * wxm
        nmu_summary[f"Nmu_{nmu}"] = {}
        for wt in [0.10, 0.20, 0.35, 0.50, 0.70]:
            w_rec = {}
            for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                def _f(lx):
                    s0, s1, s2 = an.build_source_spectra(E, wE, 1.0, 0.90, lx, 12.0, 14.5, 16.2)
                    return an.eval_ffc_radial_factor(s0, s1, s2, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15, W_min=wt)["q_heat_ratio"] - 1.0
                lx_c = float(brentq(_f, 0.15, 2.5, xtol=1e-6))
                cnt = 0
                w_act = None
                for _, row in df_snap.iterrows():
                    s0, s1, s2 = an.build_source_spectra(
                        E, wE, row["L_e_52"] * 1e52, row["L_eb_52"] * 1e52, row["L_x_52"] * 1e52,
                        row["E_e_MeV"], row["E_eb_MeV"], row["E_x_MeV"],
                    )
                    pk = an.eval_ffc_radial_factor(s0, s1, s2, E, wE, mu, wmu, sc, 0.4, R_nu, T_nue_eff=row["E_e_MeV"] / 3.15, W_min=wt)
                    w_act = float(pk["cmeta"]["W_min"])
                    if pk["q_heat_ratio"] > 1.0:
                        cnt += 1
                w_rec[sc] = {"Lx_crit": lx_c, "fornax_helping": cnt}
                ablation_rows.append({
                    "ablation": "nmu_convergence", "N_mu": nmu, "R_nux_over_R_nu": 1.0,
                    "minor_at_forward": True, "W_min_target": wt, "W_min_actual": w_act,
                    "p_x": w_act, "scheme": sc, "Lx_crit_rho_1e11": lx_c,
                    "fornax_helping_rho_1e11": cnt,
                })
            w_rec["W_act"] = w_act
            nmu_summary[f"Nmu_{nmu}"][f"W_{wt:.2f}"] = w_rec
        print(f"  Nmu={nmu:3d} BGK: " + " | ".join(
            f"W={wt:.2f}(act={nmu_summary[f'Nmu_{nmu}'][f'W_{wt:.2f}']['W_act']:.3f}):"
            f"{nmu_summary[f'Nmu_{nmu}'][f'W_{wt:.2f}']['akaho_bgk_3f']['Lx_crit']:.4f}"
            f"({nmu_summary[f'Nmu_{nmu}'][f'W_{wt:.2f}']['akaho_bgk_3f']['fornax_helping']}/33)"
            for wt in [0.10, 0.20, 0.35, 0.50, 0.70]
        ))

    # 2. Deeper nu_x decoupling ablation (R_nux / R_nu = 1.00, 0.90, 0.85; forward vs oblique)
    print("\n=== Extra Audit 2: Deeper nu_x Decoupling (R_nux/R_nu = 1.00, 0.90, 0.85; N_mu=64) ===")
    xm64, wxm64 = np.polynomial.legendre.leggauss(64)
    mu64 = 0.5 * (1.0 - mu0_cone) * xm64 + 0.5 * (1.0 + mu0_cone)
    wmu64 = 0.5 * (1.0 - mu0_cone) * wxm64
    se, seb, sx1 = an.build_source_spectra(E, wE, 1.0, 0.90, 1.0, 12.0, 14.5, 16.2)
    Ne, Neb = float(np.sum(wE * se)), float(np.sum(wE * seb))
    Ke = float(np.sum(wE * se * E * sig_e))
    Keb = float(np.sum(wE * seb * E * sig_eb))
    Kxe = float(np.sum(wE * sx1 * E * sig_e))
    Kxeb = float(np.sum(wE * sx1 * E * sig_eb))

    deeper_nux_summary = {}
    for frac_rx in [1.00, 0.90, 0.85]:
        mu0_x = math.sqrt(1.0 - (frac_rx * R_nu / r_eval) ** 2)
        gx_deep = np.where(mu64 >= mu0_x - 1e-12, 1.0, 0.0)
        gx_deep /= float(np.sum(wmu64 * gx_deep))
        mu_x = float(np.sum(wmu64 * mu64 * gx_deep))
        for mf in [True, False]:
            lbl = f"Rx_{frac_rx:.2f}_fwd_{int(mf)}"
            deeper_nux_summary[lbl] = {}
            for wt in [0.10, 0.35, 0.70]:
                ge, geb, _, cm = pb.build_crossing_angular_profiles(mu64, wmu64, R_nu, r_eval, Ne, Neb, 0.4, W_min_target=wt, minor_at_forward=mf)
                mu_e, mu_eb = float(np.sum(wmu64 * mu64 * ge)), float(np.sum(wmu64 * mu64 * geb))
                G = (Ne * ge / mu_e) - (Neb * geb / mu_eb)
                pos, neg = G > 0.0, G < 0.0
                Ip, In = float(np.sum(wmu64[pos] * G[pos])), float(abs(np.sum(wmu64[neg] * G[neg])))
                is_min, is_maj = (neg, pos) if Ip >= In else (pos, neg)
                reff = min(Ip, In) / max(Ip, In)
                w_mix = np.where(is_min, 1.0, np.where(is_maj, reff, 0.0))
                we = float(np.sum(wmu64 * w_mix * ge) / mu_e)
                web = float(np.sum(wmu64 * w_mix * geb) / mu_eb)
                wx = float(np.sum(wmu64 * w_mix * gx_deep) / mu_x)
                px = float(np.sum(wmu64[is_min] * gx_deep[is_min]))
                lx_c = float((0.5 * we * Ke + 0.5 * web * Keb) / (wx * (0.5 * Kxe + 0.5 * Kxeb)))

                # Evaluate BGK helping count across all 33 Fornax snapshots with deeper nu_x
                cnt_f = 0
                for _, row in df_snap.iterrows():
                    s0, s1, s2 = an.build_source_spectra(
                        E, wE, row["L_e_52"] * 1e52, row["L_eb_52"] * 1e52, row["L_x_52"] * 1e52,
                        row["E_e_MeV"], row["E_eb_MeV"], row["E_x_MeV"],
                    )
                    Ne_s, Neb_s = float(np.sum(wE * s0)), float(np.sum(wE * s1))
                    ge_s, geb_s, _, _ = pb.build_crossing_angular_profiles(mu64, wmu64, R_nu, r_eval, Ne_s, Neb_s, 0.4, W_min_target=wt, minor_at_forward=mf)
                    mu_es, mu_ebs = float(np.sum(wmu64 * mu64 * ge_s)), float(np.sum(wmu64 * mu64 * geb_s))
                    fe0 = s0[:, None] * (ge_s / mu_es)[None, :]
                    feb0 = s1[:, None] * (geb_s / mu_ebs)[None, :]
                    fx0 = s2[:, None] * (gx_deep / mu_x)[None, :]
                    fe1, feb1, _, _, _ = pb.apply_ffc_prescription(fe0, feb0, fx0, fx0.copy(), E, wE, mu64, wmu64, "akaho_bgk_3f")
                    u0e = np.sum(wmu64[None, :] * fe0, axis=1) * E * pb.MEV_TO_ERG
                    u0eb = np.sum(wmu64[None, :] * feb0, axis=1) * E * pb.MEV_TO_ERG
                    u1e = np.sum(wmu64[None, :] * fe1, axis=1) * E * pb.MEV_TO_ERG
                    u1eb = np.sum(wmu64[None, :] * feb1, axis=1) * E * pb.MEV_TO_ERG
                    q0 = pb.specific_heating_per_gram(E, wE, u0e, u0eb, Ye=0.5, use_wm=True)
                    q1 = pb.specific_heating_per_gram(E, wE, u1e, u1eb, Ye=0.5, use_wm=True)
                    if q1 > q0:
                        cnt_f += 1
                deeper_nux_summary[lbl][f"W_{wt:.2f}"] = {
                    "W_act": float(cm["W_min"]), "p_x": px, "Lx_crit_BGK": lx_c, "fornax_helping_BGK": cnt_f,
                }
                ablation_rows.append({
                    "ablation": "deeper_nux_decoupling", "N_mu": 64, "R_nux_over_R_nu": frac_rx,
                    "minor_at_forward": mf, "W_min_target": wt, "W_min_actual": float(cm["W_min"]),
                    "p_x": px, "scheme": "akaho_bgk_3f", "Lx_crit_rho_1e11": lx_c,
                    "fornax_helping_rho_1e11": cnt_f,
                })
            print(f"  {lbl}: " + " | ".join(
                f"W={wt:.2f}(px={deeper_nux_summary[lbl][f'W_{wt:.2f}']['p_x']:.2f}):"
                f"{deeper_nux_summary[lbl][f'W_{wt:.2f}']['Lx_crit_BGK']:.4f}"
                f"({deeper_nux_summary[lbl][f'W_{wt:.2f}']['fornax_helping_BGK']}/33)"
                for wt in [0.10, 0.35, 0.70]
            ))

    pd.DataFrame(ablation_rows).to_csv(os.path.join(args.out_dir, "sensitivity_Wmin_angular_ablations.csv"), index=False)

    # 2B. Exact split-interval continuum-angle quadrature (W_act == W_min_target to <1e-15!)
    print("\n=== Extra Audit 2B: Exact Split-Interval Continuum-Angle W_min (Zero GL Snapping) ===")
    x16, w16 = np.polynomial.legendre.leggauss(16)
    split_summary = {}
    for wt in [0.10, 0.20, 0.35, 0.50, 0.70]:
        mu_c = 1.0 - wt * (1.0 - mu0_cone)
        mu_sp = np.concatenate([
            0.5 * (mu_c - mu0_cone) * x16 + 0.5 * (mu_c + mu0_cone),
            0.5 * (1.0 - mu_c) * x16 + 0.5 * (1.0 + mu_c),
        ])
        wmu_sp = np.concatenate([
            0.5 * (mu_c - mu0_cone) * w16,
            0.5 * (1.0 - mu_c) * w16,
        ])
        wt_eps = wt - 1e-9  # avoid boundary node inclusion from cum_frac >= 1 - wt rounding
        w_rec = {}
        w_act_sp = None
        for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
            def _fsp(lx):
                s0, s1, s2 = an.build_source_spectra(E, wE, 1.0, 0.90, lx, 12.0, 14.5, 16.2)
                return an.eval_ffc_radial_factor(s0, s1, s2, E, wE, mu_sp, wmu_sp, sc, 0.4, R_nu, T_nue_eff=12.0 / 3.15, W_min=wt_eps)["q_heat_ratio"] - 1.0
            lx_c = float(brentq(_fsp, 0.15, 2.5, xtol=1e-6))
            cnt = 0
            for _, row in df_snap.iterrows():
                s0, s1, s2 = an.build_source_spectra(
                    E, wE, row["L_e_52"] * 1e52, row["L_eb_52"] * 1e52, row["L_x_52"] * 1e52,
                    row["E_e_MeV"], row["E_eb_MeV"], row["E_x_MeV"],
                )
                pk = an.eval_ffc_radial_factor(s0, s1, s2, E, wE, mu_sp, wmu_sp, sc, 0.4, R_nu, T_nue_eff=row["E_e_MeV"] / 3.15, W_min=wt_eps)
                w_act_sp = float(pk["cmeta"]["W_min"])
                if pk["q_heat_ratio"] > 1.0:
                    cnt += 1
            w_rec[sc] = {"Lx_crit": lx_c, "fornax_helping": cnt}
            ablation_rows.append({
                "ablation": "exact_split_angle", "N_mu": 32, "R_nux_over_R_nu": 1.0,
                "minor_at_forward": True, "W_min_target": wt, "W_min_actual": w_act_sp,
                "p_x": w_act_sp, "scheme": sc, "Lx_crit_rho_1e11": lx_c,
                "fornax_helping_rho_1e11": cnt,
            })
        assert abs(w_act_sp - wt) < 1e-12, f"Split-angle W_act mismatch: {w_act_sp} vs {wt}"
        w_rec["W_act"] = w_act_sp
        split_summary[f"W_{wt:.2f}"] = w_rec
        print(f"  Exact W={wt:.2f} (err={abs(w_act_sp - wt):.1e}): "
              f"BGK={w_rec['akaho_bgk_3f']['Lx_crit']:.4f}({w_rec['akaho_bgk_3f']['fornax_helping']}/33) | "
              f"FD={w_rec['gt26_fd_2f']['Lx_crit']:.4f}({w_rec['gt26_fd_2f']['fornax_helping']}/33) | "
              f"Swap={w_rec['swap_tail_3f']['Lx_crit']:.4f}({w_rec['swap_tail_3f']['fornax_helping']}/33)")

    pd.DataFrame(ablation_rows).to_csv(os.path.join(args.out_dir, "sensitivity_Wmin_angular_ablations.csv"), index=False)

    # 2C. Fixed-L stalled shock radius Rs & emitted <E_nue> hardening vs W_min = 0.10, 0.35, 0.70
    print("\n=== Extra Audit 2C: Fixed-L Stalled Shock Radius & <E_nue> Hardening vs W_min ===")
    M_pns = 1.4 * pb.M_SUN
    xm32, wxm32 = np.polynomial.legendre.leggauss(32)
    mu32 = 0.5 * (1.0 - mu0_cone) * xm32 + 0.5 * (1.0 + mu0_cone)
    wmu32 = 0.5 * (1.0 - mu0_cone) * wxm32
    rs_wmin_out = {}
    for state_lbl, md, L_fix, leb_r, lx_r, ee, eeb, ex in [
        ("Lx085_Ex1375_Le40", 0.20, 4.0e52, 0.92, 0.85, 12.0, 14.5, 16.5),
        ("Lx065_Ex1360_Le58", 0.35, 5.8e52, 0.90, 0.65, 12.5, 15.0, 17.0),
    ]:
        rs_wmin_out[state_lbl] = {}
        se_r, seb_r, sx_r = an.build_source_spectra(E, wE, L_fix, L_fix * leb_r, L_fix * lx_r, ee, eeb, ex)
        for wt in [0.10, 0.35, 0.70]:
            rs_rec = {}
            Rs_none = None
            for sc in ["none", "akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]:
                pk = an.eval_ffc_radial_factor(se_r, seb_r, sx_r, E, wE, mu32, wmu32, sc, 0.4, R_nu, T_nue_eff=ee / 3.15, W_min=wt)
                def _rs_res(rs_km):
                    sol = an.integrate_bg93_profile(rs_km * 1e5, M_pns, md * pb.M_SUN, R_nu, E, wE, pk, r_ffc_cm=None, n_r=150)
                    return (math.log10(sol["rho_nu"]) - 11.0) if sol["ok"] else np.nan
                grid = np.linspace(55.0, 165.0, 23)
                vals = [_rs_res(float(g)) for g in grid]
                Rs_sol = None
                for i in range(len(grid) - 1):
                    if math.isfinite(vals[i]) and math.isfinite(vals[i + 1]) and vals[i] * vals[i + 1] <= 0.0:
                        Rs_sol = float(brentq(_rs_res, float(grid[i]), float(grid[i + 1]), xtol=1e-3))
                        break
                if sc == "none":
                    Rs_none = Rs_sol
                rs_rec[sc] = {
                    "Rs_km": Rs_sol,
                    "dRs_pct": (100.0 * (Rs_sol / Rs_none - 1.0)) if (Rs_sol is not None and Rs_none is not None) else None,
                    "supercritical": (Rs_sol is None),
                    "dEe_obs_MeV": float(pk["E_obs"][0] - ee),
                    "q_heat_ratio": float(pk["q_heat_ratio"]),
                }
            rs_wmin_out[state_lbl][f"W_{wt:.2f}"] = rs_rec
            print(f"  {state_lbl} W={wt:.2f}: none={Rs_none:.1f}km | " + " | ".join(
                f"{sc[:4]}=" + (f"{rs_rec[sc]['Rs_km']:.1f}km({rs_rec[sc]['dRs_pct']:+.1f}%)" if rs_rec[sc]["Rs_km"] is not None else "SUPERCRIT")
                + f", dEe={rs_rec[sc]['dEe_obs_MeV']:+.2f}MeV"
                for sc in ["akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]
            ))

    # 2D. Energy-grid convergence (NE=48/96/192/384) & exact E_th-split continuum check for gt26_fd_2f
    print("\n=== Extra Audit 2D: gt26_fd_2f Energy Quadrature & Exact E_th-Split Check ===")
    gt26_ne_out = {}
    for ne_chk in [48, 96, 192, 384]:
        Ec, wEc = pb.build_energy_grid(100.0, ne_chk)
        e_th_base = 5.4 * (12.0 / 3.15)
        gap_base = float(Ec[Ec > e_th_base][0] - e_th_base)
        ne_rec = {"first_hi_gap_MeV": gap_base}
        for wt in [0.10, 0.35, 0.70]:
            def _fne(lx):
                s0, s1, s2 = an.build_source_spectra(Ec, wEc, 1.0, 0.90, lx, 12.0, 14.5, 16.2)
                return an.eval_ffc_radial_factor(s0, s1, s2, Ec, wEc, mu32, wmu32, "gt26_fd_2f", 0.4, R_nu, T_nue_eff=12.0 / 3.15, W_min=wt)["q_heat_ratio"] - 1.0
            lxc = float(brentq(_fne, 0.2, 2.0, xtol=1e-6))
            cnt = 0
            for _, row in df_snap.iterrows():
                s0, s1, s2 = an.build_source_spectra(
                    Ec, wEc, row["L_e_52"] * 1e52, row["L_eb_52"] * 1e52, row["L_x_52"] * 1e52,
                    row["E_e_MeV"], row["E_eb_MeV"], row["E_x_MeV"],
                )
                pk = an.eval_ffc_radial_factor(s0, s1, s2, Ec, wEc, mu32, wmu32, "gt26_fd_2f", 0.4, R_nu, T_nue_eff=row["E_e_MeV"] / 3.15, W_min=wt)
                if pk["q_heat_ratio"] > 1.0:
                    cnt += 1
            ne_rec[f"W_{wt:.2f}"] = {"Lx_crit": lxc, "fornax_helping": cnt}
        gt26_ne_out[f"NE_{ne_chk}"] = ne_rec
        print(f"  gt26_fd_2f NE={ne_chk:3d} (gap={gap_base:+.3f}MeV): " + " | ".join(
            f"W={wt:.2f}:{ne_rec[f'W_{wt:.2f}']['Lx_crit']:.4f}({ne_rec[f'W_{wt:.2f}']['fornax_helping']}/33)"
            for wt in [0.10, 0.35, 0.70]
        ))

    x64, w64 = np.polynomial.legendre.leggauss(64)
    e_th_base = 5.4 * (12.0 / 3.15)
    Esp_b = np.concatenate([0.5 * (e_th_base - 0.05) * x64 + 0.5 * (e_th_base + 0.05),
                            0.5 * (100.0 - e_th_base) * x64 + 0.5 * (100.0 + e_th_base)])
    wEsp_b = np.concatenate([0.5 * (e_th_base - 0.05) * w64, 0.5 * (100.0 - e_th_base) * w64])
    eth_split_rec = {"first_hi_gap_MeV": float(Esp_b[Esp_b > e_th_base][0] - e_th_base)}
    for wt in [0.10, 0.20, 0.35, 0.50, 0.70]:
        def _fesp(lx):
            s0, s1, s2 = an.build_source_spectra(Esp_b, wEsp_b, 1.0, 0.90, lx, 12.0, 14.5, 16.2)
            return an.eval_ffc_radial_factor(s0, s1, s2, Esp_b, wEsp_b, mu32, wmu32, "gt26_fd_2f", 0.4, R_nu, T_nue_eff=12.0 / 3.15, W_min=wt)["q_heat_ratio"] - 1.0
        lxc = float(brentq(_fesp, 0.2, 2.0, xtol=1e-6))
        cnt = 0
        for _, row in df_snap.iterrows():
            eth_s = 5.4 * (row["E_e_MeV"] / 3.15)
            Esp_s = np.concatenate([0.5 * (eth_s - 0.05) * x64 + 0.5 * (eth_s + 0.05),
                                    0.5 * (100.0 - eth_s) * x64 + 0.5 * (100.0 + eth_s)])
            wEsp_s = np.concatenate([0.5 * (eth_s - 0.05) * w64, 0.5 * (100.0 - eth_s) * w64])
            s0, s1, s2 = an.build_source_spectra(
                Esp_s, wEsp_s, row["L_e_52"] * 1e52, row["L_eb_52"] * 1e52, row["L_x_52"] * 1e52,
                row["E_e_MeV"], row["E_eb_MeV"], row["E_x_MeV"],
            )
            pk = an.eval_ffc_radial_factor(s0, s1, s2, Esp_s, wEsp_s, mu32, wmu32, "gt26_fd_2f", 0.4, R_nu, T_nue_eff=row["E_e_MeV"] / 3.15, W_min=wt)
            if pk["q_heat_ratio"] > 1.0:
                cnt += 1
        eth_split_rec[f"W_{wt:.2f}"] = {"Lx_crit": lxc, "fornax_helping": cnt}
    gt26_ne_out["exact_Eth_split_64x2"] = eth_split_rec
    print(f"  gt26_fd_2f Exact E_th-split (gap={eth_split_rec['first_hi_gap_MeV']:+.4f}MeV): " + " | ".join(
        f"W={wt:.2f}:{eth_split_rec[f'W_{wt:.2f}']['Lx_crit']:.4f}({eth_split_rec[f'W_{wt:.2f}']['fornax_helping']}/33)"
        for wt in [0.10, 0.20, 0.35, 0.50, 0.70]
    ))

    # 2E. Exact universal ELN-conservation angular-ratio identity & smooth forward-peaked crossings
    print("\n=== Extra Audit 2E: Universal ELN Angular-Ratio Identity & Smooth Forward-Peaked Crossings ===")
    s64 = (mu64 - mu0_cone) / (1.0 - mu0_cone)
    lx_ge_exact = float((0.5 * Ke + 0.5 * Keb * (Ne / Neb)) / (0.5 * Kxe + 0.5 * Kxeb))
    lx_geb_exact = float(lx_ge_exact * (Neb / Ne))
    smooth_out = {
        "exact_bound_gx_eq_ge_Lx_crit": lx_ge_exact,
        "exact_bound_gx_eq_geb_Lx_crit": lx_geb_exact,
        "Neb_over_Ne": float(Neb / Ne),
        "smooth_cases": {},
    }
    for clbl, ke_v, keb_v, kx_v in [
        ("gx_eq_ge_bound", 0.0, 2.5, 0.0),
        ("gx_eq_geb_bound", 0.5, 3.0, 3.0),
        ("smooth_deeper_nux_ke15_keb40_kx48", 1.5, 4.0, 4.8),
    ]:
        ge_s = np.exp(ke_v * s64); ge_s /= float(np.sum(wmu64 * ge_s))
        geb_s = np.exp(keb_v * s64); geb_s /= float(np.sum(wmu64 * geb_s))
        gx_s = np.exp(kx_v * s64); gx_s /= float(np.sum(wmu64 * gx_s))
        mue_s = float(np.sum(wmu64 * mu64 * ge_s))
        mueb_s = float(np.sum(wmu64 * mu64 * geb_s))
        mux_s = float(np.sum(wmu64 * mu64 * gx_s))
        G_s = (Ne / mue_s) * ge_s - (Neb / mueb_s) * geb_s
        Ip_s = float(np.sum(wmu64[G_s > 0.0] * G_s[G_s > 0.0]))
        In_s = float(abs(np.sum(wmu64[G_s < 0.0] * G_s[G_s < 0.0])))
        ab_s = min(Ip_s, In_s) / max(Ip_s, In_s)
        is_min_s = (G_s < 0.0) if Ip_s >= In_s else (G_s > 0.0)
        w_min_s = float(np.sum(wmu64[is_min_s]) / np.sum(wmu64))
        c_rec = {"k_e": ke_v, "k_eb": keb_v, "k_x": kx_v, "W_min": w_min_s, "AB": ab_s}
        for sc in ["akaho_bgk_3f", "ect_box_2f", "ect_power_2f", "swap_tail_3f"]:
            def _fsm(lx):
                s0, s1, s2 = an.build_source_spectra(E, wE, 1.0, 0.90, lx, 12.0, 14.5, 16.2)
                fe0_ = s0[:, None] * (ge_s / mue_s)[None, :]
                feb0_ = s1[:, None] * (geb_s / mueb_s)[None, :]
                fx0_ = s2[:, None] * (gx_s / mux_s)[None, :]
                fe1_, feb1_, _, _, _ = pb.apply_ffc_prescription(fe0_, feb0_, fx0_, fx0_.copy(), E, wE, mu64, wmu64, sc, T_nue_eff=12.0 / 3.15)
                u0e = np.sum(wmu64[None, :] * fe0_, axis=1) * E * pb.MEV_TO_ERG
                u0eb = np.sum(wmu64[None, :] * feb0_, axis=1) * E * pb.MEV_TO_ERG
                u1e = np.sum(wmu64[None, :] * fe1_, axis=1) * E * pb.MEV_TO_ERG
                u1eb = np.sum(wmu64[None, :] * feb1_, axis=1) * E * pb.MEV_TO_ERG
                return pb.specific_heating_per_gram(E, wE, u1e, u1eb, Ye=0.5, use_wm=True) / pb.specific_heating_per_gram(E, wE, u0e, u0eb, Ye=0.5, use_wm=True) - 1.0
            lx_num = float(brentq(_fsm, 0.15, 2.5, xtol=1e-10))
            sc_rec = {"Lx_crit": lx_num}
            if sc in ("akaho_bgk_3f", "ect_box_2f", "ect_power_2f"):
                s0, s1, s2 = an.build_source_spectra(E, wE, 1.0, 0.90, 0.65, 12.0, 14.5, 16.2)
                fe0_ = s0[:, None] * (ge_s / mue_s)[None, :]
                feb0_ = s1[:, None] * (geb_s / mueb_s)[None, :]
                fx0_ = s2[:, None] * (gx_s / mux_s)[None, :]
                fe1_, feb1_, _, _, _ = pb.apply_ffc_prescription(fe0_, feb0_, fx0_, fx0_.copy(), E, wE, mu64, wmu64, sc)
                w_eff = (fe1_[10, :] - fe0_[10, :]) / (fx0_[10, :] - fe0_[10, :])
                W_e = float(np.sum(wmu64 * w_eff * ge_s / mue_s))
                W_eb = float(np.sum(wmu64 * w_eff * geb_s / mueb_s))
                W_x = float(np.sum(wmu64 * w_eff * gx_s / mux_s))
                lx_id = float(lx_ge_exact * (W_e / W_x))
                sc_rec["R_ang_We_over_Wx"] = float(W_e / W_x)
                sc_rec["ELN_identity_err"] = float(abs(Ne * W_e / (Neb * W_eb) - 1.0))
                sc_rec["Lx_crit_identity_err"] = float(abs(lx_id - lx_num))
            # 33-snapshot Fornax helping count
            cnt_f = 0
            for _, row in df_snap.iterrows():
                s0, s1, s2 = an.build_source_spectra(
                    E, wE, row["L_e_52"] * 1e52, row["L_eb_52"] * 1e52, row["L_x_52"] * 1e52,
                    row["E_e_MeV"], row["E_eb_MeV"], row["E_x_MeV"],
                )
                fe0_ = s0[:, None] * (ge_s / mue_s)[None, :]
                feb0_ = s1[:, None] * (geb_s / mueb_s)[None, :]
                fx0_ = s2[:, None] * (gx_s / mux_s)[None, :]
                fe1_, feb1_, _, _, _ = pb.apply_ffc_prescription(fe0_, feb0_, fx0_, fx0_.copy(), E, wE, mu64, wmu64, sc, T_nue_eff=row["E_e_MeV"] / 3.15)
                u0e = np.sum(wmu64[None, :] * fe0_, axis=1) * E * pb.MEV_TO_ERG
                u0eb = np.sum(wmu64[None, :] * feb0_, axis=1) * E * pb.MEV_TO_ERG
                u1e = np.sum(wmu64[None, :] * fe1_, axis=1) * E * pb.MEV_TO_ERG
                u1eb = np.sum(wmu64[None, :] * feb1_, axis=1) * E * pb.MEV_TO_ERG
                if pb.specific_heating_per_gram(E, wE, u1e, u1eb, Ye=0.5, use_wm=True) > pb.specific_heating_per_gram(E, wE, u0e, u0eb, Ye=0.5, use_wm=True):
                    cnt_f += 1
            sc_rec["fornax_helping"] = cnt_f
            c_rec[sc] = sc_rec
        smooth_out["smooth_cases"][clbl] = c_rec
        print(f"  {clbl} (W={w_min_s:.3f}, AB={ab_s:.3f}): "
              f"BGK={c_rec['akaho_bgk_3f']['Lx_crit']:.4f}({c_rec['akaho_bgk_3f']['fornax_helping']}/33, err={c_rec['akaho_bgk_3f']['Lx_crit_identity_err']:.1e}) | "
              f"ECT-pow={c_rec['ect_power_2f']['Lx_crit']:.4f}({c_rec['ect_power_2f']['fornax_helping']}/33, err={c_rec['ect_power_2f']['Lx_crit_identity_err']:.1e}) | "
              f"Swap={c_rec['swap_tail_3f']['Lx_crit']:.4f}({c_rec['swap_tail_3f']['fornax_helping']}/33)")

    # 3 & 4. Parallel fine-Rs (0.2 km) tau_23 borderline checks & W_min=0.10/0.70 Mdot-invariance
    print("\n=== Extra Audits 3 & 4: Fine-Rs Borderline Fornax tau_23 & W_min Mdot-Invariance ===")
    fine_jobs = []
    # Borderline Fornax snapshots
    border_specs = [
        ("9M", 0.30, 0.10, ["none", "akaho_bgk_3f", "gt26_fd_2f", "swap_tail_3f"]),
        ("12M", 0.50, 0.70, ["none", "akaho_bgk_3f", "gt26_fd_2f"]),
        ("60M", 0.20, 0.70, ["none", "akaho_bgk_3f", "gt26_fd_2f"]),
        ("10M", 0.70, 0.70, ["none", "akaho_bgk_3f", "gt26_fd_2f"]),
        ("19M", 0.20, 0.70, ["none", "swap_tail_3f"]),
        ("10M", 0.30, 0.70, ["none", "swap_tail_3f"]),
    ]
    for m_lbl, t_lbl, wt, sc_list in border_specs:
        rr = df_snap[(df_snap["model"] == m_lbl) & (np.abs(df_snap["t_s"] - t_lbl) < 1e-6)].iloc[0]
        for sc in sc_list:
            fine_jobs.append((
                ("border", m_lbl, t_lbl, wt, sc), 0.35, sc,
                float(rr["Leb_over_Le"]), float(rr["Lx_over_Le"]),
                float(rr["E_e_MeV"]), float(rr["E_eb_MeV"]), float(rr["E_x_MeV"]), wt,
            ))
    # Fixed-spectra Mdot-invariance at W_min = 0.10 & 0.70 (fine-Rs tau_23)
    for wt in [0.10, 0.70]:
        for md in [0.10, 0.35, 0.80]:
            for sc in ["none", "akaho_bgk_3f"]:
                fine_jobs.append((("mdot_tau", wt, md, sc), md, sc, 0.90, 0.70, 12.0, 14.5, 16.2, wt))

    gain_jobs = []
    for wt in [0.10, 0.70]:
        for md in [0.10, 0.35, 0.80]:
            gain_jobs.append((("mdot_gain", wt, md, "none"), md, "none", "decoupling", wt))
            gain_jobs.append((("mdot_gain", wt, md, "akaho_bgk_3f"), md, "akaho_bgk_3f", "gain", wt))

    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        fine_res = dict(ex.map(_fine_lcrit_tau23_worker, fine_jobs))
        gain_res = dict(ex.map(_gain_lcrit_worker, gain_jobs))

    border_out = {}
    for m_lbl, t_lbl, wt, sc_list in border_specs:
        bk = f"{m_lbl}_t{t_lbl:.2f}_W{wt:.2f}"
        L0, r0 = fine_res[("border", m_lbl, t_lbl, wt, "none")]
        border_out[bk] = {"L0_52": L0, "Rs0_km": r0}
        for sc in sc_list:
            if sc == "none":
                continue
            L1, r1 = fine_res[("border", m_lbl, t_lbl, wt, sc)]
            border_out[bk][sc] = {"L_52": L1, "Rs_km": r1, "dL_crit_pct": 100.0 * (L1 / L0 - 1.0)}
        print(f"  [Fine-Rs 0.2km] {bk}: " + ", ".join(
            f"{sc}={border_out[bk][sc]['dL_crit_pct']:+.2f}%" for sc in sc_list if sc != "none"
        ))

    mdot_inv_wmin = {}
    for wt in [0.10, 0.70]:
        tau_d = {}
        gain_d = {}
        for md in [0.10, 0.35, 0.80]:
            L0t, _ = fine_res[("mdot_tau", wt, md, "none")]
            L1t, _ = fine_res[("mdot_tau", wt, md, "akaho_bgk_3f")]
            tau_d[f"Mdot_{md:.2f}"] = 100.0 * (L1t / L0t - 1.0)
            L0g = gain_res[("mdot_gain", wt, md, "none")]
            L1g = gain_res[("mdot_gain", wt, md, "akaho_bgk_3f")]
            gain_d[f"Mdot_{md:.2f}"] = 100.0 * (L1g / L0g - 1.0)
        t_vals = list(tau_d.values())
        g_vals = list(gain_d.values())
        mdot_inv_wmin[f"W_{wt:.2f}"] = {
            "tau_23_fine_Rs_BGK_pct": tau_d,
            "tau_23_span_pp": max(t_vals) - min(t_vals),
            "gain_rffc_rho_BGK_pct": gain_d,
            "gain_rffc_span_pp": max(g_vals) - min(g_vals),
        }
        print(f"  [Mdot-inv W={wt:.2f}] fine-Rs tau_23={[round(v,2) for v in t_vals]} (span {max(t_vals)-min(t_vals):.2f} pp) | "
              f"gain r_ffc={[round(v,2) for v in g_vals]} (span {max(g_vals)-min(g_vals):.2f} pp)")

    out_json = {
        "nmu_convergence": nmu_summary,
        "exact_split_angle_Wmin": split_summary,
        "deeper_nux_decoupling_Nmu64": deeper_nux_summary,
        "fixed_L_shock_radius_and_dEe_vs_Wmin": rs_wmin_out,
        "gt26_fd_2f_energy_quadrature_Eth_split": gt26_ne_out,
        "exact_universal_ELN_ratio_and_smooth_crossings": smooth_out,
        "fine_rs_borderline_tau23": border_out,
        "mdot_invariance_Wmin_BGK_Lx070_Ex135": mdot_inv_wmin,
        "runtime_sec": round(time.time() - t0, 2),
    }
    with open(os.path.join(args.out_dir, "wmin_extra_audit.json"), "w") as f:
        json.dump(out_json, f, indent=2)
    print(f"\nEXTRA AUDIT DONE in {out_json['runtime_sec']:.1f} s -> {args.out_dir}")


if __name__ == "__main__":
    main()
