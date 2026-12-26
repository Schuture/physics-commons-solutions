#!/usr/bin/env python3
"""Master reproducible experiment suite for PC-013830.

Runs:
  1. Theorem 1: Exact algebraic reduction of JM-LWP to Hoffmann, Glassmeier, & Feingold (2024).
  2. Theorem 2 & 3: Exact IFT elasticity verification, Schwarz symmetry, & E_col ablation.
  3. Activation closure verification against exact kappa-Kohler parcel solver.
  4. Tier 1 JM-LWP full phase diagram in (RH+, h_c, N_f, N_c), non-monotonicity, limits,
     sign-reversal thresholds RH*(h_c), albedo susceptibility S, and GCM runtime benchmark.
  5. Tier 2 Process-level validation:
       - Golovin (1963) exact kernel & mass conservation convergence (n_bins = 32, 48, 64, 96)
       - Parcel solver convergence (n_dry_f = 30, 60, 120; dt = 0.1, 0.05, 0.025 s)
       - Coupled MBL + SCE convergence (n_bins = 24, 36, 48, 64, 96; dt_sce = 20, 10, 5, 2.5 s;
         dt_mbl = 120, 60, 30, 15 s) + 1D multi-layer column check (N_z = 1, 4, 8, 12)
       - Causal fixed-meteorology grid across RH+, thickness h_c0, (FA, CSA)
       - Kernel comparison: Hall-like E(R,r) vs Long (1974) polynomial (testing Theorem 3!)
       - Physical ablations & sensitivities (a2=0, Wood 2007 off, subcloud evap off, exp vs lorentz,
         dtheta_l, F0 diurnal mean, rg_c, t_end = 6, 12, 24, 48 h)
  6. Publication-grade diagnostic figures in submission/PC-013830/figs/.

Run with:
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
  python3 submission/PC-013830/run_experiments.py
"""
import json
import math
import os
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import model_theory as MT
import process_model as PM

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(OUT_DIR, "data")
FIG_DIR = os.path.join(OUT_DIR, "figs")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


def pct(a, b):
    return (a / max(b, 1e-6) - 1.0) * 100.0


def cross_log(L00, L10, L01, L11):
    return math.log(max(L11, 1e-6) * max(L00, 1e-6) / (max(L10, 1e-6) * max(L01, 1e-6)))


def main():
    t_start = time.time()
    results = {}

    # ------------------------------------------------------------------
    # 1. Exact HGF24 Reduction (Theorem 1)
    # ------------------------------------------------------------------
    print("\n[1] Theorem 1: Exact HGF24 reduction")
    hgf_check = []
    for N in [5, 10, 30, 100, 300, 1000, 3000]:
        ex = MT.hgf24_exact(N)
        jm = MT.jm_lwp_steady_state(N, 0.0, 0.5, hgf24_limit=True)
        diff = abs(ex["L_gm2"] - jm["L_gm2"])
        hgf_check.append({
            "N_cm3": N, "L_gm2": ex["L_gm2"], "L_inf_h_gm2": ex["L_inf_h_gm2"],
            "m_inf": ex["m_inf"], "tau_p_h": ex["tau_p_h"], "max_diff": diff,
        })
        print(f"  N={N:4d}: L={ex['L_gm2']:6.2f} g/m2, m={ex['m_inf']:+.4f}, tau_p={ex['tau_p_h']:6.2f} h, diff={diff:.2e}")
    # Verify HGF24 Eq. (9): m_{inf,l} = 2/3*(m_{inf,h}+1) = 0.24
    m_low = MT.hgf24_exact(0.1)["m_inf"]
    m_high = MT.hgf24_exact(1e5)["m_inf"]
    results["theorem1_hgf24"] = {
        "table": hgf_check, "m_low_limit": m_low, "m_low_exact": 2.0 / 3.0 * (-0.64 + 1.0),
        "m_high_limit": m_high, "m_high_exact": -0.64,
    }
    print(f"  Limits: m_low={m_low:.6f} (exact 0.240000), m_high={m_high:.6f} (exact -0.640000)")

    # ------------------------------------------------------------------
    # 2. Theorem 2 & 3 Verification (IFT vs FD, Schwarz symmetry, E_col ablation)
    # ------------------------------------------------------------------
    print("\n[2] Theorem 2 & 3: IFT elasticities, Schwarz symmetry, & E_col ablation")
    ift_rows = []
    for rh in [0.10, 0.25, 0.40, 0.50, 0.60, 0.75, 0.90]:
        el = MT.jm_lwp_analytic_elasticities(200.0, 0.15, rh, hc0=340.0)
        ift_rows.append({"RH_plus": rh, **el})
        print(f"  RH+={rh:.2f}: L={el['L_gm2']:5.1f} rP={el['r_P']:.2f} | "
              f"m_f={el['m_f_IFT']:+.4f} (FD {el['m_f_FD']:+.4f}) | "
              f"m_c={el['m_c_IFT']:+.4f} (FD {el['m_c_FD']:+.4f}) | cross={el['cross_FD']:+.4f}")
    # Also test exact Schwarz symmetry via order-1 vs order-2 finite diff
    hm = 2e-3
    def mf_at(nc):
        return MT.jm_lwp_analytic_elasticities(200.0, nc, 0.60, hc0=340.0)["m_f_FD"]
    def mc_at(nf):
        return MT.jm_lwp_analytic_elasticities(nf, 0.15, 0.60, hc0=340.0)["m_c_FD"]
    dmf_dlnc = (mf_at(0.15 * math.exp(hm)) - mf_at(0.15 * math.exp(-hm))) / (2 * hm)
    dmc_dlnf = (mc_at(200.0 * math.exp(hm)) - mc_at(200.0 * math.exp(-hm))) / (2 * hm)
    print(f"  Schwarz symmetry @ RH+=0.60: dm_f/dlnNc={dmf_dlnc:+.6f}, dm_c/dlnNf={dmc_dlnf:+.6f}, "
          f"diff={abs(dmf_dlnc - dmc_dlnf):.2e}")

    # Ablation: E_col = const = 0.70 (uncoupled additive GCCN rain)
    p_uncoupled = dict(MT.DEFAULT_PARAMS, use_ecol_in_gccn=False)
    ablation_ecol = []
    for rh in [0.10, 0.30, 0.50, 0.70, 0.90]:
        for coupled, pdict in [(True, MT.DEFAULT_PARAMS), (False, p_uncoupled)]:
            s00 = MT.jm_lwp_steady_state(100, 0.01, rh, hc0=340, params=pdict)
            s10 = MT.jm_lwp_steady_state(400, 0.01, rh, hc0=340, params=pdict)
            s01 = MT.jm_lwp_steady_state(100, 0.40, rh, hc0=340, params=pdict)
            s11 = MT.jm_lwp_steady_state(400, 0.40, rh, hc0=340, params=pdict)
            ablation_ecol.append({
                "RH_plus": rh, "coupled_Ecol": coupled,
                "dFA_loC": pct(s10["L"], s00["L"]), "dFA_hiC": pct(s11["L"], s01["L"]),
                "dCSA_loF": pct(s01["L"], s00["L"]), "dCSA_hiF": pct(s11["L"], s10["L"]),
                "cross": cross_log(s00["L"], s10["L"], s01["L"], s11["L"]),
            })
            if rh in (0.50, 0.90):
                print(f"  E_col={'ON ' if coupled else 'OFF'} RH+={rh:.2f}: "
                      f"dFA={pct(s10['L'],s00['L']):+6.1f}%/{pct(s11['L'],s01['L']):+6.1f}%, "
                      f"dCSA={pct(s01['L'],s00['L']):+6.1f}%/{pct(s11['L'],s10['L']):+6.1f}%, "
                      f"cross={cross_log(s00['L'],s10['L'],s01['L'],s11['L']):+.3f}")
    results["theorem2_ift"] = ift_rows
    results["schwarz_symmetry"] = {"dmf_dlnc": dmf_dlnc, "dmc_dlnf": dmc_dlnf, "abs_diff": abs(dmf_dlnc - dmc_dlnf)}
    results["theorem3_ecol_ablation"] = ablation_ecol

    # ------------------------------------------------------------------
    # 3. Activation Closure vs Exact kappa-Kohler Parcel Solver
    # ------------------------------------------------------------------
    print("\n[3] Bimodal activation closure vs exact kappa-Kohler parcel solver")
    act_rows = []
    rel_errs = []
    for Nf in [30, 80, 150, 300, 600]:
        for Nc in [0.0, 0.1, 0.5, 1.0]:
            Ndf_p, _, _, _, rwv, smax = PM.activate_bimodal_parcel(Nf, Nc, rg_c=2.4e-6)
            Ndf_p_cm3 = Ndf_p * 1e-6
            Ndf_c_cm3 = MT.activation_closure(Nf, Nc)
            err = (Ndf_c_cm3 - Ndf_p_cm3) / Ndf_p_cm3
            rel_errs.append(err)
            act_rows.append({"Nf": Nf, "Nc": Nc, "Nd_parcel": Ndf_p_cm3, "Nd_closure": Ndf_c_cm3,
                             "rel_err": err, "rwc_um": rwv * 1e6, "Smax_pct": smax})
    rmse_act = math.sqrt(sum(e * e for e in rel_errs) / len(rel_errs))
    max_act = max(abs(e) for e in rel_errs)
    print(f"  RMSE rel err={rmse_act*100:.2f}%, max abs rel err={max_act*100:.2f}%, "
          f"parcel rwc_vol range={min(r['rwc_um'] for r in act_rows if r['Nc']>0):.2f}-"
          f"{max(r['rwc_um'] for r in act_rows if r['Nc']>0):.2f} um")
    results["activation_check"] = {"rmse_rel": rmse_act, "max_rel": max_act, "rows": act_rows}

    # ------------------------------------------------------------------
    # 4. Tier 1 Full Scans, Limits, Sign Reversal, Non-Monotonicity, GCM Speed
    # ------------------------------------------------------------------
    print("\n[4] Tier 1 JM-LWP full scans, limits, sign reversal, albedo susceptibility, runtime")
    rh_grid = np.linspace(0.05, 0.95, 19)
    hc_grid = [160, 220, 280, 340, 400, 480]
    t1_scan = []
    # Moderate thickness benchmark (FA: 100->400, CSA: 0.01->0.40) and wide FA (50->400)
    for rh in rh_grid:
        s00 = MT.jm_lwp_steady_state(100, 0.01, float(rh), hc0=340)
        s10 = MT.jm_lwp_steady_state(400, 0.01, float(rh), hc0=340)
        s01 = MT.jm_lwp_steady_state(100, 0.40, float(rh), hc0=340)
        s11 = MT.jm_lwp_steady_state(400, 0.40, float(rh), hc0=340)
        sw0 = MT.jm_lwp_steady_state(50, 0.01, float(rh), hc0=340)
        sw1 = MT.jm_lwp_steady_state(400, 0.01, float(rh), hc0=340)
        el = MT.jm_lwp_analytic_elasticities(150, 0.10, float(rh), hc0=340)
        t1_scan.append({
            "RH_plus": float(rh), "L00": s00["L_gm2"], "L10": s10["L_gm2"], "L01": s01["L_gm2"], "L11": s11["L_gm2"],
            "dFA_loC": pct(s10["L"], s00["L"]), "dFA_hiC": pct(s11["L"], s01["L"]),
            "dFA_wide": pct(sw1["L"], sw0["L"]),
            "dCSA_loF": pct(s01["L"], s00["L"]), "dCSA_hiF": pct(s11["L"], s10["L"]),
            "cross": cross_log(s00["L"], s10["L"], s01["L"], s11["L"]),
            "m_f": el["m_f_IFT"], "m_c": el["m_c_IFT"],
            "S_albedo": MT.albedo_susceptibility(el["m_f_IFT"]),
            "Pf_00": s00["Pf_mmd"], "Pc_01": s01["Pc_mmd"],
            "re_00": s00["re_um"], "re_10": s10["re_um"],
            "eta_ent": s00["eta_ent"], "E_tot": s00["E_tot"],
        })
        if abs(rh - round(rh * 5) / 5) < 0.01 or abs(rh - 0.10) < 0.01 or abs(rh - 0.50) < 0.01 or abs(rh - 0.90) < 0.01:
            row = t1_scan[-1]
            print(f"  RH+={rh:.2f}: L00={row['L00']:5.1f} dFA={row['dFA_loC']:+6.1f}%/{row['dFA_hiC']:+6.1f}% "
                  f"(wide {row['dFA_wide']:+6.1f}%) dCSA={row['dCSA_loF']:+6.1f}%/{row['dCSA_hiF']:+6.1f}% "
                  f"cross={row['cross']:+.3f} S={row['S_albedo']:+.3f}")

    # 2D phase diagram (RH+, hc) for sign reversal thresholds RH*_f(hc), RH*_c(hc) at fixed cloud base zb0=440m
    rh_fine = np.linspace(0.05, 0.95, 91)
    phase_2d = {"rh": rh_fine.tolist(), "hc": hc_grid, "dFA": [], "dCSA": [], "dCSA_hiF": [],
                "rP": [], "rh_star_FA": {}, "rh_star_CSA_loF": {}, "rh_star_CSA_hiF": {}}
    for hc in hc_grid:
        ekw_hc = {"h0": 440.0 + hc}
        dfa_row, dcsa_row, dcsah_row, rp_row = [], [], [], []
        for rh in rh_fine:
            s00 = MT.jm_lwp_steady_state(100, 0.01, float(rh), hc0=hc, env_kwargs=ekw_hc)
            s10 = MT.jm_lwp_steady_state(400, 0.01, float(rh), hc0=hc, env_kwargs=ekw_hc)
            s01 = MT.jm_lwp_steady_state(100, 0.40, float(rh), hc0=hc, env_kwargs=ekw_hc)
            s11 = MT.jm_lwp_steady_state(400, 0.40, float(rh), hc0=hc, env_kwargs=ekw_hc)
            dfa_row.append(pct(s10["L"], s00["L"]))
            dcsa_row.append(pct(s01["L"], s00["L"]))
            dcsah_row.append(pct(s11["L"], s10["L"]))
            rp_row.append(s00["r_P"])
        phase_2d["dFA"].append(dfa_row)
        phase_2d["dCSA"].append(dcsa_row)
        phase_2d["dCSA_hiF"].append(dcsah_row)
        phase_2d["rP"].append(rp_row)
        def find_zero(vals):
            for i in range(len(vals) - 1):
                if vals[i] * vals[i + 1] <= 0.0 and vals[i] != vals[i + 1]:
                    frac = -vals[i] / (vals[i + 1] - vals[i])
                    return float(rh_fine[i] + frac * (rh_fine[i + 1] - rh_fine[i]))
            return None
        zf, zc, zch = find_zero(dfa_row), find_zero(dcsa_row), find_zero(dcsah_row)
        phase_2d["rh_star_FA"][str(hc)] = zf
        phase_2d["rh_star_CSA_loF"][str(hc)] = zc
        phase_2d["rh_star_CSA_hiF"][str(hc)] = zch
        print(f"  Phase hc={hc:3d}m (zb0=440m): RH*_FA={zf}, RH*_CSA(loF)={zc}, RH*_CSA(hiF)={zch}, rP(0.1)={rp_row[5]:.2f}, rP(0.9)={rp_row[-6]:.2f}")

    # Asymptotic limiting cases
    limits = {
        "CSA_to_0": MT.jm_lwp_steady_state(150, 0.0, 0.5, hc0=340),
        "FA_to_0": MT.jm_lwp_steady_state(0.0, 0.2, 0.5, hc0=340),
        "RH_100": MT.jm_lwp_steady_state(150, 0.1, 1.0, hc0=340),
        "RH_0": MT.jm_lwp_steady_state(150, 0.1, 0.0, hc0=340),
        "thin_hc80": MT.jm_lwp_steady_state(150, 0.1, 0.5, hc0=80),
        "thick_hc600": MT.jm_lwp_steady_state(150, 0.1, 0.5, hc0=600),
        "polluted_Nf5000": MT.jm_lwp_steady_state(5000, 0.1, 0.85, hc0=340),
    }
    limits_clean = {k: {"L_gm2": v["L_gm2"], "Pf_mmd": v["Pf_mmd"], "Pc_mmd": v["Pc_mmd"],
                        "r_P": v["r_P"], "E_tot": v["E_tot"], "re_um": v["re_um"]}
                    for k, v in limits.items()}

    # Non-monotonicity of L(Nf) at intermediate RH+ (Liu et al. 2026)
    nf_curve = np.geomspace(15, 1000, 40)
    nonmono = {}
    for rh in [0.15, 0.35, 0.50, 0.70, 0.90]:
        Ls = [MT.jm_lwp_steady_state(float(nf), 0.05, rh, hc0=340)["L_gm2"] for nf in nf_curve]
        nonmono[str(rh)] = Ls

    # Runtime benchmark (GCM column feasibility)
    t_b0 = time.time()
    n_bench = 2000
    env_b = MT.build_environment(0.5, hc0=340)
    for i in range(n_bench):
        # 1 GCM timestep explicit tendency evaluation (single call to jm_lwp_terms)
        _ = MT.jm_lwp_terms(0.09, 100.0 + (i % 50), 0.05 + 0.001 * (i % 20), env_b)
    us_per_col_step = (time.time() - t_b0) / n_bench * 1e6
    print(f"  GCM runtime: {us_per_col_step:.2f} us per column tendency call (pure Python, zero bins!)")

    results["tier1_scan"] = t1_scan
    results["tier1_phase_2d"] = phase_2d
    results["tier1_limits"] = limits_clean
    results["tier1_nonmono"] = {"nf": nf_curve.tolist(), "L_gm2": nonmono}
    results["gcm_us_per_col_step"] = us_per_col_step

    # ------------------------------------------------------------------
    # 5A. Tier 2 Golovin Exact Kernel & Parcel Convergence
    # ------------------------------------------------------------------
    print("\n[5A] Tier 2 numerical validation: Golovin (1963) & parcel convergence")
    gol_rows = []
    for nb in [32, 48, 64, 96]:
        g = PM.validate_golovin(n_bins=nb, dt=2.0, t_end=1800.0)
        gol_rows.append(g)
        print(f"  Golovin n_bins={nb:2d}: mass_err={g['mass_err']:.2e}, rel_err={g['rel_err']*100:.3f}%")
    parcel_conv = []
    for nf_b, dt_p in [(30, 0.1), (60, 0.05), (120, 0.025)]:
        ndf, _, _, _, rwv, smax = PM.activate_bimodal_parcel(180, 0.3, n_dry_f=nf_b, n_dry_c=nf_b // 2, dt=dt_p, rg_c=2.4e-6)
        parcel_conv.append({"n_dry_f": nf_b, "dt": dt_p, "Nd_f_cm3": ndf * 1e-6, "rwc_um": rwv * 1e6, "Smax_pct": smax})
        print(f"  Parcel n_dry_f={nf_b:3d} dt={dt_p:.3f}s: Nd_f={ndf*1e-6:.3f} cm^-3, rwc={rwv*1e6:.3f} um, Smax={smax:.4f}%")
    results["golovin_validation"] = gol_rows
    results["golovin_dt_check"] = [PM.validate_golovin(n_bins=64, dt=dt, t_end=1800.0)
                                   for dt in [10.0, 5.0, 2.0, 1.0, 0.5]]
    results["parcel_convergence"] = parcel_conv

    env_fx = MT.build_environment(0.50, hc0=340.0)
    t_fx1 = MT.jm_lwp_terms(0.10, 100.0, 0.05, env_fx)
    t_fx2 = MT.jm_lwp_terms(0.10, 450.0, 0.05, env_fx)
    results["fixed_lwp_microphysics"] = {
        "LWP_gm2": 100.0, "Nc_cm3": 0.05, "Nf_from": 100.0, "Nf_to": 450.0,
        "re_from_um": t_fx1["r_e_f"] * 1e6, "re_to_um": t_fx2["r_e_f"] * 1e6,
        "re_pct": pct(t_fx2["r_e_f"], t_fx1["r_e_f"]),
        "P_from_mmd": t_fx1["P_tot"] * 86400.0, "P_to_mmd": t_fx2["P_tot"] * 86400.0,
        "P_ratio": t_fx2["P_tot"] / t_fx1["P_tot"],
    }

    # ------------------------------------------------------------------
    # 5B. Tier 2 Coupled MBL Convergence (n_bins, dt_sce, dt_mbl + refinement beyond!)
    # ------------------------------------------------------------------
    print("\n[5B] Tier 2 coupled MBL + SCE convergence (at RH+=0.50, Nf=180, Nc=0.50, hc0=360m)")
    conv_bins = []
    for nb in [24, 36, 48, 64, 96]:
        r = PM.run_coupled_mbl(180, 0.50, 0.50, n_bins=nb, dt_sce=5.0, dt_mbl=60.0, kernel_mode=0)
        conv_bins.append({"n_bins": nb, **r})
        print(f"  n_bins={nb:2d}: L={r['L_gm2']:6.2f} g/m2, P={r['P_mmd']:.3f} mm/d, we={r['we_mms']:.3f} mm/s, vt={r['vt_cms']:.3f} cm/s")
    conv_dt_sce = []
    for dts in [20.0, 10.0, 5.0, 2.5, 1.25]:
        r = PM.run_coupled_mbl(180, 0.50, 0.50, n_bins=48, dt_sce=dts, dt_mbl=60.0, kernel_mode=0)
        conv_dt_sce.append({"dt_sce": dts, **r})
        print(f"  dt_sce={dts:5.2f}s: L={r['L_gm2']:6.2f} g/m2, P={r['P_mmd']:.3f} mm/d, we={r['we_mms']:.3f} mm/s")
    conv_dt_mbl = []
    for dtm in [120.0, 60.0, 30.0, 15.0]:
        r = PM.run_coupled_mbl(180, 0.50, 0.50, n_bins=48, dt_sce=5.0, dt_mbl=dtm, kernel_mode=0)
        conv_dt_mbl.append({"dt_mbl": dtm, **r})
        print(f"  dt_mbl={dtm:5.1f}s: L={r['L_gm2']:6.2f} g/m2, P={r['P_mmd']:.3f} mm/d, we={r['we_mms']:.3f} mm/s")
    results["convergence"] = {"n_bins": conv_bins, "dt_sce": conv_dt_sce, "dt_mbl": conv_dt_mbl}

    # ------------------------------------------------------------------
    # 5C. Tier 2 Causal Fixed-Meteorology Grid (Hall-like vs Long 1974!)
    # ------------------------------------------------------------------
    print("\n[5C] Tier 2 causal grid: Hall-like E(R,r) vs Long (1974) [hc0=360m, dt_sce=5s, FA: 180->600, CSA: 0.005->0.50]")
    t2_kernels = {}
    for mode, key in [(0, "hall_like"), (1, "long_1974")]:
        rows = []
        for rh in [0.10, 0.25, 0.40, 0.50, 0.65, 0.80, 0.90]:
            r00 = PM.run_coupled_mbl(180, 0.005, rh, hc0_target=360, dt_sce=5.0, kernel_mode=mode)
            r10 = PM.run_coupled_mbl(600, 0.005, rh, hc0_target=360, dt_sce=5.0, kernel_mode=mode)
            r01 = PM.run_coupled_mbl(180, 0.50, rh, hc0_target=360, dt_sce=5.0, kernel_mode=mode)
            r11 = PM.run_coupled_mbl(600, 0.50, rh, hc0_target=360, dt_sce=5.0, kernel_mode=mode)
            row = {
                "RH_plus": rh,
                "L00": r00["L_gm2"], "L10": r10["L_gm2"], "L01": r01["L_gm2"], "L11": r11["L_gm2"],
                "P00": r00["P_mmd"], "P10": r10["P_mmd"], "P01": r01["P_mmd"], "P11": r11["P_mmd"],
                "we00": r00["we_mms"], "we10": r10["we_mms"], "we01": r01["we_mms"], "we11": r11["we_mms"],
                "re00": r00["re_um"], "re10": r10["re_um"], "vt00": r00["vt_cms"], "vt01": r01["vt_cms"],
                "dFA_loC": pct(r10["L_gm2"], r00["L_gm2"]), "dFA_hiC": pct(r11["L_gm2"], r01["L_gm2"]),
                "dCSA_loF": pct(r01["L_gm2"], r00["L_gm2"]), "dCSA_hiF": pct(r11["L_gm2"], r10["L_gm2"]),
                "cross": cross_log(r00["L_gm2"], r10["L_gm2"], r01["L_gm2"], r11["L_gm2"]),
            }
            rows.append(row)
            print(f"  {key:9s} RH+={rh:.2f}: L00={row['L00']:5.1f} dFA={row['dFA_loC']:+6.1f}%/{row['dFA_hiC']:+6.1f}% "
                  f"dCSA={row['dCSA_loF']:+6.1f}%/{row['dCSA_hiF']:+6.1f}% cross={row['cross']:+.3f}")
        t2_kernels[key] = rows
    results["tier2_kernels"] = t2_kernels

    # ------------------------------------------------------------------
    # 5D. Tier 2 Thickness Transition & 1D Multi-Layer Vertical Check
    # ------------------------------------------------------------------
    print("\n[5D] Tier 2 thickness transition (RH+=0.50, Hall-like, dt_sce=5s) & multi-layer N_z check")
    t2_thick = []
    for hc in [180, 260, 360, 480]:
        r00 = PM.run_coupled_mbl(180, 0.005, 0.50, hc0_target=hc, dt_sce=5.0, kernel_mode=0)
        r10 = PM.run_coupled_mbl(600, 0.005, 0.50, hc0_target=hc, dt_sce=5.0, kernel_mode=0)
        r01 = PM.run_coupled_mbl(180, 0.50, 0.50, hc0_target=hc, dt_sce=5.0, kernel_mode=0)
        r11 = PM.run_coupled_mbl(600, 0.50, 0.50, hc0_target=hc, dt_sce=5.0, kernel_mode=0)
        row = {
            "hc0_m": hc, "L00": r00["L_gm2"], "P00": r00["P_mmd"],
            "dFA_loC": pct(r10["L_gm2"], r00["L_gm2"]), "dFA_hiC": pct(r11["L_gm2"], r01["L_gm2"]),
            "dCSA_loF": pct(r01["L_gm2"], r00["L_gm2"]), "dCSA_hiF": pct(r11["L_gm2"], r10["L_gm2"]),
            "cross": cross_log(r00["L_gm2"], r10["L_gm2"], r01["L_gm2"], r11["L_gm2"]),
        }
        t2_thick.append(row)
        print(f"  hc0={hc:3d}m: L00={row['L00']:5.1f} P00={row['P00']:.2f} "
              f"dFA={row['dFA_loC']:+6.1f}%/{row['dFA_hiC']:+6.1f}% dCSA={row['dCSA_loF']:+6.1f}%/{row['dCSA_hiF']:+6.1f}% cross={row['cross']:+.3f}")

    # Multi-layer 1D vertical column check (N_z = 4, 8, 12 at RH+=0.10 and RH+=0.50)
    multiz_rows = []
    for nz in [4, 8, 12]:
        for rh in [0.10, 0.50]:
            r00 = PM.run_coupled_mbl_multiz(180, 0.005, rh, nz=nz, n_bins=36, dt_sce=10.0, kernel_mode=0)
            r10 = PM.run_coupled_mbl_multiz(600, 0.005, rh, nz=nz, n_bins=36, dt_sce=10.0, kernel_mode=0)
            r01 = PM.run_coupled_mbl_multiz(180, 0.50, rh, nz=nz, n_bins=36, dt_sce=10.0, kernel_mode=0)
            r11 = PM.run_coupled_mbl_multiz(600, 0.50, rh, nz=nz, n_bins=36, dt_sce=10.0, kernel_mode=0)
            row = {
                "nz": nz, "RH_plus": rh, "L00": r00["L_gm2"], "P00": r00["P_mmd"],
                "dFA_loC": pct(r10["L_gm2"], r00["L_gm2"]), "dFA_hiC": pct(r11["L_gm2"], r01["L_gm2"]),
                "dCSA_loF": pct(r01["L_gm2"], r00["L_gm2"]), "dCSA_hiF": pct(r11["L_gm2"], r10["L_gm2"]),
                "cross": cross_log(r00["L_gm2"], r10["L_gm2"], r01["L_gm2"], r11["L_gm2"]),
            }
            multiz_rows.append(row)
            print(f"  1D-col Nz={nz:2d} RH+={rh:.2f}: L00={row['L00']:5.1f} P00={row['P00']:.2f} "
                  f"dFA={row['dFA_loC']:+6.1f}%/{row['dFA_hiC']:+6.1f}% dCSA={row['dCSA_loF']:+6.1f}%/{row['dCSA_hiF']:+6.1f}% cross={row['cross']:+.3f}")
    results["tier2_thickness"] = t2_thick
    results["tier2_multiz"] = multiz_rows

    # ------------------------------------------------------------------
    # 5E. Tier 2 Physical Ablations & Parameter Sensitivities
    # ------------------------------------------------------------------
    print("\n[5E] Tier 2 physical ablations & sensitivities (dt_sce=5s)")
    sens_cases = [
        ("baseline", {}),
        ("no_sed_ent_a2_0", {"a2": 0.0}),
        ("no_wood_stab", {"use_wood_stab": False}),
        ("no_subcloud_evap", {"use_subcloud_evap": False}),
        ("exp_phi_sed", {"sed_shape": "exp"}),
        ("diurnal_F0_45", {"F0": 45.0}),
        ("dtheta_6.5K", {"dtheta_l_init": 6.5}),
        ("dtheta_10.5K", {"dtheta_l_init": 10.5}),
        ("rg_c_1.6um", {"rg_c": 1.6e-6}),
        ("rg_c_3.2um", {"rg_c": 3.2e-6}),
        ("t_end_6h", {"t_end_h": 6.0}),
        ("t_end_24h", {"t_end_h": 24.0}),
    ]
    sens_rows = []
    for name, kw in sens_cases:
        pair = {}
        for rh in [0.10, 0.50]:
            r00 = PM.run_coupled_mbl(180, 0.005, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0, **kw)
            r10 = PM.run_coupled_mbl(600, 0.005, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0, **kw)
            r01 = PM.run_coupled_mbl(180, 0.50, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0, **kw)
            r11 = PM.run_coupled_mbl(600, 0.50, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0, **kw)
            pair[f"RH{rh:.2f}"] = {
                "L00": r00["L_gm2"], "dFA_loC": pct(r10["L_gm2"], r00["L_gm2"]),
                "dFA_hiC": pct(r11["L_gm2"], r01["L_gm2"]),
                "dCSA_loF": pct(r01["L_gm2"], r00["L_gm2"]),
                "dCSA_hiF": pct(r11["L_gm2"], r10["L_gm2"]),
                "cross": cross_log(r00["L_gm2"], r10["L_gm2"], r01["L_gm2"], r11["L_gm2"]),
            }
        sens_rows.append({"case": name, **pair})
        p10, p50 = pair["RH0.10"], pair["RH0.50"]
        print(f"  {name:18s} | RH.10: dFA={p10['dFA_loC']:+5.1f}% dCSA={p10['dCSA_loF']:+5.1f}% x={p10['cross']:+.2f} "
              f"| RH.50: dFA={p50['dFA_loC']:+5.1f}% dCSA={p50['dCSA_loF']:+5.1f}% x={p50['cross']:+.2f}")
    results["tier2_sensitivity"] = sens_rows

    # Also test high-RH supermodularity boundary in Tier 2 (Nf: 350->1000 at RH+=0.50, 0.80, 0.90)
    hi_rh_check = []
    for rh in [0.50, 0.80, 0.90]:
        r00 = PM.run_coupled_mbl(350, 0.005, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0)
        r10 = PM.run_coupled_mbl(1000, 0.005, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0)
        r01 = PM.run_coupled_mbl(350, 0.50, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0)
        r11 = PM.run_coupled_mbl(1000, 0.50, rh, hc0_target=360, dt_sce=5.0, kernel_mode=0)
        row = {
            "RH_plus": rh, "L00": r00["L_gm2"], "L10": r10["L_gm2"],
            "dFA_loC": pct(r10["L_gm2"], r00["L_gm2"]), "dFA_hiC": pct(r11["L_gm2"], r01["L_gm2"]),
            "dCSA_loF": pct(r01["L_gm2"], r00["L_gm2"]), "dCSA_hiF": pct(r11["L_gm2"], r10["L_gm2"]),
            "cross": cross_log(r00["L_gm2"], r10["L_gm2"], r01["L_gm2"], r11["L_gm2"]),
        }
        hi_rh_check.append(row)
        print(f"  High-FA (350->1000) RH+={rh:.2f}: dFA={row['dFA_loC']:+5.1f}%/{row['dFA_hiC']:+5.1f}% "
              f"dCSA={row['dCSA_loF']:+5.1f}%/{row['dCSA_hiF']:+5.1f}% cross={row['cross']:+.3f}")
    results["tier2_high_fa_check"] = hi_rh_check

    # Spot-check refinement at dt_sce = 2.5 s for key causal boxes & Theorem 3
    dt25_rows = []
    for mode, key in [(0, "hall_like"), (1, "long_1974")]:
        for rh in [0.10, 0.50]:
            r00 = PM.run_coupled_mbl(180, 0.005, rh, hc0_target=360, dt_sce=2.5, kernel_mode=mode)["L_gm2"]
            r10 = PM.run_coupled_mbl(600, 0.005, rh, hc0_target=360, dt_sce=2.5, kernel_mode=mode)["L_gm2"]
            r01 = PM.run_coupled_mbl(180, 0.50, rh, hc0_target=360, dt_sce=2.5, kernel_mode=mode)["L_gm2"]
            r11 = PM.run_coupled_mbl(600, 0.50, rh, hc0_target=360, dt_sce=2.5, kernel_mode=mode)["L_gm2"]
            dt25_rows.append({
                "kernel": key, "RH_plus": rh,
                "dFA_loC": pct(r10, r00), "dFA_hiC": pct(r11, r01),
                "dCSA_loF": pct(r01, r00), "dCSA_hiF": pct(r11, r10),
                "cross": cross_log(r00, r10, r01, r11),
            })
    results["tier2_dt_refinement_2p5s"] = dt25_rows

    # ------------------------------------------------------------------
    # Save results JSON
    # ------------------------------------------------------------------
    results["elapsed_s"] = time.time() - t_start
    out_json = os.path.join(DATA_DIR, "results.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_json} (elapsed {results['elapsed_s']:.1f} s)")

    # ------------------------------------------------------------------
    # 6. Generate diagnostic figures
    # ------------------------------------------------------------------
    make_figures(results)
    print(f"Saved figures to {FIG_DIR}/")


def make_figures(res):
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: RH+ dependence of FA & CSA LWP responses + cross-mode interaction (Tier 1 vs Tier 2)
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.1))
    rh1 = [r["RH_plus"] * 100 for r in res["tier1_scan"]]
    rh2 = [r["RH_plus"] * 100 for r in res["tier2_kernels"]["hall_like"]]
    t2h = res["tier2_kernels"]["hall_like"]
    t2l = res["tier2_kernels"]["long_1974"]

    ax = axes[0]
    ax.axhline(0, color="k", lw=0.8)
    ax.plot(rh1, [r["dFA_loC"] for r in res["tier1_scan"]], "-", lw=2, color="tab:blue", label="JM-LWP FA (low CSA)")
    ax.plot(rh1, [r["dFA_hiC"] for r in res["tier1_scan"]], "--", lw=1.8, color="tab:blue", label="JM-LWP FA (high CSA)")
    ax.plot(rh2, [r["dFA_loC"] for r in t2h], "o-", lw=1.5, color="tab:cyan", label="SCE-MBL FA (low CSA)")
    ax.plot(rh2, [r["dFA_hiC"] for r in t2h], "s--", lw=1.5, color="navy", label="SCE-MBL FA (high CSA)")
    ax.axvspan(40, 60, color="gold", alpha=0.14, label="Liu25 reversal band")
    ax.set_xlabel("Cloud-top RH$_+$ (%)")
    ax.set_ylabel("$\Delta$LWP / LWP (%)")
    ax.set_title("(a) Fine Aerosol (FA) Response")
    ax.legend(fontsize=7.5, loc="upper left")

    ax = axes[1]
    ax.axhline(0, color="k", lw=0.8)
    ax.plot(rh1, [r["dCSA_loF"] for r in res["tier1_scan"]], "-", lw=2, color="tab:red", label="JM-LWP CSA (low FA)")
    ax.plot(rh1, [r["dCSA_hiF"] for r in res["tier1_scan"]], "--", lw=1.8, color="tab:red", label="JM-LWP CSA (high FA)")
    ax.plot(rh2, [r["dCSA_loF"] for r in t2h], "o-", lw=1.5, color="tab:orange", label="SCE-MBL CSA (low FA)")
    ax.plot(rh2, [r["dCSA_hiF"] for r in t2h], "s--", lw=1.5, color="darkred", label="SCE-MBL CSA (high FA)")
    ax.axvspan(40, 60, color="gold", alpha=0.14)
    ax.set_xlabel("Cloud-top RH$_+$ (%)")
    ax.set_title("(b) Coarse Sea-Spray (CSA) Response")
    ax.legend(fontsize=7.5, loc="upper right", framealpha=0.9)

    ax = axes[2]
    ax.axhline(0, color="k", lw=0.8)
    ax.plot(rh1, [r["cross"] for r in res["tier1_scan"]], "-", lw=2, color="tab:purple", label="JM-LWP (E$_{col}$ coupled)")
    ax.plot(rh2, [r["cross"] for r in t2h], "o-", lw=1.8, color="tab:green", label="SCE-MBL (Hall-like E(R,r))")
    ax.plot(rh2, [r["cross"] for r in t2l], "x--", lw=1.8, color="tab:gray", label="SCE-MBL (Long 1974)")
    ax.set_xlabel("Cloud-top RH$_+$ (%)")
    ax.set_ylabel(r"$\Delta^2 \ln\mathrm{LWP}$ (supermodular > 0)")
    ax.set_title("(c) Cross-Mode Interaction (Theorem 3)")
    ax.legend(fontsize=7.5, loc="best")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_rh_responses_and_crossmode.png"), dpi=160)
    plt.close(fig)

    # Fig 2: 2D Phase Diagram in (RH+, h_c) from JM-LWP
    p2 = res["tier1_phase_2d"]
    rh_arr = np.array(p2["rh"]) * 100
    hc_arr = np.array(p2["hc"])
    dfa = np.array(p2["dFA"])
    dcsa = np.array(p2["dCSA"])
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.1))
    im0 = axes[0].contourf(rh_arr, hc_arr, np.clip(dfa, -60, 120), levels=18, cmap="RdBu")
    axes[0].contour(rh_arr, hc_arr, dfa, levels=[0], colors="k", linewidths=2)
    axes[0].set_title("(a) $\Delta$LWP/LWP (%) to FA (100→400 cm$^{-3}$)")
    axes[0].set_xlabel("Cloud-top RH$_+$ (%)")
    axes[0].set_ylabel("Background cloud thickness $h_{c0}$ (m)")
    fig.colorbar(im0, ax=axes[0])

    im1 = axes[1].contourf(rh_arr, hc_arr, np.clip(dcsa, -70, 70), levels=18, cmap="RdBu_r")
    axes[1].contour(rh_arr, hc_arr, dcsa, levels=[0], colors="k", linewidths=2)
    axes[1].set_title("(b) $\Delta$LWP/LWP (%) to CSA (0.01→0.40 cm$^{-3}$)")
    axes[1].set_xlabel("Cloud-top RH$_+$ (%)")
    fig.colorbar(im1, ax=axes[1])
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_phase_diagram_rh_hc.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Non-monotonic L(N_f) & HGF24 comparison + Albedo susceptibility S
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    nf = np.array(res["tier1_nonmono"]["nf"])
    for rh_s, Ls in res["tier1_nonmono"]["L_gm2"].items():
        axes[0].semilogx(nf, Ls, lw=1.8, label=f"RH$_+$ = {int(float(rh_s)*100)}%")
    hgf_L = [MT.hgf24_exact(float(n))["L_gm2"] for n in nf]
    axes[0].semilogx(nf, hgf_L, "k--", lw=1.6, label="HGF24 (fixed $m_{\\infty,h}=-0.64$)")
    axes[0].set_xlabel("Fine aerosol $N_f$ (cm$^{-3}$)")
    axes[0].set_ylabel("LWP (g m$^{-2}$)")
    axes[0].set_title("(a) Non-monotonic LWP($N_f$) Transition")
    axes[0].legend(fontsize=7.5)

    axes[1].axhline(0, color="k", lw=0.8)
    axes[1].axhline(1.0 / 6.0, color="gray", ls=":", lw=1.2, label="Pure Twomey (A=0.5)")
    axes[1].plot(rh1, [r["S_albedo"] for r in res["tier1_scan"]], "o-", lw=2, color="tab:green", label="JM-LWP S(RH$_+$)")
    axes[1].set_xlabel("Cloud-top RH$_+$ (%)")
    axes[1].set_ylabel("Albedo susceptibility $S$")
    axes[1].set_title("(b) Albedo Susceptibility (HGF24 Eq. 1)")
    axes[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_nonmonotonic_and_susceptibility.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Convergence checks (Golovin, n_bins, dt_sce, dt_mbl)
    fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.6))
    gr = res["golovin_validation"]
    axes[0].semilogy([g["n_bins"] for g in gr], [g["rel_err"] * 100 for g in gr], "o-", lw=2)
    axes[0].set_xlabel("SCE bin count $K$")
    axes[0].set_ylabel("Golovin $M_2/M_1$ rel. error (%)")
    axes[0].set_title("(a) Golovin (1963) Validation")

    cb = res["convergence"]["n_bins"]
    axes[1].plot([c["n_bins"] for c in cb], [c["L_gm2"] for c in cb], "s-", lw=2, color="tab:blue")
    axes[1].set_xlabel("SCE bin count $K$")
    axes[1].set_ylabel("Final LWP (g m$^{-2}$)")
    axes[1].set_title("(b) Coupled MBL Bin Convergence")

    cs = res["convergence"]["dt_sce"]
    cm = res["convergence"]["dt_mbl"]
    axes[2].plot([c["dt_sce"] for c in cs], [c["L_gm2"] for c in cs], "o-", lw=2, label="Vary $\Delta t_{SCE}$ (s)")
    axes[2].plot([c["dt_mbl"] / 6.0 for c in cm], [c["L_gm2"] for c in cm], "^--", lw=1.8, label="Vary $\Delta t_{MBL}/6$ (s)")
    axes[2].set_xlabel("Time step scale (s)")
    axes[2].set_ylabel("Final LWP (g m$^{-2}$)")
    axes[2].set_title("(c) Time-Step Convergence")
    axes[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_convergence.png"), dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
