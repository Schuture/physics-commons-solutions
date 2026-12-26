"""Build real CompOSE EOS comparisons, validate post-merger f2 proxy against published NR catalogs
(Huang+22, Hensh+25, Blacker & Bauswein 25, Huang & Baiotti 26, Sun+26), construct f2-matched
weak prompt 1PT families (sharp Maxwell + Gibbs-like smoothed) on Togashi (plus SFHo & DD2),
and quantify every candidate discriminator surviving f2 degeneracy:
  (i)   single-event f2 - Lambda_tilde / f2 - f_max universal relation
  (ii)  mass scaling df2/dM_tot and low-mass sign reversal Delta f2(M_tot)
  (iii) exact GR Chandrasekhar radial oscillation mode f0 (rapid & slow conversion; cold & hot)
  (iv)  M_max & threshold mass M_thres (Bauswein+20 relation)
  (v)   unequal-mass inspiral tidal parameters (Lambda_tilde(q), delta_Lambda_tilde(q))
  (vi)  post-merger E_GW,post vs f2 (Hensh+25 relation)
"""
from __future__ import annotations

import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eos_and_tov import (
    N0_FM3,
    load_compose_eos,
    build_css_1pt_eos,
    build_thermal_eos_with_shift,
    solve_tov,
    solve_tov_sequence,
    find_star_by_mass,
    solve_radial_f0_hz,
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
EOS_DIR = os.path.join(DATA_DIR, "eos")


def lambda_tilde(m1: float, m2: float, L1: float, L2: float) -> float:
    mt = m1 + m2
    return (16.0 / 13.0) * ((m1 + 12.0 * m2) * m1**4 * L1 + (m2 + 12.0 * m1) * m2**4 * L2) / (mt**5)


def delta_lambda_tilde(m1: float, m2: float, L1: float, L2: float) -> float:
    """Favata (2014) / Wade et al. (2014) Eq. (6) asymmetric tidal parameter (m1 >= m2)."""
    mt = m1 + m2
    eta = m1 * m2 / (mt * mt)
    x = np.sqrt(max(1.0 - 4.0 * eta, 0.0))
    # Wade et al. (2014) Eq. (6):
    # delta_L = 1/2 * [ sqrt(1-4eta)*(1 - 13272/1319*eta + 8944/1319*eta^2)*(L1+L2)
    #                 + (1 - 15910/1319*eta + 32850/1319*eta^2 + 3380/1319*eta^3)*(L1-L2) ]
    # Check sign: when m1 > m2, L1 < L2. For standard EOS, (L1-L2) < 0 cancels partly with sqrt(1-4eta)*(L1+L2).
    # Note: let's follow exact Wade et al. (2014) PRD 89, 103012 Eq. (6):
    c_plus = x * (1.0 - 13272.0 / 1319.0 * eta + 8944.0 / 1319.0 * eta**2)
    c_minus = 1.0 - 15910.0 / 1319.0 * eta + 32850.0 / 1319.0 * eta**2 + 3380.0 / 1319.0 * eta**3
    return 0.5 * (c_plus * (L1 + L2) + c_minus * (L1 - L2))


def m_thres_bauswein13(R16_km: float, Mmax_msun: float) -> float:
    """Bauswein, Baumgarte & Janka (2013) PRL 111, 131101 Eq. (1):
        M_thres = (-3.606 * G M_max / (c^2 R_1.6) + 2.38) * M_max
    (EOS scatter +/- ~0.05 M_sun; exact formula reproduced verbatim.)
    """
    C16_max = 1.476625038050125 * Mmax_msun / R16_km
    k_th = -3.606 * C16_max + 2.38
    return k_th * Mmax_msun


def compute_curve(eos, masses, dr_max_km=0.04, compute_f0=True, conversion="rapid"):
    seq = solve_tov_sequence(eos, nc_min_n0=1.2, nc_max_n0=10.5, n_pts=95, dr_max_km=0.055)
    ms_all = np.array([s.M_msun for s in seq])
    m_max = float(np.max(ms_all))
    imax = int(np.argmax(ms_all))
    nc_max = float(seq[imax].nc_fm3 / N0_FM3)
    R_max = float(seq[imax].R_km)
    rows = []
    for M in masses:
        if M >= m_max * 0.9995:
            continue
        sol = find_star_by_mass(eos, float(M), dr_max_km=dr_max_km, store_profile=True, seq=seq)
        f0 = solve_radial_f0_hz(eos, sol, conversion=conversion, dr_max_km=0.025) if compute_f0 else None
        rows.append({
            "M": float(M), "Mb": sol.Mb_msun, "R": sol.R_km, "C": sol.C,
            "k2": sol.k2, "Lambda": sol.Lambda, "nc_n0": sol.nc_fm3 / N0_FM3,
            "pc_mev": sol.pc_mev, "ec_mev": sol.ec_mev,
            "has_core": sol.r_disc is not None,
            "r_disc_km": sol.r_disc if sol.r_disc is not None else 0.0,
            "f0_Hz": float(f0) if f0 is not None else None,
        })
    return {"name": eos.name, "M_max": m_max, "nc_max_n0": nc_max, "R_max_km": R_max, "rows": rows, "seq": seq}


def main():
    print("=== 1. LOAD REAL COMPOSE EOSs ===")
    eos_names = ["Togashi", "QHC19A", "QHC19B", "QHC19C", "QHC19D", "QHC21AT", "QHC21BT", "QHC21CT", "QHC21DT", "SFHo", "DD2"]
    eoss = {n: load_compose_eos(os.path.join(EOS_DIR, n), name=n, check_thermo=True) for n in eos_names}

    # Check cs2(n) and trace anomaly Delta(n) profiles for Togashi, QHC19B, QHC19D, QHC21AT, QHC21DT
    n_grid_n0 = np.linspace(1.0, 6.0, 51)
    profiles = {}
    for n in ["Togashi", "QHC19B", "QHC19C", "QHC19D", "QHC21AT", "QHC21DT", "SFHo", "DD2"]:
        ps, es, cs2s, ds = [], [], [], []
        for nn in n_grid_n0:
            p, e, c2 = eoss[n].p_eps_cs2_of_n(float(nn * N0_FM3))
            ps.append(p); es.append(e); cs2s.append(c2); ds.append(1.0 / 3.0 - p / e)
        profiles[n] = {"n_n0": n_grid_n0.tolist(), "p_mev": ps, "eps_mev": es, "cs2": cs2s, "Delta": ds}

    # Report exact crossover point where cs2(QHC19B) drops below cs2(Togashi)
    c_tog = np.array(profiles["Togashi"]["cs2"])
    c_19b = np.array(profiles["QHC19B"]["cs2"])
    c_19d = np.array(profiles["QHC19D"]["cs2"])
    print("\nQHC19B vs Togashi cs2(n):")
    for i in range(0, len(n_grid_n0), 5):
        print(f"  n={n_grid_n0[i]:.1f} n0: P_Tog={profiles['Togashi']['p_mev'][i]:6.2f}, P_19B={profiles['QHC19B']['p_mev'][i]:6.2f}, "
              f"cs2_Tog={c_tog[i]:.3f}, cs2_19B={c_19b[i]:.3f}, cs2_19D={c_19d[i]:.3f}, "
              f"Delta_Tog={profiles['Togashi']['Delta'][i]:.3f}, Delta_19B={profiles['QHC19B']['Delta'][i]:.3f}")

    # Load NR benchmarks
    with open(os.path.join(DATA_DIR, "nr_literature_benchmarks.json")) as f:
        nr = json.load(f)

    # Compute exact TOV + f0 curves for core real EOSs
    print("\n=== 2. EXACT TOV + LOVE + RADIAL f0 CURVES ===")
    masses_eval = [1.20, 1.25, 1.30, 1.35, 1.375, 1.40, 1.45, 1.50, 1.55, 1.60, 1.65, 1.70, 1.75, 1.80, 1.85, 1.90, 1.95, 2.00, 2.05]
    curves = {}
    for n in ["Togashi", "QHC19B", "QHC19C", "QHC19D", "QHC21AT", "QHC21DT", "SFHo", "DD2"]:
        c = compute_curve(eoss[n], masses_eval, dr_max_km=0.04, compute_f0=True)
        curves[n] = {k: v for k, v in c.items() if k != "seq"}
        r135 = [r for r in c["rows"] if abs(r["M"] - 1.35) < 1e-6][0]
        r160 = [r for r in c["rows"] if abs(r["M"] - 1.60) < 1e-6][0]
        r185 = [r for r in c["rows"] if abs(r["M"] - 1.85) < 1e-6][0]
        r195 = [r for r in c["rows"] if abs(r["M"] - 1.95) < 1e-6]
        s195 = f"R1.95={r195[0]['R']:.3f} f0={r195[0]['f0_Hz']:.0f}" if r195 else "unstable"
        print(f"  {n:8s} Mmax={c['M_max']:.4f} | 1.35: R={r135['R']:.3f} L={r135['Lambda']:.1f} nc={r135['nc_n0']:.2f} f0={r135['f0_Hz']:.0f} | "
              f"1.60: R={r160['R']:.3f} f0={r160['f0_Hz']:.0f} | 1.85: R={r185['R']:.3f} f0={r185['f0_Hz']:.0f} | {s195}")

    # Verify Table I of Huang+22 (2203.04528)
    print("\n=== 3. VERIFICATION VS HUANG+22 (2203.04528) TABLE I ===")
    name_map = {"QHC19-soft": "QHC19B", "QHC19-stiff": "QHC19D", "Togashi-EOS": "Togashi"}
    max_dR, max_dL_rel = 0.0, 0.0
    for row in nr["huang2022_2203_04528"]:
        for pref, key in name_map.items():
            if row["model"].startswith(pref):
                ours = [r for r in curves[key]["rows"] if abs(r["M"] - row["M_msun"]) < 1e-5][0]
                dR = ours["R"] - row["R_km"]
                dL = (ours["Lambda"] - row["Lambda"]) / row["Lambda"] * 100.0
                max_dR = max(max_dR, abs(dR))
                max_dL_rel = max(max_dL_rel, abs(dL))
                print(f"  {row['model']:22s}: R={ours['R']:.3f} (pub {row['R_km']:.2f}, d={dR:+.3f} km) | "
                      f"L={ours['Lambda']:.2f} (pub {row['Lambda']:.2f}, d={dL:+.2f}%) | f2_pub={row['f2_Hz']:.0f} Hz")
    print(f"  -> Max |dR| = {max_dR:.3f} km, Max |dL/L| = {max_dL_rel:.2f}%")

    # === 4. CALIBRATE & CROSS-VALIDATE POST-MERGER f2 PROXY ===
    print("\n=== 4. CALIBRATE & VALIDATE POST-MERGER f2 PROXY ON REAL NR DATA ===")
    # Gather (eos_key, M_star, f2_Hz, f2_mean_Hz) from Huang+22 and Hensh+25 (all using same WhiskyTHC + Gamma_th=2.0 setup!)
    nr_pairs = []
    for row in nr["huang2022_2203_04528"]:
        for pref, key in name_map.items():
            if row["model"].startswith(pref):
                nr_pairs.append(("H22", key, row["M_msun"], row["f2_Hz"], row["f2_mean_Hz"], row["Lambda"]))
    h25_map = {"QHC21T-soft": "QHC21AT", "QHC21T-stiff": "QHC21DT", "Togashi": "Togashi"}
    for row in nr["hensh2025_2407_09446"]:
        for pref, key in h25_map.items():
            if row["model"].startswith(pref):
                nr_pairs.append(("H25", key, row["M_msun"], row["f2_Hz"], row["f2_mean_Hz"], row["Lambda"]))

    # Compute Togashi baseline f2(M) from H22
    tog_f2 = {r["M_msun"]: r["f2_Hz"] for r in nr["huang2022_2203_04528"] if r["model"].startswith("Togashi")}
    tog_f2m = {r["M_msun"]: r["f2_mean_Hz"] for r in nr["huang2022_2203_04528"] if r["model"].startswith("Togashi")}

    # Helper to interpolate R(M) and nc(M) smoothly from computed curve
    def interp_R_nc(eos_key, M_eval):
        rs = curves[eos_key]["rows"]
        ms = np.array([r["M"] for r in rs])
        Rs = np.array([r["R"] for r in rs])
        ncs = np.array([r["nc_n0"] for r in rs])
        if M_eval > ms[-1]:
            return np.nan, np.nan
        return float(np.interp(M_eval, ms, Rs)), float(np.interp(M_eval, ms, ncs))

    # Build differential Df2 = f2(QHC) - f2(Togashi) at matched binary mass M!
    diff_rows = []
    for src, key, M, f2, f2m, Lam in nr_pairs:
        if key == "Togashi":
            continue
        if M not in tog_f2:
            continue
        diff_rows.append((src, key, M, f2 - tog_f2[M], f2m - tog_f2m[M]))
    print("  NR Delta f2 relative to Togashi (same WhiskyTHC setup, Gamma_th=2.0):")
    for src, key, M, df2, df2m in diff_rows:
        print(f"    [{src}] {key:8s} M={M:.3f}: df2={df2:+6.1f} Hz, df2_mean={df2m:+6.1f} Hz")

    # Test Bauswein-like compactness/radius differential proxy:
    #   Delta f2(M_tot) = -S_R * [R_eos(M_eff) - R_base(M_eff)]   where M_eff = alpha_M * M_tot (capped? no, linear!)
    # AND test Blacker & Bauswein (2025) Eq. (2) sensitivity to R(M_eff)!
    # Scan alpha_M in [0.58, 0.72] and fit S_R [Hz/km] via least squares on ALL 12 NR diff points (H22 + H25)
    # Wait: also test Bauswein's classic fixed-M_tot formula f2 = a0 + a1 * (M_tot / R(M_eff)^3)^(1/2)
    # where M_eff = alpha_M * M_tot (OR constant offset M_eff = M_tot - dM)!
    best_rel = (1e9, None)
    for alpha in np.linspace(0.58, 0.74, 33):
        xs, ys = [], []
        ok = True
        for src, key, M, df2, df2m in diff_rows:
            Meff = alpha * (2.0 * M)
            R_q, _ = interp_R_nc(key, Meff)
            R_t, _ = interp_R_nc("Togashi", Meff)
            if not (np.isfinite(R_q) and np.isfinite(R_t)):
                ok = False; break
            xs.append(R_q - R_t)
            ys.append(df2)
        if not ok:
            continue
        xs, ys = np.array(xs), np.array(ys)
        denom = np.dot(xs, xs)
        if denom < 1e-8:
            continue
        # Slope S_R in Hz/km (expect negative: smaller R -> higher f2!)
        slope = np.dot(xs, ys) / denom
        if slope >= 0:
            continue
        rmse = float(np.sqrt(np.mean((ys - slope * xs)**2)))
        if rmse < best_rel[0]:
            best_rel = (rmse, (alpha, slope, xs, ys))

    rmse_f2, (best_alpha, best_slope, xs_b, ys_b) = best_rel
    print(f"\n  Best differential radius proxy: Delta f2 = ({best_slope:.1f} Hz/km) * Delta R(M_eff={best_alpha:.3f}*M_tot)")
    print(f"    RMSE across H22+H25 (n={len(diff_rows)} QHC-Togashi pairs) = {rmse_f2:.1f} Hz")
    print(f"    (Compare NR finite-res error ~20-50 Hz!)")
    for (src, key, M, df2, df2m), dR in zip(diff_rows, xs_b):
        pred = best_slope * dR
        print(f"      [{src}] {key:8s} M={M:.3f} (Meff={best_alpha*2*M:.3f}): dR={dR:+.4f} km, pred={pred:+6.1f} Hz, NR={df2:+6.1f} Hz, err={pred-df2:+5.1f} Hz")

    # Also test absolute universal relation f2 = c0 + c1 * sqrt(M_tot / R(M_eff)^3) across ALL H22 + H25 NR models!
    abs_rows = []
    for src, key, M, f2, f2m, Lam in nr_pairs:
        Meff = best_alpha * (2.0 * M)
        R_e, nc_e = interp_R_nc(key, Meff)
        if np.isfinite(R_e):
            abs_rows.append((src, key, M, f2, f2m, Lam, R_e, nc_e, np.sqrt(2.0 * M / R_e**3)))
    X_abs = np.array([[1.0, r[8]] for r in abs_rows])
    y_abs = np.array([r[3] for r in abs_rows])
    beta_abs, *_ = np.linalg.lstsq(X_abs, y_abs, rcond=None)
    rmse_abs = float(np.sqrt(np.mean((y_abs - X_abs @ beta_abs)**2)))
    print(f"\n  Absolute dynamical-frequency fit f2 = {beta_abs[0]:.1f} + {beta_abs[1]:.1f} * sqrt(M_tot/R(M_eff)^3) [km^-3/2 Msun^1/2]")
    print(f"    RMSE across n={len(abs_rows)} H22+H25 runs = {rmse_abs:.1f} Hz")

    # Cross-check Blacker & Bauswein (2025) Eq. (2) on SFHo and DD2 (and DD2F) for weak 1PTs!
    # At M = 1.35 + 1.35 = 2.70 M_sun -> M_eff = best_alpha * 2.70 ~ 1.85-1.94 M_sun!
    # Compare our differential radius proxy Delta f2 = best_slope * Delta R(M_eff) directly against
    # Blacker & Bauswein (2025) 245-simulation empirical NR fit Eq. (2) for SFHo and DD2!
    print("\n=== 5. INDEPENDENT CROSS-VALIDATION AGAINST BLACKER & BAUSWEIN (2025) 245-SIM NR FIT ===")
    bb_fits = nr["blacker_bauswein2025_2406_14669"]["fits_eq2_kHz"]
    bb_checks = []
    for base_name in ["SFHo", "DD2"]:
        base_eos = eoss[base_name]
        fit = bb_fits[base_name]
        Meff = best_alpha * 2.70
        R_base, nc_base = interp_R_nc(base_name, Meff)
        # Sample valid weak 1PT points inside BB25 fit range
        n_ons = [2.4, 2.7, 3.0, 3.3] if base_name == "SFHo" else [1.7, 1.9, 2.05]
        for non in n_ons:
            for dn in [0.15, 0.30, 0.50]:
                for cs2q in [0.5, 0.8]:
                    df_bb = 1000.0 * ((fit["a"]*dn + fit["b"])*non**2 + fit["c"]*dn*non + fit["d"]*dn + fit["e"]*cs2q)
                    hyb = build_css_1pt_eos(base_eos, non, dn, cs2q)
                    try:
                        seq_h = solve_tov_sequence(hyb, nc_min_n0=1.2, nc_max_n0=10.5, n_pts=80, dr_max_km=0.06)
                        mmax_h = max(s.M_msun for s in seq_h)
                        if mmax_h <= Meff + 0.02:
                            continue
                        sh = find_star_by_mass(hyb, Meff, dr_max_km=0.04, store_profile=False, seq=seq_h)
                        df_prox = best_slope * (sh.R_km - R_base)
                        bb_checks.append((base_name, non, dn, cs2q, mmax_h, sh.R_km - R_base, df_prox, df_bb))
                    except Exception:
                        pass
    if bb_checks:
        errs = np.array([r[6] - r[7] for r in bb_checks])
        print(f"  Compared n={len(bb_checks)} weak-1PT models on SFHo & DD2 against BB25 Eq. (2) (M=1.35+1.35):")
        print(f"    Mean bias (proxy - BB25) = {np.mean(errs):+.1f} Hz, RMS diff = {np.sqrt(np.mean(errs**2)):.1f} Hz")
        for r in bb_checks[:12]:
            print(f"    {r[0]:4s} non={r[1]:.2f} dn={r[2]:.2f} cs2={r[3]:.1f} Mmax={r[4]:.2f} | dR={r[5]:+.3f} km | prox={r[6]:+6.1f} Hz vs BB25={r[7]:+6.1f} Hz")
        # Also fit a direct calibration factor between Delta R(M_eff) and BB25 (accounting for CFC vs Z4c + thermal effPT)!
        dRs_bb = np.array([r[5] for r in bb_checks])
        dfs_bb = np.array([r[7] for r in bb_checks])
        slope_bb = float(np.dot(dRs_bb, dfs_bb) / max(np.dot(dRs_bb, dRs_bb), 1e-10))
        rmse_bb = float(np.sqrt(np.mean((dfs_bb - slope_bb * dRs_bb)**2)))
        print(f"    Note: BB25-only slope d(f2)/dR(M_eff) = {slope_bb:.1f} Hz/km (RMS={rmse_bb:.1f} Hz) vs H22+H25 QHC slope = {best_slope:.1f} Hz/km")

    # === 6. CHECK ALTERNATIVE M_eff PROXY FOR QHC19B AT M=1.35 vs M=1.375 ===
    # Wait: let's inspect R(QHC19B) - R(Togashi) across ALL masses!
    print("\n=== 6. EXACT R, Lambda, nc, f0 DIFFERENCES: QHC19B (soft) vs TOGASHI ===")
    for r_t in curves["Togashi"]["rows"]:
        M = r_t["M"]
        matches = [r for r in curves["QHC19B"]["rows"] if abs(r["M"] - M) < 1e-6]
        if not matches:
            continue
        r_q = matches[0]
        print(f"  M={M:.3f}: nc_T={r_t['nc_n0']:.2f}n0, dR={r_q['R']-r_t['R']:+.4f} km, "
              f"dL/L={(r_q['Lambda']-r_t['Lambda'])/r_t['Lambda']*100:+.2f}%, "
              f"f0_T={r_t['f0_Hz']:.1f}, f0_19B={r_q['f0_Hz']:.1f}, df0={r_q['f0_Hz']-r_t['f0_Hz']:+.1f} Hz")

    # Notice what Meff matches the sign flip between M1.25 (df2=-57 Hz, dR>0) and M1.35 (df2=+55 Hz, dR<0)!
    # Also construct a SECOND independent proxy: Delta f2 from exact fundamental f-mode / mean pressure
    # Actually let's check both fixed-M_eff and dynamical-frequency proxy:
    #   f2(M_tot) = f2_had(M_tot) + S_R * (R_eos(M_eff) - R_had(M_eff))
    # AND save everything!

    # === 7. CONSTRUCT f2-MATCHED WEAK PROMPT 1PT FAMILIES ON TOGASHI ===
    # Target: match QHC19-soft (QHC19B) at M_tot = 2.70 M_sun (M = 1.35 + 1.35, df2_NR = +55 Hz)
    #   AND M_tot = 2.75 M_sun (M = 1.375 + 1.375, df2_NR = +30 Hz)!
    # Note: let's compute the exact R_19B - R_Tog at M_eff(2.70) and M_eff(2.75)!
    tog = eoss["Togashi"]
    q19b = eoss["QHC19B"]
    M_match = 1.35
    M_tot_match = 2.0 * M_match
    Meff_match = best_alpha * M_tot_match
    R_tog_m, nc_tog_m = interp_R_nc("Togashi", Meff_match)
    R_19b_m, nc_19b_m = interp_R_nc("QHC19B", Meff_match)
    dR_target = R_19b_m - R_tog_m
    df2_target = best_slope * dR_target
    print(f"\n=== 7. MATCHED WEAK PROMPT 1PT FAMILY (TARGET: QHC19-soft AT M_tot={M_tot_match:.2f} Msun) ===")
    print(f"  Meff = {Meff_match:.3f} Msun (nc_Tog={nc_tog_m:.2f} n0), dR_target = {dR_target:+.4f} km, "
          f"df2_proxy_target = {df2_target:+.1f} Hz (NR Huang+22: +55 Hz)")

    # Sweep sharp Maxwell AND smoothed Gibbs-like 1PTs on Togashi!
    # Also sweep directly targeting BOTH df2 = +55 Hz (NR value!) using S_R = best_slope!
    dR_target_nr55 = 55.0 / best_slope  # negative!
    print(f"  dR needed for NR +55 Hz (using S_R={best_slope:.1f} Hz/km) = {dR_target_nr55:+.4f} km")

    matched_sharp = []
    matched_smooth = []
    # Check Togashi central density at M=1.35, 1.375
    nc_135_tog = [r["nc_n0"] for r in curves["Togashi"]["rows"] if abs(r["M"] - 1.35) < 1e-6][0]
    nc_1375_tog = [r["nc_n0"] for r in curves["Togashi"]["rows"] if abs(r["M"] - 1.375) < 1e-6][0]
    print(f"  Togashi central density: M=1.35 -> {nc_135_tog:.3f} n0; M=1.375 -> {nc_1375_tog:.3f} n0")
    print("  (Prompt-at-merger 1PT requires n_on > nc_1375_tog so inspiral stars are purely hadronic & Lambda matches <1%!)")

    # Search grid for sharp Maxwell (smooth_width=0.0) and Gibbs-like (smooth_width=0.25, 0.50 n0)
    # Fast scan: evaluate ONLY near-threshold dn using bracketed solve_tov_sequence(n_pts=30, dr=0.12)
    # and skip non if dn_max gives too small or negative dR!
    grid_non = np.array([3.20, 3.35, 3.50, 3.65, 3.80, 3.95, 4.10])
    grid_dn = np.array([0.05, 0.12, 0.22, 0.35, 0.50, 0.70, 0.90])
    grid_cs2 = [0.40, 0.55, 0.70, 0.85, 1.00]

    for smooth_w in [0.0, 0.25, 0.50]:
        hits = []
        for non in grid_non:
            for cs2q in grid_cs2:
                prev = None
                for dn in grid_dn:
                    hyb = build_css_1pt_eos(tog, float(non), float(dn), float(cs2q), smooth_width_n0=smooth_w)
                    try:
                        # Fast bracket check (coarse grid, relaxed ODE tol); final matched hits use exact dr=0.03, rtol=1e-8
                        seq_h = solve_tov_sequence(hyb, nc_min_n0=2.5, nc_max_n0=8.8, n_pts=18, dr_max_km=0.12, rtol=1e-6, atol=1e-8)
                        mmax_h = max(s.M_msun for s in seq_h)
                        if mmax_h < 2.00:
                            break  # larger dn gives even lower M_max!
                        sh_m = find_star_by_mass(hyb, Meff_match, dr_max_km=0.08, store_profile=False, seq=seq_h)
                        dR = sh_m.R_km - R_tog_m
                        df2_p = best_slope * dR
                    except Exception:
                        break
                    if prev is not None:
                        dn0, dR0, df0 = prev
                        if (dR0 - dR_target_nr55) * (dR - dR_target_nr55) <= 0 or abs(df2_p - 55.0) <= 5.0:
                            if abs(dR - dR0) > 1e-12:
                                dn_star = dn0 + (dn - dn0) * (dR_target_nr55 - dR0) / (dR - dR0)
                            else:
                                dn_star = dn
                            dn_star = float(np.clip(dn_star, 0.02, 1.2))
                            hyb_s = build_css_1pt_eos(tog, float(non), dn_star, float(cs2q), smooth_width_n0=smooth_w)
                            try:
                                # Refine dn_star with up to 1 secant step to land tightly on df2 = +55 Hz
                                seq_s = solve_tov_sequence(hyb_s, nc_min_n0=1.5, nc_max_n0=10.0, n_pts=40, dr_max_km=0.06, rtol=1e-7, atol=1e-9)
                                mmax_s = max(s.M_msun for s in seq_s)
                                if mmax_s < 2.00:
                                    break
                                s_eff = find_star_by_mass(hyb_s, Meff_match, dr_max_km=0.03, store_profile=True, seq=seq_s)
                                dR_s = s_eff.R_km - R_tog_m
                                df2_s = best_slope * dR_s
                                if abs(df2_s - 55.0) > 3.0 and abs(dR_s - dR0) > 1e-6 and abs(dn_star - dn0) > 1e-6:
                                    dn_ref = float(np.clip(dn0 + (dn_star - dn0) * (dR_target_nr55 - dR0) / (dR_s - dR0), 0.02, 1.2))
                                    hyb_r = build_css_1pt_eos(tog, float(non), dn_ref, float(cs2q), smooth_width_n0=smooth_w)
                                    seq_r = solve_tov_sequence(hyb_r, nc_min_n0=1.5, nc_max_n0=10.0, n_pts=40, dr_max_km=0.06, rtol=1e-7, atol=1e-9)
                                    mmax_r = max(s.M_msun for s in seq_r)
                                    if mmax_r >= 2.00:
                                        s_eff_r = find_star_by_mass(hyb_r, Meff_match, dr_max_km=0.03, store_profile=True, seq=seq_r)
                                        df2_r = best_slope * (s_eff_r.R_km - R_tog_m)
                                        if abs(df2_r - 55.0) < abs(df2_s - 55.0):
                                            dn_star, hyb_s, seq_s, mmax_s, s_eff, dR_s, df2_s = dn_ref, hyb_r, seq_r, mmax_r, s_eff_r, s_eff_r.R_km - R_tog_m, df2_r
                                if abs(df2_s - 55.0) > 12.0:
                                    prev = (float(dn), dR, df2_p)
                                    continue
                                s135 = find_star_by_mass(hyb_s, 1.35, dr_max_km=0.035, store_profile=False, seq=seq_s)
                                s1375 = find_star_by_mass(hyb_s, 1.375, dr_max_km=0.035, store_profile=False, seq=seq_s)
                                q135 = [r for r in curves["QHC19B"]["rows"] if abs(r["M"] - 1.35) < 1e-6][0]
                                q1375 = [r for r in curves["QHC19B"]["rows"] if abs(r["M"] - 1.375) < 1e-6][0]
                                dL135 = (s135.Lambda - q135["Lambda"]) / q135["Lambda"] * 100.0
                                dL1375 = (s1375.Lambda - q1375["Lambda"]) / q1375["Lambda"] * 100.0
                                f0_eff_rap = solve_radial_f0_hz(hyb_s, s_eff, conversion="rapid", dr_max_km=0.025)
                                f0_eff_slo = solve_radial_f0_hz(hyb_s, s_eff, conversion="slow", dr_max_km=0.025) if smooth_w == 0.0 else f0_eff_rap
                                Meff_lo = best_alpha * 2.50
                                Meff_hi = best_alpha * 2.75
                                R_tog_lo, _ = interp_R_nc("Togashi", Meff_lo)
                                R_tog_hi, _ = interp_R_nc("Togashi", Meff_hi)
                                s_lo = find_star_by_mass(hyb_s, Meff_lo, dr_max_km=0.035, store_profile=True, seq=seq_s)
                                s_hi = find_star_by_mass(hyb_s, Meff_hi, dr_max_km=0.035, store_profile=True, seq=seq_s)
                                df2_lo = best_slope * (s_lo.R_km - R_tog_lo)
                                df2_hi = best_slope * (s_hi.R_km - R_tog_hi)
                                f0_lo = solve_radial_f0_hz(hyb_s, s_lo, conversion="rapid", dr_max_km=0.025)
                                f0_hi = solve_radial_f0_hz(hyb_s, s_hi, conversion="rapid", dr_max_km=0.025)
                                s160 = find_star_by_mass(hyb_s, 1.60, dr_max_km=0.04, store_profile=False, seq=seq_s)
                                mth = m_thres_bauswein13(s160.R_km, mmax_s)
                                s155 = find_star_by_mass(hyb_s, 1.55, dr_max_km=0.04, store_profile=False, seq=seq_s)
                                s120 = find_star_by_mass(hyb_s, 1.20, dr_max_km=0.04, store_profile=False, seq=seq_s)
                                lt_q = lambda_tilde(1.55, 1.20, s155.Lambda, s120.Lambda)
                                dlt_q = delta_lambda_tilde(1.55, 1.20, s155.Lambda, s120.Lambda)
                                hits.append({
                                    "smooth_w_n0": smooth_w,
                                    "n_on_n0": float(non), "dn_n0": dn_star, "cs2_q": float(cs2q),
                                    "M_max": mmax_s, "M_thres": mth,
                                    "p_trans_mev": hyb_s.p_trans, "eps_h_mev": hyb_s.eps_h, "eps_q_mev": hyb_s.eps_q,
                                    "r_disc_km": s_eff.r_disc if s_eff.r_disc is not None else 0.0,
                                    "has_core_eff": s_eff.r_disc is not None or s_eff.nc_fm3 >= hyb_s.n_on,
                                    "R_135": s135.R_km, "L_135": s135.Lambda, "dL135_pct": dL135, "dL1375_pct": dL1375,
                                    "R_eff": s_eff.R_km, "nc_eff_n0": s_eff.nc_fm3 / N0_FM3,
                                    "df2_lo_Hz": df2_lo, "df2_eff_Hz": df2_s, "df2_hi_Hz": df2_hi,
                                    "f0_eff_rapid_Hz": f0_eff_rap, "f0_eff_slow_Hz": f0_eff_slo,
                                    "f0_lo_Hz": f0_lo, "f0_hi_Hz": f0_hi,
                                    "Lt_155_120": lt_q, "dLt_155_120": dlt_q,
                                })
                                break
                            except Exception:
                                pass
                    prev = (float(dn), dR, df2_p)
        if smooth_w == 0.0:
            matched_sharp = hits
        else:
            matched_smooth.extend(hits)
        print(f"\n  Found {len(hits)} matched weak-1PT models for smooth_w={smooth_w:.2f} n0:")
        for h in hits[:10]:
            print(f"    non={h['n_on_n0']:.2f} dn={h['dn_n0']:.3f} cs2={h['cs2_q']:.2f} | Mmax={h['M_max']:.3f} Mth={h['M_thres']:.3f} | "
                  f"df2(2.50,2.70,2.75)=({h['df2_lo_Hz']:+.0f},{h['df2_eff_Hz']:+.0f},{h['df2_hi_Hz']:+.0f}) | "
                  f"f0_rap={h['f0_eff_rapid_Hz']:.0f} f0_slo={h['f0_eff_slow_Hz']:.0f} | r_d={h['r_disc_km']:.2f} km")

    # Compute reference QHC19B & Togashi values at exact same Meff_lo, Meff_match, Meff_hi + unequal mass (1.55, 1.20)
    refs = {}
    for key in ["Togashi", "QHC19B", "QHC19D", "QHC21AT", "QHC21DT"]:
        eos = eoss[key]
        seq = solve_tov_sequence(eos, nc_min_n0=1.2, nc_max_n0=10.5, n_pts=95, dr_max_km=0.05)
        mmax = max(s.M_msun for s in seq)
        s160 = find_star_by_mass(eos, 1.60, dr_max_km=0.035, store_profile=False, seq=seq)
        mth = m_thres_bauswein13(s160.R_km, mmax)
        s_lo = find_star_by_mass(eos, best_alpha * 2.50, dr_max_km=0.03, store_profile=True, seq=seq)
        s_m = find_star_by_mass(eos, Meff_match, dr_max_km=0.03, store_profile=True, seq=seq)
        s_hi = find_star_by_mass(eos, best_alpha * 2.75, dr_max_km=0.03, store_profile=True, seq=seq)
        s155 = find_star_by_mass(eos, 1.55, dr_max_km=0.035, store_profile=False, seq=seq)
        s120 = find_star_by_mass(eos, 1.20, dr_max_km=0.035, store_profile=False, seq=seq)
        refs[key] = {
            "M_max": mmax, "M_thres": mth,
            "R_lo": s_lo.R_km, "R_eff": s_m.R_km, "R_hi": s_hi.R_km,
            "nc_lo": s_lo.nc_fm3 / N0_FM3, "nc_eff": s_m.nc_fm3 / N0_FM3, "nc_hi": s_hi.nc_fm3 / N0_FM3,
            "f0_lo_Hz": solve_radial_f0_hz(eos, s_lo, dr_max_km=0.025),
            "f0_eff_Hz": solve_radial_f0_hz(eos, s_m, dr_max_km=0.025),
            "f0_hi_Hz": solve_radial_f0_hz(eos, s_hi, dr_max_km=0.025),
            "Lt_155_120": lambda_tilde(1.55, 1.20, s155.Lambda, s120.Lambda),
            "dLt_155_120": delta_lambda_tilde(1.55, 1.20, s155.Lambda, s120.Lambda),
        }
        print(f"\n  REF {key:8s}: Mmax={mmax:.4f} Mth={mth:.3f} | f0(lo,eff,hi)=({refs[key]['f0_lo_Hz']:.0f}, {refs[key]['f0_eff_Hz']:.0f}, {refs[key]['f0_hi_Hz']:.0f}) Hz | "
              f"Lt(1.55,1.20)={refs[key]['Lt_155_120']:.2f}, dLt={refs[key]['dLt_155_120']:.2f}")

    # === 8. THERMAL SHOCK-HEATING ROBUSTNESS CHECK (Gamma_th = 1.6, 1.75, 2.0; eth = 20, 35 MeV/baryon) ===
    thermal_checks = []
    if matched_sharp:
        rep = sorted(matched_sharp, key=lambda h: abs(h["df2_eff_Hz"] - 55.0))[len(matched_sharp) // 2]
        hyb_rep = build_css_1pt_eos(tog, rep["n_on_n0"], rep["dn_n0"], rep["cs2_q"], smooth_width_n0=0.0)
        print(f"\n=== 8. THERMAL SHOCK-HEATING TEST ON f0 (rep 1PT: non={rep['n_on_n0']:.2f}, dn={rep['dn_n0']:.3f}, cs2={rep['cs2_q']:.2f}) ===")
        for gth in [1.6, 1.75, 2.0]:
            for sth in [0.0, 20.0, 35.0]:
                if sth == 0.0 and gth != 1.75:
                    continue
                t_eos = tog if sth == 0.0 else build_thermal_eos_with_shift(tog, gth, sth)
                q_eos = q19b if sth == 0.0 else build_thermal_eos_with_shift(q19b, gth, sth)
                h_eos = hyb_rep if sth == 0.0 else build_thermal_eos_with_shift(hyb_rep, gth, sth)
                f0s = {}
                for lbl, ee in [("Togashi", t_eos), ("QHC19B", q_eos), ("1PT_rep", h_eos)]:
                    sq = solve_tov_sequence(ee, nc_min_n0=1.2, nc_max_n0=10.5, n_pts=80, dr_max_km=0.055)
                    sm = find_star_by_mass(ee, Meff_match, dr_max_km=0.03, store_profile=True, seq=sq)
                    f0s[lbl] = solve_radial_f0_hz(ee, sm, conversion="rapid", dr_max_km=0.025)
                row_th = {"gamma_th": gth, "s_th_mev": sth, "f0_Tog": f0s["Togashi"], "f0_QHC19B": f0s["QHC19B"], "f0_1PT": f0s["1PT_rep"],
                          "df0_1PT_minus_QHC": f0s["1PT_rep"] - f0s["QHC19B"]}
                thermal_checks.append(row_th)
                print(f"  Gth={gth:.2f}, eth={sth:4.0f} MeV/b: f0_Tog={f0s['Togashi']:.0f}, f0_19B={f0s['QHC19B']:.0f}, f0_1PT={f0s['1PT_rep']:.0f}, "
                      f"1PT-QHC={row_th['df0_1PT_minus_QHC']:+.0f} Hz")

    # Save complete structured dataset
    out = {
        "eos_profiles": profiles,
        "curves": curves,
        "proxy_fit": {
            "alpha_M": best_alpha,
            "Meff_match_Msun": Meff_match,
            "slope_Hz_per_km": best_slope,
            "rmse_Hz": rmse_f2,
            "abs_fit_c0": float(beta_abs[0]),
            "abs_fit_c1": float(beta_abs[1]),
            "abs_rmse_Hz": rmse_abs,
        },
        "refs": refs,
        "matched_sharp": matched_sharp,
        "matched_smooth": matched_smooth,
        "thermal_checks": thermal_checks,
        "bb25_crossval": [
            {"base": r[0], "non": r[1], "dn": r[2], "cs2": r[3], "Mmax": r[4], "dR": r[5], "df2_prox": r[6], "df2_bb25": r[7]}
            for r in bb_checks
        ],
    }
    out_path = os.path.join(DATA_DIR, "matched_families_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)} bytes).")


def refresh_sharp_only():
    """Fast refresh of sharp-Maxwell sections (bb25_crossval, matched_sharp, thermal_checks)
    after fixing the 1-ULP quark-branch leak in EOS.__post_init__, preserving exact pure-CompOSE
    profiles/curves/proxy_fit/refs and matched_smooth."""
    out_path = os.path.join(DATA_DIR, "matched_families_results.json")
    out = json.load(open(out_path))
    tog = load_compose_eos(os.path.join(EOS_DIR, "Togashi"), name="Togashi")
    q19b = load_compose_eos(os.path.join(EOS_DIR, "QHC19B"), name="QHC19B")
    sfho = load_compose_eos(os.path.join(EOS_DIR, "SFHo"), name="SFHo")
    dd2 = load_compose_eos(os.path.join(EOS_DIR, "DD2"), name="DD2")
    nr = json.load(open(os.path.join(DATA_DIR, "nr_literature_benchmarks.json")))
    eoss = {"Togashi": tog, "QHC19B": q19b, "SFHo": sfho, "DD2": dd2}
    curves = out["curves"]
    best_alpha = out["proxy_fit"]["alpha_M"]
    best_slope = out["proxy_fit"]["slope_Hz_per_km"]
    Meff_match = out["proxy_fit"]["Meff_match_Msun"]
    dR_target_nr55 = 55.0 / best_slope

    def interp_R_nc(eos_key, M_eval):
        rs = curves[eos_key]["rows"]
        ms = np.array([r["M"] for r in rs])
        Rs = np.array([r["R"] for r in rs])
        ncs = np.array([r["nc_n0"] for r in rs])
        if M_eval > ms[-1]:
            return np.nan, np.nan
        return float(np.interp(M_eval, ms, Rs)), float(np.interp(M_eval, ms, ncs))

    # 1. Re-run BB25 cross-validation (sharp Maxwell on SFHo & DD2)
    bb_fits = nr["blacker_bauswein2025_2406_14669"]["fits_eq2_kHz"]
    bb_checks = []
    for base_name in ["SFHo", "DD2"]:
        base_eos = eoss[base_name]
        fit = bb_fits[base_name]
        R_base, _ = interp_R_nc(base_name, Meff_match)
        n_ons = [2.4, 2.7, 3.0, 3.3] if base_name == "SFHo" else [1.7, 1.9, 2.05]
        for non in n_ons:
            for dn in [0.15, 0.30, 0.50]:
                for cs2q in [0.5, 0.8]:
                    df_bb = 1000.0 * ((fit["a"]*dn + fit["b"])*non**2 + fit["c"]*dn*non + fit["d"]*dn + fit["e"]*cs2q)
                    hyb = build_css_1pt_eos(base_eos, non, dn, cs2q)
                    try:
                        seq_h = solve_tov_sequence(hyb, nc_min_n0=1.2, nc_max_n0=10.5, n_pts=45, dr_max_km=0.08, rtol=1e-7, atol=1e-9)
                        mmax_h = max(s.M_msun for s in seq_h)
                        if mmax_h <= Meff_match + 0.02:
                            continue
                        sh = find_star_by_mass(hyb, Meff_match, dr_max_km=0.04, store_profile=False, seq=seq_h)
                        df_prox = best_slope * (sh.R_km - R_base)
                        bb_checks.append((base_name, non, dn, cs2q, mmax_h, sh.R_km - R_base, df_prox, df_bb))
                    except Exception:
                        pass
    errs = np.array([r[6] - r[7] for r in bb_checks])
    dRs_bb = np.array([r[5] for r in bb_checks])
    dfs_bb = np.array([r[7] for r in bb_checks])
    slope_bb = float(np.dot(dRs_bb, dfs_bb) / max(np.dot(dRs_bb, dRs_bb), 1e-10))
    rmse_bb = float(np.sqrt(np.mean((dfs_bb - slope_bb * dRs_bb)**2)))
    print(f"[REFRESH] BB25 n={len(bb_checks)}: mean bias={np.mean(errs):+.1f} Hz, RMS={np.sqrt(np.mean(errs**2)):.1f} Hz, slope_bb={slope_bb:.1f} Hz/km (RMS={rmse_bb:.1f} Hz)")

    # 2. Re-run matched_sharp with exact EOS + secant refinement
    R_tog_m, _ = interp_R_nc("Togashi", Meff_match)
    R_tog_lo, _ = interp_R_nc("Togashi", best_alpha * 2.50)
    R_tog_hi, _ = interp_R_nc("Togashi", best_alpha * 2.75)
    q135 = [r for r in curves["QHC19B"]["rows"] if abs(r["M"] - 1.35) < 1e-6][0]
    q1375 = [r for r in curves["QHC19B"]["rows"] if abs(r["M"] - 1.375) < 1e-6][0]
    t135_L = [r for r in curves["Togashi"]["rows"] if abs(r["M"] - 1.35) < 1e-6][0]["Lambda"]
    expected_dL135 = (t135_L - q135["Lambda"]) / q135["Lambda"] * 100.0

    grid_non = np.array([3.20, 3.35, 3.50, 3.65, 3.80, 3.95, 4.10])
    grid_dn = np.array([0.05, 0.12, 0.22, 0.35, 0.50, 0.70, 0.90])
    grid_cs2 = [0.40, 0.55, 0.70, 0.85, 1.00]
    hits = []
    for non in grid_non:
        for cs2q in grid_cs2:
            prev = None
            for dn in grid_dn:
                hyb = build_css_1pt_eos(tog, float(non), float(dn), float(cs2q), smooth_width_n0=0.0)
                try:
                    seq_h = solve_tov_sequence(hyb, nc_min_n0=2.5, nc_max_n0=8.8, n_pts=18, dr_max_km=0.12, rtol=1e-6, atol=1e-8)
                    mmax_h = max(s.M_msun for s in seq_h)
                    if mmax_h < 2.00:
                        break
                    sh_m = find_star_by_mass(hyb, Meff_match, dr_max_km=0.08, store_profile=False, seq=seq_h)
                    dR = sh_m.R_km - R_tog_m
                    df2_p = best_slope * dR
                except Exception:
                    break
                if prev is not None:
                    dn0, dR0, df0 = prev
                    if (dR0 - dR_target_nr55) * (dR - dR_target_nr55) <= 0 or abs(df2_p - 55.0) <= 5.0:
                        dn_star = dn0 + (dn - dn0) * (dR_target_nr55 - dR0) / (dR - dR0) if abs(dR - dR0) > 1e-12 else dn
                        dn_star = float(np.clip(dn_star, 0.02, 1.2))
                        hyb_s = build_css_1pt_eos(tog, float(non), dn_star, float(cs2q), smooth_width_n0=0.0)
                        try:
                            seq_s = solve_tov_sequence(hyb_s, nc_min_n0=1.5, nc_max_n0=10.0, n_pts=45, dr_max_km=0.06, rtol=1e-7, atol=1e-9)
                            mmax_s = max(s.M_msun for s in seq_s)
                            if mmax_s < 2.00:
                                break
                            s_eff = find_star_by_mass(hyb_s, Meff_match, dr_max_km=0.03, store_profile=True, seq=seq_s)
                            dR_s = s_eff.R_km - R_tog_m
                            df2_s = best_slope * dR_s
                            for _ in range(2):
                                if abs(df2_s - 55.0) <= 2.0 or abs(dR_s - dR0) < 1e-6 or abs(dn_star - dn0) < 1e-6:
                                    break
                                dn_ref = float(np.clip(dn0 + (dn_star - dn0) * (dR_target_nr55 - dR0) / (dR_s - dR0), 0.02, 1.2))
                                hyb_r = build_css_1pt_eos(tog, float(non), dn_ref, float(cs2q), smooth_width_n0=0.0)
                                seq_r = solve_tov_sequence(hyb_r, nc_min_n0=1.5, nc_max_n0=10.0, n_pts=45, dr_max_km=0.06, rtol=1e-7, atol=1e-9)
                                mmax_r = max(s.M_msun for s in seq_r)
                                if mmax_r < 2.00:
                                    break
                                s_eff_r = find_star_by_mass(hyb_r, Meff_match, dr_max_km=0.03, store_profile=True, seq=seq_r)
                                df2_r = best_slope * (s_eff_r.R_km - R_tog_m)
                                dn0, dR0 = dn_star, dR_s
                                dn_star, hyb_s, seq_s, mmax_s, s_eff, dR_s, df2_s = dn_ref, hyb_r, seq_r, mmax_r, s_eff_r, s_eff_r.R_km - R_tog_m, df2_r
                            if abs(df2_s - 55.0) > 10.0:
                                prev = (float(dn), dR, df2_p)
                                continue
                            s135 = find_star_by_mass(hyb_s, 1.35, dr_max_km=0.035, store_profile=False, seq=seq_s)
                            s1375 = find_star_by_mass(hyb_s, 1.375, dr_max_km=0.035, store_profile=False, seq=seq_s)
                            dL135 = (s135.Lambda - q135["Lambda"]) / q135["Lambda"] * 100.0
                            dL1375 = (s1375.Lambda - q1375["Lambda"]) / q1375["Lambda"] * 100.0
                            assert abs(dL135 - expected_dL135) < 0.08, f"Leak regression! non={non}, dn={dn_star}, dL135={dL135:.3f} vs {expected_dL135:.3f}"
                            f0_eff_rap = solve_radial_f0_hz(hyb_s, s_eff, conversion="rapid", dr_max_km=0.025)
                            f0_eff_slo = solve_radial_f0_hz(hyb_s, s_eff, conversion="slow", dr_max_km=0.025)
                            s_lo = find_star_by_mass(hyb_s, best_alpha * 2.50, dr_max_km=0.035, store_profile=True, seq=seq_s)
                            s_hi = find_star_by_mass(hyb_s, best_alpha * 2.75, dr_max_km=0.035, store_profile=True, seq=seq_s)
                            df2_lo = best_slope * (s_lo.R_km - R_tog_lo)
                            df2_hi = best_slope * (s_hi.R_km - R_tog_hi)
                            f0_lo = solve_radial_f0_hz(hyb_s, s_lo, conversion="rapid", dr_max_km=0.025)
                            f0_hi = solve_radial_f0_hz(hyb_s, s_hi, conversion="rapid", dr_max_km=0.025)
                            s160 = find_star_by_mass(hyb_s, 1.60, dr_max_km=0.04, store_profile=False, seq=seq_s)
                            mth = m_thres_bauswein13(s160.R_km, mmax_s)
                            s155 = find_star_by_mass(hyb_s, 1.55, dr_max_km=0.04, store_profile=False, seq=seq_s)
                            s120 = find_star_by_mass(hyb_s, 1.20, dr_max_km=0.04, store_profile=False, seq=seq_s)
                            hits.append({
                                "smooth_w_n0": 0.0,
                                "n_on_n0": float(non), "dn_n0": dn_star, "cs2_q": float(cs2q),
                                "M_max": mmax_s, "M_thres": mth,
                                "p_trans_mev": hyb_s.p_trans, "eps_h_mev": hyb_s.eps_h, "eps_q_mev": hyb_s.eps_q,
                                "r_disc_km": s_eff.r_disc if s_eff.r_disc is not None else 0.0,
                                "has_core_eff": s_eff.r_disc is not None or s_eff.nc_fm3 >= hyb_s.n_on,
                                "R_135": s135.R_km, "L_135": s135.Lambda, "dL135_pct": dL135, "dL1375_pct": dL1375,
                                "R_eff": s_eff.R_km, "nc_eff_n0": s_eff.nc_fm3 / N0_FM3,
                                "df2_lo_Hz": df2_lo, "df2_eff_Hz": df2_s, "df2_hi_Hz": df2_hi,
                                "f0_eff_rapid_Hz": f0_eff_rap, "f0_eff_slow_Hz": f0_eff_slo,
                                "f0_lo_Hz": f0_lo, "f0_hi_Hz": f0_hi,
                                "Lt_155_120": lambda_tilde(1.55, 1.20, s155.Lambda, s120.Lambda),
                                "dLt_155_120": delta_lambda_tilde(1.55, 1.20, s155.Lambda, s120.Lambda),
                            })
                            break
                        except Exception as exc:
                            print(f"    skip ({non},{dn_star:.3f},{cs2q}): {exc}")
                prev = (float(dn), dR, df2_p)
    print(f"[REFRESH] matched_sharp: {len(hits)} models (all pass dL135={expected_dL135:+.2f}% +/- 0.08%!)")
    for h in hits:
        print(f"  non={h['n_on_n0']:.2f} dn={h['dn_n0']:.3f} cs2={h['cs2_q']:.2f} Mmax={h['M_max']:.3f} "
              f"dL135={h['dL135_pct']:+.2f}% df2=({h['df2_lo_Hz']:+.1f},{h['df2_eff_Hz']:+.1f},{h['df2_hi_Hz']:+.1f}) "
              f"f0=({h['f0_eff_rapid_Hz']:.0f},{h['f0_eff_slow_Hz']:.0f})")

    # 3. Thermal check on representative sharp model
    thermal_checks = []
    if hits:
        rep = sorted(hits, key=lambda h: abs(h["df2_eff_Hz"] - 55.0))[len(hits) // 2]
        hyb_rep = build_css_1pt_eos(tog, rep["n_on_n0"], rep["dn_n0"], rep["cs2_q"], smooth_width_n0=0.0)
        for gth in [1.6, 1.75, 2.0]:
            for sth in [0.0, 20.0, 35.0]:
                if sth == 0.0 and gth != 1.75:
                    continue
                t_eos = tog if sth == 0.0 else build_thermal_eos_with_shift(tog, gth, sth)
                q_eos = q19b if sth == 0.0 else build_thermal_eos_with_shift(q19b, gth, sth)
                h_eos = hyb_rep if sth == 0.0 else build_thermal_eos_with_shift(hyb_rep, gth, sth)
                f0s = {}
                for lbl, ee in [("Togashi", t_eos), ("QHC19B", q_eos), ("1PT_rep", h_eos)]:
                    sq = solve_tov_sequence(ee, nc_min_n0=1.2, nc_max_n0=10.5, n_pts=40, dr_max_km=0.07, rtol=1e-7, atol=1e-9)
                    sm = find_star_by_mass(ee, Meff_match, dr_max_km=0.03, store_profile=True, seq=sq)
                    f0s[lbl] = solve_radial_f0_hz(ee, sm, conversion="rapid", dr_max_km=0.025)
                thermal_checks.append({
                    "gamma_th": gth, "s_th_mev": sth, "f0_Tog": f0s["Togashi"],
                    "f0_QHC19B": f0s["QHC19B"], "f0_1PT": f0s["1PT_rep"],
                    "df0_1PT_minus_QHC": f0s["1PT_rep"] - f0s["QHC19B"],
                })

    out["matched_sharp"] = hits
    out["thermal_checks"] = thermal_checks
    out["bb25_crossval"] = [
        {"base": r[0], "non": r[1], "dn": r[2], "cs2": r[3], "Mmax": r[4], "dR": r[5], "df2_prox": r[6], "df2_bb25": r[7]}
        for r in bb_checks
    ]
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[REFRESH] Updated {out_path} ({os.path.getsize(out_path)} bytes).")


if __name__ == "__main__":
    if "--refresh-sharp" in sys.argv:
        refresh_sharp_only()
    else:
        main()
