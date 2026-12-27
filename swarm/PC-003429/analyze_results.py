#!/usr/bin/env python3
"""
Post-processing and quantitative summary table generator for PC-003429.

Reads:
  gb_site_graphs.json (in the same directory as this script)
  coseg_results.json
Writes:
  summary_tables.json
  coseg_summary_36pairs.csv
Prints full audit tables for verification and inclusion in solution.md.
"""
import csv
import json
import math
import os
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
EV_PER_NM2_TO_J_M2 = 0.1602176634  # 1 eV/nm^2 = 0.01 eV/A^2 = 0.1602176634 J/m^2

SOLUTES = ["B", "C", "N", "O", "P", "S"]
GB_ORDER = [
    "S3_RA110_S1_12",
    "S3_RA110_S1_11",
    "S5_RA001_S210",
    "S5_RA001_S310",
    "S9_RA110_S2_21",
    "S11_RA110_S3_32",
]


def interp_at_gammaX(curve, target_gX, cH_idx=1):
    """Linearly interpolate curve quantities at target Gamma_X (atoms/nm^2)."""
    gXs = np.array([pt["Gamma_X_mean"] for pt in curve], dtype=float)
    # Prepend exact pure-H endpoint? Caller supplies or we clamp within achieved range
    order = np.argsort(gXs)
    gXs = gXs[order]
    pts = [curve[i] for i in order]
    if target_gX < gXs[0] or target_gX > gXs[-1]:
        return None
    # Find bracketing interval
    hi = int(np.searchsorted(gXs, target_gX))
    if hi == 0:
        return pts[0]["by_muH"][cH_idx], pts[0]["Gamma_X_mean"], pts[0]["x_bulk_800K"]
    lo = hi - 1
    denom = gXs[hi] - gXs[lo]
    w = (target_gX - gXs[lo]) / denom if denom > 1e-12 else 0.0
    p_lo = pts[lo]["by_muH"][cH_idx]
    p_hi = pts[hi]["by_muH"][cH_idx]
    out = {}
    for k in p_lo:
        if isinstance(p_lo[k], (int, float)):
            out[k] = (1.0 - w) * float(p_lo[k]) + w * float(p_hi[k])
    x_bulk = math.exp((1.0 - w) * math.log(max(pts[lo]["x_bulk_800K"], 1e-30)) +
                      w * math.log(max(pts[hi]["x_bulk_800K"], 1e-30)))
    return out, target_gX, x_bulk


def find_critical_gammaX(curve, pureH_pt, W0, cH_idx=1, key="Wplane_mean_Jm2"):
    """
    Find smallest Gamma_X (atoms/nm^2) where W_sep(Gamma_X, Gamma_H) >= W0.
    Prepends Gamma_X = 0 -> pureH_pt.
    If pure-H RGS already satisfies W_pureH >= W0 (as on Sigma5(310) under rigid separation),
    returns ("N/A_RGS", None, round(w_max, 3)) rather than a spurious 0.00 threshold for embrittlers.
    """
    gXs = [0.0] + [pt["Gamma_X_mean"] for pt in curve]
    Ws = [pureH_pt[key]] + [pt["by_muH"][cH_idx][key] for pt in curve]
    xbs = [1e-30] + [pt["x_bulk_800K"] for pt in curve]
    order = np.argsort(gXs)
    gXs = [gXs[i] for i in order]
    Ws = [Ws[i] for i in order]
    xbs = [xbs[i] for i in order]
    w_max = max(Ws)
    if Ws[0] >= W0 - 1e-6:
        return "N/A_RGS", None, round(w_max, 3)
    for i in range(1, len(gXs)):
        if Ws[i] >= W0:
            dw = Ws[i] - Ws[i - 1]
            frac = (W0 - Ws[i - 1]) / dw if abs(dw) > 1e-12 else 1.0
            gstar = gXs[i - 1] + frac * (gXs[i] - gXs[i - 1])
            xb_star = math.exp((1.0 - frac) * math.log(max(xbs[i - 1], 1e-30)) +
                               frac * math.log(max(xbs[i], 1e-30))) if i > 1 else xbs[i]
            return round(gstar, 3), xb_star, round(w_max, 3)
    return None, None, round(w_max, 3)


def find_critical_gammaX_flat(pts, pureH_w, W0):
    """Find smallest Gamma_X where Wplane_10appm >= W0 for threshold_omega_curves."""
    gXs = [0.0] + [pt["Gamma_X_mean"] for pt in pts]
    Ws = [pureH_w] + [pt["Wplane_10appm"] for pt in pts]
    order = np.argsort(gXs)
    gXs = [gXs[i] for i in order]
    Ws = [Ws[i] for i in order]
    w_max = max(Ws)
    if Ws[0] >= W0 - 1e-6:
        return "N/A_RGS", round(w_max, 4)
    for i in range(1, len(gXs)):
        if Ws[i] >= W0:
            dw = Ws[i] - Ws[i - 1]
            frac = (W0 - Ws[i - 1]) / dw if abs(dw) > 1e-12 else 1.0
            gstar = gXs[i - 1] + frac * (gXs[i] - gXs[i - 1])
            return round(gstar, 3), round(w_max, 4)
    return None, round(w_max, 4)


def main():
    with open(os.path.join(SCRIPT_DIR, "gb_site_graphs.json")) as f:
        db = json.load(f)
    with open(os.path.join(SCRIPT_DIR, "coseg_results.json")) as f:
        res = json.load(f)

    prod = res["production"]
    pureH = prod["pure_H_baselines"]
    qcurves = prod["quenched_curves"]
    omega_nom = prod["omega_XH_nominal"]

    print("=" * 95)
    print("TABLE 1: PURE-H TRAPPING AND EMBRITTLEMENT BASELINES (T_H = 300 K, L=%d)" % prod["L_prod"])
    print("=" * 95)
    t1_rows = []
    for gb in GB_ORDER:
        ginfo = db["grain_boundaries"][gb]
        W0 = ginfo["Wsep0_min_Jm2"]
        pts = pureH[gb]["points"]
        # cH_grid = [0.01, 0.1, 1.0, 10.0, 50.0, 100.0]
        p1, p10, p50 = pts[2], pts[3], pts[4]
        row = {
            "GB": gb, "display": ginfo["display_name"], "gamma_GB": ginfo["gamma_GB_Jm2"],
            "W0_Jm2": W0, "W0_off_Jm2": ginfo["Wsep0_off_Jm2"],
            "Eseg_H_min": min(s["Eseg_eV"] for s in ginfo["sites"]["H"] if s["site_type"] == "int"),
            "GH_1appm": round(p1["Gamma_H_mean"], 3), "GH_10appm": round(p10["Gamma_H_mean"], 3),
            "GH_50appm": round(p50["Gamma_H_mean"], 3),
            "E_H_occ_10": round(p10["E_H_occ_mean_eV"], 3),
            "Wadd_10": round(p10["Wadd_mean_Jm2"], 3), "Wpl_10": round(p10["Wplane_mean_Jm2"], 3),
            "dWpl_pct_10": round(100.0 * (p10["Wplane_mean_Jm2"] - W0) / W0, 2),
            "Wpl_50": round(p50["Wplane_mean_Jm2"], 3),
            "dWpl_pct_50": round(100.0 * (p50["Wplane_mean_Jm2"] - W0) / W0, 2),
        }
        t1_rows.append(row)
        print(f"{row['display']:18s} | gGB={row['gamma_GB']:.2f} W0={W0:.2f}/{row['W0_off_Jm2']:.2f} EHmin={row['Eseg_H_min']:.2f} | "
              f"GH(1/10/50)={row['GH_1appm']:4.2f}/{row['GH_10appm']:4.2f}/{row['GH_50appm']:4.2f} nm-2 | "
              f"10appm: Wadd={row['Wadd_10']:.2f} Wpl={row['Wpl_10']:.2f} ({row['dWpl_pct_10']:+5.1f}%) | "
              f"50appm: Wpl={row['Wpl_50']:.2f} ({row['dWpl_pct_50']:+5.1f}%)")

    print("\n" + "=" * 115)
    print("TABLE 2 & 3: 36 (GB, X) CO-SEGREGATION AT c_H = 10 appm (300 K), EVALUATED AT TARGET Gamma_X = 3.0 nm^-2 (OR MAX)")
    print("=" * 115)
    csv_rows = []
    t3_summary = []
    for gb in GB_ORDER:
        ginfo = db["grain_boundaries"][gb]
        W0 = ginfo["Wsep0_min_Jm2"]
        p10_0 = pureH[gb]["points"][3]  # 10 appm
        gH0 = p10_0["Gamma_H_mean"]
        wadd0 = p10_0["Wadd_mean_Jm2"]
        wpl0 = p10_0["Wplane_mean_Jm2"]
        ansbo0 = p10_0["dANSBO_mean"]

        for el in SOLUTES:
            c_st = qcurves[gb][el]["steric"]
            c_nm = qcurves[gb][el]["nominal"]
            gX_max = max(pt["Gamma_X_mean"] for pt in c_nm)

            # Evaluate at Gamma_X = 3.0 nm^-2 (matching Hachet 2025 ~3.3 nm^-2), or max achievable if < 3.0
            eval_gX = min(3.0, gX_max - 1e-4) if gX_max > 0.2 else gX_max
            # Prepend Gamma_X=0 point for clean interpolation
            zero_pt = {"Gamma_X_mean": 0.0, "x_bulk_800K": 1e-30, "by_muH": [pureH[gb]["points"][2], pureH[gb]["points"][3], pureH[gb]["points"][4]]}
            st_interp = interp_at_gammaX([zero_pt] + c_st, eval_gX, cH_idx=1)
            nm_interp = interp_at_gammaX([zero_pt] + c_nm, eval_gX, cH_idx=1)
            p_st = st_interp[0]
            p_nm = nm_interp[0]

            # Initial blocking stoichiometry eta_block = -(GH(gX) - gH0) / gX at eval_gX
            eta_blk_st = -(p_st["Gamma_H_mean"] - gH0) / eval_gX if eval_gX > 0.05 else 0.0
            eta_blk_nm = -(p_nm["Gamma_H_mean"] - gH0) / eval_gX if eval_gX > 0.05 else 0.0
            R_H_st = p_st["Gamma_H_mean"] / gH0 if gH0 > 1e-6 else 0.0
            R_H_nm = p_nm["Gamma_H_mean"] / gH0 if gH0 > 1e-6 else 0.0

            # Three-channel additive W_sep decomposition at eval_gX:
            #   dW_net = W_add(nom) - W_add(pureH)
            #          = dW_direct_X + dW_excl_steric + dW_chem_pair
            dW_direct = p_nm["dW_direct_X_Jm2"]
            dW_net_st = p_st["Wadd_mean_Jm2"] - wadd0
            dW_net_nm = p_nm["Wadd_mean_Jm2"] - wadd0
            dW_excl = dW_net_st - p_st["dW_direct_X_Jm2"]
            dW_chem = dW_net_nm - dW_net_st
            dW_nonadd_bound = abs(omega_nom[el]) * p_nm["rho_pairs_XH_nm2"] * EV_PER_NM2_TO_J_M2

            # Plane-resolved net shift & cleavage shunting
            dW_pl_net = p_nm["Wplane_mean_Jm2"] - wpl0
            dz_shunt = p_nm["zcleave_abs_A"] - p10_0["zcleave_abs_A"]
            dANSBO_net = p_nm["dANSBO_mean"] - ansbo0

            # Critical coverage Gamma_X* to restore W_sep >= W0 (both plane-resolved and additive)
            gstar_pl, xb_pl, wpl_max = find_critical_gammaX(c_nm, p10_0, W0, cH_idx=1, key="Wplane_mean_Jm2")
            gstar_add, xb_add, wadd_max = find_critical_gammaX(c_nm, p10_0, W0, cH_idx=1, key="Wadd_mean_Jm2")
            gstar_pl_st, _, wpl_max_st = find_critical_gammaX(c_st, p10_0, W0, cH_idx=1, key="Wplane_mean_Jm2")
            if isinstance(gstar_pl, (int, float)) and isinstance(gstar_pl_st, (int, float)) and gstar_pl > 0:
                gstar_ratio = round(gstar_pl_st / gstar_pl, 3)
            else:
                gstar_ratio = None

            # Also check Omega_XH sensitivity band for this (GB, X) from sensitivity["omega_sweep"]
            om_pts = [x for x in prod["sensitivity"]["omega_sweep"] if x["GB"] == gb and x["X"] == el]
            rh_om_min = min(x["R_H"] for x in om_pts if x["R_H"] is not None) if om_pts else None
            rh_om_max = max(x["R_H"] for x in om_pts if x["R_H"] is not None) if om_pts else None
            dw_om_min = min(x["dWpl_vs_pureH"] for x in om_pts) if om_pts else None
            dw_om_max = max(x["dWpl_vs_pureH"] for x in om_pts) if om_pts else None

            rec = {
                "GB": gb, "display": ginfo["display_name"], "X": el,
                "corr_start_H": ginfo["start_site_corr_with_H"][el]["pearson"],
                "Gamma_X_max": round(gX_max, 2),
                "Gamma_X_eval": round(eval_gX, 2),
                "Gamma_H0": round(gH0, 3),
                "Gamma_H_steric": round(p_st["Gamma_H_mean"], 3),
                "Gamma_H_nom": round(p_nm["Gamma_H_mean"], 3),
                "R_H_steric": round(R_H_st, 3),
                "R_H_nom": round(R_H_nm, 3),
                "eta_block_steric": round(eta_blk_st, 3),
                "eta_block_nom": round(eta_blk_nm, 3),
                "dE_H_occ_eV": round(p_nm["E_H_occ_mean_eV"] - p10_0["E_H_occ_mean_eV"], 3),
                "W0_Jm2": W0,
                "Wadd_nom": round(p_nm["Wadd_mean_Jm2"], 3),
                "Wpl_nom": round(p_nm["Wplane_mean_Jm2"], 3),
                "dWadd_net": round(dW_net_nm, 3),
                "dW_direct_X": round(dW_direct, 3),
                "dW_excl_steric": round(dW_excl, 3),
                "dW_chem_pair": round(dW_chem, 3),
                "dW_nonadd_bound": round(dW_nonadd_bound, 3),
                "dWpl_net": round(dW_pl_net, 3),
                "dz_shunt_A": round(dz_shunt, 3),
                "dANSBO_net": round(dANSBO_net, 5),
                "Gamma_X_star_pl": gstar_pl,
                "Gamma_X_star_pl_steric": gstar_pl_st,
                "Gamma_X_star_ratio_st_to_nm": gstar_ratio,
                "Gamma_X_star_add": gstar_add,
                "Wpl_max_Jm2": wpl_max,
                "Wpl_max_steric_Jm2": wpl_max_st,
                "Wadd_max_Jm2": wadd_max,
                "R_H_omega_band": [rh_om_min, rh_om_max],
                "dWpl_omega_band": [dw_om_min, dw_om_max],
            }
            csv_rows.append(rec)
            t3_summary.append(rec)

    # Print formatted summary grouped by solute
    for el in SOLUTES:
        print(f"\n--- Solute {el} (assumed Omega_XH^nom = {omega_nom[el]:+.2f} eV) ---")
        print(f"{'GB':18s} {'r_XH':>5s} {'gX':>4s} {'R_H(st/nm)':>11s} {'eta_b':>5s} {'dW_dir':>7s} {'dW_exc':>7s} {'dW_chm':>7s} {'+/-nb':>6s} {'dWpl':>7s} {'Wpl':>5s} {'gX*(nm/st)':>15s} {'dz_sh':>6s}")
        for r in t3_summary:
            if r["X"] != el:
                continue
            def _fmt_gs(val):
                if val == "N/A_RGS":
                    return "N/A_RGS"
                elif val is not None:
                    return f"{val:6.2f}"
                return "  NONE"
            gs_pair = f"{_fmt_gs(r['Gamma_X_star_pl'])}/{_fmt_gs(r['Gamma_X_star_pl_steric'])}"
            print(f"{r['display']:18s} {r['corr_start_H']:+5.2f} {r['Gamma_X_eval']:4.1f} "
                  f"{r['R_H_steric']:5.2f}/{r['R_H_nom']:5.2f} {r['eta_block_nom']:5.2f} "
                  f"{r['dW_direct_X']:+7.3f} {r['dW_excl_steric']:+7.3f} {r['dW_chem_pair']:+7.3f} {r['dW_nonadd_bound']:6.3f} "
                  f"{r['dWpl_net']:+7.3f} {r['Wpl_nom']:5.2f} {gs_pair:>15s} {r['dz_shunt_A']:+6.2f}")

    # Print Table 3b: Critical threshold sensitivity Gamma_X*(Omega_XH) for B and C
    thresh_om_summary = []
    th_om_data = prod["sensitivity"].get("threshold_omega_curves", {})
    if th_om_data:
        print("\n" + "=" * 115)
        print("TABLE 3b: CRITICAL RESTORATION THRESHOLD Gamma_X*(Omega_XH) & Wpl_max FOR B AND C (5 RGS-EMBRITTLED GBs, 10 appm H)")
        print("=" * 115)
        om_keys = ["0.00", "0.02", "0.04", "0.06", "0.08", "0.12"]
        for el in ["B", "C"]:
            print(f"\n--- {el}: Gamma_{el}* (nm^-2) [Wpl_max - W0 in J/m^2 if NONE] ---")
            header = f"{'GB':18s} {'W0':>6s} | " + " | ".join(f"Om={k:>4s}" for k in om_keys)
            print(header)
            for gb in GB_ORDER:
                if gb == "S5_RA001_S310" or gb not in th_om_data:
                    continue
                ginfo = db["grain_boundaries"][gb]
                W0 = ginfo["Wsep0_min_Jm2"]
                w_pureH = pureH[gb]["points"][3]["Wplane_mean_Jm2"]
                row_om = {"GB": gb, "display": ginfo["display_name"], "X": el, "W0_Jm2": W0, "by_omega": {}}
                cells = []
                for k in om_keys:
                    gs, wmx = find_critical_gammaX_flat(th_om_data[gb][el][k], w_pureH, W0)
                    row_om["by_omega"][k] = {"Gamma_X_star_pl": gs, "Wpl_max_Jm2": wmx, "gap_to_W0_Jm2": round(wmx - W0, 4)}
                    if gs is not None:
                        cells.append(f"{gs:7.2f}")
                    else:
                        cells.append(f"NO({wmx-W0:+.2f})")
                thresh_om_summary.append(row_om)
                print(f"{ginfo['display_name']:18s} {W0:6.3f} | " + " | ".join(f"{c:>7s}" for c in cells))

    # Print like-for-like Hachet 2025 comparison
    print("\n" + "=" * 120)
    print("TABLE 4: LIKE-FOR-LIKE HACHET ET AL. (2025, Nat. Commun. 16:11032) COMPARISON (B=3.3; C=9.0 [untempered LC+B] & 14.0 [LC+B+LTT])")
    print("=" * 120)
    hach_rows = prod["sensitivity"]["hachet_2025_benchmark"]
    for b in hach_rows:
        gdisp = db["grain_boundaries"][b["GB"]]["display_name"]
        r50_st = b.get("R_H_50appm_steric")
        wpl_st = b.get("Wplane_10appm_steric")
        r50_str = f"{r50_st:.3f}/{b['R_H_50appm_nominal']:.3f}" if r50_st is not None else f"{b['R_H_50appm_nominal']:.3f}"
        wpl_str = f"{wpl_st:.2f}/{b['Wplane_10appm_nominal']:.2f}" if wpl_st is not None else f"{b['Wplane_10appm_nominal']:.2f}"
        print(f"{gdisp:18s} {b['X']} (T={b['T_seg_K']:3.0f}K) targ={b['target_Gamma_X']:4.1f} ach={b['Gamma_X_achieved']:5.2f} | "
              f"R_H10(st/nm)={b['R_H_10appm_steric']:.3f}/{b['R_H_10appm_nominal']:.3f} R_H50(st/nm)={r50_str} | "
              f"W0={b['W0_pure_GB']:.2f} W_H={b['W_pureH_10appm_plane']:.2f} -> Wpl(st/nm)={wpl_str}")
    # Print 6-GB means per (X, T_seg_K, target_Gamma_X)
    hach_means = []
    seen_conds = []
    for b in hach_rows:
        key = (b["X"], b["T_seg_K"], b["target_Gamma_X"])
        if key not in seen_conds:
            seen_conds.append(key)
    for key in seen_conds:
        sub = [b for b in hach_rows if (b["X"], b["T_seg_K"], b["target_Gamma_X"]) == key]
        sub5 = [b for b in sub if b["GB"] != "S5_RA001_S310"]
        m_ach = float(np.mean([b["Gamma_X_achieved"] for b in sub]))
        m_rh10_st = float(np.mean([b["R_H_10appm_steric"] for b in sub]))
        m_rh10_nm = float(np.mean([b["R_H_10appm_nominal"] for b in sub]))
        m_rh50_st = float(np.mean([b["R_H_50appm_steric"] for b in sub])) if all("R_H_50appm_steric" in b for b in sub) else None
        m_rh50_nm = float(np.mean([b["R_H_50appm_nominal"] for b in sub]))
        wrat_st = [100.0 * b["Wplane_10appm_steric"] / b["W0_pure_GB"] for b in sub5] if all("Wplane_10appm_steric" in b for b in sub5) else None
        wrat_nm = [100.0 * b["Wplane_10appm_nominal"] / b["W0_pure_GB"] for b in sub5]
        hm = {
            "X": key[0], "T_seg_K": key[1], "target_Gamma_X": key[2],
            "mean_Gamma_X_achieved": round(m_ach, 3),
            "mean_R_H_10appm_steric": round(m_rh10_st, 4),
            "mean_R_H_10appm_nominal": round(m_rh10_nm, 4),
            "mean_R_H_50appm_steric": round(m_rh50_st, 4) if m_rh50_st is not None else None,
            "mean_R_H_50appm_nominal": round(m_rh50_nm, 4),
            "range_Wpl_over_W0_5GB_steric_pct": [round(min(wrat_st), 1), round(max(wrat_st), 1)] if wrat_st else None,
            "range_Wpl_over_W0_5GB_nominal_pct": [round(min(wrat_nm), 1), round(max(wrat_nm), 1)],
        }
        hach_means.append(hm)
        print(f"  6-GB MEAN {key[0]} (T={key[1]:3.0f}K, targ={key[2]:4.1f}, ach={m_ach:5.2f}): "
              f"R_H10(st/nm)={m_rh10_st:.3f}/{m_rh10_nm:.3f} | R_H50(st/nm)={m_rh50_st:.3f}/{m_rh50_nm:.3f} | "
              f"5-GB Wpl/W0(st/nm)={hm['range_Wpl_over_W0_5GB_steric_pct']} / {hm['range_Wpl_over_W0_5GB_nominal_pct']}")

    # Print radius/cutoff sensitivity summary
    print("\n" + "=" * 105)
    print("TABLE 5: GEOMETRY & CUTOFF SENSITIVITY (Sigma5(210) & Sigma9(2-21))")
    print("=" * 105)
    for r in prod["sensitivity"]["radius_sweep"]:
        print(f"{r['GB']:16s} {r['X']} {r['variant']:16s} | GH0={r['Gamma_H0']:5.2f} GX={r['Gamma_X']:5.2f} GH={r['Gamma_H']:5.2f} R_H={r['R_H']:.3f} dWadd={r['dWadd_vs_pureH']:+.3f} Wpl={r['Wplane']:.3f}")

    # Print Annealed vs Quenched + BPQ comparison with exact convergence & error counts
    print("\n" + "=" * 105)
    print("TABLE 6: SIMULTANEOUS EQUILIBRIUM (400 K) GCMC VS ANALYTICAL BPQ CAVITY THEORY")
    print("=" * 105)
    bpq_400_stats = {"total": 0, "converged": 0, "within_5pct_GX": 0, "within_5pct_both": 0, "within_5pct_or_005abs_both": 0, "rows": []}
    for r in prod["sensitivity"]["annealed_vs_quenched"]:
        if r["T_eq_K"] == 400.0:
            bpq_400_stats["total"] += 1
            if r["bpq_conv"]:
                bpq_400_stats["converged"] += 1
            gx_rel = abs(r["Gamma_X_bpq"] - r["Gamma_X_ann"]) / max(r["Gamma_X_ann"], 1e-6)
            gh_abs = abs(r["Gamma_H_bpq"] - r["Gamma_H_ann"])
            gh_rel = gh_abs / max(r["Gamma_H_ann"], 1e-6) if r["Gamma_H_ann"] > 1e-6 else (0.0 if gh_abs < 1e-6 else float("inf"))
            if r["bpq_conv"] and gx_rel < 0.05:
                bpq_400_stats["within_5pct_GX"] += 1
            if r["bpq_conv"] and gx_rel < 0.05 and gh_rel < 0.05:
                bpq_400_stats["within_5pct_both"] += 1
            if r["bpq_conv"] and gx_rel < 0.05 and (gh_rel < 0.05 or gh_abs < 0.05):
                bpq_400_stats["within_5pct_or_005abs_both"] += 1
            bpq_400_stats["rows"].append({
                "GB": r["GB"], "X": r["X"], "bpq_conv": r["bpq_conv"],
                "GX_ann": r["Gamma_X_ann"], "GX_bpq": r["Gamma_X_bpq"], "GX_rel_pct": round(100.0 * gx_rel, 2),
                "GH_ann": r["Gamma_H_ann"], "GH_bpq": r["Gamma_H_bpq"],
                "GH_rel_pct": round(100.0 * gh_rel, 2) if math.isfinite(gh_rel) else None,
                "GH_abs_err": round(gh_abs, 4),
            })
            print(f"{r['GB']:16s} {r['X']} conv={str(r['bpq_conv']):5s} | GX={r['Gamma_X_ann']:5.2f}/{r['Gamma_X_bpq']:5.2f} ({gx_rel*100:5.1f}%) | "
                  f"GH={r['Gamma_H_ann']:5.2f}/{r['Gamma_H_bpq']:5.2f} (abs={gh_abs:.3f}, R_H={r['R_H_ann']}) | Wpl={r['Wplane_ann']:.3f}")
    print(f"BPQ 400K summary: converged={bpq_400_stats['converged']}/{bpq_400_stats['total']}, "
          f"conv & <5% GX={bpq_400_stats['within_5pct_GX']}/{bpq_400_stats['total']}, "
          f"conv & <5% BOTH={bpq_400_stats['within_5pct_both']}/{bpq_400_stats['total']}, "
          f"conv & (<5% GX and [<5% or <0.05 nm^-2] GH)={bpq_400_stats['within_5pct_or_005abs_both']}/{bpq_400_stats['total']}")

    # Save CSV and JSON summaries
    csv_path = os.path.join(SCRIPT_DIR, "coseg_summary_36pairs.csv")
    json_path = os.path.join(SCRIPT_DIR, "summary_tables.json")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        w.writerows(csv_rows)
    with open(json_path, "w") as f:
        json.dump({
            "exact_enum": res["exact_enum"],
            "convergence": res["convergence"],
            "table1_pureH": t1_rows,
            "table2_3_36pairs": t3_summary,
            "threshold_omega_sweep": thresh_om_summary,
            "hachet_2025_benchmark": hach_rows,
            "hachet_2025_means": hach_means,
            "bpq_400K_audit": bpq_400_stats,
        }, f, indent=2)
    print(f"\nSaved {csv_path} and {json_path}")


if __name__ == "__main__":
    main()
