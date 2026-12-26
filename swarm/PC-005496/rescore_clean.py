"""Post-processing cleanup and apples-to-apples scorecard for PC-005496.

Fixes:
1. Filters the two PDF legend dots in Fig. 4F (Q=66.19) and Fig. 6A (De_z=1.2407).
2. Uses exact PDF-spine-calibrated symmetric error bars from 2607.10973.pdf p. 7:
   - Fig. 4F (F1_sCE): +-1.258 kPa (Q=10..90) and +-4.813 kPa (Q=100, instability).
   - Fig. 4A (F1_sC Q=10): +-1.248 kPa.
3. Computes BOTH:
   - All-points 10-dataset table (with dataset-mean and pooled chi2_red),
   - Strictly converged-only (rhs_rel < 5e-3, no extrapolation) scorecard across all models,
   - Prony-3 F2_ax excluding ONLY Wi_z=54 (Wi_z <= 43.4) vs excluding entire F2_ax dataset,
   - F1_sC including Q=10 and F1_aC strictly inside simulation range (Wi_z >= 7.5).
"""
import json
import os
import numpy as np

from run_unified_criterion import load_csv_err, avg_replicates_err, score_curve
from lubrication_solver import make_geometry, solve_channel

DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(DIR, "data")
RHS_TOL = 5e-3


def summarize_table(ds_dict):
    n_ds = len(ds_dict)
    n_pts = sum(v["n"] for v in ds_dict.values())
    mean_rmse = float(np.mean([v["rmse"] for v in ds_dict.values()]))
    mean_chi2 = float(np.mean([v["chi2_red"] for v in ds_dict.values()]))
    pooled_chi2 = float(sum(v["chi2_red"] * v["n"] for v in ds_dict.values()) / max(n_pts, 1))
    return {
        "datasets": ds_dict, "n_datasets": n_ds, "n_pts": n_pts,
        "mean_rmse": mean_rmse, "mean_chi2_red": mean_chi2, "pooled_chi2_red": pooled_chi2,
    }


def main():
    rf = json.load(open(os.path.join(DATA, "rheology_fits.json")))
    sm = json.load(open(os.path.join(DATA, "smooth_results.json")))
    ab = json.load(open(os.path.join(DATA, "abrupt_results.json")))
    un = json.load(open(os.path.join(DATA, "unified_results.json")))
    f1 = rf["fluid1"]["params"]
    W = 0.010

    cp1 = (f1["eta0"], f1["eta_inf"], f1["lam_ca"], f1["n"])
    g_sC = make_geometry("smooth_C", H_en=4e-3, h=1e-3, H_ex=1e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)
    r_ref100 = solve_channel(g_sC, 100e-6 / 60.0, W, [], "carreau", carreau_params=cp1, Nx=480, Ny=61, duct_3d_baseline=False)
    print(f"Exact 2D Carreau Q=100 dP_ref [Pa]: {r_ref100['dP']:.2f}")

    # Load all 10 clean experimental curves (legend dots removed + exact p. 7 bars!)
    f1C_x, f1C_y, f1C_e = load_csv_err("f1_smoothC_norm_flush.csv")
    f1E_x, f1E_y, f1E_e = avg_replicates_err(*load_csv_err("f1_smoothE_norm_flush.csv"), x_tol=0.02)
    mE = f1E_x > 0.20
    f1E_x, f1E_y, f1E_e = f1E_x[mE], f1E_y[mE], f1E_e[mE]

    f1CE_qx, f1CE_dy, _ = load_csv_err("f1_smoothCE_dP_flush.csv")
    mCE = np.abs(f1CE_qx - np.round(f1CE_qx / 10.0) * 10.0) < 0.5  # excludes legend dot at Q=66.19
    f1CE_qx, f1CE_dy = f1CE_qx[mCE], f1CE_dy[mCE]
    # Direct p. 7 spine-calibrated Fig. 4F orange bars: +-1.258 kPa (Q=10..90), +-4.813 kPa (Q=100)
    f1CE_de = np.where(f1CE_qx > 95.0, 4.813, 1.258)
    f1CE_cx, f1CE_cy, _ = load_csv_err("f1_smoothCE_carreau.csv")
    f1CE_ci = np.interp(f1CE_qx, f1CE_cx, f1CE_cy)
    f1CE_x = f1CE_qx * 1e-6 / 60.0 * f1["lam_z"] / (1e-3 * W * 25.6e-3)
    f1CE_y = f1CE_dy / f1CE_ci
    f1CE_e = np.maximum(f1CE_de / f1CE_ci, 0.015)

    f2C_x, f2C_y, f2C_e = load_csv_err("f2_smoothC_norm_flush.csv")
    m2c = f2C_x > 0.12
    f2C_x, f2C_y, f2C_e = f2C_x[m2c], f2C_y[m2c], f2C_e[m2c]

    f5_x, f5_y, f5_e = avg_replicates_err(*load_csv_err("f1_abruptC_norm_flush.csv"), x_tol=1.0)
    f6A_xr, f6A_yr, f6A_er = load_csv_err("f1_abruptCE_25p6_flush.csv")
    m6L = f6A_er > 0  # excludes legend dot at (1.2407, 1.0786)
    f6A_x, f6A_y, f6A_e = avg_replicates_err(f6A_xr[m6L], f6A_yr[m6L], f6A_er[m6L], x_tol=0.05)
    m6A = f6A_x <= 1.25
    f6A_x, f6A_y, f6A_e = f6A_x[m6A], f6A_y[m6A], f6A_e[m6A]

    f6G_x, f6G_y, f6G_e = avg_replicates_err(*load_csv_err("f1_axisymCE_norm_rec.csv"), x_tol=1.0)
    m6G = f6G_x <= 38.0
    f6G_x, f6G_y, f6G_e = f6G_x[m6G], f6G_y[m6G], f6G_e[m6G]

    f17C_x, f17C_y, f17C_e = load_csv_err("f2_abruptC_norm_flush.csv")
    f17D_x, f17D_y, f17D_e = load_csv_err("f2_abruptCE_norm_flush.csv")
    f17E_x, f17E_y, f17E_e = load_csv_err("f2_axisymCE_norm_rec.csv")
    m17E = f17E_x <= 58.0
    f17E_x, f17E_y, f17E_e = f17E_x[m17E], f17E_y[m17E], f17E_e[m17E]

    extra = un["extra_abrupt"]
    def get_ab(dk, nm):
        if nm in extra[dk]:
            d = extra[dk][nm]
            return np.array(d["x"]), np.array(d["dP_norm"]), np.array(d["rhs_rel"])
        am = {
            "f1_abruptC": ("f1_abruptC", "Wi_z"),
            "f1_abruptCE": ("f1_abruptCE_25p6", "De_z"),
            "f1_axisymCE": ("f1_axisymCE", "Wi_z"),
            "f2_abruptC": ("f2_abruptC", "Wi_z"),
            "f2_axisymCE": ("f2_axisymCE", "Wi_z"),
        }
        if dk in am and nm in ab[am[dk][0]]:
            d = ab[am[dk][0]][nm]
            return np.array(d[am[dk][1]]), np.array(d["dP_norm"]), np.array(d["rhs_rel"])
        return None, None, None

    model_map = {
        "mFENECR_lam_z":    ("R1_mFENECR_lam_z", "R1_mFENECR_lam_z", "mFENECR_lam_z"),
        "mFENECR_lam_bar1": ("R4_mFENECR_lam_bar1_zimm", "R4_mFENECR_lam_bar1_zimm", "mFENECR_lam_bar1"),
        "mFENECR_lam_N1":   ("R3_mFENECR_lam_N1", "R3_mFENECR_lam_N1", "mFENECR_lam_N1"),
        "Prony3_mFENECR":   ("M3_Prony_mFENECR", "M3_Prony_mFENECR", "Prony3_mFENECR"),
        "Zimm4_mFENECR":    ("M4_Zimm_mFENECR", "M4_Zimm_mFENECR", "Zimm4_mFENECR"),
        "Zimm8_mFENECR":    ("M8_Zimm_mFENECR", None, "Zimm8_mFENECR"),
        "Hu2m_mFENECR":     ("M2_Hu_mFENECR", None, "Hu2m_mFENECR"),
        "FENEP_lam_z":      ("R1_FENEP_lam_z", "R1_FENEP_lam_z", "FENEP_lam_z"),
    }
    ds_order = ["F1_sC", "F1_sE", "F1_sCE", "F1_aC", "F1_aCE", "F1_ax", "F2_sC", "F2_aC", "F2_aCE", "F2_ax"]
    ab_specs = [
        ("f1_abruptC", (f5_x, f5_y, f5_e), "F1_aC"),
        ("f1_abruptCE", (f6A_x, f6A_y, f6A_e), "F1_aCE"),
        ("f1_axisymCE", (f6G_x, f6G_y, f6G_e), "F1_ax"),
        ("f2_abruptC", (f17C_x, f17C_y, f17C_e), "F2_aC"),
        ("f2_abruptCE", (f17D_x, f17D_y, f17D_e), "F2_aCE"),
        ("f2_axisymCE", (f17E_x, f17E_y, f17E_e), "F2_ax"),
    ]

    grand_all, grand_conv, grand_no_w54, grand_no_f2ax = {}, {}, {}, {}

    print("\n=== TABLE A: ALL-RUNS 10-DATASET RMSE (exact p. 7 Fig. 4F bars, legend dots removed) ===")
    print(f"{'Model':18s} | " + " ".join(f"{k:>6s}" for k in ds_order) + " | MEAN_RMSE MEAN_chi2 POOLED_chi2")
    for nm, (sk1, sk2, ak) in model_map.items():
        ds_all, ds_cv = {}, {}
        c1 = sm["f1_curves"][sk1]
        for lbl, (xe, ye, ee), yk in [("F1_sC", (f1C_x, f1C_y, f1C_e), "C_norm"),
                                      ("F1_sE", (f1E_x, f1E_y, f1E_e), "E_norm"),
                                      ("F1_sCE", (f1CE_x, f1CE_y, f1CE_e), "CE_norm")]:
            sc = score_curve(xe, ye, ee, c1["De_z"], c1[yk])
            ds_all[lbl] = sc
            ds_cv[lbl] = sc
        if sk2 is not None:
            c2 = sm["f2_curves"][sk2]
            sc = score_curve(f2C_x, f2C_y, f2C_e, c2["De_z"], c2["C_norm"])
            ds_all["F2_sC"] = sc
            ds_cv["F2_sC"] = sc
        for dk, (xe, ye, ee), lbl in ab_specs:
            xm, ym, rm = get_ab(dk, ak)
            if xm is not None:
                ds_all[lbl] = score_curve(xe, ye, ee, xm, ym)
                # Strictly converged points only (rhs_rel < 5e-3), NO extrapolation past converged max x!
                ok = rm < RHS_TOL
                if np.sum(ok) >= 2:
                    xc, yc = xm[ok], ym[ok]
                    # Keep contiguous converged prefix from lowest x (or convex hull within converged pts)
                    me = (xe >= float(np.min(xc)) - 1e-6) & (xe <= float(np.max(xc)) + 1e-6)
                    if np.any(me):
                        ds_cv[lbl] = score_curve(xe[me], ye[me], ee[me], xc, yc)
                elif np.sum(ok) == 1:
                    # Single converged point: include only exp pts within 10% of that x
                    x0, y0 = float(xm[ok][0]), float(ym[ok][0])
                    me = np.abs(xe - x0) <= 0.1 * x0
                    if np.any(me):
                        ds_cv[lbl] = score_curve(xe[me], ye[me], ee[me], [x0 - 1.0, x0 + 1.0], [y0, y0])

        grand_all[nm] = summarize_table(ds_all)
        grand_conv[nm] = summarize_table(ds_cv)

        # Subset excluding ONLY F2_ax Wi_z > 45 (i.e. Wi_z=54 point!)
        ds_nw = dict(ds_all)
        xm, ym, _ = get_ab("f2_axisymCE", ak)
        if xm is not None:
            mw = f17E_x <= 45.0
            ds_nw["F2_ax"] = score_curve(f17E_x[mw], f17E_y[mw], f17E_e[mw], xm, ym)
        grand_no_w54[nm] = summarize_table(ds_nw)

        # Subset excluding entire F2_ax dataset
        ds_nf = {k: v for k, v in ds_all.items() if k != "F2_ax"}
        grand_no_f2ax[nm] = summarize_table(ds_nf)

        g = grand_all[nm]
        row = " ".join(f"{ds_all[k]['rmse']:6.3f}" if k in ds_all else "   n/a" for k in ds_order)
        print(f"{nm:18s} | {row} | {g['mean_rmse']:9.4f} {g['mean_chi2_red']:9.2f} {g['pooled_chi2_red']:11.2f}")

    print("\n=== TABLE B: ALL-RUNS chi2_red PER DATASET ===")
    for nm in model_map:
        ds = grand_all[nm]["datasets"]
        row = " ".join(f"{ds[k]['chi2_red']:6.2f}" if k in ds else "   n/a" for k in ds_order)
        print(f"{nm:18s} | {row} | mean={grand_all[nm]['mean_chi2_red']:6.2f} pooled={grand_all[nm]['pooled_chi2_red']:6.2f}")

    print(f"\n=== TABLE C: STRICTLY CONVERGED ONLY (rhs_rel < {RHS_TOL}, NO extrapolation) ===")
    print(f"{'Model':18s} | {'n_ds':>4s} {'n_pt':>4s} | " + " ".join(f"{k:>6s}" for k in ds_order) + " | MEAN_RMSE MEAN_chi2 POOLED_chi2")
    for nm in model_map:
        gc = grand_conv[nm]
        ds = gc["datasets"]
        row = " ".join(f"{ds[k]['rmse']:6.3f}" if k in ds else "   n/a" for k in ds_order)
        print(f"{nm:18s} | {gc['n_datasets']:4d} {gc['n_pts']:4d} | {row} | {gc['mean_rmse']:9.4f} {gc['mean_chi2_red']:9.2f} {gc['pooled_chi2_red']:11.2f}")

    print("\n=== TABLE D: EXCLUDING ONLY F2_ax Wi_z=54 (Wi_z<=43.4) vs EXCLUDING ENTIRE F2_ax ===")
    for nm in model_map:
        gn = grand_no_w54[nm]; gf = grand_no_f2ax[nm]
        f2ax_nw = f"{gn['datasets']['F2_ax']['rmse']:.4f}/{gn['datasets']['F2_ax']['chi2_red']:.2f}" if "F2_ax" in gn["datasets"] else "n/a"
        print(f"  {nm:18s} | excl_Wi54: F2_ax={f2ax_nw:13s}, mean={gn['mean_rmse']:.4f}/{gn['mean_chi2_red']:.2f} (pool {gn['pooled_chi2_red']:.2f}) "
              f"| excl_F2ax (n={gf['n_datasets']}): {gf['mean_rmse']:.4f}/{gf['mean_chi2_red']:.2f} (pool {gf['pooled_chi2_red']:.2f})")

    print("\n=== F1_sC INCLUDING Q=10 (3.467/2.808 = 1.235 +- 0.444 [+-1.248 kPa / 2.808]) ===")
    f1C_all_x = np.concatenate([[0.1478], f1C_x])
    f1C_all_y = np.concatenate([[3.4673 / 2.808], f1C_y])
    f1C_all_e = np.concatenate([[1.248 / 2.808], f1C_e])
    q10_dict = {}
    for nm, (sk1, _, _) in model_map.items():
        c1 = sm["f1_curves"][sk1]
        sc = score_curve(f1C_all_x, f1C_all_y, f1C_all_e, c1["De_z"], c1["C_norm"])
        q10_dict[nm] = sc
        print(f"  {nm:18s}: RMSE={sc['rmse']:.4f}, chi2_red={sc['chi2_red']:.2f}")

    print("\n=== F1_aC STRICTLY INSIDE SIMULATION RANGE (Wi_z >= 7.5, Q=20..90) ===")
    m5 = f5_x >= 7.5
    f1ac_dict = {}
    for nm, (_, _, ak) in model_map.items():
        xm, ym, _ = get_ab("f1_abruptC", ak)
        if xm is not None:
            sc = score_curve(f5_x[m5], f5_y[m5], f5_e[m5], xm, ym)
            f1ac_dict[nm] = sc
            print(f"  {nm:18s}: RMSE={sc['rmse']:.4f}, bias={sc['bias']:+.4f}, chi2_red={sc['chi2_red']:.2f}")

    # Check exact Hu COMSOL offsets on F1 & F2 smooth 4:1 C
    print("\n=== EXACT Hu COMSOL vs 1-PASS LUBRICATION OFFSETS ===")
    c1_lz = sm["f1_curves"]["R1_mFENECR_lam_z"]; c1_lN = sm["f1_curves"]["R3_mFENECR_lam_N1"]
    print(f"  F1 lz  Q=10: {c1_lz['C_norm'][0]:.4f} - 0.724 = {c1_lz['C_norm'][0]-0.724:+.4f} | Q=100: {c1_lz['C_norm'][-1]:.4f} - 0.600 = {c1_lz['C_norm'][-1]-0.600:+.4f}")
    print(f"  F1 lN1 Q=100: {c1_lN['C_norm'][-1]:.4f} - 0.712 = {c1_lN['C_norm'][-1]-0.712:+.4f}")
    c2_lz = sm["f2_curves"]["R1_mFENECR_lam_z"]
    print(f"  F2 lz  De=0.077: {c2_lz['C_norm'][0]:.4f}-0.778={c2_lz['C_norm'][0]-0.778:+.4f} | De=0.154: {c2_lz['C_norm'][1]:.4f}-0.700={c2_lz['C_norm'][1]-0.700:+.4f} | De=0.694: {c2_lz['C_norm'][-1]:.4f}-0.585={c2_lz['C_norm'][-1]-0.585:+.4f}")

    un["grand_10dataset"] = grand_all
    un["grand_converged_only"] = grand_conv
    un["grand_excl_F2ax_Wi54"] = grand_no_w54
    un["grand_excl_F2ax_all"] = grand_no_f2ax
    un["f1_sC_with_Q10"] = q10_dict
    un["f1_aC_in_range"] = f1ac_dict
    un["f1_sC_dP_ref_2d_Q100"] = float(r_ref100["dP"])
    un["error_bar_note"] = "p. 7 spine-calibrated: Fig. 4F +-1.258 kPa (Q=10..90), +-4.813 kPa (Q=100); Fig. 4A +-1.248 kPa."
    with open(os.path.join(DATA, "unified_results.json"), "w") as f:
        json.dump(un, f, indent=2)
    print("\nSaved cleaned unified_results.json")


if __name__ == "__main__":
    main()
