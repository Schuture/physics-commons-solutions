"""Post-processing cleanup and identical-point apples-to-apples scorecard for PC-005496.

Computes and stores in data/unified_results.json:
1. Filters the two PDF legend dots in Fig. 4F (Q=66.19) and Fig. 6A (De_z=1.2407).
2. Uses exact PDF-spine-calibrated symmetric error bars from 2607.10973.pdf p. 7:
   - Fig. 4F (F1_sCE): +-1.258 kPa (Q=10..90) and +-4.813 kPa (Q=100, instability).
   - Fig. 4A (F1_sC Q=10): +-1.248 kPa.
3. LEAD IDENTICAL-POINT COMPARISONS (same experimental points for every model):
   - 4-model shared converged set (59 points, 9 datasets) shared by lam_z, 0.33*lam_z,
     lam_N1, and Prony-3 (plus Zimm-4 on the identical 59 points),
   - Same shared set excluding F2_ax (57 points, 8 datasets),
   - Pairwise shared converged set between lam_N1 and Prony-3 (75 points, all 10 datasets)
     and excluding F2_ax (68 points, 9 datasets),
   - 3-model shared converged set (0.33*lam_z, lam_N1, Prony-3: 68 points, 10 datasets),
   - Convergence-threshold & endpoint-tolerance sensitivity (rhs_rel < 1e-3, 5e-3, 1e-2,
     and all runs; exact endpoints vs 0.5% relative endpoint tolerance).
4. UNIFORM PASS/FAIL SCORECARD across rheometry and pressure drop:
   - Reports the two SAOS datasets strictly as fit quality / linear-viscoelastic accuracy
     (NOT counted as independent tests for SAOS-fitted spectra).
   - Evaluates models on the three unfitted rheological tests (F1 CaBER onset, F1 high-shear
     Psi_1, and F2 high-shear Psi_1), plus cutoff sensitivity and steady shear-viscosity
     mismatch (explaining why non-viscosity-matched FENE-P is separated from mFENE-CR).
5. Secondary tables: all-runs 10-dataset table (90 points), per-model converged-only table
   (unequal point counts), F2_ax Wi_z=54 exclusion subsets, F1_sC incl. Q=10, and F1_aC in-range.
"""
import json
import os
import numpy as np

from rheology_analysis import (
    load_csv, carreau_eta, fene_cr_shear, fene_p_shear, giesekus_shear,
    fene_cr_uniaxial_ext, fene_p_uniaxial_ext, giesekus_uniaxial_ext,
    maxwell_saos,
)
from run_unified_criterion import load_csv_err, avg_replicates_err, score_curve, zimm_modes
from lubrication_solver import make_geometry, solve_channel

DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(DIR, "data")
RHS_TOL = 5e-3


def summarize_table(ds_dict):
    n_ds = len(ds_dict)
    n_pts = sum(v["n"] for v in ds_dict.values())
    mean_rmse = float(np.mean([v["rmse"] for v in ds_dict.values()]))
    pooled_rmse = float(np.sqrt(sum((v["rmse"] ** 2) * v["n"] for v in ds_dict.values()) / max(n_pts, 1)))
    mean_chi2 = float(np.mean([v["chi2_red"] for v in ds_dict.values()]))
    pooled_chi2 = float(sum(v["chi2_red"] * v["n"] for v in ds_dict.values()) / max(n_pts, 1))
    return {
        "datasets": ds_dict, "n_datasets": n_ds, "n_pts": n_pts,
        "mean_rmse": mean_rmse, "pooled_rmse": pooled_rmse,
        "mean_chi2_red": mean_chi2, "pooled_chi2_red": pooled_chi2,
    }


def compute_shared_table(datasets, ds_order, sm, get_ab, model_map,
                         gate_models, eval_models, rhs_tol=RHS_TOL, rel_x=0.0, excl=None):
    """Evaluate eval_models on the exact intersection of converged points across gate_models."""
    excl = set() if excl is None else set(excl)
    masks = {}
    for lbl in ds_order:
        if lbl in excl:
            masks[lbl] = np.zeros(len(datasets[lbl][2]), bool)
            continue
        kind, key, xe, ye, ee = datasets[lbl]
        mk = np.ones(len(xe), bool)
        for m in gate_models:
            if kind == "abrupt":
                xm, ym, rm = get_ab(key, model_map[m][2])
                if xm is None or len(xm) == 0:
                    mk &= False
                    continue
                ok = rm < rhs_tol
                if np.sum(ok) >= 2:
                    xc = xm[ok]
                    lo = float(np.min(xc)) * (1.0 - rel_x) - 1e-6
                    hi = float(np.max(xc)) * (1.0 + rel_x) + 1e-6
                    mk &= (xe >= lo) & (xe <= hi)
                elif np.sum(ok) == 1:
                    x0 = float(xm[ok][0])
                    box = 0.1 * x0 if rel_x == 0.0 else 0.01 * x0
                    mk &= np.abs(xe - x0) <= box
                else:
                    mk &= False
        masks[lbl] = mk

    out = {"point_counts": {lbl: int(np.sum(masks[lbl])) for lbl in ds_order}, "models": {}}
    for m in eval_models:
        ds_dict = {}
        sk1, sk2, ak = model_map[m]
        for lbl in ds_order:
            mk = masks[lbl]
            if not np.any(mk):
                continue
            kind, key, xe, ye, ee = datasets[lbl]
            if kind == "smooth1":
                c = sm["f1_curves"][sk1]
                ds_dict[lbl] = score_curve(xe[mk], ye[mk], ee[mk], c["De_z"], c[key])
            elif kind == "smooth2":
                c = sm["f2_curves"][sk2]
                ds_dict[lbl] = score_curve(xe[mk], ye[mk], ee[mk], c["De_z"], c[key])
            else:
                xm, ym, rm = get_ab(key, ak)
                ok = rm < rhs_tol
                if np.sum(ok) >= 2:
                    ds_dict[lbl] = score_curve(xe[mk], ye[mk], ee[mk], xm[ok], ym[ok])
                elif np.sum(ok) == 1:
                    x0, y0 = float(xm[ok][0]), float(ym[ok][0])
                    ds_dict[lbl] = score_curve(xe[mk], ye[mk], ee[mk], [x0 - 1.0, x0 + 1.0], [y0, y0])
        out["models"][m] = summarize_table(ds_dict)
    out["n_datasets"] = sum(1 for v in masks.values() if np.any(v))
    out["n_pts"] = sum(int(np.sum(v)) for v in masks.values())
    return out


def compute_uniform_rheology_passfail(rf):
    """Evaluate SAOS fit quality separately from the 3 unfitted rheological tests
    (F1 CaBER onset, F1 high-shear Psi_1, F2 high-shear Psi_1) and steady shear
    viscosity matching."""
    f1 = rf["fluid1"]["params"]
    f2 = rf["fluid2"]["params"]
    eta_s_meas = rf["fluid1"]["eta_s_meas"]
    p1_1 = rf["fluid1"]["saos_models"]["prony_1"]
    p1_2 = rf["fluid2"]["saos_models"]["prony_1"]
    p2_1 = rf["fluid1"]["saos_models"]["prony_2"]
    p2_2 = rf["fluid2"]["saos_models"]["prony_2"]
    p3_1 = rf["fluid1"]["saos_models"]["prony_3"]
    p3_2 = rf["fluid2"]["saos_models"]["prony_3"]

    w_gp1, gp1, _ = load_csv("f1_Gp.csv")
    mg1 = w_gp1 < 300.0
    w_gpp1, gpp1, _ = load_csv("f1_Gpp.csv")
    gppp1 = gpp1 - eta_s_meas * w_gpp1
    mg1b = (gppp1 > 0.05) & (w_gpp1 < 300.0)
    g1, psi1, _ = load_csv("f1_Psi1.csv")
    m1h = (psi1 < 0.20) & (g1 >= 80.0)
    g1h, p1h = g1[m1h], psi1[m1h]
    g_eta1, eta1, _ = load_csv("f1_eta_sol.csv")
    eta_car1 = carreau_eta(g_eta1, f1["eta0"], f1["eta_inf"], f1["lam_ca"], f1["n"])
    car1_rmse = float(np.sqrt(np.mean((eta_car1 - eta1) ** 2)))
    car1_max_rel = float(np.max(np.abs(eta_car1 - eta1) / eta1))

    w_gp2, gp2, _ = load_csv("f2_Gp.csv")
    mg2 = w_gp2 < 300.0
    w_gpp2, gpp2, _ = load_csv("f2_Gpp.csv")
    mg2b = (w_gpp2 < 300.0) & (gpp2 > 0.05)
    g2, psi2, _ = load_csv("f2_Psi1.csv")
    m2h = g2 >= 150.0
    g2h, p2h = g2[m2h], psi2[m2h]
    g2_eta_grid = np.geomspace(1.0, 1000.0, 100)
    eta_car2 = carreau_eta(g2_eta_grid, f2["eta0"], 0.0, f2["lam_ca"], f2["n"])

    def zm_lists(ep, lz, M, L):
        ml = zimm_modes(ep, lz, M, L)
        return [m["eta_p"] for m in ml], [m["lam"] for m in ml]

    saos_fitted_models = {"Prony1_mFENECR", "Prony2_mFENECR", "Prony3_mFENECR", "Hu2m_mFENECR"}
    f1_psi1_fitted_models = {"Giesekus_lam_z"}

    specs = {
        "mFENECR_lam_z": (
            ("mfene_cr", [f1["eta_p"]], [f1["lam_z"]]),
            ("mfene_cr", [f2["eta_p"]], [f2["lam_z"]]),
        ),
        "mFENECR_lam_bar1": (
            ("mfene_cr", [f1["eta_p"]], [f1["chi"] * f1["lam_z"]]),
            ("mfene_cr", [f2["eta_p"]], [f2["chi"] * f2["lam_z"]]),
        ),
        "mFENECR_lam_N1": (
            ("mfene_cr", [f1["eta_p"]], [f1["lam_N1"]]),
            ("mfene_cr", [f2["eta_p"]], [rf["fluid2"]["lam_N1_lsq"]]),
        ),
        "Prony1_mFENECR": (
            ("mfene_cr", p1_1["ep"], p1_1["lam"]),
            ("mfene_cr", p1_2["ep"], p1_2["lam"]),
        ),
        "Prony2_mFENECR": (
            ("mfene_cr", p2_1["ep"], p2_1["lam"]),
            ("mfene_cr", p2_2["ep"], p2_2["lam"]),
        ),
        "Prony3_mFENECR": (
            ("mfene_cr", p3_1["ep"], p3_1["lam"]),
            ("mfene_cr", p3_2["ep"], p3_2["lam"]),
        ),
        "Zimm4_mFENECR": (
            ("mfene_cr", *zm_lists(f1["eta_p"], f1["lam_z"], 4, f1["L"])),
            ("mfene_cr", *zm_lists(f2["eta_p"], f2["lam_z"], 4, f2["L"])),
        ),
        "Zimm8_mFENECR": (
            ("mfene_cr", *zm_lists(f1["eta_p"], f1["lam_z"], 8, f1["L"])),
            ("mfene_cr", *zm_lists(f2["eta_p"], f2["lam_z"], 8, f2["L"])),
        ),
        "Hu2m_mFENECR": (
            ("mfene_cr", f1["ep_2m"], f1["lam_2m"]),
            None,
        ),
        "FENEP_lam_z": (
            ("fene_p", [f1["eta_p"]], [f1["lam_z"]]),
            ("fene_p", [f2["eta_p"]], [f2["lam_z"]]),
        ),
        "Giesekus_lam_z": (
            ("giesekus", [f1["eta_p"]], [f1["lam_z"]]),
            None,
        ),
    }

    ed_grid = np.geomspace(0.5, 50.0, 2000)
    ed_exp_onset = 2.803
    psi1_cutoffs = [0.10, 0.15, 0.20, 0.21, 0.22, 0.25]
    res = {}
    for nm, (s1, s2) in specs.items():
        kind1, eps1, lks1 = s1
        gp_p1, _ = maxwell_saos(w_gp1[mg1], eps1, lks1)
        _, gppp_p1 = maxwell_saos(w_gpp1[mg1b], eps1, lks1)
        r1 = np.concatenate([np.log10(gp_p1 / gp1[mg1]), np.log10(gppp_p1 / gppp1[mg1b])])
        saos1 = float(np.sqrt(np.mean(r1 ** 2)))
        saos1_maxf = float(10.0 ** np.max(np.abs(r1)))

        if kind1 == "mfene_cr":
            psi_pr1 = sum(fene_cr_shear(g1h, e, l, f1["L"])[2] for e, l in zip(eps1, lks1))
            ext_g = 3.0 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(ed_grid, e, l, f1["L"]) for e, l in zip(eps1, lks1))
            et28 = float(3.0 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(np.array([2.80]), e, l, f1["L"])[0] for e, l in zip(eps1, lks1)))
            f1_eta_rmse_st = car1_rmse
            f1_eta_rmse_ms = car1_rmse
            f1_eta_max_rel = car1_max_rel
            eta_matched = True
        elif kind1 == "fene_p":
            psi_pr1 = sum(fene_p_shear(g1h, e, l, f1["L"])[2] for e, l in zip(eps1, lks1))
            ext_g = 3.0 * f1["eta_s"] + sum(fene_p_uniaxial_ext(ed_grid, e, l, f1["L"]) for e, l in zip(eps1, lks1))
            et28 = float(3.0 * f1["eta_s"] + sum(fene_p_uniaxial_ext(np.array([2.80]), e, l, f1["L"])[0] for e, l in zip(eps1, lks1)))
            eta_p_1 = sum(fene_p_shear(g_eta1, e, l, f1["L"])[0] for e, l in zip(eps1, lks1))
            f1_eta_rmse_st = float(np.sqrt(np.mean((f1["eta_s"] + eta_p_1 - eta1) ** 2)))
            f1_eta_rmse_ms = float(np.sqrt(np.mean((eta_s_meas + eta_p_1 - eta1) ** 2)))
            f1_eta_max_rel = float(np.max(np.abs(f1["eta_s"] + eta_p_1 - eta1) / eta1))
            eta_matched = False
        else:
            a1 = rf["fluid1"]["giesekus_alpha_fit"]
            psi_pr1 = sum(giesekus_shear(g1h, e, l, a1)[2] for e, l in zip(eps1, lks1))
            ext_g = 3.0 * f1["eta_s"] + sum(giesekus_uniaxial_ext(ed_grid, e, l, a1) for e, l in zip(eps1, lks1))
            et28 = float(3.0 * f1["eta_s"] + sum(giesekus_uniaxial_ext(np.array([2.80]), e, l, a1)[0] for e, l in zip(eps1, lks1)))
            eta_p_1 = sum(giesekus_shear(g_eta1, e, l, a1)[0] for e, l in zip(eps1, lks1))
            f1_eta_rmse_st = float(np.sqrt(np.mean((f1["eta_s"] + eta_p_1 - eta1) ** 2)))
            f1_eta_rmse_ms = float(np.sqrt(np.mean((eta_s_meas + eta_p_1 - eta1) ** 2)))
            f1_eta_max_rel = float(np.max(np.abs(f1["eta_s"] + eta_p_1 - eta1) / eta1))
            eta_matched = False

        psi1_log = float(np.sqrt(np.mean(np.log10(psi_pr1 / p1h) ** 2)))
        psi1_rat = float(np.mean(psi_pr1 / p1h))
        psi1_maxf = float(np.max(np.maximum(psi_pr1 / p1h, p1h / psi_pr1)))
        idx100 = int(np.searchsorted(ext_g, 100.0))
        ed100 = float(ed_grid[idx100]) if idx100 < len(ed_grid) else float("inf")
        caber_rel_err = abs(ed100 - ed_exp_onset) / ed_exp_onset
        caber_log_err = float(abs(np.log10(ed100 / ed_exp_onset))) if np.isfinite(ed100) else float("inf")
        f1_unfitted_worst2 = float(max(psi1_log, caber_log_err))

        entry = {
            "constitutive_model": kind1,
            "shear_viscosity_matched": eta_matched,
            "saos_fitted": nm in saos_fitted_models,
            "f1_psi1_fitted": nm in f1_psi1_fitted_models,
            # SAOS fit quality / linear-viscoelastic reference (NOT counted as independent tests)
            "f1_saos_logrmse": saos1, "f1_saos_maxf": saos1_maxf,
            # Steady shear viscosity fidelity
            "f1_eta_rmse_stated_es": f1_eta_rmse_st,
            "f1_eta_rmse_meas_es": f1_eta_rmse_ms,
            "f1_eta_max_rel_err": f1_eta_max_rel,
            # Unfitted Fluid 1 rheological tests (not used in SAOS fit)
            "f1_psi1_logrmse": psi1_log, "f1_psi1_ratio": psi1_rat, "f1_psi1_maxf": psi1_maxf,
            "f1_caber_ed100": ed100, "f1_caber_eta_ext_2p8": et28,
            "f1_caber_rel_err": caber_rel_err, "f1_caber_log_err": caber_log_err,
            "f1_unfitted_worst_log2": f1_unfitted_worst2,
            "pass_mod_f1_psi1": bool(psi1_log <= 0.20),
            "pass_mod_f1_caber": bool(caber_rel_err <= 0.25),
            "pass_strict_f1_psi1": bool(psi1_log <= 0.10),
            "pass_strict_f1_caber": bool(caber_rel_err <= 0.25),
        }

        if s2 is not None:
            kind2, eps2, lks2 = s2
            gp_p2, _ = maxwell_saos(w_gp2[mg2], eps2, lks2)
            _, gppp_p2 = maxwell_saos(w_gpp2[mg2b], eps2, lks2)
            r2 = np.concatenate([np.log10(gp_p2 / gp2[mg2]), np.log10(gppp_p2 / gpp2[mg2b])])
            saos2 = float(np.sqrt(np.mean(r2 ** 2)))
            saos2_maxf = float(10.0 ** np.max(np.abs(r2)))
            if kind2 == "mfene_cr":
                psi_pr2 = sum(fene_cr_shear(g2h, e, l, f2["L"])[2] for e, l in zip(eps2, lks2))
                f2_eta_rmse = 0.0
                f2_eta_max_rel = 0.0
            else:
                psi_pr2 = sum(fene_p_shear(g2h, e, l, f2["L"])[2] for e, l in zip(eps2, lks2))
                eta_p_2 = sum(fene_p_shear(g2_eta_grid, e, l, f2["L"])[0] for e, l in zip(eps2, lks2))
                f2_eta_rmse = float(np.sqrt(np.mean((f2["eta_s"] + eta_p_2 - eta_car2) ** 2)))
                f2_eta_max_rel = float(np.max(np.abs(f2["eta_s"] + eta_p_2 - eta_car2) / eta_car2))
            psi2_log = float(np.sqrt(np.mean(np.log10(psi_pr2 / p2h) ** 2)))
            psi2_rat = float(np.mean(psi_pr2 / p2h))
            psi2_maxf = float(np.max(np.maximum(psi_pr2 / p2h, p2h / psi_pr2)))
            unfitted_worst3 = float(max(f1_unfitted_worst2, psi2_log))
            cutoff_counts = {
                f"{T:.2f}": int(sum([caber_rel_err <= 0.25, psi1_log <= T, psi2_log <= T]))
                for T in psi1_cutoffs
            }
            entry.update({
                "f2_saos_logrmse": saos2, "f2_saos_maxf": saos2_maxf,
                "f2_eta_rmse_vs_carreau": f2_eta_rmse,
                "f2_eta_max_rel_err_vs_carreau": f2_eta_max_rel,
                "f2_psi1_logrmse": psi2_log, "f2_psi1_ratio": psi2_rat, "f2_psi1_maxf": psi2_maxf,
                "unfitted_worst_log3": unfitted_worst3,
                "pass_mod_f2_psi1": bool(psi2_log <= 0.20),
                "pass_strict_f2_psi1": bool(psi2_log <= 0.10),
                "pass_mod_unfitted_3": cutoff_counts["0.20"],
                "pass_strict_unfitted_3": cutoff_counts["0.10"],
                "unfitted_3_cutoff_sensitivity": cutoff_counts,
            })
        else:
            entry["pass_mod_f1_unfitted_2"] = int(sum([
                entry["pass_mod_f1_psi1"], entry["pass_mod_f1_caber"],
            ]))
            entry["pass_strict_f1_unfitted_2"] = int(sum([
                entry["pass_strict_f1_psi1"], entry["pass_strict_f1_caber"],
            ]))
        res[nm] = entry
    return res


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

    # Load all 10 clean experimental curves (legend dots removed + exact p. 7 bars)
    f1C_x, f1C_y, f1C_e = load_csv_err("f1_smoothC_norm_flush.csv")
    f1E_x, f1E_y, f1E_e = avg_replicates_err(*load_csv_err("f1_smoothE_norm_flush.csv"), x_tol=0.02)
    mE = f1E_x > 0.20
    f1E_x, f1E_y, f1E_e = f1E_x[mE], f1E_y[mE], f1E_e[mE]

    f1CE_qx, f1CE_dy, _ = load_csv_err("f1_smoothCE_dP_flush.csv")
    mCE = np.abs(f1CE_qx - np.round(f1CE_qx / 10.0) * 10.0) < 0.5  # excludes legend dot at Q=66.19
    f1CE_qx, f1CE_dy = f1CE_qx[mCE], f1CE_dy[mCE]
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
    datasets = {
        "F1_sC":  ("smooth1", "C_norm", f1C_x, f1C_y, f1C_e),
        "F1_sE":  ("smooth1", "E_norm", f1E_x, f1E_y, f1E_e),
        "F1_sCE": ("smooth1", "CE_norm", f1CE_x, f1CE_y, f1CE_e),
        "F1_aC":  ("abrupt", "f1_abruptC", f5_x, f5_y, f5_e),
        "F1_aCE": ("abrupt", "f1_abruptCE", f6A_x, f6A_y, f6A_e),
        "F1_ax":  ("abrupt", "f1_axisymCE", f6G_x, f6G_y, f6G_e),
        "F2_sC":  ("smooth2", "C_norm", f2C_x, f2C_y, f2C_e),
        "F2_aC":  ("abrupt", "f2_abruptC", f17C_x, f17C_y, f17C_e),
        "F2_aCE": ("abrupt", "f2_abruptCE", f17D_x, f17D_y, f17D_e),
        "F2_ax":  ("abrupt", "f2_axisymCE", f17E_x, f17E_y, f17E_e),
    }

    # ------------------------------------------------------------------
    # LEAD IDENTICAL-POINT COMPARISONS
    # ------------------------------------------------------------------
    core4 = ["mFENECR_lam_z", "mFENECR_lam_bar1", "mFENECR_lam_N1", "Prony3_mFENECR"]
    eval5 = core4 + ["Zimm4_mFENECR"]

    sh59 = compute_shared_table(datasets, ds_order, sm, get_ab, model_map, core4, eval5, rhs_tol=RHS_TOL, rel_x=0.0)
    sh57 = compute_shared_table(datasets, ds_order, sm, get_ab, model_map, core4, eval5, rhs_tol=RHS_TOL, rel_x=0.0, excl={"F2_ax"})
    sh75 = compute_shared_table(datasets, ds_order, sm, get_ab, model_map, ["mFENECR_lam_N1", "Prony3_mFENECR"], ["mFENECR_lam_N1", "Prony3_mFENECR"], rhs_tol=RHS_TOL, rel_x=0.0)
    sh68_pair = compute_shared_table(datasets, ds_order, sm, get_ab, model_map, ["mFENECR_lam_N1", "Prony3_mFENECR"], ["mFENECR_lam_N1", "Prony3_mFENECR"], rhs_tol=RHS_TOL, rel_x=0.0, excl={"F2_ax"})
    sh68_3m = compute_shared_table(datasets, ds_order, sm, get_ab, model_map, ["mFENECR_lam_bar1", "mFENECR_lam_N1", "Prony3_mFENECR"], ["mFENECR_lam_bar1", "mFENECR_lam_N1", "Prony3_mFENECR"], rhs_tol=RHS_TOL, rel_x=0.0)
    core5_fp = core4 + ["FENEP_lam_z"]
    sh49_fp = compute_shared_table(datasets, ds_order, sm, get_ab, model_map, core5_fp, core5_fp, rhs_tol=RHS_TOL, rel_x=0.0)
    sh52_fp = compute_shared_table(datasets, ds_order, sm, get_ab, model_map, ["mFENECR_lam_N1", "Prony3_mFENECR", "FENEP_lam_z"], ["mFENECR_lam_N1", "Prony3_mFENECR", "FENEP_lam_z"], rhs_tol=RHS_TOL, rel_x=0.0)

    print(f"\n=== LEAD TABLE 1: IDENTICAL CONVERGED POINTS (4-model shared: {sh59['n_pts']} pts, {sh59['n_datasets']} datasets) ===")
    ds9 = [k for k in ds_order if sh59["point_counts"][k] > 0]
    print(f"{'Model':18s} | " + " ".join(f"{k:>6s}" for k in ds9) + " | MEAN_RMSE MEAN_chi2 POOLED_chi2 | noF2ax_pool")
    for m in eval5:
        gm = sh59["models"][m]
        gm57 = sh57["models"][m]
        row = " ".join(f"{gm['datasets'][k]['chi2_red']:6.1f}" for k in ds9)
        print(f"{m:18s} | {row} | {gm['mean_rmse']:9.4f} {gm['mean_chi2_red']:9.2f} {gm['pooled_chi2_red']:11.2f} | {gm57['pooled_chi2_red']:11.2f}")

    print(f"\n=== LEAD TABLE 1B: PAIRWISE & 3-MODEL IDENTICAL CONVERGED SETS ===")
    print(f"Pairwise (lam_N1 vs Prony3) on {sh75['n_pts']} pts ({sh75['n_datasets']} ds): "
          + ", ".join(f"{m}: RMSE={sh75['models'][m]['mean_rmse']:.4f}, pool_chi2={sh75['models'][m]['pooled_chi2_red']:.2f} "
                      f"(noF2ax {sh68_pair['n_pts']} pts: {sh68_pair['models'][m]['pooled_chi2_red']:.2f})"
                      for m in ["mFENECR_lam_N1", "Prony3_mFENECR"]))
    print(f"3-model (0.33*lam_z, lam_N1, Prony3) on {sh68_3m['n_pts']} pts ({sh68_3m['n_datasets']} ds): "
          + ", ".join(f"{m}: RMSE={sh68_3m['models'][m]['mean_rmse']:.4f}, pool_chi2={sh68_3m['models'][m]['pooled_chi2_red']:.2f}"
                      for m in ["mFENECR_lam_bar1", "mFENECR_lam_N1", "Prony3_mFENECR"]))
    print(f"5-model incl FENE-P(lam_z) on {sh49_fp['n_pts']} pts ({sh49_fp['n_datasets']} ds): "
          + ", ".join(f"{m}={sh49_fp['models'][m]['pooled_chi2_red']:.2f}" for m in core5_fp))
    print(f"3-model (lam_N1, Prony3, FENE-P(lam_z)) on {sh52_fp['n_pts']} pts ({sh52_fp['n_datasets']} ds): "
          + ", ".join(f"{m}={sh52_fp['models'][m]['pooled_chi2_red']:.2f}" for m in ["mFENECR_lam_N1", "Prony3_mFENECR", "FENEP_lam_z"]))

    # Threshold & endpoint-tolerance sensitivity on 4-model shared points
    sens = {}
    print("\n=== SHARED-POINT CONVERGENCE CUTOFF & ENDPOINT SENSITIVITY ===")
    for tol_rhs in [1e-3, 5e-3, 1e-2, 1.0]:
        for rel_x in [0.0, 0.005]:
            t = compute_shared_table(datasets, ds_order, sm, get_ab, model_map, core4, core4, rhs_tol=tol_rhs, rel_x=rel_x)
            key_s = f"rhs_{tol_rhs:.0e}_relx_{rel_x:.3f}"
            sens[key_s] = {
                "rhs_tol": tol_rhs, "rel_x": rel_x, "n_datasets": t["n_datasets"], "n_pts": t["n_pts"],
                "pooled_chi2_red": {m: t["models"][m]["pooled_chi2_red"] for m in core4},
                "mean_rmse": {m: t["models"][m]["mean_rmse"] for m in core4},
            }
            p = sens[key_s]["pooled_chi2_red"]
            print(f"  rhs<{tol_rhs:4.0e} rel_x={rel_x:.3f} ({t['n_datasets']:2d} ds, {t['n_pts']:2d} pts): "
                  f"lam_z={p['mFENECR_lam_z']:6.2f}, 0.33*lam_z={p['mFENECR_lam_bar1']:5.2f}, "
                  f"lam_N1={p['mFENECR_lam_N1']:5.2f}, Prony3={p['Prony3_mFENECR']:5.2f}")

    # ------------------------------------------------------------------
    # UNIFORM PASS/FAIL SCORECARD (RHEOLOGY + FLOW)
    # ------------------------------------------------------------------
    rheo_pf = compute_uniform_rheology_passfail(rf)
    flow_pf = {}
    for m in eval5:
        d9 = sh59["models"][m]["datasets"]
        flow_pf[m] = {
            "shared9_pass_chi2_le_3": int(sum(v["chi2_red"] <= 3.0 for v in d9.values())),
            "shared9_pass_rmse_le_0p10": int(sum(v["rmse"] <= 0.10 for v in d9.values())),
            "shared9_pass_both": int(sum((v["chi2_red"] <= 3.0 and v["rmse"] <= 0.10) for v in d9.values())),
            "shared9_total": len(d9),
        }
        if m in sh75["models"]:
            d10 = sh75["models"][m]["datasets"]
            flow_pf[m].update({
                "pairwise10_pass_chi2_le_3": int(sum(v["chi2_red"] <= 3.0 for v in d10.values())),
                "pairwise10_pass_rmse_le_0p10": int(sum(v["rmse"] <= 0.10 for v in d10.values())),
                "pairwise10_pass_both": int(sum((v["chi2_red"] <= 3.0 and v["rmse"] <= 0.10) for v in d10.values())),
                "pairwise10_total": len(d10),
            })

    print("\n=== UNIFORM RHEOLOGY SCORECARD: SAOS FIT QUALITY (NOT TESTED) vs 3 UNFITTED TESTS (CaBER, F1 Psi1, F2 Psi1) ===")
    print("  Moderate: CaBER <= 25%, Psi1 logRMSE <= 0.20 | Strict: CaBER <= 25%, Psi1 logRMSE <= 0.10")
    for m in ["mFENECR_lam_z", "mFENECR_lam_bar1", "mFENECR_lam_N1", "Prony1_mFENECR",
              "Prony2_mFENECR", "Prony3_mFENECR", "Zimm4_mFENECR", "Zimm8_mFENECR", "Hu2m_mFENECR",
              "FENEP_lam_z", "Giesekus_lam_z"]:
        r = rheo_pf[m]
        c_mod = f"{r['pass_mod_unfitted_3']}/3" if "pass_mod_unfitted_3" in r else f"{r['pass_mod_f1_unfitted_2']}/2(F1)"
        c_str = f"{r['pass_strict_unfitted_3']}/3" if "pass_strict_unfitted_3" in r else f"{r['pass_strict_f1_unfitted_2']}/2(F1)"
        saos_s = f"{r['f1_saos_logrmse']:.3f}/{r['f2_saos_logrmse']:.3f}" if "f2_saos_logrmse" in r else f"{r['f1_saos_logrmse']:.3f}/n/a  "
        f2_p = f"F2_Psi1={r['f2_psi1_logrmse']:.3f}" if "f2_psi1_logrmse" in r else "F2_Psi1=n/a  "
        mm_s = f"worst3={r['unfitted_worst_log3']:.3f}" if "unfitted_worst_log3" in r else f"worst2={r['f1_unfitted_worst_log2']:.3f}"
        eta_s = f"eta_F1={r['f1_eta_rmse_stated_es']:.4f}" + ("(Car)" if r["shear_viscosity_matched"] else "(MIS)")
        print(f"  {m:16s} | SAOS_fit={saos_s} | {eta_s:18s} | CaBER={r['f1_caber_ed100']:5.2f}({r['f1_caber_log_err']:.3f}) "
              f"F1_Psi1={r['f1_psi1_logrmse']:.3f} {f2_p} | {mm_s} | mod={c_mod:8s} str={c_str}")

    print("\n=== UNIFORM FLOW PASS/FAIL ON SHARED CONVERGED DATASETS ===")
    for m in eval5:
        fp = flow_pf[m]
        extra_s = f" | pair10: chi2<=3 {fp['pairwise10_pass_chi2_le_3']}/10, both {fp['pairwise10_pass_both']}/10" if "pairwise10_total" in fp else ""
        print(f"  {m:18s}: shared9 chi2<=3 {fp['shared9_pass_chi2_le_3']}/9, rmse<=0.10 {fp['shared9_pass_rmse_le_0p10']}/9, both {fp['shared9_pass_both']}/9{extra_s}")

    # ------------------------------------------------------------------
    # SECONDARY TABLES (ALL-RUNS 90 PTS & PER-MODEL CONVERGED UNEQUAL PTS)
    # ------------------------------------------------------------------
    ab_specs = [
        ("f1_abruptC", (f5_x, f5_y, f5_e), "F1_aC"),
        ("f1_abruptCE", (f6A_x, f6A_y, f6A_e), "F1_aCE"),
        ("f1_axisymCE", (f6G_x, f6G_y, f6G_e), "F1_ax"),
        ("f2_abruptC", (f17C_x, f17C_y, f17C_e), "F2_aC"),
        ("f2_abruptCE", (f17D_x, f17D_y, f17D_e), "F2_aCE"),
        ("f2_axisymCE", (f17E_x, f17E_y, f17E_e), "F2_ax"),
    ]
    grand_all, grand_conv, grand_no_w54, grand_no_f2ax = {}, {}, {}, {}

    print("\n=== TABLE A (ALL-RUNS, 90 PTS, 10 DATASETS, INCL. UNCONVERGED) ===")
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
                ok = rm < RHS_TOL
                if np.sum(ok) >= 2:
                    xc, yc = xm[ok], ym[ok]
                    me = (xe >= float(np.min(xc)) - 1e-6) & (xe <= float(np.max(xc)) + 1e-6)
                    if np.any(me):
                        ds_cv[lbl] = score_curve(xe[me], ye[me], ee[me], xc, yc)
                elif np.sum(ok) == 1:
                    x0, y0 = float(xm[ok][0]), float(ym[ok][0])
                    me = np.abs(xe - x0) <= 0.1 * x0
                    if np.any(me):
                        ds_cv[lbl] = score_curve(xe[me], ye[me], ee[me], [x0 - 1.0, x0 + 1.0], [y0, y0])

        grand_all[nm] = summarize_table(ds_all)
        grand_conv[nm] = summarize_table(ds_cv)

        ds_nw = dict(ds_all)
        xm, ym, _ = get_ab("f2_axisymCE", ak)
        if xm is not None:
            mw = f17E_x <= 45.0
            ds_nw["F2_ax"] = score_curve(f17E_x[mw], f17E_y[mw], f17E_e[mw], xm, ym)
        grand_no_w54[nm] = summarize_table(ds_nw)

        ds_nf = {k: v for k, v in ds_all.items() if k != "F2_ax"}
        grand_no_f2ax[nm] = summarize_table(ds_nf)

        g = grand_all[nm]
        row = " ".join(f"{ds_all[k]['rmse']:6.3f}" if k in ds_all else "   n/a" for k in ds_order)
        print(f"{nm:18s} | {row} | {g['mean_rmse']:9.4f} {g['mean_chi2_red']:9.2f} {g['pooled_chi2_red']:11.2f}")

    print(f"\n=== TABLE B (PER-MODEL CONVERGED ONLY, rhs_rel < {RHS_TOL}, UNEQUAL POINT COUNTS) ===")
    print(f"{'Model':18s} | {'n_ds':>4s} {'n_pt':>4s} | " + " ".join(f"{k:>6s}" for k in ds_order) + " | MEAN_RMSE MEAN_chi2 POOLED_chi2")
    for nm in model_map:
        gc = grand_conv[nm]
        ds = gc["datasets"]
        row = " ".join(f"{ds[k]['rmse']:6.3f}" if k in ds else "   n/a" for k in ds_order)
        print(f"{nm:18s} | {gc['n_datasets']:4d} {gc['n_pts']:4d} | {row} | {gc['mean_rmse']:9.4f} {gc['mean_chi2_red']:9.2f} {gc['pooled_chi2_red']:11.2f}")

    f1C_all_x = np.concatenate([[0.1478], f1C_x])
    f1C_all_y = np.concatenate([[3.4673 / 2.808], f1C_y])
    f1C_all_e = np.concatenate([[1.248 / 2.808], f1C_e])
    q10_dict = {}
    for nm, (sk1, _, _) in model_map.items():
        c1 = sm["f1_curves"][sk1]
        q10_dict[nm] = score_curve(f1C_all_x, f1C_all_y, f1C_all_e, c1["De_z"], c1["C_norm"])

    m5 = f5_x >= 7.5
    f1ac_dict = {}
    for nm, (_, _, ak) in model_map.items():
        xm, ym, _ = get_ab("f1_abruptC", ak)
        if xm is not None:
            f1ac_dict[nm] = score_curve(f5_x[m5], f5_y[m5], f5_e[m5], xm, ym)

    # Leave-One-Dataset-Out (LODO) & error-bar floor sensitivity on the 59 shared converged points
    lodo_59 = {}
    print("\n=== LODO SENSITIVITY ON THE 59 SHARED CONVERGED POINTS ===")
    for drop in ds9:
        kept = [k for k in ds9 if k != drop]
        n_k = sum(sh59["models"]["mFENECR_lam_N1"]["datasets"][k]["n"] for k in kept)
        vals = {m: float(sum(sh59["models"][m]["datasets"][k]["chi2_red"] * sh59["models"][m]["datasets"][k]["n"] for k in kept) / n_k)
                for m in core4}
        lodo_59[drop] = {"n_pts": n_k, "pooled_chi2_red": vals}
        print(f"  drop {drop:6s} ({n_k:2d} pts): lz={vals['mFENECR_lam_z']:5.2f}, 0.33lz={vals['mFENECR_lam_bar1']:4.2f}, "
              f"lN1={vals['mFENECR_lam_N1']:4.2f}, Prony3={vals['Prony3_mFENECR']:4.2f}")

    floor_sens_59 = {}
    print("\n=== ERROR-BAR FLOOR SENSITIVITY ON THE 59 SHARED CONVERGED POINTS ===")
    for fl in [0.005, 0.010, 0.015, 0.020, 0.030]:
        vals = {}
        for m in core4:
            z2s = []
            for k in ds9:
                kind, key, xe, ye, ee = datasets[k]
                # Re-identify exact 59-pt mask via stored length/predictions
                mk = np.ones(len(xe), bool)
                if kind == "abrupt":
                    for gm_ in core4:
                        xm_, _, rm_ = get_ab(key, model_map[gm_][2])
                        ok_ = rm_ < RHS_TOL
                        xc_ = xm_[ok_]
                        mk &= (xe >= float(np.min(xc_)) - 1e-6) & (xe <= float(np.max(xc_)) + 1e-6)
                ym = np.array(sh59["models"][m]["datasets"][k]["y_mod_at_exp"])
                z2s.extend(((ym - ye[mk]) / np.maximum(ee[mk], fl)) ** 2)
            vals[m] = float(np.mean(z2s))
        floor_sens_59[f"{fl:.3f}"] = vals
        print(f"  floor={fl:.3f}: lz={vals['mFENECR_lam_z']:5.2f}, 0.33lz={vals['mFENECR_lam_bar1']:4.2f}, "
              f"lN1={vals['mFENECR_lam_N1']:4.2f}, Prony3={vals['Prony3_mFENECR']:4.2f}")

    un["shared_4model_59pts"] = sh59
    un["shared_4model_57pts_no_F2ax"] = sh57
    un["shared_lodo_59pts"] = lodo_59
    un["shared_floor_err_sensitivity_59pts"] = floor_sens_59
    un["shared_pairwise_lN1_Prony3_75pts"] = sh75
    un["shared_pairwise_lN1_Prony3_68pts_no_F2ax"] = sh68_pair
    un["shared_3model_68pts"] = sh68_3m
    un["shared_5model_incl_FENEP_49pts"] = sh49_fp
    un["shared_3model_lN1_Prony3_FENEP_52pts"] = sh52_fp
    un["shared_threshold_sensitivity"] = sens
    un["uniform_rheology_passfail"] = rheo_pf
    un["uniform_flow_passfail"] = flow_pf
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
    print("\nSaved updated data/unified_results.json")


if __name__ == "__main__":
    main()
