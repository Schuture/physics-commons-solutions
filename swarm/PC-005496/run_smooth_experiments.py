"""Main experiment suite for PC-005496 on smooth planar geometries:
- Fluid 1 (2.8 MDa PIB): smooth 4:1 contraction (Fig 4A,B), smooth 1:4 expansion (Fig 4D,E),
  smooth 4:1:4 contraction-expansion (Fig 4F).
- Fluid 2 (1.27 MDa PIB): smooth 4:1 contraction (Fig 17B).

Compares ALL relaxation-time selection rules & multimode constitutive models head-to-head
using ZERO tuning to Delta P(Q), reports exact stress decompositions, contour/corner
sensitivity, 3D-duct sidewall effect, and grid convergence tables (incl. one extra-fine mesh).
"""
import csv
import json
import math
import os
import numpy as np

from lubrication_solver import make_geometry, solve_channel, boussinesq_duct_factor, carreau_eta
from rheology_analysis import fene_cr_shear, fene_p_shear, load_csv

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_JSON = os.path.join(DATA_DIR, "smooth_results.json")


def avg_replicates(x, y, y_err, x_tol=0.02):
    """Average duplicate experimental runs at identical Q / De."""
    order = np.argsort(x)
    x, y, y_err = x[order], y[order], y_err[order]
    xg, yg, eg = [], [], []
    i = 0
    while i < len(x):
        j = i + 1
        while j < len(x) and abs(x[j] - x[i]) <= x_tol:
            j += 1
        xg.append(float(np.mean(x[i:j])))
        yg.append(float(np.mean(y[i:j])))
        eg.append(float(np.max(y_err[i:j])))
        i = j
    return np.array(xg), np.array(yg), np.array(eg)


def interp_rmse(x_exp, y_exp, x_mod, y_mod):
    ym = np.interp(x_exp, x_mod, y_mod)
    err = ym - y_exp
    return {
        "rmse": float(np.sqrt(np.mean(err ** 2))),
        "mae": float(np.mean(np.abs(err))),
        "max_abs": float(np.max(np.abs(err))),
        "bias": float(np.mean(err)),
        "sign_correct": int(np.sum(np.sign(ym - 1.0) == np.sign(y_exp - 1.0))),
        "n": int(len(x_exp)),
    }


def main():
    with open(os.path.join(DATA_DIR, "rheology_fits.json")) as f:
        rfits = json.load(f)

    # Fluid 1 parameters (Hu et al. 2026)
    f1 = rfits["fluid1"]["params"]
    cp1 = (f1["eta0"], f1["eta_inf"], f1["lam_ca"], f1["n"])
    p3_1 = rfits["fluid1"]["saos_models"]["prony_3"]
    p2_1 = rfits["fluid1"]["saos_models"]["prony_2"]
    W = 0.010

    # Fluid 2 parameters (Hu et al. 2026, App. I, Fig 17; typo fix lam_z=0.137 s)
    f2 = rfits["fluid2"]["params"]
    # Fluid 2: Fig 17A(iii) drops from 2.0 to ~1.60 at gdot=1000 => eta_inf = 0.0 matches 2.0*814^-0.032 = 1.61 Pa s!
    cp2 = (f2["eta0"], 0.0, f2["lam_ca"], f2["n"])
    p3_2 = rfits["fluid2"]["saos_models"]["prony_3"]
    p2_2 = rfits["fluid2"]["saos_models"]["prony_2"]

    # Geometries (Table IV, linear taper confirmed by Fig. 9A + Carreau baseline!)
    g_sC = make_geometry("smooth_C", H_en=4e-3, h=1e-3, H_ex=1e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)
    g_sE = make_geometry("smooth_E", H_en=1e-3, h=1e-3, H_ex=4e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)
    g_sCE = make_geometry("smooth_CE", H_en=4e-3, h=1e-3, H_ex=4e-3, l_c=55.6e-3, l_con=4.4e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)

    # Load experimental curves
    f1C_x, f1C_y, f1C_e = load_csv("f1_smoothC_norm_flush.csv")
    f1C_dP_x, f1C_dP_y, _ = load_csv("f1_smoothC_dP_flush.csv")
    f1C_car_x, f1C_car_y, _ = load_csv("f1_smoothC_carreau.csv")
    f1C_sim_lz_x, f1C_sim_lz_y, _ = load_csv("f1_smoothC_norm_sim_lz.csv")
    f1C_sim_lN_x, f1C_sim_lN_y, _ = load_csv("f1_smoothC_norm_sim_lN1.csv")

    f1E_x_raw, f1E_y_raw, f1E_e_raw = load_csv("f1_smoothE_norm_flush.csv")
    # Exclude Q=10 (De_z=0.147) noisy point where error bar is +-0.22 and 1 outlier? Keep all Q>=20 too!
    f1E_x, f1E_y, f1E_e = avg_replicates(f1E_x_raw, f1E_y_raw, f1E_e_raw, x_tol=0.02)
    maskE = f1E_x > 0.20  # clean points Q >= 20 ml/min
    f1E_xc, f1E_yc = f1E_x[maskE], f1E_y[maskE]

    f1CE_x, f1CE_y, _ = load_csv("f1_smoothCE_dP_flush.csv")
    f1CE_car_x, f1CE_car_y, _ = load_csv("f1_smoothCE_carreau.csv")

    f2C_x, f2C_y, f2C_e = load_csv("f2_smoothC_norm_flush.csv")
    f2C_sim_x, f2C_sim_y, _ = load_csv("f2_smoothC_norm_sim.csv")

    # ==========================================================================
    # 1. Verify 2D vs 3D-duct Carreau baseline against Hu et al. COMSOL 3D!
    # ==========================================================================
    print("=== 1. CARREAU BASELINE VALIDATION (linear taper vs Hu et al. 3D COMSOL) ===")
    Qs_1 = np.arange(10.0, 101.0, 10.0)
    car_2d_C, car_3d_C, car_3d_CE = [], [], []
    for Qml in Qs_1:
        Q = Qml * 1e-6 / 60.0
        r2 = solve_channel(g_sC, Q, W, [], "carreau", carreau_params=cp1, Nx=400, Ny=61, duct_3d_baseline=False)
        r3 = solve_channel(g_sC, Q, W, [], "carreau", carreau_params=cp1, Nx=400, Ny=61, duct_3d_baseline=True)
        r3ce = solve_channel(g_sCE, Q, W, [], "carreau", carreau_params=cp1, Nx=500, Ny=61, duct_3d_baseline=True)
        car_2d_C.append(r2["dP"] / 1e3)
        car_3d_C.append(r3["dP"] / 1e3)
        car_3d_CE.append(r3ce["dP"] / 1e3)
    hu_C = np.interp(Qs_1, f1C_car_x, f1C_car_y)
    hu_CE = np.interp(Qs_1, f1CE_car_x, f1CE_car_y)
    print(f"  Smooth 4:1 C   Q=10..100: 2D/Hu mean={np.mean(np.array(car_2d_C)/hu_C):.4f}, "
          f"3D-duct/Hu mean={np.mean(np.array(car_3d_C)/hu_C):.4f} (max rel={np.max(np.abs(np.array(car_3d_C)-hu_C)/hu_C):.4f})")
    print(f"  Smooth 4:1:4CE Q=10..100: 3D-duct/Hu mean={np.mean(np.array(car_3d_CE)/hu_CE):.4f} "
          f"(max rel={np.max(np.abs(np.array(car_3d_CE)-hu_CE)/hu_CE):.4f})")

    # Check exact contour sensitivity on Newtonian baseline + mFENE-CR(lam_z)
    print("\n=== 2. CONTOUR & CORNER-FILLET SENSITIVITY (Fluid 1 smooth 4:1 C, Q=60 ml/min, De_z=0.887) ===")
    Q60 = 60e-6 / 60.0
    contour_sens = {}
    for (ct, cf) in [("linear", 0.0), ("linear", 0.02), ("linear", 0.05), ("cosine", 0.0), ("cubic", 0.0), ("hyperbolic", 0.0)]:
        gc = make_geometry("smooth_C", H_en=4e-3, h=1e-3, H_ex=1e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3,
                           contour=ct, corner_frac=cf, l_buf_up=6e-3)
        rc = solve_channel(gc, Q60, W, [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}],
                           "mfene_cr", eta_s_const=f1["eta_s"], carreau_params=cp1, Nx=400, Ny=61,
                           ultra_dilute=True, duct_3d_baseline=True)
        contour_sens[f"{ct}_cf{cf}"] = {"dP_ref_kPa": rc["dP_ref"] / 1e3, "dP_norm": rc["dP_norm"], "dP_kPa": rc["dP"] / 1e3}
        print(f"  {ct:10s} (cf={cf:.2f}): dP_ref={rc['dP_ref']/1e3:.3f} kPa (Hu=15.66 kPa), dP_norm={rc['dP_norm']:.4f}, dP={rc['dP']/1e3:.3f} kPa", flush=True)

    # ==========================================================================
    # 3. GRID CONVERGENCE TABLE (including one extra-fine mesh!)
    # ==========================================================================
    print("\n=== 3. GRID CONVERGENCE (Fluid 1 smooth 4:1 C, Q=100 ml/min, De_z=1.478) ===", flush=True)
    conv_table = []
    for (nx, ny) in [(160, 31), (320, 41), (480, 61), (720, 81), (1080, 101)]:
        r_fcr = solve_channel(g_sC, 100e-6 / 60.0, W, [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}],
                              "mfene_cr", eta_s_const=f1["eta_s"], carreau_params=cp1, Nx=nx, Ny=ny, ultra_dilute=True, duct_3d_baseline=True)
        r_fp = solve_channel(g_sC, 100e-6 / 60.0, W,
                             [{"eta_p": ep, "lam": lk, "L": f1["L"]} for ep, lk in zip(p3_1["ep"], p3_1["lam"])],
                             "fene_p", eta_s_const=f1["eta_s"], carreau_params=cp1, Nx=nx, Ny=ny, ultra_dilute=True, duct_3d_baseline=True)
        row = {"Nx": nx, "Ny": ny, "mfene_cr_lz": r_fcr["dP_norm"], "prony3_fp": r_fp["dP_norm"]}
        conv_table.append(row)
        print(f"  Nx={nx:4d}, Ny={ny:3d} | mFENE-CR(lam_z)={r_fcr['dP_norm']:.6f} | "
              f"Prony3-FENE-P={r_fp['dP_norm']:.6f}", flush=True)

    # ==========================================================================
    # 4. SYSTEMATIC MODEL & SELECTION-RULE SWEEP (Fluid 1 & Fluid 2!)
    # ==========================================================================
    # Define discrete theta-Zimm (M=4 modes, sum eta_p,k = eta_p, lam_k = lam_z * k^-3/2)
    def zimm_modes(eta_p, lam_z, M, L, alpha_exp=1.5):
        k = np.arange(1, M + 1, dtype=float)
        lk = lam_z * k ** (-alpha_exp)
        epk = eta_p * (lk / np.sum(lk))
        return [{"eta_p": float(e), "lam": float(l), "L": L} for e, l in zip(epk, lk)]

    # Build Fluid 1 candidate models (zero tuning to Delta P!)
    # Constant-solvent models set eta_s = eta0 - sum(eta_p,k) so dP_norm(Q->0) = 1.0000 exactly!
    def eq_es(eta0, modes_ep):
        return float(eta0 - sum(modes_ep))

    e0_1 = f1["eta0"]
    f1_models = {
        "R1_mFENECR_lam_z": ("mfene_cr", [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}], True, cp1, f1["eta_s"]),
        "R2_mFENECR_lam_caber": ("mfene_cr", [{"eta_p": f1["eta_p"], "lam": f1["lam_caber"], "L": f1["L"]}], True, cp1, f1["eta_s"]),
        "R3_mFENECR_lam_N1": ("mfene_cr", [{"eta_p": f1["eta_p"], "lam": f1["lam_N1"], "L": f1["L"]}], True, cp1, f1["eta_s"]),
        "R4_mFENECR_lam_bar1_zimm": ("mfene_cr", [{"eta_p": f1["eta_p"], "lam": f1["chi"] * f1["lam_z"], "L": f1["L"]}], True, cp1, f1["eta_s"]),
        "R1_FENECR_lam_z_const": ("fene_cr", [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}], False, cp1, eq_es(e0_1, [f1["eta_p"]])),
        "R1_FENEP_lam_z": ("fene_p", [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}], False, cp1, eq_es(e0_1, [f1["eta_p"]])),
        "R3_FENEP_lam_N1": ("fene_p", [{"eta_p": f1["eta_p"], "lam": f1["lam_N1"], "L": f1["L"]}], False, cp1, eq_es(e0_1, [f1["eta_p"]])),
        "R4_FENEP_lam_bar1_zimm": ("fene_p", [{"eta_p": f1["eta_p"], "lam": f1["chi"] * f1["lam_z"], "L": f1["L"]}], False, cp1, eq_es(e0_1, [f1["eta_p"]])),
        "M2_Hu_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(f1["ep_2m"], f1["lam_2m"])], True, cp1, f1["eta_s"]),
        "M2_Hu_FENEP": ("fene_p", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(f1["ep_2m"], f1["lam_2m"])], False, cp1, eq_es(e0_1, f1["ep_2m"])),
        "M2_Prony_FENEP": ("fene_p", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(p2_1["ep"], p2_1["lam"])], False, cp1, eq_es(e0_1, p2_1["ep"])),
        "M3_Prony_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(p3_1["ep"], p3_1["lam"])], True, cp1, f1["eta_s"]),
        "M3_Prony_FENEP": ("fene_p", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(p3_1["ep"], p3_1["lam"])], False, cp1, eq_es(e0_1, p3_1["ep"])),
        "M4_Zimm_FENEP": ("fene_p", zimm_modes(f1["eta_p"], f1["lam_z"], 4, f1["L"]), False, cp1, eq_es(e0_1, [f1["eta_p"]])),
        "M8_Zimm_FENEP": ("fene_p", zimm_modes(f1["eta_p"], f1["lam_z"], 8, f1["L"]), False, cp1, eq_es(e0_1, [f1["eta_p"]])),
        "M1_Giesekus_lam_z": ("giesekus", [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "alpha": rfits["fluid1"]["giesekus_alpha_fit"]}], False, cp1, eq_es(e0_1, [f1["eta_p"]])),
        "M1_OldroydB_lam_z": ("oldroyd_b", [{"eta_p": f1["eta_p"], "lam": f1["lam_z"]}], False, cp1, eq_es(e0_1, [f1["eta_p"]])),
        "M1_OldroydB_lam_N1": ("oldroyd_b", [{"eta_p": f1["eta_p"], "lam": f1["lam_N1"]}], False, cp1, eq_es(e0_1, [f1["eta_p"]])),
        "M2_Prony_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(p2_1["ep"], p2_1["lam"])], True, cp1, f1["eta_s"]),
        "M4_Zimm_mFENECR": ("mfene_cr", zimm_modes(f1["eta_p"], f1["lam_z"], 4, f1["L"]), True, cp1, f1["eta_s"]),
        "M8_Zimm_mFENECR": ("mfene_cr", zimm_modes(f1["eta_p"], f1["lam_z"], 8, f1["L"]), True, cp1, f1["eta_s"]),
    }

    # Note: use ultra_dilute=True (1-pass exact reciprocal theorem in curvilinear coords;
    # finite-beta two-way coupling is cross-checked independently by full 2D Stokes!).
    def eval_curve(geom, Qs_ml, spec, lam_z, Nx=480, Ny=61, duct3d=True):
        model, modes, use_cs, cp, es = spec
        De_z, dPn, dP_kpa = [], [], []
        decomp_last = None
        for Qml in Qs_ml:
            Q = Qml * 1e-6 / 60.0
            r = solve_channel(geom, Q, W, modes, model=model, eta_s_const=es, carreau_params=cp,
                              use_carreau_solvent=use_cs, Nx=Nx, Ny=Ny, ultra_dilute=True, duct_3d_baseline=duct3d)
            # Note De_z = Q * lam_z / (h * W * l_c) (for smooth C and E, l_c = 25.6 mm)
            De_z.append(Q * lam_z / (1e-3 * W * 25.6e-3))
            dPn.append(r["dP_norm"])
            dP_kpa.append(r["dP"] / 1e3)
            decomp_last = r
        return np.array(De_z), np.array(dPn), np.array(dP_kpa), decomp_last

    print("\n=== 4. FLUID 1 MODEL COMPARISON: SMOOTH 4:1 C, SMOOTH 1:4 E, SMOOTH 4:1:4 C-E ===")
    Qs_1_full = np.array([10., 20., 30., 40., 50., 60., 70., 80., 90., 100.])
    f1_curves = {}
    f1_scores = {}
    print(f"  {'Model':26s} | {'C_RMSE':>7s} {'C_bias':>7s} | {'E_RMSE':>7s} {'E_bias':>7s} | {'CE_RMSE%':>8s} | {'C(0.30)':>7s} {'C(0.89)':>7s} {'C(1.48)':>7s} | {'E(0.89)':>7s} {'E(1.33)':>7s}")
    print("  " + "-" * 124)
    for name, spec in f1_models.items():
        # Skip ultra-slow Python Giesekus on 10 pts? Actually run 500? Use Nx=320, Ny=41 for Giesekus speed check!
        nx_use, ny_use = (240, 31) if "Giesekus" in name else (480, 61)
        deC, yC, pC, dC = eval_curve(g_sC, Qs_1_full, spec, f1["lam_z"], Nx=nx_use, Ny=ny_use)
        deE, yE, pE, dE = eval_curve(g_sE, Qs_1_full, spec, f1["lam_z"], Nx=nx_use, Ny=ny_use)
        _, yCE, pCE, _ = eval_curve(g_sCE, Qs_1_full, spec, f1["lam_z"], Nx=nx_use, Ny=ny_use)
        sC = interp_rmse(f1C_x, f1C_y, deC, yC)
        sE = interp_rmse(f1E_xc, f1E_yc, deE, yE)
        # Smooth CE: compare dP(Q) relative to Carreau baseline (Hu Fig 4F flush vs Carreau!)
        exp_ce_norm = np.interp(Qs_1_full, f1CE_x, f1CE_y) / np.interp(Qs_1_full, f1CE_car_x, f1CE_car_y)
        ce_rmse_pct = float(100.0 * np.sqrt(np.mean((yCE - exp_ce_norm) ** 2)))
        f1_curves[name] = {
            "De_z": deC.tolist(), "C_norm": yC.tolist(), "C_kPa": pC.tolist(),
            "E_norm": yE.tolist(), "E_kPa": pE.tolist(), "CE_norm": yCE.tolist(), "CE_kPa": pCE.tolist(),
            "C_decomp_Q100": {k: float(dC[k]) for k in ("dP_solv", "dP_SS", "dP_NS_end", "dP_NS_bulk", "dP", "dP_ref")},
            "E_decomp_Q100": {k: float(dE[k]) for k in ("dP_solv", "dP_SS", "dP_NS_end", "dP_NS_bulk", "dP", "dP_ref")},
        }
        f1_scores[name] = {"C": sC, "E": sE, "CE_rmse_pct": ce_rmse_pct}
        print(f"  {name:26s} | {sC['rmse']:7.4f} {sC['bias']:+7.4f} | {sE['rmse']:7.4f} {sE['bias']:+7.4f} | {ce_rmse_pct:7.2f}% | "
              f"{yC[1]:7.3f} {yC[5]:7.3f} {yC[9]:7.3f} | {yE[5]:7.3f} {yE[8]:7.3f}")

    # Print experimental reference row!
    print("  " + "-" * 124)
    print(f"  {'EXPERIMENT (flush)':26s} |   0.000  +0.000 |   0.000  +0.000 |    0.00% | "
          f"{np.interp(0.296,f1C_x,f1C_y):7.3f} {np.interp(0.887,f1C_x,f1C_y):7.3f} {np.interp(1.478,f1C_x,f1C_y):7.3f} | "
          f"{np.interp(0.887,f1E_xc,f1E_yc):7.3f} {np.interp(1.330,f1E_xc,f1E_yc):7.3f}")
    print(f"  {'Hu COMSOL mFENE-CR(lam_z)':26s} | {interp_rmse(f1C_x,f1C_y,f1C_sim_lz_x,f1C_sim_lz_y)['rmse']:7.4f} "
          f"{interp_rmse(f1C_x,f1C_y,f1C_sim_lz_x,f1C_sim_lz_y)['bias']:+7.4f} |   (n/a)   (n/a) |    (n/a) | "
          f"{np.interp(0.296,f1C_sim_lz_x,f1C_sim_lz_y):7.3f} {np.interp(0.887,f1C_sim_lz_x,f1C_sim_lz_y):7.3f} {np.interp(1.478,f1C_sim_lz_x,f1C_sim_lz_y):7.3f} |")
    print(f"  {'Hu COMSOL mFENE-CR(lam_N1)':26s} | {interp_rmse(f1C_x,f1C_y,f1C_sim_lN_x,f1C_sim_lN_y)['rmse']:7.4f} "
          f"{interp_rmse(f1C_x,f1C_y,f1C_sim_lN_x,f1C_sim_lN_y)['bias']:+7.4f} |   (n/a)   (n/a) |    (n/a) | "
          f"{np.interp(0.296,f1C_sim_lN_x,f1C_sim_lN_y):7.3f} {np.interp(0.887,f1C_sim_lN_x,f1C_sim_lN_y):7.3f} {np.interp(1.478,f1C_sim_lN_x,f1C_sim_lN_y):7.3f} |")

    # ==========================================================================
    # 5. SECOND FLUID (1.27 MDa PIB) OUT-OF-SAMPLE VALIDATION (Fig 17B(ii)!)
    # ==========================================================================
    print("\n=== 5. FLUID 2 (1.27 MDa PIB) SMOOTH 4:1 CONTRACTION (out-of-sample test!) ===")
    e0_2 = f2["eta0"]
    f2_models = {
        "R1_mFENECR_lam_z": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": f2["lam_z"], "L": f2["L"]}], True, cp2, f2["eta_s"]),
        "R3_mFENECR_lam_N1": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": rfits["fluid2"]["lam_N1_lsq"], "L": f2["L"]}], True, cp2, f2["eta_s"]),
        "R4_mFENECR_lam_bar1_zimm": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": f2["chi"] * f2["lam_z"], "L": f2["L"]}], True, cp2, f2["eta_s"]),
        "R1_FENEP_lam_z": ("fene_p", [{"eta_p": f2["eta_p"], "lam": f2["lam_z"], "L": f2["L"]}], False, cp2, eq_es(e0_2, [f2["eta_p"]])),
        "R3_FENEP_lam_N1": ("fene_p", [{"eta_p": f2["eta_p"], "lam": rfits["fluid2"]["lam_N1_lsq"], "L": f2["L"]}], False, cp2, eq_es(e0_2, [f2["eta_p"]])),
        "M2_Prony_FENEP": ("fene_p", [{"eta_p": e, "lam": l, "L": f2["L"]} for e, l in zip(p2_2["ep"], p2_2["lam"])], False, cp2, eq_es(e0_2, p2_2["ep"])),
        "M3_Prony_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f2["L"]} for e, l in zip(p3_2["ep"], p3_2["lam"])], True, cp2, f2["eta_s"]),
        "M3_Prony_FENEP": ("fene_p", [{"eta_p": e, "lam": l, "L": f2["L"]} for e, l in zip(p3_2["ep"], p3_2["lam"])], False, cp2, eq_es(e0_2, p3_2["ep"])),
        "M4_Zimm_FENEP": ("fene_p", zimm_modes(f2["eta_p"], f2["lam_z"], 4, f2["L"]), False, cp2, eq_es(e0_2, [f2["eta_p"]])),
        "M4_Zimm_mFENECR": ("mfene_cr", zimm_modes(f2["eta_p"], f2["lam_z"], 4, f2["L"]), True, cp2, f2["eta_s"]),
    }
    Qs_2 = np.array([8.6, 17.3, 25.9, 34.6, 43.2, 51.8, 60.5, 69.1, 77.8])  # matches Fig 17B(ii) De_z grid
    f2_curves, f2_scores = {}, {}
    # Note exclude Q=8.6 (De_z=0.077, error bar +-0.29!) in clean RMSE too, print both!
    m2c = f2C_x > 0.12
    print(f"  {'Model':26s} | {'RMSE_all':>8s} {'RMSE_c':>7s} {'bias_c':>7s} | {'C(0.15)':>7s} {'C(0.39)':>7s} {'C(0.69)':>7s}")
    print("  " + "-" * 90)
    for name, spec in f2_models.items():
        de2, y2, p2, _ = eval_curve(g_sC, Qs_2, spec, f2["lam_z"], Nx=480, Ny=61)
        sa = interp_rmse(f2C_x, f2C_y, de2, y2)
        sc = interp_rmse(f2C_x[m2c], f2C_y[m2c], de2, y2)
        f2_curves[name] = {"De_z": de2.tolist(), "C_norm": y2.tolist(), "C_kPa": p2.tolist()}
        f2_scores[name] = {"all": sa, "clean": sc}
        print(f"  {name:26s} | {sa['rmse']:8.4f} {sc['rmse']:7.4f} {sc['bias']:+7.4f} | "
              f"{np.interp(0.154,de2,y2):7.3f} {np.interp(0.386,de2,y2):7.3f} {np.interp(0.694,de2,y2):7.3f}")
    print("  " + "-" * 90)
    print(f"  {'EXPERIMENT (flush)':26s} |    0.000   0.000  +0.000 | "
          f"{np.interp(0.154,f2C_x,f2C_y):7.3f} {np.interp(0.386,f2C_x,f2C_y):7.3f} {np.interp(0.694,f2C_x,f2C_y):7.3f}")
    print(f"  {'Hu COMSOL mFENE-CR(lam_z)':26s} | {interp_rmse(f2C_x,f2C_y,f2C_sim_x,f2C_sim_y)['rmse']:8.4f} "
          f"{interp_rmse(f2C_x[m2c],f2C_y[m2c],f2C_sim_x,f2C_sim_y)['rmse']:7.4f} "
          f"{interp_rmse(f2C_x[m2c],f2C_y[m2c],f2C_sim_x,f2C_sim_y)['bias']:+7.4f} | "
          f"{np.interp(0.154,f2C_sim_x,f2C_sim_y):7.3f} {np.interp(0.386,f2C_sim_x,f2C_sim_y):7.3f} {np.interp(0.694,f2C_sim_x,f2C_sim_y):7.3f}")

    # ==========================================================================
    # 6. TEST EFFECTIVE SCALAR-LAMBDA SELECTION RULE R5 & R6 (for completeness!)
    # ==========================================================================
    print("\n=== 6. RATE- & FLOW-TYPE-DEPENDENT SCALAR LAMBDA RULES (Fluid 1 & Fluid 2) ===")
    # Evaluate: (a) R5: scalar mFENE-CR with lambda_eff = Psi1(gdot_w,throat)/(2*eta_p)
    #           (b) R6: scalar mFENE-CR with coil-stretch blend: lam = lam_N1 + (lam_z - lam_N1) * sigma(Wi_ext)
    #               where Wi_ext = lam_z * epsdot_cl,max = lam_z * (3/2) * (Q/(W*l_c)) * (1/h - 1/H_en)
    #               (parameter-free critical threshold Wi_ext,c = 1/2!)
    g_p1, psi_p1, _ = load_csv("f1_Psi1.csv")
    mp1 = psi_p1 < 0.20
    g_p1, psi_p1 = g_p1[mp1], psi_p1[mp1]
    g_p2, psi_p2, _ = load_csv("f2_Psi1.csv")

    for tag, geom_c, Qs, fpar, cp, g_ps, psi_ps, fx, fy in [
        ("Fluid 1", g_sC, Qs_1_full, f1, cp1, g_p1, psi_p1, f1C_x, f1C_y),
        ("Fluid 2", g_sC, Qs_2, f2, cp2, g_p2, psi_p2, f2C_x[m2c], f2C_y[m2c]),
    ]:
        y_r5, y_r6, de_arr = [], [], []
        for Qml in Qs:
            Q = Qml * 1e-6 / 60.0
            gd_w = 6.0 * Q / (W * 1e-3 ** 2)
            # R5: local steady-shear lam_N1 at throat wall shear rate
            lam_r5 = float(np.interp(gd_w, g_ps, psi_ps) / (2.0 * fpar["eta_p"]))
            r5 = solve_channel(geom_c, Q, W, [{"eta_p": fpar["eta_p"], "lam": lam_r5, "L": fpar["L"]}],
                               "mfene_cr", eta_s_const=fpar["eta_s"], carreau_params=cp, Nx=400, Ny=51, ultra_dilute=True, duct_3d_baseline=True)
            eps_mean = 1.5 * (Q / W) * (1.0 / 1e-3 - 1.0 / 4e-3) / 25.6e-3
            Wi_ext = fpar["lam_z"] * eps_mean
            lam_N1_ref = fpar.get("lam_N1", rfits["fluid2"]["lam_N1_lsq"])
            w_cs = 1.0 / (1.0 + math.exp(-8.0 * (Wi_ext - 0.5)))  # sigmoid centered at exact coil-stretch Wi_ext = 0.5
            lam_r6 = lam_N1_ref + (fpar["lam_z"] - lam_N1_ref) * w_cs
            r6 = solve_channel(geom_c, Q, W, [{"eta_p": fpar["eta_p"], "lam": lam_r6, "L": fpar["L"]}],
                               "mfene_cr", eta_s_const=fpar["eta_s"], carreau_params=cp, Nx=400, Ny=51, ultra_dilute=True, duct_3d_baseline=True)
            de_arr.append(Q * fpar["lam_z"] / (1e-3 * W * 25.6e-3))
            y_r5.append(r5["dP_norm"])
            y_r6.append(r6["dP_norm"])
        s5 = interp_rmse(fx, fy, np.array(de_arr), np.array(y_r5))
        s6 = interp_rmse(fx, fy, np.array(de_arr), np.array(y_r6))
        print(f"  {tag} R5_lam_N1(gdot_w): RMSE={s5['rmse']:.4f}, bias={s5['bias']:+.4f} | "
              f"R6_CS_blend(Wi_ext=0.5): RMSE={s6['rmse']:.4f}, bias={s6['bias']:+.4f}")

    # Save all outputs
    out = {
        "carreau_check": {"Qs": Qs_1.tolist(), "f1_C_2d": car_2d_C, "f1_C_3d": car_3d_C, "f1_C_hu": hu_C.tolist(),
                          "f1_CE_3d": car_3d_CE, "f1_CE_hu": hu_CE.tolist()},
        "contour_sensitivity_Q60": contour_sens,
        "grid_convergence_Q100": conv_table,
        "f1_scores": f1_scores,
        "f1_curves": f1_curves,
        "f2_scores": f2_scores,
        "f2_curves": f2_curves,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON}")


if __name__ == "__main__":
    main()
