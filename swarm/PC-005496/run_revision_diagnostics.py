"""Standalone corroborating diagnostics for the PC-005496 revision.

Computes and saves data/revision_diagnostics.json without altering the baseline
smooth_results.json / abrupt_results.json predictions:
1. Continuum single-mode rheology minimax bounds over ALL single constant lambda > 0
   (fixed measured eta_p and free (eta_p, lambda)) for Fluid 1 and Fluid 2.
2. Continuum single-lambda smooth-channel sweeps across Fluid 1 (F1_sC, F1_sE, F1_sCE; 27 pts)
   and Fluid 2 (F2_sC; 8 pts), illustrating the opposing lambda pull between smooth
   expansion and contraction and showing why Prony-3 behaves near ~0.058 s on smooth F1.
3. Finer Q-continuation convergence check for Fluid 2 axisymmetric C-E Prony-3 at
   Q = 45, 50 ml/min (Wi_z = 48.8, 54.25), confirming the jump to 2.2271 is a converged
   sharp-corner discrete branch (rhs_rel = 2.04e-4, max_trA = 567.4 / 576 = 0.985 L^2)
   and evaluating the resulting 77-point converged score vs single-time lambda_N1.
4. Out-of-sample 11th-dataset check on data/f1_abruptCE_10p6_flush.csv (shorter throat
   l_c = 10.6 mm abrupt 4:1:4 planar C-E, 7 pre-instability points Q = 20..80 ml/min)
   plus paired point-level statistics (win rate, Wilcoxon test, paired bootstrap 95% CI)
   comparing lambda_N1 vs Prony-3 on the 59-, 57-, and 75-point identical-point sets.
"""
import json
import math
import os
import time
import numpy as np
from scipy.optimize import brentq
from scipy.stats import wilcoxon

from rheology_analysis import load_csv, fene_cr_shear, fene_cr_uniaxial_ext, maxwell_saos
from lubrication_solver import make_geometry, solve_channel
from stokes_2d_viscoelastic import Stokes2DSolver
from run_abrupt_experiments import build_axisym_CE_mesh, build_abrupt_CE_mesh
from run_unified_criterion import load_csv_err, avg_replicates_err, score_curve

DIR = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(DIR, "data")


def main():
    t0 = time.time()
    rf = json.load(open(os.path.join(DATA, "rheology_fits.json")))
    un = json.load(open(os.path.join(DATA, "unified_results.json")))
    f1 = rf["fluid1"]["params"]
    f2 = rf["fluid2"]["params"]
    cp1 = (f1["eta0"], f1["eta_inf"], f1["lam_ca"], f1["n"])
    cp2 = (f2["eta0"], 0.0, f2["lam_ca"], f2["n"])
    p3_2 = rf["fluid2"]["saos_models"]["prony_3"]
    W = 0.010
    dc = 1.75e-3
    ed_exp = 2.803

    # ------------------------------------------------------------------
    # 1. Continuum single-mode rheology minimax (Fluid 1 & Fluid 2)
    # ------------------------------------------------------------------
    w_gp1, gp1, _ = load_csv("f1_Gp.csv"); mg1 = w_gp1 < 300.0
    w_gpp1, gpp1, _ = load_csv("f1_Gpp.csv")
    gppp1 = gpp1 - rf["fluid1"]["eta_s_meas"] * w_gpp1
    mg1b = (gppp1 > 0.05) & (w_gpp1 < 300.0)
    g1, psi1, _ = load_csv("f1_Psi1.csv"); m1h = (psi1 < 0.20) & (g1 >= 80.0)
    g1h, p1h = g1[m1h], psi1[m1h]

    w_gp2, gp2, _ = load_csv("f2_Gp.csv"); mg2 = w_gp2 < 300.0
    w_gpp2, gpp2, _ = load_csv("f2_Gpp.csv"); mg2b = (w_gpp2 < 300.0) & (gpp2 > 0.05)
    g2, psi2, _ = load_csv("f2_Psi1.csv"); m2h = g2 >= 150.0
    g2h, p2h = g2[m2h], psi2[m2h]

    wi_100_f1 = float(brentq(
        lambda w: 3.0 * f1["eta_s"] + fene_cr_uniaxial_ext(np.array([w]), f1["eta_p"], 1.0, f1["L"])[0] - 100.0,
        0.45, 0.70,
    ))
    lams_f1 = np.geomspace(0.005, 1.0, 400)
    f1_saos, f1_psi1 = [], []
    for lk in lams_f1:
        gp_p, _ = maxwell_saos(w_gp1[mg1], [f1["eta_p"]], [lk])
        _, gppp_p = maxwell_saos(w_gpp1[mg1b], [f1["eta_p"]], [lk])
        f1_saos.append(float(np.sqrt(np.mean(np.concatenate([np.log10(gp_p / gp1[mg1]), np.log10(gppp_p / gppp1[mg1b])]) ** 2))))
        ps = fene_cr_shear(g1h, f1["eta_p"], lk, f1["L"])[2]
        f1_psi1.append(float(np.sqrt(np.mean(np.log10(ps / p1h) ** 2))))
    f1_saos = np.array(f1_saos)
    f1_psi1 = np.array(f1_psi1)
    f1_ed100 = wi_100_f1 / lams_f1
    f1_caber_log = np.abs(np.log10(f1_ed100 / ed_exp))
    w1_3 = np.maximum.reduce([f1_saos, f1_psi1, f1_caber_log])
    w1_pc = np.maximum(f1_psi1, f1_caber_log)
    i3 = int(np.argmin(w1_3))
    ipc = int(np.argmin(w1_pc))
    in_cab = np.abs(f1_ed100 - ed_exp) / ed_exp <= 0.25

    # 2D (eta_p, lam) global search for Fluid 1
    best_2d_3 = (999.0, {})
    best_2d_pc = (999.0, {})
    for ep in np.linspace(0.3, 1.3, 41):
        wi100 = float(brentq(
            lambda w: 3.0 * f1["eta_s"] + fene_cr_uniaxial_ext(np.array([w]), ep, 1.0, f1["L"])[0] - 100.0,
            0.40, 1.20,
        ))
        for lk in np.geomspace(0.01, 0.5, 120):
            gp_p, _ = maxwell_saos(w_gp1[mg1], [ep], [lk])
            _, gppp_p = maxwell_saos(w_gpp1[mg1b], [ep], [lk])
            se = float(np.sqrt(np.mean(np.concatenate([np.log10(gp_p / gp1[mg1]), np.log10(gppp_p / gppp1[mg1b])]) ** 2)))
            ps = fene_cr_shear(g1h, ep, lk, f1["L"])[2]
            pe = float(np.sqrt(np.mean(np.log10(ps / p1h) ** 2)))
            ce = float(abs(np.log10((wi100 / lk) / ed_exp)))
            if max(se, pe, ce) < best_2d_3[0]:
                best_2d_3 = (max(se, pe, ce), {"eta_p": float(ep), "lam": float(lk), "saos": se, "psi1": pe, "caber_log": ce, "ed100": float(wi100 / lk)})
            if max(pe, ce) < best_2d_pc[0]:
                best_2d_pc = (max(pe, ce), {"eta_p": float(ep), "lam": float(lk), "saos": se, "psi1": pe, "caber_log": ce, "ed100": float(wi100 / lk)})

    # Fluid 2 fixed eta_p=0.8 single-lambda minimax(SAOS, Psi1)
    lams_f2 = np.geomspace(0.002, 0.5, 400)
    f2_saos, f2_psi1 = [], []
    for lk in lams_f2:
        gp_p, _ = maxwell_saos(w_gp2[mg2], [f2["eta_p"]], [lk])
        _, gppp_p = maxwell_saos(w_gpp2[mg2b], [f2["eta_p"]], [lk])
        f2_saos.append(float(np.sqrt(np.mean(np.concatenate([np.log10(gp_p / gp2[mg2]), np.log10(gppp_p / gpp2[mg2b])]) ** 2))))
        ps = fene_cr_shear(g2h, f2["eta_p"], lk, f2["L"])[2]
        f2_psi1.append(float(np.sqrt(np.mean(np.log10(ps / p2h) ** 2))))
    f2_saos = np.array(f2_saos); f2_psi1 = np.array(f2_psi1)
    w2 = np.maximum(f2_saos, f2_psi1); i2 = int(np.argmin(w2))

    rheo_mm = {
        "f1_wi100": wi_100_f1,
        "f1_fixed_ep_minimax3": {
            "lam": float(lams_f1[i3]), "worst": float(w1_3[i3]),
            "saos": float(f1_saos[i3]), "psi1": float(f1_psi1[i3]),
            "caber_log": float(f1_caber_log[i3]), "ed100": float(f1_ed100[i3]),
        },
        "f1_fixed_ep_minimax_psi1_caber": {
            "lam": float(lams_f1[ipc]), "worst": float(w1_pc[ipc]),
            "saos": float(f1_saos[ipc]), "psi1": float(f1_psi1[ipc]),
            "caber_log": float(f1_caber_log[ipc]), "ed100": float(f1_ed100[ipc]),
        },
        "f1_caber_pm25_band": {
            "lam_min": float(lams_f1[in_cab][0]), "lam_max": float(lams_f1[in_cab][-1]),
            "min_saos": float(np.min(f1_saos[in_cab])), "min_psi1": float(np.min(f1_psi1[in_cab])),
        },
        "f1_free_ep_lam_minimax3": {"worst": float(best_2d_3[0]), **best_2d_3[1]},
        "f1_free_ep_lam_minimax_psi1_caber": {"worst": float(best_2d_pc[0]), **best_2d_pc[1]},
        "f2_fixed_ep_minimax2": {
            "lam": float(lams_f2[i2]), "worst": float(w2[i2]),
            "saos": float(f2_saos[i2]), "psi1": float(f2_psi1[i2]),
        },
    }
    print("=== 1. CONTINUUM SINGLE-MODE RHEOLOGY MINIMAX ===", flush=True)
    print("  F1 fixed eta_p minimax(3):", rheo_mm["f1_fixed_ep_minimax3"], flush=True)
    print("  F1 free (ep,lam) minimax(3):", rheo_mm["f1_free_ep_lam_minimax3"], flush=True)
    print("  F1 CaBER +-25% band:", rheo_mm["f1_caber_pm25_band"], flush=True)
    print("  F2 fixed eta_p minimax(2):", rheo_mm["f2_fixed_ep_minimax2"], flush=True)

    # ------------------------------------------------------------------
    # 2. Continuum single-lambda smooth-channel sweeps (F1 & F2)
    # ------------------------------------------------------------------
    g_sC = make_geometry("smooth_C", H_en=4e-3, h=1e-3, H_ex=1e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)
    g_sE = make_geometry("smooth_E", H_en=1e-3, h=1e-3, H_ex=4e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)
    g_sCE = make_geometry("smooth_CE", H_en=4e-3, h=1e-3, H_ex=4e-3, l_c=55.6e-3, l_con=4.4e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)

    f1C_x, f1C_y, f1C_e = load_csv_err("f1_smoothC_norm_flush.csv")
    f1E_x, f1E_y, f1E_e = avg_replicates_err(*load_csv_err("f1_smoothE_norm_flush.csv"), x_tol=0.02)
    mE = f1E_x > 0.20; f1E_x, f1E_y, f1E_e = f1E_x[mE], f1E_y[mE], f1E_e[mE]
    f1CE_qx, f1CE_dy, _ = load_csv_err("f1_smoothCE_dP_flush.csv")
    mCE = np.abs(f1CE_qx - np.round(f1CE_qx / 10.0) * 10.0) < 0.5
    f1CE_qx, f1CE_dy = f1CE_qx[mCE], f1CE_dy[mCE]
    f1CE_de = np.where(f1CE_qx > 95.0, 4.813, 1.258)
    f1CE_cx, f1CE_cy, _ = load_csv_err("f1_smoothCE_carreau.csv")
    f1CE_ci = np.interp(f1CE_qx, f1CE_cx, f1CE_cy)
    f1CE_x = f1CE_qx * 1e-6 / 60.0 * f1["lam_z"] / (1e-3 * W * 25.6e-3)
    f1CE_y = f1CE_dy / f1CE_ci
    f1CE_e = np.maximum(f1CE_de / f1CE_ci, 0.015)

    Qs1 = np.arange(10., 101., 10.)
    De1 = Qs1 * 1e-6 / 60.0 * f1["lam_z"] / (1e-3 * W * 25.6e-3)
    smooth_f1_sweep = []
    print("\n=== 2. SMOOTH-CHANNEL SINGLE-LAMBDA SWEEP ===", flush=True)
    for lk in [0.010, 0.015, 0.0228, 0.030, 0.043, 0.055, 0.0749, 0.110, 0.150, 0.227]:
        m = [{"eta_p": f1["eta_p"], "lam": lk, "L": f1["L"]}]
        yC = [solve_channel(g_sC, Q * 1e-6 / 60., W, m, "mfene_cr", eta_s_const=f1["eta_s"], carreau_params=cp1, Nx=320, Ny=41, ultra_dilute=True, duct_3d_baseline=True)["dP_norm"] for Q in Qs1]
        yE = [solve_channel(g_sE, Q * 1e-6 / 60., W, m, "mfene_cr", eta_s_const=f1["eta_s"], carreau_params=cp1, Nx=320, Ny=41, ultra_dilute=True, duct_3d_baseline=True)["dP_norm"] for Q in Qs1]
        yCE = [solve_channel(g_sCE, Q * 1e-6 / 60., W, m, "mfene_cr", eta_s_const=f1["eta_s"], carreau_params=cp1, Nx=360, Ny=41, ultra_dilute=True, duct_3d_baseline=True)["dP_norm"] for Q in Qs1]
        sC = score_curve(f1C_x, f1C_y, f1C_e, De1, yC)
        sE = score_curve(f1E_x, f1E_y, f1E_e, De1, yE)
        sCE = score_curve(f1CE_x, f1CE_y, f1CE_e, De1, yCE)
        pool = float((sC["chi2_red"] * 9 + sE["chi2_red"] * 8 + sCE["chi2_red"] * 10) / 27.0)
        row = {"lam": lk, "F1_sC_chi2": sC["chi2_red"], "F1_sC_rmse": sC["rmse"],
               "F1_sE_chi2": sE["chi2_red"], "F1_sE_rmse": sE["rmse"],
               "F1_sCE_chi2": sCE["chi2_red"], "F1_sCE_rmse": sCE["rmse"], "pooled_27": pool}
        smooth_f1_sweep.append(row)
        print(f"  F1 lam={lk:.4f}: sC={sC['chi2_red']:.2f}, sE={sE['chi2_red']:.2f}, sCE={sCE['chi2_red']:.2f}, pool27={pool:.2f}", flush=True)

    f2C_x, f2C_y, f2C_e = load_csv_err("f2_smoothC_norm_flush.csv")
    m2c = f2C_x > 0.12; f2C_x, f2C_y, f2C_e = f2C_x[m2c], f2C_y[m2c], f2C_e[m2c]
    Qs2 = np.array([8.6, 17.3, 25.9, 34.6, 43.2, 51.8, 60.5, 69.1, 77.8])
    De2 = Qs2 * 1e-6 / 60.0 * f2["lam_z"] / (1e-3 * W * 25.6e-3)
    smooth_f2_sweep = []
    for lk in [0.0082, 0.015, 0.025, 0.0452, 0.075, 0.137]:
        m = [{"eta_p": f2["eta_p"], "lam": lk, "L": f2["L"]}]
        y2 = [solve_channel(g_sC, Q * 1e-6 / 60., W, m, "mfene_cr", eta_s_const=f2["eta_s"], carreau_params=cp2, Nx=320, Ny=41, ultra_dilute=True, duct_3d_baseline=True)["dP_norm"] for Q in Qs2]
        sc = score_curve(f2C_x, f2C_y, f2C_e, De2, y2)
        smooth_f2_sweep.append({"lam": lk, "F2_sC_chi2": sc["chi2_red"], "F2_sC_rmse": sc["rmse"], "F2_sC_bias": sc["bias"]})
        print(f"  F2 lam={lk:.4f}: sC={sc['chi2_red']:.2f} (RMSE={sc['rmse']:.4f})", flush=True)

    # ------------------------------------------------------------------
    # 3. Finer Q-continuation diagnostic on F2_ax Prony-3 (Q=45, 50)
    # ------------------------------------------------------------------
    print("\n=== 3. F2_ax PRONY-3 CONTINUATION DIAGNOSTIC (Q=10..40->45->50) ===", flush=True)
    xf, yf, hf, xs1, xs2 = build_axisym_CE_mesh(nx=78, ny=24)
    sol = Stokes2DSolver(xf, yf, hf, axisym=True, eta_ref=f2["eta0"])
    mlist = [{"eta_p": e, "lam": l, "L": f2["L"]} for e, l in zip(p3_2["ep"], p3_2["lam"])]
    pp = up = vp = prp = None
    cont_rows = []
    for Qml in [10., 20., 30., 40., 45., 50.]:
        Q = Qml * 1e-6 / 60.0
        edv = 25.0 if Qml >= 45.0 else 15.0
        ms = 5000 if Qml >= 45.0 else 3000
        r = sol.solve_viscoelastic(Q, 1.0, mlist, "mfene_cr", xs1, xs2, carreau_params=cp2,
                                   eta_s_const=f2["eta_s"], eta_devss=edv, dt_cfl=0.25 if Qml >= 45.0 else 0.30,
                                   max_steps=ms, tol=5e-4, stokes_every=2, relax_stokes=0.50, stress_relax=0.50,
                                   psi_init=pp, u_init=up, v_init=vp, p_init=prp)
        pp, up, vp, prp = r["psi"], r["u"], r["v"], r["p"]
        wiz = 8.0 * Q * f2["lam_z"] / (math.pi * dc ** 3)
        cont_rows.append({"Q_ml_min": Qml, "Wi_z": float(wiz), "dP_norm": float(r["dP_norm"]),
                          "rhs_rel": float(r["rhs_rel"]), "max_trA": float(r["max_trA"]), "steps": int(r["steps"])})
        print(f"  Q={Qml:4.1f} (Wi_z={wiz:5.2f}): dP_norm={r['dP_norm']:.4f}, rhs={r['rhs_rel']:.2e}, max_trA={r['max_trA']:.1f}, steps={r['steps']}", flush=True)

    f17E_x, f17E_y, f17E_e = load_csv_err("f2_axisymCE_norm_rec.csv")
    m17E = f17E_x <= 58.0; f17E_x, f17E_y, f17E_e = f17E_x[m17E], f17E_y[m17E], f17E_e[m17E]
    me = (f17E_x >= cont_rows[0]["Wi_z"] - 1e-6) & (f17E_x <= cont_rows[-1]["Wi_z"] + 1e-6)
    xm5 = [cont_rows[i]["Wi_z"] for i in (0, 1, 2, 3, 5)]
    ym5 = [cont_rows[i]["dP_norm"] for i in (0, 1, 2, 3, 5)]
    xm6 = [row["Wi_z"] for row in cont_rows]
    ym6 = [row["dP_norm"] for row in cont_rows]
    sc5 = score_curve(f17E_x[me], f17E_y[me], f17E_e[me], xm5, ym5)
    sc6 = score_curve(f17E_x[me], f17E_y[me], f17E_e[me], xm6, ym6)
    p3_68_sum = un["shared_pairwise_lN1_Prony3_68pts_no_F2ax"]["models"]["Prony3_mFENECR"]["pooled_chi2_red"] * 68.0
    pool77_5pt = float((p3_68_sum + 9.0 * sc5["chi2_red"]) / 77.0)
    pool77_6pt = float((p3_68_sum + 9.0 * sc6["chi2_red"]) / 77.0)
    lN_77_pool = float(un["grand_converged_only"]["mFENECR_lam_N1"]["pooled_chi2_red"])
    print(f"  77-pt converged pooled chi2: Prony-3(5pt)={pool77_5pt:.2f}, Prony-3(6pt incl Q45)={pool77_6pt:.2f} vs lam_N1={lN_77_pool:.2f}", flush=True)

    # ------------------------------------------------------------------
    # 4. Out-of-sample 11th-dataset check: F1 abrupt 4:1:4 planar C-E (l_c = 10.6 mm)
    # ------------------------------------------------------------------
    print("\n=== 4. OUT-OF-SAMPLE 11TH DATASET: F1 ABRUPT 4:1:4 C-E (l_c = 10.6 mm, Q=20..80) ===", flush=True)
    p3_1 = rf["fluid1"]["saos_models"]["prony_3"]
    xf10, yf10, hf10, xs1_10, xs2_10 = build_abrupt_CE_mesh(10.6e-3, 9.7e-3, 9.7e-3, nx=68, ny=20)
    sol10 = Stokes2DSolver(xf10, yf10, hf10, axisym=False, eta_ref=f1["eta0"])
    x10, y10, e10 = load_csv_err("f1_abruptCE_10p6_flush.csv")
    m10 = x10 <= 2.90
    models10 = {
        "mFENECR_lam_z":    ([{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}], 25.0),
        "mFENECR_lam_bar1": ([{"eta_p": f1["eta_p"], "lam": f1["chi"] * f1["lam_z"], "L": f1["L"]}], 15.0),
        "mFENECR_lam_N1":   ([{"eta_p": f1["eta_p"], "lam": f1["lam_N1"], "L": f1["L"]}], 10.0),
        "Prony3_mFENECR":   ([{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(p3_1["ep"], p3_1["lam"])], 20.0),
    }
    ab10 = {}
    for nm, (ml, edv) in models10.items():
        xs, dpns, rhss, trs = [], [], [], []
        pp = up = vp = prp = None
        for Qml in [20., 40., 60., 80.]:
            Q = Qml * 1e-6 / 60.0
            r = sol10.solve_viscoelastic(Q, W, ml, "mfene_cr", xs1_10, xs2_10, carreau_params=cp1,
                                         eta_s_const=f1["eta_s"], eta_devss=edv, dt_cfl=0.35, max_steps=3000,
                                         tol=5e-4, stokes_every=2, relax_stokes=0.6, stress_relax=0.6,
                                         psi_init=pp, u_init=up, v_init=vp, p_init=prp)
            pp, up, vp, prp = r["psi"], r["u"], r["v"], r["p"]
            xs.append(float(Q * f1["lam_z"] / (1e-3 * W * 10.6e-3)))
            dpns.append(float(r["dP_norm"]))
            rhss.append(float(r["rhs_rel"]))
            trs.append(float(r["max_trA"]))
        sc10 = score_curve(x10[m10], y10[m10], e10[m10], xs, dpns)
        ab10[nm] = {"De_z": xs, "dP_norm": dpns, "rhs_rel": rhss, "max_trA": trs, "score": sc10}
        print(f"  {nm:18s}: dP={[round(v,3) for v in dpns]}, rhs_max={max(rhss):.1e}, chi2={sc10['chi2_red']:.2f}, RMSE={sc10['rmse']:.3f}", flush=True)

    # Combined 66-pt (59+7) and 64-pt (57+7, no F2_ax) pools
    sh59 = un["shared_4model_59pts"]["models"]
    sh57 = un["shared_4model_57pts_no_F2ax"]["models"]
    pool66 = {m: float((59.0 * sh59[m]["pooled_chi2_red"] + 7.0 * ab10[m]["score"]["chi2_red"]) / 66.0) for m in models10}
    pool64 = {m: float((57.0 * sh57[m]["pooled_chi2_red"] + 7.0 * ab10[m]["score"]["chi2_red"]) / 64.0) for m in models10}
    print(f"  With 11th dataset pooled (66 pts): " + ", ".join(f"{m}={pool66[m]:.2f}" for m in models10), flush=True)
    print(f"  With 11th dataset excl F2_ax (64 pts): " + ", ".join(f"{m}={pool64[m]:.2f}" for m in models10), flush=True)

    # ------------------------------------------------------------------
    # 5. Paired point-level statistics (lam_N1 vs Prony-3)
    # ------------------------------------------------------------------
    f5_x, f5_y, f5_e = avg_replicates_err(*load_csv_err("f1_abruptC_norm_flush.csv"), x_tol=1.0)
    f6A_xr, f6A_yr, f6A_er = load_csv_err("f1_abruptCE_25p6_flush.csv")
    m6L = f6A_er > 0
    f6A_x, f6A_y, f6A_e = avg_replicates_err(f6A_xr[m6L], f6A_yr[m6L], f6A_er[m6L], x_tol=0.05)
    m6A = f6A_x <= 1.25; f6A_x, f6A_y, f6A_e = f6A_x[m6A], f6A_y[m6A], f6A_e[m6A]
    f6G_x, f6G_y, f6G_e = avg_replicates_err(*load_csv_err("f1_axisymCE_norm_rec.csv"), x_tol=1.0)
    m6G = f6G_x <= 38.0; f6G_x, f6G_y, f6G_e = f6G_x[m6G], f6G_y[m6G], f6G_e[m6G]
    f17C_x, f17C_y, f17C_e = load_csv_err("f2_abruptC_norm_flush.csv")
    f17D_x, f17D_y, f17D_e = load_csv_err("f2_abruptCE_norm_flush.csv")
    ds_exp_map = {
        "F1_sC": (f1C_x, f1C_y, f1C_e), "F1_sE": (f1E_x, f1E_y, f1E_e), "F1_sCE": (f1CE_x, f1CE_y, f1CE_e),
        "F1_aC": (f5_x, f5_y, f5_e), "F1_aCE": (f6A_x, f6A_y, f6A_e), "F1_ax": (f6G_x, f6G_y, f6G_e),
        "F2_sC": (f2C_x, f2C_y, f2C_e), "F2_aC": (f17C_x, f17C_y, f17C_e), "F2_aCE": (f17D_x, f17D_y, f17D_e), "F2_ax": (f17E_x, f17E_y, f17E_e),
    }

    def paired_stats(tbl_key, ds_list):
        tbl = un[tbl_key]["models"]
        za, zb = [], []
        for k in ds_list:
            xe, ye, ee = ds_exp_map[k]
            n_sub = tbl["mFENECR_lam_N1"]["datasets"][k]["n"]
            ym0 = np.array(tbl["mFENECR_lam_N1"]["datasets"][k]["y_mod_at_exp"])
            ym1 = np.array(tbl["Prony3_mFENECR"]["datasets"][k]["y_mod_at_exp"])
            c0 = tbl["mFENECR_lam_N1"]["datasets"][k]["chi2_red"]
            sl = slice(0, len(xe))
            if n_sub != len(xe):
                for i0 in range(len(xe) - n_sub + 1):
                    s_try = slice(i0, i0 + n_sub)
                    if abs(float(np.mean(((ym0 - ye[s_try]) / np.maximum(ee[s_try], 0.015)) ** 2)) - c0) < 1e-9:
                        sl = s_try; break
            sig = np.maximum(ee[sl], 0.015)
            za.extend((((ym0 - ye[sl]) / sig) ** 2).tolist())
            zb.extend((((ym1 - ye[sl]) / sig) ** 2).tolist())
        za, zb = np.array(za), np.array(zb)
        diff = zb - za
        rng = np.random.default_rng(42)
        boot = np.mean(diff[rng.integers(0, len(diff), size=(10000, len(diff)))], axis=1)
        lo, hi = np.percentile(boot, [2.5, 97.5])
        _, pval = wilcoxon(diff)
        return {"n_pts": int(len(za)), "lam_N1_closer": int(np.sum(za < zb)),
                "mean_diff_P3_minus_lN1": float(np.mean(diff)),
                "boot95_ci": [float(lo), float(hi)], "wilcoxon_p": float(pval)}

    pstats = {
        "shared_59pts": paired_stats("shared_4model_59pts", ["F1_sC","F1_sE","F1_sCE","F1_aC","F1_aCE","F2_sC","F2_aC","F2_aCE","F2_ax"]),
        "shared_57pts_no_F2ax": paired_stats("shared_4model_57pts_no_F2ax", ["F1_sC","F1_sE","F1_sCE","F1_aC","F1_aCE","F2_sC","F2_aC","F2_aCE"]),
        "pairwise_75pts": paired_stats("shared_pairwise_lN1_Prony3_75pts", ["F1_sC","F1_sE","F1_sCE","F1_aC","F1_aCE","F1_ax","F2_sC","F2_aC","F2_aCE","F2_ax"]),
    }
    print("\n=== 5. PAIRED POINT-LEVEL STATS (lam_N1 vs Prony-3) ===", flush=True)
    for k, v in pstats.items():
        print(f"  {k:22s}: lam_N1 closer on {v['lam_N1_closer']}/{v['n_pts']} pts, diff={v['mean_diff_P3_minus_lN1']:+.2f} CI=[{v['boot95_ci'][0]:+.2f},{v['boot95_ci'][1]:+.2f}], p={v['wilcoxon_p']:.4f}", flush=True)

    out = {
        "rheology_minimax_continuum": rheo_mm,
        "smooth_f1_single_lambda_sweep": smooth_f1_sweep,
        "smooth_f2_single_lambda_sweep": smooth_f2_sweep,
        "f2_ax_prony3_continuation": {
            "runs": cont_rows,
            "f2_ax_chi2_5pt_grid": sc5["chi2_red"],
            "f2_ax_chi2_6pt_grid": sc6["chi2_red"],
            "pooled_77pt_prony3_5pt": pool77_5pt,
            "pooled_77pt_prony3_6pt": pool77_6pt,
            "pooled_77pt_lam_N1": lN_77_pool,
        },
        "f1_abruptCE_10p6_out_of_sample": {"models": ab10, "pooled_66pt_with_59": pool66, "pooled_64pt_with_57_no_F2ax": pool64},
        "paired_point_stats_lN1_vs_Prony3": pstats,
        "elapsed_s": float(time.time() - t0),
    }
    with open(os.path.join(DATA, "revision_diagnostics.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved data/revision_diagnostics.json in {out['elapsed_s']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
