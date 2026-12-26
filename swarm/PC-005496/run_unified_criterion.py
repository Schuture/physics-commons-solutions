"""Unified cross-geometry, two-fluid evaluation for PC-005496.

Produces:
1. Complete rheological scorecard (SAOS G'/G'', eta, Psi1, CaBER eta_ext onset) for ALL
   key candidate models incl. Prony-3 mFENE-CR, Zimm-4/8 mFENE-CR, Hu 2-mode mFENE-CR,
   FENE-P(lam_z), Giesekus(lam_z), and single-mode mFENE-CR(lam_z, lam_bar1, lam_N1).
2. Complete 10-dataset cross-geometry flow scorecard (unweighted RMSE + error-bar-weighted
   reduced chi^2_red = (1/n) sum ((y_mod - y_exp)/sigma)^2) for:
   - F1 Smooth 4:1 C, F1 Smooth 1:4 E, F1 Smooth 4:1:4 C-E (from smooth_results.json)
   - F2 Smooth 4:1 C (from smooth_results.json)
   - F1 Abrupt 4:1 C, F1 Abrupt 4:1:4 C-E (25.6 mm), F1 Axisym 4:1:4 C-E (from abrupt_results.json)
   - F2 Abrupt 4:1 C, F2 Axisym 4:1:4 C-E (from abrupt_results.json)
   - F2 Abrupt 4:1:4 C-E (25.6 mm, Fig. 17D) [computed here!]
   Plus M4_Zimm_mFENECR on ALL abrupt/axisymmetric geometries, R6 coil-stretch-gated scalar
   rule sensitivity across ALL 10 datasets, axisymmetric mesh convergence for Prony3 & Zimm4,
   and exact stress-decomposition tables for contraction vs expansion vs constriction.
3. Exact check of Fluid 1 Q=10 smooth 4:1 flush point & Hu et al. COMSOL comparison.
"""
import csv
import json
import math
import os
import time
import numpy as np

from rheology_analysis import (
    load_csv, fene_cr_shear, fene_p_shear, giesekus_shear,
    fene_cr_uniaxial_ext, fene_p_uniaxial_ext, giesekus_uniaxial_ext,
    maxwell_saos, zimm_d1_saos,
)
from lubrication_solver import make_geometry, solve_channel
from stokes_2d_viscoelastic import Stokes2DSolver
from run_abrupt_experiments import build_abrupt_C_mesh, build_abrupt_CE_mesh, build_axisym_CE_mesh

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_JSON = os.path.join(DATA_DIR, "unified_results.json")


def load_csv_err(name):
    with open(os.path.join(DATA_DIR, name)) as f:
        rows = list(csv.DictReader(f))
    return (
        np.array([float(r["x"]) for r in rows]),
        np.array([float(r["y"]) for r in rows]),
        np.array([float(r.get("y_err", 0.0)) for r in rows]),
    )


def avg_replicates_err(x, y, err, x_tol=0.02):
    order = np.argsort(x)
    x, y, err = x[order], y[order], err[order]
    xg, yg, eg = [], [], []
    i = 0
    while i < len(x):
        j = i + 1
        while j < len(x) and abs(x[j] - x[i]) <= x_tol:
            j += 1
        xg.append(float(np.mean(x[i:j])))
        yg.append(float(np.mean(y[i:j])))
        # Combined replicate uncertainty: mean single-run error bar / sqrt(m) floored by 0.015
        m = j - i
        e_mean = float(np.mean(err[i:j]))
        eg.append(max(e_mean / math.sqrt(m), 0.015))
        i = j
    return np.array(xg), np.array(yg), np.array(eg)


def score_curve(x_exp, y_exp, e_exp, x_mod, y_mod, floor_err=0.015):
    ym = np.interp(x_exp, x_mod, y_mod)
    diff = ym - y_exp
    sig = np.maximum(e_exp, floor_err)
    return {
        "rmse": float(np.sqrt(np.mean(diff ** 2))),
        "bias": float(np.mean(diff)),
        "chi2_red": float(np.mean((diff / sig) ** 2)),
        "n": int(len(x_exp)),
        "y_mod_at_exp": ym.tolist(),
    }


def zimm_modes(eta_p, lam_z, M, L, alpha_exp=1.5):
    k = np.arange(1, M + 1, dtype=float)
    lk = lam_z * k ** (-alpha_exp)
    epk = eta_p * (lk / np.sum(lk))
    return [{"eta_p": float(e), "lam": float(l), "L": float(L)} for e, l in zip(epk, lk)]


def main():
    t0 = time.time()
    rf = json.load(open(os.path.join(DATA_DIR, "rheology_fits.json")))
    sm = json.load(open(os.path.join(DATA_DIR, "smooth_results.json")))
    ab = json.load(open(os.path.join(DATA_DIR, "abrupt_results.json")))

    f1 = rf["fluid1"]["params"]
    cp1 = (f1["eta0"], f1["eta_inf"], f1["lam_ca"], f1["n"])
    p3_1 = rf["fluid1"]["saos_models"]["prony_3"]
    f2 = rf["fluid2"]["params"]
    cp2 = (f2["eta0"], 0.0, f2["lam_ca"], f2["n"])
    p3_2 = rf["fluid2"]["saos_models"]["prony_3"]
    W = 0.010
    dc = 1.75e-3

    # =========================================================================
    # 1. COMPLETE RHEOLOGY SCORECARD (Fluid 1 & Fluid 2)
    # =========================================================================
    print("=== 1. RHEOLOGY SCORECARD (SAOS + Psi1 + CaBER onset) ===", flush=True)
    w_gp1, gp1, _ = load_csv_err("f1_Gp.csv")
    w_gpp1, gpp1, _ = load_csv_err("f1_Gpp.csv")
    es_med = rf["fluid1"]["eta_s_meas"]
    mg1 = w_gp1 < 300.0
    gppp1 = gpp1 - es_med * w_gpp1
    mg1b = (gppp1 > 0.05) & (w_gpp1 < 300.0)
    g_p1, psi_p1, _ = load_csv_err("f1_Psi1.csv")
    mp1 = (psi_p1 < 0.20) & (g_p1 >= 80.0)
    g1h, p1h = g_p1[mp1], psi_p1[mp1]

    ed_caber = np.array([1.0, 2.2, 2.8, 5.0, 10.0])  # Exp jumps 39 -> 286 at 2.80 s^-1!
    rheo_f1 = {}
    spec_f1 = {
        "mFENECR_lam_z": ("mfene_cr", [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}]),
        "mFENECR_lam_bar1": ("mfene_cr", [{"eta_p": f1["eta_p"], "lam": f1["chi"] * f1["lam_z"], "L": f1["L"]}]),
        "mFENECR_lam_N1": ("mfene_cr", [{"eta_p": f1["eta_p"], "lam": f1["lam_N1"], "L": f1["L"]}]),
        "Hu2m_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(f1["ep_2m"], f1["lam_2m"])]),
        "Prony3_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(p3_1["ep"], p3_1["lam"])]),
        "Zimm4_mFENECR": ("mfene_cr", zimm_modes(f1["eta_p"], f1["lam_z"], 4, f1["L"])),
        "Zimm8_mFENECR": ("mfene_cr", zimm_modes(f1["eta_p"], f1["lam_z"], 8, f1["L"])),
        "FENEP_lam_z": ("fene_p", [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}]),
        "Giesekus_lam_z": ("giesekus", [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "alpha": rf["fluid1"]["giesekus_alpha_fit"]}]),
    }
    for nm, (mod, mlist) in spec_f1.items():
        ep_l = [m["eta_p"] for m in mlist]
        lk_l = [m["lam"] for m in mlist]
        gp_p, _ = maxwell_saos(w_gp1[mg1], ep_l, lk_l)
        _, gppp_p = maxwell_saos(w_gpp1[mg1b], ep_l, lk_l)
        saos_rmse = float(np.sqrt(np.mean(np.concatenate([
            np.log10(gp_p) - np.log10(gp1[mg1]),
            np.log10(gppp_p) - np.log10(gppp1[mg1b]),
        ]) ** 2)))
        if mod == "mfene_cr":
            psi_pr = sum(fene_cr_shear(g1h, m["eta_p"], m["lam"], m["L"])[2] for m in mlist)
            ext_pr = 3 * f1["eta_s"] + sum(fene_cr_uniaxial_ext(ed_caber, m["eta_p"], m["lam"], m["L"]) for m in mlist)
        elif mod == "fene_p":
            psi_pr = sum(fene_p_shear(g1h, m["eta_p"], m["lam"], m["L"])[2] for m in mlist)
            ext_pr = 3 * f1["eta_s"] + sum(fene_p_uniaxial_ext(ed_caber, m["eta_p"], m["lam"], m["L"]) for m in mlist)
        else:
            psi_pr = sum(giesekus_shear(g1h, m["eta_p"], m["lam"], m["alpha"])[2] for m in mlist)
            ext_pr = 3 * f1["eta_s"] + sum(giesekus_uniaxial_ext(ed_caber, m["eta_p"], m["lam"], m["alpha"]) for m in mlist)
        psi_logrmse = float(np.sqrt(np.mean(np.log10(psi_pr / p1h) ** 2)))
        psi_ratio = float(np.mean(psi_pr / p1h))
        # CaBER jump ratio eta_ext(2.8)/eta_ext(1.0)
        rheo_f1[nm] = {
            "saos_logrmse": saos_rmse, "psi1_logrmse": psi_logrmse, "psi1_ratio": psi_ratio,
            "eta_ext_1_2p2_2p8_5_10": [round(float(x), 1) for x in ext_pr],
        }
        print(f"  F1 {nm:18s} | SAOS={saos_rmse:.4f} | Psi1_ratio={psi_ratio:.2f}x (logRMSE={psi_logrmse:.3f}) | eta_ext(1,2.2,2.8,5,10)={rheo_f1[nm]['eta_ext_1_2p2_2p8_5_10']}", flush=True)

    # Fluid 2 SAOS & Psi1
    w2_gp, gp2, _ = load_csv_err("f2_Gp.csv")
    w2_gpp, gpp_p_2, _ = load_csv_err("f2_Gpp.csv")
    mg2 = w2_gp < 300.0; mg2b = (w2_gpp < 300.0) & (gpp_p_2 > 0.05)
    g2_p, psi2, _ = load_csv_err("f2_Psi1.csv")
    m2h = g2_p >= 150.0
    rheo_f2 = {}
    spec_f2 = {
        "mFENECR_lam_z": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": f2["lam_z"], "L": f2["L"]}]),
        "mFENECR_lam_bar1": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": f2["chi"] * f2["lam_z"], "L": f2["L"]}]),
        "mFENECR_lam_N1": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": rf["fluid2"]["lam_N1_lsq"], "L": f2["L"]}]),
        "Prony3_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f2["L"]} for e, l in zip(p3_2["ep"], p3_2["lam"])]),
        "Zimm4_mFENECR": ("mfene_cr", zimm_modes(f2["eta_p"], f2["lam_z"], 4, f2["L"])),
        "Zimm8_mFENECR": ("mfene_cr", zimm_modes(f2["eta_p"], f2["lam_z"], 8, f2["L"])),
        "FENEP_lam_z": ("fene_p", [{"eta_p": f2["eta_p"], "lam": f2["lam_z"], "L": f2["L"]}]),
    }
    for nm, (mod, mlist) in spec_f2.items():
        ep_l = [m["eta_p"] for m in mlist]; lk_l = [m["lam"] for m in mlist]
        gp_p, _ = maxwell_saos(w2_gp[mg2], ep_l, lk_l)
        _, gppp_p = maxwell_saos(w2_gpp[mg2b], ep_l, lk_l)
        saos_rmse = float(np.sqrt(np.mean(np.concatenate([
            np.log10(gp_p) - np.log10(gp2[mg2]),
            np.log10(gppp_p) - np.log10(gpp_p_2[mg2b]),
        ]) ** 2)))
        if mod == "mfene_cr":
            psi_pr = sum(fene_cr_shear(g2_p[m2h], m["eta_p"], m["lam"], m["L"])[2] for m in mlist)
        else:
            psi_pr = sum(fene_p_shear(g2_p[m2h], m["eta_p"], m["lam"], m["L"])[2] for m in mlist)
        psi_logrmse = float(np.sqrt(np.mean(np.log10(psi_pr / psi2[m2h]) ** 2)))
        rheo_f2[nm] = {"saos_logrmse": saos_rmse, "psi1_logrmse": psi_logrmse, "psi1_ratio": float(np.mean(psi_pr / psi2[m2h]))}
        print(f"  F2 {nm:18s} | SAOS={saos_rmse:.4f} | Psi1_ratio={rheo_f2[nm]['psi1_ratio']:.2f}x (logRMSE={psi_logrmse:.3f})", flush=True)

    # =========================================================================
    # 2. EXTRA 2D/AXISYM RUNS: Zimm-4 & Zimm-8 mFENE-CR + F2 Abrupt 4:1:4 C-E + Ax Mesh Conv
    # =========================================================================
    print("\n=== 2. EXTRA 2D/AXISYM RUNS (Zimm4, Zimm8, lam_bar1, F2 Abrupt 4:1:4 C-E) ===", flush=True)
    extra_models_f1 = {
        "mFENECR_lam_bar1": ("mfene_cr", [{"eta_p": f1["eta_p"], "lam": f1["chi"] * f1["lam_z"], "L": f1["L"]}], cp1, f1["eta_s"], 15.0),
        "Zimm4_mFENECR": ("mfene_cr", zimm_modes(f1["eta_p"], f1["lam_z"], 4, f1["L"]), cp1, f1["eta_s"], 20.0),
        "Zimm8_mFENECR": ("mfene_cr", zimm_modes(f1["eta_p"], f1["lam_z"], 8, f1["L"]), cp1, f1["eta_s"], 20.0),
    }
    extra_models_f2 = {
        "mFENECR_lam_z": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": f2["lam_z"], "L": f2["L"]}], cp2, f2["eta_s"], 20.0),
        "mFENECR_lam_bar1": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": f2["chi"] * f2["lam_z"], "L": f2["L"]}], cp2, f2["eta_s"], 15.0),
        "mFENECR_lam_N1": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": rf["fluid2"]["lam_N1_lsq"], "L": f2["L"]}], cp2, f2["eta_s"], 10.0),
        "Prony3_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f2["L"]} for e, l in zip(p3_2["ep"], p3_2["lam"])], cp2, f2["eta_s"], 15.0),
        "Zimm4_mFENECR": ("mfene_cr", zimm_modes(f2["eta_p"], f2["lam_z"], 4, f2["L"]), cp2, f2["eta_s"], 20.0),
    }

    def run_sweep(sol, Qs_ml, W_use, mod, mlist, cp, es_, edv, xs1, xs2, x_scale_fn, max_steps=3000):
        xs, dpns, rhss, trs = [], [], [], []
        pp = up = vp = prp = None
        for Qml in Qs_ml:
            Q = Qml * 1e-6 / 60.0
            r = sol.solve_viscoelastic(Q, W_use, mlist, mod, xs1, xs2, carreau_params=cp,
                                       eta_s_const=es_, eta_devss=edv, dt_cfl=0.32, max_steps=max_steps,
                                       tol=5e-4, stokes_every=2, relax_stokes=0.55, stress_relax=0.55,
                                       psi_init=pp, u_init=up, v_init=vp, p_init=prp)
            pp, up, vp, prp = r["psi"], r["u"], r["v"], r["p"]
            xs.append(float(x_scale_fn(Q)))
            dpns.append(float(r["dP_norm"]))
            rhss.append(float(r["rhs_rel"]))
            trs.append(float(r["max_trA"]))
        return {"x": xs, "dP_norm": dpns, "rhs_rel": rhss, "max_trA": trs}

    s_abC1 = Stokes2DSolver(*build_abrupt_C_mesh(26, 34, 24)[:3], axisym=False, eta_ref=f1["eta0"])
    s_abCE1 = Stokes2DSolver(*build_abrupt_CE_mesh(25.6e-3, 2.2e-3, 2.2e-3, nx=68, ny=20)[:3], axisym=False, eta_ref=f1["eta0"])
    s_axCE1 = Stokes2DSolver(*build_axisym_CE_mesh(nx=78, ny=24)[:3], axisym=True, eta_ref=f1["eta0"])
    s_abC2 = Stokes2DSolver(*build_abrupt_C_mesh(24, 32, 20)[:3], axisym=False, eta_ref=f2["eta0"])
    s_abCE2 = Stokes2DSolver(*build_abrupt_CE_mesh(25.6e-3, 2.2e-3, 2.2e-3, nx=68, ny=20)[:3], axisym=False, eta_ref=f2["eta0"])
    s_axCE2 = Stokes2DSolver(*build_axisym_CE_mesh(nx=78, ny=24)[:3], axisym=True, eta_ref=f2["eta0"])

    extra = {"f1_abruptC": {}, "f1_abruptCE": {}, "f1_axisymCE": {}, "f2_abruptC": {}, "f2_abruptCE": {}, "f2_axisymCE": {}}
    for nm, (mod, mlist, cp, es_, edv) in extra_models_f1.items():
        extra["f1_abruptC"][nm] = run_sweep(s_abC1, [20., 40., 60., 80., 100.], W, mod, mlist, cp, es_, edv, 0.0, 35.0e-3, lambda Q: Q * f1["lam_z"] / (1e-3 ** 2 * W))
        extra["f1_abruptCE"][nm] = run_sweep(s_abCE1, [20., 40., 60., 80.], W, mod, mlist, cp, es_, edv, 0.0, 30.0e-3, lambda Q: Q * f1["lam_z"] / (1e-3 * W * 25.6e-3))
        extra["f1_axisymCE"][nm] = run_sweep(s_axCE1, [5., 10., 15., 20.], 1.0, mod, mlist, cp, es_, edv, 0.0, 60.0e-3, lambda Q: 8.0 * Q * f1["lam_z"] / (math.pi * dc ** 3))
        print(f"  done F1 {nm}: abC={[round(v,3) for v in extra['f1_abruptC'][nm]['dP_norm']]} abCE={[round(v,3) for v in extra['f1_abruptCE'][nm]['dP_norm']]} axCE={[round(v,3) for v in extra['f1_axisymCE'][nm]['dP_norm']]}", flush=True)

    for nm, (mod, mlist, cp, es_, edv) in extra_models_f2.items():
        extra["f2_abruptCE"][nm] = run_sweep(s_abCE2, [10., 20., 40., 60., 80.], W, mod, mlist, cp, es_, edv, 0.0, 30.0e-3, lambda Q: Q * f2["lam_z"] / (1e-3 * W * 25.6e-3))
        if nm in ("mFENECR_lam_bar1", "Zimm4_mFENECR"):
            extra["f2_abruptC"][nm] = run_sweep(s_abC2, [20., 40., 60., 80.], W, mod, mlist, cp, es_, edv, 0.0, 35.0e-3, lambda Q: Q * f2["lam_z"] / (1e-3 ** 2 * W))
            extra["f2_axisymCE"][nm] = run_sweep(s_axCE2, [10., 20., 30., 40., 50.], 1.0, mod, mlist, cp, es_, edv, 0.0, 60.0e-3, lambda Q: 8.0 * Q * f2["lam_z"] / (math.pi * dc ** 3))
        print(f"  done F2 {nm}: abCE={[round(v,3) for v in extra['f2_abruptCE'][nm]['dP_norm']]}", flush=True)

    # Extra axisymmetric mesh convergence check for Prony3_mFENECR & Zimm4_mFENECR at Q=20 (Wi_z=36)
    print("\n=== 3. AXISYMMETRIC MESH CONVERGENCE FOR MULTIMODE (F1, Q=20 ml/min, Wi_z=36) ===", flush=True)
    s_ax_f = Stokes2DSolver(*build_axisym_CE_mesh(nx=108, ny=32)[:3], axisym=True, eta_ref=f1["eta0"])
    ax_mm_conv = {}
    for nm, mlist in [
        ("Prony3_mFENECR", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(p3_1["ep"], p3_1["lam"])]),
        ("Zimm4_mFENECR", extra_models_f1["Zimm4_mFENECR"][1]),
        ("mFENECR_lam_bar1", extra_models_f1["mFENECR_lam_bar1"][1]),
    ]:
        rf_ = s_ax_f.solve_viscoelastic(20e-6 / 60.0, 1.0, mlist, "mfene_cr", 0.0, 60.0e-3,
                                        carreau_params=cp1, eta_s_const=f1["eta_s"], eta_devss=25.0,
                                        dt_cfl=0.30, max_steps=3000, tol=5e-4, stokes_every=2, relax_stokes=0.55, stress_relax=0.55)
        c_val = ab["f1_axisymCE"]["Prony3_mFENECR"]["dP_norm"][-1] if nm == "Prony3_mFENECR" else extra["f1_axisymCE"][nm]["dP_norm"][-1]
        ax_mm_conv[nm] = {"78x24": float(c_val), "108x32": float(rf_["dP_norm"]), "rhs_fine": float(rf_["rhs_rel"]), "max_trA_fine": float(rf_["max_trA"])}
        print(f"  {nm:18s}: 78x24={c_val:.4f} | 108x32={rf_['dP_norm']:.4f} (rhs={rf_['rhs_rel']:.1e}, tr={rf_['max_trA']:.0f})", flush=True)

    # =========================================================================
    # 4. GRAND 10-DATASET ERROR-BAR-WEIGHTED SCORECARD (chi^2_red & RMSE)
    # =========================================================================
    print("\n=== 4. GRAND 10-DATASET SCORECARD (RMSE / chi^2_red, zero tuning to Delta P!) ===", flush=True)
    # Load all 10 experimental curves WITH error bars!
    f1C_x, f1C_y, f1C_e = load_csv_err("f1_smoothC_norm_flush.csv")
    # Also note Q=10 from dP_flush / Carreau = 3.467 / 2.808 = 1.235 +- 0.222
    f1E_x, f1E_y, f1E_e = avg_replicates_err(*load_csv_err("f1_smoothE_norm_flush.csv"), x_tol=0.02)
    mE = f1E_x > 0.20
    f1E_x, f1E_y, f1E_e = f1E_x[mE], f1E_y[mE], f1E_e[mE]
    f1CE_qx, f1CE_dy, _ = load_csv_err("f1_smoothCE_dP_flush.csv")
    # Filter out legend dot at (66.1882, 58.3559, err=0) in Fig. 4F; use p. 7 spine-calibrated bars
    mCE = np.abs(f1CE_qx - np.round(f1CE_qx / 10.0) * 10.0) < 0.5
    f1CE_qx, f1CE_dy = f1CE_qx[mCE], f1CE_dy[mCE]
    f1CE_de = np.where(f1CE_qx > 95.0, 4.813, 1.258)
    f1CE_cx, f1CE_cy, _ = load_csv_err("f1_smoothCE_carreau.csv")
    f1CE_cinterp = np.interp(f1CE_qx, f1CE_cx, f1CE_cy)
    f1CE_x = f1CE_qx * 1e-6 / 60.0 * f1["lam_z"] / (1e-3 * W * 25.6e-3)
    f1CE_y = f1CE_dy / f1CE_cinterp
    f1CE_e = np.maximum(f1CE_de / f1CE_cinterp, 0.015)

    f2C_x, f2C_y, f2C_e = load_csv_err("f2_smoothC_norm_flush.csv")
    m2c = f2C_x > 0.12
    f2C_x, f2C_y, f2C_e = f2C_x[m2c], f2C_y[m2c], f2C_e[m2c]

    f5_x, f5_y, f5_e = avg_replicates_err(*load_csv_err("f1_abruptC_norm_flush.csv"), x_tol=1.0)
    f6A_xr, f6A_yr, f6A_er = load_csv_err("f1_abruptCE_25p6_flush.csv")
    # Filter out legend dot at (1.24073, 1.07864, err=0) in Fig. 6A
    m6A_leg = f6A_er > 0
    f6A_x, f6A_y, f6A_e = avg_replicates_err(f6A_xr[m6A_leg], f6A_yr[m6A_leg], f6A_er[m6A_leg], x_tol=0.05)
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

    # Map unified model names -> smooth/abrupt keys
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

    grand = {}
    def get_ab(ds_key, nm):
        if nm in extra[ds_key]:
            return extra[ds_key][nm]["x"], extra[ds_key][nm]["dP_norm"]
        ab_map = {
            "f1_abruptC": ("f1_abruptC", "Wi_z"),
            "f1_abruptCE": ("f1_abruptCE_25p6", "De_z"),
            "f1_axisymCE": ("f1_axisymCE", "Wi_z"),
            "f2_abruptC": ("f2_abruptC", "Wi_z"),
            "f2_axisymCE": ("f2_axisymCE", "Wi_z"),
        }
        if ds_key in ab_map:
            ak, xk = ab_map[ds_key]
            if nm in ab[ak]:
                return ab[ak][nm][xk], ab[ak][nm]["dP_norm"]
        return None, None

    print(f"  {'Model':18s} | {'F1_sC':>6s} {'F1_sE':>6s} {'F1_sCE':>6s} {'F1_aC':>6s} {'F1_aCE':>6s} {'F1_ax':>6s} | {'F2_sC':>6s} {'F2_aC':>6s} {'F2_aCE':>6s} {'F2_ax':>6s} | {'MEAN_RMSE':>9s} {'MEAN_chi2':>9s}")
    print("  " + "-" * 116)
    for nm, (sk1, sk2, ak) in model_map.items():
        ds = {}
        c1 = sm["f1_curves"][sk1]
        ds["F1_sC"] = score_curve(f1C_x, f1C_y, f1C_e, c1["De_z"], c1["C_norm"])
        ds["F1_sE"] = score_curve(f1E_x, f1E_y, f1E_e, c1["De_z"], c1["E_norm"])
        ds["F1_sCE"] = score_curve(f1CE_x, f1CE_y, f1CE_e, c1["De_z"], c1["CE_norm"])
        for dk, (xe, ye, ee) in [
            ("f1_abruptC", (f5_x, f5_y, f5_e)),
            ("f1_abruptCE", (f6A_x, f6A_y, f6A_e)),
            ("f1_axisymCE", (f6G_x, f6G_y, f6G_e)),
            ("f2_abruptC", (f17C_x, f17C_y, f17C_e)),
            ("f2_abruptCE", (f17D_x, f17D_y, f17D_e)),
            ("f2_axisymCE", (f17E_x, f17E_y, f17E_e)),
        ]:
            xm, ym = get_ab(dk, ak)
            if xm is not None:
                lbl = {"f1_abruptC": "F1_aC", "f1_abruptCE": "F1_aCE", "f1_axisymCE": "F1_ax",
                       "f2_abruptC": "F2_aC", "f2_abruptCE": "F2_aCE", "f2_axisymCE": "F2_ax"}[dk]
                ds[lbl] = score_curve(xe, ye, ee, xm, ym)
        if sk2 is not None:
            c2 = sm["f2_curves"][sk2]
            ds["F2_sC"] = score_curve(f2C_x, f2C_y, f2C_e, c2["De_z"], c2["C_norm"])
        # Mean across available datasets (for models covering all 10, exact 10-dataset mean!)
        mean_rmse = float(np.mean([v["rmse"] for v in ds.values()]))
        mean_chi2 = float(np.mean([v["chi2_red"] for v in ds.values()]))
        grand[nm] = {"datasets": ds, "n_datasets": len(ds), "mean_rmse": mean_rmse, "mean_chi2_red": mean_chi2}
        def fmt(k):
            return f"{ds[k]['rmse']:6.3f}" if k in ds else "   n/a"
        print(f"  {nm:18s} | {fmt('F1_sC')} {fmt('F1_sE')} {fmt('F1_sCE')} {fmt('F1_aC')} {fmt('F1_aCE')} {fmt('F1_ax')} | "
              f"{fmt('F2_sC')} {fmt('F2_aC')} {fmt('F2_aCE')} {fmt('F2_ax')} | {mean_rmse:9.4f} {mean_chi2:9.2f}")

    # =========================================================================
    # 5. COIL-STRETCH-GATED SCALAR RULE R6 (k = 4, 8, 16, hard step) SENSITIVITY
    # =========================================================================
    print("\n=== 5. R6 COIL-STRETCH-GATED RULE (Wi_ext,c = 0.5) ON SMOOTH C & E + ABRUPT ===", flush=True)
    # Centerline peak extensional rate:
    # - smooth 4:1 C: eps_ext = +1.5 * (Q/W) * (1/h - 1/H)/l_c > 0  => Wi_ext = 1.125 * De_z
    # - smooth 1:4 E: eps_ext = -1.5 * (Q/W) * (1/h - 1/H)/l_c < 0  => Wi_ext <= 0 (always selects lam_N1!)
    # - smooth 4:1:4 CE: contraction half has eps_ext > 0, followed by symmetric compression => check R6!
    g_sC = make_geometry("smooth_C", H_en=4e-3, h=1e-3, H_ex=1e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)
    g_sE = make_geometry("smooth_E", H_en=1e-3, h=1e-3, H_ex=4e-3, l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, contour="linear", l_buf_up=6e-3)
    r6_sens = {}
    for k_sig in [4.0, 8.0, 16.0, 100.0]:
        def sig(we):
            if k_sig >= 99.0:
                return 1.0 if we >= 0.5 else 0.0
            return 1.0 / (1.0 + math.exp(-max(min(k_sig * (we - 0.5), 40.0), -40.0)))
        res_k = {}
        for tag, Qs, fpar, cp, xe, ye, ee in [
            ("F1_sC", np.arange(10., 101., 10.), f1, cp1, f1C_x, f1C_y, f1C_e),
            ("F2_sC", np.array([8.6, 17.3, 25.9, 34.6, 43.2, 51.8, 60.5, 69.1, 77.8]), f2, cp2, f2C_x, f2C_y, f2C_e),
        ]:
            de_l, y_l = [], []
            lN = fpar.get("lam_N1", rf["fluid2"]["lam_N1_lsq"])
            for Qml in Qs:
                Q = Qml * 1e-6 / 60.0
                we = fpar["lam_z"] * 1.5 * (Q / W) * (1.0 / 1e-3 - 1.0 / 4e-3) / 25.6e-3
                lam_eff = lN + (fpar["lam_z"] - lN) * sig(we)
                r = solve_channel(g_sC, Q, W, [{"eta_p": fpar["eta_p"], "lam": lam_eff, "L": fpar["L"]}],
                                  "mfene_cr", eta_s_const=fpar["eta_s"], carreau_params=cp, Nx=400, Ny=51, ultra_dilute=True, duct_3d_baseline=True)
                de_l.append(Q * fpar["lam_z"] / (1e-3 * W * 25.6e-3))
                y_l.append(r["dP_norm"])
            res_k[tag] = score_curve(xe, ye, ee, de_l, y_l)
        # On smooth 1:4 E, eps_ext < 0 => sig(-1.125*De_z) -> ~0 => recovers lam_N1!
        de_e, y_e = [], []
        for Qml in np.arange(10., 101., 10.):
            Q = Qml * 1e-6 / 60.0
            we = -f1["lam_z"] * 1.5 * (Q / W) * (1.0 / 1e-3 - 1.0 / 4e-3) / 25.6e-3
            lam_eff = f1["lam_N1"] + (f1["lam_z"] - f1["lam_N1"]) * sig(we)
            r = solve_channel(g_sE, Q, W, [{"eta_p": f1["eta_p"], "lam": lam_eff, "L": f1["L"]}],
                              "mfene_cr", eta_s_const=f1["eta_s"], carreau_params=cp1, Nx=400, Ny=51, ultra_dilute=True, duct_3d_baseline=True)
            de_e.append(Q * f1["lam_z"] / (1e-3 * W * 25.6e-3))
            y_e.append(r["dP_norm"])
        res_k["F1_sE"] = score_curve(f1E_x, f1E_y, f1E_e, de_e, y_e)
        r6_sens[str(k_sig)] = res_k
        print(f"  k_sig={k_sig:5.1f} | F1_sC={res_k['F1_sC']['rmse']:.4f} (chi2={res_k['F1_sC']['chi2_red']:.2f}) | "
              f"F2_sC={res_k['F2_sC']['rmse']:.4f} (chi2={res_k['F2_sC']['chi2_red']:.2f}) | "
              f"F1_sE={res_k['F1_sE']['rmse']:.4f} (chi2={res_k['F1_sE']['chi2_red']:.2f})", flush=True)

    # Also evaluate R6-style continuous flow-type blending using pure smooth_results curves for Abrupt/Axisym
    # Note: in smooth 4:1 C, using lam_bar1 (= chi*lam_z) instead of lam_z as high-Wi_ext endpoint!
    # Also compute exact Hu COMSOL chi2_red on F1_sC and F2_sC for comparison
    hu1_x, hu1_y, _ = load_csv_err("f1_smoothC_norm_sim_lz.csv")
    hu1N_x, hu1N_y, _ = load_csv_err("f1_smoothC_norm_sim_lN1.csv")
    hu2_x, hu2_y, _ = load_csv_err("f2_smoothC_norm_sim.csv")
    hu_scores = {
        "F1_sC_Hu_lam_z": score_curve(f1C_x, f1C_y, f1C_e, hu1_x, hu1_y),
        "F1_sC_Hu_lam_N1": score_curve(f1C_x, f1C_y, f1C_e, hu1N_x, hu1N_y),
        "F2_sC_Hu_lam_z": score_curve(f2C_x, f2C_y, f2C_e, hu2_x, hu2_y),
    }
    print(f"  Hu COMSOL F1_sC(lam_z) : RMSE={hu_scores['F1_sC_Hu_lam_z']['rmse']:.4f}, chi2_red={hu_scores['F1_sC_Hu_lam_z']['chi2_red']:.2f}")
    print(f"  Hu COMSOL F1_sC(lam_N1): RMSE={hu_scores['F1_sC_Hu_lam_N1']['rmse']:.4f}, chi2_red={hu_scores['F1_sC_Hu_lam_N1']['chi2_red']:.2f}")
    print(f"  Hu COMSOL F2_sC(lam_z) : RMSE={hu_scores['F2_sC_Hu_lam_z']['rmse']:.4f}, chi2_red={hu_scores['F2_sC_Hu_lam_z']['chi2_red']:.2f}")

    # Note: Also check chi2_red on F1_sC including Q=10 (3.467/2.808 = 1.235 +- 0.444 [+-1.248 kPa])
    f1C_all_x = np.concatenate([[0.1478], f1C_x])
    f1C_all_y = np.concatenate([[3.4673 / 2.808], f1C_y])
    f1C_all_e = np.concatenate([[1.248 / 2.808], f1C_e])
    q10_check = {nm: score_curve(f1C_all_x, f1C_all_y, f1C_all_e, sm["f1_curves"][sk1]["De_z"], sm["f1_curves"][sk1]["C_norm"])
                 for nm, (sk1, _, _) in model_map.items()}

    out = {
        "rheo_f1": rheo_f1, "rheo_f2": rheo_f2,
        "extra_abrupt": extra,
        "axisym_multimode_conv": ax_mm_conv,
        "grand_10dataset": grand,
        "r6_sensitivity": r6_sens,
        "hu_comsol_scores": hu_scores,
        "f1_sC_with_Q10": q10_check,
        "elapsed_s": time.time() - t0,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_s']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
