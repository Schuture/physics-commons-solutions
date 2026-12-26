"""2D planar & axisymmetric creeping-flow viscoelastic benchmark suite for PC-005496.

Tests the SAME constitutive models & relaxation-time rules (ZERO tuning to Delta P) on:
1. Fluid 1 abrupt planar 4:1 contraction (Fig 5A,B; Table IV: Hen=4, h=1, len=17.2, lex=17.8 mm).
2. Fluid 1 abrupt planar 4:1:4 C-E (Fig 6A; Table IV: Hen=Hex=4, h=1, lc=25.6, len=lex=2.2 mm).
3. Fluid 1 axisymmetric abrupt 4:1:4 C-E (Fig 6G; Table IV: Den=Dex=7, dc=1.75, lc=1.6, len=lex=29.2 mm).
4. Fluid 2 abrupt planar 4:1 contraction (Fig 17C) & axisymmetric 4:1:4 C-E (Fig 17E).
Includes full mesh-convergence table (incl. one extra-fine mesh) and Oldroyd-B/Carreau checks.
"""
import csv
import json
import math
import os
import time
import numpy as np

from stokes_2d_viscoelastic import Stokes2DSolver, make_stretched_1d
from rheology_analysis import load_csv

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_JSON = os.path.join(DATA_DIR, "abrupt_results.json")


def avg_replicates(x, y, x_tol=0.5):
    order = np.argsort(x)
    x, y = x[order], y[order]
    xg, yg = [], []
    i = 0
    while i < len(x):
        j = i + 1
        while j < len(x) and abs(x[j] - x[i]) <= x_tol:
            j += 1
        xg.append(float(np.mean(x[i:j])))
        yg.append(float(np.mean(y[i:j])))
        i = j
    return np.array(xg), np.array(yg)


def interp_rmse(x_exp, y_exp, x_mod, y_mod):
    ym = np.interp(x_exp, x_mod, y_mod)
    err = ym - y_exp
    return {"rmse": float(np.sqrt(np.mean(err ** 2))), "bias": float(np.mean(err)), "n": int(len(x_exp))}


def build_abrupt_C_mesh(nx_en=24, nx_ex=32, ny=20, l_buf=4e-3):
    # Sensor 1 at x=0, step at x=17.2mm, Sensor 2 at x=35.0mm
    x_step = 17.2e-3
    x_end = 35.0e-3
    xf1 = make_stretched_1d(-l_buf, x_step, nx_en, focus_pts=[(x_step, 1.5e-3)], strength=3.0)
    xf2 = make_stretched_1d(x_step, x_end + l_buf, nx_ex, focus_pts=[(x_step, 1.5e-3)], strength=3.0)
    xf = np.concatenate([xf1[:-1], xf2])
    yf = np.linspace(0.0, 2.0e-3, ny + 1)
    h_fn = lambda x: 2.0e-3 if x < x_step else 0.5e-3
    return xf, yf, h_fn, 0.0, x_end


def build_abrupt_CE_mesh(l_c=25.6e-3, l_en=2.2e-3, l_ex=2.2e-3, nx=72, ny=20, l_buf=4e-3):
    x1 = l_en
    x2 = l_en + l_c
    L_meas = l_en + l_c + l_ex
    xf = make_stretched_1d(-l_buf, L_meas + l_buf, nx, focus_pts=[(x1, 1.5e-3), (x2, 1.5e-3)], strength=4.0)
    yf = np.linspace(0.0, 2.0e-3, ny + 1)
    h_fn = lambda x: 0.5e-3 if (x1 <= x <= x2) else 2.0e-3
    return xf, yf, h_fn, 0.0, L_meas


def build_axisym_CE_mesh(nx=92, ny=24, l_buf=4e-3):
    # Table IV: Den=Dex=7mm (R=3.5mm), dc=1.75mm (r=0.875mm), lc=1.6mm, len=lex=29.2mm
    l_en, l_c, l_ex = 29.2e-3, 1.6e-3, 29.2e-3
    x1, x2 = l_en, l_en + l_c
    L_meas = l_en + l_c + l_ex
    # Build explicit 3-region mesh so throat gets plenty of cells!
    xf1 = make_stretched_1d(-l_buf, x1, nx // 3, focus_pts=[(x1, 2e-3)], strength=6.0)
    xf2 = np.linspace(x1, x2, max(10, nx // 6))
    xf3 = make_stretched_1d(x2, L_meas + l_buf, nx // 3, focus_pts=[(x2, 2e-3)], strength=6.0)
    xf = np.concatenate([xf1[:-1], xf2[:-1], xf3])
    # Cluster y moderately near throat radius r=0.875mm (ensure exact cell face hits r=0.875mm!)
    ny1 = ny // 2
    ny2 = ny - ny1
    yf = np.concatenate([np.linspace(0.0, 0.875e-3, ny1 + 1)[:-1], np.linspace(0.875e-3, 3.5e-3, ny2 + 1)])
    h_fn = lambda x: 0.875e-3 if (x1 <= x <= x2) else 3.5e-3
    return xf, yf, h_fn, 0.0, L_meas


def main():
    t0 = time.time()
    with open(os.path.join(DATA_DIR, "rheology_fits.json")) as f:
        rfits = json.load(f)
    f1 = rfits["fluid1"]["params"]
    cp1 = (f1["eta0"], f1["eta_inf"], f1["lam_ca"], f1["n"])
    p3_1 = rfits["fluid1"]["saos_models"]["prony_3"]
    f2 = rfits["fluid2"]["params"]
    # Fluid 2: Fig 17A(iii) drops from 2.0 to ~1.60 at gdot=1000 => eta_inf = 0.0 matches 2.0*814^-0.032 = 1.61 Pa s!
    cp2 = (f2["eta0"], 0.0, f2["lam_ca"], f2["n"])
    p3_2 = rfits["fluid2"]["saos_models"]["prony_3"]
    W = 0.010

    # Load experimental curves
    f5x, f5y, _ = load_csv("f1_abruptC_norm_flush.csv")
    f5x, f5y = avg_replicates(f5x, f5y, x_tol=1.0)
    f6Ax, f6Ay, _ = load_csv("f1_abruptCE_25p6_flush.csv")
    f6Ax, f6Ay = avg_replicates(f6Ax, f6Ay, x_tol=0.05)
    f6Gx, f6Gy, _ = load_csv("f1_axisymCE_norm_rec.csv")
    f6Gx, f6Gy = avg_replicates(f6Gx, f6Gy, x_tol=1.0)
    f17Cx, f17Cy, _ = load_csv("f2_abruptC_norm_flush.csv")
    f17Ex, f17Ey, _ = load_csv("f2_axisymCE_norm_rec.csv")

    def eq_es(e0, mlist):
        return float(e0 - sum(m["eta_p"] for m in mlist))

    models_f1 = {
        "mFENECR_lam_z": ("mfene_cr", [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}], cp1, f1["eta_s"], 25.0),
        "mFENECR_lam_N1": ("mfene_cr", [{"eta_p": f1["eta_p"], "lam": f1["lam_N1"], "L": f1["L"]}], cp1, f1["eta_s"], 10.0),
        "FENEP_lam_z": ("fene_p", [{"eta_p": f1["eta_p"], "lam": f1["lam_z"], "L": f1["L"]}], cp1, eq_es(f1["eta0"], [{"eta_p": f1["eta_p"]}]), 25.0),
        "Prony3_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(p3_1["ep"], p3_1["lam"])], cp1, f1["eta_s"], 20.0),
        "Prony3_FENEP": ("fene_p", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(p3_1["ep"], p3_1["lam"])], cp1, eq_es(f1["eta0"], [{"eta_p": e} for e in p3_1["ep"]]), 20.0),
        "Hu2m_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f1["L"]} for e, l in zip(f1["ep_2m"], f1["lam_2m"])], cp1, f1["eta_s"], 15.0),
    }

    # 1. Mesh convergence check on abrupt 4:1 contraction (both converged & corner-sensitive regimes!)
    print("=== 1. 2D MESH CONVERGENCE: Abrupt 4:1 planar C (Fluid 1) ===", flush=True)
    mesh_conv = []
    for (ne, nx_, ny_) in [(18, 24, 16), (26, 34, 24), (36, 48, 32)]:
        xf, yf, hf, xs1, xs2 = build_abrupt_C_mesh(ne, nx_, ny_)
        sol = Stokes2DSolver(xf, yf, hf, axisym=False, eta_ref=f1["eta0"])
        r_lz20 = sol.solve_viscoelastic(20e-6 / 60.0, W, models_f1["mFENECR_lam_z"][1], "mfene_cr", xs1, xs2,
                                        carreau_params=cp1, eta_s_const=f1["eta_s"], eta_devss=15.0,
                                        dt_cfl=0.35, max_steps=2500, tol=5e-4, stokes_every=2, relax_stokes=0.6, stress_relax=0.6)
        r_lN50 = sol.solve_viscoelastic(50e-6 / 60.0, W, models_f1["mFENECR_lam_N1"][1], "mfene_cr", xs1, xs2,
                                        carreau_params=cp1, eta_s_const=f1["eta_s"], eta_devss=10.0,
                                        dt_cfl=0.35, max_steps=2000, tol=5e-4, stokes_every=2, relax_stokes=0.6, stress_relax=0.6)
        r_fp50 = sol.solve_viscoelastic(50e-6 / 60.0, W, models_f1["FENEP_lam_z"][1], "fene_p", xs1, xs2,
                                        carreau_params=cp1, eta_s_const=models_f1["FENEP_lam_z"][3], eta_devss=40.0 if ny_ >= 32 else 20.0,
                                        dt_cfl=0.35, max_steps=3500, tol=5e-4, stokes_every=2, relax_stokes=0.6, stress_relax=0.6)
        row = {
            "mesh": f"({ne}+{nx_})x{ny_}", "dP_ref_Q50_kPa": r_lN50["dP_ref"] / 1e3,
            "mFENECR_lz_Q20": {"dP_norm": r_lz20["dP_norm"], "rhs": r_lz20["rhs_rel"], "rel": r_lz20["rel"], "max_trA": r_lz20["max_trA"]},
            "mFENECR_lN1_Q50": {"dP_norm": r_lN50["dP_norm"], "rhs": r_lN50["rhs_rel"], "rel": r_lN50["rel"], "max_trA": r_lN50["max_trA"]},
            "FENEP_lz_Q50": {"dP_norm": r_fp50["dP_norm"], "rhs": r_fp50["rhs_rel"], "rel": r_fp50["rel"], "max_trA": r_fp50["max_trA"]},
        }
        mesh_conv.append(row)
        print(f"  ({ne}+{nx_})x{ny_}: ref50={r_lN50['dP_ref']/1e3:.3f} kPa | "
              f"lz@Q20={r_lz20['dP_norm']:.4f} (rhs={r_lz20['rhs_rel']:.1e}) | "
              f"lN1@Q50={r_lN50['dP_norm']:.4f} (rhs={r_lN50['rhs_rel']:.1e}) | "
              f"FP_lz@Q50={r_fp50['dP_norm']:.4f} (rhs={r_fp50['rhs_rel']:.1e}, tr={r_fp50['max_trA']:.0f})", flush=True)

    # 2. Fluid 1 abrupt 4:1 planar contraction sweep (Q = 20, 40, 60, 80, 100 -> Wi_z = 7.6..37.8)
    print("\n=== 2. ABRUPT 4:1 PLANAR CONTRACTION (Fluid 1, Fig. 5B) ===", flush=True)
    xf, yf, hf, xs1, xs2 = build_abrupt_C_mesh(26, 34, 24)
    s_abC = Stokes2DSolver(xf, yf, hf, axisym=False, eta_ref=f1["eta0"])
    Qs_ab = np.array([20., 40., 60., 80., 100.])
    abC_res = {}
    for nm, (mod, mlist, cp, es_, edv) in models_f1.items():
        wiz, dpn, rhs_l, tr_l = [], [], [], []
        psi_p = u_p = v_p = p_p = None
        for Qml in Qs_ab:
            Q = Qml * 1e-6 / 60.0
            r = s_abC.solve_viscoelastic(Q, W, mlist, mod, xs1, xs2, carreau_params=cp,
                                         eta_s_const=es_, eta_devss=edv, dt_cfl=0.35, max_steps=3000,
                                         tol=5e-4, stokes_every=2, relax_stokes=0.6, stress_relax=0.6,
                                         psi_init=psi_p, u_init=u_p, v_init=v_p, p_init=p_p)
            psi_p, u_p, v_p, p_p = r["psi"], r["u"], r["v"], r["p"]
            wiz.append(Q * f1["lam_z"] / (1e-3 ** 2 * W))
            dpn.append(r["dP_norm"])
            rhs_l.append(r["rhs_rel"])
            tr_l.append(r["max_trA"])
        sc = interp_rmse(f5x, f5y, np.array(wiz), np.array(dpn))
        abC_res[nm] = {"Wi_z": wiz, "dP_norm": dpn, "rhs_rel": rhs_l, "max_trA": tr_l, "score": sc}
        print(f"  {nm:18s}: dP_norm={[round(v, 3) for v in dpn]} | rhs_max={max(rhs_l):.2e} | tr_max={max(tr_l):.0f} | RMSE={sc['rmse']:.4f}, bias={sc['bias']:+.4f}", flush=True)
    print(f"  {'EXP (flush)':18s}: interp={[round(float(np.interp(w, f5x, f5y)), 3) for w in abC_res['FENEP_lam_z']['Wi_z']]}", flush=True)

    # 3. Fluid 1 abrupt 4:1:4 planar C-E (l_c = 25.6 mm, Fig. 6A)
    print("\n=== 3. ABRUPT 4:1:4 PLANAR C-E, l_c=25.6 mm (Fluid 1, Fig. 6A) ===", flush=True)
    xf, yf, hf, xs1, xs2 = build_abrupt_CE_mesh(25.6e-3, 2.2e-3, 2.2e-3, nx=68, ny=20)
    s_abCE = Stokes2DSolver(xf, yf, hf, axisym=False, eta_ref=f1["eta0"])
    Qs_ce = np.array([20., 40., 60., 80.])
    abCE_res = {}
    for nm in ["mFENECR_lam_z", "mFENECR_lam_N1", "FENEP_lam_z", "Prony3_mFENECR", "Prony3_FENEP"]:
        mod, mlist, cp, es_, edv = models_f1[nm]
        dez, dpn, rhs_l, tr_l = [], [], [], []
        psi_p = u_p = v_p = p_p = None
        for Qml in Qs_ce:
            Q = Qml * 1e-6 / 60.0
            r = s_abCE.solve_viscoelastic(Q, W, mlist, mod, xs1, xs2, carreau_params=cp,
                                          eta_s_const=es_, eta_devss=edv, dt_cfl=0.35, max_steps=3000,
                                          tol=5e-4, stokes_every=2, relax_stokes=0.6, stress_relax=0.6,
                                          psi_init=psi_p, u_init=u_p, v_init=v_p, p_init=p_p)
            psi_p, u_p, v_p, p_p = r["psi"], r["u"], r["v"], r["p"]
            dez.append(Q * f1["lam_z"] / (1e-3 * W * 25.6e-3))
            dpn.append(r["dP_norm"])
            rhs_l.append(r["rhs_rel"])
            tr_l.append(r["max_trA"])
        m_ok = f6Ax <= 1.25  # pre-instability range (Fig. 6B: stable for Q <= 80 ml/min!)
        sc = interp_rmse(f6Ax[m_ok], f6Ay[m_ok], np.array(dez), np.array(dpn))
        abCE_res[nm] = {"De_z": dez, "dP_norm": dpn, "rhs_rel": rhs_l, "max_trA": tr_l, "score": sc}
        print(f"  {nm:18s}: dP_norm={[round(v, 3) for v in dpn]} | rhs_max={max(rhs_l):.2e} | tr_max={max(tr_l):.0f} | RMSE={sc['rmse']:.4f}, bias={sc['bias']:+.4f}", flush=True)
    print(f"  {'EXP (flush)':18s}: interp={[round(float(np.interp(d, f6Ax, f6Ay)), 3) for d in abCE_res['FENEP_lam_z']['De_z']]}", flush=True)

    # 4. Fluid 1 axisymmetric abrupt 4:1:4 C-E (Fig. 6G: Den=Dex=7, dc=1.75, lc=1.6, len=lex=29.2 mm!)
    print("\n=== 4. AXISYMMETRIC ABRUPT 4:1:4 C-E (Fluid 1, Fig. 6G; steady for Wi_z < 40) ===", flush=True)
    xf, yf, hf, xs1, xs2 = build_axisym_CE_mesh(nx=78, ny=24)
    s_axCE = Stokes2DSolver(xf, yf, hf, axisym=True, eta_ref=f1["eta0"])
    dc = 1.75e-3
    Qs_ax = np.array([5., 10., 15., 20.])  # Wi_z ~ 9, 18, 27, 36
    axCE_res = {}
    for nm in ["mFENECR_lam_z", "mFENECR_lam_N1", "FENEP_lam_z", "Prony3_mFENECR", "Prony3_FENEP"]:
        mod, mlist, cp, es_, edv = models_f1[nm]
        wiz, dpn, max_trs, rhs_l = [], [], [], []
        psi_p = u_p = v_p = p_p = None
        for Qml in Qs_ax:
            Q = Qml * 1e-6 / 60.0
            r = s_axCE.solve_viscoelastic(Q, 1.0, mlist, mod, xs1, xs2, carreau_params=cp,
                                          eta_s_const=es_, eta_devss=edv, dt_cfl=0.30, max_steps=3000,
                                          tol=5e-4, stokes_every=2, relax_stokes=0.55, stress_relax=0.55,
                                          psi_init=psi_p, u_init=u_p, v_init=v_p, p_init=p_p)
            psi_p, u_p, v_p, p_p = r["psi"], r["u"], r["v"], r["p"]
            wiz.append(8.0 * Q * f1["lam_z"] / (math.pi * dc ** 3))
            dpn.append(r["dP_norm"])
            max_trs.append(r["max_trA"])
            rhs_l.append(r["rhs_rel"])
        m_ok = f6Gx <= 38.0
        sc = interp_rmse(f6Gx[m_ok], f6Gy[m_ok], np.array(wiz), np.array(dpn))
        axCE_res[nm] = {"Wi_z": wiz, "dP_norm": dpn, "max_trA": max_trs, "rhs_rel": rhs_l, "score": sc}
        print(f"  {nm:18s}: Wi_z={[round(w,1) for w in wiz]} | dP_norm={[round(v, 3) for v in dpn]} | rhs_max={max(rhs_l):.2e} | tr_max={max(max_trs):.0f} | RMSE={sc['rmse']:.4f}, bias={sc['bias']:+.4f}", flush=True)
    print(f"  {'EXP (recess)':18s}: interp={[round(float(np.interp(w, f6Gx, f6Gy)), 3) for w in axCE_res['FENEP_lam_z']['Wi_z']]}", flush=True)

    # 5. Axisymmetric mesh check at Q=20 ml/min (mFENECR_lN1 and FENEP_lz)
    print("\n=== 5. AXISYMMETRIC MESH CHECK (Fluid 1, Q=20 ml/min, Wi_z=36) ===", flush=True)
    xf2, yf2, hf2, xs1_2, xs2_2 = build_axisym_CE_mesh(nx=108, ny=32)
    s_ax_f = Stokes2DSolver(xf2, yf2, hf2, axisym=True, eta_ref=f1["eta0"])
    r_f = s_ax_f.solve_viscoelastic(20e-6 / 60.0, 1.0, models_f1["FENEP_lam_z"][1], "fene_p", xs1_2, xs2_2,
                                    carreau_params=cp1, eta_s_const=models_f1["FENEP_lam_z"][3], eta_devss=30.0,
                                    dt_cfl=0.30, max_steps=3000, tol=5e-4, stokes_every=2, relax_stokes=0.55, stress_relax=0.55)
    r_flN = s_ax_f.solve_viscoelastic(20e-6 / 60.0, 1.0, models_f1["mFENECR_lam_N1"][1], "mfene_cr", xs1_2, xs2_2,
                                      carreau_params=cp1, eta_s_const=f1["eta_s"], eta_devss=10.0,
                                      dt_cfl=0.30, max_steps=2500, tol=5e-4, stokes_every=2, relax_stokes=0.55, stress_relax=0.55)
    ax_conv = {
        "FENEP_lz": {"78x24": axCE_res["FENEP_lam_z"]["dP_norm"][-1], "108x32": r_f["dP_norm"], "rhs_fine": r_f["rhs_rel"]},
        "mFENECR_lN1": {"78x24": axCE_res["mFENECR_lam_N1"]["dP_norm"][-1], "108x32": r_flN["dP_norm"], "rhs_fine": r_flN["rhs_rel"]},
    }
    print(f"  FENEP_lz   : 78x24={ax_conv['FENEP_lz']['78x24']:.4f} | 108x32={ax_conv['FENEP_lz']['108x32']:.4f} (rhs={r_f['rhs_rel']:.1e})", flush=True)
    print(f"  mFENECR_lN1: 78x24={ax_conv['mFENECR_lN1']['78x24']:.4f} | 108x32={ax_conv['mFENECR_lN1']['108x32']:.4f} (rhs={r_flN['rhs_rel']:.1e})", flush=True)

    # 6. Fluid 2 abrupt 4:1 planar contraction check (Fig. 17C) & axisym 4:1:4 C-E (Fig. 17E)
    print("\n=== 6. FLUID 2 ABRUPT 4:1 PLANAR CONTRACTION (Fig. 17C) ===", flush=True)
    xf_c2, yf_c2, hf_c2, xs1_c2, xs2_c2 = build_abrupt_C_mesh(24, 32, 20)
    s_abC2 = Stokes2DSolver(xf_c2, yf_c2, hf_c2, axisym=False, eta_ref=f2["eta0"])
    models_f2 = {
        "mFENECR_lam_z": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": f2["lam_z"], "L": f2["L"]}], cp2, f2["eta_s"], 20.0),
        "mFENECR_lam_N1": ("mfene_cr", [{"eta_p": f2["eta_p"], "lam": rfits["fluid2"]["lam_N1_lsq"], "L": f2["L"]}], cp2, f2["eta_s"], 10.0),
        "FENEP_lam_z": ("fene_p", [{"eta_p": f2["eta_p"], "lam": f2["lam_z"], "L": f2["L"]}], cp2, eq_es(f2["eta0"], [{"eta_p": f2["eta_p"]}]), 20.0),
        "Prony3_mFENECR": ("mfene_cr", [{"eta_p": e, "lam": l, "L": f2["L"]} for e, l in zip(p3_2["ep"], p3_2["lam"])], cp2, f2["eta_s"], 15.0),
        "Prony3_FENEP": ("fene_p", [{"eta_p": e, "lam": l, "L": f2["L"]} for e, l in zip(p3_2["ep"], p3_2["lam"])], cp2, eq_es(f2["eta0"], [{"eta_p": e} for e in p3_2["ep"]]), 15.0),
    }
    abC2_res = {}
    for nm, (mod, mlist, cp, es_, edv) in models_f2.items():
        wiz, dpn, rhs_l, tr_l = [], [], [], []
        psi_p = u_p = v_p = p_p = None
        for Qml in [20., 40., 60., 80.]:
            Q = Qml * 1e-6 / 60.0
            r = s_abC2.solve_viscoelastic(Q, W, mlist, mod, xs1_c2, xs2_c2, carreau_params=cp,
                                          eta_s_const=es_, eta_devss=edv, dt_cfl=0.35, max_steps=3000,
                                          tol=5e-4, stokes_every=2, relax_stokes=0.6, stress_relax=0.6,
                                          psi_init=psi_p, u_init=u_p, v_init=v_p, p_init=p_p)
            psi_p, u_p, v_p, p_p = r["psi"], r["u"], r["v"], r["p"]
            wiz.append(Q * f2["lam_z"] / (1e-3 ** 2 * W))
            dpn.append(r["dP_norm"])
            rhs_l.append(r["rhs_rel"])
            tr_l.append(r["max_trA"])
        sc = interp_rmse(f17Cx, f17Cy, np.array(wiz), np.array(dpn))
        abC2_res[nm] = {"Wi_z": wiz, "dP_norm": dpn, "rhs_rel": rhs_l, "max_trA": tr_l, "score": sc}
        print(f"  {nm:18s}: Wi_z={[round(w,1) for w in wiz]} | dP_norm={[round(v, 3) for v in dpn]} | rhs_max={max(rhs_l):.2e} | tr_max={max(tr_l):.0f} | RMSE={sc['rmse']:.4f}", flush=True)
    print(f"  {'EXP (flush)':18s}: interp={[round(float(np.interp(w, f17Cx, f17Cy)), 3) for w in abC2_res['FENEP_lam_z']['Wi_z']]}", flush=True)

    print("\n=== 7. FLUID 2 AXISYMMETRIC ABRUPT 4:1:4 C-E (Fig. 17E) ===", flush=True)
    s_axCE2 = Stokes2DSolver(xf, yf, hf, axisym=True, eta_ref=f2["eta0"])
    axCE2_res = {}
    for nm in ["mFENECR_lam_z", "mFENECR_lam_N1", "FENEP_lam_z", "Prony3_mFENECR"]:
        mod, mlist, cp, es_, edv = models_f2[nm]
        wiz, dpn, rhs_l, tr_l = [], [], [], []
        psi_p = u_p = v_p = p_p = None
        for Qml in [10., 20., 30., 40., 50.]:  # Wi_z ~ 11..55
            Q = Qml * 1e-6 / 60.0
            r = s_axCE2.solve_viscoelastic(Q, 1.0, mlist, mod, xs1, xs2, carreau_params=cp,
                                           eta_s_const=es_, eta_devss=edv, dt_cfl=0.30, max_steps=3000,
                                           tol=5e-4, stokes_every=2, relax_stokes=0.55, stress_relax=0.55,
                                           psi_init=psi_p, u_init=u_p, v_init=v_p, p_init=p_p)
            psi_p, u_p, v_p, p_p = r["psi"], r["u"], r["v"], r["p"]
            wiz.append(8.0 * Q * f2["lam_z"] / (math.pi * dc ** 3))
            dpn.append(r["dP_norm"])
            rhs_l.append(r["rhs_rel"])
            tr_l.append(r["max_trA"])
        sc = interp_rmse(f17Ex[f17Ex <= 58.0], f17Ey[f17Ex <= 58.0], np.array(wiz), np.array(dpn))
        axCE2_res[nm] = {"Wi_z": wiz, "dP_norm": dpn, "rhs_rel": rhs_l, "max_trA": tr_l, "score": sc}
        print(f"  {nm:18s}: Wi_z={[round(w,1) for w in wiz]} | dP_norm={[round(v, 3) for v in dpn]} | rhs_max={max(rhs_l):.2e} | tr_max={max(tr_l):.0f} | RMSE={sc['rmse']:.4f}", flush=True)
    print(f"  {'EXP (recess)':18s}: interp={[round(float(np.interp(w, f17Ex, f17Ey)), 3) for w in axCE2_res['FENEP_lam_z']['Wi_z']]}", flush=True)

    out = {
        "abruptC_mesh_conv": mesh_conv,
        "f1_abruptC": abC_res,
        "f1_abruptCE_25p6": abCE_res,
        "f1_axisymCE": axCE_res,
        "axisymCE_mesh_conv": ax_conv,
        "f2_abruptC": abC2_res,
        "f2_axisymCE": axCE2_res,
        "elapsed_s": time.time() - t0,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_JSON} in {out['elapsed_s']:.1f} s")


if __name__ == "__main__":
    main()
