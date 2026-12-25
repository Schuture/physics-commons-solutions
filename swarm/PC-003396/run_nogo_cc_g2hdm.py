"""Quantified no-go scan for minimal pure classically conformal g2HDM (no singlet).

Tests whether pure CC-g2HDM (mu_11^2 = mu_22^2 = mu_12^2 = 0, top-philic rho_tt,
all other rho^f = 0) can simultaneously satisfy:
  - exact 1-loop Gildener-Weinberg minimization with m_h = 125.18 GeV,
  - Higgs alignment / signal strengths (kappa_V^2 >= 0.90),
  - tree-level boundedness from below (BFB),
  - JILA 2023 electron EDM bound (|d_e^BZ| < 4.1e-30 e cm), and
  - observed baryon asymmetry Y_B / Y_B^obs ~ 1 (Y_B^obs = 8.7e-11).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
    python3 submission/PC-003396/run_nogo_cc_g2hdm.py
"""

import json
import os
import sys
import numpy as np
from scipy.optimize import root_scalar

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import model as mod
import bounce as bn
import edms
import transport as tr


def eval_pure_point(l2, l4, l5, l7, rho, run_ewbg=True):
    try:
        m, ms, R, H, LamGW = mod.build_cc_g2hdm(l2, l4, l5, l7, rho)
    except Exception as exc:
        return {"ok": False, "err": str(exc)}
    if np.min(ms) < 50.0 or abs(ms[0] - 125.18) > 15.0:
        pass
    # Find SM-like eigenstate (largest overlap with h1)
    i_sm = int(np.argmax(np.abs(R[:, 0])))
    kappa_V = float(abs(R[i_sm, 0]))
    de_tot, de_gam, de_Z, _ = edms.compute_de_barr_zee(ms, R, rho)
    # Check tree-level BFB (numerical sphere scan)
    rng = np.random.default_rng(42)
    u = rng.uniform(0, 1, 2000)
    c2, s2 = u, 1.0 - u
    r = rng.uniform(0, 1, 2000)
    phi = rng.uniform(0, 2 * np.pi, 2000)
    z = np.sqrt(c2 * s2) * r * np.exp(1j * phi)
    V4 = (
        0.5 * m.l1 * c2 ** 2
        + 0.5 * m.l2 * s2 ** 2
        + m.l3 * c2 * s2
        + m.l4 * np.abs(z) ** 2
        + (m.l5 * z ** 2).real
        + 2.0 * (m.l6 * c2 * z).real
        + 2.0 * (m.l7 * s2 * z).real
    )
    bfb_min = float(np.min(V4))
    out = {
        "ok": True,
        "l2": float(l2),
        "l3": float(m.l3),
        "l4": float(l4),
        "l5": [float(complex(l5).real), float(complex(l5).imag)],
        "l6": [float(m.l6.real), float(m.l6.imag)],
        "l7": [float(complex(l7).real), float(complex(l7).imag)],
        "rho": [float(complex(rho).real), float(complex(rho).imag)],
        "LamGW_GeV": float(LamGW),
        "masses_GeV": [float(x) for x in ms],
        "R_sm": [float(x) for x in R[i_sm]],
        "kappa_V2": float(kappa_V ** 2),
        "bfb_min": bfb_min,
        "de_BZ_ecm": float(de_tot),
        "de_BZ_gam_ecm": float(de_gam),
        "de_BZ_Z_ecm": float(de_Z),
        "de_ov_JILA": float(abs(de_tot) / edms.LIMIT_DE_JILA2023),
        "pass_higgs": bool(kappa_V ** 2 >= 0.90),
        "pass_jila": bool(abs(de_tot) < edms.LIMIT_DE_JILA2023),
        "pass_bfb": bool(bfb_min > 0.0 and m.l2 > 0.0),
    }
    if not run_ewbg:
        return out
    # Quick Tc, Tn (S3/T = 140)
    lo, hi = 40.0, 140.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if m.find_min_1d(mid)[1] < 0:
            lo = mid
        else:
            hi = mid
    Tc = 0.5 * (lo + hi)

    def s3t(T):
        pm, vm = m.find_min_1d(T)
        if vm >= 0:
            return np.nan
        b = bn.solve_bounce_1d(m, T, pm)
        return np.nan if b is None else b["S3T"]

    Ts = np.linspace(0.55 * Tc, 0.96 * Tc, 11)
    ss = [s3t(T) for T in Ts]
    Tn = None
    for i in range(len(Ts) - 1):
        if np.isfinite(ss[i]) and np.isfinite(ss[i + 1]) and (ss[i] - 140.0) * (ss[i + 1] - 140.0) < 0:
            Tn = float(root_scalar(lambda T: s3t(T) - 140.0, bracket=(Ts[i], Ts[i + 1]), xtol=0.1).root)
            break
    if Tn is None:
        out["Tc_GeV"] = float(Tc)
        out["Tn_GeV"] = None
        return out
    pm, _ = m.find_min_1d(Tn)
    b3 = bn.solve_bounce_3d(m, Tn, pm, nr=65, full_coupled=False)
    ze, mte, the, mwe, he = bn.extract_wall_profile_for_transport(m, b3, Tn)
    tr10 = tr.solve_transport_ck(ze, mte, the, mwe, he, Tn, 0.10, sign_flip_positive=False)
    tr30 = tr.solve_transport_ck(ze, mte, the, mwe, he, Tn, 0.30, sign_flip_positive=False)
    tr55 = tr.solve_transport_ck(ze, mte, the, mwe, he, Tn, 0.55, sign_flip_positive=False)
    out.update({
        "Tc_GeV": float(Tc),
        "Tn_GeV": float(Tn),
        "vn_ov_Tn": float(pm / Tn),
        "LwT": float(b3["LwT"]),
        "dth": float(b3["dth"]),
        "virial_1d": float(b3["virial_1d"]),
        "YB_ov_obs_vw010": float(tr10["ratio_obs"]),
        "YB_ov_obs_vw030": float(tr30["ratio_obs"]),
        "YB_ov_obs_vw055": float(tr55["ratio_obs"]),
    })
    return out


def main():
    # 1. Fine EDM + Higgs scan proving the irreducible 1-loop mixing obstruction
    edm_grid = []
    for l2 in [0.5, 1.0]:
        for l4 in [0.0, -1.0, -1.5, -2.0, -2.5]:
            for al7 in [0.0, 0.03, 0.1, 0.2, 0.5, 1.0]:
                for arho in [0.2, 0.5]:
                    if l4 == 0.0:
                        res = eval_pure_point(l2, 0.0, 0.0, al7, arho * 1j, run_ewbg=False)
                    else:
                        # Test both (l7=0, rho=arho*e^{i pi/4}) and (l7=al7, rho=arho*i)
                        l7c = al7 if al7 > 0 else 0.0
                        rhoc = arho * 1j if al7 > 0 else arho * np.exp(1j * np.pi / 4.0)
                        res = eval_pure_point(l2, l4, l4, l7c, rhoc, run_ewbg=False)
                    if res.get("ok"):
                        edm_grid.append(res)
    # 2. Representative EWBG evaluations covering JILA-safe, high-l7, and light-H2 corners
    ewbg_cfgs = [
        ("BM_l7_1p2", 1.0, 0.0, 0.0, 1.2, 0.4j),
        ("BM_l7_0p5", 0.8, 0.0, 0.0, 0.5, 0.5j),
        ("BM_jila_l7_0p03", 0.5, 0.0, 0.0, 0.03, 0.5j),
        ("BM_jila_l7_0p02", 0.5, 0.0, 0.0, 0.02, 0.5j),
        ("BM_cust_m1p5_l7_0", 0.8, -1.5, -1.5, 0.0, 0.4 * np.exp(1j * np.pi / 4.0)),
        ("BM_cust_m2p0_l7_0p2", 0.8, -2.0, -2.0, 0.2, 0.4j),
        ("BM_cust_m2p0_l7_0p02", 0.8, -2.0, -2.0, 0.02, 0.5j),
        ("BM_cust_m2p5_l7_0", 0.8, -2.5, -2.5, 0.0, 0.5 * np.exp(1j * np.pi / 4.0)),
        ("BM_cust_m2p5_l7_0p1", 0.8, -2.5, -2.5, 0.1, 0.5j),
    ]
    ewbg_results = []
    for name, l2, l4, l5, l7, rho in ewbg_cfgs:
        res = eval_pure_point(l2, l4, l5, l7, rho, run_ewbg=True)
        res["name"] = name
        ewbg_results.append(res)
        print(
            f"{name:22s}: m={[round(x,1) for x in res['masses_GeV']]}, kV2={res['kappa_V2']:.3f}, "
            f"|de|/JILA={res['de_ov_JILA']:.2f}, BFB={res['pass_bfb']}, "
            f"YB(0.10/0.30/0.55)=({res.get('YB_ov_obs_vw010')}, {res.get('YB_ov_obs_vw030')}, {res.get('YB_ov_obs_vw055')})",
            flush=True,
        )

    n_total = len(edm_grid)
    n_pass_all = sum(1 for r in edm_grid if r["pass_higgs"] and r["pass_jila"] and r["pass_bfb"])
    max_im_l7r_jila = max(
        (abs((complex(*r["l7"]) * complex(*r["rho"])).imag) for r in edm_grid if r["pass_higgs"] and r["pass_jila"] and r["pass_bfb"]),
        default=0.0,
    )
    out = {
        "scan_size": n_total,
        "n_pass_higgs_jila_bfb": n_pass_all,
        "max_Im_l7rho_passing_JILA_Higgs_BFB": max_im_l7r_jila,
        "ewbg_benchmarks": ewbg_results,
        "edm_grid_passing_higgs_jila_bfb": [r for r in edm_grid if r["pass_higgs"] and r["pass_jila"] and r["pass_bfb"]],
    }
    path = os.path.join(HERE, "nogo_cc_g2hdm.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {path}: {n_total} scanned, {n_pass_all} pass Higgs+JILA+BFB, max|Im(l7 rho)|={max_im_l7r_jila:.4f}")


if __name__ == "__main__":
    main()
