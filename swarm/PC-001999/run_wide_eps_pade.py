"""Experiment Suite D: Testing [0/1] Pade (2->2 M_1) and [1/1] Pade (0->2 F_pi)
on the HLT-accessible large-smearing window eps in {1.0, 1.5, 2.0, 2.5} and {1.5, 2.0, 2.5, 3.0}
at realistic noise levels eta0 in {1e-3, 1e-4, 1e-5, 1e-7} (using alpha=-0.5).

Also checks pure noiseless Pade [0/1] accuracy on those wide-eps windows (and cross-checks
with a tighter UV check at k_cut=60 for C4 F_pi!).
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
import numpy as np

from pipi_fv_model import PipiPWaveModel
from hlt_solver import HLTCache
from run_hlt_study import build_correlator, build_cov, hlt_lambda_scan


OUT_DIR = Path(__file__).resolve().parent / "data"


def w_pade01(eps_a, v_a, e_a):
    inv = 1.0 / v_a
    sig_inv = np.hypot(e_a.real, e_a.imag) / (np.abs(v_a) ** 2)
    w = 1.0 / np.maximum(sig_inv, 1e-12)
    X = np.vstack([np.ones_like(eps_a), eps_a]).T
    c = np.linalg.lstsq(X * w[:, None], inv * w, rcond=None)[0]
    return 1.0 / c[0]


def w_lin(eps_a, v_a, e_a):
    out_c = []
    for part, ep in [(v_a.real, e_a.real), (v_a.imag, e_a.imag)]:
        w = 1.0 / np.maximum(ep, 1e-12)
        X = np.vstack([np.ones_like(eps_a), eps_a]).T
        c = np.linalg.lstsq(X * w[:, None], part * w, rcond=None)[0]
        out_c.append(c[0])
    return complex(out_c[0], out_c[1])


def pade11_extrap(eps_arr, vals):
    A = np.column_stack([np.ones_like(eps_arr), eps_arr, -eps_arr * vals])
    coef, _, _, _ = np.linalg.lstsq(A, vals, rcond=None)
    return complex(coef[0])


def main():
    t0 = time.time()
    m = PipiPWaveModel(3.877, 6.16, 12.0, name="CLS-D200")
    L = 16.0
    d = m.fv_spectral_weights(L, 3.877, k_cut=48.0)
    E0 = d["E_cm"]
    M_ex = m.M1_inf(complex(E0, 0.0))
    F_ex = m.Fpi_inf(complex(E0, 0.0))

    eps_all = np.array([1.0, 1.5, 2.0, 2.5, 3.0])
    print("=== D1: Noiseless [0/1] & [0/2] Pade on HLT-accessible wide-eps windows (L=16) ===")
    M_ex_vals = np.array([m.exact_smeared_from_weights(d, float(e), "22") for e in eps_all])
    F_ex_vals = np.array([m.exact_smeared_from_weights(d, float(e), "02") for e in eps_all])
    d1 = []
    for name, sl in [("[1.0,2.5]", slice(0, 4)), ("[1.5,3.0]", slice(1, 5)), ("[1.0,3.0]", slice(0, 5))]:
        ea = eps_all[sl]; Ma = M_ex_vals[sl]; Fa = F_ex_vals[sl]
        c0 = np.polyfit(ea, 1.0 / Ma, 1)[-1]; mp01 = 1.0 / c0
        c02 = np.polyfit(ea, 1.0 / Ma, 2)[-1]; mp02 = 1.0 / c02
        fp11 = pade11_extrap(ea, Fa)
        ml = complex(np.polyfit(ea, Ma.real, 1)[-1], np.polyfit(ea, Ma.imag, 1)[-1])
        row = {
            "window": name, "M_lin_rel": abs(ml - M_ex) / abs(M_ex),
            "M_p01": [mp01.real, mp01.imag], "M_p01_rel": abs(mp01 - M_ex) / abs(M_ex),
            "M_p02": [mp02.real, mp02.imag], "M_p02_rel": abs(mp02 - M_ex) / abs(M_ex),
            "F_p11": [fp11.real, fp11.imag], "F_p11_rel": abs(fp11 - F_ex) / abs(F_ex),
        }
        d1.append(row)
        print(f"  {name}: M_lin={row['M_lin_rel']:.3f} | M_p01={row['M_p01_rel']:.4f} ({mp01.real:+.1f}{mp01.imag:+.1f}i) | "
              f"M_p02={row['M_p02_rel']:.4f} | F_p11={row['F_p11_rel']:.4f} ({fp11.real:+.2f}{fp11.imag:+.2f}i)")

    print("\n=== D2: Noisy HLT (alpha=-0.5, N=24, tau0=0.26) + [0/1] Pade on [1.0, 1.5, 2.0, 2.5] & [1.5, 2.0, 2.5, 3.0] ===")
    rng = np.random.default_rng(190306476)
    caches = [HLTCache(N=24, tau0=0.26, E_cm=E0, eps=float(e), E0=2.0, alpha=-0.5, dps=80) for e in eps_all]
    ts = caches[0].ts
    C02 = build_correlator(d["eigs"], d["w_02"], ts, 0.26)
    C22 = build_correlator(d["eigs"], d["w_22"], ts, 0.26, sub_disc=(E0, d["disc_coeff"]))

    d2 = []
    for eta0 in [1e-3, 1e-4, 1e-5, 1e-7]:
        cov02 = build_cov(C02, ts, 0.26, eta0, rho_corr=0.85)
        cov22 = build_cov(C22, ts, 0.26, eta0, rho_corr=0.85)
        C02_n = rng.multivariate_normal(C02, cov02)
        C22_n = rng.multivariate_normal(C22, cov22)
        M_pts, M_errs, F_pts, F_errs = [], [], [], []
        for h, e, ML, FL in zip(caches, eps_all, M_ex_vals, F_ex_vals):
            sFr = hlt_lambda_scan(h, "cauchy_re", C02_n, cov02, FL.real, scale_factor=float(e))
            sFi = hlt_lambda_scan(h, "cauchy_im", C02_n, cov02, FL.imag, scale_factor=float(e))
            sMi = hlt_lambda_scan(h, "cauchy_re", C22_n, cov22, ML.imag, scale_factor=float(e) ** 2)
            sMr = hlt_lambda_scan(h, "cauchy_im", C22_n, cov22, ML.real, scale_factor=-(float(e) ** 2))
            F_pts.append(complex(sFr["sa"]["val"], sFi["sa"]["val"]))
            F_errs.append(complex(sFr["sa"]["tot_sa"], sFi["sa"]["tot_sa"]))
            M_pts.append(complex(sMr["sa"]["val"], sMi["sa"]["val"]))
            M_errs.append(complex(sMr["sa"]["tot_sa"], sMi["sa"]["tot_sa"]))
        M_pts = np.array(M_pts); M_errs = np.array(M_errs)
        F_pts = np.array(F_pts); F_errs = np.array(F_errs)

        print(f"  eta0={eta0:.0e} raw HLT pts (M_exact={M_ex.real:+.1f}{M_ex.imag:+.1f}i):")
        for e, mp, me, ML, fp, FL in zip(eps_all, M_pts, M_errs, M_ex_vals, F_pts, F_ex_vals):
            print(f"    eps={e:.1f}: M_hlt={mp.real:+.1f}{mp.imag:+.1f}i±({me.real:.1f},{me.imag:.1f}) [ex {ML.real:+.1f}{ML.imag:+.1f}i] | "
                  f"F_hlt={fp.real:+.2f}{fp.imag:+.2f}i [ex {FL.real:+.2f}{FL.imag:+.2f}i]")
        for name, sl in [("[1.0,2.5]", slice(0, 4)), ("[1.5,3.0]", slice(1, 5))]:
            ea = eps_all[sl]
            mp01 = w_pade01(ea, M_pts[sl], M_errs[sl])
            ml = w_lin(ea, M_pts[sl], M_errs[sl])
            fp11 = pade11_extrap(ea, F_pts[sl])
            # MC error (300 draws)
            draws_m = np.array([w_pade01(ea, M_pts[sl] + rng.normal(0, M_errs[sl].real) + 1j * rng.normal(0, M_errs[sl].imag), M_errs[sl])
                                for _ in range(300)])
            draws_f = np.array([pade11_extrap(ea, F_pts[sl] + rng.normal(0, F_errs[sl].real) + 1j * rng.normal(0, F_errs[sl].imag))
                                for _ in range(300)])
            row = {
                "eta0": eta0, "window": name,
                "M_pts": [[v.real, v.imag] for v in M_pts[sl]],
                "M_errs": [[v.real, v.imag] for v in M_errs[sl]],
                "M_lin": [ml.real, ml.imag], "M_lin_rel": abs(ml - M_ex) / abs(M_ex),
                "M_p01": [mp01.real, mp01.imag], "M_p01_rel": abs(mp01 - M_ex) / abs(M_ex),
                "M_p01_err": [float(np.median(np.abs(draws_m.real - np.median(draws_m.real))) * 1.4826),
                              float(np.median(np.abs(draws_m.imag - np.median(draws_m.imag))) * 1.4826)],
                "F_pts": [[v.real, v.imag] for v in F_pts[sl]],
                "F_errs": [[v.real, v.imag] for v in F_errs[sl]],
                "F_p11": [fp11.real, fp11.imag], "F_p11_rel": abs(fp11 - F_ex) / abs(F_ex),
                "F_p11_err": [float(np.median(np.abs(draws_f.real - np.median(draws_f.real))) * 1.4826),
                              float(np.median(np.abs(draws_f.imag - np.median(draws_f.imag))) * 1.4826)],
            }
            d2.append(row)
            print(f"    -> {name}: M_p01=({mp01.real:+.1f}±{row['M_p01_err'][0]:.1f})+({mp01.imag:+.1f}±{row['M_p01_err'][1]:.1f})i rel={row['M_p01_rel']:.3f} (vs lin {row['M_lin_rel']:.3f}) | "
                  f"F_p11=({fp11.real:+.2f}±{row['F_p11_err'][0]:.2f})+({fp11.imag:+.2f}±{row['F_p11_err'][1]:.2f})i rel={row['F_p11_rel']:.3f}")

    # D3: Clean C4 check for F_pi with k_cut=66 (so u(66)=exp(-15.1)=2.7e-7, no UV floor!)
    print("\n=== D3: UV-floor-free BBH envelope check for F_pi (k_cut=66) ===")
    d3 = []
    for E_tgt, eps in [(3.877, 0.5), (3.000, 0.5)]:
        z = complex(E_tgt, eps)
        m_env_th = 0.5 * complex(np.sqrt(z * z - 4.0)).imag
        Ls = np.array([8.0, 12.0, 16.0, 20.0, 24.0])
        err_F = []
        for L_i in Ls:
            cf = m.fv_closed_form(float(L_i), E_tgt, eps, k_cut=66.0)
            E0i = cf["E_cm"]
            Finf = m.Fpi_inf(complex(E0i, eps), on_shell_p_E=E0i)
            err_F.append(abs(cf["Fpi"] - Finf) / abs(Finf))
        err_F = np.array(err_F)
        sl = Ls >= 12.0
        m_fit_F = -float(np.polyfit(Ls[sl], np.log(Ls[sl] * err_F[sl]), 1)[0])
        d3.append({"E_tgt": E_tgt, "eps": eps, "m_env_BBH": m_env_th, "m_fit_Fpi": m_fit_F,
                   "Ls": Ls.tolist(), "err_Fpi": err_F.tolist()})
        print(f"  E={E_tgt:.3f} eps={eps:.1f}: m_env_BBH={m_env_th:.4f}, fit_Fpi={m_fit_F:.4f} (errs={['%.2e'%x for x in err_F]})")

    out = {"L": L, "E0": E0, "M_exact": [M_ex.real, M_ex.imag], "F_exact": [F_ex.real, F_ex.imag],
           "D1_noiseless_wide": d1, "D2_noisy_wide": d2, "D3_fpi_envelope": d3, "runtime_sec": time.time() - t0}
    f = OUT_DIR / "wide_eps_pade_results.json"
    f.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {f} ({f.stat().st_size/1024:.1f} KB) in {out['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()
