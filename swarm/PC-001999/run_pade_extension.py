"""Experiment Suite C: Inverse-amplitude (Pade [0/1]) eps -> 0+ extrapolation near the rho(770) pole,
plus refreshed clean Cauchy check (fixing decoupled shell) and BBH (2606.14349) exact envelope fit.

Motivation:
  In Experiment A3, naive linear+quadratic polynomial extrapolation in eps over [4/L, 1.0]
  (Bulava-Hansen Eq. 89, arXiv:1903.11735) leaves 22-42% error on the CLS-D200 rho(770) peak
  even at m_pi L = 48! Reason: the second-sheet rho pole sits at eps = -Gamma_rho/2 (-0.307 m_pi
  for CLS D200, -0.533 m_pi for physical rho), strictly limiting the polynomial Taylor radius
  of convergence to |eps| < Gamma_rho/2 (NOT |eps| < p_cm as in non-resonant lambda phi^4).

  However, for any resonant 2->2 amplitude M_1(E_cm + i*eps) ~ c / (eps + Gamma/2 - i(E_cm - m_rho))
  or form factor F_pi(E_cm + i*eps), the INVERSE amplitude 1/M_1(E_cm + i*eps) (i.e. [0/1] Pade
  approximant, or [1/1] for F_pi with constant direct term) is analytic across the pole and
  linear in eps up to the distant two-pion branch point!

Tests:
  C1. Refreshed NaN-free Cauchy residue check at L = 4.1515, 6, 12 (k_cut=54).
  C2. Direct noiseless comparison of polynomial (lin, quad, avg) vs [0/1] Pade (1/M_1 linear in eps)
      and [1/1] Pade on [4/L, 1.0] across L in {6, 8, 12, 16, 20, 24, 32, 48} for:
        - CLS-D200 peak (E_cm = 3.877, Gamma/2 = 0.307)
        - CLS-D200 below (E_cm = 3.000) and above (E_cm = 4.600)
        - BBH-2026 peak (E_cm = 5.000, Gamma/2 = 0.459)
        - Phys-rho peak (E_cm = 5.540, Gamma/2 = 0.533)
        - Non-resonant I=2 S-wave (E_cm = 3.000)
  C3. Noisy-data test of [0/1] Pade extrapolation on the ACTUAL HLT-reconstructed values
      at larger eps in {0.5, 0.75, 1.0, 1.5} (directly using the accessible window!),
      propagating full uncertainties via Monte Carlo / Jacobian!
  C4. Quantitative exponential-envelope fit to |X_L - X_inf| at fixed eps=0.5 for BOTH inclusive
      VV spectral density and exclusive 0->2 F_pi / 2->2 M_1, testing the BBH (2606.14349 Eq. 64)
      decay rate m_env = 0.5 * Im sqrt((E_cm + i*eps)^2 - 4 m_pi^2).
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
import numpy as np

from pipi_fv_model import PipiPWaveModel, PipiI2SWaveModel
from hlt_solver import HLTCache
from run_hlt_study import build_correlator, build_cov, hlt_lambda_scan


OUT_DIR = Path(__file__).resolve().parent / "data"


def pade01_extrap(eps_arr: np.ndarray, vals: np.ndarray) -> complex:
    """Complex [0/1] Pade: fit 1/vals(eps) = c0 + c1 * eps by linear least squares, return 1/c0."""
    inv = 1.0 / vals
    c1, c0 = np.polyfit(eps_arr, inv, 1)
    return 1.0 / c0


def pade11_extrap(eps_arr: np.ndarray, vals: np.ndarray) -> complex:
    """Complex [1/1] Pade: vals(eps) = (a0 + a1*eps) / (1 + b1*eps) via linearized LS."""
    # a0 + a1*eps - b1*eps*vals = vals
    A = np.column_stack([np.ones_like(eps_arr), eps_arr, -eps_arr * vals])
    coef, _, _, _ = np.linalg.lstsq(A, vals, rcond=None)
    return complex(coef[0])


def pade02_extrap(eps_arr: np.ndarray, vals: np.ndarray) -> complex:
    """Complex [0/2] Pade: fit 1/vals(eps) = c0 + c1*eps + c2*eps^2, return 1/c0."""
    inv = 1.0 / vals
    _, _, c0 = np.polyfit(eps_arr, inv, 2)
    return 1.0 / c0


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = {}

    print("=== C1: Clean NaN-free Cauchy residue check (k_cut=54) ===")
    m_d200 = PipiPWaveModel(3.877, 6.16, 12.0, name="CLS-D200")
    c1 = []
    for L in [4.1515, 6.0, 12.0]:
        d = m_d200.fv_spectral_weights(L, 3.877, k_cut=54.0)
        cf = m_d200.fv_closed_form(L, 3.877, 0.5, k_cut=54.0)
        Ms = m_d200.exact_smeared_from_weights(d, 0.5, "22")
        Fs = m_d200.exact_smeared_from_weights(d, 0.5, "02")
        row = {
            "L": L, "n_shells": d["n_shells"],
            "sum_c_rho2": float(np.sum(d["c_rho2"])),
            "M1_sum_minus_cf": float(abs(Ms - cf["M1"])),
            "Fpi_sum_minus_cf": float(abs(Fs - cf["Fpi"])),
        }
        c1.append(row)
        print(f"  L={L:6.4f} Nsh={d['n_shells']:4d} sum_c2={row['sum_c_rho2']:.12f} |dM|={row['M1_sum_minus_cf']:.2e} |dF|={row['Fpi_sum_minus_cf']:.2e}")
    out["C1_cauchy_clean"] = c1

    print("\n=== C2: Polynomial (Eq. 89) vs Inverse-Amplitude Pade [0/1], [0/2], [1/1] ===")
    cases = [
        ("CLS-D200_peak", m_d200, 3.877),
        ("CLS-D200_below", m_d200, 3.000),
        ("CLS-D200_above", m_d200, 4.600),
        ("BBH-2026_peak", PipiPWaveModel(5.000, 6.00, 12.0, name="BBH-2026"), 5.000),
        ("Phys-rho_peak", PipiPWaveModel(5.540, 5.98, 12.0, name="Phys-rho"), 5.540),
    ]
    L_list = [6.0, 8.0, 12.0, 16.0, 20.0, 24.0, 32.0, 48.0]
    c2 = {}
    for cname, m, E_tgt in cases:
        rows = []
        for L in L_list:
            s_vals, E_s, k_s, W_s, v_s, u_s, omega_s, g_num = m.fv_shells(L, k_cut=48.0)
            j0 = int(np.argmin(np.abs(E_s - E_tgt)))
            E0 = float(E_s[j0]); p0 = float(k_s[j0]); u0 = float(u_s[j0])
            pref = -(4.0 / 3.0) * (m.g_bare ** 2) * (p0 ** 2) * (u0 ** 2) / E0
            A0 = m.g_bare * u0 / math.sqrt(E0)
            v2 = v_s ** 2
            M_ex = m.M1_inf(complex(E0, 0.0))
            F_ex = m.Fpi_inf(complex(E0, 0.0))
            eps_lo = 4.0 / L
            eps_hi = min(p0, 1.0)
            if eps_hi <= eps_lo * 1.05:
                eps_hi = min(eps_lo + 0.35, 1.2)
            eps_fit = np.linspace(eps_lo, eps_hi, 12)
            M_vals = np.array([pref / (complex(E0, e) - m.M0 - np.sum(v2 / (complex(E0, e) - E_s))) for e in eps_fit])
            F_vals = np.array([1.0 + A0 * (m.F0 + np.sum(g_num / (complex(E0, e) - E_s))) /
                               (complex(E0, e) - m.M0 - np.sum(v2 / (complex(E0, e) - E_s))) for e in eps_fit])
            # Also test "HLT-accessible" window eps in [0.5, 1.5] (where HLT works at eta0 ~ 1e-5!)
            eps_hi_win = np.array([0.5, 0.75, 1.0, 1.25, 1.5])
            M_hi = np.array([pref / (complex(E0, e) - m.M0 - np.sum(v2 / (complex(E0, e) - E_s))) for e in eps_hi_win])
            F_hi = np.array([1.0 + A0 * (m.F0 + np.sum(g_num / (complex(E0, e) - E_s))) /
                             (complex(E0, e) - m.M0 - np.sum(v2 / (complex(E0, e) - E_s))) for e in eps_hi_win])

            m_lin = complex(np.polyfit(eps_fit, M_vals.real, 1)[-1], np.polyfit(eps_fit, M_vals.imag, 1)[-1])
            m_quad = complex(np.polyfit(eps_fit, M_vals.real, 2)[-1], np.polyfit(eps_fit, M_vals.imag, 2)[-1])
            m_p01 = pade01_extrap(eps_fit, M_vals)
            m_p02 = pade02_extrap(eps_fit, M_vals)
            m_p01_hi = pade01_extrap(eps_hi_win, M_hi)
            m_p02_hi = pade02_extrap(eps_hi_win, M_hi)

            f_p11 = pade11_extrap(eps_fit, F_vals)
            f_p01 = pade01_extrap(eps_fit, F_vals)
            f_p11_hi = pade11_extrap(eps_hi_win, F_hi)
            f_lin = complex(np.polyfit(eps_fit, F_vals.real, 1)[-1], np.polyfit(eps_fit, F_vals.imag, 1)[-1])
            f_quad = complex(np.polyfit(eps_fit, F_vals.real, 2)[-1], np.polyfit(eps_fit, F_vals.imag, 2)[-1])

            rows.append({
                "L": L, "E0": E0, "eps_lo": eps_lo, "eps_hi": eps_hi,
                "M_poly_avg_rel": abs(0.5 * (m_lin + m_quad) - M_ex) / abs(M_ex),
                "M_pade01_rel": abs(m_p01 - M_ex) / abs(M_ex),
                "M_pade02_rel": abs(m_p02 - M_ex) / abs(M_ex),
                "M_pade01_hi_rel": abs(m_p01_hi - M_ex) / abs(M_ex),
                "M_pade02_hi_rel": abs(m_p02_hi - M_ex) / abs(M_ex),
                "F_poly_avg_rel": abs(0.5 * (f_lin + f_quad) - F_ex) / abs(F_ex),
                "F_pade01_rel": abs(f_p01 - F_ex) / abs(F_ex),
                "F_pade11_rel": abs(f_p11 - F_ex) / abs(F_ex),
                "F_pade11_hi_rel": abs(f_p11_hi - F_ex) / abs(F_ex),
            })
        c2[cname] = rows
        print(f"  {cname}:")
        for r in rows:
            if r["L"] in (6.0, 8.0, 12.0, 16.0, 24.0, 48.0):
                print(f"    L={r['L']:4.1f}: M poly={r['M_poly_avg_rel']:.3f} p01={r['M_pade01_rel']:.4f} p02={r['M_pade02_rel']:.4f} "
                      f"p01_hi={r['M_pade01_hi_rel']:.4f} p02_hi={r['M_pade02_hi_rel']:.4f} | "
                      f"F poly={r['F_poly_avg_rel']:.3f} p11={r['F_pade11_rel']:.4f} p11_hi={r['F_pade11_hi_rel']:.4f}")
    out["C2_pade_vs_poly"] = c2

    print("\n=== C3: Noisy HLT + Pade [0/1] (2->2 M_1) and [1/1] (0->2 F_pi) on [0.5, 0.75, 1.0, 1.5] ===")
    # Use CLS-D200 peak, L=16 and L=24, N=24, tau0=0.26, eta0 in {1e-3, 1e-4, 1e-5, 1e-6, 1e-7}
    rng = np.random.default_rng(260614349)
    eps_win = np.array([0.5, 0.75, 1.0, 1.5])
    c3 = []
    for L in [16.0, 24.0]:
        d = m_d200.fv_spectral_weights(L, 3.877, k_cut=48.0)
        E0 = d["E_cm"]
        M_ex = m_d200.M1_inf(complex(E0, 0.0))
        F_ex = m_d200.Fpi_inf(complex(E0, 0.0))
        caches = [HLTCache(N=24, tau0=0.26, E_cm=E0, eps=float(e), E0=2.0, alpha=-0.5, dps=80) for e in eps_win]
        ts = caches[0].ts
        C02 = build_correlator(d["eigs"], d["w_02"], ts, 0.26)
        C22 = build_correlator(d["eigs"], d["w_22"], ts, 0.26, sub_disc=(E0, d["disc_coeff"]))
        for eta0 in [1e-3, 1e-4, 1e-5, 1e-6, 1e-7]:
            cov02 = build_cov(C02, ts, 0.26, eta0, rho_corr=0.85)
            cov22 = build_cov(C22, ts, 0.26, eta0, rho_corr=0.85)
            C02_n = rng.multivariate_normal(C02, cov02)
            C22_n = rng.multivariate_normal(C22, cov22)
            M_pts, M_errs, F_pts, F_errs = [], [], [], []
            for h, e in zip(caches, eps_win):
                F_L = m_d200.exact_smeared_from_weights(d, float(e), "02")
                M_L = m_d200.exact_smeared_from_weights(d, float(e), "22")
                sFr = hlt_lambda_scan(h, "cauchy_re", C02_n, cov02, F_L.real, scale_factor=float(e))
                sFi = hlt_lambda_scan(h, "cauchy_im", C02_n, cov02, F_L.imag, scale_factor=float(e))
                sMi = hlt_lambda_scan(h, "cauchy_re", C22_n, cov22, M_L.imag, scale_factor=float(e) ** 2)
                sMr = hlt_lambda_scan(h, "cauchy_im", C22_n, cov22, M_L.real, scale_factor=-(float(e) ** 2))
                F_pts.append(complex(sFr["sa"]["val"], sFi["sa"]["val"]))
                F_errs.append(complex(sFr["sa"]["tot_sa"], sFi["sa"]["tot_sa"]))
                M_pts.append(complex(sMr["sa"]["val"], sMi["sa"]["val"]))
                M_errs.append(complex(sMr["sa"]["tot_sa"], sMi["sa"]["tot_sa"]))
            M_pts = np.array(M_pts); M_errs = np.array(M_errs)
            F_pts = np.array(F_pts); F_errs = np.array(F_errs)
            # Weighted [0/1] Pade fit for M_1 and MC error propagation
            def w_pade01(eps_a, v_a, e_a):
                inv = 1.0 / v_a
                sig_inv = np.hypot(e_a.real, e_a.imag) / (np.abs(v_a) ** 2)
                w = 1.0 / np.maximum(sig_inv, 1e-12)
                X = np.vstack([np.ones_like(eps_a), eps_a]).T
                Xw = X * w[:, None]
                c = np.linalg.lstsq(Xw, inv * w, rcond=None)[0]
                return 1.0 / c[0]
            def w_lin(eps_a, v_a, e_a):
                out_c = []
                for part, ep in [(v_a.real, e_a.real), (v_a.imag, e_a.imag)]:
                    w = 1.0 / np.maximum(ep, 1e-12)
                    X = np.vstack([np.ones_like(eps_a), eps_a]).T
                    c = np.linalg.lstsq(X * w[:, None], part * w, rcond=None)[0]
                    out_c.append(c[0])
                return complex(out_c[0], out_c[1])
            m_p01 = w_pade01(eps_win, M_pts, M_errs)
            m_lin = w_lin(eps_win, M_pts, M_errs)
            f_p11 = pade11_extrap(eps_win, F_pts)
            f_lin = w_lin(eps_win, F_pts, F_errs)
            # MC error on m_p01 (200 draws)
            draws_p01 = []
            for _ in range(200):
                vm = M_pts + rng.normal(0, M_errs.real) + 1j * rng.normal(0, M_errs.imag)
                draws_p01.append(w_pade01(eps_win, vm, M_errs))
            draws_p01 = np.array(draws_p01)
            row = {
                "L": L, "eta0": eta0, "alpha": -0.5, "E0": E0,
                "M_exact": [M_ex.real, M_ex.imag], "F_exact": [F_ex.real, F_ex.imag],
                "M_pts": [[v.real, v.imag] for v in M_pts],
                "M_errs": [[e.real, e.imag] for e in M_errs],
                "M_lin": [m_lin.real, m_lin.imag], "M_lin_rel": abs(m_lin - M_ex) / abs(M_ex),
                "M_pade01": [m_p01.real, m_p01.imag], "M_pade01_rel": abs(m_p01 - M_ex) / abs(M_ex),
                "M_pade01_err": [float(np.std(draws_p01.real)), float(np.std(draws_p01.imag))],
                "F_lin": [f_lin.real, f_lin.imag], "F_lin_rel": abs(f_lin - F_ex) / abs(F_ex),
                "F_pade11": [f_p11.real, f_p11.imag], "F_pade11_rel": abs(f_p11 - F_ex) / abs(F_ex),
            }
            c3.append(row)
            print(f"  L={L:.0f} eta={eta0:.0e}: M_lin={row['M_lin_rel']:.3f} vs M_p01={row['M_pade01_rel']:.3f} "
                  f"(val={m_p01.real:+.1f}±{row['M_pade01_err'][0]:.1f}+({m_p01.imag:+.1f}±{row['M_pade01_err'][1]:.1f})i, "
                  f"true={M_ex.real:+.1f}{M_ex.imag:+.1f}i) | F_lin={row['F_lin_rel']:.3f} vs F_p11={row['F_pade11_rel']:.3f}")
    out["C3_noisy_pade"] = c3

    print("\n=== C4: Exponential envelope fit vs BBH (2606.14349 Eq. 64) ===")
    c4 = []
    for E_tgt, eps in [(3.877, 0.5), (3.877, 0.3), (3.000, 0.5)]:
        z = complex(E_tgt, eps)
        m_env_th = 0.5 * complex(np.sqrt(z * z - 4.0)).imag
        Ls = np.array([8.0, 12.0, 16.0, 20.0, 24.0, 32.0, 40.0])
        err_M = []
        err_F = []
        for L in Ls:
            cf = m_d200.fv_closed_form(float(L), E_tgt, eps, k_cut=48.0)
            E0 = cf["E_cm"]
            Minf = m_d200.M1_inf(complex(E0, eps), on_shell_p_E=E0)
            Finf = m_d200.Fpi_inf(complex(E0, eps), on_shell_p_E=E0)
            err_M.append(abs(cf["M1"] - Minf) / abs(Minf))
            err_F.append(abs(cf["Fpi"] - Finf) / abs(Finf))
        err_M = np.array(err_M); err_F = np.array(err_F)
        # Fit slope of log(L * err) vs L over [12..40] (accounting for 1/L prefactor in Eq. 60!)
        sl = Ls >= 12.0
        m_fit_M = -float(np.polyfit(Ls[sl], np.log(Ls[sl] * np.maximum(err_M[sl], 1e-12)), 1)[0])
        m_fit_F = -float(np.polyfit(Ls[sl], np.log(Ls[sl] * np.maximum(err_F[sl], 1e-12)), 1)[0])
        c4.append({
            "E_tgt": E_tgt, "eps": eps, "m_env_BBH": m_env_th,
            "m_fit_M1": m_fit_M, "m_fit_Fpi": m_fit_F,
            "Ls": Ls.tolist(), "err_M1": err_M.tolist(), "err_Fpi": err_F.tolist(),
        })
        print(f"  E={E_tgt:.3f} eps={eps:.1f}: m_env_BBH={m_env_th:.4f}, fit_M1={m_fit_M:.4f}, fit_Fpi={m_fit_F:.4f}")
    out["C4_envelope_fit"] = c4

    out["runtime_sec"] = time.time() - t0
    f = OUT_DIR / "pade_extension_results.json"
    f.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {f} ({f.stat().st_size/1024:.1f} KB) in {out['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()
