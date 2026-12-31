"""Experiment Suite G: Full Yang-Feldman (-1/E_n) and off-shell operator extrapolation
and noisy HLT/EA study for exclusive I=1 P-wave pi-pi scattering (M_1 and F_pi).

Directly addresses the difference between the pole-only correlator (phi_n = 1/(E_n - E_0))
and the full Section 2.1 Yang-Feldman expression (phi_n = 1/(E_n - E_0) - 1/E_n), plus
alternative off-shell pion interpolators (chi(E_n) = exp(-0.5*((E_n - E_0)/mu)^2)).

Produces data/yf_full_study_results.json containing:
  G1. Exact Cauchy residue verification for yf_full=True (discrete spectral sum vs closed-form
      expression at m_pi L = 4.1515, 6, 12, k_cut = 54, plus direct discrete-sum verification
      of [0/1], [1/1], [2/1] Pade fits on [4/L, 1.0] at m_pi L = 8, 12, 16, 24).
  G2. Complete noiseless eps -> 0+ extrapolation comparison (pole-only vs yf_full=True) across
      CLS-D200 (peak, below, above), BBH-2026 peak, and Phys-rho peak at m_pi L in
      {6, 8, 12, 16, 20, 24, 32, 48} on [4/L, 1.0], 5-pt [0.5, 1.5], 4-pt [0.5, 1.5],
      4-pt [1.0, 2.5], and 5-pt [1.0, 3.0], comparing polynomial Eq. (89), [0/1], [0/2],
      [1/1] (lin & NLS), [1/2] (lin), and [2/1] (lin & NLS).
  G3. Section 3.5 operator-independence extrapolation table at m_pi L = 16, 20, and 24 across
      five correlator variants (pole_only, yf_full, op_mu=2.0, op_mu=4.0, yf_full+op_mu=2.0),
      reporting both fixed-eps differences and [4/L, 1.0] / [0.5, 1.5] extrapolations.
  G4. Full 400-draw correlated Monte Carlo + deterministic oracle + exact mpmath lam=0 (N=24, N=32)
      four-layer error separation for yf_full=True (M_1 and F_pi) on the CLS-D200 rho peak at
      m_pi L = 16 (N=24, tau0=0.26, alpha=-0.5, rho_corr=0.85, eta0 in {1e-3, 1e-5, 1e-7, 1e-8}),
      testing fixed-eps, linear {0.5, 0.75, 1.0}, [1/1], and [2/1] Pade on 5-pt [0.5, 1.5],
      4-pt [0.5, 1.5], and 5-pt [1.0, 3.0] (plus [0/1] failure check).
  G5. 2000-draw unbiased endpoint-noise leverage MC for [2/1] (M_yf) and [1/1] (F_yf), including
      nonlinear-LS cross-check, plus robustness checks for M_yf [2/1] under N=32 (lam=0 and noisy),
      oracle Eigenspace Analysis (EA), m_pi L = 24 volume check, and physical-mass rho(770).
  G6. Follow-up mechanism & constrained-fit checks:
      (a) 3-parameter Cauchy-structured ansatz kin3b for M_yf (noiseless L=8..48 + 2000-draw leverage),
      (b) relativistic LSZ negative-energy pole phi_n = 1/(E_n-E_0) - 1/(E_n+E_0) (Cauchy check +
          [0/1]/[1/1]/[2/1] extrapolations at L=8..48),
      (c) matched-absolute-noise 400-draw MC for M_yf (separating the 10.3x tau_1-anchor factor
          |C22_yf(tau_1)|/|C22_pole(tau_1)| from intrinsic K_Re/K_Im reconstruction error, testing
          both [2/1] and kin3b),
      (d) K_Re-only (Im M_1 [0/1]) and elastic-unitarity-constrained (2-real-parameter) noisy checks.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
import numpy as np
from scipy import optimize

from pipi_fv_model import PipiPWaveModel
from hlt_solver import HLTCache
from run_hlt_study import build_correlator, build_cov
from run_pade_extension import pade01_extrap, pade02_extrap, pade11_extrap
from run_comparison_and_separation import (
    ols_lin_c,
    wls_lin_c,
    ols_pade01_c,
    w_pade01_c,
    pade11_c,
    w_pade11_c,
    precompute_ridge,
    pick_oracle,
    pick_sa_batch,
    summary_stats,
    compute_lam0_mp,
    evaluate_extrapolation_family,
)
from run_robustness_checks import precompute_ridge_exps


OUT_DIR = Path(__file__).resolve().parent / "data"


# ---------------------------------------------------------------------------
# General [m/n] Pade extrapolators (linearized LS, weighted LS, nonlinear LS)
# ---------------------------------------------------------------------------

def pade_mn_lin(xs: np.ndarray, zs: np.ndarray, m_deg: int, n_deg: int) -> tuple[complex, np.ndarray]:
    cols = [xs ** j for j in range(m_deg + 1)] + [-zs * (xs ** k) for k in range(1, n_deg + 1)]
    A = np.column_stack(cols)
    coef, _, _, _ = np.linalg.lstsq(A, zs, rcond=None)
    return complex(coef[0]), coef


def pade21_c(xs: np.ndarray, zs: np.ndarray) -> complex:
    return pade_mn_lin(xs, zs, 2, 1)[0]


def w_pade21_c(xs: np.ndarray, zs: np.ndarray, es_r: np.ndarray, es_i: np.ndarray) -> complex:
    w = 1.0 / np.maximum(np.hypot(es_r, es_i), 1e-12)
    A = np.column_stack([np.ones_like(xs), xs, xs ** 2, -xs * zs])
    coef, _, _, _ = np.linalg.lstsq(A * w[:, None], zs * w, rcond=None)
    return complex(coef[0])


def pade12_c(xs: np.ndarray, zs: np.ndarray) -> complex:
    return pade_mn_lin(xs, zs, 1, 2)[0]


def pade_mn_nls(xs: np.ndarray, zs: np.ndarray, m_deg: int, n_deg: int) -> complex:
    _, c0 = pade_mn_lin(xs, zs, m_deg, n_deg)
    n_p = m_deg + 1 + n_deg
    p0 = np.concatenate([c0.real, c0.imag])

    def resid(p):
        c = p[:n_p] + 1j * p[n_p:]
        a = c[: m_deg + 1]
        b = c[m_deg + 1 :]
        num = np.zeros_like(xs, dtype=np.complex128)
        for j, aj in enumerate(a):
            num += aj * (xs ** j)
        den = np.ones_like(xs, dtype=np.complex128)
        for k, bk in enumerate(b, start=1):
            den += bk * (xs ** k)
        diff = num / den - zs
        return np.concatenate([diff.real, diff.imag])

    res = optimize.least_squares(resid, p0, method="lm", xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=1000)
    c = res.x[:n_p] + 1j * res.x[n_p:]
    return complex(c[0])


def poly_avg_c(xs: np.ndarray, zs: np.ndarray) -> complex:
    v1 = complex(np.polyfit(xs, zs.real, 1)[-1], np.polyfit(xs, zs.imag, 1)[-1])
    v2 = complex(np.polyfit(xs, zs.real, 2)[-1], np.polyfit(xs, zs.imag, 2)[-1])
    return 0.5 * (v1 + v2)


def eval_cf_arrays(mod: PipiPWaveModel, L: float, E_tgt: float, eps_arr: np.ndarray, k_cut: float = 48.0):
    """Fast vectorized evaluation of closed-form pole-only and yf_full M_1 and F_pi at a given L."""
    s_vals, E_s, k_s, W_s, v_s, u_s, omega_s, g_num = mod.fv_shells(L, k_cut=k_cut)
    j0 = int(np.argmin(np.abs(E_s - E_tgt)))
    E0 = float(E_s[j0])
    p0 = float(k_s[j0])
    u0 = float(u_s[j0])
    pref = -(4.0 / 3.0) * (mod.g_bare ** 2) * (p0 ** 2) * (u0 ** 2) / E0
    A0 = mod.g_bare * u0 / math.sqrt(E0)
    v2 = v_s ** 2
    f0 = -mod.M0 + np.sum(v2 / E_s)
    fp0 = 1.0 + np.sum(v2 / (E_s ** 2))
    G0 = np.sum(g_num / (-E_s))
    H0 = pref / f0
    Hp0 = H0 * (2.0 / E0 - fp0 / f0)

    Mp, My, Fp, Fy = [], [], [], []
    for e in eps_arr:
        ef = float(e)
        z = complex(E0, ef)
        f_z = z - mod.M0 - np.sum(v2 / (z - E_s))
        G_z = np.sum(g_num / (z - E_s))
        Mp.append(pref / f_z)
        My.append(((E0 / z) ** 2) * (pref / f_z) + (ef ** 2) * (H0 / (z ** 2) + Hp0 / z))
        Fp.append(1.0 + A0 * (mod.F0 + G_z) / f_z)
        Fy.append(1.0 + (E0 / z) * A0 * (mod.F0 + G_z) / f_z + (1j * ef / z) * A0 * (mod.F0 + G0) / f0)
    return E0, p0, np.array(Mp), np.array(My), np.array(Fp), np.array(Fy)


# ---------------------------------------------------------------------------
# G1: Exact Cauchy residue check for yf_full=True
# ---------------------------------------------------------------------------

def run_g1_cauchy(m_d200: PipiPWaveModel, spec_cache: dict) -> dict:
    print("=== G1: Exact Cauchy residue check for yf_full=True ===")
    cauchy_rows = []
    for L in [4.1515, 6.0, 12.0]:
        d_yf = m_d200.fv_spectral_weights(L, 3.877, k_cut=54.0, yf_full=True)
        cf_yf = m_d200.fv_closed_form(L, 3.877, 0.5, k_cut=54.0, yf_full=True)
        Ms = m_d200.exact_smeared_from_weights(d_yf, 0.5, "22")
        Fs = m_d200.exact_smeared_from_weights(d_yf, 0.5, "02")
        row = {
            "L": L,
            "n_shells": d_yf["n_shells"],
            "M1_yf_sum_minus_cf": float(abs(Ms - cf_yf["M1"])),
            "Fpi_yf_sum_minus_cf": float(abs(Fs - cf_yf["Fpi"])),
        }
        cauchy_rows.append(row)
        print(f"  L={L:6.4f} (k_cut=54): |M_yf_sum - cf|={row['M1_yf_sum_minus_cf']:.2e}, "
              f"|F_yf_sum - cf|={row['Fpi_yf_sum_minus_cf']:.2e}")

    # Direct verification of discrete eigenstate sum vs closed form on [4/L, 1.0] at L=8, 12, 16, 24
    discrete_fit_check = []
    for L in [8.0, 12.0, 16.0, 24.0]:
        if L not in spec_cache:
            spec_cache[L] = m_d200.fv_spectrum(L, k_cut=48.0)
        d_yf = m_d200.fv_spectral_weights(L, 3.877, k_cut=48.0, yf_full=True, spectrum=spec_cache[L])
        E0 = d_yf["E_cm"]
        p0 = math.sqrt(0.25 * E0 * E0 - 1.0)
        ef = np.linspace(4.0 / L, min(p0, 1.0), 12)
        My_sum = np.array([m_d200.exact_smeared_from_weights(d_yf, float(e), "22") for e in ef])
        Fy_sum = np.array([m_d200.exact_smeared_from_weights(d_yf, float(e), "02") for e in ef])
        _, _, _, My_cf, _, Fy_cf = eval_cf_arrays(m_d200, L, 3.877, ef, k_cut=48.0)
        Mex = m_d200.M1_inf(complex(E0, 0.0))
        Fex = m_d200.Fpi_inf(complex(E0, 0.0))
        row = {
            "L": L, "E0": E0, "eps_lo": float(ef[0]), "eps_hi": float(ef[-1]),
            "max_M_sum_minus_cf": float(np.max(np.abs(My_sum - My_cf))),
            "max_F_sum_minus_cf": float(np.max(np.abs(Fy_sum - Fy_cf))),
            "M_yf_p01_sum_rel": float(abs(pade01_extrap(ef, My_sum) - Mex) / abs(Mex)),
            "M_yf_p11_sum_rel": float(abs(pade11_extrap(ef, My_sum) - Mex) / abs(Mex)),
            "M_yf_p21_sum_rel": float(abs(pade21_c(ef, My_sum) - Mex) / abs(Mex)),
            "F_yf_p11_sum_rel": float(abs(pade11_extrap(ef, Fy_sum) - Fex) / abs(Fex)),
        }
        discrete_fit_check.append(row)
        print(f"  Discrete sum check L={L:4.1f}: max|dM|={row['max_M_sum_minus_cf']:.2e}, max|dF|={row['max_F_sum_minus_cf']:.2e} | "
              f"M_yf [0/1]={row['M_yf_p01_sum_rel']:.4f}, [1/1]={row['M_yf_p11_sum_rel']:.4f}, [2/1]={row['M_yf_p21_sum_rel']:.4f} | "
              f"F_yf [1/1]={row['F_yf_p11_sum_rel']:.4f}")

    return {"cauchy_k54": cauchy_rows, "discrete_fit_check": discrete_fit_check}


# ---------------------------------------------------------------------------
# G2: Complete noiseless extrapolation tables (pole-only vs yf_full=True)
# ---------------------------------------------------------------------------

def run_g2_noiseless(m_d200: PipiPWaveModel) -> dict:
    print("\n=== G2: Noiseless eps->0+ extrapolations: pole-only vs yf_full=True ===")
    cases = [
        ("CLS-D200_peak", m_d200, 3.877),
        ("CLS-D200_below", m_d200, 3.000),
        ("CLS-D200_above", m_d200, 4.600),
        ("BBH-2026_peak", PipiPWaveModel(5.000, 6.00, 12.0, name="BBH-2026"), 5.000),
        ("Phys-rho_peak", PipiPWaveModel(5.540, 5.98, 12.0, name="Phys-rho"), 5.540),
    ]
    L_list = [6.0, 8.0, 12.0, 16.0, 20.0, 24.0, 32.0, 48.0]
    out = {}

    for cname, mod, E_tgt in cases:
        rows = []
        for L in L_list:
            # First get E0, p0 for [4/L, 1.0] window
            E0_tmp, p0_tmp, _, _, _, _ = eval_cf_arrays(mod, L, E_tgt, np.array([0.5]))
            eps_lo = 4.0 / L
            eps_hi = min(p0_tmp, 1.0)
            if eps_hi <= eps_lo * 1.05:
                eps_hi = min(eps_lo + 0.35, 1.2)
            win_map = {
                "eq89": np.linspace(eps_lo, eps_hi, 12),
                "hi_5pt": np.array([0.5, 0.75, 1.0, 1.25, 1.5]),
                "hi_4pt": np.array([0.5, 0.75, 1.0, 1.5]),
                "wide_4pt": np.array([1.0, 1.5, 2.0, 2.5]),
                "wide_5pt": np.array([1.0, 1.5, 2.0, 2.5, 3.0]),
            }
            Mex = mod.M1_inf(complex(E0_tmp, 0.0))
            Fex = mod.Fpi_inf(complex(E0_tmp, 0.0))
            rM = lambda v: float(abs(v - Mex) / abs(Mex))
            rF = lambda v: float(abs(v - Fex) / abs(Fex))

            win_res = {}
            for wname, ef in win_map.items():
                _, _, Mp, My, Fp, Fy = eval_cf_arrays(mod, L, E_tgt, ef)
                win_res[wname] = {
                    "eps_lo": float(ef[0]), "eps_hi": float(ef[-1]), "n_pts": int(len(ef)),
                    "M_pole_poly": rM(poly_avg_c(ef, Mp)),
                    "M_pole_p01": rM(pade01_extrap(ef, Mp)),
                    "M_pole_p02": rM(pade02_extrap(ef, Mp)),
                    "M_pole_p11": rM(pade11_extrap(ef, Mp)),
                    "M_pole_p21": rM(pade21_c(ef, Mp)),
                    "M_yf_poly": rM(poly_avg_c(ef, My)),
                    "M_yf_p01": rM(pade01_extrap(ef, My)),
                    "M_yf_p02": rM(pade02_extrap(ef, My)),
                    "M_yf_p11_lin": rM(pade11_extrap(ef, My)),
                    "M_yf_p11_nls": rM(pade_mn_nls(ef, My, 1, 1)),
                    "M_yf_p12_lin": rM(pade12_c(ef, My)),
                    "M_yf_p21_lin": rM(pade21_c(ef, My)),
                    "M_yf_p21_nls": rM(pade_mn_nls(ef, My, 2, 1)),
                    "F_pole_poly": rF(poly_avg_c(ef, Fp)),
                    "F_pole_p11": rF(pade11_extrap(ef, Fp)),
                    "F_pole_p21": rF(pade21_c(ef, Fp)),
                    "F_yf_poly": rF(poly_avg_c(ef, Fy)),
                    "F_yf_p11_lin": rF(pade11_extrap(ef, Fy)),
                    "F_yf_p11_nls": rF(pade_mn_nls(ef, Fy, 1, 1)),
                    "F_yf_p21_lin": rF(pade21_c(ef, Fy)),
                }
            rows.append({"L": L, "E0": E0_tmp, "windows": win_res})

        out[cname] = rows
        print(f"  {cname}:")
        for r in rows:
            if r["L"] in (8.0, 12.0, 16.0, 24.0, 32.0, 48.0):
                w0 = r["windows"]["eq89"]
                w5 = r["windows"]["hi_5pt"]
                ww = r["windows"]["wide_4pt"]
                print(f"    L={r['L']:4.1f} eq89: Mp[0/1]={w0['M_pole_p01']:.4f} | "
                      f"Myf poly={w0['M_yf_poly']:.3f} [0/1]={w0['M_yf_p01']:.4f} [1/1]={w0['M_yf_p11_lin']:.4f} [2/1]={w0['M_yf_p21_lin']:.4f} | "
                      f"hi5 [2/1]={w5['M_yf_p21_lin']:.4f} wide4 [2/1]={ww['M_yf_p21_lin']:.4f} | "
                      f"F eq89 pole/yf [1/1]={w0['F_pole_p11']:.4f}/{w0['F_yf_p11_lin']:.4f}")
    return out


# ---------------------------------------------------------------------------
# G3: Section 3.5 operator-independence extrapolation table (L = 16, 20, 24)
# ---------------------------------------------------------------------------

def run_g3_operator_extrap(m_d200: PipiPWaveModel, spec_cache: dict) -> dict:
    print("\n=== G3: Section 3.5 operator-independence extrapolations (L=16, 20, 24) ===")
    variants = [
        ("pole_only", False, None),
        ("yf_full", True, None),
        ("op_mu2", False, 2.0),
        ("op_mu4", False, 4.0),
        ("yf_op2", True, 2.0),
    ]
    out = {}
    for L in [16.0, 20.0, 24.0]:
        if L not in spec_cache:
            spec_cache[L] = m_d200.fv_spectrum(L, k_cut=48.0)
        spec = spec_cache[L]
        datas = {name: m_d200.fv_spectral_weights(L, 3.877, k_cut=48.0, yf_full=yf, op_mu=op, spectrum=spec)
                 for name, yf, op in variants}
        E0 = datas["pole_only"]["E_cm"]
        p0 = math.sqrt(0.25 * E0 * E0 - 1.0)
        Mex = m_d200.M1_inf(complex(E0, 0.0))
        Fex = m_d200.Fpi_inf(complex(E0, 0.0))
        rM = lambda v: float(abs(v - Mex) / abs(Mex))
        rF = lambda v: float(abs(v - Fex) / abs(Fex))

        win_map = {
            "eq89": np.linspace(4.0 / L, min(p0, 1.0), 12),
            "hi_5pt": np.array([0.5, 0.75, 1.0, 1.25, 1.5]),
        }
        L_rows = {}
        for name, yf, op in variants:
            d = datas[name]
            v_res = {}
            for wname, ef in win_map.items():
                Mv = np.array([m_d200.exact_smeared_from_weights(d, float(e), "22") for e in ef])
                Fv = np.array([m_d200.exact_smeared_from_weights(d, float(e), "02") for e in ef])
                v_res[wname] = {
                    "M_poly": rM(poly_avg_c(ef, Mv)),
                    "M_p01": rM(pade01_extrap(ef, Mv)),
                    "M_p11": rM(pade11_extrap(ef, Mv)),
                    "M_p21": rM(pade21_c(ef, Mv)),
                    "F_poly": rF(poly_avg_c(ef, Fv)),
                    "F_p11": rF(pade11_extrap(ef, Fv)),
                    "F_p21": rF(pade21_c(ef, Fv)),
                }
            L_rows[name] = v_res
        out[f"L{int(L)}"] = {"L": L, "E0": E0, "variants": L_rows}
        print(f"  L={L:.0f} (E0={E0:.5f}):")
        for wname in ("eq89", "hi_5pt"):
            print(f"    Window {wname}:")
            for name, _, _ in variants:
                vr = L_rows[name][wname]
                print(f"      {name:10s}: M poly={vr['M_poly']:.4f} [0/1]={vr['M_p01']:.4f} [1/1]={vr['M_p11']:.4f} [2/1]={vr['M_p21']:.4f} | "
                      f"F [1/1]={vr['F_p11']:.4f} [2/1]={vr['F_p21']:.4f}")
    return out


# ---------------------------------------------------------------------------
# G4: Full 400-draw noisy HLT + Oracle + exact lam=0 separation for yf_full
# ---------------------------------------------------------------------------

def analyze_yf_channel_mc(
    label: str,
    L: float,
    E0: float,
    C_exact: np.ndarray,
    exact_L_map: dict[float, complex],
    exact_inf0: complex,
    caches: dict[float, HLTCache],
    is_02: bool,
    eta_list: list[float],
    eps_all: list[float],
    lam0_map: dict[float, complex] | None = None,
    n_mc: int = 400,
    seed: int = 900,
) -> dict:
    rng = np.random.default_rng(seed)
    tau0 = 0.26
    ts = caches[eps_all[0]].ts
    print(f"\n  --- {label} (L={L:.0f}, E0={E0:.5f}) ---")

    eta_results = []
    for eta0 in eta_list:
        cov = build_cov(C_exact, ts, tau0, eta0, rho_corr=0.85, mode="parisi_lepage")
        C_draws = rng.multivariate_normal(C_exact, cov, size=n_mc)

        ora_mean: dict[float, complex] = {}
        ora_draws: dict[float, np.ndarray] = {}
        sa_draws: dict[float, np.ndarray] = {}
        sa_err: dict[float, tuple[np.ndarray, np.ndarray]] = {}
        fixed_rows = []

        for eps in eps_all:
            h = caches[eps]
            exL = exact_L_map[eps]
            if is_02:
                r_re = precompute_ridge(h, "cauchy_re", cov, eps)
                r_im = precompute_ridge(h, "cauchy_im", cov, eps)
            else:
                r_re = precompute_ridge(h, "cauchy_im", cov, -(eps ** 2))
                r_im = precompute_ridge(h, "cauchy_re", cov, eps ** 2)

            vm_re = r_re["G"] @ C_exact
            vm_im = r_im["G"] @ C_exact
            i_re, om_re, os_re, ob_re, _ = pick_oracle(vm_re, r_re["stats"], exL.real)
            i_im, om_im, os_im, ob_im, _ = pick_oracle(vm_im, r_im["stats"], exL.imag)
            ora_mean[eps] = complex(om_re, om_im)
            ora_draws[eps] = (C_draws @ r_re["G"][i_re]) + 1j * (C_draws @ r_im["G"][i_im])

            vd_re = C_draws @ r_re["G"].T
            vd_im = C_draws @ r_im["G"].T
            sv_re, _, _, se_re = pick_sa_batch(vd_re, r_re["stats"], r_re["Asqrts"])
            sv_im, _, _, se_im = pick_sa_batch(vd_im, r_im["stats"], r_im["Asqrts"])
            sa_draws[eps] = sv_re + 1j * sv_im
            sa_err[eps] = (se_re, se_im)

            eb = abs(exL - exact_inf0) / abs(exact_inf0)
            lam0_vsL = None if (lam0_map is None or eps not in lam0_map) else abs(lam0_map[eps] - exL) / abs(exL)
            fixed_rows.append({
                "eps": eps, "eps_over_Ecm": eps / E0,
                "smearing_bias": float(eb),
                "lam0_N24_vsL": lam0_vsL,
                "ora_reg_vsL": math.hypot(ob_re, ob_im) / abs(exL),
                "ora_stat_vsL": math.hypot(os_re, os_im) / abs(exL),
                "ora_vsL": summary_stats(np.abs(ora_draws[eps] - exL) / abs(exL)),
                "ora_vsInf": summary_stats(np.abs(ora_draws[eps] - exact_inf0) / abs(exact_inf0)),
                "sa_vsL": summary_stats(np.abs(sa_draws[eps] - exL) / abs(exL)),
                "sa_vsInf": summary_stats(np.abs(sa_draws[eps] - exact_inf0) / abs(exact_inf0)),
            })

        extraps = []
        if all(e in eps_all for e in [0.5, 0.75, 1.0]):
            extraps.append(evaluate_extrapolation_family(
                "linear_0.5_1.0", [0.5, 0.75, 1.0], ols_lin_c, wls_lin_c,
                exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
            ))
        if is_02:
            if all(e in eps_all for e in [0.5, 0.75, 1.0, 1.5]):
                extraps.append(evaluate_extrapolation_family(
                    "pade11_0.5_1.5", [0.5, 0.75, 1.0, 1.5], pade11_c, w_pade11_c,
                    exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
                ))
            if all(e in eps_all for e in [0.5, 0.75, 1.0, 1.25, 1.5]):
                extraps.append(evaluate_extrapolation_family(
                    "pade21_5pt_0.5_1.5", [0.5, 0.75, 1.0, 1.25, 1.5], pade21_c, w_pade21_c,
                    exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
                ))
        else:
            if all(e in eps_all for e in [0.5, 0.75, 1.0, 1.5]):
                extraps.append(evaluate_extrapolation_family(
                    "pade01_0.5_1.5", [0.5, 0.75, 1.0, 1.5], ols_pade01_c, w_pade01_c,
                    exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
                ))
                extraps.append(evaluate_extrapolation_family(
                    "pade11_0.5_1.5", [0.5, 0.75, 1.0, 1.5], pade11_c, w_pade11_c,
                    exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
                ))
                extraps.append(evaluate_extrapolation_family(
                    "pade21_4pt_0.5_1.5", [0.5, 0.75, 1.0, 1.5], pade21_c, w_pade21_c,
                    exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
                ))
            if all(e in eps_all for e in [0.5, 0.75, 1.0, 1.25, 1.5]):
                extraps.append(evaluate_extrapolation_family(
                    "pade21_5pt_0.5_1.5", [0.5, 0.75, 1.0, 1.25, 1.5], pade21_c, w_pade21_c,
                    exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
                ))
            if all(e in eps_all for e in [1.0, 1.5, 2.0, 2.5, 3.0]):
                extraps.append(evaluate_extrapolation_family(
                    "pade21_5pt_1.0_3.0", [1.0, 1.5, 2.0, 2.5, 3.0], pade21_c, w_pade21_c,
                    exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
                ))

        eta_results.append({"eta0": eta0, "fixed_eps": fixed_rows, "extrapolations": extraps})
        r10 = [r for r in fixed_rows if r["eps"] == 1.0][0]
        print(f"    eta={eta0:.0e} | eps=1.0: ora(L/inf)={r10['ora_vsL']['rms']:.3f}/{r10['ora_vsInf']['rms']:.3f}, "
              f"SA_med(L/inf)={r10['sa_vsL']['med']:.3f}/{r10['sa_vsInf']['med']:.3f}")
        for ex in extraps:
            l0s = "-" if ex["lam0_N24"] is None else f"{ex['lam0_N24']['basis_shift_rel']:.3f}"
            print(f"      {ex['name']:20s}: noiseless={ex['noiseless_extrap_bias']:.3f}, lam0={l0s} | "
                  f"ora(reg={ex['oracle_reg_shift']:.3f}, stat_m={ex['oracle_stat']['med']:.3f}, "
                  f"hlt_m={ex['oracle_hlt_only']['med']:.3f}, tot_m={ex['oracle_tot']['med']:.3f}) | "
                  f"pure_stat={ex['pure_stat_only']['med']:.3f} | "
                  f"SA_WLS(hlt/tot)={ex['sa_wls_hlt_only']['med']:.3f}/{ex['sa_wls_tot']['med']:.3f}")

    return {
        "label": label, "L": L, "E0": E0,
        "exact_inf_E0": [exact_inf0.real, exact_inf0.imag],
        "exact_L": {str(e): [exact_L_map[e].real, exact_L_map[e].imag] for e in eps_all},
        "eta_tiers": eta_results,
    }


def run_g4_and_g5(m_d200: PipiPWaveModel, spec_cache: dict) -> tuple[dict, dict]:
    print("\n=== G4: Full Yang-Feldman 400-draw MC + Oracle + exact lam=0 separation (L=16) ===")
    L = 16.0
    N = 24
    tau0 = 0.26
    if L not in spec_cache:
        spec_cache[L] = m_d200.fv_spectrum(L, k_cut=48.0)
    d_yf = m_d200.fv_spectral_weights(L, 3.877, k_cut=48.0, yf_full=True, spectrum=spec_cache[L])
    E0 = d_yf["E_cm"]
    F_inf = m_d200.Fpi_inf(complex(E0, 0.0))
    M_inf = m_d200.M1_inf(complex(E0, 0.0))

    eps_all = [0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0]
    eps_5pt = [0.5, 0.75, 1.0, 1.25, 1.5]
    caches = {e: HLTCache(N=N, tau0=tau0, E_cm=E0, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_all}
    ts = caches[1.0].ts
    C02_yf = build_correlator(d_yf["eigs"], d_yf["w_02"], ts, tau0)
    C22_yf = build_correlator(d_yf["eigs"], d_yf["w_22"], ts, tau0, sub_disc=(E0, d_yf["disc_coeff"]))
    exF = {e: m_d200.exact_smeared_from_weights(d_yf, e, "02") for e in eps_all}
    exM = {e: m_d200.exact_smeared_from_weights(d_yf, e, "22") for e in eps_all}

    print("  Computing exact lam=0 (mpmath) finite-basis baselines at N=24 and N=32 for yf_full...")
    lam0_F_24 = compute_lam0_mp(d_yf, E0, eps_all, N=24, tau0=tau0, dps=120, which="F_pi")
    lam0_M_24 = compute_lam0_mp(d_yf, E0, eps_all, N=24, tau0=tau0, dps=120, which="M_1")
    lam0_F_32 = compute_lam0_mp(d_yf, E0, eps_5pt, N=32, tau0=tau0, dps=140, which="F_pi")
    lam0_M_32 = compute_lam0_mp(d_yf, E0, eps_5pt, N=32, tau0=tau0, dps=140, which="M_1")

    xs5 = np.array(eps_5pt)
    xs4 = np.array([0.5, 0.75, 1.0, 1.5])
    M_p21_ex5 = pade21_c(xs5, np.array([exM[e] for e in eps_5pt]))
    F_p11_ex4 = pade11_c(xs4, np.array([exF[e] for e in xs4]))
    lam0_n_conv = {
        "N24_M_yf_fixed_vsL": {str(e): abs(lam0_M_24[e] - exM[e]) / abs(exM[e]) for e in eps_5pt},
        "N32_M_yf_fixed_vsL": {str(e): abs(lam0_M_32[e] - exM[e]) / abs(exM[e]) for e in eps_5pt},
        "N24_F_yf_fixed_vsL": {str(e): abs(lam0_F_24[e] - exF[e]) / abs(exF[e]) for e in eps_5pt},
        "N32_F_yf_fixed_vsL": {str(e): abs(lam0_F_32[e] - exF[e]) / abs(exF[e]) for e in eps_5pt},
        "N24_M_yf_p21_5pt_shift": abs(pade21_c(xs5, np.array([lam0_M_24[e] for e in eps_5pt])) - M_p21_ex5) / abs(M_inf),
        "N32_M_yf_p21_5pt_shift": abs(pade21_c(xs5, np.array([lam0_M_32[e] for e in eps_5pt])) - M_p21_ex5) / abs(M_inf),
        "N24_F_yf_p11_4pt_shift": abs(pade11_c(xs4, np.array([lam0_F_24[e] for e in xs4])) - F_p11_ex4) / abs(F_inf),
        "N32_F_yf_p11_4pt_shift": abs(pade11_c(xs4, np.array([lam0_F_32[e] for e in xs4])) - F_p11_ex4) / abs(F_inf),
    }
    print(f"  yf_full lam=0 basis convergence: M_yf [2/1] 5pt N=24->N=32: "
          f"{lam0_n_conv['N24_M_yf_p21_5pt_shift']:.3f} -> {lam0_n_conv['N32_M_yf_p21_5pt_shift']:.3f} | "
          f"F_yf [1/1] 4pt: {lam0_n_conv['N24_F_yf_p11_4pt_shift']:.3f} -> {lam0_n_conv['N32_F_yf_p11_4pt_shift']:.3f}")

    g4_F = analyze_yf_channel_mc("rho_Fpi_yf", 16.0, E0, C02_yf, exF, F_inf, caches, True,
                                 [1e-3, 1e-5, 1e-7, 1e-8], eps_all, lam0_map=lam0_F_24, seed=911)
    g4_M = analyze_yf_channel_mc("rho_M1_yf", 16.0, E0, C22_yf, exM, M_inf, caches, False,
                                 [1e-3, 1e-5, 1e-7, 1e-8], eps_all, lam0_map=lam0_M_24, seed=922)

    g4 = {
        "L": 16.0, "N": N, "tau0": tau0, "alpha": -0.5, "E0": E0,
        "lam0_N24_vs_N32": lam0_n_conv,
        "rho_Fpi_yf": g4_F,
        "rho_M1_yf": g4_M,
    }

    # --- G5: Unbiased leverage MC + Robustness (N=32, EA, L=24, Phys-rho) ---
    print("\n=== G5: Unbiased leverage MC & robustness for yf_full [2/1] ===")
    rng = np.random.default_rng(20261231)
    n_lev = 2000

    uniform_lev = []
    for wname, win in [("5pt[0.5,1.5]", eps_5pt), ("4pt[0.5,1.5]", [0.5, 0.75, 1.0, 1.5]),
                       ("5pt[1.0,3.0]", [1.0, 1.5, 2.0, 2.5, 3.0])]:
        xs = np.array(win)
        Ma = np.array([exM[e] for e in win])
        Fa = np.array([exF[e] for e in win])
        Mp21_ex = pade21_c(xs, Ma)
        Fp11_ex = pade11_c(xs, Fa)
        for sig in [0.001, 0.005, 0.01, 0.02, 0.05]:
            nm = (rng.normal(0, sig / math.sqrt(2), (n_lev, len(win))) +
                  1j * rng.normal(0, sig / math.sqrt(2), (n_lev, len(win)))) * np.abs(Ma)[None, :]
            nf = (rng.normal(0, sig / math.sqrt(2), (n_lev, len(win))) +
                  1j * rng.normal(0, sig / math.sqrt(2), (n_lev, len(win)))) * np.abs(Fa)[None, :]
            dM = np.array([pade21_c(xs, Ma + nm[k]) for k in range(n_lev)])
            dF = np.array([pade11_c(xs, Fa + nf[k]) for k in range(n_lev)])
            row = {
                "window": wname, "sig_rel": sig,
                "M_yf_p21_shift": summary_stats(np.abs(dM - Mp21_ex) / abs(M_inf)),
                "M_yf_p21_tot": summary_stats(np.abs(dM - M_inf) / abs(M_inf)),
                "F_yf_p11_shift": summary_stats(np.abs(dF - Fp11_ex) / abs(F_inf)),
                "F_yf_p11_tot": summary_stats(np.abs(dF - F_inf) / abs(F_inf)),
            }
            # NLS cross-check on 300 draws for 5pt[0.5,1.5]
            if wname == "5pt[0.5,1.5]" and sig in (0.001, 0.005, 0.01):
                dM_nls = np.array([pade_mn_nls(xs, Ma + nm[k], 2, 1) for k in range(300)])
                row["M_yf_p21_nls_tot_med"] = float(np.median(np.abs(dM_nls - M_inf)) / abs(M_inf))
                row["M_yf_p21_nls_shift_med"] = float(np.median(np.abs(dM_nls - Mp21_ex)) / abs(M_inf))
            uniform_lev.append(row)
            print(f"  Unbiased {wname:12s} sig={sig:.3f}: M_yf[2/1] sh_med={row['M_yf_p21_shift']['med']:.4f} "
                  f"(kappa={row['M_yf_p21_shift']['med']/sig:.1f}), tot_med={row['M_yf_p21_tot']['med']:.4f} | "
                  f"F_yf[1/1] tot_med={row['F_yf_p11_tot']['med']:.4f}")

    # Oracle-RMSE-matched unbiased endpoint noise
    ora_unbiased = []
    for eta0 in [1e-3, 1e-5, 1e-7]:
        tM = [t for t in g4_M["eta_tiers"] if t["eta0"] == eta0][0]
        tF = [t for t in g4_F["eta_tiers"] if t["eta0"] == eta0][0]
        sigM_map = {r["eps"]: r["ora_vsL"]["rms"] for r in tM["fixed_eps"]}
        sigF_map = {r["eps"]: r["ora_vsL"]["rms"] for r in tF["fixed_eps"]}
        for wname, win in [("5pt[0.5,1.5]", eps_5pt), ("5pt[1.0,3.0]", [1.0, 1.5, 2.0, 2.5, 3.0])]:
            xs = np.array(win)
            Ma = np.array([exM[e] for e in win])
            Fa = np.array([exF[e] for e in win])
            sM = np.array([sigM_map[e] for e in win])
            sF = np.array([sigF_map[e] for e in win])
            Mp21_ex = pade21_c(xs, Ma)
            Fp11_ex = pade11_c(xs, Fa)
            nm = (rng.normal(0, 1.0 / math.sqrt(2), (n_lev, len(win))) +
                  1j * rng.normal(0, 1.0 / math.sqrt(2), (n_lev, len(win)))) * (sM * np.abs(Ma))[None, :]
            nf = (rng.normal(0, 1.0 / math.sqrt(2), (n_lev, len(win))) +
                  1j * rng.normal(0, 1.0 / math.sqrt(2), (n_lev, len(win)))) * (sF * np.abs(Fa))[None, :]
            dM = np.array([w_pade21_c(xs, Ma + nm[k], sM * np.abs(Ma) / math.sqrt(2), sM * np.abs(Ma) / math.sqrt(2)) for k in range(n_lev)])
            dF = np.array([w_pade11_c(xs, Fa + nf[k], sF * np.abs(Fa) / math.sqrt(2), sF * np.abs(Fa) / math.sqrt(2)) for k in range(n_lev)])
            row = {
                "eta0": eta0, "window": wname,
                "M_sig_endpoints": sM.tolist(), "F_sig_endpoints": sF.tolist(),
                "M_yf_p21_shift": summary_stats(np.abs(dM - Mp21_ex) / abs(M_inf)),
                "M_yf_p21_tot": summary_stats(np.abs(dM - M_inf) / abs(M_inf)),
                "F_yf_p11_shift": summary_stats(np.abs(dF - Fp11_ex) / abs(F_inf)),
                "F_yf_p11_tot": summary_stats(np.abs(dF - F_inf) / abs(F_inf)),
            }
            ora_unbiased.append(row)
            print(f"  Unbiased oracle-RMSE {wname:12s} eta={eta0:.0e}: "
                  f"M_yf[2/1] tot_med={row['M_yf_p21_tot']['med']:.3f} [IQR {row['M_yf_p21_tot']['q25']:.3f},{row['M_yf_p21_tot']['q75']:.3f}] | "
                  f"F_yf[1/1] tot_med={row['F_yf_p11_tot']['med']:.3f}")

    # Robustness 1: N=32 noisy check at L=16, eta0 in {1e-5, 1e-7}
    print("  Robustness: N=32 noisy HLT on M_yf [2/1] 5pt[0.5,1.5]...")
    c32 = {e: HLTCache(N=32, tau0=tau0, E_cm=E0, eps=e, E0=2.0, alpha=-0.5, dps=110) for e in eps_5pt}
    ts32 = c32[1.0].ts
    C22_32 = build_correlator(d_yf["eigs"], d_yf["w_22"], ts32, tau0, sub_disc=(E0, d_yf["disc_coeff"]))
    C02_32 = build_correlator(d_yf["eigs"], d_yf["w_02"], ts32, tau0)
    exps16 = np.linspace(0.0, -30.0, 16)
    rng32 = np.random.default_rng(932)
    n32_rows = []
    for eta0 in [1e-5, 1e-7]:
        cov22 = build_cov(C22_32, ts32, tau0, eta0, rho_corr=0.85)
        cov02 = build_cov(C02_32, ts32, tau0, eta0, rho_corr=0.85)
        C22_d = rng32.multivariate_normal(C22_32, cov22, size=400)
        C02_d = rng32.multivariate_normal(C02_32, cov02, size=400)
        Md, Fd = {}, {}
        for e in eps_5pt:
            rMr, rMi = precompute_ridge_exps(c32[e], cov22, exps16, -(e ** 2), e ** 2, swap_kernels=True)
            rFr, rFi = precompute_ridge_exps(c32[e], cov02, exps16, e, e, swap_kernels=False)
            iMr, *_ = pick_oracle(rMr["G"] @ C22_32, rMr["stats"], exM[e].real)
            iMi, *_ = pick_oracle(rMi["G"] @ C22_32, rMi["stats"], exM[e].imag)
            iFr, *_ = pick_oracle(rFr["G"] @ C02_32, rFr["stats"], exF[e].real)
            iFi, *_ = pick_oracle(rFi["G"] @ C02_32, rFi["stats"], exF[e].imag)
            Md[e] = (C22_d @ rMr["G"][iMr]) + 1j * (C22_d @ rMi["G"][iMi])
            Fd[e] = (C02_d @ rFr["G"][iFr]) + 1j * (C02_d @ rFi["G"][iFi])
        dM21 = np.array([pade21_c(xs5, np.array([Md[e][k] for e in eps_5pt])) for k in range(400)])
        dF11 = np.array([pade11_c(xs4, np.array([Fd[e][k] for e in xs4])) for k in range(400)])
        row = {
            "eta0": eta0,
            "M_yf_eps1_ora_vsL": float(math.sqrt(float(np.mean(np.abs(Md[1.0] - exM[1.0]) ** 2))) / abs(exM[1.0])),
            "M_yf_p21_hlt": summary_stats(np.abs(dM21 - M_p21_ex5) / abs(M_inf)),
            "M_yf_p21_tot": summary_stats(np.abs(dM21 - M_inf) / abs(M_inf)),
            "F_yf_p11_hlt": summary_stats(np.abs(dF11 - F_p11_ex4) / abs(F_inf)),
            "F_yf_p11_tot": summary_stats(np.abs(dF11 - F_inf) / abs(F_inf)),
        }
        n32_rows.append(row)
        print(f"    N=32 eta={eta0:.0e}: M_yf(1.0)={row['M_yf_eps1_ora_vsL']:.3f}, "
              f"M_yf[2/1] hlt={row['M_yf_p21_hlt']['med']:.3f}, tot={row['M_yf_p21_tot']['med']:.3f} | "
              f"F_yf[1/1] hlt={row['F_yf_p11_hlt']['med']:.3f}")

    # Robustness 2: Oracle Eigenspace Analysis (EA) on M_yf & F_yf (L=16, N=24)
    print("  Robustness: Oracle EA on M_yf [2/1] & F_yf [1/1]...")
    for e in eps_5pt:
        caches[e].eigensystem()
    rng_ea = np.random.default_rng(944)
    ea_rows = []
    for eta0 in [1e-3, 1e-5, 1e-7]:
        cov22 = build_cov(C22_yf, ts, tau0, eta0, rho_corr=0.85)
        cov02 = build_cov(C02_yf, ts, tau0, eta0, rho_corr=0.85)
        C22_d = rng_ea.multivariate_normal(C22_yf, cov22, size=400)
        C02_d = rng_ea.multivariate_normal(C02_yf, cov02, size=400)
        Md, Fd = {}, {}
        for e in eps_5pt:
            h = caches[e]
            rMr = h.eigenspace_reconstruct("cauchy_im", C22_yf, cov=cov22)
            rMi = h.eigenspace_reconstruct("cauchy_re", C22_yf, cov=cov22)
            kMr, *_ = pick_oracle(-(e ** 2) * rMr["rho_k"], (e ** 2) * rMr["stat_k"], exM[e].real)
            kMi, *_ = pick_oracle((e ** 2) * rMi["rho_k"], (e ** 2) * rMi["stat_k"], exM[e].imag)
            Md[e] = (C22_d @ (-(e ** 2) * rMr["g_k"][kMr])) + 1j * (C22_d @ ((e ** 2) * rMi["g_k"][kMi]))
            rFr = h.eigenspace_reconstruct("cauchy_re", C02_yf, cov=cov02)
            rFi = h.eigenspace_reconstruct("cauchy_im", C02_yf, cov=cov02)
            kFr, *_ = pick_oracle(e * rFr["rho_k"], e * rFr["stat_k"], exF[e].real)
            kFi, *_ = pick_oracle(e * rFi["rho_k"], e * rFi["stat_k"], exF[e].imag)
            Fd[e] = (C02_d @ (e * rFr["g_k"][kFr])) + 1j * (C02_d @ (e * rFi["g_k"][kFi]))
        dM21 = np.array([pade21_c(xs5, np.array([Md[e][k] for e in eps_5pt])) for k in range(400)])
        dF11 = np.array([pade11_c(xs4, np.array([Fd[e][k] for e in xs4])) for k in range(400)])
        row = {
            "eta0": eta0,
            "M_yf_eps1_ea_vsL": float(math.sqrt(float(np.mean(np.abs(Md[1.0] - exM[1.0]) ** 2))) / abs(exM[1.0])),
            "M_yf_p21_hlt": summary_stats(np.abs(dM21 - M_p21_ex5) / abs(M_inf)),
            "M_yf_p21_tot": summary_stats(np.abs(dM21 - M_inf) / abs(M_inf)),
            "F_yf_eps1_ea_vsL": float(math.sqrt(float(np.mean(np.abs(Fd[1.0] - exF[1.0]) ** 2))) / abs(exF[1.0])),
            "F_yf_p11_hlt": summary_stats(np.abs(dF11 - F_p11_ex4) / abs(F_inf)),
            "F_yf_p11_tot": summary_stats(np.abs(dF11 - F_inf) / abs(F_inf)),
        }
        ea_rows.append(row)
        print(f"    EA eta={eta0:.0e}: M_yf(1.0)={row['M_yf_eps1_ea_vsL']:.3f}, M_yf[2/1] hlt={row['M_yf_p21_hlt']['med']:.3f} | "
              f"F_yf(1.0)={row['F_yf_eps1_ea_vsL']:.3f}, F_yf[1/1] hlt={row['F_yf_p11_hlt']['med']:.3f}")

    # Robustness 3: Volume cross-check at L=24 (eta0 = 1e-5)
    print("  Robustness: Volume check L=24 at eta0=1e-5...")
    d24 = m_d200.fv_spectral_weights(24.0, 3.877, k_cut=48.0, yf_full=True, spectrum=spec_cache[24.0])
    E24 = d24["E_cm"]
    c24 = {e: HLTCache(N=N, tau0=tau0, E_cm=E24, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_5pt}
    C22_24 = build_correlator(d24["eigs"], d24["w_22"], ts, tau0, sub_disc=(E24, d24["disc_coeff"]))
    C02_24 = build_correlator(d24["eigs"], d24["w_02"], ts, tau0)
    exM24 = {e: m_d200.exact_smeared_from_weights(d24, e, "22") for e in eps_5pt}
    exF24 = {e: m_d200.exact_smeared_from_weights(d24, e, "02") for e in eps_5pt}
    l24_M = analyze_yf_channel_mc("rho_M1_yf_L24", 24.0, E24, C22_24, exM24, m_d200.M1_inf(complex(E24, 0.0)),
                                  c24, False, [1e-5], eps_5pt, lam0_map=None, seed=955)
    l24_F = analyze_yf_channel_mc("rho_Fpi_yf_L24", 24.0, E24, C02_24, exF24, m_d200.Fpi_inf(complex(E24, 0.0)),
                                  c24, True, [1e-5], eps_5pt, lam0_map=None, seed=956)

    # Robustness 4: Physical-mass rho(770) with yf_full=True (L=16, N=24)
    print("  Robustness: Physical-mass rho(770) with yf_full=True (L=16)...")
    mp_mod = PipiPWaveModel(5.540, 5.98, 12.0, name="Phys-rho")
    dp = mp_mod.fv_spectral_weights(16.0, 5.540, k_cut=48.0, yf_full=True)
    Ep = dp["E_cm"]
    cp = {e: HLTCache(N=N, tau0=tau0, E_cm=Ep, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_5pt}
    C22_p = build_correlator(dp["eigs"], dp["w_22"], ts, tau0, sub_disc=(Ep, dp["disc_coeff"]))
    C02_p = build_correlator(dp["eigs"], dp["w_02"], ts, tau0)
    exMp = {e: mp_mod.exact_smeared_from_weights(dp, e, "22") for e in eps_5pt}
    exFp = {e: mp_mod.exact_smeared_from_weights(dp, e, "02") for e in eps_5pt}
    phys_M = analyze_yf_channel_mc("phys_rho_M1_yf", 16.0, Ep, C22_p, exMp, mp_mod.M1_inf(complex(Ep, 0.0)),
                                   cp, False, [1e-3, 1e-5, 1e-7], eps_5pt, lam0_map=None, seed=966)
    phys_F = analyze_yf_channel_mc("phys_rho_Fpi_yf", 16.0, Ep, C02_p, exFp, mp_mod.Fpi_inf(complex(Ep, 0.0)),
                                   cp, True, [1e-3, 1e-5, 1e-7], eps_5pt, lam0_map=None, seed=967)

    g5 = {
        "uniform_leverage": uniform_lev,
        "oracle_rmse_unbiased": ora_unbiased,
        "N32_noisy_check": n32_rows,
        "ea_yf_check": ea_rows,
        "L24_volume_check": {"M1_yf": l24_M, "Fpi_yf": l24_F},
        "phys_rho_yf": {"M1_yf": phys_M, "Fpi_yf": phys_F},
    }
    return g4, g5


def fit_kin3b(xs: np.ndarray, zs: np.ndarray, E0: float) -> complex:
    """3-complex-parameter Cauchy-structured fit for M_1^YF:
      M_1^YF(eps) = (E0/(E0+i*eps))^2 * a0/(1 + b1*eps) + c2 * eps^2 / (E0 + i*eps).
    """
    z = E0 + 1j * xs
    kfac = (E0 / z) ** 2
    yt = zs / kfac
    n_init = min(3, len(xs))
    c1, c0 = np.polyfit(xs[:n_init], 1.0 / yt[:n_init], 1)
    a0_init = 1.0 / c0
    b1_init = c1 / c0
    p0 = np.array([a0_init.real, b1_init.real, 0.0, a0_init.imag, b1_init.imag, 0.0])

    def resid(p):
        a0 = complex(p[0], p[3])
        b1 = complex(p[1], p[4])
        c2 = complex(p[2], p[5])
        pred = kfac * a0 / (1.0 + b1 * xs) + c2 * (xs ** 2) / z
        diff = pred - zs
        return np.concatenate([diff.real, diff.imag])

    res = optimize.least_squares(resid, p0, method="lm", xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=1500)
    return complex(res.x[0], res.x[3])


def run_g6_diagnostics(m_d200: PipiPWaveModel, spec_cache: dict) -> dict:
    print("\n=== G6: Cauchy-structured kin3b, relativistic LSZ, matched-abs-noise, & K_Re/unitarity checks ===")
    # --- G6a: kin3b noiseless across L=8..48 + 2000-draw unbiased leverage ---
    kin3b_noiseless = []
    for L in [8.0, 12.0, 16.0, 24.0, 32.0, 48.0]:
        E0, p0, _, _, _, _ = eval_cf_arrays(m_d200, L, 3.877, np.array([0.5]))
        Mex = m_d200.M1_inf(complex(E0, 0.0))
        rM = lambda v: float(abs(v - Mex) / abs(Mex))
        ef0 = np.linspace(4.0 / L, min(p0, 1.0), 12)
        ef5 = np.array([0.5, 0.75, 1.0, 1.25, 1.5])
        efw = np.array([1.0, 1.5, 2.0, 2.5])
        _, _, _, My0, _, _ = eval_cf_arrays(m_d200, L, 3.877, ef0)
        _, _, _, My5, _, _ = eval_cf_arrays(m_d200, L, 3.877, ef5)
        _, _, _, Myw, _, _ = eval_cf_arrays(m_d200, L, 3.877, efw)
        row = {
            "L": L, "E0": E0,
            "eq89_kin3b_rel": rM(fit_kin3b(ef0, My0, E0)),
            "hi5_kin3b_rel": rM(fit_kin3b(ef5, My5, E0)),
            "wide4_kin3b_rel": rM(fit_kin3b(efw, Myw, E0)),
        }
        kin3b_noiseless.append(row)
        print(f"  G6a kin3b L={L:4.1f}: eq89={row['eq89_kin3b_rel']:.4f}, hi5={row['hi5_kin3b_rel']:.4f}, wide4={row['wide4_kin3b_rel']:.4f}")

    # 2000-draw unbiased leverage for kin3b at L=16
    rng = np.random.default_rng(20261232)
    kin3b_lev = []
    for wname, win in [("5pt[0.5,1.5]", [0.5, 0.75, 1.0, 1.25, 1.5]), ("4pt[1.0,2.5]", [1.0, 1.5, 2.0, 2.5])]:
        ef = np.array(win)
        E0, _, _, My, _, _ = eval_cf_arrays(m_d200, 16.0, 3.877, ef)
        Mex = m_d200.M1_inf(complex(E0, 0.0))
        ex_k = fit_kin3b(ef, My, E0)
        for sig in [0.001, 0.005, 0.01, 0.05]:
            nm = (rng.normal(0, sig / math.sqrt(2), (2000, len(ef))) +
                  1j * rng.normal(0, sig / math.sqrt(2), (2000, len(ef)))) * np.abs(My)[None, :]
            dk = np.array([fit_kin3b(ef, My + nm[k], E0) for k in range(2000)])
            sh = summary_stats(np.abs(dk - ex_k) / abs(Mex))
            tt = summary_stats(np.abs(dk - Mex) / abs(Mex))
            kin3b_lev.append({"window": wname, "sig_rel": sig, "shift": sh, "tot": tt, "kappa_med": sh["med"] / sig})
            print(f"  G6a kin3b lev {wname:12s} sig={sig:.3f}: sh_med={sh['med']:.4f} (kappa={sh['med']/sig:.1f}), tot_med={tt['med']:.4f}")

    # --- G6b: Relativistic LSZ negative-energy pole phi_n = 1/(E_n-E0) - 1/(E_n+E0) ---
    lsz_rows = []
    for L in [8.0, 12.0, 16.0, 24.0, 48.0]:
        s_vals, E_s, k_s, W_s, v_s, u_s, omega_s, g_num = m_d200.fv_shells(L, k_cut=48.0)
        j0 = int(np.argmin(np.abs(E_s - 3.877)))
        E0 = float(E_s[j0]); p0 = float(k_s[j0]); u0 = float(u_s[j0])
        pref = -(4.0 / 3.0) * (m_d200.g_bare ** 2) * (p0 ** 2) * (u0 ** 2) / E0
        v2 = v_s ** 2
        fm = -E0 - m_d200.M0 - np.sum(v2 / (-E0 - E_s))
        fpm = 1.0 + np.sum(v2 / ((-E0 - E_s) ** 2))
        Hm = pref / fm
        Hpm = Hm * (1.0 / E0 - fpm / fm)
        Mex = m_d200.M1_inf(complex(E0, 0.0))
        rM = lambda v: float(abs(v - Mex) / abs(Mex))

        def eval_lsz(ef):
            vals = []
            for e in ef:
                z = complex(E0, float(e))
                f_z = z - m_d200.M0 - np.sum(v2 / (z - E_s))
                vals.append(((2.0 * E0 / (z + E0)) ** 2) * (pref / f_z) + (float(e) ** 2) * (Hm / ((z + E0) ** 2) + Hpm / (z + E0)))
            return np.array(vals)

        cauchy_diff = None
        if L in (8.0, 12.0):
            eigs, c_rho2, _ = spec_cache[L]
            phi_lsz = (1.0 / (eigs - E0)) - (1.0 / (eigs + E0))
            w_lsz = pref * c_rho2 * (phi_lsz ** 2)
            disc_c = pref / (v_s[j0] ** 2)
            M_sum = 1j * (0.5 ** 2) * (np.sum((1j / (E0 - eigs + 0.5j)) * w_lsz) - disc_c / 0.5)
            cauchy_diff = float(abs(M_sum - eval_lsz([0.5])[0]))

        ef0 = np.linspace(4.0 / L, min(p0, 1.0), 12)
        ef5 = np.array([0.5, 0.75, 1.0, 1.25, 1.5])
        Ml0 = eval_lsz(ef0)
        Ml5 = eval_lsz(ef5)
        row = {
            "L": L, "E0": E0, "cauchy_eps05_diff": cauchy_diff,
            "eq89_p01": rM(pade01_extrap(ef0, Ml0)),
            "eq89_p11": rM(pade11_c(ef0, Ml0)),
            "eq89_p21": rM(pade21_c(ef0, Ml0)),
            "hi5_p01": rM(pade01_extrap(ef5, Ml5)),
            "hi5_p11": rM(pade11_c(ef5, Ml5)),
            "hi5_p21": rM(pade21_c(ef5, Ml5)),
        }
        lsz_rows.append(row)
        cs = "" if cauchy_diff is None else f" cauchy={cauchy_diff:.2e}"
        print(f"  G6b LSZ L={L:4.1f}{cs} | eq89 [0/1]={row['eq89_p01']:.4f} [1/1]={row['eq89_p11']:.4f} [2/1]={row['eq89_p21']:.4f} | "
              f"hi5 [0/1]={row['hi5_p01']:.4f} [1/1]={row['hi5_p11']:.4f} [2/1]={row['hi5_p21']:.4f}")

    # --- G6c & G6d: Matched-absolute-noise MC on M_yf + K_Re-only / unitarity-constrained checks (L=16) ---
    d_p = m_d200.fv_spectral_weights(16.0, 3.877, k_cut=48.0, yf_full=False, spectrum=spec_cache[16.0])
    d_y = m_d200.fv_spectral_weights(16.0, 3.877, k_cut=48.0, yf_full=True, spectrum=spec_cache[16.0])
    E0 = d_p["E_cm"]
    p0 = math.sqrt(0.25 * E0 * E0 - 1.0)
    Mex = m_d200.M1_inf(complex(E0, 0.0))
    unitarity_pref = 16.0 * math.pi * E0 / p0

    eps_5 = [0.5, 0.75, 1.0, 1.25, 1.5]
    xs5 = np.array(eps_5)
    caches = {e: HLTCache(N=24, tau0=0.26, E_cm=E0, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_5}
    ts = caches[1.0].ts
    Cp = build_correlator(d_p["eigs"], d_p["w_22"], ts, 0.26, sub_disc=(E0, d_p["disc_coeff"]))
    Cy = build_correlator(d_y["eigs"], d_y["w_22"], ts, 0.26, sub_disc=(E0, d_y["disc_coeff"]))
    exMp = {e: m_d200.exact_smeared_from_weights(d_p, e, "22") for e in eps_5}
    exMy = {e: m_d200.exact_smeared_from_weights(d_y, e, "22") for e in eps_5}
    ex_p21 = pade21_c(xs5, np.array([exMy[e] for e in eps_5]))
    ex_k3b = fit_kin3b(xs5, np.array([exMy[e] for e in eps_5]), E0)

    tau1_ratio = float(abs(Cy[0]) / abs(Cp[0]))
    sum_rule_pole = float(np.sum(d_p["w_22"]) - d_p["disc_coeff"])
    sum_rule_yf = float(np.sum(d_y["w_22"]) - d_y["disc_coeff"])
    print(f"  G6c C22_yf/C22_pole tau_1 ratio = {tau1_ratio:.3f} (sum rule C(0): pole={sum_rule_pole:.2e}, yf={sum_rule_yf:.3f})")

    def fit_im_only_p01(xs, im_zs):
        c1, c0 = np.polyfit(xs, 1.0 / im_zs, 1)
        return float(1.0 / c0)

    def fit_unitary_bw(xs, zs):
        def resid(p):
            x0, aw = p[0], math.exp(np.clip(p[1], -10.0, 10.0))
            pred = unitarity_pref / (x0 - 1j * (1.0 + aw * xs))
            diff = pred - zs
            return np.concatenate([diff.real, diff.imag])
        res = optimize.least_squares(resid, [0.0, math.log(3.0)], method="lm", max_nfev=1000)
        return unitarity_pref / (res.x[0] - 1j)

    ex_im_only = fit_im_only_p01(xs5, np.array([exMp[e].imag for e in eps_5]))
    ex_unitary = fit_unitary_bw(xs5, np.array([exMp[e] for e in eps_5]))

    rng_mc = np.random.default_rng(988)
    n_mc = 400
    matched_rows = []
    constrained_rows = []
    for eta0 in [1e-3, 1e-5, 1e-7]:
        cov_pole = build_cov(Cp, ts, 0.26, eta0, rho_corr=0.85)
        cov_yf_nom = build_cov(Cy, ts, 0.26, eta0, rho_corr=0.85)
        Cp_draws = rng_mc.multivariate_normal(Cp, cov_pole, size=n_mc)
        Cy_draws_matched = rng_mc.multivariate_normal(Cy, cov_pole, size=n_mc)
        Cy_draws_nom = rng_mc.multivariate_normal(Cy, cov_yf_nom, size=n_mc)

        Md_match, Md_nom, Mp_d = {}, {}, {}
        comp_split = {}
        for e in eps_5:
            h = caches[e]
            # Pole-only
            rpr = precompute_ridge(h, "cauchy_im", cov_pole, -(e ** 2))
            rpi = precompute_ridge(h, "cauchy_re", cov_pole, e ** 2)
            ipr, _, _, _, tpr = pick_oracle(rpr["G"] @ Cp, rpr["stats"], exMp[e].real)
            ipi, _, _, _, tpi = pick_oracle(rpi["G"] @ Cp, rpi["stats"], exMp[e].imag)
            Mp_d[e] = (Cp_draws @ rpr["G"][ipr]) + 1j * (Cp_draws @ rpi["G"][ipi])

            # YF matched-abs-noise (same cov_pole!)
            iymr, _, _, _, tymr = pick_oracle(rpr["G"] @ Cy, rpr["stats"], exMy[e].real)
            iymi, _, _, _, tymi = pick_oracle(rpi["G"] @ Cy, rpi["stats"], exMy[e].imag)
            Md_match[e] = (Cy_draws_matched @ rpr["G"][iymr]) + 1j * (Cy_draws_matched @ rpi["G"][iymi])

            # YF nominal noise
            ryr = precompute_ridge(h, "cauchy_im", cov_yf_nom, -(e ** 2))
            ryi = precompute_ridge(h, "cauchy_re", cov_yf_nom, e ** 2)
            iynr, _, _, _, tynr = pick_oracle(ryr["G"] @ Cy, ryr["stats"], exMy[e].real)
            iyni, _, _, _, tyni = pick_oracle(ryi["G"] @ Cy, ryi["stats"], exMy[e].imag)
            Md_nom[e] = (Cy_draws_nom @ ryr["G"][iynr]) + 1j * (Cy_draws_nom @ ryi["G"][iyni])

            if e == 1.0:
                comp_split = {
                    "pole_KRe_vsL": float(tpi / abs(exMp[e])),
                    "pole_KIm_vsL": float(tpr / abs(exMp[e])),
                    "yf_nom_KRe_vsL": float(tyni / abs(exMy[e])),
                    "yf_nom_KIm_vsL": float(tynr / abs(exMy[e])),
                    "yf_matched_KRe_vsL": float(tymi / abs(exMy[e])),
                    "yf_matched_KIm_vsL": float(tymr / abs(exMy[e])),
                }

        d21_m = np.array([pade21_c(xs5, np.array([Md_match[e][k] for e in eps_5])) for k in range(n_mc)])
        dk3_m = np.array([fit_kin3b(xs5, np.array([Md_match[e][k] for e in eps_5]), E0) for k in range(n_mc)])
        dk3_n = np.array([fit_kin3b(xs5, np.array([Md_nom[e][k] for e in eps_5]), E0) for k in range(n_mc)])
        m_row = {
            "eta0": eta0,
            "eps1_component_split": comp_split,
            "yf_matched_eps1_ora_rms": float(math.sqrt(float(np.mean(np.abs(Md_match[1.0] - exMy[1.0]) ** 2))) / abs(exMy[1.0])),
            "yf_matched_p21_hlt": summary_stats(np.abs(d21_m - ex_p21) / abs(Mex)),
            "yf_matched_p21_tot": summary_stats(np.abs(d21_m - Mex) / abs(Mex)),
            "yf_matched_kin3b_hlt": summary_stats(np.abs(dk3_m - ex_k3b) / abs(Mex)),
            "yf_matched_kin3b_tot": summary_stats(np.abs(dk3_m - Mex) / abs(Mex)),
            "yf_nom_kin3b_hlt": summary_stats(np.abs(dk3_n - ex_k3b) / abs(Mex)),
            "yf_nom_kin3b_tot": summary_stats(np.abs(dk3_n - Mex) / abs(Mex)),
        }
        matched_rows.append(m_row)
        print(f"  G6c eta={eta0:.0e}: eps=1.0 matched={m_row['yf_matched_eps1_ora_rms']:.3f} (KRe={comp_split['yf_matched_KRe_vsL']:.3f}, KIm={comp_split['yf_matched_KIm_vsL']:.3f}; "
              f"nom KRe={comp_split['yf_nom_KRe_vsL']:.3f}, KIm={comp_split['yf_nom_KIm_vsL']:.3f}) | "
              f"matched [2/1] hlt={m_row['yf_matched_p21_hlt']['med']:.3f}, kin3b hlt={m_row['yf_matched_kin3b_hlt']['med']:.3f} | "
              f"nom kin3b hlt={m_row['yf_nom_kin3b_hlt']['med']:.3f}")

        # G6d: K_Re-only (Im M_1 [0/1]) & unitarity-constrained BW on pole-only M_1
        d_im = np.array([fit_im_only_p01(xs5, np.array([Mp_d[e][k].imag for e in eps_5])) for k in range(n_mc)])
        d_un = np.array([fit_unitary_bw(xs5, np.array([Mp_d[e][k] for e in eps_5])) for k in range(n_mc)])
        c_row = {
            "eta0": eta0,
            "im_only_noiseless_bias": float(abs(ex_im_only - Mex.imag) / abs(Mex)),
            "im_only_hlt": summary_stats(np.abs(d_im - ex_im_only) / abs(Mex)),
            "im_only_tot": summary_stats(np.abs(d_im - Mex.imag) / abs(Mex)),
            "unitary_bw_noiseless_bias": float(abs(ex_unitary - Mex) / abs(Mex)),
            "unitary_bw_tot": summary_stats(np.abs(d_un - Mex) / abs(Mex)),
        }
        constrained_rows.append(c_row)
        print(f"  G6d eta={eta0:.0e}: K_Re-only Im[0/1] (nl={c_row['im_only_noiseless_bias']:.4f}) hlt={c_row['im_only_hlt']['med']:.3f}, tot={c_row['im_only_tot']['med']:.3f} | "
              f"unitary_BW (nl={c_row['unitary_bw_noiseless_bias']:.3f}) tot={c_row['unitary_bw_tot']['med']:.3f}")

    return {
        "G6a_kin3b_noiseless": kin3b_noiseless,
        "G6a_kin3b_leverage": kin3b_lev,
        "G6b_relativistic_lsz": lsz_rows,
        "G6c_tau1_ratio": tau1_ratio,
        "G6c_sum_rule_pole_C0": sum_rule_pole,
        "G6c_sum_rule_yf_C0": sum_rule_yf,
        "G6c_matched_abs_noise": matched_rows,
        "G6d_constrained_fits": constrained_rows,
    }


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    m_d200 = PipiPWaveModel(3.877, 6.16, 12.0, name="CLS-D200")
    spec_cache = {}

    g1 = run_g1_cauchy(m_d200, spec_cache)
    g2 = run_g2_noiseless(m_d200)
    g3 = run_g3_operator_extrap(m_d200, spec_cache)
    g4, g5 = run_g4_and_g5(m_d200, spec_cache)
    g6 = run_g6_diagnostics(m_d200, spec_cache)

    out = {
        "G1_yf_cauchy_check": g1,
        "G2_noiseless_yf_extrap": g2,
        "G3_section35_operator_extrap": g3,
        "G4_noisy_yf_hlt_separation": g4,
        "G5_yf_unbiased_leverage_and_robustness": g5,
        "G6_mechanism_and_constrained_checks": g6,
        "runtime_sec": time.time() - t0,
    }
    out_file = OUT_DIR / "yf_full_study_results.json"
    out_file.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_file} ({out_file.stat().st_size/1024:.1f} KB) in {out['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()
