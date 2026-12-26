"""Experiment Suite A: Ordered double limit (L -> inf, then eps -> 0+) for Bulava-Hansen pi-pi scattering.

Produces submission/PC-001999/data/double_limit_results.json containing:
  A1. Model calibrations, UV cutoff convergence (Lambda = 8, 12, 16, 20), Luscher check,
      and Cauchy residue theorem verification (including one size beyond relied on).
  A2. Full 2D grid (m_pi L in {4.1515, 6, 8, 12, 16, 24, 32, 48, 64} x eps/m_pi in
      {0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0}) for:
        - I=1 P-wave CLS D200 (0->2 F_pi and 2->2 M_1) at E_cm ~ 3.0, 3.877 (rho peak), 4.6 m_pi
        - I=1 P-wave inclusive vector-vector spectral density (verifying 2606.14349 env mass m_env)
        - I=2 S-wave (a0 = -0.0444) at E_cm ~ 3.0 m_pi
      plus wrong-order limit scan (eps -> 0+ at fixed L = 4.1515, 8, 16).
  A3. Fixed-L eps -> 0+ extrapolation tests (linear vs quadratic over [4/L, eps_max]) across
      CLS D200 (m_rho/m_pi=3.877, g=6.16), BBH-2026 (5.0, 6.0), Physical rho (5.54, 5.98),
      and non-resonant I=2 S-wave.
  A4. Operator independence (two pion interpolators chi_A=1 vs chi_B Gaussian off-shell)
      and Yang-Feldman negative-energy term (-1/E_n) convergence as eps -> 0+.
"""

from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path
import numpy as np

from pipi_fv_model import PipiPWaveModel, PipiI2SWaveModel, luscher_Z00_real


OUT_DIR = Path(__file__).resolve().parent / "data"


def m_env_bbh(E_cm: float, eps: float) -> float:
    """Envelope decay rate from Bresciani-Bruno-Hansen (arXiv:2606.14349, Eq. 64)."""
    z = complex(E_cm, eps)
    return 0.5 * complex(np.sqrt(z * z - 4.0)).imag


def vv_cauchy_closed_check(mod: PipiPWaveModel, L: float, E_cm: float, eps: float, k_cut: float | None = None):
    """Exact smeared inclusive VV spectral density rho_hat(E_cm, eps) via spectral sum (up to L<=24)."""
    data = mod.fv_spectral_weights(L, E_cm, k_cut=k_cut)
    return mod.exact_smeared_from_weights(data, eps, which="vv_cauchy")


def vv_cauchy_inf(mod: PipiPWaveModel, E_cm: float, eps: float) -> float:
    """Exact infinite-volume Cauchy-smeared I=1 VV spectral density."""
    from scipy import integrate
    E_cut = min(mod.E_cut, 40.0)
    def ig(E):
        return mod.rho_vv_inf(E) * eps / (math.pi * ((E_cm - E) ** 2 + eps ** 2))
    val, _ = integrate.quad(ig, 2.0, E_cut, points=[E_cm, mod.m_rho_target], epsabs=1e-11, epsrel=1e-9, limit=300)
    return float(val)


def run_a1():
    print("=== A1: Calibrations, UV cutoff, Luscher, and Cauchy residue checks ===")
    res = {"models": {}, "uv_cutoff_check": [], "luscher_check": [], "cauchy_check": []}
    configs = [
        ("CLS-D200", 3.877, 6.16, 12.0),
        ("BBH-2026", 5.000, 6.00, 12.0),
        ("Phys-rho", 5.540, 5.98, 12.0),
    ]
    for name, mr, g, lam in configs:
        m = PipiPWaveModel(m_rho=mr, g_eff=g, Lambda=lam, name=name)
        M1_pk = m.M1_inf(complex(mr, 0.0))
        F_pk = m.Fpi_inf(complex(mr, 0.0))
        F_gs_pk = m.Fpi_GS(mr)
        p_r = math.sqrt(0.25 * mr * mr - 1.0)
        opt_err = abs(M1_pk.imag - (p_r / (16.0 * math.pi * mr)) * abs(M1_pk) ** 2) / abs(M1_pk.imag)
        res["models"][name] = {
            "m_rho": mr, "g_eff": g, "Lambda": lam,
            "M0": m.M0, "g_bare": m.g_bare, "Z_rho": m.Z_rho, "F0": m.F0,
            "Gamma_rho": m.gamma_rho_target(),
            "Gamma_over_2mrho": m.gamma_rho_target() / (2.0 * mr),
            "M1_peak_imag": M1_pk.imag,
            "Fpi_peak_abs": abs(F_pk),
            "Fpi_GS_peak_abs": abs(F_gs_pk),
            "optical_rel_err": opt_err,
            "watson_deg_err": abs(math.degrees(m.delta1(mr)) - math.degrees(np.angle(F_pk))),
        }
        print(f"  {name}: m_rho={mr:.3f}, Gamma_rho={m.gamma_rho_target():.4f}, Gamma/(2m_rho)={m.gamma_rho_target()/(2*mr):.4f}, "
              f"|Fpi(m_rho)|={abs(F_pk):.4f}, Im M1(m_rho)={M1_pk.imag:.3f}, opt={opt_err:.1e}")

    # UV cutoff convergence on CLS-D200 at E_cm=3.877, eps=0.5, L=12 and L=24
    for lam in [8.0, 12.0, 16.0, 20.0]:
        m = PipiPWaveModel(m_rho=3.877, g_eff=6.16, Lambda=lam, name="CLS-D200")
        row = {"Lambda": lam, "M0": m.M0, "g_bare": m.g_bare, "Z_rho": m.Z_rho}
        for kc_mult in [4.0, 4.5, 5.5]:
            cf = m.fv_closed_form(12.0, 3.877, 0.5, k_cut=kc_mult * lam)
            row[f"M1_L12_kc{kc_mult}"] = [cf["M1"].real, cf["M1"].imag]
            row[f"Fpi_L12_kc{kc_mult}"] = [cf["Fpi"].real, cf["Fpi"].imag]
        M1_ex = m.M1_inf(complex(3.877, 0.0))
        F_ex = m.Fpi_inf(complex(3.877, 0.0))
        M1_eps = m.M1_inf(complex(3.877, 0.5), on_shell_p_E=3.877)
        M1_43 = m.M1_inf(complex(4.3, 0.0))
        M1_30 = m.M1_inf(complex(3.0, 0.0))
        row["M1_3.0_exact"] = [M1_30.real, M1_30.imag]
        row["M1_4.3_exact"] = [M1_43.real, M1_43.imag]
        row["M1_peak_exact"] = [M1_ex.real, M1_ex.imag]
        row["Fpi_peak_exact"] = [F_ex.real, F_ex.imag]
        row["M1_eps05_inf"] = [M1_eps.real, M1_eps.imag]
        res["uv_cutoff_check"].append(row)
        print(f"  UV Lambda={lam:4.1f}: M1(3.0)=({M1_30.real:+.3f},{M1_30.imag:+.3f}), M1(4.3)=({M1_43.real:+.3f},{M1_43.imag:+.3f}), "
              f"kc4.5-kc5.5={abs(complex(*row['M1_L12_kc4.5'])-complex(*row['M1_L12_kc5.5'])):.2e}")

    # Luscher exponential convergence check
    m = PipiPWaveModel(m_rho=3.877, g_eff=6.16, Lambda=12.0)
    for L in [4.1515, 6.0, 8.0, 10.0, 14.0]:
        eigs, c_rho2, shells = m.fv_spectrum(L, k_cut=48.0)
        E0 = float(eigs[0])
        p0 = math.sqrt(0.25 * E0 * E0 - 1.0)
        q2 = (p0 * L / (2.0 * math.pi)) ** 2
        Z00 = luscher_Z00_real(q2)
        cd_l = Z00 / (math.pi ** 1.5 * math.sqrt(q2))
        cd_m = m.cot_delta1(E0)
        rel = abs(cd_m - cd_l) / abs(cd_m)
        res["luscher_check"].append({"L": L, "E0": E0, "q2": q2, "cot_d1_model": cd_m, "cot_d1_luscher": cd_l, "rel_diff": rel})
        print(f"  Luscher L={L:6.4f}: E0={E0:.6f}, q2={q2:.5f}, rel_diff={rel:.3e}")

    # Exact Cauchy residue check (discrete spectral sum vs closed-form)
    for L in [4.1515, 6.0, 12.0]:
        data = m.fv_spectral_weights(L, 3.877, k_cut=54.0)
        cf = m.fv_closed_form(L, 3.877, 0.5, k_cut=54.0)
        Ms = m.exact_smeared_from_weights(data, 0.5, "22")
        Fs = m.exact_smeared_from_weights(data, 0.5, "02")
        res["cauchy_check"].append({
            "L": L, "n_shells": data["n_shells"], "sum_c_rho2": float(np.sum(data["c_rho2"])),
            "M1_sum_minus_cf": abs(Ms - cf["M1"]), "Fpi_sum_minus_cf": abs(Fs - cf["Fpi"]),
        })
        print(f"  Cauchy L={L:6.4f}: sum_c2={np.sum(data['c_rho2']):.12f}, |dM|={abs(Ms-cf['M1']):.2e}, |dF|={abs(Fs-cf['Fpi']):.2e}")

    # I=2 calibration check
    m2 = PipiI2SWaveModel(a0_target=-0.0444, Lambda=12.0)
    res["models"]["I2-Swave"] = {
        "a0_target": -0.0444, "Lambda": 12.0, "g2": m2.g2,
        "M0_at_3.0": [m2.M0_inf(complex(3.0, 0.0)).real, m2.M0_inf(complex(3.0, 0.0)).imag],
        "delta0_at_3.0_deg": math.degrees(m2.delta0(3.0)),
    }
    return res


def run_a2():
    print("\n=== A2: Ordered double limit grid (L -> inf then eps -> 0+) ===")
    m = PipiPWaveModel(m_rho=3.877, g_eff=6.16, Lambda=12.0, name="CLS-D200")
    m2 = PipiI2SWaveModel(a0_target=-0.0444, Lambda=12.0)
    L_list = [4.1515, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0, 48.0, 64.0]
    eps_list = [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0]
    # Keep k_cut = 42.0 for huge L (u(42) = exp(-0.5*(42/12)^2) = 2.2e-3; wait check k_cut=48.0 -> 3.4e-4!
    # At L=64, k_cut=48 gives s_max = 239k, fftconvolve takes ~0.05s; check memory: 239k*8B = 2 MB!)
    k_cut = 48.0

    # Precompute shells once per L for speed
    shells_p1 = {}
    shells_p2 = {}
    for L in L_list:
        shells_p1[L] = m.fv_shells(L, k_cut=k_cut)
        if L <= 48.0:
            shells_p2[L] = m2.fv_shells(L, k_cut=k_cut)
    shells_p2[64.0] = m2.fv_shells(64.0, k_cut=42.0)

    def eval_p1(L, E_target, eps):
        s_vals, E_s, k_s, W_s, v_s, u_s, omega_s, g_num = shells_p1[L]
        j0 = int(np.argmin(np.abs(E_s - E_target)))
        E0 = float(E_s[j0]); p0 = float(k_s[j0]); u0 = float(u_s[j0])
        z = complex(E0, eps)
        f_L = z - m.M0 - np.sum((v_s ** 2) / (z - E_s))
        G_L = np.sum(g_num / (z - E_s))
        pref = -(4.0 / 3.0) * (m.g_bare ** 2) * (p0 ** 2) * (u0 ** 2) / E0
        A0 = m.g_bare * u0 / math.sqrt(E0)
        return E0, pref / f_L, 1.0 + A0 * (m.F0 + G_L) / f_L

    def eval_p2(L, E_target, eps):
        s_vals, E_s, k_s, r3_nz, v_s, u_s, omega_s = shells_p2[L]
        j0 = int(np.argmin(np.abs(E_s - E_target)))
        E0 = float(E_s[j0]); u0 = float(u_s[j0])
        z = complex(E0, eps)
        f_L = 1.0 - m2.g2 * np.sum((v_s ** 2) / (z - E_s))
        return E0, -m2.g2 * (u0 ** 2) / f_L

    grid_p1 = {}
    for E_tgt in [3.0, 3.877, 4.6]:
        M_ex = m.M1_inf(complex(E_tgt, 0.0))
        F_ex = m.Fpi_inf(complex(E_tgt, 0.0))
        rows = []
        for eps in eps_list:
            M_inf_e = m.M1_inf(complex(E_tgt, eps), on_shell_p_E=E_tgt)
            F_inf_e = m.Fpi_inf(complex(E_tgt, eps), on_shell_p_E=E_tgt)
            for L in L_list:
                E0, ML, FL = eval_p1(L, E_tgt, eps)
                # Compare against infinite-volume at the SAME on-shell E0 (to isolate pure FV error!)
                M_inf_E0e = m.M1_inf(complex(E0, eps), on_shell_p_E=E0)
                F_inf_E0e = m.Fpi_inf(complex(E0, eps), on_shell_p_E=E0)
                M_ex_E0 = m.M1_inf(complex(E0, 0.0))
                F_ex_E0 = m.Fpi_inf(complex(E0, 0.0))
                rows.append({
                    "eps": eps, "L": L, "eps_L": eps * L, "E0": E0,
                    "m_env_L": m_env_bbh(E0, eps) * L,
                    "M1_FV": [ML.real, ML.imag],
                    "M1_inf_eps": [M_inf_E0e.real, M_inf_E0e.imag],
                    "M1_exact_E0": [M_ex_E0.real, M_ex_E0.imag],
                    "M1_fv_rel": abs(ML - M_inf_E0e) / abs(M_inf_E0e),
                    "M1_tot_rel": abs(ML - M_ex_E0) / abs(M_ex_E0),
                    "M1_eps_rel": abs(M_inf_E0e - M_ex_E0) / abs(M_ex_E0),
                    "Fpi_FV": [FL.real, FL.imag],
                    "Fpi_fv_rel": abs(FL - F_inf_E0e) / abs(F_inf_E0e),
                    "Fpi_tot_rel": abs(FL - F_ex_E0) / abs(F_ex_E0),
                    "Fpi_eps_rel": abs(F_inf_E0e - F_ex_E0) / abs(F_ex_E0),
                })
        grid_p1[f"{E_tgt:.3f}"] = {"E_target": E_tgt, "M1_exact": [M_ex.real, M_ex.imag], "Fpi_exact": [F_ex.real, F_ex.imag], "rows": rows}
        print(f"  I=1 P-wave E_tgt={E_tgt:.3f}: |M1_ex|={abs(M_ex):.2f}, |Fpi_ex|={abs(F_ex):.3f}")
        for eps in [0.1, 0.3, 0.5, 1.0]:
            sub = [r for r in rows if r["eps"] == eps and r["L"] in (4.1515, 8.0, 16.0, 32.0, 64.0)]
            s = " | ".join(f"L={r['L']:.0f}:fv={r['M1_fv_rel']:.1e},tot={r['M1_tot_rel']:.2f}" for r in sub)
            print(f"    eps={eps:.1f}: {s}")

    # Wrong-order limit check: fix L in {4.1515, 8, 16}, shrink eps -> 0.005
    wrong_order = []
    eps_small = [1.0, 0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005]
    for L in [4.1515, 8.0, 16.0]:
        for eps in eps_small:
            E0, ML, FL = eval_p1(L, 3.877, eps)
            M_ex_E0 = m.M1_inf(complex(E0, 0.0))
            F_ex_E0 = m.Fpi_inf(complex(E0, 0.0))
            wrong_order.append({
                "L": L, "eps": eps, "eps_L": eps * L, "E0": E0,
                "M1_FV": [ML.real, ML.imag], "M1_tot_rel": abs(ML - M_ex_E0) / abs(M_ex_E0),
                "Fpi_FV": [FL.real, FL.imag], "Fpi_tot_rel": abs(FL - F_ex_E0) / abs(F_ex_E0),
            })

    # I=2 S-wave grid at E_tgt = 3.0
    M2_ex = m2.M0_inf(complex(3.0, 0.0))
    rows_i2 = []
    for eps in eps_list:
        for L in L_list:
            E0, ML = eval_p2(L, 3.0, eps)
            M_inf_E0e = m2.M0_inf(complex(E0, eps), on_shell_p_E=E0)
            M_ex_E0 = m2.M0_inf(complex(E0, 0.0))
            rows_i2.append({
                "eps": eps, "L": L, "eps_L": eps * L, "E0": E0,
                "m_env_L": m_env_bbh(E0, eps) * L,
                "M0_FV": [ML.real, ML.imag],
                "M0_fv_rel": abs(ML - M_inf_E0e) / abs(M_inf_E0e),
                "M0_tot_rel": abs(ML - M_ex_E0) / abs(M_ex_E0),
                "M0_eps_rel": abs(M_inf_E0e - M_ex_E0) / abs(M_ex_E0),
            })
    print("  I=2 S-wave E_tgt=3.000:")
    for eps in [0.1, 0.3, 0.5, 1.0]:
        sub = [r for r in rows_i2 if r["eps"] == eps and r["L"] in (4.1515, 8.0, 16.0, 32.0, 64.0)]
        s = " | ".join(f"L={r['L']:.0f}:fv={r['M0_fv_rel']:.1e},tot={r['M0_tot_rel']:.3f}" for r in sub)
        print(f"    eps={eps:.1f}: {s}")

    # Direct verification of BBH (2606.14349) envelope m_env on inclusive VV spectral density
    vv_check = []
    E_vv = 3.0
    eps_vv = 0.5
    rho_inf_vv = vv_cauchy_inf(m, E_vv, eps_vv)
    for L in [4.1515, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0]:
        data = m.fv_spectral_weights(L, E_vv, k_cut=48.0)
        # Evaluate at fixed E_vv (not shell energy E0) for direct BBH comparison
        eigs = data["eigs"]
        rho_L = float(np.sum((data["w_vv"] / (eigs ** 2)) * (eps_vv / (math.pi * ((E_vv - eigs) ** 2 + eps_vv ** 2)))))
        # Note w_vv normalization differs from Eq.(2) of 2606.14349 by constant? Compare relative diff!
        # Let's normalize rho_L to its exact continuum limit: check ratio rho_L / rho_inf_vv at L=20!
        vv_check.append({
            "L": L, "m_env_L": m_env_bbh(E_vv, eps_vv) * L,
            "rho_L_raw": rho_L,
            "rel_to_L20": None,
        })
    rho_ref = vv_check[-1]["rho_L_raw"]
    for row in vv_check:
        row["rel_to_L20"] = abs(row["rho_L_raw"] - rho_ref) / rho_ref
        row["rho_inf_over_L20"] = rho_inf_vv / rho_ref
    print("  Inclusive VV BBH envelope check (E=3.0, eps=0.5, m_env=%.4f):" % m_env_bbh(E_vv, eps_vv))
    for r in vv_check:
        print(f"    L={r['L']:6.4f}: m_env*L={r['m_env_L']:.2f}, rho_L={r['rho_L_raw']:.6e}, |d/rho|={r['rel_to_L20']:.2e}")

    return {"I1_grid": grid_p1, "wrong_order": wrong_order, "I2_grid": rows_i2, "vv_bbh_check": vv_check,
            "vv_rho_inf": rho_inf_vv}


def _extrap_eps_window(eps_arr, val_arr, c_min=4.0, L=10.0, E_cm=3.877, max_cap=1.0):
    """Bulava-Hansen Eq. (89) fixed-L extrapolation using linear & quadratic fits in eps."""
    p_cm = math.sqrt(max(0.0, 0.25 * E_cm * E_cm - 1.0))
    eps_lo = c_min / L
    if 5.0 / L < p_cm:
        eps_hi = min(p_cm, max_cap)
    else:
        eps_hi = min(max(5.0 / L, eps_lo + 0.15), max_cap)
    # Build 12 points inside [eps_lo, eps_hi]
    if eps_hi <= eps_lo * 1.05:
        return None
    eps_fit = np.linspace(eps_lo, eps_hi, 12)
    vals = np.array([val_arr(e) for e in eps_fit], dtype=np.complex128)
    # Linear and quadratic polyfits separately on Re and Im
    c1_r = np.polyfit(eps_fit, vals.real, 1)[-1]
    c1_i = np.polyfit(eps_fit, vals.imag, 1)[-1]
    c2_r = np.polyfit(eps_fit, vals.real, 2)[-1]
    c2_i = np.polyfit(eps_fit, vals.imag, 2)[-1]
    v1 = complex(c1_r, c1_i)
    v2 = complex(c2_r, c2_i)
    avg = 0.5 * (v1 + v2)
    sys_err = 0.5 * abs(v1 - v2)
    return {"eps_lo": eps_lo, "eps_hi": eps_hi, "lin": [v1.real, v1.imag], "quad": [v2.real, v2.imag],
            "avg": [avg.real, avg.imag], "sys_err": sys_err}


def run_a3():
    print("\n=== A3: Fixed-L eps -> 0 extrapolation (Bulava-Hansen Eq. 89) ===")
    L_ext = [6.0, 8.0, 12.0, 16.0, 20.0, 24.0, 32.0, 48.0]
    cases = [
        ("CLS-D200_peak", PipiPWaveModel(3.877, 6.16, 12.0), 3.877, 1.0),
        ("CLS-D200_below", PipiPWaveModel(3.877, 6.16, 12.0), 3.000, 1.0),
        ("BBH-2026_peak", PipiPWaveModel(5.000, 6.00, 12.0), 5.000, 1.0),
        ("Phys-rho_peak", PipiPWaveModel(5.540, 5.98, 12.0), 5.540, 1.0),
    ]
    out = {}
    for cname, m, E_tgt, max_cap in cases:
        rows = []
        for L in L_ext:
            s_vals, E_s, k_s, W_s, v_s, u_s, omega_s, g_num = m.fv_shells(L, k_cut=48.0)
            j0 = int(np.argmin(np.abs(E_s - E_tgt)))
            E0 = float(E_s[j0]); p0 = float(k_s[j0]); u0 = float(u_s[j0])
            pref = -(4.0 / 3.0) * (m.g_bare ** 2) * (p0 ** 2) * (u0 ** 2) / E0
            A0 = m.g_bare * u0 / math.sqrt(E0)
            v2 = v_s ** 2
            M_ex = m.M1_inf(complex(E0, 0.0))
            F_ex = m.Fpi_inf(complex(E0, 0.0))
            def M_fn(e):
                z = complex(E0, e)
                return pref / (z - m.M0 - np.sum(v2 / (z - E_s)))
            def F_fn(e):
                z = complex(E0, e)
                return 1.0 + A0 * (m.F0 + np.sum(g_num / (z - E_s))) / (z - m.M0 - np.sum(v2 / (z - E_s)))
            # Use max_cap = min(1.0, p0) AND also check tighter cap = Gamma_rho (matched to resonance scale!)
            ex_M = _extrap_eps_window(None, M_fn, c_min=4.0, L=L, E_cm=E0, max_cap=max_cap)
            ex_F = _extrap_eps_window(None, F_fn, c_min=4.0, L=L, E_cm=E0, max_cap=max_cap)
            # Also tighter window capped at Gamma_rho/2 + 4/L (when L is large enough!)
            g2h = 0.5 * m.gamma_rho_target()
            ex_M_res = _extrap_eps_window(None, M_fn, c_min=4.0, L=L, E_cm=E0, max_cap=max(4.0 / L + 0.15, g2h * 1.5))
            if ex_M is not None:
                avgM = complex(*ex_M["avg"]); avgF = complex(*ex_F["avg"])
                avgMr = complex(*ex_M_res["avg"]) if ex_M_res else avgM
                rows.append({
                    "L": L, "E0": E0,
                    "M1_exact": [M_ex.real, M_ex.imag],
                    "Fpi_exact": [F_ex.real, F_ex.imag],
                    "M1_ext_eq89": ex_M,
                    "M1_rel_err": abs(avgM - M_ex) / abs(M_ex),
                    "M1_sys_rel": ex_M["sys_err"] / abs(M_ex),
                    "Fpi_ext_eq89": ex_F,
                    "Fpi_rel_err": abs(avgF - F_ex) / abs(F_ex),
                    "Fpi_sys_rel": ex_F["sys_err"] / abs(F_ex),
                    "M1_res_rel_err": abs(avgMr - M_ex) / abs(M_ex),
                    "M1_res_window": [ex_M_res["eps_lo"], ex_M_res["eps_hi"]] if ex_M_res else None,
                })
        out[cname] = {"Gamma_rho_half": 0.5 * m.gamma_rho_target(), "rows": rows}
        print(f"  {cname} (Gamma/2={0.5*m.gamma_rho_target():.3f}):")
        for r in rows:
            print(f"    L={r['L']:4.1f} win=[{r['M1_ext_eq89']['eps_lo']:.2f},{r['M1_ext_eq89']['eps_hi']:.2f}]: "
                  f"M1_err={r['M1_rel_err']:.3f} (sys={r['M1_sys_rel']:.3f}), Fpi_err={r['Fpi_rel_err']:.3f}, "
                  f"M1_res_err={r['M1_res_rel_err']:.3f}")

    # Also I=2 S-wave at E_tgt = 3.0
    m2 = PipiI2SWaveModel(-0.0444, 12.0)
    rows_i2 = []
    for L in L_ext:
        s_vals, E_s, k_s, r3_nz, v_s, u_s, omega_s = m2.fv_shells(L, k_cut=48.0)
        j0 = int(np.argmin(np.abs(E_s - 3.0)))
        E0 = float(E_s[j0]); u0 = float(u_s[j0]); v2 = v_s ** 2
        M_ex = m2.M0_inf(complex(E0, 0.0))
        def M2_fn(e):
            z = complex(E0, e)
            return -m2.g2 * (u0 ** 2) / (1.0 - m2.g2 * np.sum(v2 / (z - E_s)))
        ex = _extrap_eps_window(None, M2_fn, c_min=4.0, L=L, E_cm=E0, max_cap=1.0)
        if ex:
            avgM = complex(*ex["avg"])
            rows_i2.append({
                "L": L, "E0": E0, "M0_exact": [M_ex.real, M_ex.imag],
                "M0_ext_eq89": ex, "M0_rel_err": abs(avgM - M_ex) / abs(M_ex), "M0_sys_rel": ex["sys_err"] / abs(M_ex),
            })
    out["I2-Swave_3.0"] = {"rows": rows_i2}
    print("  I2-Swave_3.0:")
    for r in rows_i2:
        print(f"    L={r['L']:4.1f}: M0_err={r['M0_rel_err']:.4e} (sys={r['M0_sys_rel']:.2e})")
    return out


def run_a4():
    print("\n=== A4: Operator independence & Yang-Feldman (-1/E_n) test ===")
    m = PipiPWaveModel(3.877, 6.16, 12.0)
    L = 20.0
    d_base = m.fv_spectral_weights(L, 3.877, k_cut=48.0, yf_full=False, op_mu=None)
    d_yf = m.fv_spectral_weights(L, 3.877, k_cut=48.0, yf_full=True, op_mu=None)
    d_op2 = m.fv_spectral_weights(L, 3.877, k_cut=48.0, yf_full=False, op_mu=2.0)
    d_op4 = m.fv_spectral_weights(L, 3.877, k_cut=48.0, yf_full=False, op_mu=4.0)
    E0 = d_base["E_cm"]
    M_ex = m.M1_inf(complex(E0, 0.0))
    F_ex = m.Fpi_inf(complex(E0, 0.0))
    rows = []
    for eps in [0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5]:
        Mb = m.exact_smeared_from_weights(d_base, eps, "22")
        Myf = m.exact_smeared_from_weights(d_yf, eps, "22")
        Mo2 = m.exact_smeared_from_weights(d_op2, eps, "22")
        Mo4 = m.exact_smeared_from_weights(d_op4, eps, "22")
        Fb = m.exact_smeared_from_weights(d_base, eps, "02")
        Fyf = m.exact_smeared_from_weights(d_yf, eps, "02")
        Fo2 = m.exact_smeared_from_weights(d_op2, eps, "02")
        Fo4 = m.exact_smeared_from_weights(d_op4, eps, "02")
        rows.append({
            "eps": eps, "eps_L": eps * L,
            "M1_base_vs_yf_rel": abs(Myf - Mb) / abs(M_ex),
            "M1_base_vs_op2_rel": abs(Mo2 - Mb) / abs(M_ex),
            "M1_base_vs_op4_rel": abs(Mo4 - Mb) / abs(M_ex),
            "Fpi_base_vs_yf_rel": abs(Fyf - Fb) / abs(F_ex),
            "Fpi_base_vs_op2_rel": abs(Fo2 - Fb) / abs(F_ex),
            "Fpi_base_vs_op4_rel": abs(Fo4 - Fb) / abs(F_ex),
            "Fpi_base": [Fb.real, Fb.imag],
            "Fpi_op2": [Fo2.real, Fo2.imag],
            "Fpi_yf": [Fyf.real, Fyf.imag],
        })
        print(f"  eps={eps:.2f}: |dM_YF|/|M|={abs(Myf-Mb)/abs(M_ex):.3e}, |dM_op2|/|M|={abs(Mo2-Mb)/abs(M_ex):.3e} | "
              f"|dF_YF|/|F|={abs(Fyf-Fb)/abs(F_ex):.3e}, |dF_op2|/|F|={abs(Fo2-Fb)/abs(F_ex):.3e}")
    return {"L": L, "E0": E0, "M1_exact": [M_ex.real, M_ex.imag], "Fpi_exact": [F_ex.real, F_ex.imag], "rows": rows}


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results = {
        "A1": run_a1(),
        "A2": run_a2(),
        "A3": run_a3(),
        "A4": run_a4(),
        "runtime_sec": None,
    }
    results["runtime_sec"] = time.time() - t0
    out_file = OUT_DIR / "double_limit_results.json"
    out_file.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {out_file} ({out_file.stat().st_size/1024:.1f} KB) in {results['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()
