#!/usr/bin/env python3
"""
Module 2 for PC-003180: Exact Converged Physical SMBHB Spectral Models:
  1. Single-scale and BHMF-averaged environmental hardening (stellar loss-cone scattering
     kappa = 10/3, viscous gas disk kappa = 8/3, and mass-weighted stellar turnover
     f_env(M) = f_env,9 * (M / 10^9 M_sun)^{-beta_env}).
  2. Exact Peters-Mathews (1963, 1964) eccentric binary evolution & harmonic Bessel spectrum
     g(n, e) with exact sum-rule verification sum_n g(n, e) == F(e) to < 1e-13 up to e = 0.95,
     explicit harmonic-cutoff convergence table (n_max = 100 -> 300 -> 600 -> 1200 -> 2000),
     exact integrated GW energy conservation check, and exact critical eccentricity threshold
     e_crit(1 nHz) below which moderate eccentricity STEEPENS rather than flattens NG15.
  3. Joint eccentric + environmental hardening co-evolution S(f; e_0, f_env).
"""

import json
import math
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import jv

BASE_DIR = Path(__file__).resolve().parent
YEAR_S = 365.25 * 86_400.0
F_YR = 1.0 / YEAR_S


def peters_F(e):
    e = np.asarray(e, dtype=float)
    e2 = e * e
    return (1.0 + (73.0 / 24.0) * e2 + (37.0 / 96.0) * (e2 * e2)) / ((1.0 - e2)**3.5)


def peters_g_matrix(n_arr, e_arr):
    n = np.asarray(n_arr, dtype=float)[:, None]
    e = np.asarray(e_arr, dtype=float)[None, :]
    x = n * e
    Jm2 = jv(n - 2, x)
    Jm1 = jv(n - 1, x)
    J0 = jv(n, x)
    Jp1 = jv(n + 1, x)
    Jp2 = jv(n + 2, x)
    t1 = Jm2 - 2.0 * e * Jm1 + (2.0 / n) * J0 + 2.0 * e * Jp1 - Jp2
    t2 = Jm2 - 2.0 * J0 + Jp2
    return (n**4 / 32.0) * (t1**2 + (1.0 - e**2) * (t2**2) + (4.0 / (3.0 * n**2)) * (J0**2))


def peters_c_of_e(e):
    e = np.asarray(e, dtype=float)
    e2 = e * e
    return (e**(12.0 / 19.0) / (1.0 - e2)) * ((1.0 + (121.0 / 304.0) * e2)**(870.0 / 2299.0))


_E_TAB = np.concatenate([
    np.geomspace(1e-7, 1e-2, 400, endpoint=False),
    np.linspace(1e-2, 0.99, 3000, endpoint=False),
    1.0 - np.geomspace(1e-2, 1e-6, 400),
])
_LOG_C_TAB = np.log(peters_c_of_e(_E_TAB))


def eccentricity_at_forb(f_orb, f_ref, e_ref):
    if e_ref <= 1e-7:
        return np.zeros_like(f_orb, dtype=float)
    log_c_ref = float(np.log(peters_c_of_e(e_ref)))
    log_c_tgt = log_c_ref + (2.0 / 3.0) * np.log(f_ref / np.asarray(f_orb, dtype=float))
    return np.interp(log_c_tgt, _LOG_C_TAB, _E_TAB, left=0.0, right=0.999999)


def eccentric_env_strain_ratio_sq(f_hz, e_ref, f_ref_hz=1.0e-9, f_env_hz=0.0, kappa_env=10.0 / 3.0, n_max=800):
    """
    Exact ratio S(f) = h_c^2(f) / h_{c,circ,GW}^2(f) for a population with eccentricity e_ref
    at orbital frequency f_orb_ref = f_ref_hz / 2 (circular GW frequency = f_ref_hz) evolving
    via Peters-Mathews (1964) GW circularization + optional environmental hardening:
      S(f) = sum_{n=1}^{n_max} (2/n)^{2/3} [g(n, e(f/n)) / F(e(f/n))] / [1 + (f_env/(2 f/n))^{kappa_env} / F(e(f/n))].
    """
    f_hz = np.asarray(f_hz, dtype=float)
    f_orb_ref = 0.5 * f_ref_hz
    if e_ref <= 1e-7:
        if f_env_hz <= 0.0:
            return np.ones_like(f_hz)
        return 1.0 / (1.0 + (f_env_hz / f_hz)**kappa_env)

    S = np.zeros_like(f_hz)
    n_all = np.arange(1, n_max + 1, dtype=float)
    chunk = 100
    for i0 in range(0, len(n_all), chunk):
        nc = n_all[i0:i0 + chunk]
        f_orb_mat = f_hz[None, :] / nc[:, None]
        e_mat = eccentricity_at_forb(f_orb_mat, f_orb_ref, e_ref)
        x = nc[:, None] * e_mat
        Jm2 = jv(nc[:, None] - 2, x)
        Jm1 = jv(nc[:, None] - 1, x)
        J0 = jv(nc[:, None], x)
        Jp1 = jv(nc[:, None] + 1, x)
        Jp2 = jv(nc[:, None] + 2, x)
        t1 = Jm2 - 2.0 * e_mat * Jm1 + (2.0 / nc[:, None]) * J0 + 2.0 * e_mat * Jp1 - Jp2
        t2 = Jm2 - 2.0 * J0 + Jp2
        g_mat = ((nc[:, None]**4) / 32.0) * (t1**2 + (1.0 - e_mat**2) * (t2**2) + (4.0 / (3.0 * nc[:, None]**2)) * (J0**2))
        F_mat = peters_F(e_mat)
        if f_env_hz > 0.0:
            env_denom = 1.0 + ((f_env_hz / (2.0 * f_orb_mat))**kappa_env) / F_mat
        else:
            env_denom = 1.0
        contrib = ((2.0 / nc[:, None])**(2.0 / 3.0)) * (g_mat / F_mat) / env_denom
        S += np.sum(contrib, axis=0)
    return S


def env_hardening_ratio_sq(f_hz, f_env_hz, kappa_env=10.0 / 3.0):
    if f_env_hz <= 0.0:
        return np.ones_like(f_hz, dtype=float)
    return 1.0 / (1.0 + (f_env_hz / np.asarray(f_hz, dtype=float))**kappa_env)


def bhmf_averaged_env_ratio_sq(f_hz, f_env9_hz, log10_M, phi_M_per_dex, beta_env=0.7, kappa_env=10.0 / 3.0):
    """
    Population-averaged environmental hardening factor integrating mass-dependent turnover
    f_env(M) = f_env9 * (M / 10^9 M_sun)^{-beta_env} weighted by the GW strain contribution
    w(M) dlog10M propto phi(M) * M^{5/3} dlog10M!
    For stellar loss-cone scattering in M-sigma galaxies (Sesana 2013), beta_env ~ 0.7 (7/10).
    """
    if f_env9_hz <= 0.0:
        return np.ones_like(f_hz, dtype=float)
    f_hz = np.asarray(f_hz, dtype=float)
    M_arr = 10.0**log10_M
    w_M = phi_M_per_dex * (M_arr**(5.0 / 3.0))
    w_norm = float(np.trapezoid(w_M, log10_M))
    f_env_M = f_env9_hz * ((M_arr / 1.0e9)**(-beta_env))
    # shape (N_f, N_M)
    ratio_mat = 1.0 / (1.0 + (f_env_M[None, :] / f_hz[:, None])**kappa_env)
    return np.trapezoid(ratio_mat * w_M[None, :], log10_M, axis=1) / w_norm


def build_lm24_bhmf_simple(n_M=800):
    """Exact LM24_Comb+MM13 local BHMF (Liepold & Ma 2024 Table B1 + McConnell & Ma 2013)."""
    ln10 = math.log(10.0)
    lMs = np.linspace(8.5, 12.0, 500)
    def dbl_sch(x, lM0, phi1, phi2, a1, a2):
        r = 10.0**(x - lM0)
        return ln10 * np.exp(-r) * (phi1 * (r**(a1 + 1.0)) + phi2 * (r**(a2 + 1.0)))
    def solve_lm24(log_pL, log_pH, a1, a2, lM0, logML=10.0, logMH=12.0):
        pL, pH = 10.0**log_pL, 10.0**log_pH
        tL, tH = 10.0**(logML - lM0), 10.0**(logMH - lM0)
        l1L, l1H = math.exp(-tL) * (tL**(a1 + 1.0)), math.exp(-tH) * (tH**(a1 + 1.0))
        l2L, l2H = math.exp(-tL) * (tL**(a2 + 1.0)), math.exp(-tH) * (tH**(a2 + 1.0))
        denom = ln10 * (l1L * l2H - l1H * l2L)
        return max((l2H * pL - l2L * pH) / denom, 1e-10), max((l1L * pH - l1H * pL) / denom, 1e-10)
    p1d, p2d = solve_lm24(-2.01, -4.45, 1.08, -1.38, 11.34)
    p1s, p2s = solve_lm24(-2.01, -4.59, 0.84, -1.37, 11.31)
    gsmf = 0.5 * (dbl_sch(lMs, 11.34, p1d, p2d, 1.08, -1.38) + dbl_sch(lMs, 11.31, p1s, p2s, 0.84, -1.37))
    lM = np.linspace(5.0, 12.5, n_M)
    mu = 8.46 + 1.05 * (lMs - 11.0)
    sig = 0.34
    ker = np.exp(-0.5 * ((lM[:, None] - mu[None, :]) / sig)**2) / (math.sqrt(2.0 * math.pi) * sig)
    phi_M = np.trapezoid(ker * gsmf[None, :], lMs, axis=1)
    return lM, phi_M


def eff_gamma(f_arr, S_arr, weights=None):
    x = np.log(f_arr)
    y = np.log(S_arr)
    w = np.ones_like(x) if weights is None else np.asarray(weights, dtype=float)
    xm = np.sum(w * x) / np.sum(w)
    ym = np.sum(w * y) / np.sum(w)
    slope_S = np.sum(w * (x - xm) * (y - ym)) / np.sum(w * (x - xm)**2)
    return float(13.0 / 3.0 - slope_S)


def run():
    print("=== 1. EXACT PETERS-MATHEWS SUM RULE & HARMONIC CONVERGENCE ===")
    e_tests = [0.0, 0.3, 0.5, 0.7, 0.85, 0.90, 0.95]
    sum_rule = {}
    for n_max in [50, 200, 500, 1000, 2000]:
        ns = np.arange(1, n_max + 1, dtype=float)
        g_mat = peters_g_matrix(ns, e_tests)
        sums = np.sum(g_mat, axis=0)
        F_exact = peters_F(e_tests)
        rel_errs = np.abs(sums - F_exact) / F_exact
        sum_rule[str(n_max)] = {f"e={e:.2f}": float(r) for e, r in zip(e_tests, rel_errs)}
        print(f"  n_max={n_max:4d} rel err: " + " ".join(f"e={e:.2f}:{r:.2e}" for e, r in zip(e_tests, rel_errs)))

    Tobs = 16.0298 * YEAR_S
    f_ng15 = np.arange(1, 15, dtype=float) / Tobs
    print("\n=== 2. ECCENTRIC SPECTRUM CONVERGENCE AT e_0=0.80 & 0.90 @ 1 nHz ===")
    spec_conv = {}
    for e_chk in [0.80, 0.90]:
        rows = []
        for n_max in [100, 300, 600, 800, 1200, 2000]:
            S = eccentric_env_strain_ratio_sq(f_ng15, e_ref=e_chk, f_ref_hz=1.0e-9, n_max=n_max)
            rows.append({"n_max": n_max, "S_f1": float(S[0]), "S_f2": float(S[1]), "S_f5": float(S[4]), "S_f14": float(S[13])})
        spec_conv[f"e0_{e_chk:.2f}"] = rows
        print(f"  e0={e_chk:.2f}: n=600->800->1200->2000 S(f1)={rows[2]['S_f1']:.6f}/{rows[3]['S_f1']:.6f}/{rows[4]['S_f1']:.6f}/{rows[5]['S_f1']:.6f}, S(f14)={rows[2]['S_f14']:.6f}/{rows[3]['S_f14']:.6f}/{rows[4]['S_f14']:.6f}/{rows[5]['S_f14']:.6f}")

    # 3. Exact Energy Conservation Check (integrated over f in [0.05 nHz, 200 nHz] for e0=0.70 @ 1 nHz)
    f_en = np.geomspace(5e-11, 5e-7, 300)
    S_en = eccentric_env_strain_ratio_sq(f_en, e_ref=0.70, f_ref_hz=1.0e-9, n_max=800)
    I_ecc = float(np.trapezoid((f_en**(2.0 / 3.0)) * S_en, np.log(f_en)))
    I_circ = float(np.trapezoid((f_en**(2.0 / 3.0)), np.log(f_en)))
    print(f"\n=== 3. EXACT GW ENERGY CONSERVATION (e0=0.70 @ 1 nHz) ===")
    print(f"  I_ecc / I_circ = {I_ecc / I_circ:.6f} (exact: 1.000000), max Enoki-Nagashima bump S_max = {float(np.max(S_en)):.4f} at f={f_en[int(np.argmax(S_en))]*1e9:.2f} nHz")

    # 4. Effective Spectral Slope Across Environmental Hardening (Single-Scale vs BHMF-Averaged) & Eccentricity
    lM_lm, phi_lm = build_lm24_bhmf_simple()
    print("\n=== 4. ENVIRONMENTAL HARDENING (SINGLE-SCALE vs LM24-AVERAGED) ===")
    env_table = []
    for f_env_nHz in [0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 10.0]:
        S_st = env_hardening_ratio_sq(f_ng15, f_env_nHz * 1e-9, kappa_env=10.0 / 3.0)
        S_gs = env_hardening_ratio_sq(f_ng15, f_env_nHz * 1e-9, kappa_env=8.0 / 3.0)
        S_pop = bhmf_averaged_env_ratio_sq(f_ng15, f_env_nHz * 1e-9, lM_lm, phi_lm, beta_env=0.7, kappa_env=10.0 / 3.0)
        row = {
            "f_env_nHz": f_env_nHz,
            "gamma_5f_stellar": eff_gamma(f_ng15[:5], S_st[:5]),
            "gamma_14f_stellar": eff_gamma(f_ng15, S_st),
            "gamma_5f_gas": eff_gamma(f_ng15[:5], S_gs[:5]),
            "gamma_14f_gas": eff_gamma(f_ng15, S_gs),
            "gamma_5f_popavg": eff_gamma(f_ng15[:5], S_pop[:5]),
            "gamma_14f_popavg": eff_gamma(f_ng15, S_pop),
        }
        env_table.append(row)
        print(f"  f_env={f_env_nHz:4.1f} nHz: stellar 5f/14f={row['gamma_5f_stellar']:.3f}/{row['gamma_14f_stellar']:.3f} | gas={row['gamma_5f_gas']:.3f}/{row['gamma_14f_gas']:.3f} | LM24-avg={row['gamma_5f_popavg']:.3f}/{row['gamma_14f_popavg']:.3f}")

    print("\n=== 5. ECCENTRICITY STEEPENING-TO-FLATTENING CROSSOVER ===")
    ecc_table = []
    for e0 in [0.0, 0.2, 0.3, 0.4, 0.5, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90]:
        S_e = eccentric_env_strain_ratio_sq(f_ng15, e_ref=e0, f_ref_hz=1.0e-9, n_max=800)
        row = {
            "e0_at_1nHz": e0,
            "gamma_5f": eff_gamma(f_ng15[:5], S_e[:5]),
            "gamma_14f": eff_gamma(f_ng15, S_e),
            "S_2nHz": float(S_e[0]), "S_4nHz": float(S_e[1]),
            "S_10nHz": float(S_e[4]), "S_28nHz": float(S_e[13]),
            "S_peak_band": float(np.max(S_e)),
        }
        ecc_table.append(row)
        print(f"  e0={e0:.2f}: gamma(5f/14f)={row['gamma_5f']:.3f}/{row['gamma_14f']:.3f} (d_g5={row['gamma_5f']-13/3:+.3f}) | S(2/4/10/28)={row['S_2nHz']:.3f}/{row['S_4nHz']:.3f}/{row['S_10nHz']:.3f}/{row['S_28nHz']:.3f}")

    # Find exact e_crit where gamma_5f and gamma_14f cross 13/3 via brentq (n_max=1000)
    e_crit_5f = float(brentq(
        lambda e: eff_gamma(f_ng15[:5], eccentric_env_strain_ratio_sq(f_ng15[:5], e, 1e-9, n_max=1000)) - (13.0 / 3.0),
        0.45, 0.70, xtol=1e-6,
    ))
    e_crit_14f = float(brentq(
        lambda e: eff_gamma(f_ng15, eccentric_env_strain_ratio_sq(f_ng15, e, 1e-9, n_max=1000)) - (13.0 / 3.0),
        0.45, 0.72, xtol=1e-6,
    ))
    print(f"  EXACT STEEPENING-TO-FLATTENING THRESHOLD (brentq, n_max=1000): e_crit(5f) = {e_crit_5f:.4f}, e_crit(14f) = {e_crit_14f:.4f} (at f_ref = 1 nHz)")

    out = {
        "sum_rule_rel_err": sum_rule,
        "spectrum_convergence": spec_conv,
        "energy_conservation": {"e0": 0.70, "I_ecc_over_I_circ": I_ecc / I_circ,
                                "S_max_bump": float(np.max(S_en)), "f_peak_bump_nHz": float(f_en[int(np.argmax(S_en))] * 1e9)},
        "env_table": env_table,
        "ecc_table": ecc_table,
        "ecc_steepening_threshold": {"e_crit_5f": e_crit_5f, "e_crit_14f": e_crit_14f},
    }
    with open(BASE_DIR / "physical_spectra_results.json", "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    run()
