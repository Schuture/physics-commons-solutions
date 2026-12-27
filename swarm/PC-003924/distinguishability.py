#!/usr/bin/env python3
"""
Exact finite-window distinguishability analysis (Theorem 1) for algebraic power-law
l(t) = c * t^(1/z), thermal-avalanche inverse-log l(t) = A * [ln(tau_alpha/t)]^(-nu)
(Tahaei et al., PRX 2023), activated log front l(t) = c0 + b*T*ln(t/t0) (Herrero & Berthier,
PRL 2024), and unit-cell-floored power law l(t) = 1 + c * t^(1/z).

Uses exact closed-form L2 Legendre projection on s = ln(t/t_mid) in [-W/2, W/2],
verified against numerical quadrature and series expansion in rho = W / (2*u0).
"""
import json, math, os
import numpy as np
from scipy import integrate
from scipy.optimize import brentq, least_squares, minimize


def closed_form_var_epm_vs_pl(rho):
    """Exact continuous variance (1/2) int_{-1}^{1} (-ln(1-rho*y) - m0 - m1*y)^2 dy."""
    if rho <= 0.0:
        return 0.0
    if rho < 1e-3:
        return (rho**4) / 45.0 * (1.0 + 34.0 / 35.0 * rho**2 + 29.0 / 35.0 * rho**4)
    a, b = 1.0 - rho, 1.0 + rho
    # Antiderivative of (-ln u)^k: u*(ln u)^2 - 2u*ln u + 2u
    def F1(u): return u * (math.log(u) - 1.0)
    def F2(u): lu = math.log(u); return u * (lu * lu - 2.0 * lu + 2.0)
    # m0 = -(1/(2 rho)) int_a^b ln u du
    m0 = -(F1(b) - F1(a)) / (2.0 * rho)
    # m2_raw = (1/(2 rho)) int_a^b (ln u)^2 du
    m2_raw = (F2(b) - F2(a)) / (2.0 * rho)
    # m1 = (3/2) int_{-1}^1 y * (-ln(1-rho*y)) dy; y = (1-u)/rho, dy = -du/rho
    # = (3/(2 rho^2)) int_a^b (u - 1) * ln u du
    def Fu1(u):
        lu = math.log(u)
        return 0.5 * u * u * (lu - 0.5)
    m1 = 1.5 / (rho * rho) * ((Fu1(b) - Fu1(a)) - (F1(b) - F1(a)))
    var = m2_raw - m0 * m0 - (m1 * m1) / 3.0
    return max(var, 0.0)


def rms_epm_vs_pl(rho, nu=1.0):
    return nu * math.sqrt(closed_form_var_epm_vs_pl(rho))


def rms_epm_vs_pl_asym(rho, nu=1.0):
    return nu * (rho * rho) / (3.0 * math.sqrt(5.0))


def main():
    base = os.path.dirname(os.path.abspath(__file__))
    data_path = os.path.join(base, "data", "published_scalliet2022.json")
    d = json.load(open(data_path))

    # 1. Verify exact closed form against numerical quadrature
    exact_check = []
    max_cf_err = 0.0
    for rho in [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.85, 0.95]:
        cf = rms_epm_vs_pl(rho, 1.0)
        def f(y): return -math.log(1.0 - rho * y)
        m0 = integrate.quad(f, -1, 1, epsabs=1e-13, epsrel=1e-13)[0] * 0.5
        m1 = integrate.quad(lambda y: y * f(y), -1, 1, epsabs=1e-13, epsrel=1e-13)[0] * 1.5
        qd = math.sqrt(max(integrate.quad(lambda y: (f(y) - m0 - m1 * y)**2, -1, 1, epsabs=1e-13)[0] * 0.5, 0.0))
        max_cf_err = max(max_cf_err, abs(cf - qd))
        exact_check.append({"rho": rho, "closed_form": cf, "quad": qd, "asym": rms_epm_vs_pl_asym(rho, 1.0)})
    print(f"Closed-form vs quad max error: {max_cf_err:.3e}")

    # 2. Exact minimum window D_min (decades) for 5-sigma (Delta chi2 = 25) separation of EPM(nu=0.9) vs PL
    dmin_table = {}
    for u_cut in [1.87, 3.0, 4.0, 5.0, 7.0, 9.0]:
        row = {}
        for sig in [0.005, 0.01, 0.02, 0.03]:
            def fn(dd):
                W = dd * math.log(10.0)
                rho = W / (2.0 * (u_cut + 0.5 * W))
                return math.sqrt(10.0 * dd) * rms_epm_vs_pl(rho, 0.9) / sig - 5.0
            row[str(sig)] = float(brentq(fn, 0.2, 40.0))
        dmin_table[str(u_cut)] = row

    # 3. Audit of Scalliet et al. (2022) state points (x <= 0.16, ell >= 1.15)
    audit = {}
    for T_str in ["0.11", "0.095", "0.0853", "0.0775"]:
        pts = np.array(d["fig18"]["chord_mean"][T_str])
        m = (pts[:, 0] <= 0.16) & (pts[:, 1] >= 1.15)
        xm, ym = pts[m, 0], pts[m, 1]
        lx, ly, u = np.log(xm), np.log(ym), -np.log(xm)
        M = len(xm)
        W = float(lx.max() - lx.min())
        D = W / math.log(10.0)
        u0 = float(-0.5 * (lx.max() + lx.min()))
        u_cut = float(u.min())
        rho = W / (2.0 * u0)
        sc = lx - lx.mean()
        p2 = np.polyfit(sc, ly, 2)
        sig_est = float(math.sqrt(np.sum((ly - np.polyval(p2, sc))**2) / max(M - 3, 1)))
        g10 = -np.log(u)
        rms_disc10 = float(math.sqrt(np.mean((g10 - np.polyval(np.polyfit(lx, g10, 1), lx))**2)))
        snr_10 = math.sqrt(M) * rms_disc10 / sig_est
        snr_09 = 0.9 * snr_10
        d3 = brentq(lambda dd: math.sqrt(10 * dd) * rms_epm_vs_pl(dd * math.log(10) / (2 * (u_cut + 0.5 * dd * math.log(10))), 0.9) / sig_est - 3.0, 0.2, 40.0)
        d5 = brentq(lambda dd: math.sqrt(10 * dd) * rms_epm_vs_pl(dd * math.log(10) / (2 * (u_cut + 0.5 * dd * math.log(10))), 0.9) / sig_est - 5.0, 0.2, 40.0)
        audit[T_str] = {
            "M": M, "D": D, "u0": u0, "u_cut": u_cut, "rho": rho,
            "sigma_est": sig_est, "rms_disc_nu1": rms_disc10,
            "snr_nu1": snr_10, "snr_nu09": snr_09,
            "D_min_3sig": float(d3), "D_min_5sig": float(d5),
        }
        print(f"  T={T_str:6s}: M={M:2d}, D={D:.2f}, u0={u0:.2f}, sig={sig_est:.4f}, SNR(0.9)={snr_09:.2f}s, D_min(5s)={d5:.2f}")

    # 4. EPM(nu=1, A=11.294) vs PL+1 (1 + c*x^(1/z)) minimax separation
    epm_vs_pl1 = []
    for d_lo, d_hi in [(-4, -1), (-5, -1), (-5, -2), (-6, -2), (-7, -2), (-8, -2), (-10, -2)]:
        lx = np.linspace(d_lo * math.log(10), d_hi * math.log(10), (d_hi - d_lo) * 10 + 1)
        u = -lx
        ly_epm = np.log(11.294 / u)
        sol = least_squares(lambda p: ly_epm - np.log(1.0 + np.exp(p[0] + p[1] * lx)), [2.0, 0.38])
        rms = float(math.sqrt(np.mean(sol.fun**2)))
        epm_vs_pl1.append({
            "window": f"10^{d_lo}..10^{d_hi}", "decades": d_hi - d_lo, "M": len(lx),
            "min_rms": rms, "best_z": float(1.0 / sol.x[1]),
            "snr_2pct": float(math.sqrt(len(lx)) * rms / 0.02),
            "snr_1pct": float(math.sqrt(len(lx)) * rms / 0.01),
        })

    # 4b. True L_inf minimax separation for 11.294/u vs 1 + c*x^(1/z)
    epm_vs_pl1_linf = []
    for d_lo, d_hi in [(-4, -1), (-5, -1), (-5, -2)]:
        lx_g = np.linspace(d_lo * math.log(10), d_hi * math.log(10), 2001)
        ly_epm_g = np.log(11.294 / (-lx_g))
        sol_inf = minimize(
            lambda p: float(np.max(np.abs(ly_epm_g - np.log(1.0 + np.exp(p[0] + p[1] * lx_g))))),
            [2.0, 0.4],
            method="Nelder-Mead",
            options={"xatol": 1e-8, "fatol": 1e-8},
        )
        epm_vs_pl1_linf.append({
            "window": f"10^{d_lo}..10^{d_hi}",
            "linf_err": float(sol_inf.fun),
            "best_z": float(1.0 / sol_inf.x[1]),
        })

    # 5. Also verify HB-log vs EPM opposite-curvature SNR (double separation!)
    hb_vs_epm = []
    for rho in [0.15, 0.30, 0.50, 0.67]:
        def f(y): return -0.9 * math.log(1.0 - rho * y) - math.log(1.0 + rho * y)
        m0 = integrate.quad(f, -1, 1)[0] * 0.5
        m1 = integrate.quad(lambda y: y * f(y), -1, 1)[0] * 1.5
        rms_he = math.sqrt(max(integrate.quad(lambda y: (f(y) - m0 - m1 * y)**2, -1, 1)[0] * 0.5, 0.0))
        hb_vs_epm.append({"rho": rho, "rms_hb_vs_epm": rms_he, "rms_pl_vs_epm": rms_epm_vs_pl(rho, 0.9)})

    out = {
        "max_closed_form_err": max_cf_err,
        "exact_check": exact_check,
        "D_min_5sig_nu09": dmin_table,
        "scalliet_audit": audit,
        "epm_vs_pl1": epm_vs_pl1,
        "epm_vs_pl1_linf": epm_vs_pl1_linf,
        "hb_vs_epm": hb_vs_epm,
    }
    json.dump(out, open(os.path.join(base, "data", "distinguishability_results.json"), "w"), indent=2)
    print("Saved data/distinguishability_results.json")


if __name__ == "__main__":
    main()
