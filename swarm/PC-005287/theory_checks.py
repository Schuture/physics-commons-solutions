#!/usr/bin/env python3
"""
Exact zero-parameter analytical calculations and mean-field comparisons for PC-005287.
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mf_theory import hl_reset_solve, mf_levy_solve


def exact_turnover_D_coeffs(L=64, mu=1.0, d_div=1.0, d_iso=1.0, scalar=False):
    """Exact analytic D_to_xy / k, D_to_xx / k, D_to_pi / k for bal_dipole."""
    n = np.fft.fftfreq(L, d=1.0 / L)
    nx, ny = np.meshgrid(n, n, indexing="xy")
    nx = np.where(nx <= -L / 2, nx + L, nx)
    ny = np.where(ny <= -L / 2, ny + L, ny)
    qx = 2.0 * np.sin(np.pi * nx / L)
    qy = 2.0 * np.sin(np.pi * ny / L)
    q2 = qx ** 2 + qy ** 2
    nyq = (np.abs(nx - L / 2) < 1e-9) | (np.abs(ny - L / 2) < 1e-9)
    nz = q2 > 0
    if scalar:
        q4 = np.where(nz, q2 ** 2, 1.0)
        q2s = np.where(nz, q2, 1.0)
        Pxy = np.where(nz, 4 * qx ** 2 * qy ** 2 / q4, 1.0)
        P2i = np.where(nz & (~nyq), -2 * qx * qy / q2s, 0.0)
        P0_xy = Pxy.mean()
        G_xy_xy = -np.fft.ifft2(Pxy).real / P0_xy
        G_xy_ii = -np.fft.ifft2(P2i).real
        s_yy = (G_xy_xy ** 2).sum()
        s_yi = (G_xy_ii ** 2).sum()
        D_xy_k = 0.5 * ((d_div ** 2 / 3.0) * s_yy + 2.0 * d_iso ** 2 * s_yi)
        return dict(P0_xy=P0_xy, sum_G_xy_xy2=s_yy, sum_G_xy_iso2=s_yi, D_to_xy_over_k=D_xy_k)

    inorm = 1.0 / np.sqrt(1.0 + mu)
    vx = np.zeros((L, L)); vy = np.zeros((L, L)); vi = np.zeros((L, L))
    vx[nz] = np.where(nyq[nz], np.where(qy[nz] ** 2 >= qx[nz] ** 2, 1.0, -1.0),
                      (qy[nz] ** 2 - qx[nz] ** 2) / q2[nz]) * inorm
    vy[nz] = np.where(nyq[nz], 0.0, -2.0 * qx[nz] * qy[nz] / q2[nz]) * inorm
    vi[nz] = np.sqrt(mu) * inorm
    vs = [vx, vy, vi]
    P = np.zeros((3, 3, L, L))
    for a in range(3):
        for b in range(3):
            P[a, b] = vs[a] * vs[b]
            if a == b:
                P[a, b][~nz] = 1.0
    P0 = np.array([P[a, a].mean() for a in range(3)])
    # Unit normalized eigenstrains: e_xx=1/P0[0], e_xy=1/P0[1], e_iso=sqrt(mu)/P0[2] (dPi=1)
    # Parseval: sum_r G_{a,b}(r)^2 = mean_q |P_{a,b}(q)|^2 / P0[b]^2  (with sqrt(mu) factor for iso)
    def g2(a, b, fac=1.0):
        return float((P[a, b] ** 2).mean() / (P0[b] ** 2) * fac)
    # Note: for s_iso -> Pi = -s_iso/sqrt(mu), factor is 1/mu for a=2, mu for b=2
    s_xx_xx = g2(0, 0); s_xx_xy = g2(0, 1); s_xx_ii = g2(0, 2, mu)
    s_xy_xx = g2(1, 0); s_xy_xy = g2(1, 1); s_xy_ii = g2(1, 2, mu)
    s_pi_xx = g2(2, 0, 1.0 / mu); s_pi_xy = g2(2, 1, 1.0 / mu); s_pi_ii = g2(2, 2, 1.0)
    # For bal_dipole: div has var(ex)=var(ey)=d_div^2/6, div+apop have var(dPi)=2*d_iso^2
    v_div = d_div ** 2 / 6.0
    v_iso = 2.0 * d_iso ** 2
    D_xx_k = 0.5 * (v_div * (s_xx_xx + s_xx_xy) + v_iso * s_xx_ii)
    D_xy_k = 0.5 * (v_div * (s_xy_xx + s_xy_xy) + v_iso * s_xy_ii)
    D_pi_k = 0.5 * (v_div * (s_pi_xx + s_pi_xy) + v_iso * s_pi_ii)
    # Also exact HL-like coupling alpha_eff = 0.5 * sum_{r!=0} G^2 for force-balanced and non-FB
    alpha_fb_xy = 0.5 * (s_xy_xx + s_xy_xy - 1.0)  # rough single-channel
    alpha_uncorr_xx = 0.5 * (1.0 / P0[0] - 1.0)
    alpha_uncorr_xy = 0.5 * (1.0 / P0[1] - 1.0)
    return dict(
        P0=P0,
        D_to_xx_over_k=D_xx_k, D_to_xy_over_k=D_xy_k, D_to_pi_over_k=D_pi_k,
        s_xy_xx=s_xy_xx, s_xy_xy=s_xy_xy, s_xy_ii=s_xy_ii,
        s_xx_xx=s_xx_xx, s_xx_xy=s_xx_xy, s_xx_ii=s_xx_ii,
        s_pi_xx=s_pi_xx, s_pi_xy=s_pi_xy, s_pi_ii=s_pi_ii,
        alpha_uncorr_xx=alpha_uncorr_xx, alpha_uncorr_xy=alpha_uncorr_xy,
        div_frac_xy=(v_div * (s_xy_xx + s_xy_xy)) / (2.0 * D_xy_k),
        iso_frac_xy=(v_iso * s_xy_ii) / (2.0 * D_xy_k),
        ker_frac_xx=1.0 - P0[0], ker_frac_xy=1.0 - P0[1], ker_frac_pi=1.0 - P0[2],
    )


def check_tahaei_eqC6_typo():
    """Verify exact quasistatic zero-stress SRD solution of D_m P'' - P + (gamma+1) delta(s) = 0, P(+-1)=0."""
    # Exact solution of D_m P'' - P = 0 on (0,1) with P(1)=0 and flux jump -2 D_m P'(0+) = gamma+1:
    # Let P(s) = C * sinh((1-|s|)/sqrt(Dm)).
    # Then P'(0+) = -(C/sqrt(Dm)) * cosh(1/sqrt(Dm)).
    # Jump: 2*sqrt(Dm)*C*cosh(1/sqrt(Dm)) = gamma+1  =>  C = (gamma+1)/(2*sqrt(Dm)*cosh(1/sqrt(Dm)))!
    # Check slope at s=1: P'(1-) = -C/sqrt(Dm) = -(gamma+1)/(2*Dm*cosh(1/sqrt(Dm))).
    # Compare with Tahaei 2605.12109 Eq. C6/C7: C_paper = (gamma+1)/(2*sinh(1/sqrt(Dm))), A_paper = (gamma+1)/(sqrt(Dm)*sinh(1/sqrt(Dm))).
    # Note: int_{-1}^1 P(s) ds = 2*C*sqrt(Dm)*(cosh(1/sqrt(Dm)) - 1) = (gamma+1)*(1 - sech(1/sqrt(Dm))) = 1 => gamma+1 = 1/(1-sech(1/sqrt(Dm))).
    k = 1e-8
    cD = 1.0 / 12.0
    alpha = 0.25
    sol = hl_reset_solve(0.0, cD * k, k, alpha)
    Dm = alpha * (sol["Gamma"] / k) + cD
    inv_sD = 1.0 / np.sqrt(Dm)
    gam1 = sol["Gamma"] / k + 1.0
    A_exact = gam1 / (2.0 * Dm * np.cosh(inv_sD))
    A_paper = gam1 / (np.sqrt(Dm) * np.sinh(inv_sD))
    A_exact_norm = 1.0 / (2.0 * Dm * (np.cosh(inv_sD) - 1.0))
    # Numerical P(1 - x) / x at x = 1e-2 (far outside boundary layer sqrt(D*tau) ~ 3e-5!)
    x = 1e-2
    A_ode = sol["eval_p"](1.0 - x) / x
    return dict(Dm=Dm, A_ode=A_ode, A_exact=A_exact, A_exact_norm=A_exact_norm, A_paper=A_paper,
                ratio_exact=A_ode / A_exact, ratio_paper=A_ode / A_paper)


def crossover_ddiv_HL_reset(alpha=0.25, sc=1.0, k=1e-2, phi=1.0):
    """Exact HL-reset vs HL-ind crossover c_D* and corresponding d_div* (d_iso=0)."""
    # Exact c_D* = sc^2 * (1 - 2*alpha/sc^2) / (12 * phi)
    cD_star = sc ** 2 * (1.0 - 2.0 * alpha / sc ** 2) / (12.0 * phi)
    c = exact_turnover_D_coeffs(L=64, mu=1.0, d_div=1.0, d_iso=0.0)
    d_div_star = np.sqrt(cD_star / c["D_to_xy_over_k"])
    # Also sweep d_div numerically at k=1e-2
    rows = []
    for dd in [0.15, 0.25, 0.4, 0.6, 1.0, 1.5, 2.0, 3.0]:
        D0 = k * c["D_to_xy_over_k"] * dd ** 2
        s_in = hl_reset_solve(1e-6, D0, 0.0, alpha, sigma_c=sc)
        s_sr = hl_reset_solve(1e-6, D0, phi * k, alpha, sigma_c=sc)
        rows.append((dd, D0, s_in["sigma"] / 1e-6, s_sr["sigma"] / 1e-6, s_sr["sigma"] / s_in["sigma"]))
    return cD_star, d_div_star, rows


if __name__ == "__main__":
    print("=== Exact discrete Eshelby variance coefficients (L=64, mu=1) ===")
    c3 = exact_turnover_D_coeffs(64, 1.0, 1.0, 1.0, scalar=False)
    for k, v in c3.items():
        print(f"  {k:18s} = {v}")
    c3_0 = exact_turnover_D_coeffs(64, 1.0, 1.0, 0.0, scalar=False)
    print(f"  d_iso=0: D_to_xy/k = {c3_0['D_to_xy_over_k']:.6f}, D_to_xx/k = {c3_0['D_to_xx_over_k']:.6f}, D_to_pi/k = {c3_0['D_to_pi_over_k']:.6f}")
    cs = exact_turnover_D_coeffs(64, 1.0, 1.0, 1.0, scalar=True)
    print(f"  scalar:  P0_xy={cs['P0_xy']:.5f} sum_Gxy2={cs['sum_G_xy_xy2']:.5f} sum_Giso2={cs['sum_G_xy_iso2']:.5f} D_to_xy/k={cs['D_to_xy_over_k']:.6f}")

    print("\n=== Check Tahaei 2605.12109 Eq. C6/C7 (k=1e-8) ===")
    tc = check_tahaei_eqC6_typo()
    for k, v in tc.items():
        print(f"  {k:14s} = {v:.6f}")

    print("\n=== HL-reset vs HL-ind crossover (phi=1, alpha=0.25, sc=1, k=1e-2, d_iso=0) ===")
    cD_s, dd_s, rows = crossover_ddiv_HL_reset(0.25, 1.0, 1e-2, 1.0)
    print(f"  Asymptotic c_D* = {cD_s:.5f}, d_div* = {dd_s:.3f}")
    for dd, D0, ei, es, rat in rows:
        print(f"    d_div={dd:.2f} D0={D0:.3e} eta_ind={ei:8.2f} eta_reset={es:8.2f} ratio={rat:.4f}")

    # Check exact extrusion stationarity, single-site renewal decomposition, cage variance & energy balance
    from analyze import parse_lag_file
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    lf = os.path.join(data_dir, "lag_bal_ext_L64_k1e-2_g1e-2.dat")
    if os.path.exists(lf):
        ld = parse_lag_file(lf)
        by_w = {round(r["wdt"], 2): r for r in ld["xlags"]}
        r2000 = by_w[2000.0]; r200 = by_w[200.0]; r500 = by_w[500.0]
        en = ld["energy"]
        k = ld["meta"]["k"]
        dex_1site = 0.5 * k * (2.0 ** 2) * c3["s_xy_ii"] * r2000["F_ex"]
        e_err = abs(en["e_tot"] - en["e_pl_diss"]) / en["e_pl_diss"]
        stat_err = abs(r2000["Dto_xy_c"] - r2000["Dpl_xy_c"]) / r2000["Dpl_xy_c"]
        trace_err = abs((r2000["Dto_xx_c"] + r2000["Dto_xy_c"]) - r2000["Dto_pi_c"]) / r2000["Dto_pi_c"]
        cage_200 = 200.0 * (r200["Dto_xy_c"] - r2000["Dto_xy_c"])
        cage_500 = 500.0 * (r500["Dto_xy_c"] - r2000["Dto_xy_c"])
        print("\n=== Exact bal_ext stationarity, renewal & energy checks (L=64, k=gd=1e-2) ===")
        print(f"  energy closure |e_tot - e_pl_diss|/e_pl = {e_err:.3e}")
        print(f"  stationarity   |Dto_xy - Dpl_xy|/Dpl    = {stat_err:.3e} (w=2000)")
        print(f"  rank-1 trace   |Dxx+Dxy - Dpi|/Dpi      = {trace_err:.3e} (w=2000)")
        print(f"  1-site renewal Dex_pred={dex_1site:.5e} vs Dex_meas={r2000['Dex_xy_c']:.5e} (rel={abs(dex_1site-r2000['Dex_xy_c'])/r2000['Dex_xy_c']:.3e})")
        print(f"  bounded cage variance w*[Dto(w)-Dto(2000)]: w=200 -> {cage_200:.4f}, w=500 -> {cage_500:.4f} (rms ~ {np.sqrt(max(cage_200,0)):.3f} sigma_Y)")
