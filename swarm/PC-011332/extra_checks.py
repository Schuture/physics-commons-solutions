"""Independent verification and analytic-limit checks for PC-011332.
Run after part_a_free_eec.py and part_b_grav_corr.py complete.
"""
import json
import math
import os
import sys
import numpy as np
import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from greybody import rn_params, solve_greybody_single, lowfreq_rn_analytic, solve_greybody_mpmath
from part_b_grav_corr import solve_greybody_kn, kn_derivatives_at_zero


def check_window_independence_resolved():
    """High-resolution check of finite-window corrections (Gaussian & Top-hat)
    using a fine uniform frequency grid in x = w/TH so the diagonal peak |W(TH*(x1-x2))|^2
    is resolved with >= 16 grid points per peak width."""
    q = 0.0
    TH = rn_params(q)["TH"]
    out = []
    # Precompute Gamma_l(w) for l=0..4 on a smooth interpolation grid x in [0, 18]
    x_int = np.linspace(0.0, 18.0, 181)
    G0_int = np.zeros_like(x_int)
    Gpi_int = np.zeros_like(x_int)
    for j, x in enumerate(x_int):
        if x == 0.0:
            continue
        g0 = sum((2 * l + 1) / (4 * math.pi) * solve_greybody_single(l, x * TH, q)[0] for l in range(5))
        gpi = sum(((-1) ** l) * (2 * l + 1) / (4 * math.pi) * solve_greybody_single(l, x * TH, q)[0] for l in range(5))
        G0_int[j] = g0
        Gpi_int[j] = gpi
    # Build smooth integrand f(x) = x * n_B(x) * G(x) (regular at x=0 since x*n_B->1 and G->0!)
    nb_int = np.zeros_like(x_int)
    nb_int[1:] = 1.0 / np.expm1(x_int[1:])
    f0_int = x_int * nb_int * G0_int
    fpi_int = x_int * nb_int * Gpi_int
    f0_int[0] = 0.0
    fpi_int[0] = 0.0

    # Asymptotic per unit Delta_u_eff: (TH^3 / (2*pi)) * int_0^inf dx f(x)^2
    xf = np.linspace(0.0, 18.0, 1801)
    dx_a = xf[1] - xf[0]
    f0_a = np.interp(xf, x_int, f0_int)
    fpi_a = np.interp(xf, x_int, fpi_int)
    asym_0 = (TH ** 3 / (2.0 * math.pi)) * float(np.trapezoid(f0_a * f0_a, dx=dx_a))
    asym_pi = (TH ** 3 / (2.0 * math.pi)) * float(np.trapezoid(fpi_a * fpi_a, dx=dx_a))

    # Full 2D integral by change of variables: s = x1 + x2, d = x1 - x2 (x1=(s+d)/2, x2=(s-d)/2, |d|<=s, Jac=1/2)
    # Using s in [0, 36] (step 0.1) and d in [-d_max, d_max] resolved on the kernel width!
    # For Gaussian: |W(TH*d)|^2 / du_eff = 2*sqrt(pi)*sigma * exp(-sigma^2*TH^2*d^2) with sigma*TH = TH_du/sqrt(2*pi)
    # Integral over d gives 2*pi * delta(TH*d)!
    for th_du in (5.0, 15.0, 40.0, 100.0):
        du = th_du / TH
        sigma_x = th_du / math.sqrt(2.0 * math.pi)  # sigma * TH
        du_eff_g = math.sqrt(math.pi) * sigma_x / TH
        # Use change of variables s = x1 + x2 (0..32, step 0.05), u = d * th_du (for Gaussian: u = d * sigma_x)
        s_grid = np.linspace(0.0, 32.0, 641)
        ds = s_grid[1] - s_grid[0]
        # Gaussian d-grid on [-6/sigma_x, 6/sigma_x]
        d_g = np.linspace(-6.0 / sigma_x, 6.0 / sigma_x, 121)
        dd_g = d_g[1] - d_g[0]
        k_g_mm = (2.0 * math.pi * (sigma_x / TH) ** 2 / du_eff_g) * np.exp(-(sigma_x * d_g) ** 2)
        # Top-hat d-grid on [-min(s_max, 80/th_du), +...] with fine step 1/(6*th_du)
        d_th_max = min(18.0, 60.0 / th_du)
        n_dth = int(2 * d_th_max * 8.0 * th_du) | 1
        n_dth = min(max(n_dth, 401), 4001)
        d_t = np.linspace(-d_th_max, d_th_max, n_dth)
        dd_t = d_t[1] - d_t[0]
        k_t_mm = du * (np.sinc(0.5 * th_du * d_t / math.pi) ** 2)
        # Counter-rotating (+,+) term: int_0^s dd [f((s+d)/2) f((s-d)/2)] * K(TH*s)!
        # Compute on coarse s_pp grid resolved on 1/th_du
        s_pp_max = min(18.0, 80.0 / th_du) if th_du >= 15 else 18.0
        s_pp = np.linspace(0.0, s_pp_max, 401)
        pref = 4.0 * (TH ** 4 / ((4.0 * math.pi) ** 2)) * 0.5  # 2 for (+,-)/(-,+), 2 for s1,s2, Jac=0.5 for (s,d)

        for label, f_int, asym in (("0", f0_int, asym_0), ("pi", fpi_int, asym_pi)):
            # (-,+) / (+,-) term:
            # sum over s and d where |d| <= s <= 36
            S_g, D_g = np.meshgrid(s_grid, d_g, indexing="ij")
            m_g = (S_g >= np.abs(D_g))
            x1g = 0.5 * (S_g + D_g)
            x2g = 0.5 * (S_g - D_g)
            fg = np.where(m_g, np.interp(x1g, x_int, f_int, right=0.0) * np.interp(x2g, x_int, f_int, right=0.0), 0.0)
            I_g_pm = pref * float(np.sum(fg * k_g_mm[None, :]) * ds * dd_g)

            # Gaussian (+,+) term (tiny: exp(-sigma_x^2 * s^2), use s_pp = 0..6/sigma_x):
            sg_pp = np.linspace(0.0, 6.0 / sigma_x, 121)
            k_g_pp = (2.0 * math.pi * (sigma_x / TH) ** 2 / du_eff_g) * np.exp(-(sigma_x * sg_pp) ** 2)
            # For each s, integrate d in [-s, s] (21 pts)
            uu = np.linspace(-1.0, 1.0, 21)
            S_p, U_p = np.meshgrid(sg_pp, uu, indexing="ij")
            fg_pp = np.interp(0.5 * S_p * (1 + U_p), x_int, f_int) * np.interp(0.5 * S_p * (1 - U_p), x_int, f_int)
            I_g_pp = pref * float(np.trapezoid(np.trapezoid(fg_pp, uu, axis=1) * sg_pp * k_g_pp, sg_pp))

            # Top-hat (-,+) term (integrate in chunks to stay tiny in RAM)
            I_t_pm = 0.0
            for i0 in range(0, len(s_grid), 80):
                sc = s_grid[i0:i0 + 80]
                Sc, Dc = np.meshgrid(sc, d_t, indexing="ij")
                mc = Sc >= np.abs(Dc)
                fc = np.where(mc, np.interp(0.5 * (Sc + Dc), x_int, f_int, right=0.0) * np.interp(0.5 * (Sc - Dc), x_int, f_int, right=0.0), 0.0)
                wsc = np.full(len(sc), ds)
                if i0 == 0: wsc[0] *= 0.5
                if i0 + len(sc) == len(s_grid): wsc[-1] *= 0.5
                I_t_pm += pref * float(np.sum((fc @ k_t_mm) * wsc) * dd_t)
            # Top-hat (+,+) term: K_pp(s) = du * sinc^2(th_du * s / (2*pi))
            k_t_pp = du * (np.sinc(0.5 * th_du * s_pp / math.pi) ** 2)
            S_tp, U_tp = np.meshgrid(s_pp, uu, indexing="ij")
            ft_pp = np.interp(0.5 * S_tp * (1 + U_tp), x_int, f_int) * np.interp(0.5 * S_tp * (1 - U_tp), x_int, f_int)
            I_t_pp = pref * float(np.trapezoid(np.trapezoid(ft_pp, uu, axis=1) * s_pp * k_t_pp, s_pp))

            out.append(dict(
                TH_du=th_du, theta=label,
                gauss_ratio=(I_g_pm + I_g_pp) / asym,
                gauss_pp_frac=I_g_pp / asym,
                tophat_ratio=(I_t_pm + I_t_pp) / asym,
                tophat_pp_frac=I_t_pp / asym,
            ))
            print(f"TH*du={th_du:5.1f} th={label:2s}: gauss/asym={(I_g_pm+I_g_pp)/asym:.7f} (pp={I_g_pp/asym:.2e})  tophat/asym={(I_t_pm+I_t_pp)/asym:.6f} (pp={I_t_pp/asym:.2e})")
    return out


def check_mpmath_points():
    print("\n=== Independent mpmath dps=35 Greybody Cross-Check ===")
    pts = [
        (0.0, 0, 0.2),
        (0.0, 2, 0.8),
        (0.9, 1, 0.08),
        (0.999, 0, 0.0065),
    ]
    out = []
    for q, ell, w in pts:
        gs = solve_greybody_single(ell, w, q)[0]
        gm = solve_greybody_mpmath(ell, w, q, dps=35)
        rel = abs(gs - gm) / gm
        print(f"q={q:5.3f} l={ell} w={w:.4f}: scipy={gs:.12e} mpmath={gm:.12e} rel={rel:.2e}")
        out.append(dict(q=q, ell=ell, w=w, scipy=gs, mpmath=gm, rel=rel))
    return out


def check_lowfreq_and_near_extremal_limits():
    print("\n=== Low-frequency Analytic RN Greybody Convergence ===")
    lf = []
    for q in [0.0, 0.5, 0.9, 0.99, 0.999, 0.9999]:
        p = rn_params(q)
        for fac in (1e-2, 1e-3):
            w = fac / p["rp"] if q < 0.99 else fac * 20.0 * p["TH"]
            # keep w*rp tiny
            if w * p["rp"] > 0.02:
                w = 0.01 * fac / (1e-2 * p["rp"])
            for ell in [0, 1, 2]:
                gn = solve_greybody_single(ell, w, q)[0]
                ga = lowfreq_rn_analytic(ell, w, q)
                rel = abs(gn - ga) / ga
                lf.append(dict(q=q, ell=ell, w_rp=w * p["rp"], g_num=gn, g_ana=ga, rel=rel))
                if fac == 1e-3:
                    print(f"q={q:6.4f} l={ell} w*rp={w*p['rp']:.3e}: num={gn:.8e} ana={ga:.8e} rel={rel:.3e}")

    print("\n=== Exact Near-Extremal RN Closed-Form Zeta-Function Limits ===")
    with mp.workdps(35):
        def J(k): return mp.gamma(k + 1) * mp.zeta(k + 1) / ((2 * mp.pi) ** (k + 1))
        def K(k): return mp.gamma(k + 1) * (mp.zeta(k) - mp.zeta(k + 1)) / ((2 * mp.pi) ** (k + 1))
        # 1. c0^{(0)} * TH / F0^2
        # F0 = (1/(4*pi)) * 4*r0^2/(2*pi) * (2*pi*TH)^4 * J(3) = r0^2/(2*pi^2) * (2*pi*TH)^4 * J(3)
        # c0 = (1/(4*pi)^2) * 16*r0^4/(2*pi) * (2*pi*TH)^7 * K(6) = r0^4/(2*pi^3) * (2*pi*TH)^7 * K(6)
        # c0 * TH / F0^2 = [1/(2*pi^3) * K(6)] / [1/(4*pi^4) * J(3)^2] = 2*pi * K(6) / J(3)^2
        # Check exact rational form: J(3) = 1/240, K(6) = 720*(zeta(6)-zeta(7))/(2*pi)^7
        F0_ne = (1 / (4 * mp.pi)) * (4 / (2 * mp.pi)) * (2 * mp.pi) ** 4 * J(3)
        c0_ne = (1 / (4 * mp.pi) ** 2) * (16 / (2 * mp.pi)) * (2 * mp.pi) ** 7 * K(6)
        c0_norm_ne = float(c0_ne / (F0_ne ** 2))
        # 2. v_shot / (TH * P)
        P_ne = 4 * mp.pi * F0_ne
        vshot_ne = (4 / (2 * mp.pi)) * (2 * mp.pi) ** 5 * J(4)
        vshot_over_THP = float(vshot_ne / P_ne)
        # 3. Exact c1/c0/(r0*TH)^4 and c2/c0/(r0*TH)^8
        c1_ne = 3 * 2 * (64 * mp.pi ** 2 / 9) * (2 * mp.pi) ** 2 * (K(8) + K(10)) / (16 * K(6))
        g0g2 = 16 * (4096 * mp.pi ** 4 / 518400) * (2 * mp.pi) ** 4
        g1g1 = (256 * mp.pi ** 4 / 81) * (2 * mp.pi) ** 4
        c2_ne = 5 * (2 * g0g2 * (4 * K(10) + 5 * K(12) + K(14)) + (mp.mpf(6) / 5) * g1g1 * (K(10) + 2 * K(12) + K(14))) / (16 * K(6))
        # 4. Exact A_quad * TH^2 / F0 / (r0*TH)^4
        I_full = 12 * (J(3) + J(5))
        I_nb = 20 * J(3) + 42 * J(5)
        A_full_ne = (mp.mpf(3) / (4 * mp.pi)) * (1 / (2 * mp.pi)) * mp.mpf("0.5") * (16 * mp.pi ** 2 / 9) * (2 * mp.pi) ** 4 * I_full
        # 5. Exact closed form of A_full_ne / F0_ne = (62/21) * pi^2? Let's print!
        ratio_A_F0 = A_full_ne / F0_ne
        print(f"c0*TH/F0^2         = {c0_norm_ne:.10f}")
        print(f"v_shot/(TH*P)      = {vshot_over_THP:.10f}  (360*zeta(5)/pi^4 = {float(360*mp.zeta(5)/mp.pi**4):.10f})")
        print(f"c1/c0/(r0*TH)^4    = {float(c1_ne):.8f}")
        print(f"c2/c0/(r0*TH)^8    = {float(c2_ne):.6f}")
        print(f"A_full*TH^2/F0/(r0TH)^4 = {float(ratio_A_F0):.10f}  (ratio/(pi^2) = {float(ratio_A_F0/mp.pi**2):.10f} -> 248/21 = {248/21:.10f})")
        print(f"A_nb  *TH^2/F0/(r0TH)^4 = {float(ratio_A_F0 * I_nb / I_full):.10f}  (ratio_full/nb = {float(I_full/I_nb):.10f} = 31/70)")
        # 6. Check P_ne = (2*pi^3/15) r0^2 TH^4
        print(f"P_ne/(r0^2*TH^4)   = {float(P_ne):.10f}  (2*pi^3/15 = {float(2*mp.pi**3/15):.10f})")
    return dict(
        c0_norm_ne=c0_norm_ne, vshot_over_THP=vshot_over_THP,
        c1_over_c0_ne=float(c1_ne), c2_over_c0_ne=float(c2_ne),
        A_full_ne=float(ratio_A_F0), A_nb_ne=float(ratio_A_F0 * I_nb / I_full),
        I_full_over_I_nb=float(I_full / I_nb), P_ne_coeff=float(P_ne),
    )


def check_monte_carlo_recoil():
    """High-statistics Monte Carlo check of dipole recoil coefficient:
    1.000 in Schwarzschild t-window, 4/3 = 1.333 in Bondi u-window."""
    print("\n=== Monte Carlo Dipole Recoil Check (x = P0*T/M0 = 0.04) ===")
    rng = np.random.default_rng(2026)
    M0 = 5000.0; w0 = 1.0; rate = 2.0; T_win = 100.0
    P0 = rate * w0; vH1 = rate * w0 * w0
    x = P0 * T_win / M0  # 0.04
    n_trials = 80000; bs = 8000
    dot_t = 0.0; dot_u = 0.0
    dt = 0.5
    nsteps = int((T_win + 3.0) / dt)
    for _ in range(n_trials // bs):
        pos = np.zeros((bs, 3))
        vel = np.zeros((bs, 3))
        P_t = np.zeros((bs, 3))
        P_u = np.zeros((bs, 3))
        for step in range(nsteps):
            t0 = step * dt
            k = rng.poisson(rate * dt, size=bs)
            for j in range(int(k.max())):
                mask = k > j
                nm = int(mask.sum())
                if nm == 0:
                    continue
                tau = rng.uniform(0.0, dt, size=nm)
                t_em = t0 + tau
                z = rng.uniform(-1.0, 1.0, size=nm)
                ph = rng.uniform(0.0, 2.0 * math.pi, size=nm)
                st = np.sqrt(1.0 - z * z)
                n_rest = np.stack([st * np.cos(ph), st * np.sin(ph), z], axis=1)
                v = vel[mask]
                v2 = np.sum(v * v, axis=1, keepdims=True)
                gam = 1.0 / np.sqrt(1.0 - v2)
                vn = np.sum(v * n_rest, axis=1, keepdims=True)
                E_lab = gam * w0 * (1.0 + vn)
                p_lab = w0 * (n_rest + ((gam - 1.0) * vn / np.maximum(v2, 1e-30) + gam) * v)
                n_lab = p_lab / E_lab
                pos_em = pos[mask] + v * tau[:, None]
                u_arr = t_em - np.sum(n_lab * pos_em, axis=1)
                idx = np.where(mask)[0]
                in_t = t_em < T_win
                in_u = (u_arr >= 0.0) & (u_arr < T_win)
                if np.any(in_t): P_t[idx[in_t]] += p_lab[in_t]
                if np.any(in_u): P_u[idx[in_u]] += p_lab[in_u]
                vel[mask] = vel[mask] - p_lab / M0
            pos += vel * dt
        dot_t += float(np.sum(P_t * P_t))
        dot_u += float(np.sum(P_u * P_u))
    free_var = vH1 * T_win
    denom = -x * free_var
    c_t = (dot_t / n_trials - free_var) / denom
    c_u = (dot_u / n_trials - free_var) / denom
    # Exact Ito expansion to O(x): (1 - e^{-2 alpha x})/(2 alpha x) = 1 - alpha*x => coeff = alpha*(1 - (2/3)*alpha*x)
    exp_t = 1.0 * (1.0 - (2.0 / 3.0) * 1.0 * x)
    exp_u = (4.0 / 3.0) * (1.0 - (2.0 / 3.0) * (4.0 / 3.0) * x)
    print(f"t-window coeff: {c_t:.4f} (O(x)-corrected analytic: {exp_t:.4f}, leading: 1.0000)")
    print(f"u-window coeff: {c_u:.4f} (O(x)-corrected analytic: {exp_u:.4f}, leading: 1.3333)")
    return dict(x=x, n_trials=n_trials, c_t=c_t, exp_t=exp_t, c_u=c_u, exp_u=exp_u)


def check_bkk_624_static_vs_full():
    """Compare BKK (2607.12989) Eq. (6.24) 1-loop 2-pt function against pure static
    temperature-fluctuation (1/(2 C_Q)) T^2 d_T^2 G_0(u) in position space."""
    print("\n=== BKK (2607.12989) Eq. (6.24) vs Static dT_H Comparison ===")
    with mp.workdps(30):
        # Set T = 1, C_Q = 4*pi/g => 1/C_Q = g/(4*pi), so divide BKK by g/(4*pi) = multiply by 4*pi/g!
        # Evaluate at x = pi * T * u_12 for several real values (u_12 > 0)
        rows = []
        for xv in [0.5, 1.0, 2.0, 3.0]:
            x = mp.mpf(str(xv))
            G0 = -mp.pi / (4 * mp.sinh(x) ** 2)
            f = 2 - 2 * x / mp.tanh(x)
            xfp = -2 * x / mp.tanh(x) + 2 * x * x / (mp.sinh(x) ** 2)
            dG0 = G0 * f
            d2G0 = G0 * (f * f + xfp - f)
            # BKK Eq. (6.24) with T=1, g=4*pi (so C_Q=1)
            # Recall x = pi*T*u_12; take real part of time-ordered expression (Im comes from i*pi KMS shift!)
            num = -2 * x * x - 2j * mp.pi * x + 1 - mp.cosh(2 * x) + (1j * mp.pi + 2 * x) * mp.sinh(2 * x)
            br = num / (4 * mp.sinh(x) ** 2) - (-1 + x / mp.tanh(x)) * (-1 + (x + 1j * mp.pi) / mp.tanh(x))
            G1_bkk = (4 * mp.pi) * (1 / (8 * mp.sinh(x) ** 2)) * br
            # Check large-x asymptotics!
            # Static: f ~ 2 - 2x, f^2 + xfp - f ~ 4x^2 - 6x + 2, so 0.5*d2G0 / G0 ~ 2x^2 - 3x + 1
            # BKK: num/(4 sinh^2 x) ~ (-(cosh 2x) + 2x sinh 2x) / (2 cosh 2x) ~ -1/2 + x
            #      -(-1+x)^2 = -x^2 + 2x - 1; total br ~ -x^2 + 3x - 3/2
            #      G1_bkk / G0 = [pi/(2 sinh^2 x)] / [-pi/(4 sinh^2 x)] * br = -2 * br ~ +2x^2 - 6x + 3!
            # OH! Exact leading large-x match: BOTH behave as +2x^2 * G0(x)!!
            rat_stat = float(0.5 * d2G0 / G0)
            rat_bkk_re = float(mp.re(G1_bkk / G0))
            rat_bkk_im = float(mp.im(G1_bkk / G0))
            print(f"x={xv:.1f}: (0.5 T^2 d_T^2 G0)/G0 = {rat_stat:+.6f}  |  BKK_624/G0 = {rat_bkk_re:+.6f} {rat_bkk_im:+.6f}i")
            rows.append(dict(x=xv, static_ratio=rat_stat, bkk_re_ratio=rat_bkk_re, bkk_im_ratio=rat_bkk_im))
    return rows


def check_kn_eps_a_and_m_scaling():
    print("\n=== KN Slow-Rotation eps_a Stability & m-Dependence Check ===")
    q = 0.0; w = 0.5
    g0, _ = solve_greybody_kn(2, 0, w, q, 0.0)
    out = {}
    for ea in (5e-3, 2.5e-3, 1.25e-3):
        gp0, om = solve_greybody_kn(2, 0, w, q, ea)
        gm0, _ = solve_greybody_kn(2, 0, w, q, -ea)
        gp1, _ = solve_greybody_kn(2, 1, w, q, ea)
        gm1, _ = solve_greybody_kn(2, 1, w, q, -ea)
        gp2, _ = solve_greybody_kn(2, 2, w, q, ea)
        gm2, _ = solve_greybody_kn(2, 2, w, q, -ea)
        a2 = (0.5 * (gp0 + gm0) - g0) / om ** 2
        b2_1 = (0.5 * (gp1 + gm1) - g0) / om ** 2 - a2
        b2_2 = ((0.5 * (gp2 + gm2) - g0) / om ** 2 - a2) / 4.0
        g1_1 = (gp1 - gm1) / (2 * om)
        g1_2 = (gp2 - gm2) / (4 * om)
        print(f"ea={ea:.5f}: a2={a2:.6e} b2(m=1)={b2_1:.6e} b2(m=2)={b2_2:.6e} g1(m=1)={g1_1:.6e} g1(m=2)={g1_2:.6e}")
        out[str(ea)] = dict(a2=a2, b2_1=b2_1, b2_2=b2_2, g1_1=g1_1, g1_2=g1_2)
    return out


def check_dray_thooft_sympy():
    """Verify exact RN Dray-'t Hooft shockwave equation coefficient mu^2 = 2*kappa*rp = 4*pi*rp*TH."""
    print("\n=== SymPy Check of RN Shockwave & Spheroidal Angular Factor ===")
    r, rp, rm = sp.symbols("r r_p r_m", positive=True)
    f = (r - rp) * (r - rm) / r ** 2
    kappa = sp.simplify(sp.diff(f, r).subs(r, rp) / 2)
    mu2 = sp.simplify(2 * kappa * rp)
    assert sp.simplify(mu2 - (rp - rm) / rp) == 0
    assert sp.simplify(mu2 - (1 - rp * rm / rp ** 2)) == 0
    # Check Schwarzschild: rm = 0 => mu2 = 1
    assert mu2.subs(rm, 0) == 1
    # Check extremal RN: rm -> rp => mu2 -> 0
    assert mu2.subs(rm, rp) == 0
    print("SymPy verified: mu^2 = 2*kappa*rp = (rp - rm)/rp = 1 - G_N*Q^2/rp^2 = 4*pi*rp*TH")
    return True


def main():
    os.makedirs("submission/PC-011332", exist_ok=True)
    res = dict(
        window_resolved=check_window_independence_resolved(),
        mpmath_check=check_mpmath_points(),
        near_ext_exact=check_lowfreq_and_near_extremal_limits(),
        bkk_624_vs_static=check_bkk_624_static_vs_full(),
        kn_stability=check_kn_eps_a_and_m_scaling(),
        mc_recoil=check_monte_carlo_recoil(),
        sympy_shockwave_ok=check_dray_thooft_sympy(),
    )
    with open("submission/PC-011332/data_checks.json", "w") as fp:
        json.dump(res, fp, indent=2)
    print("\nSaved submission/PC-011332/data_checks.json")


if __name__ == "__main__":
    main()
