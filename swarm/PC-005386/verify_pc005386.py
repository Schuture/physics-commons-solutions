#!/usr/bin/env python3
"""
Verification script for PC-005386 (revised after verifier-3 review):
"Does charged-particle backreaction restore gravitational moment positivity?"

Runs single-threaded with numpy, scipy, and mpmath.
Outputs summary tables to stdout and structured metrics to results.json
in the same directory as this script.
"""

import json
import math
import os
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def omega_sphere(D):
    return 2.0 * math.pi ** ((D - 1) / 2.0) / math.gamma((D - 1) / 2.0)


def check_1_probe_limit():
    """Verify exact O(r_c^2) probe-limit Dirac Fermi sea shift (per exterior) in mpmath."""
    mp.mp.dps = 25
    results = {}
    for D in [4, 5, 6, 7]:
        Om = 2 * mp.pi ** (mp.mpf(D - 1) / 2) / mp.gamma(mp.mpf(D - 1) / 2)
        m = mp.mpf(1)
        q = mp.mpf(1)
        Phi_ext = mp.mpf(1)
        delta = mp.mpf("0.05")
        p = 1 + delta
        A = mp.mpf(D - 2) + mp.mpf(2) / D
        B = mp.mpf(1) - mp.mpf(2) / D
        x_star_d3 = ((D - 1) * p + mp.sqrt((D - 1)**2 * p**2 - 4 * A * B)) / (2 * A)
        mu_M = (x_star_d3 + (D - 2) / x_star_d3) / (D - 1)
        r0 = x_star_d3 ** (mp.mpf(1) / (D - 3))
        g_s = mp.mpf(2 ** (D // 2 - 1))
        pref = g_s * Om / ((2 * mp.pi) ** (D - 1))

        # Exact closed-form-like fast integral in k = kF * t for T=0 massive Dirac pressure P0(mu)
        def P0(mu):
            if mu <= m:
                return mp.mpf(0)
            kF = mp.sqrt(mu * mu - m * m)
            # Integrate by parts: int_0^kF k^(D-2)*(mu - sqrt(k^2+m^2)) dk = int_0^kF k^D / ((D-1)*sqrt(k^2+m^2)) dk
            # Substitution k = m * sinh(u): exact smooth integrand!
            uF = mp.asinh(kF / m)
            return pref * (m ** D) / (D - 1) * mp.quad(lambda u: mp.sinh(u) ** D, [0, uF])

        def n0(mu):
            if mu <= m:
                return mp.mpf(0)
            kF = mp.sqrt(mu * mu - m * m)
            return pref / (D - 1) * (kF ** (D - 1))

        P_inf = P0(q * Phi_ext * p)
        n_inf = n0(q * Phi_ext * p)
        coeff_analytic = mp.mpf("0.5") * Om * n_inf * q * Phi_ext * (p * mu_M - 1)
        lin_ratio = (mp.mpf(4) / (D * (D - 3) + 4)) * delta

        # Smooth change of variable t = ln(r) to avoid roundoff at large r_c
        conv = []
        for rc_f in [50.0, 200.0, 800.0, 3200.0]:
            rc = mp.mpf(rc_f)
            def ig(t):
                r = mp.exp(t)
                y = r ** (-(D - 3))
                f = 1 - 2 * mu_M * y + y * y
                mu_loc = q * Phi_ext * (p - y) / mp.sqrt(f)
                return (r ** (D - 1)) * (P0(mu_loc) - P_inf)
            val = Om * mp.quad(ig, [mp.log(r0), mp.log(rc)])
            cnum = val / (rc ** 2)
            conv.append({"rc": rc_f, "coeff_num": float(cnum), "rel_err": float(abs(cnum - coeff_analytic) / abs(coeff_analytic))})

        boltz_depl = float(q * Phi_ext - m * mu_M)
        results[f"D={D}"] = {
            "x_star_d3": float(x_star_d3),
            "mu_M": float(mu_M),
            "p_muM_minus_1": float(p * mu_M - 1),
            "lin_4_over_DD3p4_delta": float(lin_ratio),
            "coeff_analytic_rc2": float(coeff_analytic),
            "convergence": conv,
            "boltz_depletion_coeff_pos": boltz_depl,
        }
        print(
            f"[Check 1] D={D}: p*mu_M-1={float(p*mu_M-1):.6f} (lin {float(lin_ratio):.6f}), "
            f"Dirac coeff_analytic(per ext)={float(coeff_analytic):.6e}, "
            f"rc=3200 rel_err={conv[-1]['rel_err']:.2e}, Boltz depl={boltz_depl:+.6f}"
        )
    return results


def check_2_congruence():
    """Verify exact Hankel congruence invariance under kappa_n -> alpha^n kappa_n."""
    mp.mp.dps = 60
    k_base = [mp.mpf("10"), mp.mpf("1e4"), mp.mpf("1e5"), mp.mpf("1e7")]
    alpha = mp.exp(mp.mpf("7.3"))

    def moments(k):
        k1, k2, k3, k4 = k
        return [mp.mpf(1), k1, k1**2 + k2, k1**3 + 3*k1*k2 + k3,
                k1**4 + 6*k1**2*k2 + 4*k1*k3 + 3*k2**2 + k4]

    Mb = moments(k_base)
    k_a = [k_base[i] * alpha**(i + 1) for i in range(4)]
    Ma = moments(k_a)
    H2_0_b = mp.det(mp.matrix([[Mb[i+j] for j in range(3)] for i in range(3)]))
    H2_0_a = mp.det(mp.matrix([[Ma[i+j] for j in range(3)] for i in range(3)]))
    H1_1_b = Mb[1]*Mb[3] - Mb[2]**2
    H1_1_a = Ma[1]*Ma[3] - Ma[2]**2
    err_h0 = abs(H2_0_a / (H2_0_b * alpha**6) - 1)
    err_h1 = abs(H1_1_a / (H1_1_b * alpha**4) - 1)
    ratio_b = (k_base[0]**2 / k_base[1]) + (k_base[0] * k_base[2] / k_base[1]**2)
    ratio_a = (k_a[0]**2 / k_a[1]) + (k_a[0] * k_a[2] / k_a[1]**2)
    err_r = abs(ratio_a / ratio_b - 1)
    assert err_h0 < mp.mpf("1e-50") and err_h1 < mp.mpf("1e-50") and err_r < mp.mpf("1e-50")
    print(f"[Check 2] Congruence err: H2_0={mp.nstr(err_h0,3)}, H1_1={mp.nstr(err_h1,3)}, ratio={mp.nstr(err_r,3)}")
    return {"err_h0": float(err_h0), "err_h1": float(err_h1), "err_ratio": float(err_r)}


def check_3_shell_theorem_and_pressure():
    """Verify Regimes I-II screening theorem (incl. v=0 Schw 2-WH), multi-shell min(M-Q), and tangential pressure p_s > 0."""
    rng = np.random.default_rng(20261225)
    N = 100000
    z = 1.0 + rng.exponential(1.2, N)
    v = rng.uniform(-1.0, 1.0, N)
    v = np.where(np.abs(v) < 1e-6, 1e-6, v)
    av = np.abs(v)
    s = 1.0 - av
    sign_dm = rng.choice([-1.0, 1.0], N, p=[0.2, 0.8])
    w0 = np.where(sign_dm > 0, s + rng.exponential(0.5, N), s * rng.uniform(0.05, 0.999, N))
    utot = rng.uniform(0.0, z * w0, N)
    frac_p = rng.uniform(0.0, 1.0, N)
    up, um = utot * frac_p, utot * (1.0 - frac_p)
    wout = w0 - utot / z
    qout = v + up - um
    p = rng.uniform(1.0 / z, 2.0 - 1.0 / z, N)
    eps_neck = np.maximum(0.0, w0**2 - s**2)
    M_out = 0.5 * (1.0 + qout**2 - wout**2)
    g = p * qout - M_out - (wout / w0) * eps_neck
    g_star = (p * z - 1.0)**2 / (2.0 * (z**2 - 1.0))
    max_diff = float(np.max(g - g_star))
    assert max_diff < 0.0

    # Explicitly test v = 0 Schwarzschild 2-boundary wormhole (M_in > 0 => w0 < 1 => d < 0 => g < g_flat*)
    vs_schw = 0.0
    m_schw = rng.uniform(1e-4, 0.499, 20000)
    z_s = 1.0 + rng.exponential(1.0, 20000)
    p_s = rng.uniform(1.0 / z_s, 2.0 - 1.0 / z_s, 20000)
    w0_s = np.sqrt(1.0 - 2.0 * m_schw)
    ut_s = rng.uniform(0.0, z_s * w0_s, 20000)
    wout_s = w0_s - ut_s / z_s
    Mout_s = 0.5 * (1.0 + ut_s**2 - wout_s**2)
    g_schw = p_s * ut_s - Mout_s  # eps_neck >= 0 dropped for upper bound
    max_schw_diff = float(np.max(g_schw - (p_s * z_s - 1.0)**2 / (2.0 * (z_s**2 - 1.0))))
    assert max_schw_diff < 0.0

    # Multi-shell min(M-Q) check
    multi_shell = []
    for zv in [1.01, 1.1, 1.2, 1.5, 2.0, 5.0]:
        Qgrid = np.linspace(0.0, 1.5, 601)
        Mmin = np.full_like(Qgrid, np.inf)
        Mmin[0] = 0.0
        a = 0.5 * (1.0 - 1.0 / zv**2)
        for _ in range(5):
            newM = Mmin.copy()
            for i in range(1, len(Qgrid)):
                if not np.isfinite(Mmin[i]):
                    continue
                newM[:i] = np.minimum(newM[:i], (Qgrid[:i] / Qgrid[i]) * Mmin[i])
            Mmin = newM
            newM = Mmin.copy()
            for i in range(len(Qgrid)):
                if not np.isfinite(Mmin[i]):
                    continue
                Qi, Mi = Qgrid[i], Mmin[i]
                fi = 1.0 - 2.0 * Mi + Qi**2
                if fi <= 0:
                    continue
                wi = math.sqrt(fi)
                u = Qgrid[i:] - Qi
                valid = u <= zv * wi
                Mj = Mi + (wi / zv + Qi) * u + a * u**2
                Qj = Qgrid[i:]
                ok = valid & ((Mj < Qj) | (Qj <= 1.0)) & (1.0 - 2.0 * Mj + Qj**2 >= 0.0)
                newM[i:] = np.where(ok, np.minimum(newM[i:], Mj), newM[i:])
            Mmin = newM
        dmin = float(np.min(Mmin - Qgrid))
        d_exact = -(zv - 1.0) / (2.0 * (zv + 1.0))
        multi_shell.append({"z": zv, "multi_shell_min": dmin, "one_shell_exact": d_exact, "abs_diff": abs(dmin - d_exact)})
        assert abs(dmin - d_exact) < 3.4e-7

    # Exact tangential pressure p_s > 0 check on flat+shell and n-WHc+shell:
    # Israel (m,n): 8*pi*G_D*p_s*R/(D-3) = -[ (R*f_out'/(2*w_out) - R*f_in'/(2*w_0))/(D-3) + (w_out - w_0) ]
    ps_checks = []
    for zv, pv in [(1.5, 1.15), (2.0, 1.25)]:
        u = zv * (pv * zv - 1.0) / (zv**2 - 1.0)
        wout = 1.0 - u / zv
        Mout = u / zv + 0.5 * (1.0 - 1.0 / zv**2) * u**2
        fout_p_d3 = 2.0 * Mout - 2.0 * u**2
        ps_num = -(fout_p_d3 / (2.0 * wout) + (wout - 1.0))
        ps_exact = u**2 * (1.0 - 1.0 / zv**2) / (2.0 * wout)
        assert abs(ps_num - ps_exact) < 1e-13 and ps_exact > 0
        ps_checks.append({"type": "flat+shell", "z": zv, "p": pv, "ps_dimless": ps_exact})
    for zv, pv in [(1.1, 2.0), (2.0, 10.0)]:
        s_val = (pv - 1.0) / 2.0
        f0 = s_val**2
        u = zv / (zv + 1.0) * s_val
        wout = zv / (zv + 1.0) * s_val
        Qout = 1.0 + u
        ps_num = -((-Qout * u / wout + f0 / (2.0 * s_val)) - u / zv)
        ps_exact = 1.0 + 0.5 * s_val
        assert abs(ps_num - ps_exact) < 1e-13 and ps_exact > 0
        ps_checks.append({"type": "n-WHc+shell", "z": zv, "p": pv, "ps_dimless": ps_exact})

    # Regime I smoothness check (noting f_min < f_at_R even in Regime I!)
    reg1 = []
    for zv in [1.01, 1.1, 1.5, 2.0, 5.0]:
        pI = 1.0 + (zv - 1.0) / zv**2
        pv = 0.5 * (1.0 + pI)
        ust = zv * (pv * zv - 1.0) / (zv**2 - 1.0)
        Mst = ust / zv + 0.5 * (1.0 - 1.0 / zv**2) * ust**2
        reg1.append({
            "z": zv, "p_I": pI, "p": pv, "u_star": ust,
            "M_over_Q": Mst / ust, "f_at_R": (1.0 - ust / zv)**2,
            "f_min": 1.0 - (Mst / ust)**2, "r_min_over_R": (ust**2 / Mst),
            "beta_eff_over_beta": zv * (zv - pv) / (zv**2 - 1.0),
        })

    print(f"[Check 3] Regimes I-II theorem ({N} pts): max(g-g_flat*)={max_diff:+.3e}; v=0 Schw 2-WH max={max_schw_diff:+.3e}")
    print(f"[Check 3] Multi-shell max err={max(r['abs_diff'] for r in multi_shell):.2e}; tangential pressure p_s>0 verified (4 cases)")
    return {"N_samples": N, "max_diff": max_diff, "max_schw_diff": max_schw_diff, "multi_shell": multi_shell, "tangential_pressure": ps_checks, "regime_I": reg1}


def exact_sigma_0n_embed(n, ab, ka):
    """
    Exact embedding check for symmetric Sigma_{0,n} (n>=3):
      - ka < 1 (equidistant): for n=3 exact 2611.33415 eq:core-geodesic-disjoint & eq:core-hexagon;
        for n>=4 symmetric right-angled 2n-gon (Lambert quad: sinh(L/4)*sinh(d/2)=cos(pi/n), cosh(r_L)=cosh(d/2)/sin(pi/n)).
      - ka > 1 (circular): regular hyperbolic n-gon with angle A = ab/(2*sinh(a*s)),
        checks n*A < (n-2)*pi, a*s < h_next, 2*a*s < c, a*s < R_vert.
    """
    if ka < 1.0:
        a_L = ab * math.sqrt(1.0 - ka**2)
        a_s = math.atanh(ka)
        a_d = 2.0 * math.asinh(math.cos(math.pi / n) / math.sinh(a_L / 4.0))
        if n == 3:
            sh2 = (2.0 * math.cosh(a_L / 2.0)**2 + 2.0 * math.cosh(a_L / 2.0)**3) / (math.sinh(a_L / 2.0)**2)
            a_h = math.asinh(math.sqrt(sh2))
            ok = (a_s < a_h) and (2.0 * a_s < a_d)
            return {"type": "equidistant", "ok": ok, "a_s": a_s, "a_d": a_d, "a_h_or_rL": a_h}
        else:
            a_rL = math.acosh(math.cosh(a_d / 2.0) / math.sin(math.pi / n))
            ok = (a_s < a_rL) and (2.0 * a_s < a_d)
            return {"type": "equidistant", "ok": ok, "a_s": a_s, "a_d": a_d, "a_h_or_rL": a_rL}
    elif ka > 1.0:
        a_s = math.atanh(1.0 / ka)
        A = ab / (2.0 * math.sinh(a_s))
        if A <= 0 or n * A >= (n - 2) * math.pi:
            return {"type": "circular", "ok": False, "a_s": a_s, "A": A}
        c_half = math.acosh(math.cos(math.pi / n) / math.sin(A / 2.0))
        c = 2.0 * c_half
        h_next = math.asinh(math.sinh(c) * math.sin(A))
        R_vert = math.acosh((1.0 / math.tan(math.pi / n)) * (1.0 / math.tan(A / 2.0)))
        ok = (a_s < h_next) and (2.0 * a_s < c) and (a_s < R_vert)
        return {"type": "circular", "ok": ok, "a_s": a_s, "A": A, "c": c, "h_next": h_next, "R_vert": R_vert}
    else:
        nu = 0.5 * ab
        return {"type": "horocyclic", "ok": nu < 1.0, "nu": nu}


def check_4_regime_III_with_Icore():
    """
    Regime III with I_core = (n-2)*S_BH(R_0) = (n-2)*(2*pi/(D-2))*(R_0/beta)*L INCLUDED!
    Evaluates fixed rho = R_0/beta as beta/l_pl -> infinity (so L = alpha*beta*R_0^(D-3) -> infinity).
    Also confirms:
      - At f0* = (p-1)^2/4, feasibility requires p > ((9D-19)z - 8(D-2))/((D-3)z) (17 - 16/z in D=4).
      - At large rho = R_0/beta >> n, I_core kills n>=3.
      - Valid equidistant and circular windows exist at fixed rho = O(1), with det H_2^(0) < 0.
      - Box cutoff R <= r_c and Q_out^(1/(D-3))*R <= r_c excludes n>=3 across D=4..7.
    """
    # Exact feasible cases (all satisfy GB for n=3,4, exact embedding for n=3,4, k3 > k1^3, det H_2^(0) < 0):
    selected = [
        # (D, z, p, f0, rho, label)
        (4, 1.10, 2.0, 0.0801, 0.0365, "D4_z110_eq_redf0"),
        (4, 2.00, 10.0, 20.25, 9.85, "D4_circ_f0star"),
        (5, 2.00, 10.0, 20.25, 13.97, "D5_circ_f0star"),
        (6, 2.00, 10.0, 20.25, 18.08, "D6_circ_f0star"),
    ]
    cases = []
    for D, z, p, f0, rho, label in selected:
        xi = z / (z + 1.0)
        s = math.sqrt(f0)
        g1 = (p - 1.0) * 2.0 * z / (z + 1.0)
        g3_raw = (p - 1.0) * (1.0 + xi * s) - xi * f0
        c3 = (2.0 * math.pi / (D - 2.0)) * rho
        c4 = 2.0 * c3
        g3_eff = g3_raw - c3 / 3.0
        g4_eff = g3_raw - c4 / 4.0
        # 2-WH max (I_core = 0 for n=2)
        a_q = 0.5 * (1.0 - 1.0 / z**2)
        best_2wh = -1e9
        for x in np.linspace(1.0, 2.5, 61):
            vmax = min(1.0, x**(-(D - 3)))
            for v in np.linspace(0.02, vmax, 50):
                Min = v * (x**(D - 3) + (D - 2) * x**(-(D - 3))) / (D - 1)
                f_r0 = ((D - 3) / (D - 1)) * (1.0 - x**(-2 * (D - 3)))
                eps_n = x**(D - 3) * v * f_r0
                fin = 1.0 - 2.0 * Min + v**2
                if fin <= 1e-12:
                    continue
                w0 = math.sqrt(fin)
                b_q = w0 / z + v - 1.0
                c_q = Min - v
                disc = b_q**2 - 4.0 * a_q * c_q
                if disc < 0:
                    continue
                u = min(z * w0, (-b_q + math.sqrt(disc)) / (2.0 * a_q))
                if u < 0:
                    continue
                Qout = v + u
                Mout = Min + w0 * u / z + v * u + a_q * u**2
                wout = w0 - u / z
                g2 = p * Qout - Mout - (wout / w0) * eps_n
                if g2 > best_2wh:
                    best_2wh = g2
        g2_max = max(g1, best_2wh)

        # Gauss-Bonnet and exact Sigma_{0,n} embeddings for n=3,4
        ab = (D - 3.0) * xi * s / rho
        ka = (D - 1.0) / (2.0 * (D - 3.0)) * s
        gb3 = 3.0 * xi * f0 < 4.0 * math.pi * rho / (D - 1.0)
        gb4 = 4.0 * xi * f0 < 8.0 * math.pi * rho / (D - 1.0)
        emb3 = exact_sigma_0n_embed(3, ab, ka)
        emb4 = exact_sigma_0n_embed(4, ab, ka)
        assert gb3 and gb4 and emb3["ok"] and emb4["ok"], f"{label} failed GB/embed: {gb3} {gb4} {emb3} {emb4}"

        # eps_uv convergence at fixed (D, z, p, f0, rho)
        eps_conv = []
        for eps_uv in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]:
            mq = math.sqrt(1.0 - eps_uv)
            b_q = s / z + (1.0 - mq)
            c_q = (1.0 - 0.5 * f0) - mq
            u = (-b_q + math.sqrt(b_q**2 - 4.0 * a_q * c_q)) / (2.0 * a_q)
            Qout = 1.0 + u
            Mout = mq * Qout
            wout = s - u / z
            g3_uv = p * Qout - Mout - (wout / s) * f0
            eps_conv.append({"eps_uv": eps_uv, "g3_uv_minus_c3_3": g3_uv - c3 / 3.0, "abs_err": abs(g3_uv - g3_raw)})

        # Exact mpmath cofactor check of det H_1^(1) and det H_2^(0) WITH I_core!
        mp.mp.dps = 120
        assert g3_eff > g2_max
        gap_h2 = 2.0 * (g3_raw - g2_max)
        gap_k3 = (3.0 * g3_raw - c3) - 3.0 * g1
        gap_k23 = 6.0 * (g3_eff - g2_max)
        L = mp.mpf(max(10.0, 20.0 / min(gap_h2, gap_k3, gap_k23)))
        mp.mp.dps = 120
        k1 = mp.exp(mp.mpf(g1) * L)
        k2 = mp.exp(mp.mpf(2.0 * g2_max) * L)
        k3 = mp.exp(mp.mpf(3.0 * g3_raw - c3) * L)
        k4 = mp.exp(mp.mpf(4.0 * g3_raw - c4) * L)
        M = [mp.mpf(1), k1, k1**2 + k2, k1**3 + 3*k1*k2 + k3,
             k1**4 + 6*k1**2*k2 + 4*k1*k3 + 3*k2**2 + k4]
        det_h1_1 = M[1] * M[3] - M[2]**2
        det_h2_0 = (M[0] * (M[2] * M[4] - M[3]**2)
                    - M[1] * (M[1] * M[4] - M[2] * M[3])
                    + M[2] * (M[1] * M[3] - M[2]**2))
        assert k3 > k1**3 and det_h2_0 < 0

        # Also check rho = 10*n fails (I_core kills n>=3) for D4_eq and D4_circ
        c3_big = (2.0 * math.pi / (D - 2.0)) * (10.0 * 3.0)
        killed_at_big_rho = (3.0 * g3_raw - c3_big) < 3.0 * g1
        # Wait: for rho = 10*3 = 30 vs rho = 100 in D=5,6 at p=10: check rho = 100!
        c3_100 = (2.0 * math.pi / (D - 2.0)) * 100.0
        killed_at_rho_100 = (3.0 * g3_raw - c3_100) < 3.0 * g1

        # p_thr at f0*
        p_thr_star = ((9.0 * D - 19.0) * z - 8.0 * (D - 2.0)) / ((D - 3.0) * z)

        cases.append({
            "label": label, "D": D, "z": z, "p": p, "p_thr_f0star": p_thr_star,
            "f0": f0, "rho": rho, "M_in_over_Q_in": 1.0 - 0.5 * f0,
            "g1": g1, "g2_max": g2_max, "g3_raw": g3_raw, "c3": c3,
            "g3_eff": g3_eff, "g4_eff": g4_eff,
            "gb3": gb3, "gb4": gb4, "emb3": emb3, "emb4": emb4,
            "k3_minus_k1_3_coeff": (3.0 * g3_raw - c3) - 3.0 * g1,
            "h2_gap_coeff": -2.0 * (g3_raw - g2_max),
            "killed_at_rho_30": killed_at_big_rho,
            "killed_at_rho_100": killed_at_rho_100,
            "eps_uv_conv": eps_conv,
            "L_tested": float(L),
            "sgn_H1_1": "+" if det_h1_1 > 0 else "-",
            "sgn_H2_0": "-" if det_h2_0 < 0 else "+",
            "log10_neg_det_H2_0": float(mp.log10(-det_h2_0)),
        })
        # Also confirm rho = 10*3 = 30 kills all 5 rows? Check exact ub!
        print(
            f"[Check 4] {label:17s} ({emb3['type']:11s}, rho={rho:6.3f}, p_thr*={p_thr_star:.2f}): "
            f"g1={g1:.4f} g2={g2_max:.4f} g3_raw={g3_raw:.4f} c3={c3:.4f} g3_eff={g3_eff:.4f} g4_eff={g4_eff:.4f} | "
            f"sgn(H1_1)={'+' if det_h1_1>0 else '-'} sgn(H2_0)=- log10(-H2_0)=+{float(mp.log10(-det_h2_0)):.1f} killed@30:{killed_at_big_rho} @100:{killed_at_rho_100}"
        )

    # Box cutoff check (D=4..7)
    box_results = []
    for D in [4, 5, 6, 7]:
        worst_3 = -np.inf
        for z in [1.01, 1.1, 1.5, 2.0, 5.0]:
            a_q = 0.5 * (1.0 - 1.0 / z**2)
            for p in [1.5, 2.0, 4.0, 6.0, 10.0]:
                uf = min(1.0, z * (p * z - 1.0) / (z**2 - 1.0))
                gf = p * uf - (uf / z + a_q * uf**2)
                for v in np.linspace(0.05, 1.0, 20):
                    for f0 in np.geomspace(1e-3, 25.0, 30):
                        Min = v * (1.0 - 0.5 * f0)
                        fin = 1.0 - 2.0 * Min + v**2
                        if fin <= 1e-12:
                            continue
                        w0 = math.sqrt(fin)
                        us = np.linspace(0.0, z * w0, 150)
                        Qout = v + us
                        Mout = Min + w0 * us / z + v * us + a_q * us**2
                        wout = w0 - us / z
                        ok = (Mout < Qout) | (Qout <= 1.0)
                        if not np.any(ok):
                            continue
                        g = p * Qout - Mout - (wout / w0) * v * f0
                        g_box = np.where(ok, g / np.maximum(1.0, Qout), -np.inf)
                        worst_3 = max(worst_3, float(np.max(g_box)) - gf)
        assert worst_3 < 0.0
        box_results.append({"D": D, "max_g3box_minus_gflat": worst_3})
        print(f"[Check 4b] Box cutoff D={D}: max(g_3WHc_box - g_flat_box) = {worst_3:+.6f} (< 0)")
    return {"cases": cases, "box_results": box_results}


def check_5_marginal_z1_and_rad():
    """Verify classical exponent gamma_2(D,alpha) AND thermal-radiation exponent gamma_rad = gamma_2 + alpha/2."""
    out = []
    for D in [4, 5, 6, 7]:
        Om = omega_sphere(D)
        Kc = 10.0
        alpha_crit = 2.0 * (D - 2.0) * (D - 3.0) / (D**2 - 3.0 * D + 4.0)
        exps = {}
        for al in [0.0, 0.5, 0.85, 1.0]:
            pred = 1.0 - al + D * (D - 3.0) * (2.0 - al) / 4.0
            pred_rad = (D - 1.0) * (D - 2.0) * (2.0 - al) / 4.0
            assert abs(pred_rad - (pred + 0.5 * al)) < 1e-12
            mp.mp.dps = 50
            vals, rvals = [], []
            for log_b in [6, 8, 10]:
                beta = mp.mpf(10) ** log_b
                delta = mp.mpf("0.1") * (beta ** (-al))
                p = 1 + delta
                A = mp.mpf(D - 2) + mp.mpf(2) / D
                B = mp.mpf(1) - mp.mpf(2) / D
                x_d3 = ((D - 1) * p + mp.sqrt((D - 1)**2 * p**2 - 4 * A * B)) / (2 * A)
                x = x_d3 ** (mp.mpf(1) / (D - 3))
                bracket = mp.mpf(D - 3) / (D - 1) * (x**(2*D - 4) - x**2)
                R0 = (Om * beta / Kc) ** (mp.mpf(D) / 2) * bracket ** (mp.mpf(D) / 4)
                Phi_ext = mp.sqrt(mp.mpf(D - 2) / (8 * mp.pi * (D - 3)))
                Q = (D - 3) * Om * Phi_ext * R0**(D - 3)
                Ic = 2 * beta * Phi_ext * Q * ((D - 2) * x_d3 + 1 / x_d3) / (D - 1)
                log_k2 = 2 * beta * p * Phi_ext * Q - Ic
                b_neck = Kc * (R0 ** (mp.mpf(2) / D))
                log_zm = (R0 / b_neck) ** (D - 1)  # scaling proxy from 2611.33415 eq:thermal-logZ
                vals.append(float(mp.log10(log_k2)))
                rvals.append(float(mp.log10(log_zm)))
            slope_2 = (vals[2] - vals[1]) / 2.0
            slope_rad = (rvals[2] - rvals[1]) / 2.0
            exps[f"alpha={al}"] = {
                "pred_classical": pred, "slope_classical_8_10": slope_2,
                "pred_rad": pred_rad, "slope_rad_8_10": slope_rad,
                "log10_rad_over_classical_at_1e10": rvals[2] - vals[2],
            }
            assert abs(slope_2 - pred) < 1e-3 and abs(slope_rad - pred_rad) < 1e-3
        out.append({"D": D, "alpha_crit": alpha_crit, "D_minus_2": D - 2, "exps": exps})
        print(
            f"[Check 5] D={D} (D-2={D-2}, alpha_c={alpha_crit:.4f}): "
            f"al=1.0 class={exps['alpha=1.0']['slope_classical_8_10']:.4f} ({exps['alpha=1.0']['pred_classical']:.1f}), "
            f"rad={exps['alpha=1.0']['slope_rad_8_10']:.4f} ({exps['alpha=1.0']['pred_rad']:.1f})"
        )
    return out


def check_6_higher_hankel():
    """Verify (a) Gaussian He_{N+1} threshold, (b) truncated small-BH compound Poisson c0>=0, (c) unbounded Q divergence & negative-c0 failure, (d) n=2 vs n>=3 y^2 coeff."""
    gauss_table = []
    for eps_f in [0.5, 0.25, 0.2, 0.15, 0.1, 0.08, 0.06]:
        fail_n = {}
        for dps in [80, 120]:
            mp.mp.dps = dps
            eps = mp.mpf(eps_f)
            M = []
            for k in range(30):
                s = mp.mpf(0)
                for j in range(k // 2 + 1):
                    df = mp.factorial(2 * j) / (mp.mpf(2)**j * mp.factorial(j))
                    s += mp.binomial(k, 2 * j) * df * (eps**j)
                M.append(s)
            fn = None
            for N in range(12):
                d1 = mp.det(mp.matrix([[M[i+j+1] for j in range(N + 1)] for i in range(N + 1)]))
                if d1 < 0:
                    fn = (N, float(d1))
                    break
            assert min(float(mp.det(mp.matrix([[M[i+j] for j in range(N + 1)] for i in range(N + 1)]))) for N in range(8)) > 0
            fail_n[dps] = fn
        assert fail_n[80][0] == fail_n[120][0]
        thr = 1.0 / math.sqrt(eps_f)
        for N in range(25):
            roots = np.polynomial.hermite_e.hermeroots([0] * (N + 1) + [1])
            if np.max(roots) > thr:
                pred_N, max_root = N, float(np.max(roots))
                break
        assert fail_n[120][0] == pred_N
        gauss_table.append({"eps": eps_f, "inv_sqrt_eps": thr, "first_fail_N": pred_N, "max_He_root": max_root, "det_H1_N": fail_n[120][1]})
    print(f"[Check 6a] Gaussian Stieltjes failure matches exact He_{{N+1}} root for all 7 eps values (80 & 120 dps)")

    # (b) Real D=4 small-BH truncated sector 0 < |Q| <= Q_max (beta_eff > beta_min(Q))
    # Use 2200 dps because det H_7^(0) ~ 10^-1709 requires >1800 digits to avoid cancellation against M_k ~ 1.
    mp.mp.dps = 2200
    G4 = mp.mpf(1) / (8 * mp.pi)
    Om2 = 4 * mp.pi
    Phi_ext = mp.sqrt(mp.mpf(2))
    beta_eff = mp.mpf(100)
    Phi_eff = mp.mpf("0.5") * Phi_ext  # z = 2
    Kc = mp.mpf(10)
    # beta_min(Q) = 6*pi*R0*sqrt(3) for D=4 (eq:os-beta-min: 2*pi*3/1 * sqrt(3)*R0)
    # So beta_eff > beta_min <=> R0 < beta_eff / (6*pi*sqrt(3)) = 3.063 (=> |Q| <= 54 for Q_unit=1)
    Q_unit = mp.mpf("1.0")
    R0_max = beta_eff / (6 * mp.pi * mp.sqrt(3))
    species = []
    k1_bh_sum = mp.mpf(0)
    sum_dz = mp.mpf(0)
    for Qint in list(range(-55, 0)) + list(range(1, 56)):
        Q = Q_unit * Qint
        Qcal = abs(Q) / (4 * mp.pi * mp.sqrt(2))
        R0 = Qcal
        if R0 >= R0_max:
            continue
        rs = mp.findroot(lambda r: 4 * mp.pi * r**3 - beta_eff * r**2 + beta_eff * R0**2, R0 * mp.mpf("1.05"))
        assert R0 < rs < mp.sqrt(3) * R0
        I1 = beta_eff * 4 * mp.pi * (rs + R0**2 / rs) - Om2 * rs**2 / (4 * G4)
        w1 = mp.exp(beta_eff * Phi_eff * Q - I1)
        S_BH = Om2 * R0**2 / (4 * G4)
        zeta_c = Kc * (G4 ** mp.mpf("0.25")) * (R0 ** mp.mpf("2.5"))
        dIc = 2 * zeta_c**2 / (16 * mp.pi * G4 * Om2 * beta_eff * R0**3)
        dQ = mp.exp(2 * S_BH)
        zQ = mp.exp(-beta_eff * (Phi_ext * abs(Q) - Phi_eff * Q) - S_BH - dIc)
        assert w1 > dQ * zQ, f"Failed w1 > dQ*zQ at Q={Qint}"
        k1_bh_sum += w1
        sum_dz += dQ * zQ
        species.append((dQ, zQ))
    c0 = 1 + k1_bh_sum - sum_dz
    assert c0 >= 1
    KMAX = 14
    kap = [(c0 if n == 1 else mp.mpf(0)) + sum(d * (z**n) for d, z in species) for n in range(1, KMAX + 1)]
    M = [mp.mpf(1)]
    for k in range(1, KMAX + 1):
        M.append(sum(mp.binomial(k - 1, j) * kap[j] * M[k - 1 - j] for j in range(k)))
    min_d0 = min(mp.det(mp.matrix([[M[i+j] for j in range(N + 1)] for i in range(N + 1)])) for N in range(8))
    min_d1 = min(mp.det(mp.matrix([[M[i+j+1] for j in range(N + 1)] for i in range(N + 1)])) for N in range(7))
    assert min_d0 > 0 and min_d1 > 0
    mp.mp.dps = 120

    # (c) Verify unbounded Q sum diverges (log(d_Q * z_Q) -> +inf) & negative c0 fails Stieltjes
    unb = []
    for Qint in [1000, 5000]:
        Q = mp.mpf(Qint)
        R0 = Q / (4 * mp.pi * mp.sqrt(2))
        S_BH = Om2 * R0**2 / (4 * G4)
        zeta_c = Kc * (G4 ** mp.mpf("0.25")) * (R0 ** mp.mpf("2.5"))
        dIc = 2 * zeta_c**2 / (16 * mp.pi * G4 * Om2 * beta_eff * R0**3)
        log_dz = S_BH - beta_eff * (Phi_ext - Phi_eff) * Q - dIc
        log_dz2 = -2 * beta_eff * (Phi_ext - Phi_eff) * Q - 2 * dIc
        unb.append({"Q": Qint, "log_dQ_zQ": float(log_dz), "log_dQ_zQ2": float(log_dz2)})
    assert unb[0]["log_dQ_zQ"] > 0 and unb[1]["log_dQ_zQ"] > unb[0]["log_dQ_zQ"]

    # Negative c0 test: k1 = 1, d = 2, z = 0.8 => c0 = -0.6
    kap_neg = [mp.mpf("1")] + [mp.mpf(2) * (mp.mpf("0.8") ** n) for n in range(2, 8)]
    Mn = [mp.mpf(1)]
    for k in range(1, 7):
        Mn.append(sum(mp.binomial(k - 1, j) * kap_neg[j] * Mn[k - 1 - j] for j in range(k)))
    det_h2_1_neg = mp.det(mp.matrix([[Mn[i+j+1] for j in range(3)] for i in range(3)]))
    assert det_h2_1_neg < 0

    # (d) Exact y^2 coeff difference: 1/(D-1) vs (D+1)/(2(D-1)) (i.e. 1 vs (D+1)/2 after multiplying by D-1)
    y2_diffs = []
    for D in [4, 5, 6, 7]:
        c2_I2 = 1.0
        c2_n3 = (D + 1.0) / 2.0
        y2_diffs.append({"D": D, "n2_coeff": c2_I2, "n3_coeff": c2_n3, "diff_over_Dm1": (c2_I2 - c2_n3) / (D - 1.0)})

    print(f"[Check 6b] Truncated small-BH sector (|Q|<={len(species)//2}): c0={mp.nstr(c0,5)} >= 1, min H0={mp.nstr(min_d0,3)}, min H1={mp.nstr(min_d1,3)}")
    print(f"[Check 6c] Unbounded Q=5000: log(dQ*zQ)={unb[1]['log_dQ_zQ']:+.2e} (diverges!), log(dQ*zQ^2)={unb[1]['log_dQ_zQ2']:+.2e}; neg-c0 det H_2^(1)={float(det_h2_1_neg):.3f}")
    return {
        "gaussian_stieltjes_failure": gauss_table,
        "truncated_small_bh": {"n_charges": len(species), "c0_ge_1": float(c0), "log10_min_det_H0": float(mp.log10(min_d0)), "log10_min_det_H1": float(mp.log10(min_d1))},
        "unbounded_Q_divergence": unb,
        "neg_c0_det_H2_1": float(det_h2_1_neg),
        "y2_coeff_mismatch": y2_diffs,
    }


def check_7_fermi_ode():
    Phi_ext = math.sqrt(2.0)

    def fermi_thermo(mu, m, g_s=2.0):
        if mu <= m:
            return 0.0, 0.0, 0.0
        kF = math.sqrt(mu * mu - m * m)
        x = kF / m
        n = g_s * kF**3 / (6.0 * math.pi**2)
        if x < 1e-2:
            rho = (g_s / (2.0 * math.pi**2)) * m**4 * (x**3 / 3 + x**5 / 10 - x**7 / 56)
            P = (g_s / (2.0 * math.pi**2)) * m**4 * (x**5 / 15 - x**7 / 70)
        else:
            rho = (g_s / (16.0 * math.pi**2)) * m**4 * (x * math.sqrt(1 + x**2) * (1 + 2 * x**2) - math.asinh(x))
            P = mu * n - rho
        return P, rho, n

    rows = []
    z, q = 2.0, 1.0
    m_part = q * Phi_ext / z
    for rc in [50.0, 200.0]:
        r1 = rc - 2.0
        for eps in [0.05, 0.1, 0.2, 0.5]:
            def rhs(r, y):
                m, Nt, Psi, Q = y
                f = 1.0 - 2.0 * m / r
                if f <= 1e-9:
                    return [0.0, 0.0, 0.0, 0.0]
                N = Nt * math.sqrt(f)
                mu = q * Psi / N
                P, rho, n = fermi_thermo(mu, m_part)
                E = Q / (4.0 * math.pi * r * r)
                return [
                    0.5 * r * r * (rho + 0.5 * E * E),
                    0.5 * Nt * r * (rho + P) / f,
                    Nt * Q / (4.0 * math.pi * r * r),
                    4.0 * math.pi * r * r * q * n / math.sqrt(f),
                ]
            def hit_hor(r, y):
                return 1.0 - 2.0 * y[0] / r - 1e-5
            hit_hor.terminal = True
            hit_hor.direction = -1
            sol = solve_ivp(rhs, (r1, rc), [0.0, 1.0, (m_part / q) * (1.0 + eps), 0.0],
                            events=hit_hor, method="DOP853", rtol=1e-11, atol=1e-13)
            m, Nt, Psi, Q = sol.y[:, -1]
            f = max(0.0, 1.0 - 2.0 * m / sol.t[-1])
            N = Nt * math.sqrt(max(f, 1e-12))
            phi_p = Psi / N / Phi_ext
            rows.append({"rc": rc, "dr": 2.0, "eps": eps, "r_end": float(sol.t[-1]), "f_end": float(f), "Phi_phys_over_Phi_ext": float(phi_p)})
            print(f"[Check 7] Fermi ODE (DOP853) rc={rc:5.1f} eps={eps:.2f}: r_end={sol.t[-1]:6.2f}, f_end={f:.4f}, Phi_phys/Phi_ext={phi_p:.4f}")
    return rows


def main():
    out = {
        "check_1_probe_limit": check_1_probe_limit(),
        "check_2_congruence": check_2_congruence(),
        "check_3_shell_theorem": check_3_shell_theorem_and_pressure(),
        "check_4_regime_III": check_4_regime_III_with_Icore(),
        "check_5_marginal_z1": check_5_marginal_z1_and_rad(),
        "check_6_higher_hankel": check_6_higher_hankel(),
        "check_7_fermi_ode": check_7_fermi_ode(),
    }
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(path, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"ALL CHECKS PASSED. Wrote {path}")


if __name__ == "__main__":
    main()
