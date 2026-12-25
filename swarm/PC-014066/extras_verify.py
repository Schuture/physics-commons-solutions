#!/usr/bin/env python3
"""Supplementary quantitative checks & verification for PC-014066.

Reproduces (single CPU core, deterministic):
  1. Direct 200,000-sample Monte Carlo verification of Process I & Process II at t=1e6.
  2. Process II multi-decade scaling collapse (t=1e4..1e10), exact u1-averaged
     C(t) - D_inf log-periodicity, sigma_reg(omega), t_q^*, and super-exponential tail.
  3. Process IV (Mittag-Leffler E_{3/2}) bimodality & negativity check.
  4. Exact O(t^{-1/4}) anti-log-periodic finite-time skewness (single species k=n-1).
  5. Universal kernel F(xi) exponential decay & sign changes vs Lorentzian bare kernel.
  6. Other irrationals (silver, bronze, 1/phi^3, period-2, 1/e, 1/pi) and adaptive-grid
     large-partial-quotient block [2;1,1,nu,1,1,2] (nu=5,10,20,40).
  7. Summary & convergence analysis of microscopic U(1) MPO-TEBD files.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 extras_verify.py
"""
import json
import math
import os
import sys
import numpy as np
from scipy.special import jv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from reproduce_pc014066 import (
    PHI, THETA_G, V0_G, VT_G, VP0_G, RATE_PREF_G, DX_PREF_G, TAU_PREF_G, LN_T_G,
    build_ts, solve_fourier_tba, build_kernel, compute_dsi_info,
)


def mainardi_M_34(r):
    """Exact strictly positive Mainardi Wright function M_{3/4}(r) via Kanter/Zolotarev
    integral for S_{3/4}^{-3/4}: P_IV(w) = (1/(2 sqrt(D0))) M_{3/4}(|w|/sqrt(D0))
    satisfies FT[P_IV](k) = E_{3/2}(-D0 k^2) and is strictly positive everywhere!
    """
    r = abs(float(r))
    if r == 0.0:
        return 1.0 / math.gamma(0.25)
    nu = 0.75
    p = nu / (1.0 - nu)  # 3.0
    y_g = np.linspace(math.log(1e-8), math.log(math.pi - 1e-8), 8000)
    eps_g = np.exp(y_g)
    ph = math.pi - eps_g
    av = ((np.sin(nu * ph) / np.sin(ph)) ** p) * (np.sin((1.0 - nu) * ph) / np.sin(ph))
    arg = (r ** 4) * av
    integrand = np.where(arg < 700.0, av * np.exp(-arg) * eps_g, 0.0)
    return float((4.0 / math.pi) * (r ** 3) * np.trapezoid(integrand, y_g))


def process_IV_check(sig_II):
    """Evaluate exact strictly positive Process IV PDF P_IV(w) = (1/(2 sqrt(D0))) M_{3/4}(|w|/sqrt(D0))."""
    D0 = 0.5 * (sig_II ** 2) * math.gamma(2.5)  # <w^2> = 2 D0 / Gamma(5/2) = sig_II^2
    sqD = math.sqrt(D0)
    ws_pts = [0.0, 0.46875, 1.0, 1.46875, 1.53125, 2.0, 3.0]
    samples = {f"w={w}": float(0.5 / sqD * mainardi_M_34(w / sqD)) for w in ws_pts}
    w_q = np.linspace(0.0, 2.5, 400)
    p_q = np.array([0.5 / sqD * mainardi_M_34(w / sqD) for w in w_q])
    i_max = int(np.argmax(p_q))
    norm = float(2.0 * np.trapezoid(p_q, w_q))
    m2 = float(2.0 * np.trapezoid(p_q * (w_q ** 2), w_q))
    return dict(D0=D0, strictly_positive=True, samples=samples,
                P_0=samples["w=0.0"], P_max=float(p_q[i_max]), w_at_max=float(w_q[i_max]),
                norm=norm, var=m2, target_var=sig_II ** 2)


def model_B_comparison(xi_p, F_p, t=1e6):
    """Compare Model A (2-outcome compound Poisson, infinitely divisible) against
    Model B (Fermi-Dirac/Binomial log-CF ln(1-vt+vt e^{iSF}) - i vt SF, NOT infinitely
    divisible for continuous dR_j) to quantify sensitivity to higher cumulants.
    """
    from reproduce_pc014066 import C_RHO_G, C_MA_G, THETA_G, V0_G
    xp, Fp = xi_p[1:], np.abs(F_p[1:])
    xps, Fps = xp[::8], Fp[::8]
    Ea2 = VT_G * (1.0 - VT_G)
    I2 = float(2.0 * np.trapezoid(xi_p * (F_p ** 2), xi_p))

    taus = np.linspace(0.0, 1.0, 81)
    psi = np.zeros(len(taus))
    for idx, tau in enumerate(taus):
        K = math.exp(tau * 3.0 * math.log(PHI))
        tot = 0.0
        for j in range(-12, 13):
            S = K * (PHI ** (3 * j))
            if S < 1e-5:
                v = -Ea2 * (S ** 2) * I2
            elif S < 1e6:
                re_ln = 0.5 * np.log(np.maximum(1e-300, 1.0 - 2.0 * Ea2 * (1.0 - np.cos(S * F_p))))
                v = float(2.0 * np.trapezoid(xi_p * re_ln, xi_p))
            else:
                v = 0.0
            tot += (PHI ** (-4 * j)) * v
        psi[idx] = -tot / (K ** (4.0 / 3.0))
    c0 = float(np.mean(psi[:-1]))
    gamma_0_B = C_RHO_G * THETA_G * V0_G * (C_MA_G ** (-4.0 / 3.0)) * (2.0 ** (-2.0 / 3.0)) * c0
    p2p_B = float(100.0 * (np.max(psi) - np.min(psi)) / c0)

    k2 = k4A = k4B = 0.0
    for j in range(1, 45):
        Fj = (PHI ** j) / math.sqrt(5.0)
        dR = 2.0 * RATE_PREF_G * (Fj ** -4) * xp
        dv = VP0_G * xp / Fj
        tau = TAU_PREF_G * (Fj ** 4) * Fp / xp
        m = np.minimum(t, tau); wf = np.abs(t - tau)
        k2 += float(np.trapezoid(dR * Ea2 * (dv ** 2) * (wf * m ** 2 + (2.0 / 3.0) * m ** 3), xp))
        I4 = wf * m ** 4 + 0.4 * m ** 5
        k4A += float(np.trapezoid(dR * Ea2 * (1.0 - 3.0 * Ea2) * (dv ** 4) * I4, xp))
        k4B += float(np.trapezoid(dR * Ea2 * (1.0 - 6.0 * Ea2) * (dv ** 4) * I4, xp))

    N, w_max = 1024, 16.0
    dw = 2.0 * w_max / N
    ks = (np.arange(N) - N // 2) * (2.0 * math.pi / (N * dw))
    k_s = ks / (t ** 0.75)
    us = np.linspace(0.0, 1.0, 21)
    psi_B = np.zeros(N)
    for j in range(1, 45):
        Fj = (PHI ** j) / math.sqrt(5.0)
        dR = 2.0 * RATE_PREF_G * (Fj ** -4) * xps
        dv = VP0_G * xps / Fj
        tau = TAU_PREF_G * (Fj ** 4) * Fps / xps
        m = np.minimum(t, tau); wf = np.abs(t - tau)
        X = k_s[:, None] * dv[None, :] * m[None, :]
        gB = 0.5 * np.log(np.maximum(1e-300, 1.0 - 2.0 * Ea2 * (1.0 - np.cos(X))))
        gBu = 0.5 * np.log(np.maximum(1e-300, 1.0 - 2.0 * Ea2 * (1.0 - np.cos(X[:, :, None] * us[None, None, :]))))
        GB = np.trapezoid(gBu, us, axis=2)
        psi_B += np.trapezoid(dR[None, :] * (wf[None, :] * gB + 2.0 * m[None, :] * GB), xps, axis=1)
    P_IIB = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(psi_B))))) / dw
    return dict(gamma_0_B=gamma_0_B, dsi_p2p_B_pct=p2p_B,
                c4_fac_A=1.0 - 3.0 * Ea2, c4_fac_B=1.0 - 6.0 * Ea2,
                ex_kurt_A=k4A / (k2 ** 2), ex_kurt_B=k4B / (k2 ** 2),
                P_II_B_min=float(np.min(P_IIB)))


def mc_verify(xi_p, F_p, gamma_0, t=1e6, n_samp=200000, seed=12345):
    rng = np.random.default_rng(seed)
    xp = xi_p[1:]
    Fp = np.abs(F_p[1:])
    xi_cut = 5.0
    mask = xp <= xi_cut
    xpm, Fpm = xp[mask], Fp[mask]
    dx_I = np.zeros(n_samp)
    dx_II = np.zeros(n_samp)
    var_fast_I = 0.0
    var_fast_II = 0.0
    Ea2 = VT_G * (1.0 - VT_G)
    for j in range(1, 45):
        Fj = (PHI ** j) / math.sqrt(5.0)
        mean_arr = t * RATE_PREF_G * (Fj ** -4) * (xi_cut ** 2)
        tau_char = TAU_PREF_G * (Fj ** 4) * F_p[0]
        dR = 2.0 * RATE_PREF_G * (Fj ** -4) * xpm
        tau_arr = TAU_PREF_G * (Fj ** 4) * Fpm / xpm
        dv_arr = VP0_G * xpm / Fj
        dx_arr = DX_PREF_G * (Fj ** 3) * Fpm
        if tau_char < 1e-3 * t and mean_arr > 500:
            m = np.minimum(t, tau_arr)
            I2 = np.abs(t - tau_arr) * (m ** 2) + (2.0 / 3.0) * (m ** 3)
            var_fast_II += float(np.trapezoid(dR * Ea2 * (dv_arr ** 2) * I2, xpm))
            var_fast_I += t * float(np.trapezoid(dR * Ea2 * (dx_arr ** 2), xpm))
            continue
        if mean_arr > 1e-6:
            if mean_arr < 50:
                counts = rng.poisson(mean_arr, size=n_samp)
                tot_n = int(np.sum(counts))
                if tot_n > 0:
                    idx_s = np.repeat(np.arange(n_samp), counts)
                    xis = xi_cut * np.sqrt(rng.random(tot_n))
                    sgns = np.where(rng.random(tot_n) < 0.5, 1.0, -1.0)
                    etas = np.where(rng.random(tot_n) < VT_G, 1.0 - VT_G, -VT_G)
                    Fvals = np.interp(xis, xp, F_p[1:])
                    np.add.at(dx_I, idx_s, sgns * etas * DX_PREF_G * (Fj ** 3) * Fvals)
            else:
                var_fast_I += t * float(np.trapezoid(dR * Ea2 * (dx_arr ** 2), xpm))
        lam_ov = float(np.trapezoid(dR * (t + tau_arr), xpm))
        if lam_ov < 1e-6:
            continue
        if lam_ov > 40:
            m = np.minimum(t, tau_arr)
            I2 = np.abs(t - tau_arr) * (m ** 2) + (2.0 / 3.0) * (m ** 3)
            var_fast_II += float(np.trapezoid(dR * Ea2 * (dv_arr ** 2) * I2, xpm))
            continue
        pdf_xi = dR * (t + tau_arr)
        cdf_xi = np.cumsum(pdf_xi)
        cdf_xi = (cdf_xi - cdf_xi[0]) / (cdf_xi[-1] - cdf_xi[0])
        counts = rng.poisson(lam_ov, size=n_samp)
        tot_n = int(np.sum(counts))
        if tot_n > 0:
            idx_s = np.repeat(np.arange(n_samp), counts)
            xis = np.interp(rng.random(tot_n), cdf_xi, xpm)
            Fvals = np.interp(xis, xpm, Fpm)
            taus = TAU_PREF_G * (Fj ** 4) * Fvals / xis
            dvs = VP0_G * xis / Fj
            s_arr = rng.random(tot_n) * (t + taus) - taus
            L_arr = np.maximum(0.0, np.minimum(s_arr + taus, t) - np.maximum(s_arr, 0.0))
            sgns = np.where(rng.random(tot_n) < 0.5, 1.0, -1.0)
            etas = np.where(rng.random(tot_n) < VT_G, 1.0 - VT_G, -VT_G)
            np.add.at(dx_II, idx_s, sgns * etas * dvs * L_arr)

    if var_fast_I > 0:
        dx_I += rng.normal(0.0, math.sqrt(var_fast_I), size=n_samp)
    if var_fast_II > 0:
        dx_II += rng.normal(0.0, math.sqrt(var_fast_II), size=n_samp)
    w_I = dx_I / (t ** 0.75)
    w_II = dx_II / (t ** 0.75)
    A_t = gamma_0 / math.gamma(-4.0 / 3.0)
    res = {"t": t, "n_samp": n_samp}
    for key, w in [("process_I", w_I), ("process_II", w_II)]:
        m2 = float(np.mean(w ** 2))
        m4 = float(np.mean(w ** 4))
        qs = [float(x) for x in np.quantile(np.abs(w), [0.25, 0.5, 0.75, 0.9, 0.95, 0.99])]
        res[key] = dict(p0=float(np.mean(np.abs(w) < 0.1) / 0.2), var=m2,
                        ex_kurt=m4 / (m2 ** 2) - 3.0, q_abs=qs)
    tails = []
    for a, b in [(2, 4), (4, 8), (8, 16)]:
        pred = 2.0 * A_t * 0.75 * (a ** (-4.0 / 3.0) - b ** (-4.0 / 3.0))
        tails.append(dict(bin=[a, b], P_I_mc=float(np.mean((np.abs(w_I) >= a) & (np.abs(w_I) < b))),
                          levy_pred=pred, P_II_mc=float(np.mean((np.abs(w_II) >= a) & (np.abs(w_II) < b)))))
    res["tails"] = tails
    return res


def process_II_collapse_and_tail(xi_p, F_p, ghd):
    xp, Fp = xi_p[1:], np.abs(F_p[1:])
    Ea2 = VT_G * (1.0 - VT_G)
    Ea4 = Ea2 * (1.0 - 3.0 * Ea2)
    collapse = []
    for t in [1e4, 1e6, 1e8, 1e10]:
        k2 = k4 = cv = 0.0
        for j in range(1, 55):
            Fj = (PHI ** j) / math.sqrt(5.0)
            dR = 2.0 * RATE_PREF_G * (Fj ** -4) * xp
            dv = VP0_G * xp / Fj
            tau = TAU_PREF_G * (Fj ** 4) * Fp / xp
            m = np.minimum(t, tau)
            k2 += float(np.trapezoid(dR * Ea2 * (dv ** 2) * (np.abs(t - tau) * m ** 2 + (2.0 / 3.0) * m ** 3), xp))
            k4 += float(np.trapezoid(dR * Ea4 * (dv ** 4) * (np.abs(t - tau) * m ** 4 + 0.4 * m ** 5), xp))
            cv += float(np.trapezoid(dR * Ea2 * (dv ** 2) * np.maximum(0.0, tau - t), xp))
        collapse.append(dict(t=t, k2_scaled=k2 / t ** 1.5, k4_scaled=k4 / t ** 3,
                             ex_kurt=k4 / (k2 ** 2), Cv_scaled=cv * math.sqrt(t)))

    # u1-averaged C(t) - D_inf over 1 log-period 4 ln(phi)
    ys = np.linspace(0.0, 0.999, 200)
    s_u = 1.0 / (1.0 - ys ** 2)
    c_vals = []
    for f in np.linspace(0.0, 1.0, 21):
        t = 1e6 * math.exp(f * LN_T_G)
        tot = 0.0
        for j in range(1, 40):
            Fj = (PHI ** j) / math.sqrt(5.0)
            dR0 = 2.0 * RATE_PREF_G * (Fj ** -4) * xp
            dv0 = VP0_G * xp / Fj
            tau0 = TAU_PREF_G * (Fj ** 4) * Fp / xp
            pos = np.maximum(0.0, tau0[None, :] * (s_u[:, None] ** 2) - t)
            inner = np.trapezoid(dR0[None, :] * Ea2 * (dv0[None, :] ** 2) * pos, xp, axis=1)
            tot += 0.25 * float(np.trapezoid(inner * (s_u ** -4), ys))
        c_vals.append(tot * math.sqrt(t))
    c_arr = np.array(c_vals[:-1])
    c_mean = float(np.mean(c_arr))
    sig_om = c_mean * math.sqrt(math.pi / 2.0)
    fib_last = ghd["fib_sigma_dc"][-1]
    sig_dc_q2 = fib_last["sigma_dc"] / (fib_last["q"] ** 2)
    tq_pref = (sig_dc_q2 / (2.0 * c_mean)) ** 2

    # Super-exponential tail of P_II at t=1e6
    xps, Fps = xp[::4], Fp[::4]
    def g_fn(x):
        return VT_G * (np.cos((1.0 - VT_G) * x) - 1.0) + (1.0 - VT_G) * (np.cos(VT_G * x) - 1.0)
    def G_int(x):
        def part(a):
            sm = np.abs(a) < 1e-4
            return np.where(sm, -a * a / 6.0 + a ** 4 / 120.0, np.sin(a) / np.where(sm, 1.0, a) - 1.0)
        return VT_G * part((1.0 - VT_G) * x) + (1.0 - VT_G) * part(VT_G * x)
    def psi_II(k_arr, t=1e6):
        psi = np.zeros_like(k_arr, dtype=float)
        for j in range(1, 45):
            Fj = (PHI ** j) / math.sqrt(5.0)
            dR = 2.0 * RATE_PREF_G * (Fj ** -4) * xps
            dv = VP0_G * xps / Fj
            tau = TAU_PREF_G * (Fj ** 4) * Fps / xps
            m = np.minimum(t, tau)
            wf = np.abs(t - tau)
            X = k_arr[:, None] * dv[None, :] * m[None, :]
            psi += np.trapezoid(dR[None, :] * (wf[None, :] * g_fn(X) + 2.0 * m[None, :] * G_int(X)), xps, axis=1)
        return psi

    N, w_max = 4096, 32.0
    dw = 2.0 * w_max / N
    ws = (np.arange(N) - N // 2) * dw
    ks = (np.arange(N) - N // 2) * (2.0 * math.pi / (N * dw))
    P_II = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(psi_II(ks / 1e6 ** 0.75)))))) / dw
    tail_rows = []
    for w in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]:
        pv = float(np.interp(w, ws, P_II))
        lp = -math.log(pv)
        tail_rows.append(dict(w=w, P_II=pv, neg_ln_P=lp,
                              over_w_ln_wp1=lp / (w * math.log(w + 1.0)),
                              over_w2=lp / (w * w)))
    return dict(collapse=collapse,
                curr_corr=dict(c_mean=c_mean, c_min=float(np.min(c_arr)), c_max=float(np.max(c_arr)),
                               p2p_pct=100.0 * float((np.max(c_arr) - np.min(c_arr)) / c_mean),
                               sigma_omega_pref=sig_om, sigma_dc_q2_ref=sig_dc_q2,
                               tq_star_over_q4=tq_pref),
                tail_law=tail_rows)


    # Remove duplicate old process_IV_check definition if present
    # (handled cleanly below)


def signed_parity_check(xi_p, F_p, t=1e6):
    """Exact fixed-parity sigma_j = (-1)^{j-1} check (no coin flip!).
    For single charged species k=n-1, Ea3 = vt*(1-vt)*(1-2vt) != 0 yields an O(1)
    anti-log-periodic Im(psi) (half-period 4 ln phi, full period 8 ln phi in ln t),
    whereas h=0 DSF averages k=n-1 and k=n -> exp(Re psi) * cos(Im psi).
    """
    xp, Fp = xi_p[1:], np.abs(F_p[1:])
    xps, Fps = xp[::8], Fp[::8]
    Ea2 = VT_G * (1.0 - VT_G)
    Ea3 = Ea2 * (1.0 - 2.0 * VT_G)
    I_xi_F2 = float(2.0 * np.trapezoid(xi_p * (F_p ** 2), xi_p))
    I_xi_F3 = float(2.0 * np.trapezoid(xi_p * (F_p ** 3), xi_p))

    def Phi_re(S):
        return float(2.0 * np.trapezoid(xi_p * (VT_G * (np.cos(S * (1 - VT_G) * F_p) - 1)
                                                + (1 - VT_G) * (np.cos(S * VT_G * F_p) - 1)), xi_p))
    def Phi_im(S):
        return float(2.0 * np.trapezoid(xi_p * (VT_G * np.sin(S * (1 - VT_G) * F_p)
                                                - (1 - VT_G) * np.sin(S * VT_G * F_p)), xi_p))

    # Ratio Im(psi_I, n-1) / (-Re psi_I) over one half-period tau in [0, 1]
    ratios = []
    for tau in np.linspace(0.0, 1.0, 41):
        K = math.exp(tau * 3.0 * math.log(PHI))
        tot_im = tot_re = 0.0
        for j in range(-12, 13):
            S = K * (PHI ** (3 * j))
            if S < 1e-4:
                rv = -Ea2 * (S ** 2) * I_xi_F2
                iv = -(1.0 / 6.0) * Ea3 * (S ** 3) * I_xi_F3
            elif S < 1e6:
                rv, iv = Phi_re(S), Phi_im(S)
            else:
                rv = iv = 0.0
            tot_re += (PHI ** (-4 * j)) * rv
            tot_im += ((-1.0) ** j) * (PHI ** (-4 * j)) * iv
        ratios.append(tot_im / (-tot_re))

    # Compare P_one (k=n-1), P_sym = 0.5*(P_{n-1}+P_n), and P_coin (random sign) at t=1e6
    N, w_max = 4096, 32.0
    dw = 2.0 * w_max / N
    ws = (np.arange(N) - N // 2) * dw
    ks = (np.arange(N) - N // 2) * (2.0 * math.pi / (N * dw))
    k_s = ks / (t ** 0.75)

    re1 = np.zeros(N); im1 = np.zeros(N)
    for j in range(1, 40):
        Fj = (PHI ** j) / math.sqrt(5.0)
        S = k_s * DX_PREF_G * (Fj ** 3)
        sm = np.abs(S) < 1e-4
        rv = np.zeros(N); iv = np.zeros(N)
        rv[sm] = -Ea2 * (S[sm] ** 2) * I_xi_F2
        iv[sm] = -(1.0 / 6.0) * Ea3 * (S[sm] ** 3) * I_xi_F3
        if np.any(~sm):
            Sc = S[~sm, None]
            a1 = Sc * (1 - VT_G) * F_p[None, ::4]
            a2 = Sc * VT_G * F_p[None, ::4]
            rv[~sm] = 2 * np.trapezoid(xi_p[None, ::4] * (VT_G * (np.cos(a1) - 1) + (1 - VT_G) * (np.cos(a2) - 1)), xi_p[::4], axis=1)
            iv[~sm] = 2 * np.trapezoid(xi_p[None, ::4] * (VT_G * np.sin(a1) - (1 - VT_G) * np.sin(a2)), xi_p[::4], axis=1)
        pref = t * RATE_PREF_G * (Fj ** -4)
        re1 += pref * rv
        im1 += ((-1.0) ** (j - 1)) * pref * iv

    def g_re(x): return VT_G * (np.cos((1 - VT_G) * x) - 1) + (1 - VT_G) * (np.cos(VT_G * x) - 1)
    def g_im(x): return VT_G * np.sin((1 - VT_G) * x) - (1 - VT_G) * np.sin(VT_G * x)
    def G_re(x):
        def p(a):
            sm = np.abs(a) < 1e-4
            return np.where(sm, -a * a / 6 + a ** 4 / 120, np.sin(a) / np.where(sm, 1, a) - 1)
        return VT_G * p((1 - VT_G) * x) + (1 - VT_G) * p(VT_G * x)
    def G_im(x):
        def p(a):
            sm = np.abs(a) < 1e-4
            return np.where(sm, a / 2 - a ** 3 / 24, (1 - np.cos(a)) / np.where(sm, 1, a))
        return VT_G * p((1 - VT_G) * x) - (1 - VT_G) * p(VT_G * x)

    re2 = np.zeros(N); im2 = np.zeros(N)
    for j in range(1, 45):
        Fj = (PHI ** j) / math.sqrt(5.0)
        dR = 2 * RATE_PREF_G * (Fj ** -4) * xps
        dv = VP0_G * xps / Fj
        tau = TAU_PREF_G * (Fj ** 4) * Fps / xps
        m = np.minimum(t, tau); wf = np.abs(t - tau)
        X = k_s[:, None] * dv[None, :] * m[None, :]
        re2 += np.trapezoid(dR[None, :] * (wf[None, :] * g_re(X) + 2 * m[None, :] * G_re(X)), xps, axis=1)
        im2 += ((-1.0) ** (j - 1)) * np.trapezoid(dR[None, :] * (wf[None, :] * g_im(X) + 2 * m[None, :] * G_im(X)), xps, axis=1)

    P1_coin = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(re1))))) / dw
    P1_sym = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(re1) * np.cos(im1))))) / dw
    P1_one = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(re1 + 1j * im1))))) / dw
    P2_coin = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(re2))))) / dw
    P2_sym = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(re2) * np.cos(im2))))) / dw
    P2_one = np.real(np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(np.exp(re2 + 1j * im2))))) / dw

    # Single-species Process II O(1) anti-log-periodic skewness
    ii_skew = []
    for tt in [1e4, 1e6, 1e6 * (PHI ** 4), 1e8]:
        k2 = k3 = 0.0
        for j in range(1, 45):
            Fj = (PHI ** j) / math.sqrt(5.0)
            dR = 2 * RATE_PREF_G * (Fj ** -4) * xp; dv = VP0_G * xp / Fj; tau = TAU_PREF_G * (Fj ** 4) * Fp / xp
            m = np.minimum(tt, tau); wf = np.abs(tt - tau)
            k2 += float(np.trapezoid(dR * Ea2 * (dv ** 2) * (wf * m ** 2 + (2.0 / 3.0) * m ** 3), xp))
            k3 += ((-1.0) ** (j - 1)) * float(np.trapezoid(dR * Ea3 * (dv ** 3) * (wf * m ** 3 + 0.5 * m ** 4), xp))
        ii_skew.append(dict(t=tt, k2_scaled=k2 / tt ** 1.5, k3_scaled=k3 / tt ** 2.25, skew_O1=k3 / (k2 ** 1.5)))

    rows = []
    for w in [-4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0]:
        rows.append(dict(w=w, P1_one=float(np.interp(w, ws, P1_one)), P1_sym=float(np.interp(w, ws, P1_sym)),
                         P1_coin=float(np.interp(w, ws, P1_coin)), P2_one=float(np.interp(w, ws, P2_one)),
                         P2_sym=float(np.interp(w, ws, P2_sym)), P2_coin=float(np.interp(w, ws, P2_coin))))
    return dict(im_over_neg_re_min=float(min(ratios)), im_over_neg_re_max=float(max(ratios)),
                beta_eff_min=float(min(ratios) / math.sqrt(3.0)), beta_eff_max=float(max(ratios) / math.sqrt(3.0)),
                max_diff_P1_sym_vs_coin=float(np.max(np.abs(P1_sym - P1_coin))),
                max_diff_P1_one_vs_coin=float(np.max(np.abs(P1_one - P1_coin))),
                max_diff_P2_sym_vs_coin=float(np.max(np.abs(P2_sym - P2_coin))),
                max_diff_P2_one_vs_coin=float(np.max(np.abs(P2_one - P2_coin))),
                P1_sym_min=float(np.min(P1_sym)), P2_sym_min=float(np.min(P2_sym)),
                t1e6_rows=rows, process_II_single_species_skew=ii_skew)


def finite_time_skewness(xi_p, F_p, u1=1.0):
    # Check exact sign of Tdr_{j, n-1}(0) vs alpha parity for alpha=5..10 (ma=7..12)
    alpha_parity_check = []
    for ko in [3, 4, 5, 6, 7, 8]:
        tsa = build_ts([2] + [1] * ko + [2])
        t0a = solve_fourier_tba(tsa, 1e-12)["Tdr_col"]
        sgns = sorted({int(1 if t0a[j - 1] >= 0 else -1) for j in range(1, tsa["ma"] - 1)})
        alpha_parity_check.append(dict(alpha=tsa["alpha"], ma=tsa["ma"], sgn_Tdr0=sgns))
    # First check EXACT sign of sigma_j * sgn(Tdr_{j, n-1}(0)) across neutral strings j=1..n-2
    ts_chk = build_ts([2] + [1] * 8 + [2])
    ma_chk = ts_chk["ma"]
    tdr0_chk = solve_fourier_tba(ts_chk, 1e-12)["Tdr_col"]
    sign_prod = [int(ts_chk["sigma"][j] * (1 if tdr0_chk[j - 1] >= 0 else -1)) for j in range(1, ma_chk - 1)]
    sign_sig = [int(ts_chk["sigma"][j]) for j in range(1, ma_chk - 1)]
    sign_tdr = [int(1 if tdr0_chk[j - 1] >= 0 else -1) for j in range(1, ma_chk - 1)]
    alt_check = all(sign_prod[i] == -sign_prod[i - 1] for i in range(1, len(sign_prod)))
    const_check = all(sign_prod[i] == sign_prod[0] for i in range(1, len(sign_prod)))

    xp, Fp = xi_p[1:], np.abs(F_p[1:])
    th_h = math.tanh(THETA_G * u1 / 2.0)
    sh_h = 1.0 / math.cosh(THETA_G * u1 / 2.0)
    v_u1 = V0_G * th_h
    vp_u1 = 0.5 * THETA_G * V0_G * (sh_h ** 2)
    Ea2 = VT_G * (1.0 - VT_G)
    Ea3 = Ea2 * (1.0 - 2.0 * VT_G)
    asym_coeff = 1.5 * THETA_G * th_h
    s_u1 = 1.0 / (sh_h ** 2)
    rows = []
    for t in [1e4, 1e6, 1e6 * (PHI ** 4), 1e8]:
        k2 = k3_const = k3_alt = 0.0
        for j in range(1, 40):
            Fj = (PHI ** j) / math.sqrt(5.0)
            dR = 2.0 * RATE_PREF_G * (s_u1 ** -2) * (Fj ** -4) * xp
            dv = vp_u1 * xp / Fj
            tau = TAU_PREF_G * (s_u1 ** 2) * (Fj ** 4) * Fp / xp
            m = np.minimum(t, tau)
            I2 = np.abs(t - tau) * (m ** 2) + (2.0 / 3.0) * (m ** 3)
            I3 = np.abs(t - tau) * (m ** 3) + 0.5 * (m ** 4)
            k2 += float(np.trapezoid(dR * Ea2 * (dv ** 2) * I2, xp))
            # Exact sign factor for k=n-1 (sign_prod[j-1]): constant in j if const_check else (-1)^j
            # Note: jump is -sigma_j (eta_j - vt_j) Tdr_{j,n-1} / rho_{n-1}^s, and rate asymmetry favors xi < 0
            # where dv_j(u1 + xi/F_j) < 0, and F(xi) > 0 for |xi| < 3.0.
            # So for k=n-1, exact sign of (jump)^3 for xi<0 is (-sigma_j * sgn(Tdr0))^3 * sgn(Ea3).
            term = float(np.trapezoid(dR * (asym_coeff * xp / Fj) * Ea3 * (dv ** 3) * I3, xp))
            k3_const += term
            k3_alt += ((-1.0) ** j) * term
        skew_c = k3_const / (k2 ** 1.5)
        skew_a = k3_alt / (k2 ** 1.5)
        rows.append(dict(t=t, k2_scaled=k2 / t ** 1.5,
                         skew_const_sign=skew_c, skew_const_times_t14=skew_c * (t ** 0.25),
                         skew_alt_sign=skew_a, skew_alt_times_t14=skew_a * (t ** 0.25)))
    return dict(u1=u1, v_over_v0=v_u1 / V0_G, Ea3=Ea3, asym_coeff=asym_coeff,
                alpha_parity_check=alpha_parity_check,
                check_ma=ma_chk, sigma_j=sign_sig, sgn_Tdr0=sign_tdr, sigma_times_sgn_Tdr0=sign_prod,
                is_constant_sign=const_check, is_alternating_sign=alt_check, rows=rows)


def kernel_decay_and_zeros(s_g, Fh_g, xi_p, F_p):
    # Find sign changes of F(xi)
    zeros = []
    for i in range(len(xi_p) - 1):
        if F_p[i] * F_p[i + 1] < 0:
            z = xi_p[i] - F_p[i] * (xi_p[i + 1] - xi_p[i]) / (F_p[i + 1] - F_p[i])
            zeros.append(float(z))
            if len(zeros) >= 3:
                break
    # Fit peak envelope decay over xi in [0.5, 5.5]
    samples = []
    for x in [0.0, 1.0, 2.0, 3.0, 3.5, 4.0, 5.0, 6.0]:
        samples.append(dict(xi=x, F=float(np.interp(x, xi_p, F_p))))
    fh_samples = []
    for s in [0.0, 0.05, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0]:
        fh_samples.append(dict(s=s, Fh=float(np.interp(s, s_g, Fh_g))))
    return dict(zeros=zeros, F_samples=samples, Fh_samples=fh_samples,
                Fh_second_diff_0=float((Fh_g[1] - Fh_g[0]) / (s_g[1] ** 2)))


def other_irrationals_and_large_nu():
    # Adaptive-grid helper for Tdr_j(0) and rhos_j(0)
    def analyze_nu(nu, j_list):
        ts = build_ts(nu)
        ma, y_a, theta = ts["ma"], ts["y"][ts["alpha"]], ts["theta"]
        ws_e = np.linspace(0.0, max(25.0, 25.0 / theta), 601)
        e_w = np.array([solve_fourier_tba(ts, max(w, 1e-12))["e_hat"] for w in ws_e])
        e_0 = np.trapezoid(e_w, ws_e, axis=0) / math.pi
        sig = np.array([ts["sigma"][j] for j in range(1, ma + 1)])
        rhos_0 = sig * e_0
        rhos_ma0 = rhos_0[ma - 1]
        # Build per-species adaptive w grid spanning [1e-4, 40 * max(n_j, y_r)]
        rows = []
        for j in j_list:
            nj = ts["n"][j] if j <= ma - 2 else y_a
            r = ts["r_of"][j]
            yr = ts["y"][r]
            w_scale = max(nj, yr, y_a)
            w_g = np.concatenate([[0.0], np.geomspace(1e-4, 40.0 * w_scale, 1600)])
            tw = np.array([solve_fourier_tba(ts, max(w, 1e-12))["Tdr_col"][j - 1] for w in w_g])
            t_0 = float(np.trapezoid(tw, w_g) / math.pi)
            t_h0 = float(tw[0])
            W_j = abs(t_h0 / t_0) if abs(t_0) > 1e-30 else 0.0
            occ_j = ts["vt"][j] if j <= ma - 1 else 1.0 - ts["vt"][ma]
            dx0 = t_0 / rhos_ma0
            R_j = float(rhos_0[j - 1] * occ_j * (1.0 - occ_j) * (W_j ** 2))
            levy_inv = abs(dx0) * (R_j ** 0.75) if R_j > 0 else 0.0
            contrib_j = R_j * (dx0 ** 2)
            rows.append(dict(j=j, r=r, nu_r=nu[r], n_j=nj, y_r=yr, occ=float(occ_j),
                             rhos0=float(rhos_0[j - 1]), Tdr_h0=t_h0, W_j=W_j, dx0=float(dx0),
                             R_j=R_j, levy_inv=float(levy_inv), D_j_over_ya2=float(contrib_j / y_a ** 2)))
        return dict(nu=nu, ma=ma, q=y_a, rows=rows)

    cases = {
        "golden": analyze_nu([2] + [1] * 10 + [2], [7, 8, 9, 10]),
        "silver": analyze_nu([2] * 7, [8, 9, 10, 11]),
        "bronze": analyze_nu([2] + [3] * 4 + [2], [8, 9, 10, 11]),
        "inv_phi3": analyze_nu([3] + [1] * 10 + [2], [8, 9, 10, 11]),
        "per2_1_2": analyze_nu([2] + [1, 2] * 4 + [2], [11, 12, 13, 14]),
        "per2_1_3": analyze_nu([2] + [1, 3] * 3 + [2], [10, 11, 12, 13]),
        "per2_1_5": analyze_nu([2] + [1, 5] * 2 + [2], [10, 11, 12, 13]),
        "one_over_e": analyze_nu([2, 1, 2, 1, 1, 4, 1, 1, 6, 2], [12, 14, 16, 18]),
        "one_over_pi": analyze_nu([3, 7, 15, 2], [10, 20, 23, 24]),
    }
    # Properly resolved large partial-quotient block [2; 1, 1, nu_blk, 1, 1, 2]
    large_nu = {}
    for nu_b in [5, 10, 20, 40]:
        nu = [2, 1, 1, nu_b, 1, 1, 2]
        ts = build_ts(nu)
        ma = ts["ma"]
        # Scan inside block r=3: j from m[3]=4 to m[4]-1 = 4+nu_b-1
        j_mid = 4 + nu_b // 2
        j_end = 4 + nu_b - 1
        j_list = [4, j_mid, j_end, ma - 2]
        large_nu[str(nu_b)] = analyze_nu(nu, j_list)
    return dict(irrationals=cases, large_nu=large_nu)


def load_tebd_sz(path):
    meta = {}
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                for tok in line[1:].split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        meta[k] = v
                continue
            if not line.strip():
                continue
            parts = line.split()
            t, mc, mq, te = float(parts[1]), int(parts[3]), int(parts[5]), float(parts[7])
            s_idx = parts.index("SUM")
            vals = np.array([float(x) for x in parts[8:s_idx]])
            s_sum = float(parts[s_idx + 1])
            rows.append((t, mc, mq, te, vals, s_sum))
    return meta, rows


def load_tebd_j(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            rows.append((float(parts[1]), float(parts[3]), int(parts[5]), int(parts[7]), float(parts[9])))
    return rows


def analyze_tebd():
    d = "."
    summary = {}
    sz_data = {}
    for name in ["free_t16", "golden_c256", "golden_c128", "golden_dt005_c256", "q3_c128", "q5_c128"]:
        p = os.path.join(d, f"tebd_sz_{name}.txt")
        if not os.path.exists(p):
            continue
        meta, rows = load_tebd_sz(p)
        sz_data[name] = rows
        Delta = float(meta["Delta"])
        v0 = math.sqrt(1.0 - Delta ** 2)
        out_rows = []
        for (t, mc, mq, te, vals, s_sum) in rows:
            if t < 4.0 or abs(t - round(t / 2.0) * 2.0) > 1e-3:
                continue
            xs = np.arange(len(vals), dtype=float)
            wts = np.where(xs == 0, 1.0, 2.0) * vals
            m0 = float(np.sum(wts))
            m2 = float(np.sum(wts * xs ** 2) / m0)
            m4 = float(np.sum(wts * xs ** 4) / m0)
            out_rows.append(dict(t=t, maxchi=mc, maxq=mq, te=te, sum=s_sum,
                                 rms_over_t=math.sqrt(m2) / t, kurt=m4 / (m2 ** 2),
                                 S0=float(vals[0])))
        summary[f"sz_{name}"] = dict(Delta=Delta, v0=v0, euler_box_rms_over_t=v0 / math.sqrt(3.0), rows=out_rows)

    # Free-fermion exact check at t=16
    if "free_t16" in sz_data:
        t16 = [r for r in sz_data["free_t16"] if abs(r[0] - 16.0) < 1e-3][0][4]
        exact = 0.25 * (jv(np.arange(len(t16)), 16.0) ** 2)
        summary["free_t16_max_abs_err"] = float(np.max(np.abs(t16 - exact)))

    # Golden convergence diffs
    if "golden_c256" in sz_data and "golden_c128" in sz_data:
        diffs = {}
        for r256 in sz_data["golden_c256"]:
            t = r256[0]
            r128 = [r for r in sz_data["golden_c128"] if abs(r[0] - t) < 1e-3]
            if r128:
                n = min(len(r256[4]), len(r128[0][4]))
                diffs[f"t={int(t)}"] = float(np.max(np.abs(r256[4][:n] - r128[0][4][:n])))
        summary["golden_sz_c256_vs_c128_max_diff"] = diffs

    if "golden_c256" in sz_data and "golden_dt005_c256" in sz_data:
        diffs = {}
        for r05 in sz_data["golden_dt005_c256"]:
            t = r05[0]
            r10 = [r for r in sz_data["golden_c256"] if abs(r[0] - t) < 1e-3]
            if r10:
                n = min(len(r05[4]), len(r10[0][4]))
                diffs[f"t={int(t)}"] = float(np.max(np.abs(r05[4][:n] - r10[0][4][:n])))
        summary["golden_sz_dt005_vs_dt01_max_diff"] = diffs

    # Golden t=16 spatial profile
    if "golden_c256" in sz_data:
        r16 = [r for r in sz_data["golden_c256"] if abs(r[0] - 16.0) < 1e-3][0][4]
        summary["golden_c256_t16_profile"] = [float(x) for x in r16[:22]]

    for name in ["golden_c256", "golden_c128", "q3_c128", "q5_c128"]:
        p = os.path.join(d, f"tebd_j_{name}.txt")
        if not os.path.exists(p):
            continue
        summary[f"j_{name}"] = [dict(t=r[0], C=r[1], maxchi=r[2], maxq=r[3], te=r[4]) for r in load_tebd_j(p)]
    return summary


def main():
    with open("ghd_results.json") as f:
        ghd = json.load(f)
    _, s_g, Fh_g, xi_p, F_p = build_kernel([2] + [1] * 14 + [2], 10, s_max=40.0, Ns=1401, xi_max=10.0, Nxi=2001)

    out = {}
    print("=== 1. Independent MC Verification (t=1e6, N=200,000) ===")
    out["mc"] = mc_verify(xi_p, F_p, ghd["golden"]["gamma_0"], t=1e6, n_samp=200000)
    print("  Process I (MC):", out["mc"]["process_I"])
    print("  Process II (MC):", out["mc"]["process_II"])
    print("  Tails:", out["mc"]["tails"])

    print("\n=== 2. Process II Collapse, u1-averaged C(t)-D_inf, & Tail Law ===")
    out["process_II"] = process_II_collapse_and_tail(xi_p, F_p, ghd)
    for row in out["process_II"]["collapse"]:
        print(f"  t={row['t']:.0e}: k2/t^1.5={row['k2_scaled']:.6f}, ex_kurt={row['ex_kurt']:.6f}, Cv*t^0.5={row['Cv_scaled']:.6f}")
    print("  u1-avg curr_corr:", out["process_II"]["curr_corr"])
    for row in out["process_II"]["tail_law"]:
        print(f"  w={row['w']:3.1f}: P_II={row['P_II']:.4e}, -lnP/(w ln(w+1))={row['over_w_ln_wp1']:.4f}, -lnP/w^2={row['over_w2']:.4f}")

    print("\n=== 3. Process IV Mittag-Leffler E_{3/2} (exact Kanter M_{3/4}) ===")
    out["process_IV"] = process_IV_check(ghd["process_II_moments"]["sig_II"])
    print(" ", out["process_IV"])

    print("\n=== 3b. Model A vs Model B (Binomial / Fermi-Dirac) Comparison ===")
    out["model_B"] = model_B_comparison(xi_p, F_p, t=1e6)
    print(" ", out["model_B"])

    print("\n=== 4. Finite-time O(t^{-1/4}) Skewness (single species k=n-1, u1=1.0) ===")
    out["skewness"] = finite_time_skewness(xi_p, F_p, u1=1.0)
    print(f"  ma={out['skewness']['check_ma']} sigma_j={out['skewness']['sigma_j']}")
    print(f"  sgn(Tdr0)={out['skewness']['sgn_Tdr0']}")
    print(f"  sigma_j*sgn(Tdr0)={out['skewness']['sigma_times_sgn_Tdr0']} (const={out['skewness']['is_constant_sign']}, alt={out['skewness']['is_alternating_sign']})")
    for r in out["skewness"]["rows"]:
        print(f"  t={r['t']:.3e}: const_skew*t^0.25={r['skew_const_times_t14']:+.6f} | alt_skew*t^0.25={r['skew_alt_times_t14']:+.6f}")

    print("\n=== 4b. Exact Fixed-Parity Im(psi) Check (no coin flip!) ===")
    out["signed_parity"] = signed_parity_check(xi_p, F_p, t=1e6)
    sp = out["signed_parity"]
    print(f"  Im(psi_I)/(-Re psi_I) in [{sp['im_over_neg_re_min']:+.5f}, {sp['im_over_neg_re_max']:+.5f}] (beta_eff in [{sp['beta_eff_min']:+.5f}, {sp['beta_eff_max']:+.5f}])")
    print(f"  max|P1_sym-P1_coin|={sp['max_diff_P1_sym_vs_coin']:.3e}, max|P2_sym-P2_coin|={sp['max_diff_P2_sym_vs_coin']:.3e}")
    for r in sp["process_II_single_species_skew"]:
        print(f"  P_II single-species t={r['t']:.3e}: O(1) skew={r['skew_O1']:+.6f}")

    print("\n=== 5. Kernel F(xi) Exponential Decay & Zeros ===")
    out["kernel"] = kernel_decay_and_zeros(s_g, Fh_g, xi_p, F_p)
    print("  zeros:", out["kernel"]["zeros"])
    print("  F samples:", out["kernel"]["F_samples"])
    # Also check exact edge slope -3 sqrt(pi) / (4 c_edge^2) and exact Gaussian slope -2 / c_II^2
    c_edge = ghd["golden"]["c_edge"]
    c_II = ghd["process_II_moments"]["sig_II"] * math.sqrt(2.0 / V0_G)
    C_plus = ghd["golden"]["C_plus"]
    # Verify exact C_plus against asymptotic Cauchy-Schlomilch quadrature at z=100, 1000
    yq = np.linspace(0.0, 2000.0, 40000)
    asy_chk = {}
    for z in [100.0, 1000.0]:
        eps = 2.0 * math.sqrt(z) / c_edge
        # Leading L_{4/3,0}(r) ~ r^{-7/3} / Gamma(-4/3)
        g_asy = float(2.0 * np.trapezoid(((yq ** 2 + eps ** 2) ** (-7.0 / 6.0)) / math.gamma(-4.0 / 3.0), yq))
        asy_chk[f"z={int(z)}"] = dict(G_I_asy_times_z23=g_asy * (z ** (2.0 / 3.0)), C_plus=C_plus)
    out["edge_slopes"] = dict(G_I_slope_0p=-3.0 * math.sqrt(math.pi) / (4.0 * c_edge ** 2),
                              G_III_slope_0p=-2.0 / (c_II ** 2), c_II=c_II, C_plus_check=asy_chk)
    print("  edge slopes at z=0+:", out["edge_slopes"])

    print("\n=== 6. Other Irrationals & Adaptive-Grid Large nu_r ===")
    out["other_irrationals"] = other_irrationals_and_large_nu()
    for name, dat in out["other_irrationals"]["irrationals"].items():
        invs = [round(r["levy_inv"], 4) for r in dat["rows"]]
        print(f"  {name:12s} (q={dat['q']:5d}): |dx0|*R^(3/4) = {invs}")
    for nb, dat in out["other_irrationals"]["large_nu"].items():
        vals = [(r["j"], r["n_j"], round(r["occ"], 4), round(r["levy_inv"], 4), f"{r['D_j_over_ya2']:.3e}") for r in dat["rows"]]
        print(f"  [2;1,1,{nb:>2s},1,1,2] (q={dat['q']}): {vals}")

    print("\n=== 7. TEBD Summary & Convergence ===")
    out["tebd"] = analyze_tebd()
    if "free_t16_max_abs_err" in out["tebd"]:
        print(f"  free_t16 max |TEBD - exact Bessel| = {out['tebd']['free_t16_max_abs_err']:.3e}")
    if "golden_sz_c256_vs_c128_max_diff" in out["tebd"]:
        print("  golden sz max |c256 - c128|:", out["tebd"]["golden_sz_c256_vs_c128_max_diff"])
    if "golden_sz_dt005_vs_dt01_max_diff" in out["tebd"]:
        print("  golden sz max |dt005 - dt01|:", out["tebd"]["golden_sz_dt005_vs_dt01_max_diff"])
    for k in ["sz_free_t16", "sz_golden_c256", "sz_q3_c128", "sz_q5_c128"]:
        if k in out["tebd"]:
            r16 = out["tebd"][k]["rows"][-1]
            print(f"  {k:16s} t={r16['t']:4.1f}: rms/t={r16['rms_over_t']:.5f} (Euler box={out['tebd'][k]['euler_box_rms_over_t']:.5f}), kurt={r16['kurt']:.4f}, te={r16['te']:.2e}, sum={r16['sum']:.8f}")

    with open("extras_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved extras_results.json")


if __name__ == "__main__":
    main()
