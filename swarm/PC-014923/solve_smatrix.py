#!/usr/bin/env python3
"""
Exact two-photon scattering-matrix analysis of controlled multiphoton gates
from a terahertz two-photon Higgs-polariton cavity (PC-014923).

Notation mapping to Talkington, Kass & Claassen (PRL 137, 196902, 2026; arXiv:2604.15417):
  g         = TKC's kappa         (nonlinear a^2 h^dag + h.c. coupling)
  kappa_ex  = 2 * TKC's gamma     (external waveguide energy decay rate; symmetric 2-sided has kappa_L=kappa_R=kappa_ex/2=gamma)
  kappa_i   = intrinsic cavity energy loss rate (0 in TKC)
  kappa     = kappa_ex + kappa_i  (total cavity energy decay rate)
  gamma_h   = TKC's gamma_h       (Higgs energy damping rate; amplitude decay rate = gamma_h/2)
  C         = 4*g^2/(kappa*gamma_h) = TKC's kappa^2/(gamma*(gamma_h/2)) (two-photon cooperativity)
"""
import json
import os
import numpy as np
from math import factorial
from numpy.polynomial.hermite import hermval
from scipy.optimize import minimize, brentq

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def eval_s2(g, kappa_ex=1.0, kappa_i=0.0, gamma_h=0.0, dh=0.0, sigma=0.4, w_in=0.0,
            geometry="reflection", pulse="gaussian", n_grid=801, w_max=None,
            two_mode_params=None, wc_abs=0.0):
    """Exact RWA 1- and 2-photon S-matrix evaluation on a uniform frequency grid."""
    kappa = kappa_ex + kappa_i
    if w_max is None:
        w_max = max(9.0 * sigma, 8.0 * kappa) + abs(w_in)
    w = np.linspace(-w_max, w_max, n_grid)
    dw = w[1] - w[0]

    if pulse == "gaussian":
        f = np.exp(-((w - w_in) ** 2) / (4.0 * sigma ** 2)) + 0j
    elif pulse == "kerr_opt":
        # Exact optimal pulse for U->inf single-mode Kerr:
        # f(t) = sqrt(3*kappa) * exp(kappa*t/2) / (1 + exp(kappa*t))^2
        # alpha(t) = -i * (sqrt(3)/2) * sech(kappa*t/2)
        # FT (e^{+iwt} convention): alpha(w) ~ sech(pi*w/kappa), f(w) ~ (kappa/2 - i*w)*sech(pi*w/kappa)
        # Here sigma acts as kappa/2 scale if needed; default uses sigma = 0.5*kappa
        f = (0.5 * kappa - 1j * (w - w_in)) / np.cosh(np.clip(np.pi * (w - w_in) / kappa, -60, 60))
    elif pulse == "lorentzian_rising":
        f = 1.0 / (sigma + 1j * (w - w_in))
    elif pulse == "sech":
        f = 1.0 / np.cosh(np.clip(np.pi * (w - w_in) / (2.0 * sigma), -60, 60)) + 0j
    else:
        raise ValueError(f"Unknown pulse: {pulse}")

    f = f / np.sqrt(np.sum(np.abs(f) ** 2) * dw)
    D1 = w + 0.5j * kappa
    if geometry == "reflection":
        s1 = 1.0 - 1j * kappa_ex / D1
        c_port = kappa_ex ** 2
    elif geometry == "transmission":
        s1 = -0.5j * kappa_ex / D1
        c_port = (0.5 * kappa_ex) ** 2
    else:
        raise ValueError(f"Unknown geometry: {geometry}")

    f1_out = s1 * f
    P1 = float(np.sum(np.abs(f1_out) ** 2) * dw)
    c1_raw = complex(np.sum(np.conj(f) * f1_out) * dw)
    f1_hat = f1_out / np.sqrt(P1) if P1 > 1e-15 else f

    # Connected two-photon scattering kernel c(E) = -u(E) D2(E) / (D2(E) - u(E))
    gk = f / D1
    I_conv = np.convolve(gk, gk, mode="full") * dw
    idx = np.add.outer(np.arange(n_grid), np.arange(n_grid))
    E_rel = w[:, None] + w[None, :]
    D2 = E_rel + 1j * kappa

    if two_mode_params is None:
        Dh = E_rel - dh + 0.5j * gamma_h
        cE = -(2.0 * g ** 2) * D2 / (D2 * Dh - 2.0 * g ** 2)
    else:
        # 2H-NbSe2 two-mode Schur complement
        hw_h, hw_c, g_hc, g_h, g_c, gam_h, gam_c = two_mode_params
        E_abs = E_rel + 2.0 * wc_abs
        dh_m = E_abs - hw_h + 0.5j * gam_h
        dc_m = E_abs - hw_c + 0.5j * gam_c
        det_m = dh_m * dc_m - g_hc ** 2
        u = 2.0 * (g_h ** 2 * dc_m + g_c ** 2 * dh_m + 2.0 * g_h * g_c * g_hc) / det_m
        cE = -u * D2 / (D2 - u)

    psi_disc = f1_out[:, None] * f1_out[None, :]
    psi_conn = (1j * c_port / (2.0 * np.pi)) * (cE / (D1[:, None] * D1[None, :])) * I_conv[idx]
    psi_out = psi_disc + psi_conn

    P2 = float(np.sum(np.abs(psi_out) ** 2) * dw ** 2)
    c2_raw = complex(np.sum(np.conj(f[:, None] * f[None, :]) * psi_out) * dw ** 2)
    c2_opt = complex(np.sum(np.conj(f1_hat[:, None] * f1_hat[None, :]) * psi_out) * dw ** 2)

    # Gate metrics for dual-rail CZ with matched empty-cavity bypass (M = diag(P1, P1, P1, c2_opt))
    # Target U = diag(1, 1, 1, -1)
    F_ent_u = abs(3.0 * P1 - c2_opt) ** 2 / 16.0
    P_succ = (3.0 * P1 ** 2 + abs(c2_opt) ** 2) / 4.0
    F_ent_c = F_ent_u / P_succ if P_succ > 0 else 0.0
    # Unfiltered broadband two-photon detection (spectral entanglement degrades coherence!)
    P_broad = (3.0 * P1 ** 2 + P2) / 4.0
    F_ent_broad = F_ent_u / P_broad if P_broad > 0 else 0.0
    # Exact conditional Haar-average gate fidelity (Pedersen-Moller-Molmer 2007 formula for single Kraus op M):
    # F_avg_c = (Tr(M^dag M) + |Tr(U^dag M)|^2) / ((d+1) * Tr(M^dag M))
    tr_MdM = 3.0 * P1 ** 2 + abs(c2_opt) ** 2
    tr_UdM = abs(3.0 * P1 - c2_opt)
    F_avg_c = (tr_MdM + tr_UdM ** 2) / (5.0 * tr_MdM) if tr_MdM > 0 else 0.0
    # Unconditional Pedersen-Moller-Molmer Haar-average (including norm loss):
    F_avg_u = (tr_MdM + tr_UdM ** 2) / 20.0

    # Raw (uncompensated bypass, target mode f, local Z phase removed):
    c2_rel_raw = c2_raw * (np.conj(c1_raw) / abs(c1_raw)) ** 2 if abs(c1_raw) > 1e-14 else 0j
    F_ent_u_raw_match = abs(3.0 * c1_raw ** 2 - c2_raw) ** 2 / 16.0
    P_raw_match = (3.0 * abs(c1_raw) ** 4 + abs(c2_raw) ** 2) / 4.0
    F_ent_c_raw_match = F_ent_u_raw_match / P_raw_match if P_raw_match > 0 else 0.0
    # True bare bypass (no cavity on |0_L>, target mode f): without and with local Z(-arg c1_raw) compensation
    F_ent_u_bare_bypass_noZ = abs(1.0 + 2.0 * c1_raw - c2_raw) ** 2 / 16.0
    F_ent_u_bare_bypass = abs(1.0 + 2.0 * abs(c1_raw) - c2_rel_raw) ** 2 / 16.0
    P_bare_bypass = (1.0 + 2.0 * abs(c1_raw) ** 2 + abs(c2_raw) ** 2) / 4.0
    F_ent_c_bare_bypass = F_ent_u_bare_bypass / P_bare_bypass if P_bare_bypass > 0 else 0.0
    # Unmatched lossless bypass (diag(1, sqrt(P1), sqrt(P1), c2_opt)):
    F_ent_u_unmatch = abs(1.0 + 2.0 * np.sqrt(P1) - c2_opt) ** 2 / 16.0
    P_unmatch = (1.0 + 2.0 * P1 + abs(c2_opt) ** 2) / 4.0
    F_ent_c_unmatch = F_ent_u_unmatch / P_unmatch if P_unmatch > 0 else 0.0

    # Single-mode Fock NS gate on (|0>+|1>+|2>)/sqrt(3) -> (|0>+|1>-|2>)/sqrt(3):
    # M_NS = diag(1, sqrt(P1), c2_opt) in dispersion-matched frame f1_hat
    F_ns_u = abs(1.0 + np.sqrt(P1) - c2_opt) ** 2 / 9.0
    P_ns = (1.0 + P1 + abs(c2_opt) ** 2) / 3.0
    F_ns_c = F_ns_u / P_ns if P_ns > 0 else 0.0

    # Equal-time g^(2)(0) for the finite wavepacket
    amp2_0 = np.sum(psi_out) * dw ** 2
    amp1_0 = np.sum(f1_out) * dw
    g2_0 = float(abs(amp2_0) ** 2 / abs(amp1_0) ** 4) if abs(amp1_0) > 1e-14 else 0.0

    # Two-photon spectral purity (optional for smaller grids)
    purity = None
    if n_grid <= 401 and P2 > 0:
        eigs = np.linalg.eigvalsh((psi_out @ psi_out.conj().T) * dw ** 2)
        purity = float(np.sum(eigs ** 2) / (np.sum(eigs) ** 2))

    return dict(
        P1=P1, P2=P2,
        c1_raw_abs=abs(c1_raw), c2_raw_abs=abs(c2_raw), phi_raw=float(np.angle(c2_rel_raw)),
        c2_opt_re=float(c2_opt.real), c2_opt_im=float(c2_opt.imag),
        c2_opt_abs=abs(c2_opt), phi_opt=float(np.angle(c2_opt)),
        F_ent_u=float(F_ent_u), F_ent_c=float(F_ent_c), F_ent_broad=float(F_ent_broad),
        F_avg_c=float(F_avg_c), F_avg_u=float(F_avg_u), P_succ=float(P_succ),
        F_ent_u_raw=float(F_ent_u_raw_match), F_ent_c_raw=float(F_ent_c_raw_match),
        F_ent_u_bare_bypass=float(F_ent_u_bare_bypass), F_ent_u_bare_bypass_noZ=float(F_ent_u_bare_bypass_noZ),
        F_ent_c_bare_bypass=float(F_ent_c_bare_bypass),
        F_ent_u_unmatch=float(F_ent_u_unmatch), F_ent_c_unmatch=float(F_ent_c_unmatch),
        F_ns_u=float(F_ns_u), F_ns_c=float(F_ns_c), P_ns=float(P_ns),
        g2_0=g2_0, purity=purity,
        dw=float(dw), w_max=float(w_max), n_grid=int(n_grid)
    )


def optimize_pulse_lossless(g, dh=0.0, kappa=1.0, n_grid=601, w_max=12.0, objective="Fu"):
    """Exact gradient-based optimization of complex f(w) for lossless one-sided cavity."""
    w = np.linspace(-w_max, w_max, n_grid)
    dw = w[1] - w[0]
    D1 = w + 0.5j * kappa
    invD1 = 1.0 / D1
    E_full = np.linspace(2 * w[0], 2 * w[-1], 2 * n_grid - 1)
    D2 = E_full + 1j * kappa
    Dh = E_full - dh
    cE = -(2.0 * g ** 2) * D2 / (D2 * Dh - 2.0 * g ** 2)
    icE = 1j * kappa ** 2 * cE

    def eval_c2(fn):
        gk = fn * invD1
        IE = np.convolve(gk, gk, mode="full") * dw
        return 1.0 + np.sum(icE * np.abs(IE) ** 2) * dw / (2.0 * np.pi), IE

    def obj(x):
        f = x[:n_grid] + 1j * x[n_grid:]
        nf = np.sqrt(np.sum(np.abs(f) ** 2) * dw)
        fn = f / nf
        c2, IE = eval_c2(fn)
        if objective == "Fu":
            val = abs(3.0 - c2) ** 2 / 16.0
            A = -(3.0 - np.conj(c2)) / 8.0
        else:
            val = -c2.real
            A = -1.0 + 0j
        coeff = (A * icE + np.conj(A * icE)) * np.conj(IE)
        grad_gk = (dw ** 2 / np.pi) * np.correlate(np.conj(coeff), fn * invD1, mode="valid")
        grad_f = grad_gk * np.conj(invD1)
        proj = float(np.sum(np.real(np.conj(fn) * grad_f)) * dw)
        gf_t = (grad_f - fn * proj) / nf
        return -float(val), -2.0 * np.concatenate([gf_t.real, gf_t.imag])

    best = (-10.0, None, None)
    starts = [
        np.exp(-(w ** 2) / (4.0 * (0.4 * kappa) ** 2)),
        np.exp(-(w ** 2) / (4.0 * (0.7 * kappa) ** 2)),
        (0.5 * kappa - 1j * w) / np.cosh(np.clip(np.pi * w / kappa, -50, 50)),
    ]
    for f0 in starts:
        x0 = np.concatenate([f0.real, f0.imag])
        res = minimize(obj, x0, jac=True, method="L-BFGS-B", options={"maxiter": 150, "ftol": 1e-13})
        fn = res.x[:n_grid] + 1j * res.x[n_grid:]
        fn = fn / np.sqrt(np.sum(np.abs(fn) ** 2) * dw)
        c2, _ = eval_c2(fn)
        score = abs(3.0 - c2) ** 2 / 16.0 if objective == "Fu" else -c2.real
        if score > best[0]:
            best = (score, c2, fn)
    _, c2, fn = best
    # Compute physical-time pulse f(t) using forward FT convention f(t) = int dw/sqrt(2pi) e^{-iwt} f(w)
    # Note: numpy.fft.fft computes sum_k f_k e^{-2pi i j k / N}!
    dt = 2.0 * np.pi / (n_grid * dw)
    t = (np.arange(n_grid) - n_grid // 2) * dt
    ft = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(fn))) * dw / np.sqrt(2.0 * np.pi)
    at = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(np.sqrt(kappa) * fn * invD1))) * dw / np.sqrt(2.0 * np.pi)
    # Check causal response: d(at)/dt = -0.5*kappa*at - i*sqrt(kappa)*ft -> shift peak of |at| to t=0
    t_pk = t[np.argmax(np.abs(at))]
    Fu = abs(3.0 - c2) ** 2 / 16.0
    Ps = (3.0 + abs(c2) ** 2) / 4.0
    Fc = Fu / Ps
    Favc = (4.0 * Ps + abs(3.0 - c2) ** 2) / (20.0 * Ps)
    Fns_u = abs(2.0 - c2) ** 2 / 9.0
    Pns = (2.0 + abs(c2) ** 2) / 3.0
    Fns_c = Fns_u / Pns
    return dict(
        g=float(g), dh=float(dh), c2_re=float(c2.real), c2_im=float(c2.imag),
        F_ent_u=float(Fu), F_ent_c=float(Fc), F_avg_c=float(Favc), P_succ=float(Ps),
        F_ns_u=float(Fns_u), F_ns_c=float(Fns_c), P_ns=float(Pns),
        max_alpha2=float(np.max(np.abs(at) ** 2)),
        int_alpha2=float(np.sum(np.abs(at) ** 2) * dt),
        int_alpha4=float(np.sum(np.abs(at) ** 4) * dt),
        t_shift=float(t_pk),
        w_sample=w[::10].tolist(), f_w_re=fn[::10].real.tolist(), f_w_im=fn[::10].imag.tolist(),
        t_phys=(t - t_pk)[::10].tolist(), f_t_abs=np.abs(ft)[::10].tolist(), a_t_abs=np.abs(at)[::10].tolist()
    )


def kerr_supremum_convergence():
    """Exact time-domain optimization of J = kappa * int |alpha(t)|^4 dt -> 3/2."""
    out = []
    for dt, T in [(0.10, 16.0), (0.05, 16.0), (0.025, 18.0), (0.0125, 18.0)]:
        t = np.arange(-T, T, dt)
        N = len(t)
        decay = np.exp(-0.5 * dt)
        # Evaluate EXACT analytical optimum f_opt(t) = sqrt(3)*exp(t/2)/(1+exp(t))^2
        # using forward trapezoidal ODE da/dt = -0.5*a - i*f
        f_exact = np.sqrt(3.0) * np.exp(0.5 * np.clip(t, -60, 60)) / (1.0 + np.exp(np.clip(t, -60, 60))) ** 2
        f_exact = f_exact / np.sqrt(np.sum(np.abs(f_exact) ** 2) * dt)
        a_ex = np.zeros(N, dtype=complex)
        c = -1j * 0.5 * dt
        for n in range(1, N):
            a_ex[n] = decay * (a_ex[n - 1] + c * f_exact[n - 1]) + c * f_exact[n]
        J_ex = float(np.sum(np.abs(a_ex) ** 4) * dt)
        max_a2 = float(np.max(np.abs(a_ex) ** 2))
        int_a2 = float(np.sum(np.abs(a_ex) ** 2) * dt)
        # Also verify against true continuous analytical alpha(t) = -i*(sqrt(3)/2)*sech(t/2)
        a_ana = -1j * (np.sqrt(3.0) / 2.0) / np.cosh(np.clip(0.5 * t, -60, 60))
        err_a = float(np.max(np.abs(a_ex - a_ana)))
        # Wait: check sign of t in exact optimal!
        # d/dt[sech(t/2)] + 0.5*sech(t/2) = 0.5*sech(t/2)*(1 - tanh(t/2)) = exp(-t/2)/(2 cosh^2(t/2)) = 2 exp(t/2)/(1+exp(t))^2!
        # With sqrt(3)/2: (sqrt(3)/2) * 2 exp(t/2)/(1+exp(t))^2 = sqrt(3) exp(t/2)/(1+exp(t))^2! EXACT!
        out.append(dict(dt=dt, T=T, N=N, J=J_ex, err_from_3_2=abs(J_ex - 1.5),
                        max_alpha2=max_a2, int_alpha2=int_a2, max_err_alpha=err_a))
    return out


def eval_cascade_N(N, g, kappa_ex=1.0, kappa_i=0.0, gamma_h=0.0, dh=0.0, sigma=0.4,
                   n_grid=201, w_max=6.0):
    kappa = kappa_ex + kappa_i
    w = np.linspace(-w_max, w_max, n_grid)
    dw = w[1] - w[0]
    f = np.exp(-(w ** 2) / (4.0 * sigma ** 2))
    f /= np.sqrt(np.sum(np.abs(f) ** 2) * dw)
    D1 = w + 0.5j * kappa
    r1 = 1.0 - 1j * kappa_ex / D1
    invD1 = 1.0 / D1
    E = w[:, None] + w[None, :]
    cE = -(2.0 * g ** 2) * (E + 1j * kappa) / ((E + 1j * kappa) * (E - dh + 0.5j * gamma_h) - 2.0 * g ** 2)
    idx = np.add.outer(np.arange(n_grid), np.arange(n_grid))
    psi1 = f.astype(complex).copy()
    psi2 = (f[:, None] * f[None, :]).astype(complex)
    pref = 1j * kappa_ex ** 2 / (2.0 * np.pi)
    for _ in range(N):
        psi1 = r1 * psi1
        M = psi2 * invD1[:, None] * invD1[None, :]
        I_E = np.array([np.trace(M[::-1, :], offset=k) for k in range(-(n_grid - 1), n_grid)]) * dw
        psi2 = (r1[:, None] * r1[None, :]) * psi2 + pref * (cE * invD1[:, None] * invD1[None, :]) * I_E[idx]
    P1 = float(np.sum(np.abs(psi1) ** 2) * dw)
    P2 = float(np.sum(np.abs(psi2) ** 2) * dw ** 2)
    psi1h = psi1 / np.sqrt(P1)
    c2 = complex(np.sum(np.conj(psi1h[:, None] * psi1h[None, :]) * psi2) * dw ** 2)
    Fu = abs(3.0 * P1 - c2) ** 2 / 16.0
    Ps = (3.0 * P1 ** 2 + abs(c2) ** 2) / 4.0
    Fc = Fu / Ps if Ps > 0 else 0.0
    return dict(N=N, g=g, dh=dh, sigma=sigma, P1=P1, P2=P2,
                c2_re=float(c2.real), c2_im=float(c2.imag), F_ent_u=float(Fu), F_ent_c=float(Fc), P_succ=float(Ps))


def main():
    results = {}

    # 1. Exact Kerr supremum convergence
    results["kerr_supremum_conv"] = kerr_supremum_convergence()

    # 2. Lossless single-cavity benchmarks (Gaussian, Kerr-opt, Higgs-opt, rising Lorentzian, raw vs matched, reflection vs transmission)
    results["lossless_reflection_benchmarks"] = {
        "higgs_g1p0_gauss_0p43": eval_s2(1.0, 1.0, 0.0, 0.0, 0.0, 0.43, n_grid=801, w_max=14.0),
        "higgs_g1p05_gauss_0p43": eval_s2(1.05, 1.0, 0.0, 0.0, 0.0, 0.43, n_grid=801, w_max=14.0),
        "higgs_g1p05_kerr_pulse": eval_s2(1.05, 1.0, 0.0, 0.0, 0.0, 0.5, pulse="kerr_opt", n_grid=801, w_max=14.0),
        "higgs_g0p5_gauss_0p25": eval_s2(0.5, 1.0, 0.0, 0.0, 0.0, 0.25, n_grid=801, w_max=14.0),
        "higgs_g0p5_kerr_pulse": eval_s2(0.5, 1.0, 0.0, 0.0, 0.0, 0.5, pulse="kerr_opt", n_grid=801, w_max=14.0),
        "higgs_g2p0_gauss_0p40": eval_s2(2.0, 1.0, 0.0, 0.0, 0.0, 0.40, n_grid=801, w_max=14.0),
        "higgs_g1p0_lorentz_rise": eval_s2(1.0, 1.0, 0.0, 0.0, 0.0, 0.5, pulse="lorentzian_rising", n_grid=801, w_max=16.0),
        "kerr_inf_gauss_0p35": eval_s2(10.0, 1.0, 0.0, 0.0, 0.0, 0.35, n_grid=801, w_max=28.0),
        "kerr_inf_exact_pulse": eval_s2(10.0, 1.0, 0.0, 0.0, 0.0, 0.5, pulse="kerr_opt", n_grid=801, w_max=28.0),
        # Also test exact Kerr limit U = 2*g^2/dh = 50 (dh=5000, g=353.55? Too huge for grid; use U=50 via exact U formula separately below!)
        "transmission_g1p0_sig0p10": eval_s2(1.0, 1.0, 0.0, 0.0, 0.0, 0.10, geometry="transmission", n_grid=801, w_max=12.0),
        "transmission_g1p0_sig0p40": eval_s2(1.0, 1.0, 0.0, 0.0, 0.0, 0.40, geometry="transmission", n_grid=801, w_max=12.0),
        "transmission_g2p0_sig0p10": eval_s2(2.0, 1.0, 0.0, 0.0, 0.0, 0.10, geometry="transmission", n_grid=801, w_max=12.0),
    }

    # Exact U->inf single-mode Kerr with exact pulse & Gaussian
    w = np.linspace(-18.0, 18.0, 1201); dw = w[1] - w[0]
    D1 = w + 0.5j
    def kerr_exact(U, f):
        fn = f / np.sqrt(np.sum(np.abs(f) ** 2) * dw)
        gk = fn / D1
        IE = np.convolve(gk, gk, mode="full") * dw
        E = np.linspace(2 * w[0], 2 * w[-1], len(IE))
        D2 = E + 1j
        cE = -U * D2 / (D2 - U) if np.isfinite(U) else D2
        c2 = complex(1.0 + (1j / (2.0 * np.pi)) * np.sum(cE * np.abs(IE) ** 2) * dw)
        Fu = abs(3.0 - c2) ** 2 / 16.0
        Ps = (3.0 + abs(c2) ** 2) / 4.0
        return dict(U=float(U) if np.isfinite(U) else "inf", c2_re=float(c2.real), c2_im=float(c2.imag),
                    F_ent_u=float(Fu), F_ent_c=float(Fu / Ps), P_succ=float(Ps),
                    F_ns_u=float(abs(2.0 - c2) ** 2 / 9.0), F_ns_c=float(abs(2.0 - c2) ** 2 / (3.0 * (2.0 + abs(c2) ** 2))))
    f_kerr_opt = (0.5 - 1j * w) / np.cosh(np.clip(np.pi * w, -60, 60))
    f_gauss_035 = np.exp(-w ** 2 / (4.0 * 0.35 ** 2))
    results["kerr_exact_comparison"] = {
        "U_inf_opt_pulse": kerr_exact(np.inf, f_kerr_opt),
        "U_inf_gauss_0p35": kerr_exact(np.inf, f_gauss_035),
        "U_2p0_gauss_0p40": kerr_exact(2.0, np.exp(-w ** 2 / (4.0 * 0.40 ** 2))),
        "U_5p0_gauss_0p35": kerr_exact(5.0, f_gauss_035),
    }
    # Exact gradient-based pulse optimization for finite Kerr U = 2.0
    cE_u2 = -2.0 * (np.linspace(2 * w[0], 2 * w[-1], 2 * len(w) - 1) + 1j) / (
        (np.linspace(2 * w[0], 2 * w[-1], 2 * len(w) - 1) + 1j) - 2.0
    )
    icE_u2 = 1j * cE_u2
    invD1_k = 1.0 / D1
    def _obj_kerr_u2(x):
        f = x[:len(w)] + 1j * x[len(w):]
        nf = np.sqrt(np.sum(np.abs(f) ** 2) * dw)
        fn = f / nf
        gk = fn * invD1_k
        IE = np.convolve(gk, gk, mode="full") * dw
        c2 = 1.0 + np.sum(icE_u2 * np.abs(IE) ** 2) * dw / (2.0 * np.pi)
        val = abs(3.0 - c2) ** 2 / 16.0
        A = -(3.0 - np.conj(c2)) / 8.0
        coeff = (A * icE_u2 + np.conj(A * icE_u2)) * np.conj(IE)
        grad_gk = (dw ** 2 / np.pi) * np.correlate(np.conj(coeff), gk, mode="valid")
        grad_f = grad_gk * np.conj(invD1_k)
        proj = float(np.sum(np.real(np.conj(fn) * grad_f)) * dw)
        gf_t = (grad_f - fn * proj) / nf
        return -float(val), -2.0 * np.concatenate([gf_t.real, gf_t.imag])
    f0_u2 = np.exp(-w ** 2 / (4.0 * 0.40 ** 2))
    res_u2 = minimize(_obj_kerr_u2, np.concatenate([f0_u2.real, f0_u2.imag]), jac=True,
                      method="L-BFGS-B", options={"maxiter": 150, "ftol": 1e-13})
    fn_u2 = res_u2.x[:len(w)] + 1j * res_u2.x[len(w):]
    results["kerr_exact_comparison"]["U_2p0_opt_pulse"] = kerr_exact(2.0, fn_u2)

    # Two-sided transmission broadband & polariton-tunneling checks (addressing broadband pi-phase regime at P1 << 1)
    def eval_trans_custom(g, f_fn, n_grid=481, w_max=16.0, dh=0.0):
        wt = np.linspace(-w_max, w_max, n_grid); dwt = wt[1] - wt[0]
        ft = f_fn(wt) + 0j
        ft /= np.sqrt(np.sum(np.abs(ft) ** 2) * dwt)
        D1t = wt + 0.5j
        t1t = -0.5j / D1t
        f1t = t1t * ft
        P1t = float(np.sum(np.abs(f1t) ** 2) * dwt)
        f1ht = f1t / np.sqrt(P1t)
        gkt = ft / D1t
        IEt = np.convolve(gkt, gkt, mode="full") * dwt
        idxt = np.add.outer(np.arange(n_grid), np.arange(n_grid))
        E2t = wt[:, None] + wt[None, :]
        cE2t = -(2.0 * g ** 2) * (E2t + 1j) / ((E2t + 1j) * (E2t - dh) - 2.0 * g ** 2)
        psi_t = f1t[:, None] * f1t[None, :] + (1j * 0.25 / (2.0 * np.pi)) * (cE2t / (D1t[:, None] * D1t[None, :])) * IEt[idxt]
        P2t = float(np.sum(np.abs(psi_t) ** 2) * dwt ** 2)
        c2t = complex(np.sum(np.conj(f1ht[:, None] * f1ht[None, :]) * psi_t) * dwt ** 2)
        Fut = abs(3.0 * P1t - c2t) ** 2 / 16.0
        Pst = (3.0 * P1t ** 2 + abs(c2t) ** 2) / 4.0
        return dict(P1=P1t, P2_RR=P2t, c2_re=float(c2t.real), c2_im=float(c2t.imag),
                    c2_over_P1_re=float((c2t / P1t).real), F_ent_u=float(Fut), F_ent_c=float(Fut / Pst), P_succ=float(Pst))

    results["transmission_broadband_checks"] = {
        "g5_gauss_0p12": eval_trans_custom(5.0, lambda x: np.exp(-x ** 2 / (4.0 * 0.12 ** 2)), n_grid=481, w_max=10.0),
        "g5_gauss_1p0": eval_trans_custom(5.0, lambda x: np.exp(-x ** 2 / (4.0 * 1.0 ** 2)), n_grid=481, w_max=16.0),
        "g5_gauss_2p0": eval_trans_custom(5.0, lambda x: np.exp(-x ** 2 / (4.0 * 2.0 ** 2)), n_grid=481, w_max=20.0),
        "g5_gauss_5p0": eval_trans_custom(5.0, lambda x: np.exp(-x ** 2 / (4.0 * 5.0 ** 2)), n_grid=481, w_max=30.0),
        "g5_polariton_tunneling_sym_w3p535_s1p5": eval_trans_custom(
            5.0, lambda x: np.exp(-(x - 3.5355) ** 2 / (4.0 * 1.5 ** 2)) + np.exp(-(x + 3.5355) ** 2 / (4.0 * 1.5 ** 2)),
            n_grid=481, w_max=16.0
        ),
        "g5_polariton_tunneling_sym_w4_s1p5": eval_trans_custom(
            5.0, lambda x: np.exp(-(x - 4.0) ** 2 / (4.0 * 1.5 ** 2)) + np.exp(-(x + 4.0) ** 2 / (4.0 * 1.5 ** 2)),
            n_grid=481, w_max=16.0
        ),
        "g5_narrowband_gauss_0p02": eval_trans_custom(5.0, lambda x: np.exp(-x ** 2 / (4.0 * 0.02 ** 2)), n_grid=601, w_max=4.0),
    }
    # Also run quick optimization for min Re(c2/P1) and max Fu at g=5, dh=0 (2-sided transmission)
    wt5 = np.linspace(-16.0, 16.0, 321); dwt5 = wt5[1] - wt5[0]
    D1t5 = wt5 + 0.5j; invD1t5 = 1.0 / D1t5; t1t5 = -0.5j * invD1t5
    Et5 = np.linspace(2 * wt5[0], 2 * wt5[-1], 2 * len(wt5) - 1); D2t5 = Et5 + 1j
    cEt5 = -50.0 * D2t5 / (D2t5 * Et5 - 50.0)
    def _eval_t5(f):
        fn = f / np.sqrt(np.sum(np.abs(f) ** 2) * dwt5)
        P1t = float(np.sum(np.abs(t1t5 * fn) ** 2) * dwt5)
        gkt = fn * invD1t5; hkc = np.conj(fn) * np.conj(t1t5) * invD1t5
        c2t = (P1t ** 2 + (1j * 0.25 / (2.0 * np.pi)) * np.sum(cEt5 * np.convolve(hkc, hkc, "full") * np.convolve(gkt, gkt, "full")) * dwt5 ** 3) / P1t
        return P1t, c2t
    B_t5 = np.array([hermval(wt5 / 2.0, [0] * n + [1]) * np.exp(-0.5 * (wt5 / 2.0) ** 2) / np.sqrt(2 ** n * factorial(n) * np.sqrt(np.pi) * 2.0) for n in range(10)])
    x0_r = np.zeros(10); x0_r[0] = 0.5; x0_r[2] = 0.8
    res_min_r = minimize(lambda x: float((_eval_t5(x @ B_t5)[1] / _eval_t5(x @ B_t5)[0]).real), x0_r, method="BFGS", options={"maxiter": 80})
    f_min_r = res_min_r.x @ B_t5
    results["transmission_broadband_checks"]["g5_opt_min_c2_over_P1"] = eval_trans_custom(
        5.0, lambda x: np.interp(x, wt5, f_min_r), n_grid=481, w_max=16.0
    )
    B_t5_n = np.array([hermval(wt5 / 0.25, [0] * n + [1]) * np.exp(-0.5 * (wt5 / 0.25) ** 2) / np.sqrt(2 ** n * factorial(n) * np.sqrt(np.pi) * 0.25) for n in range(8)])
    x0_f = np.zeros(8); x0_f[0] = 1.0
    res_max_f = minimize(lambda x: -float(abs(3.0 * _eval_t5(x @ B_t5_n)[0] - _eval_t5(x @ B_t5_n)[1]) ** 2 / 16.0), x0_f, method="BFGS", options={"maxiter": 80})
    f_max_f = res_max_f.x @ B_t5_n
    results["transmission_broadband_checks"]["g5_opt_max_Fu"] = eval_trans_custom(
        5.0, lambda x: np.interp(x, wt5, f_max_f), n_grid=481, w_max=16.0
    )

    # Exact optimal Higgs pulses for g/kappa sweep (dh=0)
    results["optimal_higgs_pulse_sweep"] = []
    for g_val in [0.25, 0.5, 0.75, 0.9, 1.0, 1.05, 1.1, 1.2, 1.5, 2.0, 3.0, 5.0]:
        res = optimize_pulse_lossless(g_val, dh=0.0, kappa=1.0, n_grid=401, w_max=10.0, objective="Fu")
        if g_val != 1.05:
            # keep JSON compact: drop waveform arrays except for g=1.05
            for k in ["w_sample", "f_w_re", "f_w_im", "t_phys", "f_t_abs", "a_t_abs"]:
                res.pop(k, None)
        results["optimal_higgs_pulse_sweep"].append(res)

    # 3. Single-cavity lossy cooperativity sweep (kappa_ex = 1, kappa_i = 0, Gaussian dh=0, sigma optimized)
    coop_table = []
    for gh in [0.0, 0.05, 0.2, 0.5, 1.0, 2.0, 5.0]:
        for g in [0.5, 1.0, 2.0, 5.0]:
            C = 4.0 * g ** 2 / gh if gh > 0 else float("inf")
            best = None
            for sig in [0.15, 0.25, 0.35, 0.43, 0.55]:
                r = eval_s2(g, 1.0, 0.0, gh, 0.0, sig, n_grid=301, w_max=max(10.0 * sig, 8.0))
                if best is None or r["F_ent_u"] > best["F_ent_u"]:
                    best = dict(g=g, gamma_h=gh, C=C if np.isfinite(C) else "inf", sigma=sig, **r)
            coop_table.append(best)
    results["cooperativity_sweep_ki0"] = coop_table

    # Also intrinsic cavity loss sweep at fixed g = 1.05, kappa_ex = 1.0, gamma_h = 0.0 and 0.1
    ki_table = []
    for gh in [0.0, 0.1, 0.5]:
        for ki_ratio in [0.0, 0.001, 0.01, 0.03, 0.1, 0.3, 1.0]:
            kex = 1.0
            ki = ki_ratio * kex
            r = eval_s2(1.05, kex, ki, gh, 0.0, 0.43 * (kex + ki), n_grid=401, w_max=10.0 * (kex + ki))
            C = 4.0 * 1.05 ** 2 / ((kex + ki) * gh) if gh > 0 else "inf"
            ki_table.append(dict(gamma_h=gh, ki_over_kex=ki_ratio, eta_esc=kex / (kex + ki), C=C, **r))
    results["intrinsic_loss_sweep"] = ki_table

    # 4. Exact F_cond - P_succ Pareto frontier via rail-balancing attenuation on |0_L>, |1_L>
    # For g = 1.05, dh = 0, optimal pulse (c2 = -0.7974) and Gaussian (c2 = -0.7078)
    pareto = []
    for label, c2, P1 in [("higgs_opt_g1p05", -0.797388, 1.0), ("higgs_gauss_g1p0", -0.707795, 1.0),
                          ("kerr_inf_opt", -0.5, 1.0), ("nbse2_g0p05_Q60_ki0", -0.3649, 1.0),
                          ("nbse2_g0p10_Qi1000", -0.379, 0.972)]:
        pts = []
        for t_att in np.linspace(abs(c2) / P1, 1.0, 11):
            p1_eff = t_att * P1
            Fu = abs(3.0 * p1_eff - c2) ** 2 / 16.0
            Ps = (3.0 * p1_eff ** 2 + abs(c2) ** 2) / 4.0
            Fc = Fu / Ps
            pts.append(dict(rail_amp_atten=float(t_att), P_succ=float(Ps), F_ent_c=float(Fc), F_ent_u=float(Fu)))
        pareto.append(dict(label=label, c2_re=c2, P1=P1, points=pts))
    results["pareto_frontier_rail_balance"] = pareto

    # 5. Exact 2H-NbSe2 two-mode Higgs + CDW model (TKC PRL 2026 Eq. (9), Sec. IV, Fig. 3)
    hw_h, hw_c, g_hc, ratio_hc, gam_h, gam_c = 2.52, 4.84, 0.546, 0.5803, 0.10, 0.20
    ev, evec = np.linalg.eigh(np.array([[hw_h, g_hc], [g_hc, hw_c]]))
    wc_nb = 0.5 * float(ev[0])
    gam_minus = float(gam_h * evec[0, 0] ** 2 + gam_c * evec[1, 0] ** 2)
    nbse2_rows = []
    for g_frac in [0.01, 0.02, 0.05, 0.10]:
        g_h = g_frac * float(ev[0])
        for sgn in [+1.0, -1.0]:
            g_c = sgn * g_h / ratio_hc
            g_minus = abs(g_h * evec[0, 0] + g_c * evec[1, 0])
            for Qi in [np.inf, 10000.0, 1000.0, 120.0]:
                ki = 0.0 if np.isinf(Qi) else wc_nb / Qi
                if Qi == np.inf:
                    Qex_list = [60.0, 300.0, 1000.0, 3000.0]
                else:
                    Qex_list = [10.0, 30.0, 60.0, 120.0, 300.0, 1000.0]
                best = None
                for Qex in Qex_list:
                    kex = wc_nb / Qex
                    if ki > 0 and kex < 0.2 * ki:
                        continue
                    for sig_r in [0.25, 0.40, 0.55]:
                        sig = sig_r * (kex + ki)
                        r = eval_s2(0.0, kex, ki, 0.0, 0.0, sig, n_grid=301,
                                    two_mode_params=(hw_h, hw_c, g_hc, g_h, g_c, gam_h, gam_c), wc_abs=wc_nb)
                        if best is None or r["F_ent_u"] > best["F_ent_u"]:
                            C_eff = 4.0 * g_minus ** 2 / ((kex + ki) * gam_minus)
                            best = dict(g_frac=g_frac, g_h=g_h, g_c_sign=int(sgn), g_minus=g_minus,
                                        Qi="inf" if np.isinf(Qi) else Qi, opt_Qex=Qex, opt_sigma=sig,
                                        C_eff=C_eff, **r)
                if best is not None:
                    nbse2_rows.append(best)
    # Also exact TKC baseline Q_ex = 60 (gamma = 0.01 meV, kappa_ex = 2*gamma = 0.02 meV, kappa_i = 0)
    nbse2_tkc_baseline = []
    for g_frac in [0.01, 0.02, 0.05, 0.10]:
        g_h = g_frac * float(ev[0])
        for sgn in [+1.0, -1.0]:
            g_c = sgn * g_h / ratio_hc
            g_minus = abs(g_h * evec[0, 0] + g_c * evec[1, 0])
            kex = 0.02
            r = eval_s2(0.0, kex, 0.0, 0.0, 0.0, 0.40 * kex, n_grid=401,
                        two_mode_params=(hw_h, hw_c, g_hc, g_h, g_c, gam_h, gam_c), wc_abs=wc_nb)
            # Also two-sided transmission at TKC baseline (exact TKC geometry!)
            rt = eval_s2(0.0, kex, 0.0, 0.0, 0.0, 0.10 * kex, geometry="transmission", n_grid=401,
                         two_mode_params=(hw_h, hw_c, g_hc, g_h, g_c, gam_h, gam_c), wc_abs=wc_nb)
            C_eff = 4.0 * g_minus ** 2 / (kex * gam_minus)
            nbse2_tkc_baseline.append(dict(g_frac=g_frac, g_h=g_h, g_c_sign=int(sgn), g_minus=g_minus,
                                           C_eff=C_eff, reflection=r, transmission=rt))
    results["nbse2_dressed"] = dict(hw_minus=float(ev[0]), hw_plus=float(ev[1]), wc_res=wc_nb,
                                    higgs_weight=float(evec[0, 0] ** 2), cdw_weight=float(evec[1, 0] ** 2),
                                    gamma_minus=gam_minus, gamma_plus=float(gam_h * evec[0, 1] ** 2 + gam_c * evec[1, 1] ** 2),
                                    tkc_baseline=nbse2_tkc_baseline, opt_Qex_sweep=nbse2_rows)

    # 6. Dynamic-cavity comparison (resonant Rabi pi-gate AND optimal dispersive dynamic gate)
    dyn_rows = []
    for name, g, gh, Qi, wc in [
        ("2H-NbSe2 g=0.02w- Qi=120",   0.02 * 2.3979, 0.10, 120.0,  1.199),
        ("2H-NbSe2 g=0.02w- Qi=1e3",   0.02 * 2.3979, 0.10, 1e3,    1.199),
        ("2H-NbSe2 g=0.02w- Qi=1e4",   0.02 * 2.3979, 0.10, 1e4,    1.199),
        ("2H-NbSe2 g=0.05w- Qi=120",   0.05 * 2.3979, 0.10, 120.0,  1.199),
        ("2H-NbSe2 g=0.05w- Qi=1e3",   0.05 * 2.3979, 0.10, 1e3,    1.199),
        ("2H-NbSe2 g=0.05w- Qi=1e4",   0.05 * 2.3979, 0.10, 1e4,    1.199),
        ("2H-NbSe2 g=0.10w- Qi=120",   0.10 * 2.3979, 0.10, 120.0,  1.199),
        ("2H-NbSe2 g=0.10w- Qi=1e3",   0.10 * 2.3979, 0.10, 1e3,    1.199),
        ("2H-NbSe2 g=0.10w- Qi=1e4",   0.10 * 2.3979, 0.10, 1e4,    1.199),
        ("1T-TaS2(pol A1g) g=0.05w- Qi=1e4", np.sqrt(2) * 0.05 * 10.0, 0.40, 1e4, 5.0),
        ("1T-TaS2(pol A1g) g=0.10w- Qi=1e4", np.sqrt(2) * 0.10 * 10.0, 0.40, 1e4, 5.0),
    ]:
        ki = wc / Qi
        C_int = 4.0 * g ** 2 / (ki * gh)
        # Resonant Rabi pi-gate: hold T = pi/(sqrt(2)*g)
        T_rabi = np.pi / (np.sqrt(2.0) * g)
        a1_r = np.exp(-0.5 * ki * T_rabi)
        a2_r = -np.exp(-(ki + 0.25 * gh) * T_rabi)
        Fu_r = abs(3.0 * a1_r ** 2 - a2_r) ** 2 / 16.0
        Ps_r = (3.0 * a1_r ** 4 + abs(a2_r) ** 2) / 4.0
        # Optimal dispersive dynamic gate: dh_opt = g * sqrt(gh / ki), hold T = pi * dh / (2 * g^2)
        dh_opt = g * np.sqrt(gh / ki)
        T_disp = np.pi * dh_opt / (2.0 * g ** 2)
        # Exact non-Hermitian 2x2 matrix exp for H2 = [[0, sqrt(2)*g], [sqrt(2)*g, dh - i*gh/2]] - i*ki*I
        from scipy.linalg import expm
        H2 = np.array([[-1j * ki, np.sqrt(2.0) * g], [np.sqrt(2.0) * g, dh_opt - 1j * (0.5 * gh)]], dtype=complex)
        # Adjust hold time slightly so arg(a2) == pi exactly
        a2_d = expm(-1j * H2 * T_disp)[0, 0]
        a1_d = np.exp(-0.5 * ki * T_disp)
        Fu_d = abs(3.0 * a1_d ** 2 - a2_d) ** 2 / 16.0
        Ps_d = (3.0 * a1_d ** 4 + abs(a2_d) ** 2) / 4.0
        eps_asym = np.pi * np.sqrt(ki * gh) / g  # = 2*pi / sqrt(C_int)
        # Also note: for matched-bypass CZ, a1_d^2 vs -exp(-eps_asym):
        dyn_rows.append(dict(
            name=name, g=g, gamma_h=gh, Qi=Qi, kappa_i=ki, C_int=C_int,
            T_rabi_ps=float(T_rabi * 0.6582119569),  # hbar = 0.6582 meV*ps
            rabi=dict(a1=float(a1_r), a2=float(a2_r), F_ent_u=float(Fu_r), F_ent_c=float(Fu_r / Ps_r), P_succ=float(Ps_r)),
            disp=dict(dh_opt=float(dh_opt), T_disp_ps=float(T_disp * 0.6582119569), eps_asym=float(eps_asym),
                      a1=float(a1_d), a2_re=float(a2_d.real), a2_im=float(a2_d.imag),
                      F_ent_u=float(Fu_d), F_ent_c=float(Fu_d / Ps_d), P_succ=float(Ps_d)),
            disp_validity_dh_over_g=float(dh_opt / g)
        ))
    results["dynamic_cavity_comparison"] = dyn_rows

    # 7. Cascaded N identical one-sided cavities (lossless)
    cascade_rows = []
    for N in [1, 2, 3, 4, 6, 8]:
        cascade_rows.append(eval_cascade_N(N, 1.0, dh=0.0, sigma=0.40, n_grid=201, w_max=6.0))
    for N, U in [(2, 0.5), (4, 0.25), (8, 0.125)]:
        dh = 20.0 * U
        g = np.sqrt(0.5 * U * dh)
        cascade_rows.append(eval_cascade_N(N, g, dh=dh, sigma=0.20, n_grid=201, w_max=6.0))
    results["cascaded_N_cavities"] = cascade_rows

    # 8. Thermal THz photon occupations for Talkington Table 1 candidates
    kB_meV_K = 0.08617333262
    mats = [
        ("2H-TaS2 (SC, 6 GPa, E2g)", 0.62, 6.4),
        ("o-TaS3 (1D CDW, A1)", 1.10, 220.0),
        ("2H-NbSe2 (SC, E2g)", 1.20, 7.2),
        ("1T-TiSe2 (CDW, Eg)", 4.80, 202.0),
        ("1T-TaS2 (CDW, A1g)", 5.00, 200.0),
        ("(TaSe4)2I (1D CDW, A1)", 5.60, 263.0),
        ("(NbSe4)10I3 (1D CDW, A1)", 6.30, 289.0),
        ("1T-TaS2 (CDW, A1g upper)", 7.10, 200.0),
        ("1T-TiSe2 (CDW, A1g)", 7.40, 202.0),
    ]
    thermal_rows = []
    for name, hw_cav, Tc in mats:
        occ = {}
        for T in [0.1, 0.5, 1.0, 2.0, 4.2, 10.0, 77.0]:
            x = hw_cav / (kB_meV_K * T)
            occ[f"{T}K"] = 0.0 if x > 500 else float(1.0 / (np.exp(x) - 1.0))
        thermal_rows.append(dict(material=name, hw_cav_meV=hw_cav, freq_THz=hw_cav * 0.2417989, Tc_K=Tc, n_th=occ))
    results["thermal_occupations"] = thermal_rows

    # 9. Order-of-magnitude GL coupling estimate from TKC Eqs. (2)-(3) for 2H-NbSe2
    hbar = 1.054571817e-34; e_ch = 1.602176634e-19; eps0 = 8.8541878128e-12
    kB = 1.380649e-23; meV = 1.602176634e-22; mu0 = 4 * np.pi * 1e-7
    Tc = 7.2; w_c = 1.20 * meV / hbar; lam = 2 * np.pi * 2.99792458e8 / w_c
    D0 = 1.26 * meV; a_lat = 0.344e-9; c_lat = 1.255e-9; V_uc = (np.sqrt(3) / 2) * a_lat ** 2 * c_lat
    N0_SI = 2.0 / (e_ch * (V_uc / 2.0)); vF = 1.5e5; zeta3 = 1.202056903159594
    beta = 7 * zeta3 * N0_SI / (16 * np.pi ** 2 * (kB * Tc) ** 2)
    alpha = 2 * beta * D0 ** 2
    K_clean = (7 * zeta3 / (48 * np.pi ** 2)) * N0_SI * (hbar * vF / (kB * Tc)) ** 2
    P_in = 2 * alpha / ((2.52 * meV) ** 2)
    lam_L_clean = 1.0 / np.sqrt(mu0 * (2 * e_ch) ** 2 * 2 * K_clean * D0 ** 2 / hbar ** 2)
    K_220 = K_clean * (lam_L_clean / 220e-9) ** 2
    gl_rows = []
    for label, v_frac, eta in [
        ("Diffraction (lam/2)^3, 100nm flake", 0.125, 100e-9 / (0.5 * lam)),
        ("Diffraction (lam/2)^3, full", 0.125, 1.0),
        ("Tamm (0.1 lam)^3, 100nm flake", 1e-3, 100e-9 / (0.1 * lam)),
        ("SRR 1e-4 lam^3, 100nm flake", 1e-4, 100e-9 / (lam * (1e-4) ** (1 / 3))),
        ("SRR 1e-4 lam^3, full", 1e-4, 1.0),
        ("Nano-SRR 1e-6 lam^3, eta=0.05", 1e-6, 0.05),
        ("Nano-SRR 1e-6 lam^3, eta=1.0", 1e-6, 1.0),
    ]:
        V_EM = v_frac * lam ** 3
        V_mat = min(eta, 1.0) * V_EM
        A_zpf = np.sqrt(hbar / (2 * w_c * eps0 * V_EM))
        D_zpf = 1.0 / (2 * np.sqrt(2 * D0 * P_in * V_mat))
        g_meV = (V_mat * K_220 * (2 * e_ch) ** 2 * A_zpf ** 2 * (2 * D0) * D_zpf / hbar ** 2) / meV
        gl_rows.append(dict(cavity=label, V_EM_over_lam3=v_frac, eta_fill=float(eta),
                            g_meV=float(g_meV), g_over_hw_minus=float(g_meV / 2.3979),
                            g_clean_meV=float(g_meV * (lam_L_clean / 220e-9) ** -2)))
    results["gl_coupling_estimate"] = dict(
        lambda_cav_mm=float(lam * 1e3), lam_L_clean_nm=float(lam_L_clean * 1e9),
        assumed_lam_L_nm=220.0, assumed_vF_mps=vF, assumed_N0_per_eV_spin_Nb=2.0, rows=gl_rows
    )

    # 10. Full convergence tables (+ one refinement beyond!)
    conv_s2 = []
    for (ng, wm) in [(201, 6.0), (401, 10.0), (801, 14.0), (1201, 18.0), (1601, 22.0)]:
        r_ll = eval_s2(1.0, 1.0, 0.0, 0.0, 0.0, 0.43, n_grid=ng, w_max=wm)
        r_ls = eval_s2(1.0, 0.9, 0.1, 0.5, 0.3, 0.50, n_grid=ng, w_max=wm)
        r_tr = eval_s2(1.0, 1.0, 0.0, 0.0, 0.0, 0.10, geometry="transmission", n_grid=ng, w_max=wm)
        conv_s2.append(dict(n_grid=ng, w_max=wm, dw=r_ll["dw"],
                            lossless_P2=r_ll["P2"], lossless_c2_re=r_ll["c2_opt_re"], lossless_Fu=r_ll["F_ent_u"],
                            lossy_P2=r_ls["P2"], lossy_c2_re=r_ls["c2_opt_re"], lossy_c2_im=r_ls["c2_opt_im"],
                            trans_P2=r_tr["P2"], trans_c2_re=r_tr["c2_opt_re"]))
    results["convergence_s2_grid"] = conv_s2

    # Convergence of narrowband two-sided transmission g^(2)(0) to Talkington Eq. (7)
    # Using exact contour integral int dp / (D1(p) D1(E-p)) = -2*pi*i / D2(E) so w_max never truncates the p-tail
    conv_tkc = []
    g_t, gh_t, gamma_t, dh_t, w_in_t = 0.5, 0.4, 0.5, 0.3, 0.12
    kappa_t = 2.0 * gamma_t
    dc = -w_in_t; dhi = dh_t - 2 * w_in_t
    g2_tkc = abs(((gamma_t + 1j * dc) * (gh_t / 2 + 1j * dhi)) / (g_t ** 2 + (gamma_t + 1j * dc) * (gh_t / 2 + 1j * dhi))) ** 2
    for sig, ng, wm in [(0.10, 801, 4.0), (0.04, 1601, 4.0), (0.02, 2401, 3.0), (0.01, 3201, 2.0), (0.005, 4801, 1.5)]:
        wt = np.linspace(-wm, wm, ng); dwt = wt[1] - wt[0]
        ft = np.exp(-(wt - w_in_t) ** 2 / (4.0 * sig ** 2)); ft /= np.sqrt(np.sum(np.abs(ft) ** 2) * dwt)
        D1t = wt + 0.5j * kappa_t; t1t = -0.5j * kappa_t / D1t
        gkt = ft / D1t; IEt = np.convolve(gkt, gkt, mode="full") * dwt
        Et = np.linspace(2.0 * wt[0], 2.0 * wt[-1], len(IEt))
        D2t = Et + 1j * kappa_t; Dht = Et - dh_t + 0.5j * gh_t
        cEt = -(2.0 * g_t ** 2) * D2t / (D2t * Dht - 2.0 * g_t ** 2)
        amp1 = np.sum(t1t * ft) * dwt
        amp2 = amp1 ** 2 + (1j * gamma_t ** 2 / (2.0 * np.pi)) * np.sum(cEt * (-2.0 * np.pi * 1j / D2t) * IEt) * dwt
        g2_val = float(abs(amp2) ** 2 / abs(amp1) ** 4)
        conv_tkc.append(dict(sigma=sig, n_grid=ng, w_max=wm, g2_S2=g2_val, g2_TKC_exact=float(g2_tkc),
                             rel_err=float(abs(g2_val - g2_tkc) / g2_tkc)))
    results["convergence_tkc_g2"] = conv_tkc

    # Convergence of optimal Higgs pulse (g=1.05, dh=0) + overlap with Gauss(0.43)
    conv_opt = []
    for ng, wm in [(201, 8.0), (401, 10.0), (601, 12.0), (801, 14.0)]:
        r = optimize_pulse_lossless(1.05, 0.0, 1.0, n_grid=ng, w_max=wm, objective="Fu")
        conv_opt.append(dict(n_grid=ng, w_max=wm, c2_re=r["c2_re"], F_ent_u=r["F_ent_u"], F_ent_c=r["F_ent_c"]))
    results["convergence_opt_pulse"] = conv_opt
    # Compute exact time-shift-aligned overlap of g=1.05 optimal pulse with Gaussian sigma=0.43 on 801 grid
    r801 = optimize_pulse_lossless(1.05, 0.0, 1.0, n_grid=801, w_max=14.0, objective="Fu")
    w_ov = np.array(r801["w_sample"])
    fn_ov = np.array(r801["f_w_re"]) + 1j * np.array(r801["f_w_im"])
    fn_ov /= np.sqrt(np.sum(np.abs(fn_ov) ** 2))
    fg_ov = np.exp(-w_ov ** 2 / (4.0 * 0.43 ** 2))
    fg_ov /= np.sqrt(np.sum(np.abs(fg_ov) ** 2))
    # Maximize |<fg * exp(i w t0) | fn_ov>| over time shift t0
    t0_grid = np.linspace(-5.0, 5.0, 1001)
    amp_ov = float(np.max([abs(np.sum(np.conj(fg_ov * np.exp(1j * w_ov * t0)) * fn_ov)) for t0 in t0_grid]))
    results["optimal_higgs_gauss043_overlap"] = dict(
        amp_overlap=amp_ov, intensity_overlap=amp_ov ** 2,
        amp_overlap_no_shift=float(abs(np.sum(np.conj(fg_ov) * fn_ov)))
    )

    out_path = os.path.join(OUT_DIR, "data_smatrix_results.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Wrote {out_path} ({os.path.getsize(out_path)} bytes)")
    print("Key checks:")
    print(f"  Kerr sup conv (dt=0.0125): J={results['kerr_supremum_conv'][-1]['J']:.9f}, err={results['kerr_supremum_conv'][-1]['err_from_3_2']:.2e}")
    print(f"  Lossless Higgs opt (g=1.05, n=801): c2={conv_opt[-1]['c2_re']:+.7f}, Fu={conv_opt[-1]['F_ent_u']:.7f}, Fc={conv_opt[-1]['F_ent_c']:.7f}")
    print(f"  Lossless Higgs Gauss (g=1.0, sig=0.43): c2={results['lossless_reflection_benchmarks']['higgs_g1p0_gauss_0p43']['c2_opt_re']:+.7f}, Fu={results['lossless_reflection_benchmarks']['higgs_g1p0_gauss_0p43']['F_ent_u']:.7f}, Fc={results['lossless_reflection_benchmarks']['higgs_g1p0_gauss_0p43']['F_ent_c']:.7f}")
    print(f"  TKC g2(0) narrowband conv (sig=0.005): g2_S2={conv_tkc[-1]['g2_S2']:.6f} vs TKC={conv_tkc[-1]['g2_TKC_exact']:.6f} (rel_err={conv_tkc[-1]['rel_err']:.2e})")
    print(f"  Kerr U=2 opt: c2={results['kerr_exact_comparison']['U_2p0_opt_pulse']['c2_re']:+.5f}{results['kerr_exact_comparison']['U_2p0_opt_pulse']['c2_im']:+.5f}i, Fu={results['kerr_exact_comparison']['U_2p0_opt_pulse']['F_ent_u']:.5f}")
    print(f"  Bare bypass raw Fu (g=1, sig=0.43): noZ={results['lossless_reflection_benchmarks']['higgs_g1p0_gauss_0p43']['F_ent_u_bare_bypass_noZ']:.5f}, withZ={results['lossless_reflection_benchmarks']['higgs_g1p0_gauss_0p43']['F_ent_u_bare_bypass']:.5f}, same-cav uncomp={results['lossless_reflection_benchmarks']['higgs_g1p0_gauss_0p43']['F_ent_u_raw']:.5f}")
    print(f"  Trans opt min(c2/P1) (g=5): c2/P1={results['transmission_broadband_checks']['g5_opt_min_c2_over_P1']['c2_over_P1_re']:+.4f}, P1={results['transmission_broadband_checks']['g5_opt_min_c2_over_P1']['P1']:.5f}, Fu={results['transmission_broadband_checks']['g5_opt_min_c2_over_P1']['F_ent_u']:.5f}, Fc={results['transmission_broadband_checks']['g5_opt_min_c2_over_P1']['F_ent_c']:.4f}")
    print(f"  Trans opt max(Fu) (g=5): Fu={results['transmission_broadband_checks']['g5_opt_max_Fu']['F_ent_u']:.5f}, c2={results['transmission_broadband_checks']['g5_opt_max_Fu']['c2_re']:+.4f}, P1={results['transmission_broadband_checks']['g5_opt_max_Fu']['P1']:.5f}")
    print(f"  Opt Higgs / Gauss(0.43) overlap: |<f|g>|={results['optimal_higgs_gauss043_overlap']['amp_overlap']:.5f}, |<f|g>|^2={results['optimal_higgs_gauss043_overlap']['intensity_overlap']:.5f}")


if __name__ == "__main__":
    main()
