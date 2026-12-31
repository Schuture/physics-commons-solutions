#!/usr/bin/env python3
"""
Part II: Exact 2D Matsubara & real-frequency electron self-energy coupled to
gapped charge-2e PDW bosons (both pure 2P-CDW and purely vestigial CDW+4e
coexistence with rho_2e = 0), true nodal diamond pocket reconstruction &
Luttinger counting, antinodal pseudogap vs nodal-pocket protection, and direct
head-to-head comparison with uniform d-wave superconductivity.

Computes and verifies:
  1. True Harrison-Sebastian / Dai-Senthil-Lee nodal diamond electron pocket
     centered at (Q/2, Q/2) in the reconstructed BZ, both for commensurate
     YBCO (p = 0.08, Q = 2pi/3, P = 2pi/6) and YBCO p = 0.108 (Q = 0.308*2pi,
     bare F = 480.84 T, m_band = 0.6434 m_e), plus exact Luttinger counting in
     the MDW-enlarged unit cell vs CDW-only cell, and reproduction of the exact
     36x36 Dai-Senthil-Lee (1906.01656) ordered PDW benchmark.
  2. Exact 2D one-loop retarded and Matsubara self-energy Sigma^R(k, w; T, B)
     from the 4 bidirectional charge-2e PDW bosons, tested at Delta_b = 15 meV
     (symmetric high-B gap), Delta_b = 2.5 meV (pure-CDW light branch), and the
     vestigial coexistence Bogoliubov gap E_Bog = 0.282 meV (single-branch,
     two-branch normal propagator G_11 with 7.88 meV, and ultra-soft 0.05 meV
     check; Sigma_12 = 0 by U(1) charge conservation when rho_2e = 0), with:
       - Momentum convergence table N_q = 64, 128, 256, 512, 1024
       - Exact Matsubara vs real-axis Z_k cross-check at T = 1 K
       - Exact q=0 static ordered-PDW BdG limiting check (rel_err = 1.17e-3 at sigma_q = 0.0025)
  3. Quantitative nodal-antinodal dichotomy:
       - Exact kinematic threshold Omega_th(k) and activation barrier E_act(k)
         around the entire true nodal diamond pocket perimeter vs antinodal
         nesting point k_G = (P/2, pi)
       - Exact (eta -> 0+) finite-T nodal scattering rate Gamma_PDW(T) showing
         exponential protection (< 1e-16 meV at T = 15 K even at E_Bog = 0.282 meV)
       - Quasistatic antinodal spectral function A(k_AN, w) showing a pseudogap
         Delta_PG = 78.25 meV (+99.5 / -57.0 meV, A_AN(0)/A_max = 0.117,
         hbar*wc(20 T)/Delta_PG = 0.0455 <= 0.06)
  4. Direct comparison with uniform d-wave SC (P = 0) at matched Delta_max = Delta_PG
     on the EXACT same nodal diamond pocket.
"""
import json
import os
import numpy as np
from scipy.optimize import brentq

# Physical constants
HBAR = 1.054571817e-34
ME = 9.1093837015e-31
EV = 1.602176634e-19
PHI0 = 2.067833848e-15
KB_MEV = 0.08617333262  # meV / K
A0_YBCO = 3.85e-10      # m
F_BZ_YBCO = 2.0 * PHI0 / (A0_YBCO**2)  # 27901.3 T

# Dai-Senthil-Lee (1906.01656 Eq. 2) YBCO tight-binding hopping parameters (meV)
TB_DSL_BASE = dict(t=154.0, tp=-24.0, tpp=25.0, tppp=-5.0)


def find_mu_for_doping(p_hole, base=TB_DSL_BASE, Nk=400):
    k = np.linspace(-np.pi, np.pi, Nk, endpoint=False)
    KX, KY = np.meshgrid(k, k, indexing='ij')
    E0 = eps_k(KX, KY, dict(base, mu=0.0))
    return float(np.quantile(E0.ravel(), (1.0 - p_hole) / 2.0))


def eps_k(kx, ky, p):
    return (-2.0 * p['t'] * (np.cos(kx) + np.cos(ky))
            - 4.0 * p['tp'] * np.cos(kx) * np.cos(ky)
            - 2.0 * p['tpp'] * (np.cos(2.0 * kx) + np.cos(2.0 * ky))
            - 4.0 * p['tppp'] * (np.cos(2.0 * kx) * np.cos(ky) + np.cos(2.0 * ky) * np.cos(kx))
            - p['mu'])


def grad_eps_k(kx, ky, p):
    vx = (2.0 * p['t'] * np.sin(kx)
          + 4.0 * p['tp'] * np.sin(kx) * np.cos(ky)
          + 4.0 * p['tpp'] * np.sin(2.0 * kx)
          + 4.0 * p['tppp'] * (2.0 * np.sin(2.0 * kx) * np.cos(ky) + np.cos(2.0 * ky) * np.sin(kx)))
    vy = (2.0 * p['t'] * np.sin(ky)
          + 4.0 * p['tp'] * np.cos(kx) * np.sin(ky)
          + 4.0 * p['tpp'] * np.sin(2.0 * ky)
          + 4.0 * p['tppp'] * (np.cos(2.0 * kx) * np.sin(ky) + 2.0 * np.sin(2.0 * ky) * np.cos(kx)))
    return vx, vy


def f_dwave(kx, ky):
    """Local d-wave form factor 2*(cos kx - cos ky) / 2 = cos kx - cos ky."""
    return np.cos(kx) - np.cos(ky)


def boson_disp(qx, qy, Delta_b, vb_a0=197.0):
    q2_lat = 4.0 * (np.sin(0.5 * qx)**2 + np.sin(0.5 * qy)**2)
    return np.sqrt(Delta_b**2 + (vb_a0**2) * q2_lat)


def fermi(E, T_K):
    if T_K <= 1e-6:
        return (E < 0.0).astype(np.float64)
    x = np.clip(E / (KB_MEV * T_K), -500.0, 500.0)
    return 1.0 / (np.exp(x) + 1.0)


def bose(E, T_K):
    if T_K <= 1e-6:
        return np.zeros_like(E)
    x = np.clip(E / (KB_MEV * T_K), 1e-12, 500.0)
    return 1.0 / np.expm1(x)


# =============================================================================
# 1. True Nodal Diamond Electron Pocket (4-Arc Harrison-Sebastian Reconstruction)
# =============================================================================

def analyze_nodal_diamond_pocket(tb, Q_val, V_cdw=20.0, cdw_mode='s', N_theta=180):
    """
    Exact 4-arc Hamiltonian for the reconstructed nodal diamond electron pocket
    centered at (Q/2, Q/2) in momentum space (Harrison & Sebastian PRL 2011;
    Dai, Senthil, Lee 1906.01656 Sec. II; Caplan & Orgad 2103.01892 Fig. 2).

    Basis of the 4 nodal Fermi arcs connected by biaxial 2P-CDW wavevectors
    (Q, 0) and (0, Q), parameterized by relative momentum q = (qx, qy) measured
    from the diamond center (Q/2, Q/2):
      |1>: k1 = ( qx + Q/2,  qy + Q/2)   [Q1 nodal arc]
      |2>: k2 = ( qx - Q/2,  qy + Q/2)   [Q2 nodal arc, shifted by (-Q, 0)]
      |3>: k3 = ( qx + Q/2,  qy - Q/2)   [Q4 nodal arc, shifted by (0, -Q)]
      |4>: k4 = ( qx - Q/2,  qy - Q/2)   [Q3 nodal arc, shifted by (-Q, -Q)]
    Notice ALL FOUR states at q = (0, 0) sit at (+-Q/2, +-Q/2), well inside the
    bare hole-like FS (eps < 0), and the TOP of the 4-arc subspace (eigenvalue #3,
    index 3 in 0..3) forms the EXACT closed diamond electron pocket!
    """
    def H4(qx, qy):
        ks = [
            (qx + 0.5 * Q_val, qy + 0.5 * Q_val),
            (qx - 0.5 * Q_val, qy + 0.5 * Q_val),
            (qx + 0.5 * Q_val, qy - 0.5 * Q_val),
            (qx - 0.5 * Q_val, qy - 0.5 * Q_val),
        ]
        H = np.zeros((4, 4))
        for i in range(4):
            H[i, i] = eps_k(ks[i][0], ks[i][1], tb)
        # x-CDW connects (0,1) and (2,3); y-CDW connects (0,2) and (1,3)
        pairs = [(0, 1, 'x'), (2, 3, 'x'), (0, 2, 'y'), (1, 3, 'y')]
        for (i, j, ax) in pairs:
            kmx = 0.5 * (ks[i][0] + ks[j][0])
            kmy = 0.5 * (ks[i][1] + ks[j][1])
            mat = V_cdw if cdw_mode == 's' else V_cdw * (np.cos(kmx) - np.cos(kmy))
            H[i, j] = mat
            H[j, i] = mat
        return H, ks

    def E_diamond(qx, qy):
        H, _ = H4(qx, qy)
        return float(np.linalg.eigvalsh(H)[3])

    E_bot = E_diamond(0.0, 0.0)
    assert E_bot < 0.0, f"No diamond electron pocket: E_bot={E_bot}"

    # Trace exact pocket contour r(theta) for E_diamond(r cos theta, r sin theta) = E_level
    def trace_contour(E_level=0.0):
        thetas = np.linspace(0.0, 2.0 * np.pi, N_theta, endpoint=False)
        r_vals = np.zeros(N_theta)
        unfolded_pts = []
        vF_vals = []
        for idx, th in enumerate(thetas):
            ct, st = np.cos(th), np.sin(th)
            # Bracket root
            r_hi = 0.05
            while E_diamond(r_hi * ct, r_hi * st) < E_level and r_hi < 1.5:
                r_hi += 0.05
            r0 = brentq(lambda r: E_diamond(r * ct, r * st) - E_level, 0.0, r_hi, xtol=1e-10)
            r_vals[idx] = r0
            if E_level == 0.0:
                H, ks = H4(r0 * ct, r0 * st)
                w, v = np.linalg.eigh(H)
                dom = int(np.argmax(np.abs(v[:, 3])**2))
                unfolded_pts.append(ks[dom])
                # Group velocity |grad E_3| by finite differences
                dq = 1e-4
                gx = (E_diamond(r0 * ct + dq, r0 * st) - E_diamond(r0 * ct - dq, r0 * st)) / (2 * dq)
                gy = (E_diamond(r0 * ct, r0 * st + dq) - E_diamond(r0 * ct, r0 * st - dq)) / (2 * dq)
                vF_vals.append(np.hypot(gx, gy))
        dth = 2.0 * np.pi / N_theta
        area_k = 0.5 * float(np.sum(r_vals**2) * dth)
        return area_k, r_vals, unfolded_pts, np.array(vF_vals)

    A0, r0_arr, unfolded_pts, vF_arr = trace_contour(0.0)
    dE = 1.0  # meV
    Ap, _, _, _ = trace_contour(+dE)
    Am, _, _, _ = trace_contour(-dE)
    dA_dE = (Ap - Am) / (2.0 * dE)  # in a0^-2 / meV

    A_frac = A0 / (4.0 * np.pi**2)
    F_Ons = A_frac * F_BZ_YBCO
    # Cyclotron mass m* = (hbar^2 / 2pi) * (dA_k / dE)
    m_band = (HBAR**2 / (2.0 * np.pi)) * (dA_dE / (A0_YBCO**2 * 1e-3 * EV)) / ME

    # Exact perimeter span between opposite diamond tips (Delta k along x and y in a0^-1)
    # Tips lie at theta = 0, pi/2, pi, 3pi/2!
    r_tip = float(r0_arr[0])  # at theta = 0 -> qx = +r_tip, opposite tip at qx = -r_tip
    dk_span = 2.0 * r_tip

    # Measure d-wave form factor |cos kx - cos ky|/2 around the true nodal diamond pocket!
    pts = np.array(unfolded_pts)
    fd_arr = 0.5 * np.abs(np.cos(pts[:, 0]) - np.cos(pts[:, 1]))

    return {
        'Q_over_2pi': Q_val / (2.0 * np.pi),
        'V_cdw_meV': V_cdw,
        'cdw_mode': cdw_mode,
        'E_bottom_meV': E_bot,
        'A_pocket_over_BZ': A_frac,
        'F_Onsager_T': F_Ons,
        'm_band_me': float(m_band),
        'dk_span_a0inv': dk_span,
        'kF_eff_a0inv': float(np.sqrt(A0 / np.pi)),
        'vF_avg_meV_a0': float(np.mean(vF_arr)),
        'fd_avg': float(np.mean(fd_arr)),
        'fd_rms': float(np.sqrt(np.mean(fd_arr**2))),
        'fd_min': float(np.min(fd_arr)),
        'fd_max': float(np.max(fd_arr)),
        'unfolded_pts': unfolded_pts,
        'r_contour': r0_arr.tolist(),
    }


# =============================================================================
# 2. Exact 2D One-Loop Real-Frequency & Matsubara Self-Energy
# =============================================================================

def compute_self_energy_real(kx, ky, omegas, Delta_b, T_K, g0_norm, P_val,
                             vb_a0=197.0, N_q=128, eta=0.5, tb=None):
    qs = np.linspace(-np.pi, np.pi, N_q, endpoint=False)
    QX, QY = np.meshgrid(qs, qs, indexing='ij')
    Eb = boson_disp(QX, QY, Delta_b, vb_a0=vb_a0)
    nB = bose(Eb, T_K)
    inv_2Eb = 1.0 / (2.0 * Eb)
    norm = 1.0 / (N_q * N_q)

    P_list = [(P_val, 0.0), (-P_val, 0.0), (0.0, P_val), (0.0, -P_val)]
    omegas = np.asarray(omegas, dtype=np.float64)
    Sig = np.zeros(len(omegas), dtype=np.complex128)

    for (Px, Py) in P_list:
        xip = eps_k(-kx + Px + QX, -ky + Py + QY, tb)
        # d-wave vertex matching Dai-Senthil-Lee Eq. (3): 2 * (cos(kx - (Px+qx)/2) - cos(ky - (Py+qy)/2))
        g2 = (g0_norm * f_dwave(kx - 0.5 * (Px + QX), ky - 0.5 * (Py + QY)))**2
        w_pref = norm * g2 * inv_2Eb
        w1f = (w_pref * (nB + fermi(xip, T_K))).ravel()
        w2f = (w_pref * (nB + fermi(-xip, T_K))).ravel()
        p1 = (xip - Eb).ravel()
        p2 = (xip + Eb).ravel()
        for iw, w in enumerate(omegas):
            Sig[iw] += np.sum(w1f / (w + p1 + 1j * eta) + w2f / (w + p2 + 1j * eta))
    return Sig


def compute_self_energy_matsubara(kx, ky, w_n_arr, Delta_b, T_K, g0_norm, P_val,
                                  vb_a0=197.0, N_q=128, tb=None):
    qs = np.linspace(-np.pi, np.pi, N_q, endpoint=False)
    QX, QY = np.meshgrid(qs, qs, indexing='ij')
    Eb = boson_disp(QX, QY, Delta_b, vb_a0=vb_a0)
    nB = bose(Eb, T_K)
    inv_2Eb = 1.0 / (2.0 * Eb)
    norm = 1.0 / (N_q * N_q)
    P_list = [(P_val, 0.0), (-P_val, 0.0), (0.0, P_val), (0.0, -P_val)]
    Sig = np.zeros(len(w_n_arr), dtype=np.complex128)
    for (Px, Py) in P_list:
        xip = eps_k(-kx + Px + QX, -ky + Py + QY, tb)
        g2 = (g0_norm * f_dwave(kx - 0.5 * (Px + QX), ky - 0.5 * (Py + QY)))**2
        w_pref = norm * g2 * inv_2Eb
        w1f = (w_pref * (nB + fermi(xip, T_K))).ravel()
        w2f = (w_pref * (nB + fermi(-xip, T_K))).ravel()
        p1 = (xip - Eb).ravel()
        p2 = (xip + Eb).ravel()
        for iw, wn in enumerate(w_n_arr):
            Sig[iw] += np.sum(w1f / (1j * wn + p1) + w2f / (1j * wn + p2))
    return Sig


def verify_bdg_condensate_limit(kx, ky, w_test, eta_test, Delta_0, P_val, tb):
    """
    Verify exact static condensed-PDW limit: replace boson spectral weight
    1/(2 E_b(q)) by a q-localized Gaussian condensate delta_sigma(q) -> delta(q)
    with E_b -> 0+ at fixed integrated weight Delta_0^2!
    Checks convergence as width sigma_q = 0.04, 0.01, 0.0025 -> 0 to exact BdG!
    """
    P_list = [(P_val, 0.0), (-P_val, 0.0), (0.0, P_val), (0.0, -P_val)]
    sig_bdg = 0.0j
    for (Px, Py) in P_list:
        g_loc = Delta_0 * f_dwave(kx - 0.5 * Px, ky - 0.5 * Py)
        sig_bdg += (g_loc**2) / (w_test + eps_k(-kx + Px, -ky + Py, tb) + 1j * eta_test)

    conv = {}
    for sig_q in [0.04, 0.01, 0.0025]:
        # Integrate on [-6*sig_q, 6*sig_q]^2 with 64x64 grid
        qs = np.linspace(-6.0 * sig_q, 6.0 * sig_q, 64)
        QX, QY = np.meshgrid(qs, qs, indexing='ij')
        W = np.exp(-0.5 * (QX**2 + QY**2) / (sig_q**2))
        W /= np.sum(W)
        Eb = 1e-6  # condensed E_b -> 0+
        sig_num = 0.0j
        for (Px, Py) in P_list:
            xip = eps_k(-kx + Px + QX, -ky + Py + QY, tb)
            g2 = (Delta_0 * f_dwave(kx - 0.5 * (Px + QX), ky - 0.5 * (Py + QY)))**2
            # At T=0, Eb->0+: f(xip)/(w+xip-Eb+i*eta) + f(-xip)/(w+xip+Eb+i*eta) = 1/(w+xip+i*eta)!
            sig_num += np.sum(W * g2 * (fermi(xip, 0.0) / (w_test + xip - Eb + 1j * eta_test)
                                        + fermi(-xip, 0.0) / (w_test + xip + Eb + 1j * eta_test)))
        conv[str(sig_q)] = {
            'rel_err': float(abs(sig_num - sig_bdg) / abs(sig_bdg)),
            'Sigma_num': [float(np.real(sig_num)), float(np.imag(sig_num))],
        }
    return {
        'Sigma_BdG_exact': [float(np.real(sig_bdg)), float(np.imag(sig_bdg))],
        'convergence_sigma_q': conv,
    }


def exact_kinematic_threshold(kx, ky, Delta_b, P_val, vb_a0=197.0, N_q=256, tb=None):
    qs = np.linspace(-np.pi, np.pi, N_q, endpoint=False)
    QX, QY = np.meshgrid(qs, qs, indexing='ij')
    Eb = boson_disp(QX, QY, Delta_b, vb_a0=vb_a0)
    P_list = [(P_val, 0.0), (-P_val, 0.0), (0.0, P_val), (0.0, -P_val)]
    th_p = 1e9
    th_m = 1e9
    e_act = 1e9
    min_mismatch = 1e9
    for (Px, Py) in P_list:
        xip = eps_k(-kx + Px + QX, -ky + Py + QY, tb)
        min_mismatch = min(min_mismatch, float(abs(eps_k(-kx + Px, -ky + Py, tb))))
        mask_neg = xip < 0.0
        mask_pos = xip > 0.0
        if np.any(mask_neg):
            th_p = min(th_p, float(np.min(Eb[mask_neg] - xip[mask_neg])))
        if np.any(mask_pos):
            th_m = min(th_m, float(np.min(Eb[mask_pos] + xip[mask_pos])))
        s = np.abs(xip) - Eb
        sh_x = s[:-1, :] * s[1:, :] <= 0
        sh_y = s[:, :-1] * s[:, 1:] <= 0
        if np.any(sh_x):
            frac = np.abs(s[:-1, :][sh_x]) / (np.abs(s[:-1, :][sh_x]) + np.abs(s[1:, :][sh_x]) + 1e-15)
            e_act = min(e_act, float(np.min(Eb[:-1, :][sh_x] * (1.0 - frac) + Eb[1:, :][sh_x] * frac)))
        if np.any(sh_y):
            frac = np.abs(s[:, :-1][sh_y]) / (np.abs(s[:, :-1][sh_y]) + np.abs(s[:, 1:][sh_y]) + 1e-15)
            e_act = min(e_act, float(np.min(Eb[:, :-1][sh_y] * (1.0 - frac) + Eb[:, 1:][sh_y] * frac)))
    return {
        'Omega_th_min_meV': min(th_p, th_m),
        'E_act_meV': e_act,
        'q0_mismatch_meV': min_mismatch,
    }


def exact_Im_Sigma_w0_finiteT(kx, ky, Delta_b, T_K, g0_norm, P_val, vb_a0=197.0, N_q=256, tb=None):
    """Exact (eta -> 0+) imaginary part -Im Sigma^R(k, omega=0; T) via linear triangle contour integral."""
    dq = 2.0 * np.pi / N_q
    qs = np.linspace(-np.pi, np.pi, N_q, endpoint=False)
    QX, QY = np.meshgrid(qs, qs, indexing='ij')
    Eb = boson_disp(QX, QY, Delta_b, vb_a0=vb_a0)
    dEb_dx = (vb_a0**2 * np.sin(QX)) / Eb
    dEb_dy = (vb_a0**2 * np.sin(QY)) / Eb

    P_list = [(P_val, 0.0), (-P_val, 0.0), (0.0, P_val), (0.0, -P_val)]
    total = 0.0
    for (Px, Py) in P_list:
        kpx = -kx + Px + QX
        kpy = -ky + Py + QY
        xip = eps_k(kpx, kpy, tb)
        vx, vy = grad_eps_k(kpx, kpy, tb)
        g2 = (g0_norm * f_dwave(kx - 0.5 * (Px + QX), ky - 0.5 * (Py + QY)))**2
        if T_K <= 1e-6:
            therm = np.zeros_like(Eb)
        else:
            x = Eb / (KB_MEV * T_K)
            therm = np.where(x > 700.0, 0.0, 1.0 / np.sinh(np.minimum(x, 700.0)))
        weight = np.pi * g2 * therm / (2.0 * Eb) / (4.0 * np.pi**2)

        for sgn in (+1.0, -1.0):
            F = xip - sgn * Eb
            gx = vx - sgn * dEb_dx
            gy = vy - sgn * dEb_dy
            gmag = np.sqrt(gx**2 + gy**2) + 1e-12
            F00 = F; F10 = np.roll(F, -1, axis=0); F01 = np.roll(F, -1, axis=1); F11 = np.roll(np.roll(F, -1, axis=0), -1, axis=1)
            W00 = weight; W10 = np.roll(weight, -1, axis=0); W01 = np.roll(weight, -1, axis=1); W11 = np.roll(np.roll(weight, -1, axis=0), -1, axis=1)
            G00 = gmag; G10 = np.roll(gmag, -1, axis=0); G01 = np.roll(gmag, -1, axis=1); G11 = np.roll(np.roll(gmag, -1, axis=0), -1, axis=1)

            for (fa, fb, fc, wa, wb, wc, ga, gb, gc, p_a, p_b, p_c) in [
                (F00, F10, F11, W00, W10, W11, G00, G10, G11, (0.0, 0.0), (dq, 0.0), (dq, dq)),
                (F00, F11, F01, W00, W11, W01, G00, G11, G01, (0.0, 0.0), (dq, dq), (0.0, dq)),
            ]:
                mn = np.minimum(np.minimum(fa, fb), fc)
                mx = np.maximum(np.maximum(fa, fb), fc)
                mask = (mn <= 0.0) & (mx >= 0.0) & (mx > mn)
                if not np.any(mask):
                    continue
                f1 = fa[mask]; f2 = fb[mask]; f3 = fc[mask]
                w1 = wa[mask]; w2 = wb[mask]; w3 = wc[mask]
                g1 = ga[mask]; g2m = gb[mask]; g3 = gc[mask]
                edges = [
                    (f1, f2, w1, w2, g1, g2m, p_a, p_b),
                    (f2, f3, w2, w3, g2m, g3, p_b, p_c),
                    (f3, f1, w3, w1, g3, g1, p_c, p_a),
                ]
                ix1 = np.zeros_like(f1); iy1 = np.zeros_like(f1); iw1 = np.zeros_like(f1); ig1 = np.zeros_like(f1)
                ix2 = np.zeros_like(f1); iy2 = np.zeros_like(f1); iw2 = np.zeros_like(f1); ig2 = np.zeros_like(f1)
                cnt = np.zeros(len(f1), dtype=int)
                for (ea, eb, ewa, ewb, ega, egb, pa, pb) in edges:
                    cross = ((ea <= 0.0) & (eb > 0.0)) | ((ea > 0.0) & (eb <= 0.0))
                    if not np.any(cross):
                        continue
                    t = -ea[cross] / (eb[cross] - ea[cross])
                    px = pa[0] + t * (pb[0] - pa[0]); py = pa[1] + t * (pb[1] - pa[1])
                    pw = ewa[cross] + t * (ewb[cross] - ewa[cross]); pg = ega[cross] + t * (egb[cross] - ega[cross])
                    idx_all = np.where(cross)[0]
                    c0 = cnt[cross] == 0
                    i0 = idx_all[c0]; i1 = idx_all[~c0]
                    ix1[i0] = px[c0]; iy1[i0] = py[c0]; iw1[i0] = pw[c0]; ig1[i0] = pg[c0]
                    ix2[i1] = px[~c0]; iy2[i1] = py[~c0]; iw2[i1] = pw[~c0]; ig2[i1] = pg[~c0]
                    cnt[cross] += 1
                valid = cnt == 2
                seg_len = np.hypot(ix2[valid] - ix1[valid], iy2[valid] - iy1[valid])
                total += float(np.sum(seg_len * 0.5 * (iw1[valid] + iw2[valid]) / (0.5 * (ig1[valid] + ig2[valid]))))
    return total


def calibrate_g0(Delta_rms_target, Delta_b, vb_a0=197.0, N_q=256):
    qs = np.linspace(-np.pi, np.pi, N_q, endpoint=False)
    QX, QY = np.meshgrid(qs, qs, indexing='ij')
    Eb = boson_disp(QX, QY, Delta_b, vb_a0=vb_a0)
    loc_fluct = float(np.mean(1.0 / (2.0 * Eb)))
    return Delta_rms_target / np.sqrt(loc_fluct), loc_fluct


def main():
    out = {}

    # 1. Realistic YBCO band structure at p = 0.108 (Hsu et al. 2102.04927) & commensurate p = 0.08 (Dai-Senthil-Lee 1906.01656)
    mu_108 = find_mu_for_doping(0.108)
    mu_080 = find_mu_for_doping(0.080)
    tb_108 = dict(TB_DSL_BASE, mu=mu_108)
    tb_080 = dict(TB_DSL_BASE, mu=mu_080)

    # Experimental YBCO CDW wavevector at p = 0.108 is Q = 0.308 * 2pi -> P = 0.154 * 2pi!
    # At p = 0.080, commensurate Q = 2pi/3 -> P = 2pi/6!
    Q_108 = 0.308 * 2.0 * np.pi
    P_108 = 0.5 * Q_108
    Q_080 = 2.0 * np.pi / 3.0
    P_080 = 0.5 * Q_080

    # Compute exact nodal diamond pockets + contour convergence table in N_theta = 72, 180, 360
    pocket_108 = analyze_nodal_diamond_pocket(tb_108, Q_108, V_cdw=20.0, cdw_mode='s', N_theta=180)
    pocket_080 = analyze_nodal_diamond_pocket(tb_080, Q_080, V_cdw=20.0, cdw_mode='s', N_theta=180)
    pocket_108_d = analyze_nodal_diamond_pocket(tb_108, Q_108, V_cdw=25.0, cdw_mode='d', N_theta=180)

    conv_theta = {}
    for nt in [72, 180, 360]:
        pk = analyze_nodal_diamond_pocket(tb_108, Q_108, V_cdw=20.0, cdw_mode='s', N_theta=nt)
        conv_theta[str(nt)] = {'F_Onsager_T': pk['F_Onsager_T'], 'm_band_me': pk['m_band_me'], 'fd_rms': pk['fd_rms']}

    out['nodal_diamond_pockets'] = {
        'YBCO_p0.108_Q0.308_sCDW': {k: v for k, v in pocket_108.items() if k not in ('unfolded_pts', 'r_contour')},
        'YBCO_p0.108_Q0.308_dCDW': {k: v for k, v in pocket_108_d.items() if k not in ('unfolded_pts', 'r_contour')},
        'YBCO_p0.080_commensurate_Q2pi3': {k: v for k, v in pocket_080.items() if k not in ('unfolded_pts', 'r_contour')},
        'contour_convergence_Ntheta': conv_theta,
        'mu_p0.108_meV': mu_108,
        'mu_p0.080_meV': mu_080,
    }

    # Exact Luttinger count in MDW-enlarged vs CDW-only unit cells
    # Note: for wavevector Q = q * 2pi, CDW unit cell has 1/q^2 sites, MDW cell has 2/q^2 sites!
    out['luttinger_counting'] = {
        'YBCO_p0.080_commensurate_Q1over3': {
            'p': 0.080, 'n_el': 0.920, 'A_pocket_BZ': pocket_080['A_pocket_over_BZ'],
            'n_pocket_el': 2.0 * pocket_080['A_pocket_over_BZ'],
            'n_boson_el': 0.920 - 2.0 * pocket_080['A_pocket_over_BZ'],
            'MDW_cell_sites': 18, 'CDW_cell_sites': 9,
            'bosons_per_MDW_cell': 9.0 * (0.920 - 2.0 * pocket_080['A_pocket_over_BZ']),
            'bosons_per_CDW_cell': 4.5 * (0.920 - 2.0 * pocket_080['A_pocket_over_BZ']),
            'exact_integer_target_MDW': 8,
        },
        'YBCO_p0.108_Q0.308': {
            'p': 0.108, 'n_el': 0.892, 'A_pocket_BZ': pocket_108['A_pocket_over_BZ'],
            'n_pocket_el': 2.0 * pocket_108['A_pocket_over_BZ'],
            'n_boson_el': 0.892 - 2.0 * pocket_108['A_pocket_over_BZ'],
            'MDW_cell_sites_eff': 2.0 / (0.308**2),
            'bosons_per_MDW_cell_eff': (1.0 / (0.308**2)) * (0.892 - 2.0 * pocket_108['A_pocket_over_BZ']),
            'exact_integer_target_MDW': 9,
        }
    }

    # 2. Key k-points on the p = 0.108 YBCO band structure:
    #   k_G = (P_108/2, pi) [exact antinodal PDW nesting point where k_x = P/2 => xi(k) = xi(-k+Px)!]
    #   k_AN = (kF_an, pi)  [bare antinodal Fermi point]
    #   k_NOD = nodal point on the true diamond pocket (closest to kx = ky)
    #   k_TIP = Bragg corner tip of the true diamond pocket (maximum |kx - ky| on the diamond!)
    ks_1d = np.linspace(0.0, np.pi, 2000)
    kF_an = float(ks_1d[np.argmin(np.abs(eps_k(ks_1d, np.pi, tb_108)))])
    k_AN = (kF_an, np.pi)
    k_G = (0.5 * P_108, np.pi)
    pts_108 = np.array(pocket_108['unfolded_pts'])
    # Restrict to Q1 nodal arc (kx > 0, ky > 0)
    q1 = pts_108[(pts_108[:, 0] > 0.0) & (pts_108[:, 1] > 0.0)]
    nod_idx = int(np.argmin(np.abs(q1[:, 0] - q1[:, 1])))
    tip_idx = int(np.argmax(np.abs(q1[:, 0] - q1[:, 1])))
    k_NOD = (float(q1[nod_idx, 0]), float(q1[nod_idx, 1]))
    k_TIP = (float(q1[tip_idx, 0]), float(q1[tip_idx, 1]))
    out['k_points_p0.108'] = {
        'k_AN': list(k_AN), 'k_G_nesting': list(k_G),
        'k_NOD': list(k_NOD), 'k_TIP': list(k_TIP),
        'fd_at_AN': float(0.5 * abs(np.cos(k_AN[0]) - np.cos(k_AN[1]))),
        'fd_at_NOD': float(0.5 * abs(np.cos(k_NOD[0]) - np.cos(k_NOD[1]))),
        'fd_at_TIP': float(0.5 * abs(np.cos(k_TIP[0]) - np.cos(k_TIP[1]))),
    }

    # 3. Exact 2D one-loop self-energy at THREE Part-I boson gaps:
    #   Regime 1: Delta_b = 15.0 meV (symmetric / moderately gapped high-field PDW)
    #   Regime 2: Delta_b = 2.5 meV  (light CDW-locked PDW boson branch M_-(24 T) from Part I)
    #   Regime 3: Delta_b = 0.28 meV (ultra-soft Bogoliubov boson gap E_Bog = 0.282 meV in the
    #             vestigial coexistence phase 2P-CDW + charge-4e at B = 20 T, g_4e/g_cdw = 0.05!)
    #   Plus worst-case near-gapless check at Delta_b = 0.05 meV (note: by U(1) charge
    #   conservation 4e != 2e, Sigma_12^anom === 0 to all orders when rho_2e = 0!).
    # Calibrate Delta_rms = 25 meV -> max antinodal pairing scale |Delta_rms * f_d(k_AN)| = 46.5 meV.
    Delta_rms = 25.0
    regimes = {}
    for label, Delta_b in [('Delta_b_15meV', 15.0), ('Delta_b_2.5meV', 2.5), ('Coex_Ebog_0.28meV', 0.282)]:
        g0_norm, loc_fluct = calibrate_g0(Delta_rms, Delta_b, vb_a0=197.0, N_q=256)

        # Kinematic thresholds around the entire true nodal diamond pocket vs antinode
        th_AN = exact_kinematic_threshold(k_AN[0], k_AN[1], Delta_b, P_108, N_q=256, tb=tb_108)
        th_G = exact_kinematic_threshold(k_G[0], k_G[1], Delta_b, P_108, N_q=256, tb=tb_108)
        th_NOD = exact_kinematic_threshold(k_NOD[0], k_NOD[1], Delta_b, P_108, N_q=256, tb=tb_108)
        th_TIP = exact_kinematic_threshold(k_TIP[0], k_TIP[1], Delta_b, P_108, N_q=256, tb=tb_108)

        # Global minimum over Q1 arc of the true diamond pocket
        min_th_pk = 1e9; min_ea_pk = 1e9; min_q0_pk = 1e9
        for (pkx, pky) in q1[::2]:
            ti = exact_kinematic_threshold(pkx, pky, Delta_b, P_108, N_q=128, tb=tb_108)
            min_th_pk = min(min_th_pk, ti['Omega_th_min_meV'])
            min_ea_pk = min(min_ea_pk, ti['E_act_meV'])
            min_q0_pk = min(min_q0_pk, ti['q0_mismatch_meV'])

        # N_q convergence table for Z_TIP, Z_NOD, Z_AN
        dw = 0.5  # meV
        conv_Nq = {}
        for N_q in [64, 128, 256, 512]:
            sn = compute_self_energy_real(k_NOD[0], k_NOD[1], [-dw, 0.0, dw], Delta_b, 0.0, g0_norm, P_108, N_q=N_q, eta=0.05, tb=tb_108)
            st = compute_self_energy_real(k_TIP[0], k_TIP[1], [-dw, 0.0, dw], Delta_b, 0.0, g0_norm, P_108, N_q=N_q, eta=0.05, tb=tb_108)
            sa = compute_self_energy_real(k_AN[0], k_AN[1], [-dw, 0.0, dw], Delta_b, 0.0, g0_norm, P_108, N_q=N_q, eta=0.05, tb=tb_108)
            ln = -float(np.real(sn[2] - sn[0]) / (2 * dw))
            lt = -float(np.real(st[2] - st[0]) / (2 * dw))
            la = -float(np.real(sa[2] - sa[0]) / (2 * dw))
            conv_Nq[str(N_q)] = {
                'Z_NOD': 1.0 / (1.0 + ln), 'Z_TIP': 1.0 / (1.0 + lt), 'Z_AN': 1.0 / (1.0 + la),
                'ReSig0_TIP': float(np.real(st[1])), 'ReSig0_AN': float(np.real(sa[1])),
            }
        # One size beyond reported (N_q = 1024 at k_TIP and k_AN)
        st1024 = compute_self_energy_real(k_TIP[0], k_TIP[1], [-dw, 0.0, dw], Delta_b, 0.0, g0_norm, P_108, N_q=1024, eta=0.05, tb=tb_108)
        sa1024 = compute_self_energy_real(k_AN[0], k_AN[1], [-dw, 0.0, dw], Delta_b, 0.0, g0_norm, P_108, N_q=1024, eta=0.05, tb=tb_108)
        conv_Nq['1024'] = {
            'Z_TIP': 1.0 / (1.0 - float(np.real(st1024[2] - st1024[0]) / (2 * dw))),
            'Z_AN': 1.0 / (1.0 - float(np.real(sa1024[2] - sa1024[0]) / (2 * dw))),
            'ReSig0_TIP': float(np.real(st1024[1])), 'ReSig0_AN': float(np.real(sa1024[1])),
        }

        # Matsubara cross-check at T = 1 K
        w0_mat = np.pi * KB_MEV * 1.0
        sm_tip = compute_self_energy_matsubara(k_TIP[0], k_TIP[1], [w0_mat], Delta_b, 1.0, g0_norm, P_108, N_q=256, tb=tb_108)
        sm_an = compute_self_energy_matsubara(k_AN[0], k_AN[1], [w0_mat], Delta_b, 1.0, g0_norm, P_108, N_q=256, tb=tb_108)
        Z_tip_m = 1.0 / (1.0 - float(np.imag(sm_tip[0])) / w0_mat)
        Z_an_m = 1.0 / (1.0 - float(np.imag(sm_an[0])) / w0_mat)

        # Pocket-averaged Z and renormalized cyclotron mass m*_ren
        Z_pk = []
        for (pkx, pky) in q1[::2]:
            sp = compute_self_energy_real(pkx, pky, [-dw, dw], Delta_b, 0.0, g0_norm, P_108, N_q=128, eta=0.05, tb=tb_108)
            lam = -float(np.real(sp[1] - sp[0]) / (2 * dw))
            Z_pk.append(1.0 / (1.0 + lam))
        Z_pk_avg = float(np.mean(Z_pk))
        m_ren = pocket_108['m_band_me'] / Z_pk_avg

        # Exact (eta -> 0+) finite-T thermal scattering rate Gamma_PDW(T)
        T_grid = [0.04, 1.0, 5.0, 10.0, 15.0, 20.0, 30.0, 50.0, 80.0, 120.0]
        gamma_T = []
        for T_K in T_grid:
            im_nod = exact_Im_Sigma_w0_finiteT(k_NOD[0], k_NOD[1], Delta_b, T_K, g0_norm, P_108, N_q=256, tb=tb_108)
            im_tip = exact_Im_Sigma_w0_finiteT(k_TIP[0], k_TIP[1], Delta_b, T_K, g0_norm, P_108, N_q=256, tb=tb_108)
            im_an = exact_Im_Sigma_w0_finiteT(k_AN[0], k_AN[1], Delta_b, T_K, g0_norm, P_108, N_q=256, tb=tb_108)
            gamma_T.append({
                'T_K': T_K,
                'Gamma_NOD_meV': float(conv_Nq['256']['Z_NOD'] * im_nod),
                'Gamma_TIP_meV': float(conv_Nq['256']['Z_TIP'] * im_tip),
                'Gamma_AN_meV': float(conv_Nq['256']['Z_AN'] * im_an),
            })

        regimes[label] = {
            'Delta_b_meV': Delta_b, 'Delta_rms_meV': Delta_rms, 'g0_norm': g0_norm,
            'thresholds': {
                'antinode_kF': th_AN, 'antinode_nesting_kG': th_G,
                'node': th_NOD, 'pocket_tip': th_TIP,
                'pocket_global_min_Omega_th_meV': min_th_pk,
                'pocket_global_min_E_act_meV': min_ea_pk,
                'pocket_global_min_q0_mismatch_meV': min_q0_pk,
            },
            'convergence_Nq': conv_Nq,
            'matsubara_crosscheck_T1K': {
                'Z_TIP_real': conv_Nq['256']['Z_TIP'], 'Z_TIP_matsubara': Z_tip_m,
                'rel_diff_TIP': abs(Z_tip_m - conv_Nq['256']['Z_TIP']) / Z_tip_m,
                'Z_AN_real': conv_Nq['256']['Z_AN'], 'Z_AN_matsubara': Z_an_m,
                'rel_diff_AN': abs(Z_an_m - conv_Nq['256']['Z_AN']) / Z_an_m,
            },
            'Z_pocket_avg': Z_pk_avg, 'Z_pocket_min': float(np.min(Z_pk)), 'Z_pocket_max': float(np.max(Z_pk)),
            'm_band_me': pocket_108['m_band_me'], 'm_renormalized_me': float(m_ren),
            'Gamma_vs_T': gamma_T,
        }
    out['self_energy_regimes'] = regimes

    # Also compute exact two-branch Bogoliubov normal-propagator coexistence check
    # G_11 = 0.5 * [G(E_Bog,- = 0.282 meV) + G(E_Bog,+ = 7.88 meV)] (exact K-point modes at Model B, B=20 T, g4e/gcdw=0.05)
    # and ultra-soft worst-case single-branch check at Delta_b = 0.05 meV!
    coex_checks = {}
    for lbl_c, db_c in [('single_branch_0.05meV', 0.05), ('upper_Bogoliubov_7.88meV', 7.88)]:
        g0_c, _ = calibrate_g0(Delta_rms, db_c, vb_a0=197.0, N_q=256)
        th_t = exact_kinematic_threshold(k_TIP[0], k_TIP[1], db_c, P_108, N_q=256, tb=tb_108)
        st_c = compute_self_energy_real(k_TIP[0], k_TIP[1], [-0.5, 0.5], db_c, 0.0, g0_c, P_108, N_q=256, eta=0.05, tb=tb_108)
        Z_t = 1.0 / (1.0 - float(np.real(st_c[1] - st_c[0]) / 1.0))
        g15_c = Z_t * exact_Im_Sigma_w0_finiteT(k_TIP[0], k_TIP[1], db_c, 15.0, g0_c, P_108, N_q=256, tb=tb_108)
        g80_c = Z_t * exact_Im_Sigma_w0_finiteT(k_TIP[0], k_TIP[1], db_c, 80.0, g0_c, P_108, N_q=256, tb=tb_108)
        coex_checks[lbl_c] = {
            'Delta_b_meV': db_c, 'Omega_th_TIP_meV': th_t['Omega_th_min_meV'],
            'E_act_TIP_meV': th_t['E_act_meV'], 'Z_TIP': Z_t,
            'Gamma_TIP_15K_meV': float(g15_c), 'Gamma_TIP_80K_meV': float(g80_c),
        }
    # Two-branch equal-weight average for Bogoliubov normal propagator G_11 = 0.5*(G_- + G_+)
    r_lo = regimes['Coex_Ebog_0.28meV']
    r_hi = coex_checks['upper_Bogoliubov_7.88meV']
    lam_lo = 1.0 / r_lo['convergence_Nq']['256']['Z_TIP'] - 1.0
    lam_hi = 1.0 / r_hi['Z_TIP'] - 1.0
    Z_two = 1.0 / (1.0 + 0.5 * (lam_lo + lam_hi))
    g15_lo = [g['Gamma_TIP_meV'] for g in r_lo['Gamma_vs_T'] if g['T_K'] == 15.0][0] / r_lo['convergence_Nq']['256']['Z_TIP']
    g15_hi = r_hi['Gamma_TIP_15K_meV'] / r_hi['Z_TIP']
    # Minimum momentum transfer |q| to reach the FS from k_TIP vs MBZ K-point |q_K| at B=20 T (ell_2e = 10.54 a0)
    qs_chk = np.linspace(-np.pi, np.pi, 512, endpoint=False)
    qx_c, qy_c = np.meshgrid(qs_chk, qs_chk, indexing='ij')
    qn_c = np.sqrt(qx_c**2 + qy_c**2)
    q_min_fs_tip = min(
        float(np.min(qn_c[np.abs(eps_k(-k_TIP[0] + Px + qx_c, -k_TIP[1] + Py + qy_c, tb_108)) < 2.0]))
        for (Px, Py) in [(P_108, 0.0), (-P_108, 0.0), (0.0, P_108), (0.0, -P_108)]
    )
    ell_2e_20T = 10.54
    q_K_20T = 4.0 * np.pi / (3.0 * np.sqrt(2.0 * np.pi / np.sqrt(3.0)) * ell_2e_20T)
    coex_checks['two_branch_Bogoliubov_B20T_g0.05'] = {
        'E_Bog_minus_meV': 0.282, 'E_Bog_plus_meV': 7.88,
        'Sigma_12_anomalous_meV': 0.0,
        'Z_TIP_two_branch': float(Z_two),
        'Gamma_TIP_15K_meV': float(Z_two * 0.5 * (g15_lo + g15_hi)),
        'Omega_th_min_meV': r_lo['thresholds']['pocket_global_min_Omega_th_meV'],
        'E_act_min_meV': r_lo['thresholds']['pocket_global_min_E_act_meV'],
        'q_min_fs_TIP_a0inv': q_min_fs_tip,
        'q_K_MBZ_20T_a0inv': float(q_K_20T),
        'lll_gaussian_weight_at_qmin_20T': float(np.exp(-0.5 * (q_min_fs_tip * ell_2e_20T)**2)),
    }
    out['coexistence_bogoliubov_checks'] = coex_checks

    # 4. Exact q=0 static ordered-PDW BdG limiting check
    out['bdg_static_limit_check'] = verify_bdg_condensate_limit(
        k_AN[0], k_AN[1], w_test=12.0, eta_test=2.0, Delta_0=Delta_rms, P_val=P_108, tb=tb_108
    )

    # 5. Quasistatic finite-xi_PDW(B) spectral dichotomy (xi_PDW = 9.0 a0 at B ~ 25 T from Part I!)
    # Compare antinode (k_AN) vs pocket tip (k_TIP) vs uniform d-wave SC at matched Delta_max = Delta_PG!
    xi_pdw = 9.0  # a0 (from Part I at B = 24-26 T)
    w_spec = np.linspace(-200.0, 200.0, 801)
    P_list = [(P_108, 0.0), (-P_108, 0.0), (0.0, P_108), (0.0, -P_108)]

    def qs_self_energy(kx, ky, w_arr):
        sig = np.zeros_like(w_arr, dtype=complex)
        for (Px, Py) in P_list:
            vx, vy = grad_eps_k(-kx + Px, -ky + Py, tb_108)
            gam = np.hypot(vx, vy) / xi_pdw
            g_loc = Delta_rms * f_dwave(kx - 0.5 * Px, ky - 0.5 * Py)
            sig += (g_loc**2) / (w_arr + eps_k(-kx + Px, -ky + Py, tb_108) + 1j * gam)
        return sig

    sig_an_qs = qs_self_energy(k_AN[0], k_AN[1], w_spec)
    sig_tip_qs = qs_self_energy(k_TIP[0], k_TIP[1], w_spec)
    sig_nod_qs = qs_self_energy(k_NOD[0], k_NOD[1], w_spec)

    A_an_qs = (-1.0 / np.pi) * np.imag(1.0 / (w_spec - eps_k(k_AN[0], k_AN[1], tb_108) - sig_an_qs + 1j * 0.5))
    A_tip_qs = (-1.0 / np.pi) * np.imag(1.0 / (w_spec - eps_k(k_TIP[0], k_TIP[1], tb_108) - sig_tip_qs + 1j * 0.5))

    pos_m = w_spec > 5.0
    neg_m = w_spec < -5.0
    pg_pos = float(w_spec[pos_m][np.argmax(A_an_qs[pos_m])])
    pg_neg = float(w_spec[neg_m][np.argmax(A_an_qs[neg_m])])
    i0 = len(w_spec) // 2
    gam_an_qs = float(-np.imag(sig_an_qs[i0]))
    gam_tip_qs = float(-np.imag(sig_tip_qs[i0]))
    gam_nod_qs = float(-np.imag(sig_nod_qs[i0]))

    # Matched uniform d-wave SC gap on the EXACT same true nodal diamond pocket!
    Delta_PG_eff = 0.5 * (pg_pos - pg_neg)
    d_gap_on_pocket = Delta_PG_eff * np.array([0.5 * abs(np.cos(kx) - np.cos(ky)) for (kx, ky) in q1])
    m_ren_ref = regimes['Delta_b_15meV']['m_renormalized_me']
    hbar_wc_20T = (HBAR * EV * 20.0 / (m_ren_ref * ME)) / (1e-3 * EV)

    out['spectral_dichotomy_and_dSC_comparison'] = {
        'xi_PDW_a0': xi_pdw,
        'Delta_PG_pos_meV': pg_pos,
        'Delta_PG_neg_meV': pg_neg,
        'Delta_PG_avg_meV': Delta_PG_eff,
        'A_AN_at_0_over_A_max': float(A_an_qs[i0] / np.max(A_an_qs)),
        'A_AN_at_0_over_A_pos_peak': float(A_an_qs[i0] / np.max(A_an_qs[pos_m])),
        'Gamma_AN_qs_w0_meV': gam_an_qs,
        'Gamma_TIP_qs_w0_meV': gam_tip_qs,
        'Gamma_NOD_qs_w0_meV': gam_nod_qs,
        'damping_ratio_AN_over_TIP_qs': float(gam_an_qs / max(1e-12, gam_tip_qs)),
        'hbar_wc_20T_meV': float(hbar_wc_20T),
        'hbar_wc_over_Delta_PG_20T': float(hbar_wc_20T / Delta_PG_eff),
        'uniform_dSC_matched_Delta_max_meV': float(Delta_PG_eff),
        'uniform_dSC_gap_on_pocket_rms_meV': float(np.sqrt(np.mean(d_gap_on_pocket**2))),
        'uniform_dSC_gap_on_pocket_max_meV': float(np.max(d_gap_on_pocket)),
        'uniform_dSC_gap_over_hbar_wc_20T': float(np.sqrt(np.mean(d_gap_on_pocket**2)) / hbar_wc_20T),
    }

    # 6. Exact ordered bidirectional PDW 36x36 BdG benchmark reproducing Dai-Senthil-Lee (1906.01656 Eq. 1-3, Fig. 2)
    # Commensurate P = 2pi/6, mu = -126 meV, Delta_P = 40 meV, relative phase e^{i*theta} = D_{+x}D_{-x}/(D_{+y}D_{-y}) = -1 -> (1, 1, i, i)
    tb_dsl_fig2 = dict(TB_DSL_BASE, mu=-126.0)
    P_6 = 2.0 * np.pi / 6.0
    DP_fig2 = 40.0
    n_k_bench = 28
    ks_b = np.linspace(0.0, P_6, n_k_bench, endpoint=False)
    even_g = [(ix, iy) for ix in range(6) for iy in range(6) if (ix + iy) % 2 == 0]
    odd_g = [(ix, iy) for ix in range(6) for iy in range(6) if (ix + iy) % 2 == 1]
    o_map = {g: j for j, g in enumerate(odd_g)}
    min_abs_E = np.full(36, 1e9)
    for kx0 in ks_b:
        for ky0 in ks_b:
            H36 = np.zeros((36, 36), dtype=np.complex128)
            for i, (ix, iy) in enumerate(even_g):
                H36[i, i] = eps_k(kx0 + ix * P_6, ky0 + iy * P_6, tb_dsl_fig2)
            for j, (jx, jy) in enumerate(odd_g):
                H36[18 + j, 18 + j] = -eps_k(-kx0 + jx * P_6, -ky0 + jy * P_6, tb_dsl_fig2)
            for i, (ix, iy) in enumerate(even_g):
                kx = kx0 + ix * P_6
                ky = ky0 + iy * P_6
                for (dx, dy, ph) in [(1, 0, 1.0), (-1, 0, 1.0), (0, 1, 1j), (0, -1, 1j)]:
                    j = o_map[((-ix + dx) % 6, (-iy + dy) % 6)]
                    val = 2.0 * DP_fig2 * ph * (np.cos(kx - 0.5 * dx * P_6) - np.cos(ky - 0.5 * dy * P_6))
                    H36[i, 18 + j] += val
                    H36[18 + j, i] += np.conj(val)
            ev = np.linalg.eigvalsh(H36)
            min_abs_E = np.minimum(min_abs_E, np.abs(ev))
    out['ordered_PDW_DSL_1906_01656_benchmark'] = {
        'mu_meV': -126.0,
        'Delta_P_meV': DP_fig2,
        'relative_phase_theta': 'pi',
        'n_grid_reduced_BZ': n_k_bench,
        'central_band_pair_min_abs_E_meV': [float(min_abs_E[17]), float(min_abs_E[18])],
        'next_band_pair_min_gap_meV': [float(min_abs_E[16]), float(min_abs_E[19])],
        'single_gapless_pocket_verified': bool(min_abs_E[18] < 2.0 and min_abs_E[19] > 10.0),
    }

    outdir = os.environ.get('PC003579_OUTDIR', 'work/PC-003579')
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, 'part2_results.json'), 'w') as f:
        json.dump(out, f, indent=2)

    # Print crisp summary
    print('=== PART II SUMMARY (TRUE NODAL DIAMOND POCKET) ===')
    print(f"1. True nodal diamond pocket:")
    print(f"   YBCO p=0.108, Q=0.308*2pi (s-CDW V=20): F={pocket_108['F_Onsager_T']:.1f} T, A/BZ={pocket_108['A_pocket_over_BZ']:.5f}, "
          f"m_band={pocket_108['m_band_me']:.2f} m_e, |fd|={pocket_108['fd_rms']:.3f} [0..{pocket_108['fd_max']:.3f}], dk={pocket_108['dk_span_a0inv']:.3f}/a0")
    print(f"   YBCO p=0.080, Q=2pi/3     (s-CDW V=20): F={pocket_080['F_Onsager_T']:.1f} T, A/BZ={pocket_080['A_pocket_over_BZ']:.5f}, "
          f"m_band={pocket_080['m_band_me']:.2f} m_e, bosons/MDW-cell={out['luttinger_counting']['YBCO_p0.080_commensurate_Q1over3']['bosons_per_MDW_cell']:.3f} (int target 8)")
    print(f"   YBCO p=0.108, Q=0.308*2pi bosons/MDW-cell={out['luttinger_counting']['YBCO_p0.108_Q0.308']['bosons_per_MDW_cell_eff']:.3f} (int target 9)")
    print(f"2. Exact BdG condensate limit check (sigma_q -> 0):")
    for sq, d in out['bdg_static_limit_check']['convergence_sigma_q'].items():
        print(f"   sigma_q={sq}: rel_err={d['rel_err']:.2e}")
    for lbl in ['Delta_b_15meV', 'Delta_b_2.5meV', 'Coex_Ebog_0.28meV']:
        r = regimes[lbl]
        print(f"\n3. Self-energy regime {lbl}:")
        print(f"   Matsubara vs Real Z (T=1K): TIP rel_diff={r['matsubara_crosscheck_T1K']['rel_diff_TIP']:.2e}, AN rel_diff={r['matsubara_crosscheck_T1K']['rel_diff_AN']:.2e}")
        print(f"   N_q conv (Z_TIP): 64={r['convergence_Nq']['64']['Z_TIP']:.6f}, 256={r['convergence_Nq']['256']['Z_TIP']:.6f}, 512={r['convergence_Nq']['512']['Z_TIP']:.6f}, 1024={r['convergence_Nq']['1024']['Z_TIP']:.6f}")
        th = r['thresholds']
        print(f"   Thresholds: AN(kF) Omega_th={th['antinode_kF']['Omega_th_min_meV']:.1f} meV (q0={th['antinode_kF']['q0_mismatch_meV']:.1f}); "
              f"Pocket global min Omega_th={th['pocket_global_min_Omega_th_meV']:.1f} meV, E_act={th['pocket_global_min_E_act_meV']:.1f} meV, q0_mismatch={th['pocket_global_min_q0_mismatch_meV']:.1f} meV")
        print(f"   Z_pocket_avg={r['Z_pocket_avg']:.4f} ({r['Z_pocket_min']:.4f}..{r['Z_pocket_max']:.4f}), m*_ren={r['m_renormalized_me']:.2f} m_e")
        print(f"   Exact Gamma_TIP(T) [meV]: " + ", ".join(f"{g['T_K']}K:{g['Gamma_TIP_meV']:.2e}" for g in r['Gamma_vs_T'] if g['T_K'] in (0.04, 5.0, 15.0, 30.0, 80.0, 120.0)))
    sd = out['spectral_dichotomy_and_dSC_comparison']
    print(f"\n4. Antinodal pseudogap & Uniform d-SC comparison (xi_PDW={xi_pdw} a0):")
    print(f"   Antinodal pseudogap: +{sd['Delta_PG_pos_meV']:.1f} / {sd['Delta_PG_neg_meV']:.1f} meV (avg {sd['Delta_PG_avg_meV']:.1f} meV), A_AN(0)/A_max={sd['A_AN_at_0_over_A_max']:.4f}")
    print(f"   hbar*wc(20T)={sd['hbar_wc_20T_meV']:.2f} meV => hbar*wc/Delta_PG = {sd['hbar_wc_over_Delta_PG_20T']:.4f} (Hsu et al. <= 0.06!)")
    print(f"   Quasistatic damping: Gamma_AN={sd['Gamma_AN_qs_w0_meV']:.2f} meV vs Gamma_TIP={sd['Gamma_TIP_qs_w0_meV']:.3f} meV (ratio={sd['damping_ratio_AN_over_TIP_qs']:.1f}x!)")
    print(f"   Matched uniform d-SC on SAME pocket: Delta_rms={sd['uniform_dSC_gap_on_pocket_rms_meV']:.2f} meV, max={sd['uniform_dSC_gap_on_pocket_max_meV']:.2f} meV (Delta_rms / hbar*wc(20T) = {sd['uniform_dSC_gap_over_hbar_wc_20T']:.2f}!)")
    dsl_b = out['ordered_PDW_DSL_1906_01656_benchmark']
    print(f"\n5. Ordered bidirectional PDW 36x36 BdG benchmark (1906.01656 Fig. 2, mu=-126, DP=40, theta=pi):")
    print(f"   Central band pair min |E|={dsl_b['central_band_pair_min_abs_E_meV'][1]:.2f} meV, next bands gap={dsl_b['next_band_pair_min_gap_meV'][1]:.2f} meV -> single gapless pocket: {dsl_b['single_gapless_pocket_verified']}")


if __name__ == '__main__':
    main()
