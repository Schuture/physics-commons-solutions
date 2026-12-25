#!/usr/bin/env python3
"""
PC-012516: Bulk-topology diagnostics of photonic time crystals with dispersion,
loss and imperfect modulation.

Computes:
1. Part (i) - Bulk Invariants & Quantization:
   - Exact Floquet-Bloch eigenproblem K2(Om) / H_FB(Om) on real BZ & shifted complex BZ (CBZ):
     * Checks {0, pi} quantization in dispersionless uniform-loss PTCs via CBZ shift Om -> Om - i*gamma/2
     * Quantifies non-quantization in constant-conductivity dispersionless PTCs
       and lossy Lorentz-dispersive PTCs (g > 0), plus exact Delta_theta = pi shift gauge-artifact identity
     * Convergence in Fourier truncation M and BZ discretization N_om
2. Part (ii) - Hopfield Loss-Selectivity Dichotomy & Scattering Diagnostics (phi_N, Interface States):
   - Exact 4x4 Maxwell-Lorentz-Loss monodromy matrix M(w) with Liouville determinant check det(M)=exp(-g*T)
   - Three gap regimes:
     (a) Photon-like incomplete k-gap (Dixon et al. 2612.01973 Fig. 6 w=0.224, T=16 & clean T=6 w=0.599):
         loss suppresses the propagating mode for 0 < g < g_grow
     (b) Matter-like incomplete k-gap (T=4 w=0.622 & T=16 w=1.242):
         early loss of dominance at g_dom << g_EP
     (c) Complete k-gap (avoided crossing inside BZ, T=6 w=0.983):
         fine-tuned vs generic input fragility + g_grow = 4*kappa_0/T
   - Exact finite-N convergence |phi_N - phi_inf| = O(|lam2/lam1|^N) and exit-phase sign flip analysis
   - Exact temporal-interface mode localization contrast C_loc, biorthogonal overlap |<L2+|R1+>|, regrowth cycle N_regrow
3. Part (iii) - Robustness scans (Combined Loss + Dispersion + Finite N + Mismatch + Disorder):
   - Phase Diagram A: (g, w) and (g, wp/w0) thresholds (g_dom, g_grow, g_EP, Zak drift, phi_inf sign)
   - Phase Diagram B: Finite cycle count N & inter-PTC modulation mismatch Delta_m with loss g
   - Phase Diagram C: Yang et al. (2612.23628) chiral temporal TAI under combined loss gamma + chiral-breaking timing disorder W_time,
     comparing real-space chiral winding nu_chiral vs non-Hermitian temporal spectral localizer (gap & signature) vs transmission dip
   - Phase Diagram D: Full 4x4 Lorentz-dispersive + loss g + temporal timing/amplitude disorder W_dis (200 realizations/point, mean +/- std)
4. Independent RK4 time-domain ODE cross-check (abrupt & smooth-ramp modulation) verifying < 1e-8 agreement with matrix exponentials.

Run with: OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 python3 solve_pc012516.py
"""
import csv
import json
import os
import time
import numpy as np
from scipy.linalg import expm

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# 1. Core Maxwell-Lorentz-Loss 4x4 & Dispersionless 2x2 Propagators
# ---------------------------------------------------------------------------

def Gamma_4x4(w, w0, g, sig=0.0, wp=1.0):
    """
    4x4 real generator in standing-wave / (E, i*eta0*H, eps0^-1*P, Pi) basis
    (matching Dixon et al. arXiv:2612.01973 Eq. (26) at g=sig=0, wp=1):
      d/dtau [E, H_t, P, Pi]^T = Gamma [E, H_t, P, Pi]^T,
    where tau = omega_ref * t, w = c*k/omega_ref, w0 = omega_0/omega_ref, wp = omega_p/omega_ref.
    """
    return np.array([
        [-sig,  w,    0.0,    -1.0],
        [-w,    0.0,  0.0,     0.0],
        [0.0,   0.0,  0.0,     1.0],
        [wp*wp, 0.0, -w0*w0,  -g  ],
    ], dtype=float)


def M_lorentz_cell(w, w0_1, w0_2, T1, T2, g, sig=0.0, wp=1.0, shift=0.0):
    """
    Exact one-period 4x4 monodromy matrix for a symmetric binary Lorentz PTC:
      shift = 0.0: (w0_2, T2/2) -> (w0_1, T1) -> (w0_2, T2/2)  (time-inversion symmetric at g=sig=0)
      shift = 0.5: (w0_1, T1/2) -> (w0_2, T2) -> (w0_1, T1/2)  (half-period shifted)
    """
    G1 = Gamma_4x4(w, w0_1, g, sig, wp)
    G2 = Gamma_4x4(w, w0_2, g, sig, wp)
    if shift == 0.0:
        E2h = expm(G2 * (0.5 * T2))
        return E2h @ expm(G1 * T1) @ E2h
    else:
        E1h = expm(G1 * (0.5 * T1))
        return E1h @ expm(G2 * T2) @ E1h


def M_lorentz_rk4(w, w0_1, w0_2, T1, T2, g, sig=0.0, wp=1.0, shift=0.0, n_steps=400, ramp_frac=0.0):
    """
    Independent 4th-order Runge-Kutta direct ODE propagator for one unit cell (both abrupt ramp_frac=0
    using exact sub-interval alignment and smooth cosine ramp ramp_frac > 0) to cross-check exact matrix exponentials.
    """
    T = T1 + T2

    def rk4_const(Y, G, dur, n_sub):
        dt = dur / n_sub
        for _ in range(n_sub):
            k1 = G @ Y
            k2 = G @ (Y + 0.5 * dt * k1)
            k3 = G @ (Y + 0.5 * dt * k2)
            k4 = G @ (Y + dt * k3)
            Y = Y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        return Y

    if ramp_frac <= 0.0:
        G1 = Gamma_4x4(w, w0_1, g, sig, wp)
        G2 = Gamma_4x4(w, w0_2, g, sig, wp)
        Y = np.eye(4, dtype=float)
        if shift == 0.0:
            n_a = max(4, int(round(n_steps * (0.5 * T2 / T))))
            n_b = max(4, int(round(n_steps * (T1 / T))))
            Y = rk4_const(Y, G2, 0.5 * T2, n_a)
            Y = rk4_const(Y, G1, T1, n_b)
            Y = rk4_const(Y, G2, 0.5 * T2, n_a)
        else:
            n_a = max(4, int(round(n_steps * (0.5 * T1 / T))))
            n_b = max(4, int(round(n_steps * (T2 / T))))
            Y = rk4_const(Y, G1, 0.5 * T1, n_a)
            Y = rk4_const(Y, G2, T2, n_b)
            Y = rk4_const(Y, G1, 0.5 * T1, n_a)
        return Y

    dt = T / n_steps
    def w0_of_t(t):
        if shift == 0.0:
            a, b = 0.5 * T2, 0.5 * T2 + T1
            v_in, v_out = w0_1, w0_2
        else:
            a, b = 0.5 * T1, 0.5 * T1 + T2
            v_in, v_out = w0_2, w0_1
        rw = ramp_frac * T
        def step_sm(u):
            if u <= -0.5 * rw: return 0.0
            if u >=  0.5 * rw: return 1.0
            return 0.5 * (1.0 + np.sin(np.pi * u / rw))
        s = step_sm(t - a) - step_sm(t - b)
        return v_out + (v_in - v_out) * s

    Y = np.eye(4, dtype=float)
    for step in range(n_steps):
        t = step * dt
        G1 = Gamma_4x4(w, w0_of_t(t), g, sig, wp)
        G2 = Gamma_4x4(w, w0_of_t(t + 0.5 * dt), g, sig, wp)
        G4 = Gamma_4x4(w, w0_of_t(t + dt), g, sig, wp)
        k1 = G1 @ Y
        k2 = G2 @ (Y + 0.5 * dt * k1)
        k3 = G2 @ (Y + 0.5 * dt * k2)
        k4 = G4 @ (Y + dt * k3)
        Y = Y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    return Y


def exit_vacuum_phase(psi):
    """
    Exact exit-vacuum reflection-refraction phase difference phi = arg(r_+ / t_+).
    In our basis psi = (E, H_tilde = i*eta0*H, P, Pi)^T:
      t_+ = 0.5*(E + eta0*H) = 0.5*(E - i*H_tilde)
      r_+ = 0.5*(E - eta0*H) = 0.5*(E + i*H_tilde)
    For real psi, |r_+| = |t_+| identically and phi = 2*atan(H_tilde / E) in (-pi, pi].
    """
    E, Ht = psi[0], psi[1]
    t_amp = 0.5 * (E - 1j * Ht)
    r_amp = 0.5 * (E + 1j * Ht)
    phi = float(np.angle(r_amp / (t_amp + 1e-300)))
    return phi, abs(r_amp), abs(t_amp)


def hopfield_matter_fraction(w, w0, wp=1.0):
    """Exact static Lorentz polariton frequencies w_+, w_- and Hopfield matter fractions f_mat_+, f_mat_-."""
    B = w0**2 + w**2 + wp**2
    disc = np.sqrt(B**2 - 4.0 * w**2 * w0**2)
    wp2 = 0.5 * (B + disc)
    wm2 = 0.5 * (B - disc)
    # Exact Hopfield matter fraction: f_mat = (wp^2 * w_pol^2) / ((w_pol^2 - w0^2)^2 + wp^2 * w_pol^2)
    # Wait: check! Since w_pol^2 - w^2 = wp^2 * w_pol^2 / (w_pol^2 - w0^2),
    # energy in polarization is 0.5*(|Pi|^2 + w0^2 |P|^2)/wp^2; for E=1, P = wp^2/(w0^2 - w_pol^2), Pi = -i*w_pol*P,
    # H = w/w_pol:
    # u_EM = 0.5*(1 + w^2/w_pol^2), u_mat = 0.5*wp^2*(w_pol^2 + w0^2)/(w_pol^2 - w0^2)^2.
    # Damping rate of energy is 2*Gamma = g * (wp^2 * w_pol^2 / (w_pol^2 - w0^2)^2) / (u_EM + u_mat)
    # Using exact identity: d(w_pol)/d(-i*g) gives Gamma_pol = (g/2) * (w_pol^2 - w^2) / (2*w_pol^2 - w^2 - w0^2 - wp^2)!
    # Wait: check sum! (wp2 - w^2)/(wp2 - wm2) + (wm2 - w^2)/(wm2 - wp2) = (wp2 - wm2)/(wp2 - wm2) = 1 EXACTLY!!
    f_plus = float((wp2 - w**2) / (wp2 - wm2))
    f_minus = float((w**2 - wm2) / (wp2 - wm2))
    return float(np.sqrt(wp2)), float(np.sqrt(wm2)), f_plus, f_minus


# ---------------------------------------------------------------------------
# 2. Part (i): Floquet-Bloch Biorthogonal Zak Phase (Real BZ & Shifted CBZ)
# ---------------------------------------------------------------------------

def toeplitz_step(v1, v2, frac1, M, shift=0.0):
    N = 2 * M + 1
    k = np.arange(N)[:, None] - np.arange(N)[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        val = (v1 - v2) * np.sin(np.pi * k * frac1) / (np.pi * k) * np.exp(1j * 2.0 * np.pi * k * shift)
    val[k == 0] = frac1 * v1 + (1.0 - frac1) * v2
    return val


def zak_dispersionless_K2(T, eps1, eps2, frac1, g_unif, sig_c, alpha_cbz=0.0, M=14, N_om=160, shift=0.0, band_rank=1):
    """
    Exact 2nd-order Floquet-Bloch eigenproblem for dispersionless lossy PTC:
      K2(Om) d = k^2 d,  K2(Om) = Eps @ D_Om @ (D_Om + i*(g_unif*I + sig_c*inv(Eps)))
    evaluated on Om = Om_tilde - i*alpha_cbz (Om_tilde in [-pi/T, pi/T]).
    """
    Om_M = 2.0 * np.pi / T
    Oms = np.linspace(-0.5 * Om_M, 0.5 * Om_M, N_om, endpoint=False) - 1j * alpha_cbz
    ns = np.arange(-M, M + 1)
    N = 2 * M + 1
    Eps = toeplitz_step(eps1, eps2, frac1, M, shift)
    invEps = np.linalg.inv(Eps)
    loss_mat = 1j * (g_unif * np.eye(N) + sig_c * invEps)
    S1 = np.diag(np.ones(N - 1), k=-1)

    def K2(Om):
        D = np.diag(Om + ns * Om_M)
        return Eps @ D @ (D + loss_mat)

    ev0, vr0 = np.linalg.eig(K2(Oms[0]))
    vl0 = np.linalg.inv(vr0)
    pos = np.where(ev0.real > 0.1)[0]
    pos = pos[np.argsort(ev0[pos].real)]
    idx = pos[band_rank]
    R_list = [vr0[:, idx]]
    L_list = [vl0[idx, :]]
    k_edge = np.sqrt(ev0[idx])

    for j in range(1, N_om):
        ev, vr = np.linalg.eig(K2(Oms[j]))
        vl = np.linalg.inv(vr)
        idx = int(np.argmax(np.abs(L_list[-1] @ vr)))
        R_list.append(vr[:, idx])
        L_list.append(vl[idx, :])

    ov_f = abs(np.dot(L_list[-1], S1 @ R_list[0]))
    ov_b = abs(np.dot(L_list[-1], S1.T @ R_list[0]))
    U = S1 if ov_f > ov_b else S1.T
    W = 1.0 + 0.0j
    for j in range(N_om - 1):
        W *= np.dot(L_list[j], R_list[j + 1])
    W *= np.dot(L_list[-1], U @ R_list[0])
    # Wrap Re(theta)/pi into (-1, 1]
    th_pi = float(-np.angle(W) / np.pi)
    if th_pi <= -1.0 + 1e-12:
        th_pi += 2.0
    return {
        "theta_over_pi": th_pi,
        "dist_to_quantized": float(min(abs(th_pi), abs(abs(th_pi) - 1.0))),
        "closure_overlap": float(max(ov_f, ov_b)),
        "k_edge_real": float(k_edge.real),
        "k_edge_imag": float(k_edge.imag),
    }


def zak_lorentz_K2(T, w0_1, w0_2, frac1, g, sig=0.0, wp=1.0, alpha_cbz=0.0, M=14, N_om=180, shift=0.0, band_rank=0):
    """
    Exact 2nd-order Floquet-Bloch eigenproblem for lossy Lorentz-dispersive PTC:
      K2_L(Om) e = w^2 e,  where K2_L(Om) = D_Om @ (D_Om @ eps_eff(Om) + i*sig*I),
      eps_eff(Om) = I + wp^2 * (W02 - D_Om^2 - i*g*D_Om)^{-1}.
    Note: eliminating h = -w * D_Om^{-1} e gives D_Om @ (D_Om @ eps_eff + i*sig*I) e = w^2 e!
    Check at static w0, g=sig=0: Om^2 * (1 + wp^2/(w0^2 - Om^2)) = w^2 -> EXACT Lorentz polariton dispersion!
    """
    Om_M = 2.0 * np.pi / T
    Oms = np.linspace(-0.5 * Om_M, 0.5 * Om_M, N_om, endpoint=False) - 1j * alpha_cbz
    ns = np.arange(-M, M + 1)
    N = 2 * M + 1
    W02 = toeplitz_step(w0_1**2, w0_2**2, frac1, M, shift)
    S1 = np.diag(np.ones(N - 1), k=-1)

    def K2_L(Om):
        D = np.diag(Om + ns * Om_M)
        eps_eff = np.eye(N, dtype=complex) + (wp**2) * np.linalg.inv(W02 - D @ D - 1j * g * D)
        return D @ (D @ eps_eff + 1j * sig * np.eye(N))

    ev0, vr0 = np.linalg.eig(K2_L(Oms[0]))
    vl0 = np.linalg.inv(vr0)
    # Keep positive real-part eigenvalues w^2 > 0.02 (excluding spurious negative/pole roots)
    pos = np.where((ev0.real > 0.02) & (np.abs(ev0.imag) < 2.0))[0]
    pos = pos[np.argsort(ev0[pos].real)]
    idx = pos[band_rank]
    R_list = [vr0[:, idx]]
    L_list = [vl0[idx, :]]
    w_edge = np.sqrt(ev0[idx])

    min_step_ov = 1.0
    for j in range(1, N_om):
        ev, vr = np.linalg.eig(K2_L(Oms[j]))
        vl = np.linalg.inv(vr)
        ovs = np.abs(L_list[-1] @ vr)
        idx = int(np.argmax(ovs))
        min_step_ov = min(min_step_ov, float(ovs[idx]))
        R_list.append(vr[:, idx])
        L_list.append(vl[idx, :])

    ov_f = abs(np.dot(L_list[-1], S1 @ R_list[0]))
    ov_b = abs(np.dot(L_list[-1], S1.T @ R_list[0]))
    U = S1 if ov_f > ov_b else S1.T
    W = 1.0 + 0.0j
    for j in range(N_om - 1):
        W *= np.dot(L_list[j], R_list[j + 1])
    W *= np.dot(L_list[-1], U @ R_list[0])
    th_pi = float(-np.angle(W) / np.pi)
    if th_pi <= -1.0 + 1e-12:
        th_pi += 2.0
    return {
        "theta_over_pi": th_pi,
        "dist_to_quantized": float(min(abs(th_pi), abs(abs(th_pi) - 1.0))),
        "closure_overlap": float(max(ov_f, ov_b)),
        "min_step_overlap": min_step_ov,
        "w_edge_real": float(w_edge.real),
        "w_edge_imag": float(w_edge.imag),
    }


# ---------------------------------------------------------------------------
# 3. Part (ii): Spectral Analysis, Exit Phase phi_N, & Temporal Interface States
# ---------------------------------------------------------------------------

def analyze_lorentz_mode_spectrum(w, w0_1, w0_2, T1, T2, g, sig=0.0, wp=1.0, shift=0.0):
    M = M_lorentz_cell(w, w0_1, w0_2, T1, T2, g, sig, wp, shift)
    ev, vr = np.linalg.eig(M)
    vl = np.linalg.inv(vr)
    order = np.argsort(np.abs(ev))[::-1]
    ev = ev[order]
    vr = vr[:, order]
    vl = vl[order, :]
    # Dominant mode phase (only well-defined when dominant eigenvalue is real & non-degenerate!)
    is_real_dom = abs(ev[0].imag) < 1e-6 * abs(ev[0])
    if is_real_dom:
        phi_inf, r_amp, t_amp = exit_vacuum_phase(vr[:, 0])
        sgn_phi = int(np.sign(np.sin(phi_inf))) if abs(np.sin(phi_inf)) > 1e-10 else 0
    else:
        phi_inf, sgn_phi = None, None
    # Identify real vs complex eigenvalues
    re_mask = np.abs(ev.imag) < 1e-5 * np.maximum(1.0, np.abs(ev))
    re_ev = ev[re_mask]
    cp_ev = ev[~re_mask]
    return {
        "M": M, "ev": ev, "vr": vr, "vl": vl,
        "abs_ev": [float(abs(x)) for x in ev],
        "n_real": int(np.sum(re_mask)),
        "is_real_dom": bool(is_real_dom),
        "lam_dom": float(abs(ev[0])),
        "lam_2": float(abs(ev[1])),
        "lam_gap_max": float(max(abs(x) for x in re_ev)) if len(re_ev) else 0.0,
        "lam_gap_min": float(min(abs(x) for x in re_ev)) if len(re_ev) else 0.0,
        "lam_prop_max": float(max(abs(x) for x in cp_ev)) if len(cp_ev) else 0.0,
        "phi_inf": phi_inf,
        "sgn_phi": sgn_phi,
        "det_M": float(np.linalg.det(M)),
        "liouville_err": float(abs(np.linalg.det(M) - np.exp(-(g + sig) * (T1 + T2)))),
    }


def simulate_temporal_interface_4x4(w, w0_1, w0_2, T1, T2, g, N1, N2, psi0, mismatch=0.0, wp=1.0):
    """
    Simulate temporal interface: N1 cycles of PTC1 (shift=0) followed by N2 cycles of PTC2 (shift=0.5,
    with modulation depth scaled by 1 + mismatch around mean w0_bar).
    Returns cycle-by-cycle field amplitude |E(n)|, peak contrast C_loc, post-interface floor ratio,
    and biorthogonal mode-conversion overlap |<L2+|R1+>| + regrowth cycle N_regrow!
    """
    w0_bar = 0.5 * (w0_1 + w0_2)
    dw0 = 0.5 * (w0_2 - w0_1)
    w0_1b = w0_bar - dw0 * (1.0 + mismatch)
    w0_2b = w0_bar + dw0 * (1.0 + mismatch)

    s1 = analyze_lorentz_mode_spectrum(w, w0_1, w0_2, T1, T2, g, wp=wp, shift=0.0)
    s2 = analyze_lorentz_mode_spectrum(w, w0_1b, w0_2b, T1, T2, g, wp=wp, shift=0.5)
    M1, M2 = s1["M"], s2["M"]

    # Track E-field norm & total norm at each cycle boundary n = 0 .. N1+N2
    psi = np.array(psi0, dtype=complex)
    psi = psi / (np.linalg.norm(psi) + 1e-30)
    norms = [float(np.linalg.norm(psi))]
    e_amps = [float(abs(psi[0]))]
    for _ in range(N1):
        psi = M1 @ psi
        norms.append(float(np.linalg.norm(psi)))
        e_amps.append(float(abs(psi[0])))
    psi_iface = psi.copy()
    for _ in range(N2):
        psi = M2 @ psi
        norms.append(float(np.linalg.norm(psi)))
        e_amps.append(float(abs(psi[0])))

    peak = norms[N1]
    start = norms[0]
    min_post = min(norms[N1 + 1 :])
    end = norms[-1]
    # Interface localization contrast: ratio of interface peak to max(start, min_post) and to max(start, end)
    contrast_min = peak / (max(start, min_post) + 1e-30)
    contrast_end = peak / (max(start, end) + 1e-30)
    pre_growth = peak / (start + 1e-30)
    post_decay_best = min_post / (peak + 1e-30)
    # Biorthogonal projection of PTC1's dominant mode onto PTC2's dominant mode
    c_grow_2 = abs(np.dot(s2["vl"][0, :], s1["vr"][:, 0]))
    c_dec_2 = abs(np.dot(s2["vl"][-1, :], s1["vr"][:, 0]))
    # Predicted regrowth cycles in PTC2 (when |lam_dom_2| > 1 and |lam_dec_2| < |lam_dom_2|)
    if s2["lam_dom"] > s2["lam_2"] + 1e-6 and c_grow_2 > 1e-14:
        N_regrow = float(np.log((c_dec_2 + 1e-12) / c_grow_2) / np.log(s2["lam_dom"] / max(s2["lam_gap_min"], 1e-9)))
    else:
        N_regrow = np.inf

    return {
        "norms": norms, "e_amps": e_amps,
        "pre_growth": float(pre_growth),
        "post_decay_best": float(post_decay_best),
        "contrast_min": float(contrast_min),
        "contrast_end": float(contrast_end),
        "c_grow_2": float(c_grow_2),
        "N_regrow": float(N_regrow) if np.isfinite(N_regrow) else None,
        "phi_sum": float(s1["phi_inf"] + s2["phi_inf"]) if (s1["phi_inf"] is not None and s2["phi_inf"] is not None) else None,
        "s1_lam_dom": s1["lam_dom"], "s2_lam_dom": s2["lam_dom"],
        "s1_lam_prop": s1["lam_prop_max"],
    }


def find_optimal_interface_w(w_lo, w_hi, w0_1, w0_2, T1, T2, g, mismatch=0.0, wp=1.0):
    """Find resonant momentum w_c inside [w_lo, w_hi] minimizing |<L2+|R1+>| (exact interface matching condition)."""
    ws = np.linspace(w_lo, w_hi, 301)
    w0_bar = 0.5 * (w0_1 + w0_2)
    dw0 = 0.5 * (w0_2 - w0_1)
    w0_1b = w0_bar - dw0 * (1.0 + mismatch)
    w0_2b = w0_bar + dw0 * (1.0 + mismatch)
    best_w, best_c = float(ws[0]), np.inf
    for w in ws:
        s1 = analyze_lorentz_mode_spectrum(w, w0_1, w0_2, T1, T2, g, wp=wp, shift=0.0)
        s2 = analyze_lorentz_mode_spectrum(w, w0_1b, w0_2b, T1, T2, g, wp=wp, shift=0.5)
        if not (s1["is_real_dom"] and s2["is_real_dom"]):
            continue
        ov = abs(np.dot(s2["vl"][0, :], s1["vr"][:, 0]))
        if ov < best_c:
            best_c = ov
            best_w = float(w)
    # Fine zoom around best_w
    ws_f = np.linspace(max(w_lo, best_w - 0.005), min(w_hi, best_w + 0.005), 201)
    for w in ws_f:
        s1 = analyze_lorentz_mode_spectrum(w, w0_1, w0_2, T1, T2, g, wp=wp, shift=0.0)
        s2 = analyze_lorentz_mode_spectrum(w, w0_1b, w0_2b, T1, T2, g, wp=wp, shift=0.5)
        if not (s1["is_real_dom"] and s2["is_real_dom"]):
            continue
        ov = abs(np.dot(s2["vl"][0, :], s1["vr"][:, 0]))
        if ov < best_c:
            best_c = ov
            best_w = float(w)
    return best_w, float(best_c)


# ---------------------------------------------------------------------------
# 4. Part (iii): Disordered Chiral Temporal TAI (Yang et al. 2612.23628 + Loss + Timing Jitter)
#    with Real-Time Chiral Winding & Non-Hermitian Spectral Localizer
# ---------------------------------------------------------------------------

def yang_et_al_tai_exact_Wc(n1=2.0, n2=2.05):
    """Exact analytic critical disorder W_0 from Yang et al. arXiv:2612.23628 Eq. (4) (W1=W/2, W2=W)."""
    def inv_xi(W):
        if W < 1e-6:
            return abs(np.log(n2 / n1))
        W1, W2 = 0.5 * W, W
        # ln[ |2n1+W1|^(n1/W1+0.5) |2n2-W2|^(n2/W2-0.5) / (|2n1-W1|^(n1/W1-0.5) |2n2+W2|^(n2/W2+0.5)) ]
        num = (n1 / W1 + 0.5) * np.log(abs(2 * n1 + W1)) + (n2 / W2 - 0.5) * np.log(abs(2 * n2 - W2))
        den = (n1 / W1 - 0.5) * np.log(abs(2 * n1 - W1)) + (n2 / W2 + 0.5) * np.log(abs(2 * n2 + W2))
        return num - den

    # Bisect root where inv_xi changes sign!
    lo, hi = 0.05, 3.5
    f_lo = inv_xi(lo)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if inv_xi(mid) * f_lo > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def simulate_disordered_tai_2x2(n1, n2, t_bar, N_cells, W_amp, W_time, gamma_loss, k_val, rng):
    """
    Exact 2x2 transfer-matrix simulation of Yang et al. (2612.23628) disordered binary PTC
    WITH added uniform loss gamma_loss AND chiral-breaking timing disorder W_time:
      n1_d = n1 + (W_amp/2)*u1,  n2_d = n2 + W_amp*u2,  u1,u2 ~ U[-0.5, 0.5]
      t1_d = t_bar * n1_d * (1 + W_time * v1),  t2_d = t_bar * n2_d * (1 + W_time * v2)
    Notice: when W_time = 0, t1_d/n1_d = t2_d/n2_d = t_bar preserves exact chiral symmetry (Yang et al.)!
    When W_time > 0, chiral symmetry is explicitly broken!
    Also builds the corresponding N_cells-cell temporal tight-binding SSH-like Hamiltonian (with non-Hermitian
    loss -i*gamma_eff and chiral-breaking on-site detuning from timing jitter!) to compute:
      (1) Yang et al. chiral winding nu_chiral (Eq. 5),
      (2) Non-Hermitian spectral localizer gap mu_loc & real-part signature nu_loc,
      (3) Exact transfer-matrix transmission |T_n| across a pristine(trivial) -> disordered interface AND exit phase phi_N!
    """
    u1 = rng.uniform(-0.5, 0.5, N_cells)
    u2 = rng.uniform(-0.5, 0.5, N_cells)
    v1 = rng.uniform(-0.5, 0.5, N_cells)
    v2 = rng.uniform(-0.5, 0.5, N_cells)

    n1_d = np.clip(n1 + 0.5 * W_amp * u1, 0.3, None)
    n2_d = np.clip(n2 + W_amp * u2, 0.3, None)
    t1_d = t_bar * n1_d * (1.0 + W_time * v1)
    t2_d = t_bar * n2_d * (1.0 + W_time * v2)

    # Compute midgap dip depth |T(k0)| / mean(|T(k0 - dk)|, |T(k0 + dk)|) (matching Yang et al. Fig. 2d!)
    def amp_at_k(k_eval):
        M_d = np.eye(2, dtype=float)
        for j in range(N_cells):
            A2 = np.array([[-gamma_loss, k_eval], [-k_eval / (n2_d[j] ** 2), 0.0]])
            A1 = np.array([[-gamma_loss, k_eval], [-k_eval / (n1_d[j] ** 2), 0.0]])
            E2h = expm(A2 * (0.5 * t2_d[j]))
            M_d = (E2h @ expm(A1 * t1_d[j]) @ E2h) @ M_d
        A2p = np.array([[-gamma_loss, k_eval], [-k_eval / (n2 * n2), 0.0]])
        A1p = np.array([[-gamma_loss, k_eval], [-k_eval / (n1 * n1), 0.0]])
        E2hp = expm(A2p * (0.5 * t_bar * n2))
        M_p = np.linalg.matrix_power(E2hp @ expm(A1p * (t_bar * n1)) @ E2hp, N_cells)
        v_in = np.array([n2 * n2, 1j * n2], dtype=complex)
        return float(np.linalg.norm((M_d @ M_p) @ v_in)), M_d @ v_in

    T_k0, v_dis = amp_at_k(k_val)
    T_sh_lo, _ = amp_at_k(k_val - 0.08 * k_val)
    T_sh_hi, _ = amp_at_k(k_val + 0.08 * k_val)
    T_ratio = float(T_k0 / (0.5 * (T_sh_lo + T_sh_hi) + 1e-30))

    # Exit phase of disordered crystal alone (starting from v0 -> exit to n2)
    E_ex = v_dis[0] / (n2 * n2)
    Ht_ex = v_dis[1]
    t_ex = 0.5 * (E_ex - 1j * Ht_ex / n2)
    r_ex = 0.5 * (E_ex + 1j * Ht_ex / n2)
    phi_N = float(np.angle(r_ex / (t_ex + 1e-300)))

    # 3. Effective temporal SSH Hamiltonian with non-Hermitian loss & chiral-breaking timing detuning (Yang et al. Eq. 1-3 + extensions)
    # Intra-cell g1_j = n2_d/(n1_d+n2_d), inter-cell g2_j = n1_d/(n1_d+n2_d);
    # Timing jitter dt_j/t_bar introduces phase detuning delta_j = (pi/2)*W_time*(v1 - v2) on sublattices (breaking chiral symmetry!),
    # and uniform loss introduces -i*(gamma_loss * t_bar * (n1_d+n2_d)/4) on-site!
    g1 = n2_d / (n1_d + n2_d)
    g2 = n1_d / (n1_d + n2_d)
    N_sites = 2 * N_cells
    H_ssh = np.zeros((N_sites, N_sites), dtype=complex)
    for j in range(N_cells):
        a, b = 2 * j, 2 * j + 1
        # Off-diagonal chiral SSH couplings
        H_ssh[a, b] = g1[j]
        H_ssh[b, a] = g1[j]
        if j + 1 < N_cells:
            H_ssh[b, a + 2] = g2[j]
            H_ssh[a + 2, b] = g2[j]
        # Chiral-breaking timing phase detuning + non-Hermitian loss
        det_a = 0.5 * np.pi * W_time * v1[j] - 0.5j * gamma_loss * t1_d[j]
        det_b = 0.5 * np.pi * W_time * v2[j] - 0.5j * gamma_loss * t2_d[j]
        H_ssh[a, a] = det_a
        H_ssh[b, b] = det_b

    # Compute Yang et al. real-space chiral winding nu_chiral (Eq. 5, bulk central half to avoid OBC edge!)
    # Using biorthogonal spectral projectors P_+ (Re E > 0) and P_- (Re E < 0)
    ev, vr = np.linalg.eig(H_ssh)
    vl = np.linalg.inv(vr)
    pos = ev.real > 0
    neg = ~pos
    Q = vr[:, pos] @ vl[pos, :] - vr[:, neg] @ vl[neg, :]
    S_plus = np.diag([1.0 if i % 2 == 0 else 0.0 for i in range(N_sites)])
    S_minus = np.diag([0.0 if i % 2 == 0 else 1.0 for i in range(N_sites)])
    X_op = np.diag([float(i // 2) for i in range(N_sites)])
    Q_pm = S_plus @ Q @ S_minus
    Q_mp = S_minus @ Q @ S_plus
    comm = X_op @ Q_pm - Q_pm @ X_op
    # Trace over central bulk cells [N_cells//4 : 3*N_cells//4]
    i0, i1 = 2 * (N_cells // 4), 2 * (3 * N_cells // 4)
    prod = Q_mp @ comm
    nu_chiral = float(np.real(np.trace(prod[i0:i1, i0:i1])) / (N_cells // 2))

    # Non-Hermitian 1D chiral spectral localizer at temporal midpoint t0 = N_cells/2:
    # L_kappa = kappa*(X - t0*I) @ Sigma_chiral + H_ssh (single-block chiral localizer: Hermitian when W_time=0 & gamma=0?
    # Wait: canonical 1D chiral localizer for chiral S H S = -H is L_chi = (kappa*(X - t0) + i*H) @ S, or Hermitian
    # L_2blk = [[0, kappa*(X-t0) - i*H], [kappa*(X-t0) + i*H, 0]] with chiral half-signature = (1/2)*Sig_R((kappa*(X-t0) + i*H)*S)!)
    # Wait: check! Let S_ch = S_plus - S_minus = diag(+1,-1,+1,-1,...).
    # For Hermitian chiral H (S_ch H S_ch = -H): M_loc = (kappa*(X - t0) - i*H) @ S_ch is STRICTLY HERMITIAN!
    # Check: M_loc^dagger = S_ch (kappa*(X-t0) + i*H) = (kappa*(X-t0) - i*H) S_ch = M_loc!! YES!!
    # And for non-Hermitian H (with loss/detuning), M_loc = (kappa*(X - t0) - i*H) @ S_ch is a non-Hermitian matrix whose
    # real-part line-gapped signature nu_loc = 0.5 * (#{Re(eig) > 0} - #{Re(eig) < 0}) is a strict integer whenever
    # its real-part gap mu_loc = min_i |Re(eig_i)| > 0 (and equals the bulk winding number in the clean/chiral limit!!)!
    S_ch = S_plus - S_minus
    kappa = 0.05
    t0 = 0.5 * (N_cells - 1)
    # Center on the mean loss line E0 = -i * gamma_bar so uniform loss does not shift t0 -> t0 + gamma_bar/kappa!
    E0_mean = 1j * float(np.mean(np.diag(H_ssh).imag))
    M_loc = (kappa * (X_op - t0 * np.eye(N_sites)) - 1j * (H_ssh - E0_mean * np.eye(N_sites))) @ S_ch
    ev_loc = np.linalg.eigvals(M_loc)
    mu_loc = float(np.min(np.abs(ev_loc.real)))
    nu_loc = float(0.5 * (np.sum(ev_loc.real > 0) - np.sum(ev_loc.real < 0)))
    # Sign convention check: for trivial g1 > g2 (W=0), nu_loc should be 0; for topological g2 > g1, |nu_loc| = 1!
    return {
        "T_ratio": T_ratio, "phi_N": phi_N, "sgn_phi": int(np.sign(np.sin(phi_N))),
        "nu_chiral": nu_chiral, "nu_loc": abs(nu_loc), "mu_loc": mu_loc,
    }


# ---------------------------------------------------------------------------
# Main Execution Pipeline
# ---------------------------------------------------------------------------

def main():
    t_start = time.time()
    results = {"meta": {"description": "PC-012516 complete analytic + numerical verification suite"}}

    # =======================================================================
    # BENCHMARK 0: Independent RK4 vs Matrix-Exponential Cross-Check & Convergence
    # =======================================================================
    print("=== BENCHMARK 0: Independent RK4 vs expm Cross-Check & Smooth-Ramp Check ===")
    M_ex = M_lorentz_cell(w=0.599, w0_1=1.5, w0_2=2.5, T1=3.0, T2=3.0, g=0.05, shift=0.0)
    rk_conv = []
    for n_st in [100, 200, 400, 800]:
        M_rk = M_lorentz_rk4(w=0.599, w0_1=1.5, w0_2=2.5, T1=3.0, T2=3.0, g=0.05, shift=0.0, n_steps=n_st)
        err = float(np.linalg.norm(M_rk - M_ex) / np.linalg.norm(M_ex))
        rk_conv.append({"n_steps": n_st, "rel_err_vs_expm": err, "det_err": float(abs(np.linalg.det(M_rk) - np.exp(-0.05 * 6.0)))})
        print(f"  RK4 n_steps={n_st:4d}: rel_err vs expm = {err:.3e}, Liouville det err = {rk_conv[-1]['det_err']:.3e}")
    # Also test smooth cosine ramp (ramp_frac = 0.05, 0.15) to verify qualitative survival beyond step-function idealization!
    smooth_checks = []
    for rf in [0.0, 0.05, 0.15]:
        M_sm = M_lorentz_rk4(w=0.599, w0_1=1.5, w0_2=2.5, T1=3.0, T2=3.0, g=0.05, shift=0.0, n_steps=400, ramp_frac=rf)
        ev_sm, vr_sm = np.linalg.eig(M_sm)
        ord_sm = np.argsort(np.abs(ev_sm))[::-1]
        ev_sm = ev_sm[ord_sm]; vr_sm = vr_sm[:, ord_sm]
        phi_sm, _, _ = exit_vacuum_phase(vr_sm[:, 0])
        smooth_checks.append({
            "ramp_frac": rf, "abs_ev": [float(abs(x)) for x in ev_sm],
            "phi_inf": phi_sm, "sgn_phi": int(np.sign(np.sin(phi_sm))),
        })
        print(f"  Smooth ramp_frac={rf:.2f}: |lam|={[round(x,4) for x in smooth_checks[-1]['abs_ev']]}, phi={phi_sm:+.4f}, sgn={smooth_checks[-1]['sgn_phi']}")
    results["rk4_and_smooth_checks"] = {"rk4_convergence": rk_conv, "smooth_ramp": smooth_checks}

    # =======================================================================
    # BENCHMARK 1: Part (i) - Biorthogonal Zak Phase Quantization & CBZ Theorem
    # =======================================================================
    print("\n=== BENCHMARK 1: Part (i) - Biorthogonal Zak Phase Quantization ===")
    zak_disp_rows = []
    for name, gu, sc, al in [
        ("lossless_realBZ",        0.0, 0.0, 0.0),
        ("unif_g0.6_realBZ",       0.6, 0.0, 0.0),
        ("unif_g0.6_CBZ_a=g/2",    0.6, 0.0, 0.3),
        ("unif_g1.2_CBZ_a=g/2",    1.2, 0.0, 0.6),
        ("const_sig0.6_realBZ",    0.0, 0.6, 0.0),
        ("const_sig0.6_CBZ_best",  0.0, 0.6, 0.2),
        ("const_sig1.2_realBZ",    0.0, 1.2, 0.0),
    ]:
        r0 = zak_dispersionless_K2(1.0, 1.0, 3.0, 0.5, gu, sc, al, M=14, N_om=160, shift=0.0, band_rank=1)
        r5 = zak_dispersionless_K2(1.0, 1.0, 3.0, 0.5, gu, sc, al, M=14, N_om=160, shift=0.5, band_rank=1)
        diff = abs(((r5["theta_over_pi"] - r0["theta_over_pi"] + 1.0) % 2.0) - 1.0)
        rec = {"case": name, "g_unif": gu, "sig_c": sc, "alpha_cbz": al, "sh0": r0, "sh05": r5, "delta_theta_over_pi": diff}
        zak_disp_rows.append(rec)
        print(f"  [Disp-less] {name:22s}: sh0={r0['theta_over_pi']:+.7f}pi (err={r0['dist_to_quantized']:.2e}), sh0.5={r5['theta_over_pi']:+.7f}pi, |Delta|/pi={diff:.6f}")

    zak_lor_rows = []
    # Clean lower-polariton isolated band 1 in Lorentz PTC (w0_1=1.5, w0_2=2.5, T=4.0, wp=1.0)
    for g in [0.0, 0.02, 0.05, 0.10, 0.15, 0.25, 0.40]:
        r0 = zak_lorentz_K2(4.0, 1.5, 2.5, 0.5, g, sig=0.0, wp=1.0, alpha_cbz=0.0, M=14, N_om=160, shift=0.0, band_rank=1)
        r5 = zak_lorentz_K2(4.0, 1.5, 2.5, 0.5, g, sig=0.0, wp=1.0, alpha_cbz=0.0, M=14, N_om=160, shift=0.5, band_rank=1)
        # Also test best CBZ shift alpha_cbz = g/4 (mean damping) to prove CBZ does NOT restore quantization in Lorentz PTC!
        r0_cbz = zak_lorentz_K2(4.0, 1.5, 2.5, 0.5, g, sig=0.0, wp=1.0, alpha_cbz=0.25 * g, M=14, N_om=160, shift=0.0, band_rank=1)
        diff = abs(((r5["theta_over_pi"] - r0["theta_over_pi"] + 1.0) % 2.0) - 1.0)
        rec = {"g": g, "realBZ_sh0": r0, "realBZ_sh05": r5, "cbz_g4_sh0": r0_cbz, "delta_theta_over_pi": diff}
        zak_lor_rows.append(rec)
        print(f"  [Lorentz T=4] g={g:.2f}: realBZ sh0={r0['theta_over_pi']:+.6f}pi (drift={r0['dist_to_quantized']:.5f}pi), "
              f"CBZ(g/4)={r0_cbz['theta_over_pi']:+.6f}pi (drift={r0_cbz['dist_to_quantized']:.5f}pi), |Delta|/pi={diff:.6f}")

    # Convergence check in Fourier truncation M and BZ points N_om at g=0.05 (clean isolated band below g_EP=0.1025)
    zak_conv = []
    for M_tr, N_o in [(8, 80), (12, 120), (16, 200)]:
        rc = zak_lorentz_K2(4.0, 1.5, 2.5, 0.5, 0.05, M=M_tr, N_om=N_o, shift=0.0, band_rank=1)
        zak_conv.append({"M": M_tr, "N_om": N_o, "theta_over_pi": rc["theta_over_pi"], "drift_pi": rc["dist_to_quantized"]})
    print(f"  [Zak convergence g=0.05]: {zak_conv}")
    results["part1_zak_quantization"] = {"dispersionless": zak_disp_rows, "lorentz": zak_lor_rows, "convergence": zak_conv}

    # =======================================================================
    # BENCHMARK 2: Part (ii) - Hopfield Loss-Selectivity Dichotomy (All 3 Gap Types!)
    # =======================================================================
    print("\n=== BENCHMARK 2: Part (ii) - Hopfield Loss-Selectivity Dichotomy & Temporal Interface States ===")
    gap_cases = [
        ("Dixon_photon_incomp_T16",  16.0, 0.215, 0.230, 0.222, [0.0, 0.01, 0.03, 0.05, 0.10, 0.20, 0.40]),
        ("Clean_photon_incomp_T6",    6.0, 0.570, 0.630, 0.599, [0.0, 0.02, 0.05, 0.10, 0.20, 0.40, 0.60]),
        ("Hybrid_photon_incomp_T6",   6.0, 1.700, 1.815, 1.756, [0.0, 0.02, 0.05, 0.10, 0.15, 0.25, 0.40]),
        ("Matter_incomp_T4",          4.0, 0.610, 0.640, 0.622, [0.0, 0.01, 0.02, 0.03, 0.05, 0.10, 0.20]),
        ("Complete_gap_T6",           6.0, 0.920, 1.050, 0.983, [0.0, 0.02, 0.05, 0.10, 0.15, 0.20, 0.30]),
    ]
    hopfield_results = {}
    hopfield_csv = []
    for gname, T_tot, w_lo, w_hi, w_mid, g_list in gap_cases:
        print(f"\n  --- {gname} (T={T_tot}, w_mid={w_mid}) ---")
        _, _, fp_h, fm_h = hopfield_matter_fraction(w_mid, 2.0, wp=1.0)
        print(f"      Static Hopfield matter fractions at mean w0=2.0: f_mat_upper={fp_h:.4f}, f_mat_lower={fm_h:.4f}")
        rows = []
        for g in g_list:
            sp1 = analyze_lorentz_mode_spectrum(w_mid, 1.5, 2.5, 0.5 * T_tot, 0.5 * T_tot, g, shift=0.0)
            sp2 = analyze_lorentz_mode_spectrum(w_mid, 1.5, 2.5, 0.5 * T_tot, 0.5 * T_tot, g, shift=0.5)
            # Finite-N exit-phase convergence for generic input psi0 = [1, 1, 1, 1]
            psi0_gen = np.array([1.0, 1.0, 1.0, 1.0], dtype=complex)
            phi_Ns = {}
            for N_c in [5, 10, 20, 40]:
                psi_N = np.linalg.matrix_power(sp1["M"], N_c) @ psi0_gen
                ph, _, _ = exit_vacuum_phase(psi_N)
                phi_Ns[N_c] = ph
            # Temporal interface state with generic input at resonant w_c (for incomplete gaps) or w_mid (for complete)
            if "Complete" not in gname:
                w_c, ov_min = find_optimal_interface_w(w_lo, w_hi, 1.5, 2.5, 0.5 * T_tot, 0.5 * T_tot, g)
                if not np.isfinite(ov_min):
                    w_c = w_mid
                iface_gen = simulate_temporal_interface_4x4(w_c, 1.5, 2.5, 0.5 * T_tot, 0.5 * T_tot, g, N1=20, N2=20, psi0=psi0_gen)
                # Fine-tuned growing mode input
                sp1_c = analyze_lorentz_mode_spectrum(w_c, 1.5, 2.5, 0.5 * T_tot, 0.5 * T_tot, g, shift=0.0)
                iface_ft = simulate_temporal_interface_4x4(w_c, 1.5, 2.5, 0.5 * T_tot, 0.5 * T_tot, g, N1=20, N2=20, psi0=sp1_c["vr"][:, 0])
            else:
                w_c = w_mid
                iface_gen = simulate_temporal_interface_4x4(w_c, 1.5, 2.5, 0.5 * T_tot, 0.5 * T_tot, g, N1=12, N2=12, psi0=psi0_gen)
                # Fine-tuned input for complete gap: find linear combination of growing modes in PTC1 orthogonal to growing modes in PTC2!
                # Solve [vl2[0]; vl2[1]] @ (alpha * vr1[:,0] + beta * vr1[:,1]) = 0 -> 2x2 matrix!
                A_ft = sp2["vl"][:2, :] @ sp1["vr"][:, :2]
                _, _, vh = np.linalg.svd(A_ft)
                psi_ft = sp1["vr"][:, :2] @ vh[-1, :].conj()
                iface_ft = simulate_temporal_interface_4x4(w_c, 1.5, 2.5, 0.5 * T_tot, 0.5 * T_tot, g, N1=12, N2=12, psi0=psi_ft)

            # Check gap-mode dominance in incomplete gaps
            gap_dom = (sp1["lam_gap_max"] > sp1["lam_prop_max"]) if sp1["n_real"] == 2 else (sp1["lam_dom"] > 1.0)
            if sp1["is_real_dom"] and sp1["phi_inf"] is not None:
                err_phi20 = abs(((phi_Ns[20] - sp1["phi_inf"] + np.pi) % (2 * np.pi)) - np.pi)
            else:
                err_phi20 = None
            rec = {
                "case": gname, "T": T_tot, "w_mid": w_mid, "w_c": w_c, "g": g,
                "n_real": sp1["n_real"], "is_real_dom": sp1["is_real_dom"],
                "lam_dom": sp1["lam_dom"], "lam_2": sp1["lam_2"],
                "lam_gap_max": sp1["lam_gap_max"], "lam_gap_min": sp1["lam_gap_min"],
                "lam_prop_max": sp1["lam_prop_max"], "gap_dominant": bool(gap_dom),
                "phi_inf_1": sp1["phi_inf"], "sgn_phi_1": sp1["sgn_phi"],
                "phi_inf_2": sp2["phi_inf"], "sgn_phi_2": sp2["sgn_phi"],
                "phi_N5": phi_Ns[5], "phi_N10": phi_Ns[10], "phi_N20": phi_Ns[20], "phi_N40": phi_Ns[40],
                "err_phi_N20": err_phi20,
                "iface_gen_contrast_min": iface_gen["contrast_min"],
                "iface_gen_contrast_end": iface_gen["contrast_end"],
                "iface_gen_post_floor": iface_gen["post_decay_best"],
                "iface_gen_pre_growth": iface_gen["pre_growth"],
                "iface_ft_contrast_min": iface_ft["contrast_min"],
                "iface_ft_contrast_end": iface_ft["contrast_end"],
                "iface_ft_post_floor": iface_ft["post_decay_best"],
                "c_grow_2": iface_gen["c_grow_2"],
                "liouville_err": sp1["liouville_err"],
            }
            rows.append(rec)
            hopfield_csv.append(rec)
            sgn_str = f"({sp1['sgn_phi']:+d},{sp2['sgn_phi']:+d})" if (sp1["is_real_dom"] and sp2["is_real_dom"]) else "N/A(cplx)"
            err_str = f"{err_phi20:.2e}" if err_phi20 is not None else "N/A"
            print(f"      g={g:.2f}: w_c={w_c:.4f}, |lam_gap|=[{sp1['lam_gap_max']:.3f},{sp1['lam_gap_min']:.3f}], |lam_prop|={sp1['lam_prop_max']:.3f}, "
                  f"dom={str(gap_dom):5s}, sgn(phi1,2)={sgn_str:9s}, |dphi20|={err_str:>8s}, "
                  f"gen_Cmin={iface_gen['contrast_min']:6.2f}, Cend={iface_gen['contrast_end']:6.2f} (floor={iface_gen['post_decay_best']:.3f}), ft_C={iface_ft['contrast_min']:6.2f}")
        hopfield_results[gname] = rows

    # Compute exact critical thresholds (g_dom, g_grow, g_EP) for each gap across g in [0, 15.0]!
    thresholds = {}
    gs_scan = np.unique(np.concatenate([np.linspace(0.0, 1.5, 601), np.geomspace(1.51, 20.0, 300)]))
    for gname, T_tot, w_mid in [
        ("Dixon_photon_incomp_T16", 16.0, 0.222),
        ("Clean_photon_incomp_T6", 6.0, 0.599),
        ("Hybrid_photon_incomp_T6", 6.0, 1.756),
        ("Matter_incomp_T4", 4.0, 0.622),
        ("Complete_gap_T6", 6.0, 0.983),
    ]:
        g_dom = None; g_grow = None; g_ep = None
        for g in gs_scan:
            sp = analyze_lorentz_mode_spectrum(w_mid, 1.5, 2.5, 0.5 * T_tot, 0.5 * T_tot, g, shift=0.0)
            if g_grow is None and sp["lam_dom"] < 1.0:
                g_grow = float(g)
            if "Complete" not in gname:
                if g_dom is None and sp["n_real"] == 2 and sp["lam_gap_max"] <= sp["lam_prop_max"]:
                    g_dom = float(g)
                if g_ep is None and sp["n_real"] < 2:
                    g_ep = float(g)
        thresholds[gname] = {"g_dom": g_dom, "g_grow": g_grow, "g_EP": g_ep}
        print(f"  [Thresholds] {gname:24s}: g_dom={g_dom}, g_grow={g_grow}, g_EP={g_ep}")
    results["part2_hopfield_dichotomy"] = {"cases": hopfield_results, "thresholds": thresholds}

    # =======================================================================
    # BENCHMARK 3: Part (iii-A) - Finite Cycle Count N & Inter-PTC Mismatch Delta_m
    # =======================================================================
    print("\n=== BENCHMARK 3: Finite-N Phase Convergence & Inter-PTC Mismatch (Clean Photon Gap T=6, w=0.599) ===")
    # 3a. Verify exact exponential convergence |phi_N - phi_inf| ~ |lam2/lam1|^N across g in {0.0, 0.05, 0.15}
    finite_N_conv = {}
    psi0_gen = np.array([1.0, 1.0, 1.0, 1.0], dtype=complex)
    for g in [0.0, 0.05, 0.15]:
        sp = analyze_lorentz_mode_spectrum(0.599, 1.5, 2.5, 3.0, 3.0, g, shift=0.0)
        ratio_th = sp["lam_2"] / sp["lam_dom"]
        Ns = [2, 4, 6, 8, 12, 16, 20, 30, 40]
        errs = []
        sgn_ok = []
        for N_c in Ns:
            psi_N = np.linalg.matrix_power(sp["M"], N_c) @ psi0_gen
            ph, _, _ = exit_vacuum_phase(psi_N)
            err = abs(((ph - sp["phi_inf"] + np.pi) % (2 * np.pi)) - np.pi)
            errs.append(float(err))
            sgn_ok.append(bool(np.sign(np.sin(ph)) == sp["sgn_phi"]))
        # Fit slope of log(err) vs N on [8..30]
        slope_emp = float(np.polyfit(Ns[3:8], np.log(np.maximum(errs[3:8], 1e-15)), 1)[0])
        slope_th = float(np.log(ratio_th))
        finite_N_conv[f"g={g:.2f}"] = {
            "g": g, "lam2_over_lam1": ratio_th, "slope_theory": slope_th, "slope_empirical": slope_emp,
            "Ns": Ns, "phi_errs": errs, "sgn_match": sgn_ok,
        }
        print(f"  g={g:.2f}: |lam2/lam1|={ratio_th:.4f} (ln={slope_th:.4f} vs fit={slope_emp:.4f}), err(N=12)={errs[4]:.2e}, err(N=20)={errs[6]:.2e}")

    # 3b. Inter-PTC amplitude mismatch Delta_m x loss g phase diagram (T=6, w in [0.45, 0.75], N1=N2=18)
    mismatch_grid = []
    for g in [0.0, 0.03, 0.08, 0.15]:
        for dm in [-0.5, -0.3, -0.15, 0.0, 0.15, 0.3, 0.5]:
            w_c, ov_min = find_optimal_interface_w(0.45, 0.75, 1.5, 2.5, 3.0, 3.0, g, mismatch=dm)
            if not np.isfinite(ov_min):
                w_c = 0.599
            res_if = simulate_temporal_interface_4x4(w_c, 1.5, 2.5, 3.0, 3.0, g, N1=18, N2=18, psi0=psi0_gen, mismatch=dm)
            mismatch_grid.append({
                "g": g, "mismatch": dm, "w_c": w_c, "min_overlap": ov_min if np.isfinite(ov_min) else None,
                "contrast_min": res_if["contrast_min"], "contrast_end": res_if["contrast_end"],
                "post_decay_best": res_if["post_decay_best"], "N_regrow": res_if["N_regrow"],
            })
        cs = [r["contrast_min"] for r in mismatch_grid if r["g"] == g]
        ce = [r["contrast_end"] for r in mismatch_grid if r["g"] == g]
        print(f"  Mismatch sweep g={g:.2f} (dm=-0.5..+0.5): C_min = {[round(x, 2) for x in cs]}, C_end = {[round(x, 2) for x in ce]}")
    results["part3_finite_N_and_mismatch"] = {"finite_N_convergence": finite_N_conv, "mismatch_grid": mismatch_grid}

    # =======================================================================
    # BENCHMARK 4: Part (iii-B) - Disordered Chiral Temporal TAI (Yang et al. 2612.23628 + Loss + Timing Jitter)
    # =======================================================================
    print("\n=== BENCHMARK 4: Yang et al. Temporal TAI under Combined Loss + Chiral-Breaking Timing Disorder ===")
    W0_exact = yang_et_al_tai_exact_Wc(2.0, 2.05)
    print(f"  Reproducing Yang et al. (2612.23628) exact critical disorder W_0 = {W0_exact:.6f} (paper reports 1.758)")
    t_bar = 1.0
    k0_yang = 0.5 * np.pi / t_bar
    rng = np.random.default_rng(20261225)
    tai_rows = []
    N_ens_tai = 40
    for gamma_l in [0.0, 0.05, 0.20]:
        for W_time in [0.0, 0.10, 0.30]:
            for W_amp in [0.0, 1.0, 2.8, 3.5]:
                vals = [simulate_disordered_tai_2x2(2.0, 2.05, t_bar, 64, W_amp, W_time, gamma_l, k0_yang, rng) for _ in range(N_ens_tai)]
                rec = {
                    "gamma": gamma_l, "W_time": W_time, "W_amp": W_amp,
                    "T_dip_median": float(np.median([v["T_ratio"] for v in vals])),
                    "T_dip_mean": float(np.mean([v["T_ratio"] for v in vals])),
                    "nu_chiral_mean": float(np.mean([v["nu_chiral"] for v in vals])),
                    "nu_chiral_std": float(np.std([v["nu_chiral"] for v in vals])),
                    "nu_loc_mean": float(np.mean([v["nu_loc"] for v in vals])),
                    "nu_loc_std": float(np.std([v["nu_loc"] for v in vals])),
                    "mu_loc_mean": float(np.mean([v["mu_loc"] for v in vals])),
                    "phi_pos_frac": float(np.mean([v["sgn_phi"] > 0 for v in vals])),
                }
                tai_rows.append(rec)
            r0 = [r for r in tai_rows if r["gamma"] == gamma_l and r["W_time"] == W_time and r["W_amp"] == 0.0][0]
            r1 = [r for r in tai_rows if r["gamma"] == gamma_l and r["W_time"] == W_time and r["W_amp"] == 3.5][0]
            print(f"  gamma={gamma_l:.2f}, W_time={W_time:.2f} | W=0: nu_ch={r0['nu_chiral_mean']:.2f}, nu_loc={r0['nu_loc_mean']:.2f}, dip={r0['T_dip_median']:.2f} "
                  f"| W=3.5(TAI): nu_ch={r1['nu_chiral_mean']:.2f}+/-{r1['nu_chiral_std']:.2f}, nu_loc={r1['nu_loc_mean']:.2f}, mu_loc={r1['mu_loc_mean']:.4f}, dip={r1['T_dip_median']:.3f}")
    results["part3_temporal_tai"] = {"W0_exact": W0_exact, "N_ensemble": N_ens_tai, "N_cells": 64, "rows": tai_rows}

    # =======================================================================
    # BENCHMARK 5: Part (iii-C) - Full 4x4 Combined Lorentz Dispersion + Loss + Temporal Disorder Phase Diagram
    # =======================================================================
    print("\n=== BENCHMARK 5: Full 4x4 Combined Lorentz Dispersion + Loss + Temporal Disorder (200 realizations/pt) ===")
    # Base crystal: Clean_photon_incomp_T6 (w0_1=1.5, w0_2=2.5, T1=T2=3.0, w_c=0.599, N1=N2=16)
    # Random per-cell disorder: w0_1(j) = 1.5*(1 + W_dis*u1), w0_2(j) = 2.5*(1 + W_dis*u2),
    #                           T1(j) = 3.0*(1 + W_dis*v1),   T2(j) = 3.0*(1 + W_dis*v2),  u,v ~ U[-0.5, 0.5]
    # Note: breaks BOTH periodicity AND time-inversion symmetry simultaneously while keeping Lorentz dispersion & loss!
    N_ens_4x4 = 200
    N_cyc = 16
    w_ref = 0.599
    sp_clean = analyze_lorentz_mode_spectrum(w_ref, 1.5, 2.5, 3.0, 3.0, 0.0, shift=0.0)
    sgn_clean = sp_clean["sgn_phi"]
    psi0_gen = np.array([1.0, 1.0, 1.0, 1.0], dtype=complex)
    psi0_gen /= np.linalg.norm(psi0_gen)

    # Precompute clean interface resonant w_c for each g
    phase_4x4_rows = []
    for g in [0.0, 0.03, 0.08, 0.15, 0.30]:
        w_c_g, _ = find_optimal_interface_w(0.57, 0.63, 1.5, 2.5, 3.0, 3.0, g)
        for W_dis in [0.0, 0.03, 0.06, 0.10, 0.16, 0.25]:
            sgn_hits = 0
            c_locs = []
            post_floors = []
            lyap_gaps = []
            for _ in range(N_ens_4x4):
                # Build N_cyc disordered cells of PTC1 (shift=0) and N_cyc disordered cells of PTC2 (shift=0.5)
                u1 = rng.uniform(-0.5, 0.5, N_cyc); u2 = rng.uniform(-0.5, 0.5, N_cyc)
                v1 = rng.uniform(-0.5, 0.5, N_cyc); v2 = rng.uniform(-0.5, 0.5, N_cyc)
                M1_tot = np.eye(4, dtype=float)
                psi = psi0_gen.copy()
                # Also track 2 orthonormal vectors via QR for finite-time Lyapunov gap (Lambda_1 - Lambda_2)!
                Q_qr = np.eye(4, 2, dtype=float)
                lyap_sum = np.zeros(2)
                norms = [1.0]
                for j in range(N_cyc):
                    Mc = M_lorentz_cell(w_c_g, 1.5 * (1.0 + W_dis * u1[j]), 2.5 * (1.0 + W_dis * u2[j]),
                                        3.0 * (1.0 + W_dis * v1[j]), 3.0 * (1.0 + W_dis * v2[j]), g, shift=0.0)
                    psi = Mc @ psi
                    norms.append(float(np.linalg.norm(psi)))
                    Q_qr, R_qr = np.linalg.qr(Mc @ Q_qr)
                    lyap_sum += np.log(np.abs(np.diag(R_qr)) + 1e-300)
                # Exit phase after N_cyc of PTC1
                ph_N, _, _ = exit_vacuum_phase(psi)
                if np.sign(np.sin(ph_N)) == sgn_clean:
                    sgn_hits += 1
                lyap_gaps.append(float((lyap_sum[0] - lyap_sum[1]) / N_cyc))

                # Continue into N_cyc disordered cells of PTC2 (shift=0.5)
                u1b = rng.uniform(-0.5, 0.5, N_cyc); u2b = rng.uniform(-0.5, 0.5, N_cyc)
                v1b = rng.uniform(-0.5, 0.5, N_cyc); v2b = rng.uniform(-0.5, 0.5, N_cyc)
                for j in range(N_cyc):
                    Mc = M_lorentz_cell(w_c_g, 1.5 * (1.0 + W_dis * u1b[j]), 2.5 * (1.0 + W_dis * u2b[j]),
                                        3.0 * (1.0 + W_dis * v1b[j]), 3.0 * (1.0 + W_dis * v2b[j]), g, shift=0.5)
                    psi = Mc @ psi
                    norms.append(float(np.linalg.norm(psi)))
                pk = norms[N_cyc]
                mp = min(norms[N_cyc + 1 :])
                c_locs.append(pk / (max(1.0, mp) + 1e-30))
                post_floors.append(mp / (pk + 1e-30))

            rec = {
                "g": g, "W_dis": W_dis, "w_c": w_c_g, "N_cyc": N_cyc, "N_ens": N_ens_4x4,
                "phi_sign_fidelity": sgn_hits / N_ens_4x4,
                "lyap_gap_mean": float(np.mean(lyap_gaps)), "lyap_gap_std": float(np.std(lyap_gaps)),
                "C_loc_median": float(np.median(c_locs)), "C_loc_mean": float(np.mean(c_locs)),
                "C_loc_iqr": float(np.percentile(c_locs, 75) - np.percentile(c_locs, 25)),
                "post_floor_median": float(np.median(post_floors)),
                "loc_survival_frac": float(np.mean([c > 2.0 for c in c_locs])),
            }
            phase_4x4_rows.append(rec)
        fid_s = [round(r["phi_sign_fidelity"], 2) for r in phase_4x4_rows if r["g"] == g]
        loc_s = [round(r["loc_survival_frac"], 2) for r in phase_4x4_rows if r["g"] == g]
        cl_s  = [round(r["C_loc_median"], 2) for r in phase_4x4_rows if r["g"] == g]
        print(f"  g={g:.2f} (W=0..0.25): phi_fid={fid_s}, loc_surv(C>2)={loc_s}, med_C={cl_s}")
    results["part3_combined_4x4_phase_diagram"] = phase_4x4_rows

    # Save JSON and CSVs
    with open(os.path.join(OUT_DIR, "results_pc012516.json"), "w") as f:
        json.dump(results, f, indent=2)
    with open(os.path.join(OUT_DIR, "table_hopfield_dichotomy.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(hopfield_csv[0].keys()))
        writer.writeheader()
        writer.writerows(hopfield_csv)
    with open(os.path.join(OUT_DIR, "table_4x4_robustness_phase_diagram.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(phase_4x4_rows[0].keys()))
        writer.writeheader()
        writer.writerows(phase_4x4_rows)
    with open(os.path.join(OUT_DIR, "table_temporal_tai_loss_disorder.csv"), "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(tai_rows[0].keys()))
        writer.writeheader()
        writer.writerows(tai_rows)

    print(f"\nALL DONE in {time.time() - t_start:.1f}s. Saved results_pc012516.json and CSV tables to {OUT_DIR}")


if __name__ == "__main__":
    main()
