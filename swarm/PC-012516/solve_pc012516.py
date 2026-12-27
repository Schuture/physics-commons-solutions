#!/usr/bin/env python3
"""Reproduce PC-012516, including the paired-field and full-gap revision.

Run python3 solve_pc012516.py in this directory. See solution.md, Section 5.
"""
import csv
import json
import os
import time

if __name__ == "__main__":
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from matter_gap import benchmark_gap, discriminant
from lorentz_cell import Gamma_4x4, M_lorentz_cell, M_lorentz_rk4
from field_phases import (benchmark_phases, zak_lorentz_K2,
                          zak_dispersionless_K2, toeplitz_step)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def exit_vacuum_phase(psi):
    """
    Chosen E,H projection onto vacuum waves with phase difference phi = arg(r_+ / t_+).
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
    f_plus = float((wp2 - w**2) / (wp2 - wm2))
    f_minus = float((w**2 - wm2) / (wp2 - wm2))
    return float(np.sqrt(wp2)), float(np.sqrt(wm2)), f_plus, f_minus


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
    is_real_dom = (abs(ev[0].imag) < 1e-10 * abs(ev[0]) and
                   abs(ev[0]) > (1 + 1e-10) * abs(ev[1]))
    if is_real_dom:
        phi_inf, r_amp, t_amp = exit_vacuum_phase(vr[:, 0])
        sgn_phi = int(np.sign(np.sin(phi_inf))) if abs(np.sin(phi_inf)) > 1e-10 else 0
    else:
        phi_inf, sgn_phi = None, None
    # Identify real vs complex eigenvalues
    re_mask = np.abs(ev.imag) < 1e-10 * np.maximum(1.0, np.abs(ev))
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
    and biorthogonal mode-conversion overlap |<L2+|R1+>| + estimated two-mode crossover cycle N_regrow.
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
    # Trial misalignment uses the incident leading mode. For the finite
    # two-mode crossover estimate, use the actual state at the interface.
    c_grow_2 = None
    N_regrow = None
    if s1["is_real_dom"] and s2["is_real_dom"]:
        c_grow_2 = float(abs(s2["vl"][0] @ s1["vr"][:, 0]))
    if s2["lam_dom"] > 1 and s2["is_real_dom"] and s2["n_real"] == 2:
        i = np.flatnonzero(np.abs(s2["ev"].imag) < 1e-10)[-1]
        coeff = abs(s2["vl"] @ psi_iface)
        if coeff[i] > coeff[0] > 0:
            N_regrow = float(np.log(coeff[i] / coeff[0]) /
                             np.log(s2["lam_dom"] / abs(s2["ev"][i])))

    return {
        "norms": norms, "e_amps": e_amps,
        "pre_growth": float(pre_growth),
        "post_decay_best": float(post_decay_best),
        "contrast_min": float(contrast_min),
        "contrast_end": float(contrast_end),
        "c_grow_2": c_grow_2,
        "N_regrow": N_regrow,
        "phi_sum": float(s1["phi_inf"] + s2["phi_inf"]) if (s1["phi_inf"] is not None and s2["phi_inf"] is not None) else None,
        "s1_lam_dom": s1["lam_dom"], "s2_lam_dom": s2["lam_dom"],
        "s1_lam_prop": s1["lam_prop_max"],
    }


def find_optimal_interface_w(w_lo, w_hi, w0_1, w0_2, T1, T2, g, mismatch=0.0, wp=1.0):
    """Search two momentum meshes for a small |<L2+|R1+>| among real leading modes."""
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
    """Bisect the log-ratio criterion in Yang et al. Eq. (4) for W1=W/2, W2=W."""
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
    Dispersionless two-component control inspired by Yang et al.
    Independent draws are uniform on [-0.5, 0.5]. Timing errors change
    the duration/index ratio. A separate finite SSH chain uses heuristic
    diagonal terms for loss and timing jitter. Its signature and projected
    winding are diagnostics, without a proven scattering correspondence.
    """
    u1 = rng.uniform(-0.5, 0.5, N_cells)
    u2 = rng.uniform(-0.5, 0.5, N_cells)
    v1 = rng.uniform(-0.5, 0.5, N_cells)
    v2 = rng.uniform(-0.5, 0.5, N_cells)

    n1_d = np.clip(n1 + 0.5 * W_amp * u1, 0.3, None)
    n2_d = np.clip(n2 + W_amp * u2, 0.3, None)
    t1_d = t_bar * n1_d * (1.0 + W_time * v1)
    t2_d = t_bar * n2_d * (1.0 + W_time * v2)

    # Norm ratio of the two-component output at k0 and the two side samples.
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

    # Off-diagonal couplings from Yang et al. Eq. (3). The diagonal
    # terms below use each sublattice's own timing error and duration.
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

    # Apply the projected winding formula on the central half of the chain.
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

    # Real-part signature of the surrogate chain. Only a diagnostic
    # when chiral symmetry is broken. Centre the reference loss line.
    S_ch = S_plus - S_minus
    kappa = 0.05
    t0 = 0.5 * (N_cells - 1)
    # Center on the mean loss line E0 = -i * gamma_bar so uniform loss does not shift t0 -> t0 + gamma_bar/kappa!
    E0_mean = 1j * float(np.mean(np.diag(H_ssh).imag))
    M_loc = (kappa * (X_op - t0 * np.eye(N_sites)) - 1j * (H_ssh - E0_mean * np.eye(N_sites))) @ S_ch
    ev_loc = np.linalg.eigvals(M_loc)
    mu_loc = float(np.min(np.abs(ev_loc.real)))
    nu_loc = float(0.5 * (np.sum(ev_loc.real > 0) - np.sum(ev_loc.real < 0)))
    # Report the absolute half-signature of the finite chain.
    return {
        "T_ratio": T_ratio, "phi_N": phi_N, "sgn_phi": int(np.sign(np.sin(phi_N))),
        "nu_chiral": nu_chiral, "nu_loc": abs(nu_loc), "mu_loc": mu_loc,
    }


# ---------------------------------------------------------------------------
# Main Execution Pipeline
# ---------------------------------------------------------------------------

def main():
    t_start = time.time()
    results = {"meta": {"description": "PC-012516 field-resolved phases, local loss thresholds and finite-time diagnostics"}}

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
    # Local waveform control for ramp fractions 0.05 and 0.15.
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
    # BENCHMARK 1: matched field representations
    print("\n=== BENCHMARK 1: Field-dependent Wilson loops ===")
    results["part1_zak_quantization"] = benchmark_phases()

    # BENCHMARK 2: momentum-resolved thresholds and finite-cycle observables
    results["matter_gap_T4"] = benchmark_gap()
    # =======================================================================
    print("\n=== BENCHMARK 2: Part (ii) - Spectra and finite interface scans ===")
    gap_cases = [
        ("Dixon_photon_incomp_T16",  16.0, 0.215, 0.230, 0.222, [0.0, 0.01, 0.03, 0.05, 0.10, 0.20, 0.40]),
        ("Clean_photon_incomp_T6",    6.0, 0.570, 0.630, 0.599, [0.0, 0.02, 0.05, 0.10, 0.20, 0.40, 0.60]),
        ("Hybrid_photon_incomp_T6",   6.0, 1.700, 1.815, 1.756, [0.0, 0.02, 0.05, 0.10, 0.15, 0.25, 0.36, 0.38, 0.40, 0.46, 0.48]),
        ("Matter_incomp_T4",          4.0, None, None, 0.622, [0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.10, 0.1025, 0.20]),
        ("Matter_incomp_T4_0749",     4.0, None, None, 0.749, [0.0, 0.05, 0.1025, 0.15, 0.20, 0.26, 0.27, 0.30, 0.34, 0.35]),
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
            # Distinguish the labelled momentum from the overlap-search momentum.
            # Use fixed w only for the two matter-like slices and the quartet.
            N = 12 if "Complete" in gname else 20
            w_c = w_mid
            if w_lo is not None and "Complete" not in gname:
                search_w, ov_min = find_optimal_interface_w(w_lo, w_hi, 1.5, 2.5, 0.5*T_tot, 0.5*T_tot, g)
                if np.isfinite(ov_min):
                    w_c = search_w
            def interface(w, psi):
                return simulate_temporal_interface_4x4(w, 1.5, 2.5, 0.5*T_tot, 0.5*T_tot,
                                                       g, N1=N, N2=N, psi0=psi)

            fixed = interface(w_mid, psi0_gen)
            iface_gen = fixed if w_c == w_mid else interface(w_c, psi0_gen)
            sp1_c = analyze_lorentz_mode_spectrum(w_c, 1.5, 2.5, 0.5*T_tot, 0.5*T_tot, g)
            iframe = None
            if sp1_c["is_real_dom"]:
                iframe = interface(w_c, sp1_c["vr"][:, 0])
            elif "Complete" in gname:
                # Original SVD trial input. It minimizes the projection for
                # the initial modal amplitudes, not after N periods.
                A_ft = sp2["vl"][:2, :] @ sp1["vr"][:, :2]
                _, _, vh = np.linalg.svd(A_ft)
                psi_ft = sp1["vr"][:, :2] @ vh[-1, :].conj()
                iframe = interface(w_c, psi_ft)
            gap_dom = (sp1["lam_gap_max"] > sp1["lam_prop_max"]) if sp1["n_real"] == 2 else None
            if sp1["is_real_dom"] and sp1["phi_inf"] is not None:
                err_phi20 = abs(((phi_Ns[20] - sp1["phi_inf"] + np.pi) % (2 * np.pi)) - np.pi)
            else:
                err_phi20 = None
            rec = {
                "case": gname, "T": T_tot, "w_mid": w_mid, "w_c": w_c, "g": g, "N_each": N,
                "fixed_contrast_min": fixed["contrast_min"],
                "fixed_contrast_end": fixed["contrast_end"],
                "fixed_post_floor": fixed["post_decay_best"],
                "n_real": sp1["n_real"], "is_real_dom": sp1["is_real_dom"],
                "lam_dom": sp1["lam_dom"], "lam_2": sp1["lam_2"],
                "lam_gap_max": sp1["lam_gap_max"] if gap_dom is not None else None,
                "lam_gap_min": sp1["lam_gap_min"] if gap_dom is not None else None,
                "lam_prop_max": sp1["lam_prop_max"] if gap_dom is not None else None,
                "gap_dominant": gap_dom,
                "phi_inf_1": sp1["phi_inf"], "sgn_phi_1": sp1["sgn_phi"],
                "phi_inf_2": sp2["phi_inf"], "sgn_phi_2": sp2["sgn_phi"],
                "phi_N5": phi_Ns[5], "phi_N10": phi_Ns[10], "phi_N20": phi_Ns[20], "phi_N40": phi_Ns[40],
                "err_phi_N20": err_phi20,
                "iface_gen_contrast_min": iface_gen["contrast_min"],
                "iface_gen_contrast_end": iface_gen["contrast_end"],
                "iface_gen_post_floor": iface_gen["post_decay_best"],
                "iface_gen_pre_growth": iface_gen["pre_growth"],
                "iface_ft_contrast_min": iframe["contrast_min"] if iframe else None,
                "iface_ft_contrast_end": iframe["contrast_end"] if iframe else None,
                "iface_ft_post_floor": iframe["post_decay_best"] if iframe else None,
                "c_grow_2": iface_gen["c_grow_2"],
                "liouville_err": sp1["liouville_err"],
            }
            rows.append(rec)
            hopfield_csv.append(rec)
            sgn_str = f"({sp1['sgn_phi']:+d},{sp2['sgn_phi']:+d})" if (sp1["is_real_dom"] and sp2["is_real_dom"]) else "N/A(cplx)"
            err_str = f"{err_phi20:.2e}" if err_phi20 is not None else "N/A"
            print(f"      g={g:.4f}: w_c={w_c:.5f}  leading real={sp1['is_real_dom']}  "
                  f"signs={sgn_str}  err20={err_str}  C_min={iface_gen['contrast_min']:.3f}")
        hopfield_results[gname] = rows

    # Growth at each fixed reference w. Do not track an assumed gap pair
    # across a change of spectral type. T=4 uses the full scan above.
    thresholds = {}
    for gname, T, _, _, w, _ in gap_cases:
        def ev(g):
            return np.linalg.eigvals(M_lorentz_cell(w, 1.5, 2.5, T/2, T/2, g))
        def net(g):
            return np.max(abs(ev(g))) - 1.
        grid = np.arange(0., 6.001, .01)
        right = next(i for i, g in enumerate(grid) if net(g) < 0)
        grow = brentq(net, grid[right-1], grid[right])
        entry = dict(w=w, T=T, first_unit_spectral_radius=grow)
        if gname.startswith("Matter"):
            row = next(r for r in results["matter_gap_T4"]["fixed_w"] if r["w"] == w)
            entry.update(g_dom=row["g_dom"], g_close=row["g_close"])
        if gname.startswith("Hybrid"):
            entry.update(g_close=brentq(lambda g: discriminant(ev(g)), .55, .56))
        thresholds[gname] = entry
    results["part2_hopfield_dichotomy"] = {"cases": hopfield_results, "thresholds": thresholds}

    # =======================================================================
    # BENCHMARK 3: Part (iii-A) - Finite Cycle Count N & Inter-PTC Mismatch Delta_m
    # =======================================================================
    print("\n=== BENCHMARK 3: Finite-N Phase Convergence & Inter-PTC Mismatch (Clean Photon Gap T=6, w=0.599) ===")
    # Compare finite-N errors to the spectral exponential envelope.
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
    print(f"  Numerical root of the Yang et al. (2612.23628) log-ratio criterion W_0 = {W0_exact:.6f} (paper reports 1.758)")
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
    # Base crystal: Clean_photon_incomp_T6 (w0_1=1.5, w0_2=2.5, T1=T2=3.0, w_ref=0.599, N1=N2=16)
    # Random per-cell disorder: w0_1(j) = 1.5*(1 + W_dis*u1), w0_2(j) = 2.5*(1 + W_dis*u2),
    #                           T1(j) = 3.0*(1 + W_dis*v1),   T2(j) = 3.0*(1 + W_dis*v2),  u,v ~ U[-0.5, 0.5]
    # Each cell is palindromic. Independent cells break periodicity and generally global time symmetry.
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
                norms = [1.0]
                for j in range(N_cyc):
                    Mc = M_lorentz_cell(w_c_g, 1.5 * (1.0 + W_dis * u1[j]), 2.5 * (1.0 + W_dis * u2[j]),
                                        3.0 * (1.0 + W_dis * v1[j]), 3.0 * (1.0 + W_dis * v2[j]), g, shift=0.0)
                    psi = Mc @ psi
                    norms.append(float(np.linalg.norm(psi)))
                    M1_tot = Mc @ M1_tot
                # Exit phase after N_cyc of PTC1
                ph_N, _, _ = exit_vacuum_phase(psi)
                if np.sign(np.sin(ph_N)) == sgn_clean:
                    sgn_hits += 1
                singular = np.linalg.svd(M1_tot, compute_uv=False)
                lyap_gaps.append(float(np.log(singular[0] / singular[1]) / N_cyc))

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
    from revision_output import write_revision
    write_revision(OUT_DIR, results)
    with open(os.path.join(OUT_DIR, "results_pc012516.json"), "w") as f:
        json.dump(results, f, indent=2, allow_nan=False)
        f.write("\n")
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
