#!/usr/bin/env python3
"""
Experiment 1: Exact, noise-free steady-state Lyapunov solver for the
quasilinear (W-W-S only) 2D Boussinesq wave equations on a fixed shear
profile U(z) and optional mean stratification anomaly delta_N2(z) = dB/dz.

For fixed horizontal wavenumber kx > 0 and periodic vertical modes
kz = kz0 + n * m_s (n = -M, ..., M), the exact evolution of the wave-mode
vector x = [a_+(n), a_-(n)] satisfies the linear SDE:
    dx/dt = A x + sqrt(Q) dW/dt,
with exact steady-state covariance C = <x x^dagger> solving:
    A C + C A^dagger + Q = 0.

This gives 14-digit noise-free measurements of:
  - P_+, P_-, E_+, E_-, |P_-|/P_+
  - Exact flux decomposition:
      WWS_same_U, WWS_opp_U, WWS_same_B, WWS_opp_B,
      forcing I_+, dissipation D_+, D_-
  - Energy transfer efficiency T_{w->U} / eps_+
  - Direct test of analytical scaling laws across:
      (a) |U'|/N at fixed U0/cx vs U0/cx at fixed |U'|/N
      (b) Scale separation kf/m_s
      (c) Wave frequency omega_f/N = cos(theta_f)
      (d) Broadening/damping ratio r/omega_f (unified ratio formula)
      (e) Mean stratification anomaly delta_N2 / N^2
      (f) Non-harmonic shear profile
      (g) Vertical truncation convergence M = 16, 32, 64, 96, 128
      (h) Unforced transient wave-packet test (theta_f < 35.3 deg vs > 35.3 deg)
"""
import json
import os
import numpy as np
from scipy.linalg import solve_continuous_lyapunov, expm


def build_wws_operator(kx, kz0, m_s, M, N, U_modes, dN2_modes, r, nu_h=0.0, p_h=4):
    """
    Build exact linear operator A and exact sub-operators A_same_U, A_opp_U,
    A_same_B, A_opp_B, A_diss on modes kz_n = kz0 + n * m_s, n in [-M, M].
    U_modes: dict {j: U_hat_{j*m_s}} for j != 0 (real U => U_{-j} = conj(U_j)).
    dN2_modes: dict {j: (i*j*m_s*B_hat_{j*m_s})} for j != 0.
    Ordering: indices 0..L-1 are a_+, indices L..2L-1 are a_-, where L = 2M+1.
    """
    L = 2 * M + 1
    ns = np.arange(-M, M + 1)
    kzs = kz0 + ns * m_s
    ks = np.hypot(kx, kzs)
    w_plus = N * kx / ks
    w_minus = -w_plus

    A_lin = np.zeros((2 * L, 2 * L), dtype=complex)
    A_diss = np.zeros((2 * L, 2 * L), dtype=complex)
    A_same_U = np.zeros((2 * L, 2 * L), dtype=complex)
    A_opp_U = np.zeros((2 * L, 2 * L), dtype=complex)
    A_same_B = np.zeros((2 * L, 2 * L), dtype=complex)
    A_opp_B = np.zeros((2 * L, 2 * L), dtype=complex)

    damp = r + nu_h * (ks ** (2 * p_h))
    for i in range(L):
        A_lin[i, i] = -1j * w_plus[i]
        A_lin[L + i, L + i] = -1j * w_minus[i]
        A_diss[i, i] = -damp[i]
        A_diss[L + i, L + i] = -damp[i]

    # Coupling from q = k - j*m_s (idx_q = idx_k - j) to k (idx_k)
    for j, Uj in U_modes.items():
        if j == 0 or Uj == 0:
            continue
        m = j * m_s
        for ik in range(L):
            iq = ik - j
            if 0 <= iq < L:
                k = ks[ik]
                q = ks[iq]
                W_pp = -0.5j * kx * ((q**2 - m**2) / (k * q) + 1.0) * Uj
                W_pm = -0.5j * kx * ((q**2 - m**2) / (k * q) - 1.0) * Uj
                A_same_U[ik, iq] += W_pp
                A_same_U[L + ik, L + iq] += W_pp
                A_opp_U[ik, L + iq] += W_pm
                A_opp_U[L + ik, iq] += W_pm

    for j, dN2j in dN2_modes.items():
        if j == 0 or dN2j == 0:
            continue
        for ik in range(L):
            iq = ik - j
            if 0 <= iq < L:
                q = ks[iq]
                WB_p = -0.5j * kx / q * (+1.0) * (dN2j / N)
                WB_m = -0.5j * kx / q * (-1.0) * (dN2j / N)
                A_same_B[ik, iq] += WB_p
                A_same_B[L + ik, L + iq] += WB_m
                A_opp_B[ik, L + iq] += WB_p
                A_opp_B[L + ik, iq] += WB_m

    A_tot = A_lin + A_diss + A_same_U + A_opp_U + A_same_B + A_opp_B
    return A_tot, ks, {
        "lin": A_lin, "diss": A_diss,
        "same_U": A_same_U, "opp_U": A_opp_U,
        "same_B": A_same_B, "opp_B": A_opp_B,
    }


def solve_steady_budgets(kx, kz0, m_s, M, N, U_modes, dN2_modes, r,
                         eps_plus=1.0, nu_h=0.0, p_h=4):
    """
    Force ONLY mode (kx, kz0, +) at energy injection rate eps_plus (so Q[M, M] = eps_plus).
    Check: for E_+ = sum_k 0.5*<|a_k^+|^2> (times 2 for +/-kx pair => sum_k <|a_k^+|^2>),
    let C = <x x^dagger> satisfy A C + C A^dagger + Q = 0.
    If we define E_+ = sum_i C[i, i], then dE_+/dt = Tr_+(A C + C A^dagger + Q) = 0,
    so Tr_+(Q) = eps_plus sets exact injection rate eps_plus!
    And P_+ = sum_i (k_i / N) C[i, i], P_- = -sum_i (k_i / N) C[L+i, L+i].
    """
    L = 2 * M + 1
    A, ks, ops = build_wws_operator(kx, kz0, m_s, M, N, U_modes, dN2_modes, r, nu_h=nu_h, p_h=p_h)
    Q = np.zeros((2 * L, 2 * L), dtype=complex)
    Q[M, M] = eps_plus  # index M corresponds to n=0, kz = kz0, + branch
    C = solve_continuous_lyapunov(A, -Q)
    C = 0.5 * (C + C.conj().T)

    # Quantities
    ep_vec = np.real(np.diag(C[:L, :L]))
    em_vec = np.real(np.diag(C[L:, L:]))
    w_p = ks / N
    E_plus = float(np.sum(ep_vec))
    E_minus = float(np.sum(em_vec))
    P_plus = float(np.sum(w_p * ep_vec))
    P_minus = float(-np.sum(w_p * em_vec))

    # Exact budget contributions: dC = Op @ C + C @ Op^dagger
    def budget_of(Op):
        dC = Op @ C + C @ Op.conj().T
        dep = np.real(np.diag(dC[:L, :L]))
        dem = np.real(np.diag(dC[L:, L:]))
        return {
            "dEp": float(np.sum(dep)),
            "dEm": float(np.sum(dem)),
            "dPp": float(np.sum(w_p * dep)),
            "dPm": float(-np.sum(w_p * dem)),
        }

    b = {k: budget_of(v) for k, v in ops.items()}
    # Check total residual
    res_Ep = eps_plus + sum(b[k]["dEp"] for k in b)
    res_Em = sum(b[k]["dEm"] for k in b)
    res_Pp = (ks[M] / N) * eps_plus + sum(b[k]["dPp"] for k in b)
    res_Pm = sum(b[k]["dPm"] for k in b)

    # Energy transfer TO shear U (positive means wave -> shear):
    T_w2U_same = -(b["same_U"]["dEp"] + b["same_U"]["dEm"])
    T_w2U_opp = -(b["opp_U"]["dEp"] + b["opp_U"]["dEm"])
    T_w2U = T_w2U_same + T_w2U_opp
    T_w2B = -(b["same_B"]["dEp"] + b["same_B"]["dEm"] + b["opp_B"]["dEp"] + b["opp_B"]["dEm"])

    # Rayleigh vs hyperviscous dissipation (dE/dt = Tr(A_diss C + C A_diss^dag) => factor of 2!)
    D_ray_p = float(2.0 * np.sum(r * ep_vec))
    D_ray_m = float(2.0 * np.sum(r * em_vec))
    D_hyp_p = float(2.0 * np.sum(nu_h * ks**(2 * p_h) * ep_vec))
    D_hyp_m = float(2.0 * np.sum(nu_h * ks**(2 * p_h) * em_vec))

    # Mean wavenumber of dissipation (2.0 cancels between numerator and denominator)
    k_diss_eff = float(2.0 * np.sum(ks * (r + nu_h * ks**(2 * p_h)) * ep_vec) / max(D_ray_p + D_hyp_p, 1e-30))
    kf = float(ks[M])
    # Exact pseudomomentum-energy relation for same-sign:
    # sum_k (k/N) * 2*(r + nu_h k^{2p}) e_k^+ = (kf/N)*eps_+ (up to P_m and opp_U/B)
    # => E_diss^+ / eps_+ = kf / <k>_D  =>  T_w2U / eps_+ = 1 - kf / <k>_D!
    inv_k_diss = float(2.0 * np.sum((1.0 / ks) * (r + nu_h * ks**(2 * p_h)) * ep_vec) / max(D_ray_p + D_hyp_p, 1e-30))

    # Truncation diagnostic: energy fraction in outermost 4 modes
    edge_frac = float((np.sum(ep_vec[:4]) + np.sum(ep_vec[-4:]) + np.sum(em_vec[:4]) + np.sum(em_vec[-4:])) / (E_plus + E_minus))

    # Effective spectral broadening gamma_eff = 2 * r (exact for pure Rayleigh damping)
    # Compare with unified formula: R_opp / R_same = (sin^2 theta / 4) * (gamma^2 + (m*cgz)^2)/(gamma^2 + 4*wf^2)
    sin2 = (kz0 / kf) ** 2
    cos_t = kx / kf
    wf = N * cos_t
    cgz = -N * kx * kz0 / kf**3
    gamma_eff = 2.0 * r
    ratio_theory = 0.25 * sin2 * (gamma_eff**2 + (m_s * cgz)**2) / (gamma_eff**2 + 4.0 * wf**2)
    # Direct same-sign vs opp-sign ratio measured from budget:
    # Compare |dPp_opp_U| vs |dEp_same_U| * (kf/N)
    # U_modes contains BOTH +j and -j entries, so Parseval gives <U^2> = sum_j |U_j|^2
    U_rms = np.sqrt(sum(abs(v)**2 for v in U_modes.values()))
    Up_rms = np.sqrt(sum((abs(j) * m_s * abs(v))**2 for j, v in U_modes.items()))

    return {
        "kx": kx, "kz0": kz0, "m_s": m_s, "M": M, "N": N, "r": r, "nu_h": nu_h,
        "kf": kf, "wf": float(wf), "wf_over_N": float(cos_t),
        "U_rms": float(U_rms), "Up_rms": float(Up_rms),
        "Up_over_N": float(Up_rms / N), "Up_over_wf": float(Up_rms / wf),
        "U_rms_over_cx": float(U_rms / (N / kf)),
        "kf_over_ms": float(kf / m_s),
        "E_plus": E_plus, "E_minus": E_minus,
        "P_plus": P_plus, "P_minus": P_minus,
        "abs_Pm_over_Pp": float(abs(P_minus) / max(P_plus, 1e-30)),
        "Em_over_Ep": float(E_minus / max(E_plus, 1e-30)),
        "T_w2U_over_eps": float(T_w2U / eps_plus),
        "T_w2U_same_over_eps": float(T_w2U_same / eps_plus),
        "T_w2U_opp_over_eps": float(T_w2U_opp / eps_plus),
        "T_w2B_over_eps": float(T_w2B / eps_plus),
        "D_ray_over_eps": float((D_ray_p + D_ray_m) / eps_plus),
        "D_hyp_over_eps": float((D_hyp_p + D_hyp_m) / eps_plus),
        "pred_T_from_P_cons": float(1.0 - kf / k_diss_eff),
        "k_diss_eff_over_kf": float(k_diss_eff / kf),
        "dPp_same_U_norm": float(b["same_U"]["dPp"] / ((kf / N) * eps_plus)),
        "dPp_opp_U_norm": float(b["opp_U"]["dPp"] / ((kf / N) * eps_plus)),
        "dPm_opp_U_norm": float(b["opp_U"]["dPm"] / ((kf / N) * eps_plus)),
        "dPp_same_B_norm": float(b["same_B"]["dPp"] / ((kf / N) * eps_plus)),
        "dPp_opp_B_norm": float(b["opp_B"]["dPp"] / ((kf / N) * eps_plus)),
        "dPp_plus_dPm_U_norm": float((b["same_U"]["dPp"] + b["opp_U"]["dPp"] + b["opp_U"]["dPm"]) / ((kf / N) * eps_plus)),
        "dPm_leak_ratio_vs_dPp_opp": float(
            abs(b["opp_U"]["dPm"] + b["opp_U"]["dPp"]) / max(abs(b["opp_U"]["dPp"]), 1e-30)
        ),
        "opp_rate_over_eps": float(abs(b["opp_U"]["dEp"] + b["opp_U"]["dEm"]) / eps_plus),
        "ratio_theory_opp_to_same": float(ratio_theory),
        "edge_frac": edge_frac,
        "max_residual": float(max(abs(res_Ep), abs(res_Em), abs(res_Pp) * N / kf, abs(res_Pm) * N / kf)),
    }


def transient_packet_test():
    """
    Unforced wave packet initially on pure (kx, kz0, +) in U(z) = U0 cos(m_s z)
    with weak damping r=0, comparing theta_f < 35.3 deg (2*kz0^2 < kx^2 => dE_U/dt > 0)
    vs theta_f > 35.3 deg (2*kz0^2 > kx^2 => initial dE_U/dt < 0, then asymptotic dE_U/dt > 0!).
    """
    results = []
    m_s = 1.0
    U0 = 1.0
    U_modes = {1: 0.5 * U0, -1: 0.5 * U0}
    N = 40.0
    M = 64
    for kx, kz0, label in [(8.0, 0.0, "kz0=0 (wf=N, exact dEU>=0)"),
                           (8.0, 3.0, "theta=20.6 deg (<35.3)"),
                           (8.0, 5.656854, "theta=35.3 deg (marginal)"),
                           (8.0, 10.0, "theta=51.3 deg (>35.3)")]:
        L = 2 * M + 1
        A, ks, ops = build_wws_operator(kx, kz0, m_s, M, N, U_modes, {}, r=0.0)
        x0 = np.zeros(2 * L, dtype=complex)
        x0[M] = 1.0  # E0 = 1
        E0 = 1.0
        P0 = ks[M] / N
        ts = np.linspace(0.0, 4.0, 81)
        E_U_change = []
        abs_Pm_over_P0 = []
        # Step with expm(A * dt)
        U_step = expm(A * (ts[1] - ts[0]))
        x = x0.copy()
        for t in ts:
            ep = np.abs(x[:L])**2
            em = np.abs(x[L:])**2
            Ew = float(np.sum(ep + em))
            Pm = float(-np.sum((ks / N) * em))
            E_U_change.append(E0 - Ew)
            abs_Pm_over_P0.append(abs(Pm) / P0)
            x = U_step @ x
        # Analytical initial curvature sign: (2*kz0^2 - kx^2)
        kf = np.hypot(kx, kz0)
        # Check exact t -> 0+ expansion: d^2 E_w / dt^2|_{t=0}
        # In pure same-sign WWS, d/dt(E_w) = 0 at t=0 for delta peak? Wait: at t=0,
        # d^2 E_U / dt^2 = -d^2 E_w / dt^2 proportional to (kx^2 - 2*kz0^2)!
        dEU = np.array(E_U_change)
        results.append({
            "label": label,
            "kx": kx, "kz0": kz0, "wf_over_N": float(kx / kf),
            "theta_deg": float(np.degrees(np.arctan2(kz0, kx))),
            "dEU_early_t0p1": float(dEU[2]),
            "dEU_min": float(np.min(dEU)),
            "dEU_max": float(np.max(dEU)),
            "dEU_final_t4": float(dEU[-1]),
            "max_abs_Pm_over_P0": float(np.max(abs_Pm_over_P0)),
            "pred_dressing_max": float(np.sin(np.arctan2(kz0, kx))**2 / (16.0 * (N / (U0 / np.sqrt(2)))**2)),
            "sign_early_matches_theory": bool(
                (kz0 == 0.0 and np.min(dEU) >= -1e-12) or
                (2 * kz0**2 < kx**2 - 1e-3 and dEU[2] > 0) or
                (2 * kz0**2 > kx**2 + 1e-3 and dEU[2] < 0) or
                (abs(2 * kz0**2 - kx**2) < 1e-2)
            ),
        })
    return results


def main():
    out = {}
    m_s = 1.0
    U0 = 1.0  # U(z) = cos(z), so U_rms = 1/sqrt(2), Up_rms = 1/sqrt(2)
    U_cos = {1: 0.5 * U0, -1: 0.5 * U0}

    # (1a) Sweep |U'|/N at fixed kx=6, kz0=6, m_s=1, r=0.2 (plus tiny hypervisc at high |kz|)
    print("=== (1a) Sweep |U'|/N (varying N, fixed U0=1, kx=6, kz0=6, m_s=1, r=0.2) ===")
    sweep_N = []
    for N in [5.0, 10.0, 20.0, 40.0, 80.0, 160.0]:
        res = solve_steady_budgets(kx=6.0, kz0=6.0, m_s=1.0, M=64, N=N, U_modes=U_cos, dN2_modes={}, r=0.2, nu_h=0.0)
        sweep_N.append(res)
        print(f"N={N:5.1f} Up/N={res['Up_over_N']:.4f} U/cx={res['U_rms_over_cx']:.3f} | "
              f"|Pm|/Pp={res['abs_Pm_over_Pp']:.3e} | T_w2U/eps={res['T_w2U_over_eps']:+.4f} "
              f"(pred={res['pred_T_from_P_cons']:+.4f}) | dPp_same={res['dPp_same_U_norm']:+.3e} "
              f"dPp_opp={res['dPp_opp_U_norm']:+.3e} | edge={res['edge_frac']:.1e}")
    out["sweep_N"] = sweep_N

    # (1a-ii) Sweep U0/cx at FIXED |U'|/N = 0.05!
    # Keep m_s * U0 = 1.0 fixed and N = 20/sqrt(2) = 14.142 => Up_rms/N = 0.05 always!
    # Vary m_s and kx/m_s together (fix m_s = 1, vary kx = 4, 8, 12, 16, 24 with kz0 = kx)
    print("\n=== (1b) Scale separation kf/m_s at FIXED Up_rms/N = 0.05 (theta=45 deg, r=0.2) ===")
    sweep_sep = []
    N_fix = (1.0 / np.sqrt(2.0)) / 0.05  # 14.1421
    for kf_comp in [2.0, 4.0, 8.0, 16.0, 32.0]:
        M_use = max(64, int(2.5 * kf_comp + 32))
        res = solve_steady_budgets(kx=kf_comp, kz0=kf_comp, m_s=1.0, M=M_use, N=N_fix,
                                   U_modes=U_cos, dN2_modes={}, r=0.2, nu_h=0.0)
        sweep_sep.append(res)
        print(f"kf/ms={res['kf_over_ms']:5.2f} U/cx={res['U_rms_over_cx']:.3f} M={M_use:3d} | "
              f"|Pm|/Pp={res['abs_Pm_over_Pp']:.3e} | T_w2U/eps={res['T_w2U_over_eps']:+.4f} "
              f"(pred={res['pred_T_from_P_cons']:+.4f}) | dPp_same={res['dPp_same_U_norm']:+.3e} "
              f"dPp_opp={res['dPp_opp_U_norm']:+.3e} | edge={res['edge_frac']:.1e}")
    out["sweep_scale_sep"] = sweep_sep

    # (1c) High-|kz| sink case: small r=0.02 + hyperviscosity so waves reach large kd/kf!
    print("\n=== (1c) Efficiency T_{w->U}/eps vs kd/kf (strong shear U0=1.5, kx=8, kz0=4, N=40) ===")
    sweep_eff = []
    U_str = {1: 0.75, -1: 0.75}
    for r_val in [2.0, 0.5, 0.2, 0.08, 0.03, 0.01]:
        res = solve_steady_budgets(kx=8.0, kz0=4.0, m_s=1.0, M=96, N=40.0,
                                   U_modes=U_str, dN2_modes={}, r=r_val, nu_h=1e-14, p_h=4)
        sweep_eff.append(res)
        print(f"r={r_val:.3f} | T_w2U/eps={res['T_w2U_over_eps']:+.4f} "
              f"pred(1-kf/<k>_D)={res['pred_T_from_P_cons']:+.4f} | "
              f"kd/kf={res['k_diss_eff_over_kf']:.2f} D_hyp/eps={res['D_hyp_over_eps']:.4f} | "
              f"sum(T+D)={res['T_w2U_over_eps']+res['D_ray_over_eps']+res['D_hyp_over_eps']:.6f} | "
              f"|Pm|/Pp={res['abs_Pm_over_Pp']:.3e} | edge={res['edge_frac']:.1e}")
    out["sweep_efficiency"] = sweep_eff

    # (1c-ii) Critical-layer transition sweep: cross U0 / c_x = 1 at FIXED Up_rms/N = 0.05!
    print("\n=== (1c-ii) Critical-layer transition U0/cx (fixed Up_rms/N=0.05, kx=16, kz0=8, m_s=1, r=0.02, nu_h=1e-16) ===")
    sweep_cl = []
    # Fix U0 = 1.0, m_s = 1 => Up_rms = 0.7071; set N = 14.142 => Up_rms/N = 0.05
    # Vary U0/cx = U0 * kf / N by varying U0 AND N proportionally so Up_rms/N = 0.05 stays fixed!
    kf_cl = np.hypot(16.0, 8.0)  # 17.8885
    for U0_over_cx in [0.25, 0.5, 0.75, 0.9, 1.0, 1.2, 1.5, 2.0]:
        # cx = N / kf_cl; U0 = U0_over_cx * cx; Up_rms/N = (U0 / sqrt(2)) / N = U0_over_cx / (sqrt(2)*kf_cl)
        # Wait: to keep Up_rms/N = 0.05 fixed AND change U0/cx, vary m_s or kf!
        # Let's keep N = 40, m_s = 1, U0 = 2.828 (Up_rms/N = 0.05 => cx = 2.828 / U0_over_cx => kf = N / cx)!
        N_cl = 40.0
        U0_cl = 0.05 * np.sqrt(2.0) * N_cl  # 2.8284
        cx_target = U0_cl / U0_over_cx
        kf_t = N_cl / cx_target
        kx_t = kf_t * (2.0 / np.sqrt(5.0))
        kz_t = kf_t * (1.0 / np.sqrt(5.0))
        M_cl = max(96, int(3.0 * kf_t + 64))
        # Use hyperviscosity scaled so dissipation wavenumber kd ~ 3 * kf_t (strong scale separation in k_z)
        kd_t = 4.0 * kf_t
        nu_h_cl = 1.0 / (kd_t ** 8)
        U_cl = {1: 0.5 * U0_cl, -1: 0.5 * U0_cl}
        res = solve_steady_budgets(kx=kx_t, kz0=kz_t, m_s=1.0, M=M_cl, N=N_cl,
                                   U_modes=U_cl, dN2_modes={}, r=0.05, nu_h=nu_h_cl, p_h=4)
        sweep_cl.append({"U0_over_cx": U0_over_cx, **res})
        print(f"U0/cx={U0_over_cx:.2f} kf={kf_t:5.2f} M={M_cl:3d} | T_w2U/eps={res['T_w2U_over_eps']:+.4f} "
              f"pred={res['pred_T_from_P_cons']:+.4f} | kd/kf={res['k_diss_eff_over_kf']:.2f} "
              f"D_hyp/eps={res['D_hyp_over_eps']:.3f} | |Pm|/Pp={res['abs_Pm_over_Pp']:.3e} | edge={res['edge_frac']:.1e}")
    out["sweep_critical_layer"] = sweep_cl

    # (1d) Sweep damping ratio r/wf (testing unified formula!) at weak shear U0=0.1 so perturbative theory is exact!
    print("\n=== (1d) Unified ratio formula test (weak shear U0=0.1, kx=6, kz0=6, N=40, wf=28.28) ===")
    sweep_gamma = []
    U_wk = {1: 0.05, -1: 0.05}
    for r_val in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0]:
        res = solve_steady_budgets(kx=6.0, kz0=6.0, m_s=1.0, M=48, N=40.0,
                                   U_modes=U_wk, dN2_modes={}, r=r_val, nu_h=0.0)
        sweep_gamma.append(res)
        print(f"r/wf={r_val/res['wf']:.4f} | |Pm|/Pp={res['abs_Pm_over_Pp']:.3e} | "
              f"T_opp/eps={res['T_w2U_opp_over_eps']:+.3e} | "
              f"ratio_th={res['ratio_theory_opp_to_same']:.3e}")
    out["sweep_gamma"] = sweep_gamma

    # (1e) Sweep wave angle/frequency wf/N = cos(theta) at fixed kf=10, U0=1, N=40, r=0.2
    print("\n=== (1e) Sweep wave frequency wf/N (kf=10, U0=1, N=40, m_s=1, r=0.2) ===")
    sweep_angle = []
    for theta_deg in [10, 25, 45, 65, 78, 84, 87]:
        kx = 10.0 * np.cos(np.radians(theta_deg))
        kz0 = 10.0 * np.sin(np.radians(theta_deg))
        res = solve_steady_budgets(kx=kx, kz0=kz0, m_s=1.0, M=80, N=40.0,
                                   U_modes=U_cos, dN2_modes={}, r=0.2, nu_h=0.0)
        sweep_angle.append(res)
        print(f"th={theta_deg:2d} deg wf/N={res['wf_over_N']:.3f} Up/wf={res['Up_over_wf']:.3f} | "
              f"|Pm|/Pp={res['abs_Pm_over_Pp']:.3e} | T_w2U/eps={res['T_w2U_over_eps']:+.4f} "
              f"T_opp/eps={res['T_w2U_opp_over_eps']:+.3e} | edge={res['edge_frac']:.1e}")
    out["sweep_angle"] = sweep_angle

    # (1f) Stratification anomaly delta_N2 / N^2 sweep (B-mode scattering!)
    print("\n=== (1f) Mean stratification anomaly delta_N2/N^2 sweep (U0=1, kx=6, kz0=6, N=40, r=0.2) ===")
    sweep_dN2 = []
    for delta_B in [0.0, 0.02, 0.05, 0.1, 0.2, 0.4]:
        # dN2(z) = delta_B * N^2 * cos(2*m_s*z) (matching Fitzgerald-Farrell m_B = 2*m_U!)
        dN2_modes = {2: 0.5 * delta_B * (40.0**2), -2: 0.5 * delta_B * (40.0**2)}
        res = solve_steady_budgets(kx=6.0, kz0=6.0, m_s=1.0, M=64, N=40.0,
                                   U_modes=U_cos, dN2_modes=dN2_modes, r=0.2, nu_h=0.0)
        sweep_dN2.append({"delta_B": delta_B, **res})
        print(f"dN2/N^2={delta_B:.2f} | |Pm|/Pp={res['abs_Pm_over_Pp']:.3e} | "
              f"dPp_opp_B={res['dPp_opp_B_norm']:+.3e} dPp_same_B={res['dPp_same_B_norm']:+.3e} | "
              f"T_w2U/eps={res['T_w2U_over_eps']:+.4f}")
    out["sweep_dN2"] = sweep_dN2

    # (1g) Non-harmonic shear profile check
    print("\n=== (1g) Non-harmonic shear U(z) = cos(z) + 0.3 cos(2z - 0.5) ===")
    U_nh = {1: 0.5, -1: 0.5, 2: 0.15 * np.exp(-0.5j), -2: 0.15 * np.exp(0.5j)}
    sweep_nh = []
    for N in [10.0, 20.0, 40.0, 80.0]:
        res = solve_steady_budgets(kx=8.0, kz0=4.0, m_s=1.0, M=80, N=N,
                                   U_modes=U_nh, dN2_modes={}, r=0.2, nu_h=0.0)
        sweep_nh.append(res)
        print(f"N={N:4.1f} Up/N={res['Up_over_N']:.4f} | |Pm|/Pp={res['abs_Pm_over_Pp']:.3e} | "
              f"T_w2U/eps={res['T_w2U_over_eps']:+.4f} (pred={res['pred_T_from_P_cons']:+.4f})")
    out["sweep_nonharmonic"] = sweep_nh

    # (1h) Truncation convergence table M = 16, 32, 48, 64, 96, 128
    print("\n=== (1h) Vertical truncation convergence (strong shear U0=1.5, kx=8, kz0=4, N=40, r=0.08, nu_h=1e-14) ===")
    conv_M = []
    for M_val in [16, 32, 48, 64, 96, 128]:
        res = solve_steady_budgets(kx=8.0, kz0=4.0, m_s=1.0, M=M_val, N=40.0,
                                   U_modes=U_str, dN2_modes={}, r=0.08, nu_h=1e-14, p_h=4)
        conv_M.append(res)
        print(f"M={M_val:3d} | T_w2U/eps={res['T_w2U_over_eps']:.10f} | "
              f"|Pm|/Pp={res['abs_Pm_over_Pp']:.10e} | edge={res['edge_frac']:.2e} | res={res['max_residual']:.2e}")
    out["convergence_M"] = conv_M

    # (1i) Transient unforced packet test (Fjortoft-like initial sign!)
    print("\n=== (1i) Unforced transient wave-packet test ===")
    out["transient_packet"] = transient_packet_test()
    for row in out["transient_packet"]:
        print(f"{row['label']:28s} | dEU(0.1)={row['dEU_early_t0p1']:+.4e} "
              f"min={row['dEU_min']:+.4e} final={row['dEU_final_t4']:+.4f} | "
              f"max|Pm|/P0={row['max_abs_Pm_over_P0']:.3e} (dress={row['pred_dressing_max']:.3e})")

    # (1j) White-noise prefactor test (kf=10, U0=0.1, m_s=1, r=0.2)
    print("\n=== (1j) White-noise prefactor test |Pm|/Pp vs sin^2(theta)/(8 Ri_rms) (kf=10, U0=0.1, r=0.2) ===")
    pref_rows = []
    U_pf = {1: 0.05, -1: 0.05}
    for Nv in [40.0, 80.0, 160.0]:
        for th in [20.0, 45.0, 70.0]:
            kx = 10.0 * np.cos(np.radians(th))
            kz0 = 10.0 * np.sin(np.radians(th))
            res = solve_steady_budgets(kx=kx, kz0=kz0, m_s=1.0, M=32, N=Nv, U_modes=U_pf, dN2_modes={}, r=0.2)
            sin2 = np.sin(np.radians(th)) ** 2
            Ri_rms = (Nv / res["Up_rms"]) ** 2
            pred_16 = sin2 / (16.0 * Ri_rms)
            pred_8 = sin2 / (8.0 * Ri_rms)
            pref_rows.append({
                "N": Nv, "theta_deg": th, "kf": 10.0,
                "abs_Pm_over_Pp": res["abs_Pm_over_Pp"],
                "pred_sin2_over_8Ri": float(pred_8),
                "ratio_to_sin2_over_16Ri": float(res["abs_Pm_over_Pp"] / pred_16),
                "ratio_to_sin2_over_8Ri": float(res["abs_Pm_over_Pp"] / pred_8),
            })
            print(f"N={Nv:5.1f} th={th:2.0f} deg | |Pm|/Pp={res['abs_Pm_over_Pp']:.4e} "
                  f"| ratio/(sin^2/16Ri)={res['abs_Pm_over_Pp']/pred_16:.4f} "
                  f"| ratio/(sin^2/8Ri)={res['abs_Pm_over_Pp']/pred_8:.4f}")
    out["prefactor_test"] = pref_rows

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_ql_lyapunov.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
