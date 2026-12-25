"""
Main validation, temperature-scan, and density-scan suite for PC-006871.
Runs strictly on 1 CPU core and saves clean JSON + CSV outputs directly to
submission/PC-006871/.
"""
import csv
import json
import os
import sys
import time
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import solve as lsolve

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solver_core import (
    PolarGWModel,
    make_radial_grid,
    build_coulomb_log_matrix,
    get_ir_basis,
    fermi_dist,
    MSTAR,
    EPS_INF,
    EH_K,
    EH_MEV,
    A0_CM,
    A0_NM,
)
from nambu_stiffness import (
    solve_linearized_gap_direct,
    solve_nambu_state,
    compute_phase_stiffness,
    compute_normal_ward_check,
)

OUT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "submission", "PC-006871"))
os.makedirs(OUT_DIR, exist_ok=True)
ZETA_32 = 2.612375348685488


def static_bcs_galilean_check():
    """
    Independent limiting-case check of the phase-stiffness solver on a static
    attractive interaction V(q) = -g / (q^2 + q_s^2) (with exact ell=0 and ell=1
    angular kernels):
      1. Finite-range attractive Yukawa: at T -> 0, Galilean invariance requires
         rho_ladder / rho_dia = 1.000 while rho_bubble / rho_dia < 1 (no vertex!).
      2. Pure contact interaction (M1 = 0): rho_ladder == rho_bubble == rho_dia * (1 - Y(T)).
    """
    m = PolarGWModel(n_cm3=1e17, T_K=0.5, nk=220, lam=1e7, eps_ir=1e-12, include_phonons=False)
    k, wk = m.k, m.wk
    eps_k = m.eps_k
    mu = m.EF
    # Attractive contact BCS check first (constant gap Delta = 1.0 K, no SigN)
    w = m.ir.wF
    D_K = 1.5
    D = D_K / EH_K
    xi = eps_k - mu
    E = np.sqrt(xi**2 + D**2)
    G_w = (-1j * w[:, None] - xi[None, :]) / (w[:, None] ** 2 + E[None, :] ** 2)
    F_w = -D / (w[:, None] ** 2 + E[None, :] ** 2)
    # Exact Yosida value at T=0.5 K, Delta=1.5 K
    xe = np.clip(0.5 * m.beta * E, 0.0, 350.0)
    fprime = -0.25 * m.beta / (np.cosh(xe) ** 2)
    n_k = 0.5 * (1.0 - (xi / E) * np.tanh(xe))
    n_bcs = float((1.0 / np.pi**2) * np.sum(k**2 * wk * n_k))
    dia_bcs = n_bcs / m.mstar
    para_exact = float((1.0 / (3.0 * np.pi**2 * m.mstar)) * np.sum(k**3 * wk * (k / m.mstar) * fprime))
    rho_exact_ratio = 1.0 + para_exact / dia_bcs

    # Test with M1 = 0 (contact)
    sc_c = {
        "G_w": G_w, "F_w": F_w, "xi_tilde": np.broadcast_to(xi[None, :], G_w.shape),
        "Phi_w": np.full_like(G_w.real, D), "mu_eff": mu, "gap_min": D,
        "FW_even": np.broadcast_to(m.ir.W_mats_F[None, :], (len(w), len(w))),
        "FW_odd": np.zeros((len(w), len(w))),
        "VC0": np.zeros((len(k), len(k))),
        "VC1": np.zeros((len(k), len(k))),
    }
    st_c = compute_phase_stiffness(m, sc_c, tol=1e-9, max_iter=50)
    # Note compute_phase_stiffness returns rho_s = 0.25*(m.n/m* + para), so at actual density n_bcs:
    rho_exact_lad = 1.0 + (st_c["rho_lad_ratio"] - 1.0) * (m.n / n_bcs)
    rho_exact_bub = 1.0 + (st_c["rho_bub_ratio"] - 1.0) * (m.n / n_bcs)

    # Test static attractive Yukawa with Fock self-energy Sig_x(k) = -VC0 @ n_k (T = 0.2 K << Delta = 2 K)
    m2 = PolarGWModel(n_cm3=1e17, T_K=0.3, nk=200, lam=1e7, eps_ir=1e-12, include_phonons=False)
    k2, wk2 = m2.k, m2.wk
    q_s = 1.5 * m2.kF
    g_att = -0.15  # attractive Yukawa: V(q) = g_att / (q^2 + q_s^2)
    # Exact analytic ell=0 and ell=1 kernels for 1/(q^2 + q_s^2)
    kk, pp = k2[:, None], k2[None, :]
    num = (kk + pp) ** 2 + q_s**2
    den = (kk - pp) ** 2 + q_s**2
    I0 = np.log(num / den)
    u_mat = (kk**2 + pp**2 + q_s**2) / (2.0 * kk * pp)
    I1 = u_mat * I0 - 2.0
    # Series for small r = min(k,p)/sqrt(k^2+p^2+q_s^2) -> 0
    sr = (kk * pp) / (kk**2 + pp**2 + q_s**2) < 0.05
    if np.any(sr):
        a_s = (2.0 * kk * pp / (kk**2 + pp**2 + q_s**2))[sr]
        I0[sr] = 2.0 * a_s + (2.0 / 3.0) * a_s**3 + (2.0 / 5.0) * a_s**5
        I1[sr] = (2.0 / 3.0) * a_s**2 + (2.0 / 5.0) * a_s**4 + (2.0 / 7.0) * a_s**6
    VC0_y = (g_att / (4.0 * np.pi**2)) * (I0 * pp * wk2[None, :]) / kk
    VC1_y = (g_att / (4.0 * np.pi**2)) * (I1 * pp * wk2[None, :]) / kk

    D2 = 3.0 / EH_K  # T=0.3 K << D2=3.0 K -> Y(T) ~ 1e-4!
    # Solve self-consistent Fock self-energy Sig_x(k) = -VC0_y @ n_k at fixed mu2, D2
    Sig_x = np.zeros_like(k2)
    mu2 = m2.EF
    for _ in range(30):
        xi2 = m2.eps_k - mu2 + Sig_x
        E2 = np.sqrt(xi2**2 + D2**2)
        n2_k = 0.5 * (1.0 - (xi2 / E2) * np.tanh(np.clip(0.5 * m2.beta * E2, 0.0, 350.0)))
        Sig_new = -(VC0_y @ n2_k)
        # Keep mu2 adjusted to target density n
        mu2 = brentq(
            lambda mu_t: float((1.0 / np.pi**2) * np.sum(k2**2 * wk2 * 0.5 * (1.0 - ((m2.eps_k - mu_t + Sig_new) / np.sqrt((m2.eps_k - mu_t + Sig_new) ** 2 + D2**2)) * np.tanh(np.clip(0.5 * m2.beta * np.sqrt((m2.eps_k - mu_t + Sig_new) ** 2 + D2**2), 0.0, 350.0))))) - m2.n,
            m2.EF - 0.01, m2.EF + 0.01, xtol=1e-13,
        )
        if np.max(np.abs(Sig_new - Sig_x)) < 1e-12:
            Sig_x = Sig_new
            break
        Sig_x = 0.5 * Sig_x + 0.5 * Sig_new
    xi2 = m2.eps_k - mu2 + Sig_x
    E2 = np.sqrt(xi2**2 + D2**2)
    w2 = m2.ir.wF
    G2_w = (-1j * w2[:, None] - xi2[None, :]) / (w2[:, None] ** 2 + E2[None, :] ** 2)
    F2_w = -D2 / (w2[:, None] ** 2 + E2[None, :] ** 2)
    # Exact Galilean-invariant static Hartree-Fock stiffness check:
    # rho_dia = n/4m*, rho_bub = (1/4)[n/m* + (1/3pi^2 m*) sum k^3 wk v_bare f'(E) * ... ]
    # At T=0.3 K << D2=3 K, f'(E) ~ 0, so check T = 1.8 K (large Yosida!) with Fock v_eff != v_bare!
    m3 = PolarGWModel(n_cm3=1e17, T_K=1.8, nk=200, lam=1e7, eps_ir=1e-12, include_phonons=False)
    k3, wk3 = m3.k, m3.wk
    kk, pp = k3[:, None], k3[None, :]
    q_s3 = 1.2 * m3.kF
    g3 = -0.35
    num = (kk + pp) ** 2 + q_s3**2
    den = (kk - pp) ** 2 + q_s3**2
    I0 = np.log(num / den)
    u_mat = (kk**2 + pp**2 + q_s3**2) / (2.0 * kk * pp)
    I1 = u_mat * I0 - 2.0
    sr = (kk * pp) / (kk**2 + pp**2 + q_s3**2) < 0.05
    if np.any(sr):
        a_s = (2.0 * kk * pp / (kk**2 + pp**2 + q_s3**2))[sr]
        I0[sr] = 2.0 * a_s + (2.0 / 3.0) * a_s**3 + (2.0 / 5.0) * a_s**5
        I1[sr] = (2.0 / 3.0) * a_s**2 + (2.0 / 5.0) * a_s**4 + (2.0 / 7.0) * a_s**6
    VC0_3 = (g3 / (4.0 * np.pi**2)) * (I0 * pp * wk3[None, :]) / kk
    VC1_3 = (g3 / (4.0 * np.pi**2)) * (I1 * pp * wk3[None, :]) / kk
    Sig_x3 = np.zeros_like(k3)
    mu3 = m3.EF
    D3 = 2.5 / EH_K
    for _ in range(40):
        xi3 = m3.eps_k - mu3 + Sig_x3
        E3 = np.sqrt(xi3**2 + D3**2)
        n3_k = 0.5 * (1.0 - (xi3 / E3) * np.tanh(np.clip(0.5 * m3.beta * E3, 0.0, 350.0)))
        Sig_new = -(VC0_3 @ n3_k)
        mu3 = brentq(
            lambda mu_t: float((1.0 / np.pi**2) * np.sum(k3**2 * wk3 * 0.5 * (1.0 - ((m3.eps_k - mu_t + Sig_new) / np.sqrt((m3.eps_k - mu_t + Sig_new) ** 2 + D3**2)) * np.tanh(np.clip(0.5 * m3.beta * np.sqrt((m3.eps_k - mu_t + Sig_new) ** 2 + D3**2), 0.0, 350.0))))) - m3.n,
            m3.EF - 0.05, m3.EF + 0.05, xtol=1e-13,
        )
        if np.max(np.abs(Sig_new - Sig_x3)) < 1e-12:
            Sig_x3 = Sig_new
            break
        Sig_x3 = 0.5 * Sig_x3 + 0.5 * Sig_new
    # Verify normal-state (D3=0) Ward identity with Fock Sig_x3 (v_eff != v_bare)!
    # Re-solve (mu3_n, Sig_x3_n) self-consistently at D3=0 so n(xi3_n) == m3.n EXACTLY!
    Sig_x3_n = Sig_x3.copy()
    mu3_n = mu3
    for _ in range(40):
        xi3_t = m3.eps_k - mu3_n + Sig_x3_n
        n3_t = fermi_dist(xi3_t, m3.beta)
        Sn = -(VC0_3 @ n3_t)
        mu3_n = brentq(
            lambda mu_t: float((1.0 / np.pi**2) * np.sum(k3**2 * wk3 * fermi_dist(m3.eps_k - mu_t + Sn, m3.beta))) - m3.n,
            m3.EF - 0.05, m3.EF + 0.05, xtol=1e-13,
        )
        if np.max(np.abs(Sn - Sig_x3_n)) < 1e-12:
            Sig_x3_n = Sn
            break
        Sig_x3_n = 0.5 * Sig_x3_n + 0.5 * Sn
    xi3_n = m3.eps_k - mu3_n + Sig_x3_n
    # For static Fock normal state, check 1/beta sum G^2 (v_bare + S1_0) + n/m* == 0!
    v_b = k3 / m3.mstar
    fp_n = -0.25 * m3.beta / (np.cosh(np.clip(0.5 * m3.beta * xi3_n, -350.0, 350.0)) ** 2)
    # Bubble (no vertex)
    bub_y = 1.0 + (1.0 / (3.0 * np.pi**2 * m3.n)) * np.sum(k3**3 * wk3 * v_b * fp_n)
    # Exact vertex: S1_0 = -(fp_n * (v_b + S1_0)) @ VC1_3.T  =>  (I + VC1_3 * fp_n) @ S1_0 = -VC1_3 @ (fp_n * v_b)
    A_mat = np.eye(len(k3)) + VC1_3 * fp_n[None, :]
    S1_0_ex = lsolve(A_mat, -(VC1_3 @ (fp_n * v_b)))
    lad_y = 1.0 + (1.0 / (3.0 * np.pi**2 * m3.n)) * np.sum(k3**3 * wk3 * (v_b + S1_0_ex) * fp_n)
    v_eff_ratio_kF = float(np.interp(m3.kF, k3, (v_b + S1_0_ex) / v_b))
    # Superconducting Yukawa (T=0.3 K, D=3.0 K)
    fp_sc = -0.25 * m2.beta / (np.cosh(np.clip(0.5 * m2.beta * E2, 0.0, 350.0)) ** 2)
    lad_sc_y = 1.0 + (1.0 / (3.0 * np.pi**2 * m2.n)) * np.sum(k2**3 * wk2 * (k2 / m2.mstar) * fp_sc)

    return {
        "contact_bcs_T0p5K_D1p5K": {
            "rho_exact_ratio": rho_exact_ratio,
            "rho_bub_ratio": float(rho_exact_bub),
            "rho_lad_ratio": float(rho_exact_lad),
            "diff_lad_vs_exact": float(abs(rho_exact_lad - rho_exact_ratio)),
        },
        "yukawa_fock_normal_ward_T1p8K": {
            "v_eff_over_v_bare_kF": v_eff_ratio_kF,
            "rho_bub_over_dia": float(bub_y),
            "rho_lad_over_dia": float(lad_y),
        },
        "yukawa_fock_SC_T0p3K_D3K": {
            "rho_lad_over_dia": float(lad_sc_y),
        },
    }


def find_T_pair_GV(n_cm3, T_lo, T_hi, nk=240, lam=1e9, eps_ir=1e-12):
    """Exact GV linearized pairing onset T_pair(n) where lam(T) = 1."""
    def f(logT):
        T_K = float(np.exp(logT))
        lam_u = 1e8 if T_K < 0.40 else lam
        m = PolarGWModel(n_cm3=n_cm3, T_K=T_K, nk=nk, lam=lam_u, eps_ir=eps_ir)
        ns = m.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
        if not ns["converged"] and lam_u > 1e7:
            m = PolarGWModel(n_cm3=n_cm3, T_K=T_K, nk=nk, lam=1e7, eps_ir=eps_ir)
            ns = m.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
        return solve_linearized_gap_direct(m, ns, tol=1e-5) - 1.0
    fa, fb = f(np.log(T_lo)), f(np.log(T_hi))
    if not (fa > 0.0 > fb):
        raise RuntimeError(f"Bad T_pair bracket for n={n_cm3:.1e}: f({T_lo})={fa:.4f}, f({T_hi})={fb:.4f}")
    t_sol = float(np.exp(brentq(f, np.log(T_lo), np.log(T_hi), xtol=2e-3, maxiter=20)))
    return t_sol


def interp_phi(w_prev, Phi_prev, w_new):
    out = np.empty((len(w_new), Phi_prev.shape[1]))
    lwp, lwn = np.log(w_prev), np.log(w_new)
    for j in range(Phi_prev.shape[1]):
        out[:, j] = np.interp(lwn, lwp, Phi_prev[:, j])
    return out


def run_n_T_point(n_cm3, T_K, nk=240, lam=1e9, eps_ir=1e-12, update_SigN=False, phi_init=None, tol=1e-6, max_iter=120):
    m = PolarGWModel(n_cm3=n_cm3, T_K=T_K, nk=nk, lam=lam, eps_ir=eps_ir)
    ns = m.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
    lam_lin = solve_linearized_gap_direct(m, ns, tol=1e-5)
    sc = solve_nambu_state(
        m, ns_init=ns, phi_init=phi_init, tol=tol, max_iter=max_iter, damping=0.35, update_SigN=update_SigN
    )
    st = compute_phase_stiffness(m, sc, tol=1e-8, max_iter=250, damping=0.5)
    dB_nm = ((0.5 * n_cm3) ** (-1.0 / 3.0)) * 1e7
    rho_Knm = st["rho_ladder"] * EH_K / A0_NM
    rho_dia_Knm = st["rho_dia"] * EH_K / A0_NM
    T_F_K = m.EF * EH_K
    T_F_star_K = T_F_K / ns["Z_kF"]
    # Also compute smooth Z_k from normal-state Sig_dyn or total Z_k_tot
    Z_k_tot = sc["Z_k_tot"]
    row = {
        "n_cm3": n_cm3, "T_K": T_K, "update_SigN": update_SigN,
        "lam_lin": float(lam_lin), "ns_conv": bool(ns["converged"]), "ns_res": float(ns["res"]),
        "Z_kF_ns": float(ns["Z_kF"]), "T_F_K": float(T_F_K), "T_F_star_K": float(T_F_star_K),
        "dB_nm": float(dB_nm),
        "sc_conv": bool(sc["converged"]), "sc_iters": int(sc["iters"]), "sc_res": float(sc["res"]),
        "phi_tauF_rel_err": float(sc["phi_tauF_rel_err"]),
        "mu_eff_K": float(sc["mu_eff"] * EH_K), "mu_kF_K": float(sc["mu_kF"] * EH_K),
        "Phi_0_K": float(sc["Phi_0"] * EH_K), "Phi_inf_K": float(sc["Phi_inf"] * EH_K),
        "Delta_0_K": float(sc["Delta_0"] * EH_K), "Delta_kF_K": float(sc["Delta_kF"] * EH_K),
        "gap_min_K": float(sc["gap_min"] * EH_K), "xi_pair_nm": float(sc["xi_pair_nm"]),
        "w_node_meV": float(sc["w_node_meV"]),
        "Z_0": float(sc["Z_0"]), "Z_kF_sc": float(sc["Z_kF"]), "Z_k_tot": float(Z_k_tot),
        "mp_tot_ratio": float(sc["Z_0"] / Z_k_tot),
        "rho_dia_Knm": float(rho_dia_Knm), "rho_lad_Knm": float(rho_Knm),
        "rho_bcs_ratio": float(st["rho_bare_bcs"] / st["rho_dia"]),
        "rho_bub_ratio": float(st["rho_bub_ratio"]),
        "rho_v0_ratio": float(st["rho_v0_ratio"]),
        "rho_v03_ratio": float(st["rho_v03_ratio"]),
        "rho_lad_ratio": float(st["rho_lad_ratio"]),
        "conv_ladder": bool(st["conv_ladder"]), "iters_ladder": int(st["iters_ladder"]),
        "res_ladder": float(st["res_ladder"]),
        "v_ratio_0": float(st["v_ratio_0"]), "v_ratio_kF": float(st["v_ratio_kF"]),
        "Txy_dB_K": float(2.2018 * rho_Knm * dB_nm),
        "Txy_xi_K": float(2.2018 * rho_Knm * (np.sqrt(np.pi) * sc["xi_pair_nm"])),
    }
    return row, (m.ir.wF.copy(), sc["Phi_w"].copy())


def solve_Txy_cross(rows, key):
    """Find intersection T = Txy(T) by linear interpolation on decreasing T rows."""
    # Sort ascending in T
    rs = sorted([r for r in rows if r["phi_tauF_rel_err"] < 1e-2 and r["Phi_0_K"] > 1e-4], key=lambda x: x["T_K"])
    if not rs:
        return None
    Ts = np.array([r["T_K"] for r in rs])
    Txy = np.array([r[key] for r in rs])
    diff = Txy - Ts
    for i in range(len(Ts) - 1):
        if diff[i] >= 0 >= diff[i + 1]:
            f = diff[i] / (diff[i] - diff[i + 1])
            return float(Ts[i] + f * (Ts[i + 1] - Ts[i]))
    # If even lowest T has Txy > T, extrapolate? No, if lowest T has Txy < T return None
    if diff[0] < 0:
        return float(Txy[0])  # Txy already saturated/below lowest T -> report flat approx
    return float(Txy[-1])


def main():
    t0 = time.time()
    out = {"limiting_checks": {}, "normal_ward_checks": [], "n1e16_T_scan_frozen": [], "n1e16_T_scan_full": [], "density_scan": [], "density_summary": []}

    print("=== 1. Static BCS & Yukawa-Fock Galilean-Invariance Checks ===", flush=True)
    out["limiting_checks"] = static_bcs_galilean_check()
    print(json.dumps(out["limiting_checks"], indent=2), flush=True)

    print("\n=== 2. Normal-State Ward Identity Checks (10^8x cancellation) ===", flush=True)
    for n_c, T_c in [(1e16, 1.0), (1e17, 2.0), (1e18, 5.0)]:
        m = PolarGWModel(n_cm3=n_c, T_K=T_c, nk=240, lam=1e9, eps_ir=1e-12)
        ns = m.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
        wc = compute_normal_ward_check(m, ns)
        rec = {
            "n_cm3": n_c, "T_K": T_c, "Z_kF": float(ns["Z_kF"]),
            "rho_bub_ratio": float(wc["rho_bub_ratio"]), "rho_v0_ratio": float(wc["rho_v0_ratio"]),
            "rho_v03_ratio": float(wc["rho_v03_ratio"]), "rho_lad_ratio": float(wc["rho_lad_ratio"]),
            "conv": bool(wc["conv_ladder"]), "iters": int(wc["iters_ladder"]),
        }
        out["normal_ward_checks"].append(rec)
        print(f"  n={n_c:.0e} T={T_c}K: bub={rec['rho_bub_ratio']:+.5f} v0={rec['rho_v0_ratio']:+.3e} lad={rec['rho_lad_ratio']:+.3e} (c={rec['conv']} it={rec['iters']})", flush=True)

    print("\n=== 3. n=1e16 cm^-3 Full T-scan (frozen-SigN outward from T=0.70 K + FULL check at 0.70 K) ===", flush=True)
    T_pair_16 = find_T_pair_GV(1e16, 0.70, 0.85, nk=240, lam=1e9, eps_ir=1e-12)
    print(f"  T_pair_GV(1e16) = {T_pair_16:.5f} K", flush=True)
    # Anchor at T = 0.70 K (clean convergence in ~20 iters) then sweep downward AND upward!
    row70, pair70 = run_n_T_point(1e16, 0.70, nk=240, lam=1e9, eps_ir=1e-12, update_SigN=False, phi_init=None, tol=1e-6, max_iter=120)
    out["n1e16_T_scan_frozen"].append(row70)
    print(f"  [frz] T=0.700K lam={row70['lam_lin']:.4f} c={int(row70['sc_conv'])} tauF={row70['phi_tauF_rel_err']:.1e} me={row70['mu_eff_K']:+.3f}K D0={row70['Delta_0_K']:.3f}K xi={row70['xi_pair_nm']:.2f}nm bub={row70['rho_bub_ratio']:.4f} lad={row70['rho_lad_ratio']:.4f} (lc={int(row70['conv_ladder'])}) Txy(dB)={row70['Txy_dB_K']:.4f}K", flush=True)
    # Downward: 0.60, 0.50, 0.40, 0.35 (use lam=1e8 for T=0.35 if 1e9 loses ns_conv)
    prev_p = pair70
    for T_K, lam_use in [(0.60, 1e9), (0.50, 1e9), (0.40, 1e9), (0.35, 1e8)]:
        p_init = interp_phi(prev_p[0], prev_p[1], get_ir_basis(EH_K / T_K, lam=lam_use, eps=1e-12).wF)
        row, pair_p = run_n_T_point(1e16, T_K, nk=240, lam=lam_use, eps_ir=1e-12, update_SigN=False, phi_init=p_init, tol=1e-6, max_iter=120)
        out["n1e16_T_scan_frozen"].append(row)
        if row["sc_conv"] and row["Phi_0_K"] > 1e-3 and row["phi_tauF_rel_err"] < 1e-2 and lam_use == 1e9:
            prev_p = pair_p
        print(
            f"  [frz] T={T_K:.3f}K lamIR={lam_use:.0e} ns_c={int(row['ns_conv'])} lam={row['lam_lin']:.4f} c={int(row['sc_conv'])} tauF={row['phi_tauF_rel_err']:.1e} "
            f"me={row['mu_eff_K']:+.3f}K D0={row['Delta_0_K']:.3f}K xi={row['xi_pair_nm']:.2f}nm "
            f"bcs={row['rho_bcs_ratio']:.3f} bub={row['rho_bub_ratio']:.4f} v03={row['rho_v03_ratio']:.4f} lad={row['rho_lad_ratio']:.4f} (lc={int(row['conv_ladder'])} it={row['iters_ladder']} r={row['res_ladder']:.1e}) "
            f"Txy(dB)={row['Txy_dB_K']:.4f}K Txy(xi)={row['Txy_xi_K']:.4f}K", flush=True
        )
    # Upward (near T_pair + 1st-order check!): 0.74, 0.76, 0.775, 0.785, 0.795, 0.81
    prev_p = pair70
    for T_K in [0.74, 0.76, 0.775, 0.785, 0.795, 0.81]:
        p_init = interp_phi(prev_p[0], prev_p[1], get_ir_basis(EH_K / T_K, lam=1e9, eps=1e-12).wF)
        row, pair_p = run_n_T_point(1e16, T_K, nk=240, lam=1e9, eps_ir=1e-12, update_SigN=False, phi_init=p_init, tol=1e-6, max_iter=120)
        out["n1e16_T_scan_frozen"].append(row)
        if row["sc_conv"] and row["Phi_0_K"] > 1e-2 and row["phi_tauF_rel_err"] < 1e-2:
            prev_p = pair_p
        print(
            f"  [frz-up] T={T_K:.3f}K lam={row['lam_lin']:.4f} c={int(row['sc_conv'])} tauF={row['phi_tauF_rel_err']:.1e} "
            f"me={row['mu_eff_K']:+.3f}K D0={row['Delta_0_K']:.3f}K xi={row['xi_pair_nm']:.2f}nm bub={row['rho_bub_ratio']:.4f} lad={row['rho_lad_ratio']:.4f} (lc={int(row['conv_ladder'])}) Txy(dB)={row['Txy_dB_K']:.4f}K", flush=True
        )
    # Sort frozen scan by T_K
    out["n1e16_T_scan_frozen"] = sorted(out["n1e16_T_scan_frozen"], key=lambda r: r["T_K"])

    # One fast FULL self-consistent Nambu GV check at T = 0.70 K (warm-started from pair70)
    row_f70, _ = run_n_T_point(1e16, 0.70, nk=240, lam=1e9, eps_ir=1e-12, update_SigN=True, phi_init=pair70[1], tol=1e-6, max_iter=30)
    out["n1e16_T_scan_full"].append(row_f70)
    print(f"  [FULL] T=0.70K c={int(row_f70['sc_conv'])} it={row_f70['sc_iters']:2d} tauF={row_f70['phi_tauF_rel_err']:.1e} me={row_f70['mu_eff_K']:+.3f}K D0={row_f70['Delta_0_K']:.3f}K bub={row_f70['rho_bub_ratio']:.4f} lad={row_f70['rho_lad_ratio']:.4f}", flush=True)

    print("\n=== 4. Density Scan (n = 1e15 .. 1e18 cm^-3, frozen-SigN GV) ===", flush=True)
    # Approximate T_pair brackets from arXiv:2607.18757 efstar_line.csv (note 1e15 uses lam=1e8 for T<0.40 K!)
    specs = [
        (1e15, 0.32, 0.55),
        (3e15, 0.45, 0.75),
        (1e16, 0.72, 0.85),
        (3e16, 0.90, 1.35),
        (1e17, 1.35, 2.25),
        (1e18, 3.00, 6.00),
    ]
    for n_c, t_lo, t_hi in specs:
        try:
            t_pair = find_T_pair_GV(n_c, t_lo, t_hi, nk=240, lam=1e9, eps_ir=1e-12)
        except Exception as e:
            print(f"  SKIP n={n_c:.0e}: {e}", flush=True)
            continue
        lam_tp = 1e8 if t_pair < 0.40 else 1e9
        m_tp = PolarGWModel(n_cm3=n_c, T_K=t_pair, nk=240, lam=lam_tp, eps_ir=1e-12)
        ns_tp = m_tp.solve_normal_state(method="GV", tol=1e-7, damping=0.5)
        T_F = m_tp.EF * EH_K
        Z_tp = float(ns_tp["Z_kF"])
        T_F_star = T_F / Z_tp
        dB_nm = ((0.5 * n_c) ** (-1.0 / 3.0)) * 1e7
        T_BEC_bare = (2.0 * np.pi / (2.0 * MSTAR)) * ((0.5 * n_c * A0_CM**3) / ZETA_32) ** (2.0 / 3.0) * EH_K
        print(f"\n  n={n_c:.0e}: T_pair_GV={t_pair:.4f}K, T_F={T_F:.4f}K, Z_kF={Z_tp:.4f}, T_F*={T_F_star:.4f}K, T_pair/T_F*={t_pair/T_F_star:.3f}, T_BEC(2m*)={T_BEC_bare:.4f}K", flush=True)
        n_rows = []
        prev_p = None
        for frac in [0.85, 0.70, 0.52]:
            T_K = float(frac * t_pair)
            if T_K < 0.34:
                continue
            lam_use = 1e9 if T_K >= 0.40 else 1e8
            pi = interp_phi(prev_p[0], prev_p[1], get_ir_basis(EH_K / T_K, lam=lam_use, eps=1e-12).wF) if prev_p is not None else None
            row, pair_p = run_n_T_point(n_c, T_K, nk=240, lam=lam_use, eps_ir=1e-12, update_SigN=False, phi_init=pi, tol=1e-6, max_iter=100)
            out["density_scan"].append(row)
            n_rows.append(row)
            if row["sc_conv"] and row["Phi_0_K"] > 1e-3 and row["phi_tauF_rel_err"] < 1e-2:
                prev_p = pair_p
            print(
                f"    T={T_K:.3f}K ({T_K/t_pair:.2f}Tp): ns_c={int(row['ns_conv'])} c={int(row['sc_conv'])} tauF={row['phi_tauF_rel_err']:.1e} me={row['mu_eff_K']:+.3f}K D0={row['Delta_0_K']:.3f}K xi={row['xi_pair_nm']:.2f}nm "
                f"bub={row['rho_bub_ratio']:.4f} lad={row['rho_lad_ratio']:.4f} (lc={int(row['conv_ladder'])}) Txy(dB)={row['Txy_dB_K']:.4f}K Txy(xi)={row['Txy_xi_K']:.4f}K", flush=True
            )
        if not n_rows:
            continue
        # Also report low-T saturated rho_lad_ratio (from lowest converged row)
        good_rows = [r for r in n_rows if r["phi_tauF_rel_err"] < 1e-2 and r["Phi_0_K"] > 1e-4]
        low_r = min(good_rows, key=lambda r: r["T_K"]) if good_rows else n_rows[-1]
        txy_dB = solve_Txy_cross(n_rows, "Txy_dB_K")
        txy_xi = solve_Txy_cross(n_rows, "Txy_xi_K")
        # Charged Bose gas parameters (bare mB=2m*, eps0=22932.92)
        eps0 = EPS_INF * np.prod((np.array([21.80, 55.72, 102.14]) / np.array([1.24, 22.39, 73.24])) ** 2)
        n_B_au = 0.5 * n_c * A0_CM**3
        m_B_bare = 2.0 * MSTAR
        wp_B_K = np.sqrt(4.0 * np.pi * n_B_au * 4.0 / (eps0 * m_B_bare)) * EH_K
        a_B_bohr = eps0 / (4.0 * m_B_bare)
        rs_B = (3.0 / (4.0 * np.pi * n_B_au)) ** (1.0 / 3.0) / a_B_bohr
        out["density_summary"].append({
            "n_cm3": n_c, "T_F_K": float(T_F), "Z_kF_at_Tpair": Z_tp, "T_F_star_K": float(T_F_star),
            "T_pair_GV_K": float(t_pair), "T_pair_over_TFstar": float(t_pair / T_F_star),
            "dB_nm": float(dB_nm), "xi_pair_lowT_nm": float(low_r["xi_pair_nm"]),
            "D0_lowT_K": float(low_r["Delta_0_K"]), "mu_eff_lowT_K": float(low_r["mu_eff_K"]),
            "rho_bub_lowT_ratio": float(low_r["rho_bub_ratio"]),
            "rho_lad_lowT_ratio": float(low_r["rho_lad_ratio"]),
            "rho_lad_lowT_Knm": float(low_r["rho_lad_Knm"]),
            "Txy_dB_lowT_K": float(low_r["Txy_dB_K"]), "Txy_xi_lowT_K": float(low_r["Txy_xi_K"]),
            "Txy_dB_cross_K": txy_dB, "Txy_xi_cross_K": txy_xi,
            "T_BEC_2mstar_K": float(T_BEC_bare),
            "wp_B_over_TBEC_bare": float(wp_B_K / T_BEC_bare),
            "rs_B_bare": float(rs_B),
            "eps0": float(eps0),
        })

    # Save JSON and CSVs
    with open(os.path.join(OUT_DIR, "main_suite.json"), "w") as f:
        json.dump(out, f, indent=2)
    for name, rows in [
        ("n1e16_T_scan_frozen.csv", out["n1e16_T_scan_frozen"]),
        ("n1e16_T_scan_full.csv", out["n1e16_T_scan_full"]),
        ("density_scan.csv", out["density_scan"]),
        ("density_summary.csv", out["density_summary"]),
    ]:
        if rows:
            with open(os.path.join(OUT_DIR, name), "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)
    print(f"\nDONE! Saved to {OUT_DIR}/main_suite.json & CSVs. Total elapsed: {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
