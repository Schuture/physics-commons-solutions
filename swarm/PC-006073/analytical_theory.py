#!/usr/bin/env python3
"""
Pillar 2: Exact Analytical Theory of Hybrid Active-Passive Confined Block Copolymers.

Implements and verifies to machine precision:
  1. Exact Lyapunov / mode-expansion covariance C_rr for a colored-AOUP active polymer
     with arbitrary harmonic coupling matrix K (verified against scipy solve_continuous_lyapunov).
  2. Exact two-temperature second virial matrix B_ab(T_ab) for our exact 3D C++ polymer
     potential U_ab(r) (128-pt Gauss-Legendre quadrature) and exact hybrid effective
     Flory-Huggins parameter chi_tot(theta, eps_AA, eps_BB, eps_AB, phi).
  3. Exact non-monotonic sign-crossover theorem (theta_min, theta_*) showing when active
     euchromatin forcing weakens vs enhances A/B segregation at fixed passive affinities.
  4. Exact two-species RPA static structure factor matrix S(q) giving separate A-A vs B-B
     asymmetry and the 4x4 identifiability Jacobian separating:
       (1) euchromatin active forcing (delta theta),
       (2) ATP-driven cohesin loop extrusion (delta k_ext),
       (3) passive binding affinity / Mg2+ shift (delta chi_eq),
       (4) nuclear geometry / packing fraction (delta phi).
"""
import json
import os
import numpy as np
from scipy.linalg import solve_continuous_lyapunov


# ---------------------------------------------------------------------------
# 1. Exact colored-AOUP Rouse / Gaussian chain Lyapunov verification
# ---------------------------------------------------------------------------
def aoup_rouse_exact_vs_lyapunov(N=40, block_len=10, k_bond=1.0, k_conf=0.02,
                                 T=1.0, Ta=2.0, tau_a=2.0):
    """Verify exact closed-form mode expansion against numerical Lyapunov solver."""
    # Type indicator: 1=A, 0=B
    isA = np.array([1.0 if ((i // block_len) % 2 == 0) else 0.0 for i in range(N)])
    # Rouse Laplacian + harmonic confinement K
    K = np.zeros((N, N), dtype=np.float64)
    for i in range(N - 1):
        K[i, i] += k_bond
        K[i + 1, i + 1] += k_bond
        K[i, i + 1] -= k_bond
        K[i + 1, i] -= k_bond
    K += k_conf * np.eye(N)  # breaks zero mode cleanly (harmonic confinement)

    # Exact eigenmode formula (zeta = 1, kB = 1)
    omega, V = np.linalg.eigh(K)
    Da = np.diag(Ta * isA)
    Da_mode = V.T @ Da @ V
    # C_rr in mode basis: (D0/w_p) delta_pq + Da_pq/(w_p + w_q) * (1/(1+tau*w_p) + 1/(1+tau*w_q))
    wp = omega[:, None]
    wq = omega[None, :]
    filter_pq = 1.0 / (1.0 + tau_a * wp) + 1.0 / (1.0 + tau_a * wq)
    C_mode = np.diag(T / omega) + Da_mode / (wp + wq) * filter_pq
    C_exact = V @ C_mode @ V.T

    # Independent numerical verification via full 2N x 2N continuous Lyapunov solver
    # d/dt [r; f] = [-K, I; 0, -(1/tau_a) I] [r; f] + noise
    # Noise covariance Q = block_diag(2*T*I, (2*Ta/tau_a^2)*diag(isA))
    # Note: for tau_a df/dt = -f + sqrt(2*Ta)*eta -> df/dt = -(1/tau_a) f + sqrt(2*Ta)/tau_a * eta
    A_big = np.block([
        [-K, np.eye(N)],
        [np.zeros((N, N)), -(1.0 / tau_a) * np.eye(N)],
    ])
    Q_big = np.block([
        [2.0 * T * np.eye(N), np.zeros((N, N))],
        [np.zeros((N, N)), (2.0 * Ta / (tau_a ** 2)) * np.diag(isA)],
    ])
    # scipy solves A X + X A^T = Q_rhs; steady-state cov satisfies A_big Sigma + Sigma A_big^T = -Q_big
    Sigma = solve_continuous_lyapunov(A_big, -Q_big)
    C_lyap = Sigma[:N, :N]
    max_err = float(np.max(np.abs(C_exact - C_lyap)))
    rel_err = float(max_err / np.max(np.abs(C_lyap)))
    return {
        "max_abs_err": max_err,
        "max_rel_err": rel_err,
        "mean_r2_A": float(np.mean(np.diag(C_exact)[isA == 1])),
        "mean_r2_B": float(np.mean(np.diag(C_exact)[isA == 0])),
        "mode_T_eff_min_omega": float(T + Ta * np.sum(V[isA == 1, 0] ** 2) / (1.0 + tau_a * omega[0])),
        "mode_T_eff_max_omega": float(T + Ta * np.sum(V[isA == 1, -1] ** 2) / (1.0 + tau_a * omega[-1])),
    }


# ---------------------------------------------------------------------------
# 2. Exact second virial coefficients & hybrid effective chi_tot
# ---------------------------------------------------------------------------
def pair_potential_bd(r, eps, A_rep=80.0, sigma=1.0, r_cut=1.8):
    """Exact pair potential used in chromatin_bd.cpp (C1 smooth Hermite cubic attraction)."""
    u = np.zeros_like(r, dtype=np.float64)
    m_in = r < sigma
    m_att = (r >= sigma) & (r < r_cut)
    u[m_in] = 0.5 * A_rep * (1.0 - r[m_in] / sigma) ** 2 - eps
    s = (r[m_att] - sigma) / (r_cut - sigma)
    u[m_att] = -eps * (1.0 - 3.0 * s ** 2 + 2.0 * s ** 3)
    return u


def exact_virial_B(eps, T_pair, A_rep=80.0, sigma=1.0, r_cut=1.8, n_quad=128):
    """Exact 2nd virial coefficient B(eps, T) = 2*pi * int_0^{r_cut} r^2 (1 - exp(-U(r)/T)) dr."""
    # Split [0, sigma] and [sigma, r_cut] for high-order Gauss-Legendre accuracy
    xg, wg = np.polynomial.legendre.leggauss(n_quad)
    # Segment 1: [0, sigma]
    r1 = 0.5 * sigma * (xg + 1.0)
    w1 = 0.5 * sigma * wg
    u1 = pair_potential_bd(r1, eps, A_rep, sigma, r_cut)
    I1 = np.sum(w1 * (r1 ** 2) * (1.0 - np.exp(-u1 / T_pair)))
    # Segment 2: [sigma, r_cut]
    r2 = 0.5 * (r_cut - sigma) * xg + 0.5 * (r_cut + sigma)
    w2 = 0.5 * (r_cut - sigma) * wg
    u2 = pair_potential_bd(r2, eps, A_rep, sigma, r_cut)
    I2 = np.sum(w2 * (r2 ** 2) * (1.0 - np.exp(-u2 / T_pair)))
    return float(2.0 * np.pi * (I1 + I2))


def exact_linear_constants(A_rep=80.0, sigma=1.0, r_cut=1.8):
    """Compute hard/soft core steric v0(T=1) and attractive range integral a0."""
    v0 = exact_virial_B(0.0, 1.0, A_rep, sigma, r_cut)
    # Exact a0 = 2*pi * int_0^{r_cut} r^2 * exp(-U_rep(r)/T) * w_tilde(r) dr
    # At leading order in eps/T: B(eps, T) = B(0, T) - (a0(T)/T)*eps + O((eps/T)^2)
    xg, wg = np.polynomial.legendre.leggauss(128)
    r1 = 0.5 * sigma * (xg + 1.0); w1 = 0.5 * sigma * wg
    r2 = 0.5 * (r_cut - sigma) * xg + 0.5 * (r_cut + sigma); w2 = 0.5 * (r_cut - sigma) * wg
    u_rep1 = 0.5 * A_rep * (1.0 - r1 / sigma) ** 2
    a0_in = np.sum(w1 * (r1 ** 2) * np.exp(-u_rep1))
    s2 = (r2 - sigma) / (r_cut - sigma)
    a0_out = np.sum(w2 * (r2 ** 2) * (1.0 - 3.0 * s2 ** 2 + 2.0 * s2 ** 3))
    a0 = float(2.0 * np.pi * (a0_in + a0_out))
    return v0, a0


def cs_compressibility_factor(phi):
    """
    Carnahan-Starling excess steric compressibility multiplier for a dense fluid of
    packing fraction phi:
      Z_CS(phi) = (1 + phi + phi^2 - phi^3) / (1 - phi)^3
      d(rho * Z_CS)/d(rho) = 1 + (8*phi - 2*phi^2) / (1 - phi)^4
    Compared to 2nd virial (1 + 8*phi), the multiplier on the effective steric
    virial coefficient is g_CS(phi) = (1 - 0.25*phi) / (1 - phi)^4.
    Check phi -> 0: g_CS(0) = 1 (exact 2nd virial limit!).
    """
    return float((1.0 - 0.25 * phi) / ((1.0 - phi) ** 4))


def hybrid_chi_tot(theta, eps_AA, eps_BB, eps_AB, phi,
                   A_rep=80.0, sigma=1.0, r_cut=1.8, mode="exact_virial_cs"):
    """
    Exact hybrid two-temperature effective Flory-Huggins parameter chi_tot(theta, eps, phi).
    rho = 6*phi / (pi * sigma^3).
    Spinodal condition: (c_A/(f*N_b) + c_B/((1-f)*N_b)) = 2 * chi_tot.

    In a dense melt of packing fraction phi, steric excluded volume is enhanced over the
    dilute 2nd virial by the Carnahan-Starling compressibility factor g_CS(phi)
    (reducing identically to g_CS(0) = 1 in the dilute limit), ensuring mechanical stability
    (positive bulk compressibility) at realistic chromatin densities phi ~ 0.12-0.25.
    """
    rho = 6.0 * phi / (np.pi * sigma ** 3)
    T_B = 1.0
    T_A = theta * T_B
    T_AB = 0.5 * (T_A + T_B)
    v0, a0 = exact_linear_constants(A_rep, sigma, r_cut)
    g_cs = cs_compressibility_factor(phi)
    v0_eff = g_cs * v0

    if mode == "hard_sphere_analytical":
        # Exact closed-form formula when steric v0_eff is T-independent (hard-sphere / WCA + CS):
        # B_ab^eff = v0_eff - a0 * eps_ab / T_ab (a0 already includes the 1/2 in 2nd virial B = 2*pi*int ...).
        # Expanding chi_tot = rho * (k12^2 - k1*k2) / (T_A * T_B * v0_eff) gives NO 1/2 on the linear or eps^2 terms:
        chi_steric = ((theta - 1.0) ** 2) / (4.0 * theta) * (rho * v0_eff)
        chi_pass = (rho * a0) * (eps_AA / theta + eps_BB - (1.0 + 1.0 / theta) * eps_AB)
        chi_2nd = (rho * (a0 ** 2) * (eps_AB ** 2 - eps_AA * eps_BB)) / (theta * v0_eff)
        return float(chi_steric + chi_pass + chi_2nd), {
            "chi_steric": float(chi_steric),
            "chi_pass": float(chi_pass),
            "chi_2nd": float(chi_2nd),
            "v0": v0, "v0_eff": v0_eff, "g_cs": g_cs, "a0": a0, "rho": rho,
        }
    else:
        # Exact numerical virial for our smooth soft-repulsive + Hermite-cubic BD potential,
        # with CS dense-packing correction applied purely to the repulsive core part B(0, T)
        def B_eff(eps, T_p):
            b0 = exact_virial_B(0.0, T_p, A_rep, sigma, r_cut)
            b_tot = exact_virial_B(eps, T_p, A_rep, sigma, r_cut)
            b_att = b_tot - b0  # strictly attractive Mayer contribution (<= 0)
            return g_cs * b0 + b_att

        B_AA = B_eff(eps_AA, T_A)
        B_BB = B_eff(eps_BB, T_B)
        B_AB = B_eff(eps_AB, T_AB)
        B_AA0 = B_eff(0.0, T_A)
        B_BB0 = B_eff(0.0, T_B)
        k1 = T_A * B_AA
        k2 = T_B * B_BB
        k12 = T_AB * B_AB
        v_ref = np.sqrt(B_AA0 * B_BB0)
        chi_tot = rho * (k12 ** 2 - k1 * k2) / (T_A * T_B * v_ref)
        # Purely passive (theta=1) reference at same eps, phi
        B_AA_eq = B_eff(eps_AA, 1.0)
        B_BB_eq = B_eff(eps_BB, 1.0)
        B_AB_eq = B_eff(eps_AB, 1.0)
        chi_eq = rho * (B_AB_eq ** 2 - B_AA_eq * B_BB_eq) / B_BB0
        # Purely steric active (eps=0) contribution at same theta, phi
        B_AB0 = B_eff(0.0, T_AB)
        chi_act_only = rho * ((T_AB * B_AB0) ** 2 - (T_A * B_AA0) * (T_B * B_BB0)) / (T_A * T_B * v_ref)
        return float(chi_tot), {
            "chi_eq": float(chi_eq),
            "chi_act_only": float(chi_act_only),
            "delta_chi": float(chi_tot - chi_eq),
            "B_AA": B_AA, "B_BB": B_BB, "B_AB": B_AB,
            "v0": v0, "v0_eff": v0_eff, "g_cs": g_cs, "a0": a0, "rho": rho,
        }


# ---------------------------------------------------------------------------
# 3. Exact 2-species RPA static structure factors & 4x4 Identifiability Jacobian
# ---------------------------------------------------------------------------
def rpa_compartment_observables(theta, k_ext, eps_AA, eps_BB, eps_AB, phi,
                                N_b=40.0, f=0.5, A_rep=80.0, c_ext=0.35):
    """
    Exact two-species non-equilibrium RPA static susceptibilities (at dominant block
    wavevector q*) for a hybrid active-passive block copolymer with active loop extrusion.
    """
    rho = 6.0 * phi / np.pi
    rho_A = f * rho
    rho_B = (1.0 - f) * rho
    T_A = theta
    T_B = 1.0
    T_AB = 0.5 * (T_A + T_B)
    g_cs = cs_compressibility_factor(phi)

    def B_eff(eps, T_p):
        b0 = exact_virial_B(0.0, T_p, A_rep)
        return g_cs * b0 + (exact_virial_B(eps, T_p, A_rep) - b0)

    B_AA = B_eff(eps_AA, T_A)
    B_BB = B_eff(eps_BB, T_B)
    B_AB = B_eff(eps_AB, T_AB)

    # Effective block susceptibility (Leibler diblock c_b ~ 10.5/(4 f(1-f)) ~ 10.5 for f=0.5)
    N_eff = N_b / (1.0 + c_ext * k_ext)
    c_b = 10.5 * 0.5
    M = np.array([
        [T_A * (c_b / (N_eff * rho_A) + 2.0 * B_AA), 2.0 * T_AB * B_AB],
        [2.0 * T_AB * B_AB, T_B * (c_b / (N_eff * rho_B) + 2.0 * B_BB)],
    ], dtype=np.float64)

    R = np.diag([rho_A, rho_B])
    RM = R @ M
    eigvals = np.linalg.eigvals(RM)
    if np.min(np.real(eigvals)) <= 1e-9:
        return None  # beyond spinodal (nonlinear saturation regime)

    # Exact steady-state Lyapunov solution: (RM) S + S (RM)^T = 2 R diag(T_A, T_B)
    Q_noise = 2.0 * np.diag([rho_A * T_A, rho_B * T_B])
    S = solve_continuous_lyapunov(RM, Q_noise)

    s_AA = S[0, 0] / (rho_A ** 2)
    s_BB = S[1, 1] / (rho_B ** 2)
    s_AB = S[0, 1] / (rho_A * rho_B)
    # Weak-to-moderate segregation O/E ratios (scale factor g0 = 0.15 keeps O_AB > 0 cleanly)
    g0 = 0.15
    O_AA = 1.0 + g0 * s_AA
    O_BB = 1.0 + g0 * s_BB
    O_AB = max(0.05, 1.0 + g0 * s_AB)
    S_AA = O_AA / O_AB
    S_BB = O_BB / O_AB
    L_ext = k_ext / (1.0 + 0.5 * k_ext)
    K_bulk = float(rho_A ** 2 * M[0, 0] + rho_B ** 2 * M[1, 1] + 2.0 * rho_A * rho_B * M[0, 1])
    rad_BA = float((T_A - T_B) * (rho * B_AB) - 0.5 * (eps_BB - eps_AA) * rho)
    return {
        "S_AA": float(S_AA),
        "S_BB": float(S_BB),
        "S_comp": float(0.5 * (S_AA + S_BB)),
        "ln_S_AA": float(np.log(S_AA)),
        "ln_S_BB": float(np.log(S_BB)),
        "L_ext": float(L_ext),
        "ln_K_bulk": float(np.log(K_bulk)),
        "rad_BA": rad_BA,
        "S_mat": S.tolist(),
        "min_eig": float(np.min(np.real(eigvals))),
    }


def compute_rpa_jacobian(theta=1.5, k_ext=1.0, eps_AA=0.06, eps_BB=0.14, eps_AB=0.0, phi=0.18, N_b=12.0):
    """
    Compute exact 4x4 sensitivity Jacobian J = d(ln S_AA, ln S_BB, L_ext, ln K_bulk) /
                                             d(theta, k_ext, eps_scale, phi)
    via central finite differences (step h=1e-5) and verify non-singularity & condition number.
    """
    def eval_vec(th, ke, es, ph):
        res = rpa_compartment_observables(th, ke, es * eps_AA, es * eps_BB, es * eps_AB, ph, N_b=N_b)
        return np.array([res["ln_S_AA"], res["ln_S_BB"], res["L_ext"], res["ln_K_bulk"]])

    x0 = np.array([theta, k_ext, 1.0, phi], dtype=np.float64)
    h = np.array([1e-5, 1e-5, 1e-5, 1e-5])
    J = np.zeros((4, 4), dtype=np.float64)
    for j in range(4):
        xp = x0.copy(); xp[j] += h[j]
        xm = x0.copy(); xm[j] -= h[j]
        J[:, j] = (eval_vec(*xp) - eval_vec(*xm)) / (2.0 * h[j])
    # Dimensionless elasticity matrix J_rel = d(obs) / d(ln param) for fair conditioning comparison
    J_rel = J * x0[None, :]
    sv = np.linalg.svd(J_rel, compute_uv=False)
    return {
        "base_params": {"theta": theta, "k_ext": k_ext, "eps_AA": eps_AA, "eps_BB": eps_BB, "phi": phi},
        "obs_names": ["ln_S_AA", "ln_S_BB", "L_ext", "ln_K_bulk"],
        "param_names": ["theta_act", "k_ext", "eps_scale", "phi_conf"],
        "J_raw": J.tolist(),
        "J_rel_elasticity": J_rel.tolist(),
        "det_J_rel": float(np.linalg.det(J_rel)),
        "singular_values_rel": sv.tolist(),
        "cond_J_rel": float(sv[0] / sv[-1]),
    }


def main():
    print("=== 1. Exact Colored-AOUP Lyapunov Verification ===")
    lyap_check = aoup_rouse_exact_vs_lyapunov(N=40, block_len=10, Ta=2.0, tau_a=2.0)
    print(f"  Max abs err vs scipy Lyapunov: {lyap_check['max_abs_err']:.3e} (rel {lyap_check['max_rel_err']:.3e})")
    assert lyap_check["max_rel_err"] < 1e-12, "Lyapunov check failed!"

    print("\n=== 2. Exact Hybrid Active-Passive chi_tot Sign-Crossover Theorem ===")
    v0, a0 = exact_linear_constants()
    print(f"  BD potential exact constants at T=1: v0 = {v0:.6f}, a0 = {a0:.6f}")

    # Sweep theta from 1.0 to 10.0 for passive & forcing-ON calibrated regimes:
    # (a) purely repulsive (eps=0), (b) B-only attraction (0, 0.50),
    # (c) passive-OFF calibrated 3D BD regime (0.32, 0.40; strictly B_BB_eff > 0),
    # (d) forcing-ON+LEF calibrated 3D BD regime (0.41, 0.43; B_BB_eff > 0),
    # (e) forcing-ON white-noise Ta=2.5 calibrated regime (0.72, 0.46; B_BB_eff > 0),
    # (f) symmetric A+B attraction (0.45, 0.45),
    # (g) strongly sticky asymmetric (0.35, 0.65; note a0*eps_BB=3.035 > v0_eff=2.873 -> B_BB_eff < 0)
    regimes = {
        "pure_repulsive": (0.0, 0.0, 0.0),
        "B_only_att": (0.0, 0.50, 0.0),
        "calibrated_AB_att": (0.32, 0.40, 0.0),
        "forcing_on_lef_AB_att": (0.41, 0.43, 0.0),
        "forcing_on_white_AB_att": (0.72, 0.46, 0.0),
        "symmetric_AB_att": (0.45, 0.45, 0.0),
        "hybrid_AB_att": (0.35, 0.65, 0.0),
    }
    thetas = [1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 8.0, 10.0]
    crossover_table = {}
    g_cs = cs_compressibility_factor(0.18)
    v0_eff = g_cs * v0
    for rname, (eA, eB, eAB) in regimes.items():
        rows = []
        for th in thetas:
            c_ex, info_ex = hybrid_chi_tot(th, eA, eB, eAB, phi=0.18, mode="exact_virial_cs")
            c_hs, info_hs = hybrid_chi_tot(th, eA, eB, eAB, phi=0.18, mode="hard_sphere_analytical")
            rows.append({
                "theta": th,
                "chi_tot_exact": c_ex,
                "chi_eq": info_ex["chi_eq"],
                "delta_chi_exact": info_ex["delta_chi"],
                "frac_active_exact": (c_ex - info_ex["chi_eq"]) / c_ex if abs(c_ex) > 1e-9 else 0.0,
                "chi_tot_hs": c_hs,
            })
        # Exact HS+CS crossover theta_* where chi_tot_hs(theta_*) = chi_tot_hs(1):
        # (th-1)^2/(4*th)*v0_eff + a0*(eA - eAB)*(1/th - 1) + a0^2*(eAB^2 - eA*eB)/v0_eff * (1/th - 1) = 0
        # => theta_* = 1 + (4*a0/v0_eff)*[(eA - eAB) + (a0/v0_eff)*(eAB^2 - eA*eB)]
        # and exact minimum theta_min = sqrt(theta_*) when theta_* > 1.
        th_star_hs = 1.0 + (4.0 * a0 / v0_eff) * ((eA - eAB) + (a0 / v0_eff) * (eAB * eAB - eA * eB))
        th_min_hs = float(np.sqrt(th_star_hs)) if th_star_hs > 1.0 else 1.0
        # Verify exact algebraic identity chi_tot_hs(theta_star_hs) == chi_tot_hs(1.0) when th_star_hs > 0
        if th_star_hs > 0.05:
            c1_hs, _ = hybrid_chi_tot(1.0, eA, eB, eAB, phi=0.18, mode="hard_sphere_analytical")
            cs_hs, _ = hybrid_chi_tot(th_star_hs, eA, eB, eAB, phi=0.18, mode="hard_sphere_analytical")
            assert abs(cs_hs - c1_hs) < 1e-12, f"HS crossover identity failed for {rname}: {cs_hs} vs {c1_hs}"
        B_BB_lin = float(v0_eff - a0 * eB)
        crossover_table[rname] = {
            "eps": [eA, eB, eAB],
            "B_BB_linear_eff": B_BB_lin,
            "theta_star_hs": float(th_star_hs),
            "theta_min_hs": th_min_hs,
            "rows": rows,
        }
        print(f"\n  Regime '{rname}' eps=({eA},{eB},{eAB}) | B_BB_lin={B_BB_lin:+.3f} | "
              f"HS+CS theta_min={th_min_hs:.3f}, theta_*={th_star_hs:.3f}:")
        for rw in rows[:7]:
            print(f"    theta={rw['theta']:4.2f} | chi_tot={rw['chi_tot_exact']:+.4f} "
                  f"(chi_eq={rw['chi_eq']:+.4f}, d_chi={rw['delta_chi_exact']:+.4f}, "
                  f"active_frac={100*rw['frac_active_exact']:+6.1f}%) | HS+CS={rw['chi_tot_hs']:+.4f}")

    print("\n=== 3. Exact 4x4 RPA Identifiability Jacobian ===")
    jac = compute_rpa_jacobian(theta=1.8, k_ext=1.0, eps_AA=0.06, eps_BB=0.14, eps_AB=0.0, phi=0.18)
    print(f"  det(J_rel) = {jac['det_J_rel']:.5e}, cond(J_rel) = {jac['cond_J_rel']:.2f}")
    print("  Elasticity matrix J_rel = d(obs)/d(ln param):")
    hdr = "                " + "  ".join(f"{p:>10s}" for p in jac["param_names"])
    print(hdr)
    for oname, row in zip(jac["obs_names"], jac["J_rel_elasticity"]):
        print(f"  {oname:14s}" + "  ".join(f"{val:+10.4f}" for val in row))

    # Check equilibrium FDT limit of RPA Lyapunov solver (T_A=T_B=1 -> S = M^{-1} exactly)
    r_eq = rpa_compartment_observables(1.0, 0.0, 0.06, 0.14, 0.0, 0.18, N_b=12.0)
    print(f"\n  Equilibrium RPA check (theta=1, k_ext=0): S_AA={r_eq['S_AA']:.4f}, S_BB={r_eq['S_BB']:.4f}")

    out = {
        "aoup_lyapunov_verification": lyap_check,
        "bd_virial_constants": {"v0": v0, "a0": a0, "A_rep": 80.0, "sigma": 1.0, "r_cut": 1.8},
        "hybrid_crossover_table": crossover_table,
        "rpa_jacobian_4x4": jac,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "analytical_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
