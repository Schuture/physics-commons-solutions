#!/usr/bin/env python3
"""
Exact Symbolic Verification (SymPy) of the Four Analytical Theorems for PC-004597:
  Theorem 1: Exact pairwise symmetry, inviscid conservation & nonlocal Kazantsev
             differential limit of nonhelical MHD EDQNM (gamma_E^inf = (1/2) tau int q^2 E_q dq,
             and exact flux-conservative sub-shell M2 operator).
  Theorem 2: Exact spectral flux-difference identity across [K1, K2] & Beresnyak
             equipartition-front migration scaling (k_* ~ t^{-3/2} for k^{-5/3}, t^{-2} for k^{-3/2}).
  Theorem 3: Exact low-Pm (Re >> Rm >> 1) three-range saturated spectrum:
             Alfvenised k^{-3/2} (k < k_eta^IK ~ Rm^{2/3}), Alfven-swept resistive k^{-8/3}
             (k_eta^IK < k < k_A^res ~ Rm^1), and Golitsyn-Moffatt k^{-11/3} (k_A^res < k < k_nu)
             with exact C_GM = 1/3 (symmetric EDQNM) vs C_GM = 2/3 (species-split / exact MHD).
  Theorem 4: Exact Schekochihin+04 Gaussian random solenoidal baseline ratios
             (k_{BxJ} : k_par : k_{B.J} = sqrt(2) : 1 : 1) and straight folded-sheet exact test.
"""
import json
import os
import sympy as sp

SUB_DIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(SUB_DIR, exist_ok=True)


def verify_all_theorems():
    out = {}

    # ---------------- THEOREM 1: Pairwise Symmetry & Exact Kazantsev Limit ----------------
    k, p, q, mu, tau = sp.symbols("k p q mu tau", positive=True)
    x = (p**2 + q**2 - k**2) / (2 * p * q)
    y = (k**2 + q**2 - p**2) / (2 * k * q)
    z = (k**2 + p**2 - q**2) / (2 * k * p)

    # Law of Sines symmetric geometric factor G_sym = (1-y^2)/p^2 = (1-x^2)/k^2
    G_p = sp.simplify((1 - y**2) / p**2)
    G_k = sp.simplify((1 - x**2) / k**2)
    G_q = sp.simplify((1 - z**2) / q**2)
    diff_G_pk = sp.simplify(G_p - G_k)
    diff_G_pq = sp.simplify(G_p - G_q)

    # Verify exact pairwise (k <-> p) antisymmetry of all 4 EDQNM transfer channels
    Ek, Ep, Eq, Mk, Mp, Mq = sp.symbols("Ek Ep Eq Mk Mp Mq", real=True)
    b_kpq = (p / k) * (x * y + z**3)
    c_kpq = (p * z / k) * (1 - y**2)
    h_kpq = 1 - y**2

    T_VV = (k / (p * q)) * b_kpq * (k**2 * Ep * Eq - p**2 * Eq * Ek)
    T_M2 = (k / (p * q)) * h_kpq * (k**2 * Mp * Eq - p**2 * Eq * Mk)
    T_V_MM = (k**3 / (p * q)) * c_kpq * Mp * Mq
    T_M_MM = -(k**3 / (p * q)) * c_kpq * Mq * Mk
    T_M1_VM = (k**5 / (p**3 * q)) * c_kpq * Ep * Mq
    T_V_VM = -(k * p / q) * c_kpq * Ek * Mq

    swap = {k: p, p: k, Ek: Ep, Ep: Ek, Mk: Mp, Mp: Mk}
    cons_VV = sp.simplify(T_VV + T_VV.subs(swap, simultaneous=True))
    cons_M2 = sp.simplify(T_M2 + T_M2.subs(swap, simultaneous=True))
    cons_PairA = sp.simplify(T_V_MM + T_M_MM.subs(swap, simultaneous=True))
    cons_PairB = sp.simplify(T_M1_VM + T_V_VM.subs(swap, simultaneous=True))

    # Exact nonlocal Kazantsev differential operator (q -> 0)
    M = sp.Function("M")
    p_of_mu = sp.sqrt(k**2 + q**2 - 2 * k * q * mu)
    int_M2_arg = (k * q / p_of_mu) * (k / (p_of_mu * q)) * (1 - mu**2) * (k**2 * M(p_of_mu) - p_of_mu**2 * M(k))
    op_M2 = sp.simplify(sp.integrate(sp.series(int_M2_arg, q, 0, 3).removeO(), (mu, -1, 1)))

    # Flux-conservative identity for T^M_(2)_VM: (2/15) q^2 d/dk[ k^4 d/dk(M/k^2) ]
    op_M2_flux = sp.simplify(sp.Rational(2, 15) * q**2 * sp.diff(k**4 * sp.diff(M(k) / k**2, k), k))
    diff_M2_flux = sp.simplify(op_M2 - op_M2_flux)

    qp_of_mu = sp.sqrt(k**2 + p**2 - 2 * k * p * mu)
    y_ex = (k**2 + qp_of_mu**2 - p**2) / (2 * k * qp_of_mu)
    z_ex = (k**2 + p**2 - qp_of_mu**2) / (2 * k * p)
    int_M1_arg = (k * p / qp_of_mu) * (k**5 / (p**3 * qp_of_mu)) * (p * z_ex / k) * (1 - y_ex**2) * M(qp_of_mu)
    op_M1 = sp.simplify(sp.integrate(sp.series(int_M1_arg, p, 0, 3).removeO(), (mu, -1, 1))).subs(p, q)

    op_kaz_tot = sp.simplify(op_M1 + op_M2)
    op_kaz_expected = sp.Rational(2, 15) * q**2 * (k**2 * sp.diff(M(k), k, 2) - 2 * k * sp.diff(M(k), k) + 6 * M(k))
    diff_kaz = sp.simplify(op_kaz_tot - op_kaz_expected)
    # Growth rate on M(k) = k^(3/2)
    gamma_coeff = sp.simplify(op_kaz_tot.subs(M(k), k**sp.Rational(3, 2)).doit() / (q**2 * k**sp.Rational(3, 2)))

    out["theorem1_edqnm_kazantsev"] = {
        "G_sym_pk_diff": str(diff_G_pk),
        "G_sym_pq_diff": str(diff_G_pq),
        "cons_VV": str(cons_VV),
        "cons_M2": str(cons_M2),
        "cons_PairA_MM": str(cons_PairA),
        "cons_PairB_VM": str(cons_PairB),
        "M2_flux_form_diff": str(diff_M2_flux),
        "kazantsev_op_diff": str(diff_kaz),
        "kazantsev_k32_gamma_coeff_exact": str(gamma_coeff),
    }

    # ---------------- THEOREM 2: Beresnyak Equipartition-Front Migration ----------------
    t, eps, Ck = sp.symbols("t eps Ck", positive=True)
    # For E(k) = Ck * eps^(2/3) * k^(-5/3), E_M(t) = int_{k_*}^\infty E(k) dk = (3/2) Ck eps^(2/3) k_*^(-2/3)
    # Equating E_M(t) = zeta * eps * t -> k_*(t) ~ t^(-3/2)
    ks_sym = sp.Symbol("k_star", positive=True)
    EM_kol = sp.integrate(Ck * eps**sp.Rational(2, 3) * k**(-sp.Rational(5, 3)), (k, ks_sym, sp.oo))
    ks_kol_sol = sp.solve(sp.Eq(EM_kol, sp.Symbol("zeta", positive=True) * eps * t), ks_sym)[0]
    alpha_kol = sp.simplify(-t * sp.diff(sp.log(ks_kol_sol), t))
    # For IK spectrum E(k) ~ k^(-3/2), E_M ~ k_*^(-1/2) -> k_* ~ t^(-2)
    EM_ik = sp.integrate(Ck * k**(-sp.Rational(3, 2)), (k, ks_sym, sp.oo))
    ks_ik_sol = sp.solve(sp.Eq(EM_ik, sp.Symbol("zeta", positive=True) * eps * t), ks_sym)[0]
    alpha_ik = sp.simplify(-t * sp.diff(sp.log(ks_ik_sol), t))

    out["theorem2_beresnyak_migration"] = {
        "EM_kol_integral": str(EM_kol),
        "alpha_keq_kolmogorov_k53": str(alpha_kol),
        "alpha_keq_IK_k32": str(alpha_ik),
    }

    # ---------------- THEOREM 3: Exact Low-Pm Three-Range Saturated Spectrum & C_GM ----------------
    # Evaluate exact nonlocal angular integral of T^M_(1)_VM for q << k ~ p (large-scale M_q, small-scale E_p):
    #   I_GM(k, q) = int_{|k-q|}^{k+q} dp * theta_{k,p,q} * (k^5 / (p^3 q)) * c_{kpq} * E_p * M_q
    # Let p = k - q*mu + O(q^2), dp = q dmu (as q->0), c_{kpq} = (p*z/k)*(1-y^2) -> (1)*(1-mu^2),
    # so int_{-1}^{1} (1 - mu^2) dmu = 4/3!
    ang_int = sp.integrate(1 - mu**2, (mu, -1, 1))  # exact 4/3
    eta, nu, EM_ls, vA, Ek_sym = sp.symbols("eta nu E_M v_A E_k", positive=True)
    # 1. Pure Golitsyn-Moffatt limit (k >> v_A / eta, nu << eta):
    #    Symmetric EDQNM: mu_k = mu_p = (nu + eta)*k^2 -> theta_{k,k,0} = 1 / (2*(nu+eta)*k^2) -> 1/(2*eta*k^2)
    #    Species-split:   mu_M[k] = eta*k^2, mu_V[p] = nu*k^2 -> theta_{k,k,0} = 1 / ((eta+nu)*k^2) -> 1/(eta*k^2)
    #    Balance: 2*eta*k^2 * M_k = ang_int * theta * k^2 * E_k * E_M
    th_sym = sp.limit(1 / (2 * (nu + eta) * k**2), nu, 0)
    th_split = sp.limit(1 / ((nu + eta) * k**2), nu, 0)
    M_gm_sym = sp.simplify(ang_int * th_sym * k**2 * Ek_sym * EM_ls / (2 * eta * k**2))
    M_gm_split = sp.simplify(ang_int * th_split * k**2 * Ek_sym * EM_ls / (2 * eta * k**2))
    C_GM_sym = sp.simplify(M_gm_sym / (EM_ls * Ek_sym / (eta**2 * k**2)))
    C_GM_split = sp.simplify(M_gm_split / (EM_ls * Ek_sym / (eta**2 * k**2)))

    # 2. Exact linearized MHD induction check:
    #    -eta * k^2 * b_k = i (k . B_0) u_k -> <|b_k|^2> = ((k.B_0)^2 / (eta^2 k^4)) <|u_k|^2>
    #    Isotropic average of cos^2(theta) for incompressible u_k perp k:
    #    Notice (k.B_0)^2 averaged isotropically over direction of B_0 is (1/3) k^2 B_0^2 = (2/3) k^2 E_M!
    #    Since M_k / E_k = <|b_k|^2> / <|u_k|^2> = ((2/3) k^2 E_M) / (eta^2 k^4) = (2/3) E_M / (eta^2 k^2)!
    cos2_avg = sp.integrate(sp.Rational(1, 2) * mu**2, (mu, -1, 1))  # 1/3
    C_GM_exact_MHD = 2 * cos2_avg  # since B_0^2 = 2 E_M

    # 3. Intermediate Alfven-swept resistive range (k_eta^IK << k << k_A^res = v_A / (sqrt(3)*eta)):
    #    mu_k = mu_p = v_A * k / sqrt(3) -> theta_{k,k,0} = sqrt(3) / (2 * v_A * k), E_M = v_A^2 / 2
    th_alfv = sp.sqrt(3) / (2 * vA * k)
    M_mid_alfv = sp.simplify(ang_int * th_alfv * k**2 * Ek_sym * (vA**2 / 2) / (2 * eta * k**2))
    # For E_k ~ k^(-5/3), M_mid_alfv ~ k^(-8/3)!
    slope_mid_k53 = sp.simplify(k * sp.diff(sp.log(M_mid_alfv.subs(Ek_sym, k**(-sp.Rational(5, 3)))), k))
    slope_gm_k53 = sp.simplify(k * sp.diff(sp.log(M_gm_split.subs(Ek_sym, k**(-sp.Rational(5, 3)))), k))

    out["theorem3_low_pm_saturation"] = {
        "angular_integral": str(ang_int),
        "C_GM_symmetric_EDQNM": str(C_GM_sym),
        "C_GM_species_split_EDQNM": str(C_GM_split),
        "C_GM_exact_linearized_MHD": str(C_GM_exact_MHD),
        "split_equals_exact_MHD": bool(sp.simplify(C_GM_split - C_GM_exact_MHD) == 0),
        "M_alfven_swept_resistive": str(M_mid_alfv),
        "slope_alfven_swept_on_k53": str(slope_mid_k53),
        "slope_GM_on_k53": str(slope_gm_k53),
    }

    # ---------------- THEOREM 4: Exact Gaussian Solenoidal Folded-Field Null Baseline ----------------
    # For an isotropic Gaussian solenoidal field B(x) with variance sigma^2 per component and gradient
    # tensor G_{ij} = d_i B_j (statistically independent of B at the same point x!):
    # In isotropic incompressible 3D turbulence, <G_{ij} G_{kl}> = A * (4*d_ik d_jl - d_ij d_kl - d_il d_jk)
    # (exact solenoidal isotropic 4th-rank tensor with G_{ii} = 0!).
    # Compute exact ratios of:
    #   <|(B.grad)B|^2> = <B_i B_k> <G_{ij} G_{kj}> = sigma^2 * <G_{ij} G_{ij}> / 3 ... wait: sum_i G_{ij} G_{ij}
    #   <|B x J|^2> = <|B|^2 |J|^2 - (B.J)^2>
    #   <|B . J|^2> = <B_i B_k> <J_i J_k>
    A = sp.Symbol("A", positive=True)
    sig2 = sp.Symbol("sig2", positive=True)
    d = sp.eye(3)
    # Exact isotropic solenoidal gradient correlation T(i,j,k,l) = <d_i B_j d_k B_l> = A*(4*d_ik*d_jl - d_ij*d_kl - d_il*d_jk)
    # Check trace d_i B_i = 0: sum_i T(i,i,k,l) = A*(4*d_kl - 3*d_kl - d_kl) = 0! EXACT!
    def T(i, j, k_, l_):
        return A * (4 * d[i, k_] * d[j, l_] - d[i, j] * d[k_, l_] - d[i, l_] * d[j, k_])

    # Verify solenoidal trace = 0
    sol_chk = sp.simplify(sum(T(i, i, 0, 0) for i in range(3)))
    # Verify <B_a B_b> = sig2 * d_ab, <|B|^4> = 15 * sig2^2
    # Wait: <|B|^4> = <(B_1^2 + B_2^2 + B_3^2)^2> = 3*<B_1^4> + 6*<B_1^2><B_2^2> = 3*(3*sig2^2) + 6*sig2^2 = 15*sig2^2!
    # Compute <|(B.grad)B|^2> = sum_{i,j,k} <B_i B_k> T(i, j, k, j) = sig2 * sum_{i,j} T(i, j, i, j)
    g2_avg = sp.simplify(sig2 * sum(T(i, j, i, j) for i in range(3) for j in range(3)))
    # J_p = eps_{pqr} d_q B_r -> <J_p J_s> = sum eps_{pqr} eps_{stu} T(q,r,t,u)
    def lc(a, b, c):
        return sp.LeviCivita(a, b, c)
    JJ = [[sp.simplify(sum(lc(p_, q_, r_) * lc(s_, t_, u_) * T(q_, r_, t_, u_)
                           for q_ in range(3) for r_ in range(3) for t_ in range(3) for u_ in range(3)))
           for s_ in range(3)] for p_ in range(3)]
    # <|B.J|^2> = sum_{p,s} <B_p B_s> <J_p J_s> = sig2 * sum_p JJ[p][p]
    BdJ2_avg = sp.simplify(sig2 * sum(JJ[p_][p_] for p_ in range(3)))
    # <|B x J|^2> = <|B|^2><|J|^2> - <|B.J|^2> = (3*sig2)*tr(JJ) - sig2*tr(JJ) = 2*sig2*tr(JJ)!
    BxJ2_avg = sp.simplify(3 * sig2 * sum(JJ[p_][p_] for p_ in range(3)) - BdJ2_avg)

    ratio_BxJ_kpar = sp.simplify(sp.sqrt(BxJ2_avg / g2_avg))
    ratio_BdJ_kpar = sp.simplify(sp.sqrt(BdJ2_avg / g2_avg))
    # Also exact straight sheet b_x = cos(k0*y): k_BxJ / k0 = sqrt(<cos^2 sin^2> / <cos^4>) = 1/sqrt(3)
    th_s = sp.Symbol("th_s", real=True)
    sheet_ratio = sp.simplify(sp.sqrt(
        sp.integrate(sp.cos(th_s)**2 * sp.sin(th_s)**2, (th_s, 0, 2 * sp.pi))
        / sp.integrate(sp.cos(th_s)**4, (th_s, 0, 2 * sp.pi))
    ))

    out["theorem4_folded_geometry_baselines"] = {
        "solenoidal_tensor_trace": str(sol_chk),
        "gaussian_kBxJ_over_kpar_exact": str(ratio_BxJ_kpar),
        "gaussian_kBdJ_over_kpar_exact": str(ratio_BdJ_kpar),
        "straight_sheet_kBxJ_over_k0_exact": str(sheet_ratio),
    }

    with open(os.path.join(SUB_DIR, "analytical_theorems.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    verify_all_theorems()
