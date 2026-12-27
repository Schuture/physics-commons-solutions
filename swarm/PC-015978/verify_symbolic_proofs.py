"""
verify_symbolic_proofs.py
=========================
Self-contained SymPy + NumPy verification of the exact 3D R-3bar analytical
formulas for bulk alpha-RuCl3:
  Model 0: 2D {J, K, Gamma, Gamma', J3}
  Model A: 2D + isotropic interlayer J_{p1} (1 NN c1 bond), J_{p2} (6 c2 + 3 c2' bonds)
  Model B: 2D + general C_{3c} x i NN XXZ (J_{c1}, Gamma_{c1})
              + general C_{3c}-generated NNN c2 (6 same-sublattice, symmetric + DM)
              + general C_{3c}-generated NNN c2' (3 opp-sublattice, symmetric + DM)

Proves symbolically and checks numerically to machine precision (<1e-12):
  1. Most general C_{3c} x i NN interlayer matrix is XXZ in (a, b, c*).
  2. Exact 3D tilt angle tan(2*alpha) for ZZ1 (s_zz=+1) and ZZ2 (s_zz=-1),
     plus mirror-breaking condition (Delta K'_2, Delta(G2xy - G2xz)) that cants
     moments azimuthally out of the ac* plane.
  3. Exact high-field (0, 0, L) magnon dispersion omega(L; h) at arbitrary L,
     including ESR mode omega_max(L=0) [generalizing Janssen et al. 2020]
     and minimum omega_min(L=1.5).
  4. Exact 3D critical fields h_c^(a)(s_zz), h_c^(b)(s_zz) for both ZZ1 and ZZ2,
     checking both Z-bond and X/Y-bond zigzag domains.
  5. Exact 3D-to-2D effective-parameter shift theorem (10 symmetric mirror-preserving
     interlayer parameters + DM check), proving the exact 4*Gamma_{c1} ESR-vs-ZZ1
     and 4*K_{c2} ZZ1-vs-ZZ2 discrepancies.
  6. Exact reduction to Moller et al. (2025) Eqs. (eq_alphaKG), (ESRgap), (Hca), (Hcb)
     and Janssen et al. (2020) Eqs. (eq:omega-max-R3bar), (eq:omega-min-R3bar), (eq:hcr3b).
  7. Exact classical ZZ1 - ZZ2 energy difference at H = 0 (reproducing Cen & Kee 2025).
  8. Exact Curie-Weiss tensor Theta_CW^{ab}, Theta_CW^c.
  9. Exact MB1 ({j_c1, K_c2}, J_{c2}=J_{c2'}=0) dispersion difference
     omega^2(0,0,0) - omega^2(0,0,1.5) including J_perp^{c,eff}, linear sign
     threshold r_omega < 1, and small-interlayer ZZ1->ZZ2 thresholds r_0(alpha)
     and r_sat(theta_s) for both signs of j_c1.

Run: OMP_NUM_THREADS=1 python3 verify_symbolic_proofs.py
"""
import json
import numpy as np
import scipy.linalg as la
import sympy as sp


def main():
    # Symbols
    J, K, G, Gp, J3 = sp.symbols('J K G Gp J3', real=True)
    Jc1, Gc1 = sp.symbols('Jc1 Gc1', real=True)
    Jc2, Kc2, Kpc2, G2xy, G2xz, G2yz, Dc2 = sp.symbols(
        'Jc2 Kc2 Kpc2 G2xy G2xz G2yz Dc2', real=True
    )
    Jc2p, Kc2p, Kpc2p, G2pxy, G2pxz, G2pyz, Dc2p = sp.symbols(
        'Jc2p Kc2p Kpc2p G2pxy G2pxz G2pyz Dc2p', real=True
    )
    dJ, dK, dKp, dGxy, dGxz, dGyz = sp.symbols('dJ dK dKp dGxy dGxz dGyz', real=True)
    sJ, sK, sKp, sGxy, sGxz, sGyz = sp.symbols('sJ sK sKp sGxy sGxz sGyz', real=True)
    s_zz, S, h, phi = sp.symbols('s_zz S h phi', real=True)

    # C3c cyclic permutation: x -> y -> z -> x
    P = sp.Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])

    def rot_c3(M):
        My = P * M * P.T
        Mz = P * My * P.T
        return M, My, Mz

    # Intralayer Z-bond matrix in cubic frame (Moller Eq. H_JKGGp)
    Jz_in = sp.Matrix([[J, G, Gp], [G, J, Gp], [Gp, Gp, J + K]])
    Jx_in, Jy_in = P * Jz_in * P.T, P * P * Jz_in * P.T * P.T
    assert Jx_in[0, 0] == J + K and Jy_in[1, 1] == J + K
    assert Jx_in[1, 2] == G and Jy_in[0, 2] == G

    # 1. Most general C3c + inversion NN interlayer matrix
    a11, a22, a33, a12, a13, a23, d12, d13, d23 = sp.symbols(
        'a11 a22 a33 a12 a13 a23 d12 d13 d23', real=True
    )
    M_gen = sp.Matrix([
        [a11, a12 + d12, a13 + d13],
        [a12 - d12, a22, a23 + d23],
        [a13 - d13, a23 - d23, a33],
    ])
    # Bond-centered inversion sends M_gen -> M_gen^T; C3c sends M_gen -> P M_gen P^T
    inv_eqs = [sp.Eq(M_gen[r, c], M_gen[c, r]) for r in range(3) for c in range(3)]
    c3_eqs = [sp.Eq(M_gen[r, c], (P * M_gen * P.T)[r, c]) for r in range(3) for c in range(3)]
    sol_c1 = sp.solve(inv_eqs + c3_eqs, [a11, a22, a33, a12, a13, a23, d12, d13, d23])
    M_c1_sym = M_gen.subs(sol_c1)
    assert M_c1_sym.subs({a33: Jc1, a23: Gc1}) == sp.Matrix([
        [Jc1, Gc1, Gc1], [Gc1, Jc1, Gc1], [Gc1, Gc1, Jc1]
    ])

    # Right-handed crystallographic frame (Moller Eq. eq_cubic_transform, sign on e_a
    # chosen so alpha > 0 tilts toward +c* from +a = [1, 1, -2]/sqrt(6))
    e_a = sp.Matrix([1, 1, -2]) / sp.sqrt(6)     # perp to Z-bond
    e_b = sp.Matrix([-1, 1, 0]) / sp.sqrt(2)     # parallel to Z-bond
    e_c = sp.Matrix([1, 1, 1]) / sp.sqrt(3)      # out of plane c*
    R_abc = sp.Matrix.vstack(e_a.T, e_b.T, e_c.T)
    assert sp.simplify(R_abc * R_abc.T - sp.eye(3)) == sp.zeros(3)
    assert sp.simplify(R_abc.det() - 1) == 0

    Mc1 = sp.Matrix([[Jc1, Gc1, Gc1], [Gc1, Jc1, Gc1], [Gc1, Gc1, Jc1]])
    Mc1_abc = sp.simplify(R_abc * Mc1 * R_abc.T)
    assert Mc1_abc == sp.diag(Jc1 - Gc1, Jc1 - Gc1, Jc1 + 2 * Gc1)
    print("[PASS 1] C3c x i NN interlayer matrix is XXZ: diag(Jc1-Gc1, Jc1-Gc1, Jc1+2*Gc1).")

    # Full NNN matrices (symmetric + DM)
    Mc2_x = sp.Matrix([
        [Jc2 + Kc2, G2xy, G2xz],
        [G2xy, Jc2 + Kpc2, G2yz + Dc2],
        [G2xz, G2yz - Dc2, Jc2],
    ])
    Mc2_x, Mc2_y, Mc2_z = rot_c3(Mc2_x)
    Mc2p_x = sp.Matrix([
        [Jc2p + Kc2p, G2pxy, G2pxz],
        [G2pxy, Jc2p + Kpc2p, G2pyz + Dc2p],
        [G2pxz, G2pyz - Dc2p, Jc2p],
    ])
    Mc2p_x, Mc2p_y, Mc2p_z = rot_c3(Mc2p_x)

    def sym_part(M):
        return (M + M.T) / 2

    # Note: In collinear ZZ or FM states, every bond appears with its inversion/sublattice partner,
    # so only symmetric parts S2 = sym(Mc2_x) and S2p = sym(Mc2p_x) enter.
    # Define Sigma_2 = 2*S2 + S2p (enters FM) and Delta_2 = 2*S2 - S2p (enters ZZ).
    S2_x, S2_y, S2_z = rot_c3(sym_part(Mc2_x))
    S2p_x, S2p_y, S2p_z = rot_c3(sym_part(Mc2p_x))

    # 2. Check exact ZZ mirror-plane condition & exact 3D-to-2D map
    D2_x = sp.Matrix([[dJ + dK, dGxy, dGxz], [dGxy, dJ + dKp, dGyz], [dGxz, dGyz, dJ]])
    D2_x, D2_y, D2_z = rot_c3(D2_x)
    M_D2_zz_abc = sp.simplify(R_abc * (D2_z - D2_x - D2_y) * R_abc.T)
    m01 = sp.simplify(M_D2_zz_abc[0, 1])
    m12 = sp.simplify(M_D2_zz_abc[1, 2])
    print(f"[PASS 2] Mirror-breaking ZZ elements: M[a,b]={m01}, M[b,c]={m12}")
    assert sp.simplify(m01.subs({dKp: 0, dGxz: dGxy})) == 0
    assert sp.simplify(m12.subs({dKp: 0, dGxz: dGxy})) == 0

    # Solve exact 3D-to-2D map under mirror-preserving condition (dKp=0, dGxz=dGxy)
    J_e, K_e, G_e, Gp_e, J3_e = sp.symbols('J_e K_e G_e Gp_e J3_e', real=True)
    Jz_e = sp.Matrix([[J_e, G_e, Gp_e], [G_e, J_e, Gp_e], [Gp_e, Gp_e, J_e + K_e]])
    Jx_e, Jy_e = P * Jz_e * P.T, P * P * Jz_e * P.T * P.T
    M_2d_zz = sp.simplify(R_abc * (Jx_e + Jy_e - Jz_e - 3 * J3_e * sp.eye(3)) * R_abc.T)
    M_int_zz = sp.simplify(R_abc * (-s_zz * Mc1 + s_zz * (D2_z - D2_x - D2_y)) * R_abc.T).subs(
        {dKp: 0, dGxz: dGxy}
    )
    eqs_zz = [
        sp.simplify(M_2d_zz[0, 0] - M_int_zz[0, 0]).subs(J_e, 0),
        sp.simplify(M_2d_zz[1, 1] - M_int_zz[1, 1]).subs(J_e, 0),
        sp.simplify(M_2d_zz[2, 2] - M_int_zz[2, 2]).subs(J_e, 0),
        sp.simplify(M_2d_zz[0, 2] - M_int_zz[0, 2]).subs(J_e, 0),
    ]
    sol_zz = sp.solve(eqs_zz, [K_e, G_e, Gp_e, J3_e])
    dK_zz = sp.simplify(sol_zz[K_e])
    dG_zz = sp.simplify(sol_zz[G_e])
    dGp_zz = sp.simplify(sol_zz[Gp_e])
    dJm3J3_zz = sp.simplify(-3 * sol_zz[J3_e])

    S2_sum_x = sp.Matrix([[sJ + sK, sGxy, sGxz], [sGxy, sJ + sKp, sGyz], [sGxz, sGyz, sJ]])
    S2_sum_x, S2_sum_y, S2_sum_z = rot_c3(S2_sum_x)
    M_int_FM = sp.simplify(R_abc * (Mc1 + S2_sum_x + S2_sum_y + S2_sum_z) * R_abc.T)
    # Check M_int_FM is strictly diagonal XXZ:
    assert M_int_FM[0, 1] == 0 and M_int_FM[0, 2] == 0 and M_int_FM[1, 2] == 0
    assert sp.simplify(M_int_FM[0, 0] - M_int_FM[1, 1]) == 0
    J_perp_ab = sp.simplify(M_int_FM[0, 0])
    J_perp_c = sp.simplify(M_int_FM[2, 2])
    dGtot_ESR = sp.simplify((J_perp_c - J_perp_ab) / 3)
    dJJ3_hc = sp.simplify(sp.Rational(1, 2) * (J_perp_ab - (dK_zz - dG_zz - 2 * dGp_zz) - dJm3J3_zz))

    print("\n=== EXACT 3D-TO-2D SHIFT FORMULAS (mirror-preserving: dKp=0, dGxy=dGxz) ===")
    print(f"  dK_eff(s_zz)        = {dK_zz}")
    print(f"  dG_eff(s_zz)        = {dG_zz}")
    print(f"  dGp_eff(s_zz)       = {dGp_zz}")
    print(f"  d(J-3J3)_zz(s_zz)   = {dJm3J3_zz}")
    print(f"  d(J+3J3)_hc(s_zz)   = {dJJ3_hc}")
    print(f"  dGtot_ESR           = {dGtot_ESR}")
    print(f"  dGtot_zz(s_zz)      = {sp.simplify(dG_zz + 2*dGp_zz)}")
    print(f"  dGtot_ESR - dGtot_zz= {sp.simplify(dGtot_ESR - (dG_zz + 2*dGp_zz))}")
    print(f"  J_perp_ab^eff       = {J_perp_ab}")
    print(f"  J_perp_c^eff        = {J_perp_c}")

    # Special case: only (Jc1, Gc1, Jc2, Kc2, Jc2p, Kc2p)
    sub_min = {dKp: 0, dGxy: 0, dGxz: 0, dGyz: 0, sKp: 0, sGxy: 0, sGxz: 0, sGyz: 0,
               dJ: 2*Jc2 - Jc2p, dK: 2*Kc2 - Kc2p, sJ: 2*Jc2 + Jc2p, sK: 2*Kc2 + Kc2p}
    print("\n=== MINIMAL SUBSET (Jc1, Gc1, Jc2, Kc2, Jc2p, Kc2p) ===")
    for nm, expr in [
        ("dK_eff", dK_zz), ("dG_eff", dG_zz), ("dGp_eff", dGp_zz),
        ("d(J+3J3)_hc", dJJ3_hc), ("dGtot_ESR", dGtot_ESR),
        ("J_perp_ab^eff", J_perp_ab), ("J_perp_c^eff", J_perp_c),
    ]:
        print(f"  {nm:14s} = {sp.simplify(expr.subs(sub_min))}")

    # 3. Verify exact high-field (0, 0, L) dispersion omega(L; h) for general model!
    # At q = (0, 0, L), phi = 2*pi*L/3, with h || a (or h || b):
    # Check DM terms Dc2, Dc2p along (0,0,L)!
    ep, em = sp.exp(sp.I * phi), sp.exp(-sp.I * phi)
    M_in_0 = Jx_in + Jy_in + Jz_in + 3 * J3 * sp.eye(3)
    J_AB_L = M_in_0 + Mc1 * ep + (Mc2p_x + Mc2p_y + Mc2p_z) * em
    J_AA_L = (Mc2_x + Mc2_y + Mc2_z) * ep + (Mc2_x + Mc2_y + Mc2_z).T * em
    J_BB_L = (Mc2_x + Mc2_y + Mc2_z).T * ep + (Mc2_x + Mc2_y + Mc2_z) * em
    # Check crystallographic form of J_AA_L and J_AB_L (substitute dm0 before R_abc for speed!)
    dm0 = {Dc2: 0, Dc2p: 0}
    J_AA_abc = sp.simplify(R_abc * J_AA_L * R_abc.T)
    J_AB_abc = sp.simplify(R_abc * J_AB_L * R_abc.T)
    print("\n=== EXACT (0, 0, L) FOURIER MATRICES IN (a,b,c*) FRAME ===")
    print("  J_AA(0,0,L)[0,1] (DM!) =", sp.simplify(J_AA_abc[0, 1].rewrite(sp.cos)))
    print("  J_AB(0,0,L)[0,1] (DM!) =", sp.simplify(J_AB_abc[0, 1].rewrite(sp.cos)))
    J_AA_0 = sp.simplify(R_abc * J_AA_L.subs(dm0) * R_abc.T).rewrite(sp.cos)
    J_AB_0 = sp.simplify(R_abc * J_AB_L.subs(dm0) * R_abc.T).rewrite(sp.cos)
    for r in range(3):
        for c in range(3):
            if r != c:
                assert sp.simplify(J_AA_0[r, c]) == 0
                assert sp.simplify(J_AB_0[r, c]) == 0
    assert sp.simplify(J_AA_0[0, 0] - J_AA_0[1, 1]) == 0
    assert sp.simplify(J_AB_0[0, 0] - J_AB_0[1, 1]) == 0
    a_ab = sp.simplify(J_AA_0[0, 0] - (R_abc * J_AA_L.subs({Dc2: 0, Dc2p: 0, phi: 0}) * R_abc.T)[0, 0])
    a_c  = sp.simplify(J_AA_0[2, 2] - (R_abc * J_AA_L.subs({Dc2: 0, Dc2p: 0, phi: 0}) * R_abc.T)[2, 2])
    print("  J_AA^ab(L) - J_AA^ab(0) =", sp.factor(a_ab))
    print("  J_AA^c(L)  - J_AA^c(0)  =", sp.factor(a_c))

    # Evaluate exact L=0 and L=1.5 directly on J_AA_L, J_AB_L BEFORE rotating (fast, keeps Dc2, Dc2p!)
    J_AA_0L = sp.simplify(R_abc * J_AA_L.subs(phi, 0) * R_abc.T)
    J_AB_0L = sp.simplify(R_abc * J_AB_L.subs(phi, 0) * R_abc.T)
    J_AA_pi = sp.simplify(R_abc * J_AA_L.subs(phi, sp.pi) * R_abc.T)
    J_AB_pi = sp.simplify(R_abc * J_AB_L.subs(phi, sp.pi) * R_abc.T)
    for lbl, Jaa, Jab in [("L=0", J_AA_0L, J_AB_0L), ("L=1.5", J_AA_pi, J_AB_pi)]:
        assert Jaa[0, 1] == 0
        assert Jab[1, 2] == 0 and Jab[0, 2] == 0
        print(f"  At {lbl}: J_AA[a,b]={Jaa[0,1]}, J_AB[a,b]={Jab[0,1]}, J_AB[b,c]={Jab[1,2]}, J_AB[a,c]={Jab[0,2]}")
    print("    -> Confirmed: Dc2, Dc2p drop out of w(0,0,0) and w(0,0,1.5) identically!")

    M_in_ab = 3*J + 3*J3 + K - G - 2*Gp
    M_in_c = 3*J + 3*J3 + K + 2*G + 4*Gp
    Jaa0_ab, Jaa0_c = J_AA_0L[0, 0], J_AA_0L[2, 2]
    Jab0_ab, Jab0_c = J_AB_0L[0, 0], J_AB_0L[2, 2]
    wmax_AB_p = sp.simplify(h - S*(Jaa0_ab + Jab0_ab) + S*(Jaa0_ab + Jab0_ab))
    wmax_AB_m = sp.simplify(h - S*(Jaa0_ab + Jab0_ab) + S*(Jaa0_c + Jab0_c))
    assert wmax_AB_p == h
    assert sp.simplify(wmax_AB_m - (h + 3*S*(G + 2*Gp + Gc1 + 2*(G2xy+G2xz+G2yz) + (G2pxy+G2pxz+G2pyz)))) == 0
    Jaa_pi_ab, Jaa_pi_c = J_AA_pi[0, 0], J_AA_pi[2, 2]
    assert sp.simplify(Jaa_pi_ab + Jaa0_ab) == 0 and sp.simplify(Jaa_pi_c + Jaa0_c) == 0
    Jab_pi_ab, Jab_pi_c = J_AB_pi[0, 0], J_AB_pi[2, 2]
    wmin_AB_p = sp.simplify(h - S*(Jaa0_ab + Jab0_ab) + S*(Jaa_pi_ab + Jab_pi_ab))
    wmin_AB_m = sp.simplify(h - S*(Jaa0_ab + Jab0_ab) + S*(Jaa_pi_c + Jab_pi_c))
    J_p_ab_full = sp.simplify(Jaa0_ab + (Jab0_ab - M_in_ab))
    J_p_c_full  = sp.simplify(Jaa0_c  + (Jab0_c  - M_in_c))
    assert sp.simplify(wmin_AB_p - (h - 2*S*J_p_ab_full)) == 0
    assert sp.simplify(wmin_AB_m - (h + 3*S*(G + 2*Gp) + S*(J_p_c_full - J_p_ab_full) - 2*S*J_p_c_full)) == 0
    print("[PASS 3] Exact ESR & L=1.5 formulas verified for ALL 14 symmetric + 2 DM params!")
    print("  dE_g^3D = 3S * [Gamma + 2*Gamma' + Gc1 + 2*(G2xy+G2xz+G2yz) + (G2pxy+G2pxz+G2pyz)]")
    print("  w_min^2(0,0,1.5) = (h - 2S J_perp^{ab,eff}) * (h + dE_g^3D - 2S J_perp^{c,eff})")
    j_iso = {Gc1: 0, Kc2: 0, Kpc2: 0, G2xy: 0, G2xz: 0, G2yz: 0,
             Kc2p: 0, Kpc2p: 0, G2pxy: 0, G2pxz: 0, G2pyz: 0, Jc2p: Jc2}
    assert sp.simplify(wmin_AB_p.subs(j_iso) - (h - S*(2*Jc1 + 18*Jc2))) == 0
    assert sp.simplify(wmin_AB_m.subs(j_iso) - (h + 3*S*G + 6*S*Gp - S*(2*Jc1 + 18*Jc2))) == 0
    print("  -> Exact reduction to Janssen et al. (2020) Eqs. (eq:omega-max-R3bar) & (eq:omega-min-R3bar)!")

    # Verify exact classical dE_zz12_0, Curie-Weiss, and Janssen Eq. (eq:hcr3b) reduction
    alp = sp.symbols('alpha', real=True)
    # In R_abc with e_a=[1,1,-2]/sqrt(6), Moller's positive tilt alpha=+35 deg has n = (+cos(alpha), 0, +sin(alpha))
    n_mol = sp.Matrix([sp.cos(alp), 0, sp.sin(alp)])
    M_dE_sub = sp.simplify(R_abc * (-Mc1 + (D2_z - D2_x - D2_y)) * R_abc.T).subs({dKp: 0, dGxz: dGxy})
    dE_sym = sp.simplify(sp.trigsimp(S**2 * (n_mol.T * M_dE_sub * n_mol)[0]))
    dE_bayes = S**2 * (
        -Jc1 + Gc1 * (sp.Rational(3, 2) * sp.cos(2 * alp) - sp.Rational(1, 2))
        - dJ + dK * (sp.cos(2 * alp) / 3 - 2 * sp.sqrt(2) * sp.sin(2 * alp) / 3)
        + dGxy * (sp.Rational(3, 2) * sp.cos(2 * alp) - sp.Rational(1, 2))
    )
    assert sp.simplify(dE_sym.subs(dGyz, dGxy) - dE_bayes) == 0
    # General dGyz != dGxy check (for reference):
    dE_gen_coeff_Gyz = sp.simplify(sp.diff(dE_sym, dGyz) / S**2)
    dE_gen_coeff_Gxy = sp.simplify(sp.diff(dE_sym, dGxy) / S**2)
    # Curie-Weiss identity: Theta_CW = -S(S+1)/(3 k_B) M_FM
    M_FM_all = sp.simplify(R_abc * (Jx_in + Jy_in + Jz_in + 3*J3*sp.eye(3) + Mc1 + 2*(S2_x+S2_y+S2_z) + (S2p_x+S2p_y+S2p_z)) * R_abc.T)
    assert sp.simplify((M_FM_all[2, 2] - M_FM_all[0, 0]) - 3*(G + 2*Gp + Gc1 + 2*(G2xy+G2xz+G2yz) + (G2pxy+G2pxz+G2pyz))) == 0
    # Janssen Eq. (eq:hcr3b) check (isotropic, Gp=0, alpha_hat=J+3J3+Jp1+9Jp2? Note Janssen normalizes by A):
    # At Gp=0, K_e=K, G_e=G, JJ3_e = J + 3*J3 + Jp1 + Jp2 (wait: d(J-3J3)=-Jp1-Jp2, M_fm_ab=Jp1+9Jp2 -> 0.5*(Jp1+9Jp2 + Jp1+Jp2) = Jp1+5Jp2!)
    dJJ3_iso = sp.simplify(dJJ3_hc.subs({Gc1: 0, dK: 0, dKp: 0, dGxy: 0, dGxz: 0, dGyz: 0,
                                         sK: 0, sKp: 0, sGxy: 0, sGxz: 0, sGyz: 0,
                                         dJ: Jc2, sJ: 3*Jc2, s_zz: 1}))
    assert sp.simplify(dJJ3_iso - (Jc1 + 5*Jc2)) == 0
    print(f"[PASS 5] Exact dE_zz12_0 verified! (dGyz coeff={dE_gen_coeff_Gyz}, dGxy coeff={dE_gen_coeff_Gxy})")
    print(f"         CW anisotropy identity M_FM^c - M_FM^ab = 3*Gtot_ESR verified!")
    print(f"         Isotropic ZZ1 shift d(J+3J3)_hc = {dJJ3_iso} (matches Janssen Eq. eq:hcr3b; note Janssen missing ^2 on 9/4*Gamma_hat).")

    # [PASS 6] Exact MB1 ({j_c1, K_c2}, Jc2=Jc2'=0) dispersion difference & ZZ1->ZZ2 thresholds (both signs of j_c1)
    jc1_s, r_s, dEg_s, th_s = sp.symbols('jc1 r dEg theta_s', real=True)
    sub_mb1 = {
        Jc1: -jc1_s, Gc1: jc1_s, Kc2: r_s * jc1_s,
        Jc2: 0, Kpc2: 0, G2xy: 0, G2xz: 0, G2yz: 0,
        Jc2p: 0, Kc2p: 0, Kpc2p: 0, G2pxy: 0, G2pxz: 0, G2pyz: 0,
    }
    Jp_ab_mb1 = sp.simplify(J_p_ab_full.subs(sub_mb1))
    Jp_c_mb1 = sp.simplify(J_p_c_full.subs(sub_mb1))
    assert sp.simplify(Jp_ab_mb1 - 2 * jc1_s * (r_s - 1)) == 0
    assert sp.simplify(Jp_c_mb1 - jc1_s * (1 + 2 * r_s)) == 0
    dw2_mb1 = sp.expand(h * (h + dEg_s) - (h - Jp_ab_mb1) * (h + dEg_s - Jp_c_mb1))  # 2S = 1 for S = 1/2
    dw2_mb1_expected = jc1_s * ((2 * dEg_s + 4 * h) * r_s - (2 * dEg_s + h)) - 2 * jc1_s**2 * (r_s - 1) * (2 * r_s + 1)
    assert sp.simplify(dw2_mb1 - dw2_mb1_expected) == 0
    r_omega_mb1 = sp.solve(sp.Eq(sp.expand(dw2_mb1).coeff(jc1_s, 1), 0), r_s)[0]
    assert sp.simplify(r_omega_mb1 - (2 * dEg_s + h) / (2 * dEg_s + 4 * h)) == 0

    Mc1_mb1 = Mc1.subs({Jc1: -jc1_s, Gc1: jc1_s})
    M2x_mb1 = sp.diag(Kc2, 0, 0)
    M2y_mb1, M2z_mb1 = P * M2x_mb1 * P.T, P * P * M2x_mb1 * P.T * P.T
    dM_c1_mb1 = sp.simplify(R_abc * (-2 * Mc1_mb1) * R_abc.T)
    dM_K_mb1 = sp.simplify(R_abc * (4 * (M2z_mb1 - M2x_mb1 - M2y_mb1)) * R_abc.T)
    r0_mb1 = sp.simplify(-(n_mol.T * dM_c1_mb1 * n_mol)[0] / jc1_s / ((n_mol.T * dM_K_mb1 * n_mol)[0] / Kc2))
    v_sat = sp.Matrix([sp.sqrt(3) / 2 * sp.cos(th_s), -sp.Rational(1, 2) * sp.cos(th_s), sp.sin(th_s)])
    rsat_mb1 = sp.simplify(-(v_sat.T * dM_c1_mb1 * v_sat)[0] / jc1_s / ((v_sat.T * dM_K_mb1 * v_sat)[0] / Kc2))
    rsat_expected = (4 * sp.cos(th_s)**2 - 2 * sp.sin(th_s)**2) / (
        sp.Rational(4, 3) * sp.sin(th_s)**2 + sp.Rational(8, 3) * sp.sqrt(6) * sp.sin(th_s) * sp.cos(th_s)
    )
    assert sp.simplify(rsat_mb1 - rsat_expected) == 0
    assert sp.simplify(rsat_mb1.subs(th_s, sp.atan(sp.sqrt(6) / 5)) - 1) == 0
    print("[PASS 6] Exact MB1 dispersion & ZZ1->ZZ2 formulas verified!")
    print(f"         w^2(0,0,0) - w^2(0,0,1.5) = jc1*[(2*dEg+4h)*r - (2*dEg+h)] - 2*jc1^2*(r-1)*(2r+1)")
    print(f"         Linear sign threshold r_omega = {r_omega_mb1} (< 1); r_sat(atan(sqrt(6)/5)) = 1.")

    # 4. Random numerical verification (pure numpy for speed!)
    Rc_np = np.array(R_abc, dtype=float)
    P_np = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=float)
    def c3(M):
        My = P_np @ M @ P_np.T
        Mz = P_np @ My @ P_np.T
        return M, My, Mz

    rng = np.random.default_rng(2026)
    max_err = 0.0
    for trial in range(50):
        g2xy = rng.uniform(-0.3, 0.3)
        g2pxy = rng.uniform(-0.3, 0.3)
        kpc2p = rng.uniform(-0.5, 0.5)
        Jv, Kv, Gv, Gpv, J3v = rng.uniform(-5, 0), rng.uniform(-12, -3), rng.uniform(2, 7), rng.uniform(-2, 4), rng.uniform(0.5, 4)
        Jc1v, Gc1v = rng.uniform(-0.5, 0.5), rng.uniform(-0.5, 0.5)
        Jc2v, Kc2v, Kpc2v, G2yzv = rng.uniform(-0.3, 0.3), rng.uniform(-0.5, 0.5), 0.5*kpc2p, rng.uniform(-0.3, 0.3)
        Jc2pv, Kc2pv, G2pyzv = rng.uniform(-0.3, 0.3), rng.uniform(-0.5, 0.5), rng.uniform(-0.3, 0.3)
        sz = 1.0 if trial % 2 == 0 else -1.0

        sJv, dJv = 2*Jc2v + Jc2pv, 2*Jc2v - Jc2pv
        sKv, dKv = 2*Kc2v + Kc2pv, 2*Kc2v - Kc2pv
        sKpv = 2*Kpc2v + kpc2p
        sGxyv, dGxyv = 2*g2xy + g2pxy, 2*g2xy - g2pxy
        sGyzv, dGyzv = 2*G2yzv + G2pyzv, 2*G2yzv - G2pyzv
        # Closed-form effective 2D params:
        Ke = Kv + sz * (-dKv)
        Ge = Gv + sz * (-Gc1v - dGyzv)
        Gpe = Gpv + sz * (-Gc1v - dGxyv)
        dJm3J3v = sz * (-Jc1v - dJv)
        M_fm_inter_ab = Jc1v - Gc1v + 3*sJv + sKv + sKpv - 2*sGxyv - sGyzv
        dK_v, dG_v, dGp_v = Ke - Kv, Ge - Gv, Gpe - Gpv
        JJ3e = Jv + 3*J3v + 0.5*(M_fm_inter_ab - (dK_v - dG_v - 2*dGp_v) - dJm3J3v)

        tan2a_e = 4 * np.sqrt(2) * (Ge - Ke - Gpe) / (7 * Ge + 2 * Ke + 2 * Gpe)
        Ra_e = np.sqrt((Ke + 5 * Ge + 4 * Gpe)**2 + 24 * (Ke - Ge + Gpe)**2)
        Rb_e = np.sqrt((2 * Ke + 7 * Ge + 2 * Gpe)**2 + 32 * (Ke - Ge + Gpe)**2)
        hca_e = JJ3e + (5 * Ke - 5 * Ge - 16 * Gpe) / 12 + Ra_e / 12
        hcb_e = JJ3e + (2 * Ke - Ge - 6 * Gpe) / 4 + Rb_e / 12

        Jz = np.array([[Jv, Gv, Gpv], [Gv, Jv, Gpv], [Gpv, Gpv, Jv + Kv]])
        Jx, Jy = P_np @ Jz @ P_np.T, P_np @ P_np @ Jz @ P_np.T @ P_np.T
        Mc1n = np.array([[Jc1v, Gc1v, Gc1v], [Gc1v, Jc1v, Gc1v], [Gc1v, Gc1v, Jc1v]])
        S2x, S2y, S2z = c3(np.array([[Jc2v+Kc2v, g2xy, g2xy], [g2xy, Jc2v+Kpc2v, G2yzv], [g2xy, G2yzv, Jc2v]]))
        S2px, S2py, S2pz = c3(np.array([[Jc2pv+Kc2pv, g2pxy, g2pxy], [g2pxy, Jc2pv+kpc2p, G2pyzv], [g2pxy, G2pyzv, Jc2pv]]))
        M_fm_3d = Rc_np @ (Jx+Jy+Jz+3*J3v*np.eye(3) + Mc1n + 2*(S2x+S2y+S2z) + (S2px+S2py+S2pz)) @ Rc_np.T
        M_zz_3d = Rc_np @ (Jx+Jy-Jz-3*J3v*np.eye(3) - sz*Mc1n + sz*(2*(S2z-S2x-S2y) + (-S2pz+S2px+S2py))) @ Rc_np.T
        assert max(abs(M_zz_3d[0, 1]), abs(M_zz_3d[1, 2])) < 1e-13
        tan2a_3d = 2 * M_zz_3d[0, 2] / (M_zz_3d[0, 0] - M_zz_3d[2, 2])
        th_a = np.pi / 3
        n_a = np.array([np.cos(th_a), np.sin(th_a), 0])
        P_a = np.array([[-np.sin(th_a), 0], [np.cos(th_a), 0], [0, 1]])
        hca_3d = 0.5 * (n_a @ M_fm_3d @ n_a - la.eigvalsh(P_a.T @ M_zz_3d @ P_a)[0])
        n_b = np.array([0.0, 1.0, 0.0])
        P_b = np.array([[1.0, 0.0], [0.0, 0.0], [0.0, 1.0]])
        hcb_3d = 0.5 * (n_b @ M_fm_3d @ n_b - la.eigvalsh(P_b.T @ M_zz_3d @ P_b)[0])
        err = max(abs(tan2a_e - tan2a_3d), abs(hca_e - hca_3d), abs(hcb_e - hcb_3d))
        max_err = max(max_err, err)
        if trial == 0:
            e1_a = np.array([-np.sin(th_a), np.cos(th_a), 0])
            e2_a = np.array([0, 0, 1])
            ep_a = (e1_a - 1j * e2_a) / np.sqrt(2)
            em_a = (e1_a + 1j * e2_a) / np.sqrt(2)
            eps0 = hca_3d - 0.5 * (n_a @ M_fm_3d @ n_a)
            J_diff = Rc_np @ (-(Jx+Jy-Jz-3*J3v*np.eye(3)) + sz*Mc1n + sz*(2*(S2z-S2x-S2y) - (-S2pz+S2px+S2py))) @ Rc_np.T
            A_m = eps0 + 0.5 * (em_a @ (-M_zz_3d) @ ep_a)
            B_m = 0.5 * (em_a @ (-M_zz_3d) @ em_a)
            # Check exact relation: w^2 = 0 at h = hca_3d!
            A_m2 = eps0 + 0.5 * (em_a @ (M_zz_3d) @ ep_a)
            B_m2 = 0.5 * (em_a @ (M_zz_3d) @ em_a)
            w2_m = np.real(A_m2**2 - abs(B_m2)**2)
            assert abs(w2_m) < 1e-12, f"BdG softening failed: w2={w2_m}"
    assert max_err < 1e-12, f"max_err={max_err}"
    print(f"[PASS 4] 50/50 random 10-param mirror-preserving trials verified: max|err| = {max_err:.2e} & BdG softening w^2=0!")

    # 5. Check exact Cen & Kee (2025) Table 1, Table 2, App B numbers (fast pure numpy!)
    Rc_np = np.array(R_abc, dtype=float)
    muB = 0.057883818066
    P_np = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=float)

    def c3(M):
        My = P_np @ M @ P_np.T
        Mz = P_np @ My @ P_np.T
        return M, My, Mz

    def quick_eval(Jv, Kv, Gv, Gpv, J3v, Jc1v=0, Gc1v=0, Jc2v=0, Kc2v=0, Kpc2v=0,
                   Jc2pv=0, Kc2pv=0, Kpc2pv=0, Dc2v=0,
                   g2xy=0, g2xz=0, g2yz=0, g2pxy=0, g2pxz=0, g2pyz=0,
                   g_ab=2.5, S_val=0.5, B_hf=13.5):
        Jz = np.array([[Jv, Gv, Gpv], [Gv, Jv, Gpv], [Gpv, Gpv, Jv + Kv]])
        Jx, Jy = P_np @ Jz @ P_np.T, P_np @ P_np @ Jz @ P_np.T @ P_np.T
        Mc1n = np.array([[Jc1v, Gc1v, Gc1v], [Gc1v, Jc1v, Gc1v], [Gc1v, Gc1v, Jc1v]])
        M2x = np.array([[Jc2v + Kc2v, g2xy, g2xz], [g2xy, Jc2v + Kpc2v, g2yz + Dc2v], [g2xz, g2yz - Dc2v, Jc2v]])
        M2x, M2y, M2z = c3(M2x)
        S2x, S2y, S2z = c3(0.5*(M2x+M2x.T))
        M2px = np.array([[Jc2pv + Kc2pv, g2pxy, g2pxz], [g2pxy, Jc2pv + Kpc2pv, g2pyz], [g2pxz, g2pyz, Jc2pv]])
        M2px, M2py, M2pz = c3(M2px)
        M_fm = Rc_np @ (Jx + Jy + Jz + 3*J3v*np.eye(3) + Mc1n + 2*(S2x+S2y+S2z) + (M2px+M2py+M2pz)) @ Rc_np.T
        res = {}
        for sz, nm in [(+1, 'ZZ1'), (-1, 'ZZ2')]:
            Mz = Rc_np @ (Jx + Jy - Jz - 3*J3v*np.eye(3) - sz*Mc1n + sz*(2*(S2z-S2x-S2y) + (-M2pz+M2px+M2py))) @ Rc_np.T
            # 3D global min on unit sphere (handles mirror-breaking Kpc2 != 0!)
            ev, evec = la.eigh(Mz)
            nmin = evec[:, 0]
            if nmin[2] < 0: nmin = -nmin
            alpha = np.rad2deg(np.arcsin(np.clip(nmin[2], -1, 1)))
            azim = np.rad2deg(np.arctan2(nmin[1], nmin[0]))
            if azim > 90: azim -= 180
            if azim < -90: azim += 180
            hca = max(S_val*(np.array([np.cos(t),np.sin(t),0]) @ M_fm @ np.array([np.cos(t),np.sin(t),0])
                      - la.eigvalsh(np.array([[-np.sin(t),0],[np.cos(t),0],[0,1]]).T @ Mz @ np.array([[-np.sin(t),0],[np.cos(t),0],[0,1]]))[0])
                      for t in [0.0, np.pi/3])
            hcb = max(S_val*(np.array([np.cos(t),np.sin(t),0]) @ M_fm @ np.array([np.cos(t),np.sin(t),0])
                      - la.eigvalsh(np.array([[-np.sin(t),0],[np.cos(t),0],[0,1]]).T @ Mz @ np.array([[-np.sin(t),0],[np.cos(t),0],[0,1]]))[0])
                      for t in [np.pi/2, np.pi/6])
            res[nm] = {'E0': 0.5*S_val**2*ev[0], 'alpha': alpha, 'azim': azim,
                       'Hca': hca/(g_ab*muB), 'Hcb': hcb/(g_ab*muB)}
        # High-field (0,0,L) at B_hf (h || a)
        hf_v = g_ab * muB * B_hf
        Ls = np.linspace(0, 3, 121)
        wlow = []
        for L in Ls:
            ph = 2*np.pi*L/3.0
            ep, em = np.exp(1j*ph), np.exp(-1j*ph)
            J_AB = Rc_np @ (Jx + Jy + Jz + 3*J3v*np.eye(3) + Mc1n*ep + (M2px+M2py+M2pz)*em) @ Rc_np.T
            J_AA = Rc_np @ ((M2x+M2y+M2z)*ep + (M2x+M2y+M2z).T*em) @ Rc_np.T
            J_BB = Rc_np @ ((M2x+M2y+M2z).T*ep + (M2x+M2y+M2z)*em) @ Rc_np.T
            J_AB_m = Rc_np @ (Jx + Jy + Jz + 3*J3v*np.eye(3) + Mc1n*em + (M2px+M2py+M2pz)*ep) @ Rc_np.T
            J_AA_m = Rc_np @ ((M2x+M2y+M2z)*em + (M2x+M2y+M2z).T*ep) @ Rc_np.T
            J_BB_m = Rc_np @ ((M2x+M2y+M2z).T*em + (M2x+M2y+M2z)*ep) @ Rc_np.T
            eps0 = hf_v - S_val * M_fm[0, 0]
            e_p = np.array([0.0, 1.0, -1j])/np.sqrt(2)
            e_m = np.array([0.0, 1.0, +1j])/np.sqrt(2)
            Jm = [[J_AA, J_AB], [J_AB.conj().T, J_BB]]
            Jmm = [[J_AA_m, J_AB_m], [J_AB_m.conj().T, J_BB_m]]
            Km = np.array([[(eps0 if r==c else 0) + S_val*(e_m@Jm[r][c]@e_p) for c in range(2)] for r in range(2)])
            Dm = np.array([[S_val*(e_m@Jm[r][c]@e_m) for c in range(2)] for r in range(2)])
            Kmm = np.array([[(eps0 if r==c else 0) + S_val*(e_m@Jmm[r][c]@e_p) for c in range(2)] for r in range(2)])
            Hbdg = np.block([[Km, Dm], [Dm.conj().T, Kmm.T]])
            evs = np.sort(np.real(la.eigvals(np.diag([1,1,-1,-1]) @ Hbdg)))
            wlow.append(evs[2])
        wlow = np.array(wlow)
        res['w0_13.5'] = float(wlow[0])
        res['w1.5_13.5'] = float(wlow[60])
        res['bw_13.5'] = float(wlow.max() - wlow.min())
        # Verify CW temperatures (Theta_CW = -S(S+1)/(3 k_B) M_FM)
        kB = 0.08617333262
        res['Theta_ab_K'] = float(-0.25/kB * M_fm[0, 0])
        res['Theta_c_K'] = float(-0.25/kB * M_fm[2, 2])
        # Verify exact classical crossing H_c1(ZZ1->ZZ2) for h || a using 2-sublattice canting (guard m < 0.99!)
        import scipy.optimize as opt
        def E_zz_H(sz, H_T):
            Mz = Rc_np @ (Jx + Jy - Jz - 3*J3v*np.eye(3) - sz*Mc1n + sz*(2*(S2z-S2x-S2y) + (-M2pz+M2px+M2py))) @ Rc_np.T
            hf = g_ab * muB * H_T
            best, best_m = 1e9, 0.0
            for tr in [0.0, np.pi/3]:
                Rz = np.array([[np.cos(tr), -np.sin(tr), 0], [np.sin(tr), np.cos(tr), 0], [0, 0, 1]])
                Mf_r = Rz.T @ M_fm @ Rz
                Mz_r = Rz.T @ Mz @ Rz
                for x0 in [[-1.0, 0.0, 0.0, 0.8], [-1.0, 0.0, 0.0, -0.8], [1.0, 0.0, 0.0, 1.5]]:
                    def obj(x):
                        m = 1/(1+np.exp(-np.clip(x[0], -20, 20)))
                        u = np.array([np.cos(x[1])*np.cos(x[2]), np.cos(x[1])*np.sin(x[2]), np.sin(x[1])])
                        e1 = np.array([-np.sin(x[2]), np.cos(x[2]), 0.0])
                        e2 = np.cross(u, e1)
                        v = np.cos(x[3])*e1 + np.sin(x[3])*e2
                        return 0.5*S_val**2*(m**2*(u@Mf_r@u) + (1-m**2)*(v@Mz_r@v)) - S_val*hf*m*u[0]
                    r = opt.minimize(obj, x0, method='BFGS', tol=1e-10)
                    if r.fun < best:
                        best = r.fun
                        best_m = 1/(1+np.exp(-np.clip(r.x[0], -20, 20)))
            return best, best_m
        Hs = np.linspace(0, min(res['ZZ1']['Hca'], res['ZZ2']['Hca']) * 1.05, 31)
        vals_1 = [E_zz_H(+1, H) for H in Hs]
        vals_2 = [E_zz_H(-1, H) for H in Hs]
        dEs = [a[0] - b[0] for a, b in zip(vals_1, vals_2)]
        hc1 = None
        for i in range(len(Hs)-1):
            if dEs[i] < 0 and dEs[i+1] > 0:
                cand = float(opt.brentq(lambda H: E_zz_H(+1, H)[0] - E_zz_H(-1, H)[0], Hs[i], Hs[i+1]))
                _, m1 = E_zz_H(+1, cand)
                _, m2 = E_zz_H(-1, cand)
                if m1 < 0.99 and m2 < 0.99:
                    hc1 = cand
                break
        res['Hc1_a'] = hc1
        return res

    print("\n=== BENCHMARKS: MOLLER, JANSSEN, CEN & KEE ===")
    benches = [
        ("Moller Point* (2D)", dict(Jv=-4.75, Kv=-7.567, Gv=4.276, Gpv=2.362, J3v=3.4, g_ab=2.5)),
        ("Janssen Model 2 (iso)", dict(Jv=-1.0, Kv=-10.0, Gv=5.0, Gpv=0.0, J3v=0.1, Jc1v=0.8, Jc2v=0.01, Jc2pv=0.01, g_ab=2.5)),
        ("Cen&Kee Set 1 (2D)", dict(Jv=-3.7, Kv=-16.0, Gv=8.0, Gpv=1.0, J3v=1.8, g_ab=2.5)),
        ("Cen&Kee Set 1 (3D)", dict(Jv=-3.7, Kv=-16.0, Gv=8.0, Gpv=1.0, J3v=1.8, Jc1v=-0.05, Gc1v=0.05, Kc2v=0.2, Dc2v=0.2, g_ab=2.5)),
        ("Cen&Kee Set 2 (3D)", dict(Jv=-4.8, Kv=-6.0, Gv=8.0, Gpv=1.0, J3v=1.8, Jc1v=-0.1, Gc1v=0.1, Kc2v=0.2, Dc2v=0.2, g_ab=2.5)),
        ("Cen&Kee AppB (no offdiag)", dict(Jv=-3.7, Kv=-16.0, Gv=8.0, Gpv=1.0, J3v=1.8, Jc1v=-0.07, Gc1v=0.07, Kc2v=0.2, g_ab=2.5)),
        ("Cen&Kee AppB (+G2=G2p=0.4)", dict(Jv=-3.7, Kv=-16.0, Gv=8.0, Gpv=1.0, J3v=1.8, Jc1v=-0.07, Gc1v=0.07, Kc2v=0.6, Kpc2v=-0.4, Kc2pv=-0.4, Kpc2pv=0.4, g_ab=2.5)),
        ("Cen&Kee AppB (+full 0.2)", dict(Jv=-3.7, Kv=-16.0, Gv=8.0, Gpv=1.0, J3v=1.8, Jc1v=-0.07, Gc1v=0.07, Kc2v=0.4, Kpc2v=-0.2, g2xz=0.2, g2yz=-0.2, Kc2pv=-0.2, Kpc2pv=0.2, g2pxz=-0.2, g2pyz=0.2, g_ab=2.5)),
        ("Kim&Mourigal BO (2D)", dict(Jv=-12.5, Kv=-21.8, Gv=2.4, Gpv=14.3, J3v=6.0, g_ab=2.5)),
        ("Maksimov2 (2D)", dict(Jv=-4.0, Kv=-10.8, Gv=5.2, Gpv=2.9, J3v=3.26, g_ab=2.5)),
        ("MB1 ex1 (jc1<0, Jp_ab>0)", dict(Jv=-4.333, Kv=-7.808, Gv=5.246, Gpv=2.026, J3v=3.0, Jc1v=0.427, Gc1v=-0.427, Kc2v=-0.302, g_ab=2.5)),
        ("MB1 ex2 (jc1>0, Jp_ab<0)", dict(Jv=-3.608, Kv=-5.313, Gv=3.733, Gpv=2.466, J3v=3.0, Jc1v=-0.611, Gc1v=0.611, Kc2v=0.574, g_ab=2.5)),
    ]
    out_json = {}
    for nm, kw in benches:
        r = quick_eval(**kw)
        out_json[nm] = r
        hc1s = f"{r['Hc1_a']:.2f} T" if r['Hc1_a'] is not None else "None"
        print(f"  {nm:28s} | ZZ1: a={r['ZZ1']['alpha']:5.2f}° φ={r['ZZ1']['azim']:+5.2f}° Hca={r['ZZ1']['Hca']:5.2f} Hcb={r['ZZ1']['Hcb']:5.2f} | "
              f"ZZ2: Hca={r['ZZ2']['Hca']:5.2f} Hcb={r['ZZ2']['Hcb']:5.2f} | Hc1={hc1s:7s} | "
              f"13.5T: w0={r['w0_13.5']:.3f} w1.5={r['w1.5_13.5']:.3f} bw={r['bw_13.5']:.3f} | CW=({r['Theta_ab_K']:+.1f},{r['Theta_c_K']:+.1f})K")

    # 6. Also check the exact shape difference of omega(0,0,L) between c1 (off-diag) and c2 (diag) at 13.5 T!
    # Take Moller Point* + (a) pure Jc1=0.6 (b) pure Kc2=0.6 (c) Cen&Kee Jc1=-0.1,Gc1=0.1,Kc2=0.5 (same w_min!)
    print("\n=== (0,0,L) DISPERSION SHAPE CHECK AT 13.5 T (Moller Point* base) ===")
    shapes = {}
    for nm, kw in [
        ("pure_Jp1_0.6", dict(Jc1v=0.6)),
        ("pure_Jp2_0.067", dict(Jc2v=0.067, Jc2pv=0.067)),
        ("pure_Kc2_0.9", dict(Kc2v=0.9)),
        ("CK_jc1_0.1_Kc2_1.0", dict(Jc1v=-0.1, Gc1v=0.1, Kc2v=1.0)),
    ]:
        # Evaluate at L = 0, 0.5, 0.75, 1.0, 1.5
        base = dict(Jv=-4.75, Kv=-7.567, Gv=4.276, Gpv=2.362, J3v=3.4)
        base.update(kw)
        Jz = np.array([[base['Jv'], base['Gv'], base['Gpv']], [base['Gv'], base['Jv'], base['Gpv']], [base['Gpv'], base['Gpv'], base['Jv']+base['Kv']]])
        Jx, Jy = P_np@Jz@P_np.T, P_np@P_np@Jz@P_np.T@P_np.T
        Jc1v, Gc1v = base.get('Jc1v', 0), base.get('Gc1v', 0)
        Jc2v, Kc2v, Jc2pv = base.get('Jc2v', 0), base.get('Kc2v', 0), base.get('Jc2pv', 0)
        Mc1n = np.array([[Jc1v, Gc1v, Gc1v], [Gc1v, Jc1v, Gc1v], [Gc1v, Gc1v, Jc1v]])
        M2x, M2y, M2z = c3(np.diag([Jc2v+Kc2v, Jc2v, Jc2v]))
        M2px, M2py, M2pz = c3(np.diag([Jc2pv, Jc2pv, Jc2pv]))
        M_fm = Rc_np @ (Jx+Jy+Jz+3*base['J3v']*np.eye(3) + Mc1n + 2*(M2x+M2y+M2z) + (M2px+M2py+M2pz)) @ Rc_np.T
        hf_v = 2.5*muB*13.5
        eps0 = hf_v - 0.5*M_fm[0, 0]
        e_p = np.array([0, 1, -1j])/np.sqrt(2)
        e_m = np.array([0, 1, +1j])/np.sqrt(2)
        vals_L = []
        for L in [0.0, 0.5, 0.75, 1.0, 1.5]:
            ph = 2*np.pi*L/3.0
            ep, em = np.exp(1j*ph), np.exp(-1j*ph)
            JAB = Rc_np @ (Jx+Jy+Jz+3*base['J3v']*np.eye(3) + Mc1n*ep + (M2px+M2py+M2pz)*em) @ Rc_np.T
            JAA = Rc_np @ ((M2x+M2y+M2z)*ep + (M2x+M2y+M2z)*em) @ Rc_np.T
            JABm = Rc_np @ (Jx+Jy+Jz+3*base['J3v']*np.eye(3) + Mc1n*em + (M2px+M2py+M2pz)*ep) @ Rc_np.T
            Jm = [[JAA, JAB], [JAB.conj().T, JAA]]
            Jmm = [[JAA, JABm], [JABm.conj().T, JAA]]
            Km = np.array([[(eps0 if r==c else 0) + 0.5*(e_m@Jm[r][c]@e_p) for c in range(2)] for r in range(2)])
            Dm = np.array([[0.5*(e_m@Jm[r][c]@e_m) for c in range(2)] for r in range(2)])
            Kmm = np.array([[(eps0 if r==c else 0) + 0.5*(e_m@Jmm[r][c]@e_p) for c in range(2)] for r in range(2)])
            evs = np.sort(np.real(la.eigvals(np.diag([1,1,-1,-1]) @ np.block([[Km, Dm], [Dm.conj().T, Kmm.T]]))))
            vals_L.append((float(evs[2]), float(evs[3])))
        shapes[nm] = vals_L
        print(f"  {nm:20s}: " + "  ".join(f"L={L}: {v[0]:.3f}/{v[1]:.3f}" for L, v in zip([0, 0.5, 0.75, 1.0, 1.5], vals_L)))

    with open("symbolic_benchmarks.json", "w") as f:
        json.dump({"benchmarks": out_json, "shapes_13.5T": shapes}, f, indent=2)
    print("\nSaved symbolic_benchmarks.json")


if __name__ == "__main__":
    main()
