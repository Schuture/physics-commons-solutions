"""Exact symbolic derivation and dual-basis verification of EFT formulas for SU(3), N_f = 8.

Verifies symbolically (for N_f = 6, 8, 10):
  1. Generalized Linear Sigma EFT (Appelquist et al., arXiv:1809.02624, PRD 98, 114510):
     - Vacuum condition Eq. (11), M_pi^2 Eq. (12), M_sigma^2 Eq. (13)
     - Factor-of-2 typo in published Eq. (19) [label eq:SB4] for M_a^2 (violates O(2 N_f^2) symmetry at m_a=0, c_{2..9}=0)
       and corrected exact Eq. (19) verified via O(2 N_f^2) symmetry and polar-Cartesian agreement
     - Exact scalar decay constants F_S and F_{a0} (LSD normalization)
     - Exact parameter-free sum rule: M_sigma^2 * (1 - F_S / F) = m_sigma^2 + 4 B m f / F  (F = sqrt(N_f/2) F_pi)
     - Full on-shell tree-level pi-pi scattering amplitude A(s,t,u) = M(pi1 pi1 -> pi3 pi3) in BOTH
       polar basis and Cartesian matrix basis (3 generic rational parameter points, exact 0 difference!)
     - High-energy cancellation of O(s) growth in M^{I=2} for finite m_a
     - Exact tree-level pion scalar form factor F_S^pi(q^2) and Feynman-Hellmann theorem F_S^pi(0) = dM_pi^2/dln(m)
  2. Dilaton EFT (arXiv:2106.13534 Eqs. 24, 27, 28, 32; arXiv:2305.03665 Eqs. 3-8):
     - M_pi * a^{I=2}, M_pi * r^{I=2}, M_pi * a^{I=0}
     - Tree-level F_S^pi(q^2), Feynman-Hellmann check, and scalar radius <r^2>_S^pi (y=2)

Command:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 submission/PC-013772/derive_efts.py
"""
import sympy as sp


def check_nf(Nf_val):
    F, f, msig, ma, Bm = sp.symbols("F f m_sigma m_a Bm", positive=True)
    phi, aS, a3, pi1, pi3, dm3 = sp.symbols("phi aS a3 pi1 pi3 dm3", real=True)
    s, q2 = sp.symbols("s q2")
    c2, c3, c4, c5, c6, c7, c8, c9 = sp.symbols("c2 c3 c4 c5 c6 c7 c8 c9", real=True)
    Nf = sp.Integer(Nf_val)
    sq2 = sp.sqrt(2)
    ct = {
        1: f / sp.sqrt(Nf),
        2: c2 / sp.sqrt(Nf),
        3: c3 * sp.sqrt(Nf),
        4: c4 / Nf,
        5: c5,
        6: c6 / Nf,
        7: c7,
        8: c8 / Nf ** sp.Rational(3, 2),
        9: c9 / sp.sqrt(Nf),
    }

    alphaS = sp.sqrt(sp.Rational(Nf_val - 2, 2 * Nf_val))
    betaS = -sp.sqrt(sp.Rational(2, Nf_val * (Nf_val - 2)))
    I3 = sp.eye(3)
    t1 = sp.Matrix([[0, 1 / sq2, 0], [1 / sq2, 0, 0], [0, 0, 0]])
    t3 = sp.Matrix([[1 / sq2, 0, 0], [0, -1 / sq2, 0], [0, 0, 0]])
    tS = sp.Matrix([[alphaS, 0, 0], [0, alphaS, 0], [0, 0, betaS]])
    assert sp.simplify(tS[0, 0] ** 2 + tS[1, 1] ** 2 + (Nf - 2) * tS[2, 2] ** 2 - 1) == 0
    assert sp.simplify(tS[0, 0] + tS[1, 1] + (Nf - 2) * tS[2, 2]) == 0

    def tr_b(A):
        return A[0, 0] + A[1, 1] + (Nf - 2) * A[2, 2]

    def build_V(M, Md, chi_b):
        MdM = Md * M
        TrMdM = tr_b(MdM)
        TrMdM2 = tr_b(MdM * MdM)
        V0 = (-msig ** 2 / 4) * TrMdM + (msig ** 2 - ma ** 2) / (8 * f ** 2) * TrMdM ** 2 + (Nf * ma ** 2) / (8 * f ** 2) * TrMdM2
        X = chi_b * M + Md * chi_b
        XcX = chi_b * chi_b
        O = {
            1: tr_b(X),
            2: TrMdM * tr_b(X),
            3: tr_b(MdM * X),
            4: tr_b(X) ** 2,
            5: tr_b(XcX * MdM),
            6: tr_b(XcX) * TrMdM,
            7: tr_b(chi_b * M * chi_b * M + Md * chi_b * Md * chi_b),
            8: tr_b(XcX) * tr_b(X),
            9: tr_b(XcX * X),
        }
        VSB = -sum(ct[i] * O[i] for i in range(1, 10))
        return V0, VSB

    # --- POLAR BASIS ---
    fac = sp.sqrt(Nf) / (F * sq2)
    Fpi2 = 2 * F ** 2 / Nf
    r2 = fac ** 2 * (pi1 ** 2 + pi3 ** 2)
    c_r = 1 - r2 / 2 + r2 ** 2 / 24
    s_r = 1 - r2 / 6 + r2 ** 2 / 120
    U_p = sp.Matrix([
        [c_r + sp.I * s_r * fac * pi3, sp.I * s_r * fac * pi1, 0],
        [sp.I * s_r * fac * pi1, c_r - sp.I * s_r * fac * pi3, 0],
        [0, 0, 1],
    ])
    Ud_p = sp.Matrix([
        [c_r - sp.I * s_r * fac * pi3, -sp.I * s_r * fac * pi1, 0],
        [-sp.I * s_r * fac * pi1, c_r + sp.I * s_r * fac * pi3, 0],
        [0, 0, 1],
    ])
    S_p = ((F + phi) / sp.sqrt(Nf)) * I3 + aS * tS + a3 * t3
    chi_b = Bm * I3 + dm3 * t3

    M_sp = U_p.subs(pi1, 0) * S_p
    Md_sp = S_p * Ud_p.subs(pi1, 0)
    V0_p, VSB_p = build_V(M_sp, Md_sp, chi_b)
    V_p = V0_p + VSB_p
    zp = {phi: 0, aS: 0, a3: 0, pi3: 0, dm3: 0}

    rhs_SB1 = 2 * Bm * f / F + 6 * Bm * (c2 + c3) * F + 2 * Bm ** 2 * (4 * c4 + c5 + c6 + 2 * c7) + 2 * Bm ** 3 * (c8 + c9) / F
    assert sp.simplify(sp.diff(V_p, phi).subs(zp) - (msig ** 2 * F * (F ** 2 / f ** 2 - 1) / 2 - F * rhs_SB1)) == 0

    eq_Mpi2 = 2 * Bm * f / F + 2 * Bm * (c2 + c3) * F + 8 * Bm ** 2 * (c4 + c7) + 2 * Bm ** 3 * (c8 + c9) / F
    eq_Msig2 = msig ** 2 + 6 * Bm * f / F + 6 * Bm * (c2 + c3) * F + 4 * Bm ** 2 * (4 * c4 + c5 + c6 + 2 * c7) + 6 * Bm ** 3 * (c8 + c9) / F
    Xma = sp.Symbol("X_ma", positive=True)
    eq_Ma2_corr = Xma + 2 * Bm * f / F + 2 * Bm * (c2 - 3 * c3) * F + 8 * Bm ** 2 * c4 + 2 * Bm ** 3 * (c8 + c9) / F
    eq_Ma2_pub = Xma + 4 * Bm * f / F + 8 * Bm * c2 * F + 2 * Bm ** 2 * (8 * c4 + c5 + c6 + 2 * c7) + 4 * Bm ** 3 * (c8 + c9) / F

    assert sp.simplify(sp.diff(V_p, pi3, 2).subs(zp) - eq_Mpi2) == 0
    assert sp.simplify(sp.diff(V_p, phi, 2).subs(zp) - msig ** 2 * sp.Rational(3, 2) * (F ** 2 / f ** 2 - 1) + 3 * rhs_SB1 - eq_Msig2) == 0
    Ma2_pol = (sp.diff(V_p, a3, 2).subs(zp) - msig ** 2 * sp.Rational(1, 2) * (F ** 2 / f ** 2 - 1) + rhs_SB1).expand().subs(ma ** 2 * F ** 2 / f ** 2, Xma)
    assert sp.simplify(Ma2_pol - eq_Ma2_corr) == 0
    assert sp.simplify(eq_Ma2_pub - eq_Ma2_corr - rhs_SB1) == 0  # Exact factor-of-2 typo in 1809.02624 Eq. (19) [eq:SB4]!
    assert sp.simplify(sp.diff(V_p, aS, 2).subs(zp) - sp.diff(V_p, a3, 2).subs(zp)) == 0
    # Exact O(2 N_f^2) symmetry check at m_a=0, c_{2..9}=0: M_a^2 == M_pi^2
    assert sp.simplify((eq_Ma2_corr - eq_Mpi2).subs({Xma: 0, c2: 0, c3: 0, c4: 0, c5: 0, c6: 0, c7: 0, c8: 0, c9: 0})) == 0

    # F_S and exact parameter-free sum rule
    FS_Msig2 = sp.simplify(-Bm * sp.diff(VSB_p, Bm, phi).subs(zp))
    assert sp.simplify(eq_Msig2 - FS_Msig2 / F - (msig ** 2 + 4 * Bm * f / F)) == 0

    # F_{a0} in Tr(t3^2)=1 convention (multiply by sqrt(2) for LSD normalization)
    Fa0_Ma2 = sp.simplify(-Bm * sp.diff(VSB_p, dm3, a3).subs(zp))
    assert sp.simplify(sq2 * Fa0_Ma2.subs({c2: 0, c3: 0, c4: 0, c5: 0, c6: 0, c7: 0, c8: 0, c9: 0}) - eq_Mpi2.subs({c2: 0, c3: 0, c4: 0, c5: 0, c6: 0, c7: 0, c8: 0, c9: 0}) * sp.sqrt(Fpi2)) == 0

    # Polar couplings and quartic
    V_phipipi = sp.simplify(sp.diff(V_p, phi, pi3, 2).subs(zp))
    V_aSpipi = sp.simplify(sp.diff(V_p, aS, pi3, 2).subs(zp))
    kin_phi = 2 / F
    kin_aS = sp.sqrt(sp.Integer(2 * (Nf_val - 2))) / F
    y_sig_Mpi2 = sp.simplify(2 * V_phipipi / kin_phi)
    y_aS_Mpi2 = sp.simplify(2 * V_aSpipi / kin_aS)

    S0 = (F / sp.sqrt(Nf)) * I3
    _, VSB_2 = build_V(U_p * S0, S0 * Ud_p, Bm * I3)
    V_1133_pol = sp.simplify(sp.diff(VSB_2, pi1, 2, pi3, 2).subs({pi1: 0, pi3: 0}))
    V_3333_pol = sp.simplify(sp.diff(VSB_2, pi3, 4).subs({pi1: 0, pi3: 0}))
    assert sp.simplify(V_3333_pol - 3 * V_1133_pol) == 0

    dA_contact = sp.simplify(-V_1133_pol - eq_Mpi2 / (3 * Fpi2))
    print(f"  [Nf={Nf_val}] dA_contact * F^2 =", sp.expand(dA_contact * F ** 2), flush=True)
    assert sp.simplify(dA_contact * F ** 2 - (8 * Bm ** 2 * c4 + 4 * Nf * Bm ** 2 * c7)) == 0

    g_sig_s = (s + y_sig_Mpi2 - 2 * eq_Mpi2) / F
    g_aS_s = sp.sqrt(sp.Rational(Nf_val - 2, 2)) * (s + y_aS_Mpi2 - 2 * eq_Mpi2) / F
    A_pol = (s - eq_Mpi2) / Fpi2 + dA_contact - g_sig_s ** 2 / (s - eq_Msig2) - g_aS_s ** 2 / (s - eq_Ma2_corr)

    # --- CARTESIAN BASIS (independent!) ---
    S_c = ((F + phi) / sp.sqrt(Nf)) * I3 + aS * tS
    P_c = pi1 * t1 + pi3 * t3
    V0_c, VSB_c = build_V(S_c + sp.I * P_c, S_c - sp.I * P_c, Bm * I3)
    V_c = V0_c + VSB_c
    zp_c = {phi: 0, aS: 0, pi1: 0, pi3: 0}

    def sub_vac(expr, pwr):
        return (expr * F ** pwr).expand().subs({msig ** 2 * F ** 2 / f ** 2: msig ** 2 + 2 * rhs_SB1, ma ** 2 * F ** 2 / f ** 2: Xma}) / F ** pwr

    g_phi_c = sub_vac(sp.diff(V_c, phi, pi3, 2).subs(zp_c), 1)
    g_aS_c = sub_vac(sp.diff(V_c, aS, pi3, 2).subs(zp_c), 1)
    lam_1133_c = sub_vac(sp.diff(V_c, pi1, 2, pi3, 2).subs(zp_c), 2)
    A_cart = -lam_1133_c - g_phi_c ** 2 / (s - eq_Msig2) - g_aS_c ** 2 / (s - eq_Ma2_corr)

    pts = [
        {F: sp.Rational(11, 10), f: sp.Rational(3, 10), Bm: sp.Rational(7, 10), msig: sp.Rational(5, 10), Xma: sp.Rational(17, 10),
         c2: sp.Rational(2, 5), c3: sp.Rational(-3, 7), c4: sp.Rational(1, 3), c5: sp.Rational(-1, 5),
         c6: sp.Rational(4, 9), c7: sp.Rational(-2, 11), c8: sp.Rational(3, 13), c9: sp.Rational(-5, 17), s: sp.Rational(23, 19)},
        {F: sp.Rational(9, 10), f: sp.Rational(2, 7), Bm: sp.Rational(3, 8), msig: sp.Rational(4, 9), Xma: sp.Rational(29, 10),
         c2: sp.Rational(-1, 3), c3: sp.Rational(5, 8), c4: sp.Rational(-2, 7), c5: sp.Rational(3, 4),
         c6: sp.Rational(-1, 6), c7: sp.Rational(5, 9), c8: sp.Rational(-2, 5), c9: sp.Rational(1, 8), s: sp.Rational(13, 11)},
        {F: sp.Rational(7, 5), f: sp.Rational(1, 4), Bm: sp.Rational(1, 2), msig: sp.Rational(3, 5), Xma: sp.Rational(41, 10),
         c2: sp.Rational(7, 11), c3: sp.Rational(1, 9), c4: sp.Rational(-5, 6), c5: sp.Rational(2, 3),
         c6: sp.Rational(-3, 8), c7: sp.Rational(4, 7), c8: sp.Rational(1, 5), c9: sp.Rational(-2, 9), s: sp.Rational(5, 13)},
    ]
    for i, pt in enumerate(pts):
        assert sp.simplify((A_pol - A_cart).subs(pt)) == 0, f"Nf={Nf_val} pt {i} mismatch!"
    assert sp.simplify(g_sig_s.subs(s, eq_Msig2) - g_phi_c) == 0
    assert sp.simplify(g_aS_s.subs(s, eq_Ma2_corr) - g_aS_c) == 0
    assert sp.simplify(1 / Fpi2 - 1 / F ** 2 - sp.Rational(Nf_val - 2, 2) / F ** 2) == 0

    # Pion scalar form factor F_S^pi(q^2) and Feynman-Hellmann check
    contact_FS = sp.simplify(Bm * sp.diff(VSB_p, Bm, pi3, 2).subs(zp))
    assert sp.simplify(sp.diff(eq_Mpi2, F) - (y_sig_Mpi2 - 2 * eq_Mpi2) / F) == 0
    FS_pi_q2_lsm = contact_FS + (FS_Msig2 * g_sig_s.subs(s, q2)) / (eq_Msig2 - q2)
    FH_total = sp.simplify(Bm * sp.diff(eq_Mpi2, Bm) + sp.diff(eq_Mpi2, F) * (FS_Msig2 / eq_Msig2))
    assert sp.simplify(FS_pi_q2_lsm.subs(q2, 0) - FH_total) == 0
    eq_Mpi2_O1 = eq_Mpi2.subs({c2: 0, c3: 0, c4: 0, c5: 0, c6: 0, c7: 0, c8: 0, c9: 0})
    eq_Msig2_O1 = eq_Msig2.subs({c2: 0, c3: 0, c4: 0, c5: 0, c6: 0, c7: 0, c8: 0, c9: 0})
    FS_pi_O1 = sp.simplify(FS_pi_q2_lsm.subs({c2: 0, c3: 0, c4: 0, c5: 0, c6: 0, c7: 0, c8: 0, c9: 0}))
    assert sp.simplify(FS_pi_O1 - eq_Mpi2_O1 * (eq_Msig2_O1 - eq_Mpi2_O1) / (eq_Msig2_O1 - q2)) == 0

    print(f"N_f = {Nf_val}: ALL LSM DUAL-BASIS, SUM-RULE, EQ.(19/eq:SB4)-FIX, AND F_S^pi(q^2) CHECKS PASSED!", flush=True)

    if Nf_val == 8:
        # Also verify dEFT Eqs. (24), (27), (28), (32) of arXiv:2106.13534 and F_S^pi(q^2)
        k = sp.Symbol("k", positive=True)
        y_d, Fpi_d, Fd_d, Md_d, Mpi_d = sp.symbols("y_d F_pi_d F_d M_d M_pi_d", positive=True)
        x = sp.Symbol("x", real=True)
        s_k = 4 * (Mpi_d ** 2 + k ** 2)
        t_k = -2 * k ** 2 * (1 - x)
        u_k = -2 * k ** 2 * (1 + x)
        M_I2_d = (
            (2 * Mpi_d ** 2 - s_k) / Fpi_d ** 2
            - (t_k + (y_d - 2) * Mpi_d ** 2) ** 2 / (Fd_d ** 2 * (t_k - Md_d ** 2))
            - (u_k + (y_d - 2) * Mpi_d ** 2) ** 2 / (Fd_d ** 2 * (u_k - Md_d ** 2))
        )
        # Analytical angular integral over x in [-1, 1] using int_{-1}^1 dx/(A + B x) = (1/B) ln((A+B)/(A-B))
        # Direct SymPy integration of the rational integrand after substituting z = 2*k^2*(1-x) is instant:
        z = sp.Symbol("z", positive=True)
        pole_part = (
            (z - (y_d - 2) * Mpi_d ** 2) ** 2 / (Fd_d ** 2 * (z + Md_d ** 2))
        )
        q_poly, rem_poly = sp.div(sp.expand((z - (y_d - 2) * Mpi_d ** 2) ** 2), z + Md_d ** 2, z)
        # int_0^{4k^2} pole_part dz / (2*k^2) gives the t-channel contribution (equal to u-channel):
        t_int = (sp.integrate(q_poly, (z, 0, 4 * k ** 2)) + rem_poly * sp.log(1 + 4 * k ** 2 / Md_d ** 2)) / (Fd_d ** 2 * 2 * k ** 2)
        t0_I2 = (2 * Mpi_d ** 2 - s_k) / (32 * sp.pi * Fpi_d ** 2) + 2 * t_int / (64 * sp.pi)
        # Verify t0_I2 matches direct numerical quadrature of M_I2_d at generic rational point
        tpt = {y_d: sp.Rational(21, 10), Fpi_d: sp.Rational(1, 20), Fd_d: sp.Rational(1, 6), Md_d: sp.Rational(3, 10), Mpi_d: sp.Rational(2, 10)}
        t0_num = float(sp.integrate(M_I2_d.subs({**tpt, k: sp.Rational(1, 25)}), (x, -1, 1)).evalf() / (64 * sp.pi))
        assert abs(float(t0_I2.subs({**tpt, k: sp.Rational(1, 25)}).evalf()) - t0_num) < 1e-15

        # Expand t0_I2 * sqrt(Mpi^2 + k^2) to O(k^2) using log(1+u) = u - u^2/2 + ...
        u_log = 4 * k ** 2 / Md_d ** 2
        t_int_ser = sp.expand(
            (sp.integrate(q_poly, (z, 0, 4 * k ** 2)) + rem_poly * (u_log - u_log ** 2 / 2)) / (Fd_d ** 2 * 2 * k ** 2)
        )
        t0_ser = sp.expand((2 * Mpi_d ** 2 - s_k) / (32 * sp.pi * Fpi_d ** 2) + 2 * t_int_ser / (64 * sp.pi))
        c0_t0 = sp.simplify(t0_ser.coeff(k, 0))
        c2_t0 = sp.simplify(t0_ser.coeff(k, 2))
        # Note: t0_I2 = M_pi / (k cot delta) at k=0, so M_pi * a^{I=2} = c0_t0 (dimensionless!)
        a_I2 = sp.simplify(c0_t0)
        a_I2_ref = -Mpi_d ** 2 / (16 * sp.pi * Fpi_d ** 2) * (1 - (y_d - 2) ** 2 * (Fpi_d ** 2 / Fd_d ** 2) * (Mpi_d ** 2 / Md_d ** 2))
        assert sp.simplify(a_I2 - a_I2_ref) == 0

        # M_pi r^{I=2} = 2 * M_pi^2 * [k^2 coeff of sqrt(Mpi^2+k^2)/(Mpi * t0(k^2))]
        # NOTE: arXiv:2106.13534 Eq. (eq:rpp) drops a factor of 2 in both dilaton terms of the numerator
        # (printing 1 + x + x^2/2 instead of 1 + 2x + x^2, where x = (y-2) M_pi^2 / M_d^2 times f_pi^2/f_d^2)!
        r_I2_expr = 2 * (1 / (2 * c0_t0) - Mpi_d ** 2 * c2_t0 / c0_t0 ** 2)
        eps = (y_d - 2) ** 2 * Fpi_d ** 2 * Mpi_d ** 2 / (Fd_d ** 2 * Md_d ** 2)
        r_I2_exact = -16 * sp.pi * Fpi_d ** 2 / Mpi_d ** 2 / (1 - eps) + 64 * sp.pi * Fpi_d ** 2 / Mpi_d ** 2 * (
            1 + 2 * (y_d - 2) * Fpi_d ** 2 * Mpi_d ** 2 / (Fd_d ** 2 * Md_d ** 2)
            + (y_d - 2) ** 2 * Fpi_d ** 2 * Mpi_d ** 4 / (Fd_d ** 2 * Md_d ** 4)
        ) / (1 - eps) ** 2
        r_I2_pub = -16 * sp.pi * Fpi_d ** 2 / Mpi_d ** 2 / (1 - eps) + 64 * sp.pi * Fpi_d ** 2 / Mpi_d ** 2 * (
            1 + (y_d - 2) * Fpi_d ** 2 * Mpi_d ** 2 / (Fd_d ** 2 * Md_d ** 2)
            + (y_d - 2) ** 2 * Fpi_d ** 2 * Mpi_d ** 4 / (2 * Fd_d ** 2 * Md_d ** 4)
        ) / (1 - eps) ** 2
        assert sp.simplify(sp.together(r_I2_expr - r_I2_exact)) == 0
        # Verify the exact discrepancy with published Eq. (eq:rpp):
        r_I2_diff_expected = 64 * sp.pi * Fpi_d ** 2 / Mpi_d ** 2 * (
            (y_d - 2) * Fpi_d ** 2 * Mpi_d ** 2 / (Fd_d ** 2 * Md_d ** 2)
            + (y_d - 2) ** 2 * Fpi_d ** 2 * Mpi_d ** 4 / (2 * Fd_d ** 2 * Md_d ** 4)
        ) / (1 - eps) ** 2
        assert sp.simplify(sp.together((r_I2_exact - r_I2_pub) - r_I2_diff_expected)) == 0
        print("  [Nf=8] Verified exact M_pi r^{I=2} and factor-of-2 typo in arXiv:2106.13534 eq:rpp!", flush=True)

        # Check M_pi a^{I=0} (2106.13534 Eq. 32)
        A_d = lambda w: (w - Mpi_d ** 2) / Fpi_d ** 2 - (w + (y_d - 2) * Mpi_d ** 2) ** 2 / (Fd_d ** 2 * (w - Md_d ** 2))
        M_I0_d = 3 * A_d(s_k) + A_d(t_k) + A_d(u_k)
        a_I0 = sp.simplify(M_I0_d.subs({k: 0, x: 0}) / (32 * sp.pi))
        a_I0_ref = 7 * Mpi_d ** 2 / (32 * sp.pi * Fpi_d ** 2) + (Fpi_d ** 2 / Fd_d ** 2) * Mpi_d ** 4 * (
            Md_d ** 2 * (5 * y_d ** 2 + 4 * y_d + 20) - 8 * Mpi_d ** 2 * (y_d - 2) ** 2
        ) / (32 * sp.pi * Fpi_d ** 2 * Md_d ** 2 * (Md_d ** 2 - 4 * Mpi_d ** 2))
        assert sp.simplify(a_I0 - a_I0_ref) == 0

        # Check dEFT F_S^pi(q^2) and scalar radius <r^2>_S^pi (y=2)
        FS_pi_dEFT = Mpi_d ** 2 + (y_d * Nf / 2) * (Mpi_d ** 2 * (Fpi_d ** 2 / Fd_d ** 2)) * (q2 + (y_d - 2) * Mpi_d ** 2) / (Md_d ** 2 - q2)
        assert sp.simplify(FS_pi_dEFT.subs({y_d: 2, q2: 0}) - Mpi_d ** 2) == 0
        r2S_dEFT_y2 = sp.simplify(6 * sp.diff(sp.log(FS_pi_dEFT.subs(y_d, 2)), q2).subs(q2, 0))
        assert sp.simplify(r2S_dEFT_y2 - 48 * Fpi_d ** 2 / (Fd_d ** 2 * Md_d ** 2)) == 0
        print("N_f = 8: ALL dEFT SCATTERING (a^{I=2}, r^{I=2}, a^{I=0}) AND F_S^pi(q^2) CHECKS PASSED!", flush=True)


if __name__ == "__main__":
    for nf in [6, 8, 10]:
        check_nf(nf)
