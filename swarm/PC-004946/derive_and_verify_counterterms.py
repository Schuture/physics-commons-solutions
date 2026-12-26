#!/usr/bin/env python3
"""
derive_and_verify_counterterms.py — One- and two-loop lattice-to-MSbar
counterterms for the sextic operator c_{6,3} (Phi^dag Phi)^3 in the 3D
SU(2) x U(1) + Higgs EFT (below the soft scale), plus SymPy RG checks,
normal-ordering cross-check, 4x4 real SU(2)xU(1) generator check,
2510.26878 App. B sign comparison, and numerical counterterm tables.

In the mass relation lam_L multiplies I and c6_L multiplies I^2.
The known two-loop super-renormalizable term uses lam = lambda_3(mu)
in both its logarithm and its finite part. The alternative is tested
only as a negative control in steps 4 and 6 of this script.

Conventions (2510.26878 eq:lagrangian3d, hep-lat/9705003 eq:su2u1lL):
  V_0(Phi) = m_3^2 |Phi|^2 + lam_3 |Phi|^4 + c_{6,3} |Phi|^6,
  |Phi|^2  = (1/2) (phi_0^2 + phi_1^2 + phi_2^2 + phi_3^2).
(Sign map to 2601.05793/2512.05565: m_{3,2510}^2 = -m_{3,2601}^2.)
"""
import json
import math
from pathlib import Path

import sympy as sp

# Lattice constants from Laine & Rajantie, hep-lat/9705003, Appendix D.
# verify_lattice_integrals_fft.py provides numerical checks of a subset.
SIGMA = 3.175911535625
SIGMA_4PI = SIGMA / (4.0 * math.pi)  # 0.2527310099 (= Sigma_2510 * a)
ZETA = 0.08849       # +/- 1e-5
DELTA = 1.942130     # +/- 1e-6
RHO = -0.313964      # +/- 1e-6
KAPPA1 = 0.958382    # +/- 1e-6
KAPPA4 = 1.204295    # +/- 1e-6
KAPPA23 = 2.0 * (DELTA + RHO) - KAPPA4  # exact trig identity in hep-lat/9705003
SIG2_4_MINUS_DELTA = SIGMA**2 / 4.0 - DELTA


def main():
    out = {}
    print("=== 1. Cross-check hep-lat/9705003 & hep-lat/9504001 constants ===")
    pdp = ZETA + SIG2_4_MINUS_DELTA
    c_g4 = 0.75 * (
        15.0 / 16.0 * SIGMA**2 + math.pi / 3.0 * SIGMA + 1.25
        - 3.5 * DELTA - 4.0 * RHO + 4.0 * KAPPA1 - KAPPA23 - 3.0 * KAPPA4
    )
    # Pure gauge terms in Eq. (33). They cancel in the prescription test.
    mix = SIGMA**2 / 4.0 - 1.0 - 2.0 * DELTA
    c_g2gp2 = 3.0 * mix / 8.0
    c_gp4 = (mix - 8.0 * RHO) / 16.0
    c_gp4_compact = math.pi * SIGMA / 6.0
    c_lg2 = 9.0 * SIG2_4_MINUS_DELTA
    c_lgp2 = 3.0 * SIG2_4_MINUS_DELTA
    assert abs(pdp - 0.66796) < 2e-5
    assert abs(c_g4 - 4.9941) < 2e-4
    assert abs(c_g2gp2 + 0.88600) < 1e-5
    assert abs(c_gp4 - 0.00932) < 1e-5
    assert abs(c_gp4_compact - 1.66290) < 1e-5
    assert abs(c_lg2 - 5.2153) < 2e-4
    assert abs(c_lgp2 - 1.7384) < 2e-4
    print(f"  zeta + Sigma^2/4 - delta = {pdp:.6f} (hep-lat/9705003 Eq. (D.5): 0.66796(1))")
    print(f"  Sigma^2/4 - delta        = {SIG2_4_MINUS_DELTA:.6f}")
    print(f"  pure-SU(2) g3^4 const    = {c_g4:.5f} (hep-lat/9705003 Eq. (34): 4.9941)")
    print(f"  lam3*g3^2 const          = {c_lg2:.5f} (hep-lat/9705003 Eq. (34): 5.2153)")
    print(f"  lam3*gp3^2 const         = {c_lgp2:.5f} (hep-lat/9705003 Eq. (34): 1.7384)")
    out["constants"] = dict(
        Sigma=SIGMA, Sigma_over_4pi=SIGMA_4PI, zeta=ZETA, delta=DELTA,
        rho=RHO, kappa1=KAPPA1, kappa4=KAPPA4, kappa2_plus_kappa3=KAPPA23,
        Sigma2_4_minus_delta=SIG2_4_MINUS_DELTA,
        zeta_plus_Sigma2_4_minus_delta=pdp,
        pure_su2_g4_const=c_g4, g2_gp2_const=c_g2gp2, gp4_const=c_gp4,
        gp4_over_gamma_sq_const=c_gp4_compact, lam_g2_const=c_lg2, lam_gp2_const=c_lgp2,
        sextic_mass_coeff=36 * SIGMA_4PI**2,
    )

    print("\n=== 2. SymPy O(4) doublet 1-loop, 2-loop (ss)+(s_ct), 2-loop (sss), & 3-loop basketball ===")
    v, m2, lam, c6, c8, g2, gp2 = sp.symbols("v m2 lam c6 c8 g2 gp2", real=True)
    phi = sp.symbols("phi0:4", real=True)
    subs0 = {p: 0 for p in phi}
    H2 = sp.Rational(1, 2) * ((v + phi[0])**2 + phi[1]**2 + phi[2]**2 + phi[3]**2)
    V0 = m2 * H2 + lam * H2**2 + c6 * H2**3

    M2 = [sp.expand(sp.diff(V0, phi[i], 2).subs(subs0)) for i in range(4)]
    assert M2[1] == M2[2] == M2[3]
    sum_m2 = sp.expand(sum(M2))
    print(f"  m1^2 (h)   = {M2[0]}")
    print(f"  m2^2 (G_a) = {M2[1]}")
    print(f"  sum m_a^2  = {sum_m2}")
    dm_1L_sc = sp.expand(-2 * (sp.Rational(1, 2) * sum_m2).coeff(v, 2))
    dlam_1L = sp.expand(-4 * (sp.Rational(1, 2) * sum_m2).coeff(v, 4))
    assert dm_1L_sc == -6 * lam and dlam_1L == -12 * c6
    print(f"  1-loop scalar: delta m_L^2 = ({dm_1L_sc}) * Ia(0),  delta lam_L = ({dlam_1L}) * Ia(0)")

    # 2-loop pure scalar figure-eight (ss) = (1/8) sum_{i,j} V_{iijj} Ia(m_i) Ia(m_j)
    V4 = [[sp.expand(sp.diff(V0, phi[i], 2, phi[j], 2).subs(subs0)) for j in range(4)] for i in range(4)]
    ss_Ia2 = sp.expand(sp.Rational(1, 8) * sum(V4[i][j] for i in range(4) for j in range(4)))
    # Non-analytic & xi_I cancellation check between (ss) and (s_m + s_lam)
    dm1_ct = -6 * lam - 36 * c6 * v**2
    dm2_ct = -6 * lam - 12 * c6 * v**2
    c_m1_ss = sp.expand(sp.Rational(1, 4) * sum(V4[0][j] for j in range(4)))
    c_m2_ss = sp.expand(sp.Rational(3, 4) * sum(V4[1][j] for j in range(4)))
    assert sp.simplify(c_m1_ss + sp.Rational(1, 2) * dm1_ct) == 0
    assert sp.simplify(c_m2_ss + sp.Rational(3, 2) * dm2_ct) == 0
    s_ct_Ia2 = sp.expand(sp.Rational(1, 2) * dm1_ct + sp.Rational(3, 2) * dm2_ct)
    net_Ia2 = sp.expand(ss_Ia2 + s_ct_Ia2)
    dm2_2L_c6_ren = sp.expand(-2 * net_Ia2.coeff(v, 2))
    assert dm2_2L_c6_ren == 36 * c6
    assert net_Ia2.coeff(v, 4) == 0
    print(f"  2-loop (ss) Ia(0)^2         = {ss_Ia2}")
    print(f"  2-loop (s_m + s_lam) Ia(0)^2= {s_ct_Ia2}")
    print(f"  NET (ss)+(s_ct) Ia(0)^2     = {net_Ia2}  => delta m_L^2(ren lam_3) = +{dm2_2L_c6_ren}*Ia(0)^2")
    print("  All Ia(0)*dI(m_i) (both -m_i/4pi and -xi_I*a*m_i^2/4pi) cancel identically!")

    # Independent normal-ordering check for O(N) vector model (N=4):
    #   (phi^2)^2 = :(phi^2)^2: + 2(N+2) I :phi^2: + N(N+2) I^2
    #   (phi^2)^3 = :(phi^2)^3: + 3(N+4) I :(phi^2)^2: + 3(N+2)(N+4) I^2 :phi^2: + ...
    N_comp = sp.Integer(4)
    # Check V_bare = (1/2)m_L^2 phi^2 + (1/4)lam_L (phi^2)^2 + (1/8)c6 (phi^2)^3
    c_phi2_bare = sp.Rational(1, 2) * (-6 * lam) + sp.Rational(1, 4) * (-12 * c6) * (2 * (N_comp + 2)) + sp.Rational(1, 8) * c6 * (3 * (N_comp + 2) * (N_comp + 4))
    # Coefficient of phi^2 in (1/2) dm2_2L_c6_ren + c_phi2_bare(c6) = 0:
    dm2_NO = sp.simplify(-2 * c_phi2_bare.coeff(c6))
    assert dm2_NO == 36
    # Thermal mass check: I = T^2/12 -> 36 * (1/12)^2 = 1/4 (matches 2601.05793 App A.2)
    assert sp.Rational(36, 144) == sp.Rational(1, 4)
    print(f"  Normal-ordering check (N=4): delta m_L^2 = +{dm2_NO}*c6*Ia(0)^2 (thermal: +{sp.Rational(36,144)}*c6*T^4)")

    # 2-loop pure scalar sunset (sss) = -(1/12) sum_{i,j,k} V_{ijk}^2 (H_a - H_c)
    V3 = [[[sp.expand(sp.diff(V0, phi[i], phi[j], phi[k]).subs(subs0))
            for k in range(4)] for j in range(4)] for i in range(4)]
    sss = sp.expand(-sp.Rational(1, 12) * sum(V3[i][j][k]**2 for i in range(4) for j in range(4) for k in range(4)))
    dm2_sss = sp.expand(-2 * sss.coeff(v, 2))
    dlam_sss = sp.expand(-4 * sss.coeff(v, 4))
    dc6_sss = sp.expand(-8 * sss.coeff(v, 6))
    assert dm2_sss == 12 * lam**2 and dlam_sss == 96 * c6 * lam and dc6_sss == 204 * c6**2
    print(f"  2-loop (sss) [coeff of L/(16pi^2)]: dm2={dm2_sss}, dlam={dlam_sss}, dc6={dc6_sss}")

    # 3-loop scalar basketball symmetry factors (connected <S6 S4> and <S6 S6>)
    V6_t = c6 * H2**3
    V4_t = lam * H2**2
    V6_4 = [[[[sp.expand(sp.diff(V6_t, phi[i], phi[j], phi[k], phi[ell]).subs(subs0))
               for ell in range(4)] for k in range(4)] for j in range(4)] for i in range(4)]
    V4_4 = [[[[sp.expand(sp.diff(V4_t, phi[i], phi[j], phi[k], phi[ell]).subs(subs0))
               for ell in range(4)] for k in range(4)] for j in range(4)] for i in range(4)]
    bsk_64 = sp.expand(-sp.Rational(1, 24) * sum(V6_4[i][j][k][ell] * V4_4[i][j][k][ell]
                       for i in range(4) for j in range(4) for k in range(4) for ell in range(4)))
    bsk_66 = sp.expand(-sp.Rational(1, 48) * sum(V6_4[i][j][k][ell] * V6_4[i][j][k][ell]
                       for i in range(4) for j in range(4) for k in range(4) for ell in range(4)))
    assert sp.expand(-2 * bsk_64.coeff(v, 2)) == 72 * c6 * lam
    assert sp.expand(-4 * bsk_66.coeff(v, 4)) == 324 * c6**2
    assert bsk_66.coeff(v, 2) == 0
    print(f"  3-loop basketball [coeff of B_3/a]: dm2(c6*lam)={-2*bsk_64.coeff(v,2)}, dlam(c6^2)={-4*bsk_66.coeff(v,4)}, dm2(c6^2)=0")

    print("\n=== 3. Explicit 4x4 real SU(2)xU(1) generator check (incl. c_6 and c_8) ===")
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    I2 = sp.eye(2)

    def to_real4(M):
        # Phi = (phi2 + i phi1, phi0 + i phi3)^T / sqrt(2). The background
        # v is in the neutral component for Q = sigma3/2 + Y, Y = 1/2.
        basis = [sp.Matrix([0, 1]), sp.Matrix([sp.I, 0]), sp.Matrix([1, 0]), sp.Matrix([0, sp.I])]
        R = sp.zeros(4, 4)
        for col, bv in enumerate(basis):
            w = M * bv
            R[0, col] = sp.re(w[1])
            R[3, col] = sp.im(w[1])
            R[2, col] = sp.re(w[0])
            R[1, col] = sp.im(w[0])
        return R

    g3, gp3 = sp.symbols("g3 gp3", real=True)
    T1 = to_real4(-sp.I * g3 * s1 / 2)
    T2 = to_real4(-sp.I * g3 * s2 / 2)
    T3 = to_real4(-sp.I * g3 * s3 / 2)
    T0 = to_real4(-sp.I * gp3 * I2 / 2)
    for T in (T1, T2, T3, T0):
        assert T + T.T == sp.zeros(4, 4)

    cW = g3 / sp.sqrt(g3**2 + gp3**2)
    sW = gp3 / sp.sqrt(g3**2 + gp3**2)
    TZ = sp.simplify(cW * T3 - sW * T0)
    Tg = sp.simplify(sW * T3 + cW * T0)
    assert Tg[:, 0] == sp.zeros(4, 1)
    CW = -(T1 * T1 + T2 * T2)
    CZ = -TZ * TZ
    Cg = -Tg * Tg
    Ctot = sp.Matrix(4, 4, lambda i, j: sp.simplify((CW + CZ + Cg)[i, j]))
    expected_C = sp.Rational(3, 4) * g3**2 + sp.Rational(1, 4) * gp3**2
    assert Ctot == expected_C * sp.eye(4)
    print(f"  diag(C_W)     = {[sp.simplify(CW[i,i]) for i in range(4)]}")
    print(f"  diag(C_Z)     = {[sp.simplify(CZ[i,i]) for i in range(4)]}")
    print(f"  diag(C_gamma) = {[sp.simplify(Cg[i,i]) for i in range(4)]}")
    print(f"  C_W+C_Z+C_gam = {expected_C} * I_4 (zero g3^2*gp3^2 cross term!)")

    # Also verify c_8 * |Phi|^8 Casimir contribution to delta c_6 (2510.26878 eq:counterterms vs app:g1)
    V8 = c8 * H2**4
    sum_m2_8 = sp.expand(sum(sp.diff(V8, phi[i], 2).subs(subs0) for i in range(4)))
    V_vs_vss_8 = sp.expand(expected_C * sum_m2_8)
    dc6_g_c8 = sp.expand(-8 * V_vs_vss_8.coeff(v, 6))
    assert dc6_g_c8 == -30 * c8 * g3**2 - 10 * c8 * gp3**2
    V_vs_vss_6 = sp.expand(expected_C * sum_m2)
    dlam_g_c6 = sp.expand(-4 * V_vs_vss_6.coeff(v, 4))
    dm2_g_lam = sp.expand(-2 * V_vs_vss_6.coeff(v, 2))
    assert dlam_g_c6 == -18 * c6 * g3**2 - 6 * c6 * gp3**2
    assert dm2_g_lam == -9 * lam * g3**2 - 3 * lam * gp3**2
    print(f"  I2^-1 delta m_3^2  (lam*g^2, gp^2) = {dm2_g_lam}  [2510.26878: -9 g3^2 lam, -3 gp3^2 lam]")
    print(f"  I2^-1 delta lam_3  (c6*g^2, gp^2)  = {dlam_g_c6}  [2510.26878 Eq. (B2) prints +6 gp3^2 c6]")
    print(f"  I2^-1 delta c_6    (c8*g^2, gp^2)  = {dc6_g_c8}  [2510.26878 Eq. (B2) prints +10 gp3^2 c8]")

    print("\n=== 4. SymPy scale checks at selected orders ===")
    mu, a, Ia0, Sig, zel, del_ = sp.symbols("mu a Ia0 Sigma zeta delta", positive=True)
    L = sp.log(6 / (a * mu)) + zel
    fp2 = 16 * sp.pi**2
    beta_m2 = (sp.Rational(-51, 16) * g2**2 + sp.Rational(9, 8) * g2 * gp2 + sp.Rational(5, 16) * gp2**2
               - (9 * g2 + 3 * gp2) * lam + 12 * lam**2) / fp2
    beta_lam = c6 * (-18 * g2 - 6 * gp2 + 96 * lam) / fp2
    beta_c6 = 204 * c6**2 / fp2

    A = 9 * g2 + 3 * gp2
    D = Sig**2 / 4 - del_
    P = sp.Rational(51, 16) * g2**2 - sp.Rational(9, 8) * g2 * gp2 - sp.Rational(5, 16) * gp2**2
    K = sp.Symbol("K", real=True)  # finite pure gauge polynomial, independent of mu and lam
    dc6_2L = (204 * c6**2 / fp2) * L
    dlam_2L = -(c6 / fp2) * ((2 * A - 96 * lam) * L + 2 * A * D)
    # Laine & Rajantie, Eq. (33), TWO-loop part only. lam denotes lambda_3(mu).
    dm2_2L_sr = -((P + A * lam - 12 * lam**2) * L + K + A * lam * D) / fp2

    # h counts loops. Keep the two tadpole insertions unexpanded at h=1.
    h = sp.Symbol("h")
    c6_L_h = c6 + h**2 * dc6_2L
    lam_L_h = lam - 12 * h * c6_L_h * Ia0 + h**2 * dlam_2L
    tadpoles_h = -h * (A / 6 + 6 * lam_L_h) * Ia0 - 36 * h**2 * c6_L_h * Ia0**2
    m2_L_h = m2 + tadpoles_h + h**2 * dm2_2L_sr
    c6_L, lam_L, m2_L = (expr.subs(h, 1) for expr in (c6_L_h, lam_L_h, m2_L_h))

    # Control: change ONLY the argument of the known two-loop term.
    wrong_h = m2 + tadpoles_h + h**2 * dm2_2L_sr.subs(lam, lam_L_h)
    difference_h = wrong_h - m2_L_h
    def loop_coefficient(expr, n):
        return sp.simplify(sp.diff(expr, h, n).subs(h, 0) / sp.factorial(n))

    through_two = sum(loop_coefficient(difference_h, n) * h**n for n in range(3))
    assert through_two == 0
    leading = loop_coefficient(difference_h, 3)
    assert sp.simplify(leading + 12 * c6 * Ia0 * sp.diff(dm2_2L_sr, lam)) == 0
    # In the c6=0 limit both reduce to the entire Eq. (33), including its one-loop term.
    superren = m2 - (3 * g2 + gp2 + 12 * lam) * Ia0 / 2 + dm2_2L_sr
    assert sp.simplify(m2_L.subs(c6, 0) - superren) == 0
    assert sp.simplify(difference_h.subs(c6, 0)) == 0
    assert sp.simplify(loop_coefficient(m2_L_h, 2) - dm2_2L_sr - 36 * c6 * Ia0**2) == 0

    def rg(expr):
        return sp.expand(sp.diff(expr, mu) * mu + sp.diff(expr, m2) * beta_m2
                         + sp.diff(expr, lam) * beta_lam + sp.diff(expr, c6) * beta_c6)

    running_quartic = rg(lam_L)
    running_mass = rg(m2_L)
    # Each entry is the projection at the indicated order, including lower
    # powers of c6. No cancellation is asserted outside these projections.
    projections = {
        "c6L_through_c6^2": rg(c6_L).subs({c6**3: 0}),
        "lambdaL_I^0_through_c6": running_quartic.coeff(Ia0, 0).subs({c6**2: 0}),
        "lambdaL_I_through_c6^2": running_quartic.coeff(Ia0, 1).subs({c6**3: 0}),
        "mL2_I^0_at_c6=0": running_mass.coeff(Ia0, 0).subs({c6: 0}),
        "mL2_I_through_c6": running_mass.coeff(Ia0, 1).subs({c6**2: 0}),
        "mL2_I^2_through_c6^2": running_mass.coeff(Ia0, 2).subs({c6**3: 0}),
    }
    for label, residual in projections.items():
        if sp.simplify(residual) != 0:
            raise AssertionError(f"Scale dependence in {label}: {residual}")
    out["rg_projections"] = {label: str(sp.simplify(r)) for label, r in projections.items()}
    print("  All six projected scale derivatives vanish.")
    m2_exp = sp.expand(m2_L)
    assert sp.simplify(m2_exp.coeff(Ia0, 1).coeff(c6, 2)) == 0
    assert sp.simplify(m2_exp.coeff(Ia0, 2).subs({c6**2: 0})) == 36 * c6
    print("  Confirmed m_L^2 expanded in lam_3(mu) has +36*c6*Ia(0)^2 + 6*(18 g2+6 gp2-96 lam)*c6*Ia(0)*L/(16pi^2)!")

    # Project out c6*I before making numerical substitutions. This tests the
    # scale derivative of the mass, not the full difference of the two masses.
    correct_coeff = sp.simplify(running_mass.coeff(Ia0, 1).coeff(c6, 1))
    wrong_coeff = sp.factor(rg(wrong_h.subs(h, 1)).coeff(Ia0, 1).coeff(c6, 1))
    assert correct_coeff == 0
    assert sp.simplify(wrong_coeff + 12 * (A - 24 * lam) / fp2) == 0
    print("  Coefficient of c6*I in d m_L^2 / d ln(mu):")
    print(f"    lambda_3(mu) in the two-loop term: {correct_coeff}")
    print(f"    lambda_L instead (control):        {wrong_coeff}")
    out["mass_rg_check"] = dict(
        coefficient_of="c6*Ia0 in d(m_L^2)/d ln(mu)",
        symbols="lam = lambda_3(mu), g2 = g3^2, gp2 = g3'^2, c6 = c_{6,3}(mu), Ia0 = Sigma/(4*pi*a)",
        prescribed_lambda3=str(correct_coeff), control_lambdaL=str(wrong_coeff),
        difference_through_two_loops=str(through_two), first_difference="(-12*c6*Ia0)*d(delta_m2_sr)/d(lam)",
    )

    print("\n=== 5. Numerical counterterm magnitudes (mu = g3^2) ===")
    B3_val = 0.004824  # dimensionless, rounded N=96 fit in verify_lattice_integrals_fft.py
    out["basketball_B3_input"] = B3_val
    # The original counterterm inputs are fixed independently of Section 5.
    mass_benchmark = ("Lam=670, T=89.65 (original 3D inputs)", 0.1561, 0.2371, 0.3097, 0.01465)
    benchmarks = [
        mass_benchmark,
        ("Lam=670, T=93.65 (original 3D inputs)", 0.1520, 0.3488, 0.3097, 0.01610),
        ("Lam=600, T=71.19 (original 3D inputs)", 0.2765, 1.1498, 0.3097, 0.01031),
        ("Lam=570, T=58.88 (original 3D inputs)", 0.3439, 2.4207, 0.3097, 0.00712),
    ]
    fp = 16.0 * math.pi**2
    out["counterterm_inputs"] = {
        name: dict(x=x, y=y, xp=xp, c6=c6v, mu_over_g3_sq=1.0)
        for name, x, y, xp, c6v in benchmarks
    }
    tables = {}
    for name, x, y, xp, c6v in benchmarks:
        rows = []
        print(f"\n  {name}: x={x}, y={y}, x'={xp}, c6={c6v}")
        print("  ag2   | dlam_1L  dlam_2L(log) dlam_2L(fin) dc6/c6   | dm2_2L(c6) dm3_fac(log) [%y]   dm3_fac(fin) [%y] | dm3_bsk [%y]  dlam3_bsk")
        for ag2 in [0.125, 0.25, 0.35, 0.50]:
            Ia = SIGMA_4PI / ag2
            lv = math.log(6.0 / ag2) + ZETA
            dl1 = -12.0 * c6v * Ia
            dl2_log = -(c6v / fp) * (18.0 + 6.0 * xp + 96.0 * x) * lv
            dl2_fin = -(c6v / fp) * (18.0 + 6.0 * xp) * SIG2_4_MINUS_DELTA
            dc6v = +(204.0 * c6v**2 / fp) * lv
            dl3_fac = -12.0 * dc6v * Ia
            dm2_q = +36.0 * c6v * Ia**2
            dm3_log = -6.0 * dl2_log * Ia
            dm3_fin = -6.0 * dl2_fin * Ia
            dm3_bsk = -72.0 * c6v * x * B3_val / ag2
            dlam3_bsk = +324.0 * c6v**2 * B3_val / ag2
            print(f"  {ag2:5.3f} | {dl1:+8.5f} {dl2_log:+11.6f} {dl2_fin:+11.6f} {100*dc6v/c6v:+7.3f}% | "
                  f"{dm2_q:+10.4f} {dm3_log:+10.5f} ({100*dm3_log/y:+5.1f}%) {dm3_fin:+9.5f} ({100*dm3_fin/y:+4.1f}%) | "
                  f"{dm3_bsk:+8.5f} ({100*dm3_bsk/y:+5.2f}%) {dlam3_bsk:+9.6f}")
            rows.append(dict(
                ag2=ag2, dlam_1L=dl1, dlam_2L_log=dl2_log, dlam_2L_fin=dl2_fin,
                dc6_2L_frac=dc6v / c6v, dlam_3L_fac=dl3_fac,
                dm2_2L_c6=dm2_q, dm2_3L_fac_log=dm3_log, dm2_3L_fac_log_pct_y=100 * dm3_log / y,
                dm2_3L_fac_fin=dm3_fin, dm2_3L_fac_fin_pct_y=100 * dm3_fin / y,
                dm2_3L_bsk=dm3_bsk, dm2_3L_bsk_pct_y=100 * dm3_bsk / y,
                dlam_3L_bsk=dlam3_bsk,
            ))
        tables[name] = rows
    out["counterterm_tables"] = tables
    print("\n=== 6. Mass prescription test (Section 4, Lambda=670 GeV, T=89.65 GeV) ===")
    # Use the tabulated inputs, with g3^2 as the unit of mass. The choice
    # gamma=1 affects the individual masses but cancels in their difference.
    name, x, y, xp, c6v = mass_benchmark
    ag2 = 0.25
    gamma = 1.0
    Ia = SIGMA_4PI / ag2
    lv = math.log(6.0 / ag2) + ZETA
    gauge = c_g4 + c_g2gp2 * xp + (c_gp4 + c_gp4_compact / gamma**2) * xp**2
    point = {m2: y, lam: -x, c6: c6v, g2: 1, gp2: xp, mu: 1, a: ag2,
             Ia0: Ia, Sig: SIGMA, zel: ZETA, del_: DELTA, K: gauge}

    def at_point(expr):
        return float(expr.evalf(25, subs=point))

    full_lam = at_point(lam_L)
    m_prescribed = at_point(m2_L)
    m_control = at_point(wrong_h.subs(h, 1))
    shift = m_control - m_prescribed
    # Independent evaluation from the numerical counterterm table and
    # the difference of the two quadratic polynomials in the quartic.
    row = next(r for r in tables[name] if r["ag2"] == ag2)
    dl = row["dlam_1L"] + row["dlam_2L_log"] + row["dlam_2L_fin"] + row["dlam_3L_fac"]
    av = 9.0 + 3.0 * xp
    shift_log = -dl * (av - 12.0 * (dl - 2.0 * x)) * lv / fp
    shift_fin = -dl * av * SIG2_4_MINUS_DELTA / fp
    assert abs(full_lam - (-x + dl)) < 1e-14
    assert abs(shift - (shift_log + shift_fin)) < 1e-14
    assert abs(shift - at_point(dm2_2L_sr.subs(lam, lam_L) - dm2_2L_sr)) < 1e-14
    assert 31.17 < 100 * shift / y < 31.19
    out["mass_prescription_check"] = dict(
        benchmark=name, units="g3^2 = 1; masses squared in g3^4",
        inputs=dict(ag2=ag2, mu_over_g3_sq=1.0, gamma=gamma, x=x, y=y, xp=xp, c6=c6v),
        I=Ia, L=lv, lambda3=-x, c6L=at_point(c6_L), lambdaL=full_lam,
        sr_prescribed_lambda3=at_point(dm2_2L_sr),
        sr_control_lambdaL=at_point(dm2_2L_sr.subs(lam, lam_L)),
        mL2_prescribed=m_prescribed, mL2_control=m_control,
        shift_control_minus_prescribed=shift, shift_pct_y=100 * shift / y,
        shift_L_part=shift_log, shift_finite_part=shift_fin,
        shift_leading_c6_I=at_point(leading), shift_leading_c6_I_pct_y=100 * at_point(leading) / y,
        d_mL2_d_log_mu_c6_I_prescribed=at_point(c6 * Ia0 * correct_coeff),
        d_mL2_d_log_mu_c6_I_control=at_point(c6 * Ia0 * wrong_coeff),
    )
    print(f"  ag3^2={ag2}, lambda_3/g3^2={-x}, lambda_L/g3^2={full_lam:.9f}, y={y}")
    print(f"  m_L^2/g3^4: prescribed={m_prescribed:.9f}, control={m_control:.9f}")
    print(f"  control minus prescribed = {shift:+.9f} ({100 * shift / y:+.4f}% of y)")
    print(f"    from L and finite parts: {shift_log:+.9f} and {shift_fin:+.9f}")
    print(f"  leading c6*I part only   = {at_point(leading):+.9f} ({100 * at_point(leading) / y:+.4f}% of y)")
    out["rg_checks_passed"] = True
    out["app_g1_sign_check"] = dict(
        delta_lambda_c6_gp2_printed="+6 c_{phi^6} g_3'^2",
        delta_lambda_c6_gp2_correct="-6 c_{phi^6} g_3'^2",
        delta_c6_c8_gp2_printed="+10 c_{phi^8} g_3'^2",
        delta_c6_c8_gp2_correct="-10 c_{phi^8} g_3'^2",
    )
    Path(__file__).with_name("counterterm_results.json").write_text(json.dumps(out, indent=2) + "\n")
    print("\nWrote counterterm_results.json")


if __name__ == "__main__":
    main()
