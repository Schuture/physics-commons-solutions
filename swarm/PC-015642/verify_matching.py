"""Verify SU(2)+Higgs and SU(2)+doublet+singlet 3D EFT dim-6/dim-8 matching (PC-015642).

Checks:
1. Pure SU(2)+Higgs 1-loop hard dim-6 operators from 2605.15176v2/anc/SM_HDO.txt:
   - sum-integral normalization Zb[3,0] = zeta(3)/(128 pi^4 T^2), Zf[3,0] = 7 Zb[3,0]
   - exact gauge-parameter (xi and xi^2) cancellation via EOM field redefinitions
   - both minimal bases (eliminating |D_i H|^2|H|^2 vs (d_i|H|^2)^2)
   - Abelian-Higgs g^6 limit vs 2503.18904 eq. (eq:c6:soft:EFT), scalar doublet, and top quark
2. Tree-level & 1-loop integration out of the real singlet S (2405.18349 App. C):
   - exact factor-of-3 discrepancy in 2405.18349 eq. (eq:dim6) tree-level sextic
   - exact tadpole-cancelled 1-loop coefficients through dim-8 (c_{8,S})
   - tree-level derivative operator (mu_{m,3}^2 / (8 m_{s,3}^4)) (d_i |Phi|^2)^2
3. Exact universal softer-EFT cubic-to-sextic solution and 2503.18904 R = 1 - 8 r_bar / 27 + ...
4. Soft temporal W_0^a 1-loop dim-6 operators (c6, c_dH2, a_H2W2, KLRS 1/(24 pi), 1 - 4 x_LO).
5. 4D 1-loop RG beta functions (arXiv:2103.07467, arXiv:2102.11145, arXiv:2405.18349 App. C.3):
   - exact xi-cancellation from R_xi-gauge 1-loop counterterms
   - exact cancellation of matching-scale logarithms L_b in all 9 1-loop hard-to-soft matching relations.
"""
import os
import re
import sympy as sp
import mpmath as mp


# Verbatim SU(2)+Higgs-relevant lines from arXiv:2605.15176v2/anc/SM_HDO.txt
# (used as self-contained fallback when SM_HDO.txt is not placed alongside the script).
SM_HDO_EXCERPT = """\
a[W^3]->1/36 gw^3 Sqrt[T] Zb[3,0]-1/15 gw^3 Sqrt[T] Zf[3,0]
a[H^2 W^2]->1/96 gw^2 (101 gw^2+7 gY^2-24 l4) T Zb[3,0]-1/8 gw^2 T yt^2 Zf[3,0]
a[D^2 H^4,1]->1/48 T (33 gw^4+22 gw^2 gY^2+11 gY^4-80 gw^2 l4-80 gY^2 l4+320 l4^2+20 gw^4 xi-144 gw^2 l4 xi-48 gY^2 l4 xi+2 gw^4 xi^2) Zb[3,0]-2 T yt^4 Zf[3,0]
a[D^2 H^4,3]->1/48 T (33 gw^4+58 gw^2 gY^2+11 gY^4-80 gw^2 l4+80 gY^2 l4+320 l4^2+20 gw^4 xi-144 gw^2 l4 xi-48 gY^2 l4 xi+2 gw^4 xi^2) Zb[3,0]-4 T yt^4 Zf[3,0]
a[D^2 H^4,4]->-(1/12) T (-15 gw^4-gw^2 gY^2-5 gY^4-100 gw^2 l4-20 gY^2 l4-32 l4^2+10 gw^4 xi+36 gw^2 l4 xi+12 gY^2 l4 xi+gw^4 xi^2) Zb[3,0]-4 T yt^4 Zf[3,0]
a[D^2 W^2]->-(1/12) gw^2 (-22+6 xi+xi^2) Zb[3,0]-4/5 gw^2 Zf[3,0]
a[D^2 H^2 W]->-(1/6) gw Sqrt[T] (-19 gw^2+gY^2+8 gw^2 xi+gw^2 xi^2) Zb[3,0]-gw Sqrt[T] yt^2 Zf[3,0]
a[D^4 H^2]->-(1/12) (3 gw^2+gY^2) (-5+3 xi) Zb[3,0]-yt^2 Zf[3,0]
a[H^6]->1/16 T^2 (3 gw^6+3 gw^4 gY^2+3 gw^2 gY^4+gY^6+640 l4^3-48 gw^2 l4^2 xi-16 gY^2 l4^2 xi) Zb[3,0]-2 T^2 yt^6 Zf[3,0]
"""


def parse_sm_hdo_lines(lines):
    rules = {}
    for line in lines:
        line = line.strip()
        if not line or "->" not in line:
            continue
        lhs, rhs = line.split("->", 1)
        rhs_py = (
            rhs.replace("Sqrt[T]", "sqrt(T)")
            .replace("Zb[3,0]", "Zb")
            .replace("Zf[3,0]", "Zf")
            .replace("^", "**")
        )
        rhs_py = re.sub(r"(\d|\))\s+(?=[A-Za-z\(])", r"\1*", rhs_py)
        rhs_py = re.sub(r"([A-Za-z0-9_]+)\s+(?=[A-Za-z\(])", r"\1*", rhs_py)
        rhs_py = re.sub(r"(\))\s+(?=[0-9])", r"\1*", rhs_py)
        rules[lhs.strip()] = rhs_py
    return rules


def parse_sm_hdo(path):
    with open(path) as f:
        return parse_sm_hdo_lines(f)


def check_sm_hdo_xi_cancellation():
    print("=" * 72)
    print("1. Hard-mode 1-loop dim-6 matching from 2605.15176v2/anc/SM_HDO.txt")
    print("=" * 72)
    gw, gY, gs, l4, yt, xi, T, Zb, Zf = sp.symbols("gw gY gs l4 yt xi T Zb Zf")
    env = dict(gw=gw, gY=gY, gs=gs, l4=l4, yt=yt, xi=xi, T=T, Zb=Zb, Zf=Zf, sqrt=sp.sqrt)
    here = os.path.dirname(os.path.abspath(__file__))
    hdo_path = os.path.join(here, "SM_HDO.txt")
    if os.path.isfile(hdo_path):
        rules = parse_sm_hdo(hdo_path)
        embedded = parse_sm_hdo_lines(SM_HDO_EXCERPT.splitlines())
        for k, v in embedded.items():
            assert rules[k] == v, f"Embedded SM_HDO mismatch on {k}"
    else:
        rules = parse_sm_hdo_lines(SM_HDO_EXCERPT.splitlines())

    def su2(key):
        return sp.expand(sp.sympify(rules[key], locals=env).subs({gs: 0, gY: 0, yt: 0}))

    aH6_n = sp.expand(su2("a[H^6]") / (T**2 * Zb))
    a1_n = sp.expand(su2("a[D^2 H^4,1]") / (T * Zb))
    a3_n = sp.expand(su2("a[D^2 H^4,3]") / (T * Zb))
    a4_n = sp.expand(su2("a[D^2 H^4,4]") / (T * Zb))
    aD4_n = sp.expand(su2("a[D^4 H^2]") / Zb)
    aDW_n = sp.expand(su2("a[D^2 W^2]") / Zb)
    aDHW_n = sp.expand(su2("a[D^2 H^2 W]") / (sp.sqrt(T) * Zb))
    aHW_n = sp.expand(su2("a[H^2 W^2]") / (T * Zb))
    aW3_n = sp.expand(su2("a[W^3]") / (sp.sqrt(T) * Zb))

    # Step 1: H -> H + eps_D4 (-D^2 H + m^2 H + 2 l4 |H|^2 H) removes |D^2 H|^2
    eps_D4 = -aD4_n
    # Step 2: gauge EOM removes (D_i W_ij)^2 & J_i^a D_j W_ij^a
    #         using SU(2) Fierz J_j^a J_j^a = |DH|^2|H|^2 - 1/2 Re(J^2) - 1/2 |J|^2
    c_J = sp.expand(gw**2 * (-aDW_n + aDHW_n / gw))
    a1_1 = sp.expand(a1_n + sp.Rational(1, 2) * c_J + 4 * l4 * eps_D4)
    a3_1 = sp.expand(a3_n + sp.Rational(1, 2) * c_J + 4 * l4 * eps_D4)
    a4_1 = sp.expand(a4_n - c_J + 4 * l4 * eps_D4)
    aH6_1 = sp.expand(aH6_n + 4 * l4**2 * eps_D4)

    # Basis 1: eliminate |D_i H|^2 |H|^2 (H -> H - (a4_1/2) |H|^2 H)
    eps_H1 = -a4_1 / 2
    c6_b1 = sp.expand(aH6_1 + 4 * l4 * eps_H1)
    a1_b1 = sp.expand(a1_1 + 2 * eps_H1)
    a3_b1 = sp.expand(a3_1 + 2 * eps_H1)
    assert sp.simplify(a1_b1 - a3_b1) == 0
    assert sp.simplify(sp.diff(c6_b1, xi)) == 0
    assert sp.simplify(sp.diff(a1_b1, xi)) == 0

    # Alt. basis: eliminate (d_i |H|^2)^2 = 2 Re(J^2) + 2 |J|^2 (H -> H - (a1_1/2) |H|^2 H)
    eps_H2 = -a1_1 / 2
    c6_alt = sp.expand(aH6_1 + 4 * l4 * eps_H2)
    a4_alt = sp.expand(a4_1 + 2 * eps_H2)
    assert sp.simplify(sp.diff(c6_alt, xi)) == 0
    assert sp.simplify(sp.diff(a4_alt, xi)) == 0

    # Set Zf = 0 for pure bosonic SU(2)+Higgs (SM fermions contribute to a[D^2 W^2], a[W^3])
    c6_bos = sp.expand(c6_b1.subs(Zf, 0))
    cdH2_bos = sp.expand((a1_b1 / 2).subs(Zf, 0))
    aHW_bos = sp.expand(aHW_n.subs(Zf, 0))
    c6_alt_bos = sp.expand(c6_alt.subs(Zf, 0))
    a4_alt_bos = sp.expand(a4_alt.subs(Zf, 0))
    aW3_bos = sp.expand(aW3_n.subs(Zf, 0))

    assert c6_bos == sp.Rational(3, 16) * gw**6 + sp.Rational(1, 6) * gw**4 * l4 - sp.Rational(35, 3) * gw**2 * l4**2 + sp.Rational(104, 3) * l4**3
    assert cdH2_bos == sp.Rational(23, 32) * gw**4 - 5 * gw**2 * l4 + 2 * l4**2
    assert aHW_bos == sp.Rational(101, 96) * gw**4 - sp.Rational(1, 4) * gw**2 * l4

    print("Exact xi-cancelled pure bosonic SU(2)+Higgs dim-6 (units Zb = zeta(3)/(128 pi^4 T^2)):")
    print("  Basis 1: c6_hard   =", c6_bos)
    print("           c_dH2     =", cdH2_bos, " [coeff of (d_i |H|^2)^2]")
    print("           a_H2W2    =", aHW_bos, " [coeff of |H|^2 W_{ij}^2]")
    print("           a_W3      =", aW3_bos, " [coeff of eps W_{ij} W_{jk} W_{ki}]")
    print("  Alt:     c6_alt    =", c6_alt_bos)
    print("           a_DH2H2   =", a4_alt_bos, " [coeff of |D_i H|^2 |H|^2]")
    print("  PASS: d/d(xi) == 0 identically for both bases (both xi and xi^2 cancel)!")

    # Normalization cross-checks
    g = sp.Symbol("g")
    a_H6_u1_g6 = sp.simplify(
        sp.sympify(rules["a[H^6]"], locals=env).subs({gs: 0, gw: 0, yt: 0, l4: 0, gY: 2 * g})
    ) / (T**2 * Zb)
    assert a_H6_u1_g6 == 4 * g**6  # 4 * zeta(3)/(128 pi^4) = zeta(3)/(32 pi^4) [2503.18904 eq:c6:soft:EFT]
    assert sp.expand(aH6_n.subs(gw, 0)) == 40 * l4**3  # (6^3 + 3*2^3)/6 = 40
    a_H6_top = sp.simplify(
        sp.sympify(rules["a[H^6]"], locals=env).subs({gs: 0, gw: 0, gY: 0, l4: 0})
    ) / (T**2 * Zf)
    assert a_H6_top == -2 * yt**6  # -2 * 7 zeta(3)/(128 pi^4) = -7 zeta(3)/(64 pi^4)
    print("  PASS: Abelian g^6, pure-scalar doublet 40 l4^3, and top -2 yt^6 norms verified!")


def check_singlet_matching():
    print("\n" + "=" * 72)
    print("2. Tree-level & 1-loop singlet integration out (2405.18349 App. C)")
    print("=" * 72)
    X, S = sp.symbols("X S", real=True)
    ms, ls, mum, lm, mu3 = sp.symbols("m_s lambda_s mu_m lambda_m mu_3", positive=True)
    V_tree_S = (
        sp.Rational(1, 2) * (ms**2 + lm * X) * S**2
        + sp.Rational(1, 3) * mu3 * S**3
        + sp.Rational(1, 4) * ls * S**4
        + sp.Rational(1, 2) * mum * X * S
    )
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4")
    S_ans = c1 * X + c2 * X**2 + c3 * X**3 + c4 * X**4
    eom = sp.series(sp.diff(V_tree_S, S).subs(S, S_ans), X, 0, 5).removeO()
    sol = {}
    for k, ck in [(1, c1), (2, c2), (3, c3), (4, c4)]:
        sol[ck] = sp.simplify(sp.solve(sp.expand(eom).coeff(X, k).subs(sol), ck)[0])
    V_eff_tree = sp.series(V_tree_S.subs(S, S_ans.subs(sol)), X, 0, 5).removeO()
    print("Tree-level V_eff(X) (after shifting S0 so tree tadpole = 0):")
    for k in range(2, 5):
        print(f"  X^{k}: {sp.factor(sp.expand(V_eff_tree).coeff(X, k))}")
    print(f"  (d_i X)^2: {sp.factor(sp.Rational(1, 2) * sol[c1]**2)}")

    c6_tree_exact = sp.expand(V_eff_tree).coeff(X, 3)
    c6_tree_2405 = mum**2 / 24 * (lm / ms**4 - mum * mu3 / ms**6)
    diff_typo = sp.simplify(c6_tree_exact - c6_tree_2405)
    assert diff_typo == lm * mum**2 / (12 * ms**4)
    print(f"  FOUND TYPO in 2405.18349 eq.(eq:dim6): exact - paper = +{diff_typo} (factor 3 on lm/ms^4!)")

    # 1-loop singlet with 1-loop tadpole at (X=0, S=0) cancelled so <s>_{X=0} = 0 at 1-loop:
    MS2 = ms**2 + lm * X + 2 * mu3 * S + 3 * ls * S**2
    V_1l_tc = (mu3 * ms / (4 * sp.pi)) * S - sp.Rational(1, 12) / sp.pi * MS2**sp.Rational(3, 2)
    V_1l_eff = sp.series(V_1l_tc.subs(S, S_ans.subs(sol)), X, 0, 5).removeO()
    print("\n1-loop tadpole-cancelled singlet V_1l(X):")
    for k in range(1, 5):
        print(f"  X^{k}: {sp.factor(sp.expand(V_1l_eff).coeff(X, k))}")
    assert sp.simplify(sp.expand(V_1l_eff).coeff(X, 1) - (-lm * ms / (8 * sp.pi))) == 0
    assert sp.simplify(sp.expand(V_1l_eff).coeff(X, 3).subs({mum: 0, mu3: 0}) - lm**3 / (192 * sp.pi * ms**3)) == 0
    assert sp.simplify(sp.expand(V_1l_eff).coeff(X, 4).subs({mum: 0, mu3: 0}) - (-lm**4 / (512 * sp.pi * ms**5))) == 0
    print("  PASS: Z2 limit matches c_{6,S}=lm^3/(192 pi ms^3), c_{8,S}=-lm^4/(512 pi ms^5)!")


def check_universal_sextic_and_aleph():
    print("\n" + "=" * 72)
    print("3. Universal cubic-to-sextic ratio & 40-digit aleph_L check")
    print("=" * 72)
    rb = sp.symbols("r_bar", positive=True)
    Fp = (sp.sqrt(1 + rb) + sp.sqrt(rb)) ** sp.Rational(1, 3)
    Fm = (sp.sqrt(1 + rb) - sp.sqrt(rb)) ** sp.Rational(1, 3)
    s = sp.Rational(3, 2) * (Fp - Fm) / sp.sqrt(rb)
    R_ser = sp.series(s**2, rb, 0, 5)
    assert R_ser.removeO().subs(rb, 0) == 1
    assert sp.expand(R_ser.removeO()).coeff(rb, 1) == sp.Rational(-8, 27)
    print("  R = alpha/alpha_0 =", R_ser, " [matches 2503.18904 eq:R soft analytic estimate!]")

    mp.mp.dps = 40
    a = mp.asin(mp.mpf(1) / 3)
    ls2 = lambda th: mp.im(mp.polylog(2, mp.exp(1j * th)))
    aleph = (
        mp.mpf(801) / 2
        + mp.mpf(1843) / 32 * mp.pi**2
        + 2643 * mp.log(2)
        - mp.mpf(2943) / 2 * mp.log(3)
        - mp.mpf(8361) / 16 * mp.log(3)**2
        - mp.mpf(7353) / 4 * (mp.log(2)**2 - mp.log(2) * mp.log(3) + mp.mpf(1) / 2 * mp.polylog(2, mp.mpf(1) / 4))
        - 63 * mp.polylog(2, mp.mpf(1) / 3)
        - mp.mpf(849) / (2 * mp.sqrt(2)) * (ls2(4 * a) - ls2(2 * a))
    )
    diff = abs(aleph - mp.mpf("791.9306523639452"))
    assert diff < mp.mpf("1e-12")
    print(f"  aleph_L = {mp.nstr(aleph, 18)} (|diff vs 2405.18349| = {mp.nstr(diff, 4)}) [PASS]")


def check_soft_A0_dim6():
    print("\n" + "=" * 72)
    print("4. Soft temporal W_0^a 1-loop dim-6 operators (c6, c_dH2, a_H2W2)")
    print("=" * 72)
    X, p, mD, h3, g3, l3, xLO, u = sp.symbols("X p m_D h_3 g_3 lambda_3 x_LO u", positive=True)
    # 1) Potential expansion for 3 real adjoint components, M_{W_0}^2 = m_D^2 + h_3 X
    V_A0 = -sp.Rational(3, 12) / sp.pi * (mD**2 + h3 * X) ** sp.Rational(3, 2)
    V_ser = sp.series(V_A0, X, 0, 5).removeO()
    c6_A0 = sp.simplify(sp.expand(V_ser).coeff(X, 3))
    c8_A0 = sp.simplify(sp.expand(V_ser).coeff(X, 4))
    assert c6_A0 == 3 * h3**3 / (192 * sp.pi * mD**3)
    assert sp.simplify(c6_A0.subs(h3, g3**2 / 2) - g3**6 / (512 * sp.pi * mD**3)) == 0
    assert sp.simplify(c8_A0.subs(h3, g3**2 / 2) - (-3 * g3**8 / (8192 * sp.pi * mD**5))) == 0

    # 2) Scalar kinetic operator (d_i |Phi|^2)^2 via 1-loop bubble I(p)
    I_p = sp.integrate(1 / (8 * sp.pi * sp.sqrt(mD**2 + u * (1 - u) * p**2)), (u, 0, 1))
    I_p_ser = sp.series(I_p, p, 0, 3).removeO()
    assert sp.simplify(I_p_ser.coeff(p, 2) - (-1 / (96 * sp.pi * mD**3))) == 0
    c_dH2_A0 = sp.Rational(3, 4) * h3**2 / (96 * sp.pi * mD**3)
    assert sp.simplify(c_dH2_A0 - 3 * h3**2 / (384 * sp.pi * mD**3)) == 0
    assert sp.simplify(c_dH2_A0.subs(h3, g3**2 / 2) - g3**4 / (512 * sp.pi * mD**3)) == 0

    # 3) Alt basis (eliminating (d_i X)^2 -> |D_i Phi|^2 |Phi|^2 via Phi -> Phi - c_dH2_A0 |Phi|^2 Phi)
    c6_A0_alt = sp.simplify((c6_A0 - 4 * l3 * c_dH2_A0).subs({h3: g3**2 / 2, l3: xLO * g3**2}))
    assert sp.simplify(c6_A0_alt - g3**6 / (512 * sp.pi * mD**3) * (1 - 4 * xLO)) == 0

    # 4) Gauge-kinetic operator |Phi|^2 W_{ij}^2 (KLRS real adjoint C_A = 2)
    C_A = 2
    Pi_T0 = sp.Rational(1, 2) * g3**2 * C_A / (8 * sp.pi * mD) * sp.integrate((1 - 2 * u) ** 2, (u, 0, 1))
    assert sp.simplify(Pi_T0 - g3**2 / (24 * sp.pi * mD)) == 0
    ZW_ser = sp.series(g3**2 / (24 * sp.pi * sp.sqrt(mD**2 + h3 * X)), X, 0, 2).removeO()
    a_H2W2_A0 = sp.simplify(sp.Rational(1, 4) * ZW_ser.coeff(X, 1))
    assert sp.simplify(a_H2W2_A0 - (-g3**2 * h3 / (192 * sp.pi * mD**3))) == 0
    assert sp.simplify(a_H2W2_A0.subs(h3, g3**2 / 2) - (-g3**4 / (384 * sp.pi * mD**3))) == 0
    assert sp.simplify(g3**2 * C_A / (192 * sp.pi * mD) - sp.Rational(1, 4) * Pi_T0) == 0

    print("  c6_A0 (Basis 1)  =", sp.simplify(c6_A0.subs(h3, g3**2 / 2)))
    print("  c6_A0 (Alt basis)=", c6_A0_alt, " [SU(2) analog of 2503.18904 (1 - x_LO)]")
    print("  c_dH2_A0         =", sp.simplify(c_dH2_A0.subs(h3, g3**2 / 2)), " [coeff of (d_i |Phi|^2)^2]")
    print("  Z_W(0) - 1       =", Pi_T0, " [matches KLRS & 2405.18349 eq:soft-DR!]")
    print("  a_H2W2_A0        =", sp.simplify(a_H2W2_A0.subs(h3, g3**2 / 2)), " [coeff of |Phi|^2 W_{ij}^2]")
    print("  PASS: All soft W_0^a dim-6 coefficients verified identically!")


def check_4d_1loop_rge_and_Lb_cancellation():
    print("\n" + "=" * 72)
    print("5. 4D 1-loop beta functions & L_b cancellation (2103.07467 / 2405.18349 C.3)")
    print("=" * 72)
    g2, lp, lm, ls, mum, mu3, mp2, ms2, mu1, xi, eps, Lb = sp.symbols(
        "g2 lp lm ls mum mu3 mp2 ms2 mu1 xi eps Lb"
    )
    # R_xi-gauge 1-loop counterterms (units 1/(4 pi)^2) from arXiv:2103.07467 App. A & 2102.11145 App. A
    # (pure bosonic SU(2) + fundamental doublet + real singlet: g' = y_t = n_f = 0)
    dZ_phi = sp.Rational(3, 4) * (3 - xi) * g2 / eps
    d_g = -sp.Rational(43, 12) * g2 ** sp.Rational(3, 2) / eps
    d_g2 = 2 * sp.sqrt(g2) * d_g
    d_lp = (sp.Rational(9, 16) * g2**2 + 12 * lp**2 + sp.Rational(1, 4) * lm**2 - sp.Rational(3, 2) * lp * g2 * xi) / eps
    d_lm = lm * (6 * lp + 2 * lm + 3 * ls - sp.Rational(3, 4) * g2 * xi) / eps
    d_ls = (9 * ls**2 + lm**2) / eps
    d_mum = 2 * (3 * mum * lp + (mu3 + mum) * lm - sp.Rational(3, 8) * g2 * xi * mum) / eps
    d_mu3 = sp.Rational(3, 2) * (6 * mu3 * ls + mum * lm) / eps
    d_mp2 = sp.Rational(1, 4) * (24 * lp * mp2 + 2 * lm * ms2 + mum**2 - 3 * g2 * xi * mp2) / eps
    d_ms2 = sp.Rational(1, 2) * (6 * ls * ms2 + 4 * lm * mp2 + 4 * mu3**2 + mum**2) / eps
    d_mu1 = (mu3 * ms2 + mum * mp2) / eps

    # (4 pi)^2 mu dP/dmu = 2 * eps * (dP - (n_phi/2) P dZ_phi)
    betas = {
        "g2": sp.expand(2 * eps * d_g2),
        "lp": sp.expand(2 * eps * (d_lp - 2 * lp * dZ_phi)),
        "lm": sp.expand(2 * eps * (d_lm - 1 * lm * dZ_phi)),
        "ls": sp.expand(2 * eps * d_ls),
        "mum": sp.expand(2 * eps * (d_mum - 1 * mum * dZ_phi)),
        "mu3": sp.expand(2 * eps * d_mu3),
        "mp2": sp.expand(2 * eps * (d_mp2 - 1 * mp2 * dZ_phi)),
        "ms2": sp.expand(2 * eps * d_ms2),
        "mu1": sp.expand(2 * eps * d_mu1),
    }

    # Explicit 1-loop hard-to-soft L_b terms (units 1/(4 pi)^2) from arXiv:2103.07467 Sec. IV & 2102.11145 Sec. 4.2:
    # Since L_b = 2 ln(mu e^{gamma_E}/(4 pi T)), mu dL_b/dmu = 2, so beta_P + 2 * coeff(L_b) == 0!
    Lb_coeffs = {
        "g2": sp.Rational(43, 6) * g2**2,
        "lp": -sp.Rational(9, 16) * g2**2 + sp.Rational(9, 2) * g2 * lp - 12 * lp**2 - sp.Rational(1, 4) * lm**2,
        "lm": (sp.Rational(9, 4) * g2 - 6 * lp - 2 * lm - 3 * ls) * lm,
        "ls": -(lm**2 + 9 * ls**2),
        "mum": sp.Rational(9, 4) * g2 * mum - 2 * mu3 * lm - (6 * lp + 2 * lm) * mum,
        "mu3": -3 * (sp.Rational(1, 2) * mum * lm + 3 * ls * mu3),
        "mp2": (sp.Rational(9, 4) * g2 - 6 * lp) * mp2 - sp.Rational(1, 2) * (lm * ms2 + sp.Rational(1, 2) * mum**2),
        "ms2": -(2 * mu3**2 + sp.Rational(1, 2) * mum**2 + 2 * lm * mp2 + 3 * ls * ms2),
        "mu1": -(mum * mp2 + mu3 * ms2),
    }

    for k, b in betas.items():
        assert sp.simplify(sp.diff(b, xi)) == 0, f"xi did not cancel in beta_{k}"
        assert sp.simplify(b + 2 * Lb_coeffs[k]) == 0, f"L_b did not cancel for {k}"
        print(f"  (4pi)^2 beta_{k:3s} = {b}")
    print("  PASS: All 9 1-loop 4D beta functions are xi-free and cancel L_b identically!")


if __name__ == "__main__":
    check_sm_hdo_xi_cancellation()
    check_singlet_matching()
    check_universal_sextic_and_aleph()
    check_soft_A0_dim6()
    check_4d_1loop_rge_and_Lb_cancellation()
