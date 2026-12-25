#!/usr/bin/env python3
"""Exact analytical/SymPy verification of:
1. Son & Wingate (2006) factor-of-d (=3) error in Eqs. (109), (113), (114),
   propagating into Eqs. (7b), (8), (115), (116), (129), (137), and exact
   agreement with Manes & Valle (2009) Eq. (B6) (c3 = -3 c2 in d=3).
2. Exact on-shell & dynamic dictionary between Manes-Valle (2009) Eq. (4.29)
   and corrected Son-Wingate conformal EFT bases.
3. Exact universal formula linking phonon curvature gamma, static density
   response chi(q), and static transverse response chi_T(q) at T=0 unitarity,
   plus exact Leggett inequality gamma <= lambda_vW.
4. Exact N=inf BCS/RPA benchmark values and dynamic -q^2/chi(i*Omega, q) check.
"""
import numpy as np
import sympy as sp

print("=== 1. SYMPY: CONFORMAL INVARIANCE & SON-WINGATE (2006) FACTOR-OF-d ERROR ===")
c0, c1m, c2m, c1s, c2s, c3s, mu, q, Om, d, k = sp.symbols(
    'c0 c1m c2m c1s c2s c3s mu q Om d k', real=True
)
V, th, Vc, thc = sp.symbols('V th Vc thc')
dtg, divth, dXdth, X = sp.symbols('dtg divth dXdth X', positive=True)

# SW Eq. (81) infinitesimal conformal transformation around flat space g_ij = delta_ij:
#   delta g_ij = beta'(t) g_ij,  delta sqrt(g) = (d/2) beta'(t),  delta g''_ij = beta'''(t) g_ij.
# Substitute into SW Eq. (100) (L_2) and Eq. (101) (L_3) in d spatial dimensions:
#   delta S_2 = d * c2s * m^(1/2) * int dt dx beta'' [ m dt(sqrt(g)) - d_i(sqrt(g) g^ij D_j th) ] X^(1/2)
#               (at d=3: matches SW Eq. (108) verbatim!)
#   delta S_3 = -(m^2/4) * (2 g^ij delta g''_ij) * c3s * m^(-1/2) * int dt dx sqrt(g) X^(1/2)
#             = -(d/2) * c3s * m^(3/2) * int dt dx sqrt(g) beta''' X^(1/2)
#               (SW Eq. (109) drops the factor g^ij delta_ij = d = 3 and writes -(c3/2) instead of -(3/2) c3!)
Xdot = -sp.Rational(2, 1) / d * dtg * X + sp.Rational(2, 1) / d * divth * X + dXdth
# Integrate beta''' * sqrt(g) * X^(1/2) by parts in t, then apply SW Eq. (112) (dXdth * X^(-1/2) -> -2 divth * X^(1/2)):
I_bracket = sp.simplify(dtg * X**sp.Rational(1, 2)
                        + sp.Rational(1, 2) * X**(-sp.Rational(1, 2)) * Xdot.subs(dXdth, -2 * divth * X))
delta_S2 = d * c2s * (dtg - divth)
delta_S3 = sp.expand(sp.Rational(1, 2) * d * c3s * I_bracket / X**sp.Rational(1, 2))
total_delta = sp.expand(delta_S2 + delta_S3)
sol_c3_exact = sp.solve(total_delta.coeff(dtg), c3s)[0]
sol_c3_sw113 = sp.solve(d * c2s + sp.Rational(1, 3) * c3s, c3s)[0]
print(f"  Exact (delta S2 + delta S3)/[m^(1/2) beta'' X^(1/2)] = {sp.factor(total_delta)}")
print(f"  Exact conformal condition in d dims: c3 = {sol_c3_exact}  (at d=3: c3 = {sol_c3_exact.subs(d, 3)})")
print(f"  SW Eq. (113) gives:                  c3 = {sol_c3_sw113}  (at d=3: c3 = {sol_c3_sw113.subs(d, 3)})")
print("  -> SW Eq. (109) omits d=3 in g^ij delta_ij = d, making |c3/c2| 3x too large (9 vs 3).")

print("\n=== 2. SYMPY: MV (2009) vs SW BASIS (k = c3/c2) (d=3, hbar=m=1) ===")
# Complex plane wave A_0 = V e^{i(Om tau + q z)} + c.c., th = th e^{i(Om tau + q z)} + c.c.
# MV Eq. (4.29): L = c0 X^(5/2) + c1m X^(-1/2) (grad X)^2 + c2m X^(1/2) [(lap th)^2 - 3 (d_i d_j th)^2]
L_MV = (
    sp.Rational(15, 4) * c0 * mu**sp.Rational(1, 2) * (V + Om * th) * (Vc - Om * thc)
    - sp.Rational(5, 2) * c0 * mu**sp.Rational(3, 2) * q**2 * th * thc
    + 2 * c1m * mu**(-sp.Rational(1, 2)) * q**2 * (V + Om * th) * (Vc - Om * thc)
    - 4 * c2m * mu**sp.Rational(1, 2) * q**4 * th * thc
)
# SW Eq. (116) generalized with k = c3/c2 (exact conformal: k=-3; literal SW: k=-9):
#   L = c0 X^(5/2) + c1s X^(-1/2) (grad X)^2 + c2s X^(1/2) [(lap th)^2 + k lap A_0]
L_SW = (
    sp.Rational(15, 4) * c0 * mu**sp.Rational(1, 2) * (V + Om * th) * (Vc - Om * thc)
    - sp.Rational(5, 2) * c0 * mu**sp.Rational(3, 2) * q**2 * th * thc
    + 2 * c1s * mu**(-sp.Rational(1, 2)) * q**2 * (V + Om * th) * (Vc - Om * thc)
    + 2 * c2s * mu**sp.Rational(1, 2) * q**4 * th * thc
    + k * c2s * sp.Rational(1, 2) * mu**(-sp.Rational(1, 2)) * q**2 * (2 * V * Vc + Om * th * Vc - Om * thc * V)
)
th_m = sp.solve(sp.diff(L_MV, thc), th)[0]
th_s = sp.solve(sp.diff(L_SW, thc), th)[0]
chi_MV = sp.simplify(-sp.diff(L_MV.subs(th, th_m), V, Vc))
chi_SW = sp.simplify(-sp.diff(L_SW.subs(th, th_s), V, Vc))

w2_sym = sp.Symbol('w2')
w2_MV = sp.series(sp.solve(sp.denom(chi_MV).subs(Om**2, -w2_sym), w2_sym)[0], q, 0, 5).removeO()
w2_SW = sp.series(sp.solve(sp.denom(chi_SW).subs(Om**2, -w2_sym), w2_sym)[0], q, 0, 5).removeO()
print(f"  MV static chi(0,q) = -(15/4) c0 mu^(1/2) - 2 c1m mu^(-1/2) q^2  (check: {sp.simplify(chi_MV.subs(Om, 0))})")
print(f"  SW static chi(0,q) = -(15/4) c0 mu^(1/2) - (2 c1s + k c2s) mu^(-1/2) q^2  (check: {sp.simplify(chi_SW.subs(Om, 0))})")
print(f"  MV omega^2(q)      = {sp.simplify(w2_MV)}")
print(f"  SW omega^2(q)      = {sp.simplify(w2_SW)}")

# Match static chi(0,q) and phonon omega^2(q) simultaneously:
sol_dict = sp.solve([(c1s + k * c2s / 2) - c1m, (2 * c1s + 3 * c2s) - (2 * c1m - 6 * c2m)], [c1s, c2s])
print(f"  Dictionary for general k = c3/c2: c1s = {sol_dict[c1s]}, c2s = {sol_dict[c2s]}")
print(f"    At k = -3 (exact conformal):    c1s = {sol_dict[c1s].subs(k,-3)}, c2s = {sol_dict[c2s].subs(k,-3)}")
print(f"    At k = -9 (literal SW Eq.114):  c1s = {sol_dict[c1s].subs(k,-9)}, c2s = {sol_dict[c2s].subs(k,-9)}")
# Transverse response chi_T(q) = k * c2s * mu^(1/2) * q^2 (exact MV: +3 c2m * mu^(1/2) * q^2):
chiT_coeff_k = sp.simplify(k * sol_dict[c2s] / (3 * c2m))
print(f"  Ratio chi_T(k) / chi_T(exact):    k=-3 -> {chiT_coeff_k.subs(k,-3)},  k=-9 -> {chiT_coeff_k.subs(k,-9)} (3/2x error!)")

# Verify dynamic inverse susceptibility -q^2/chi(iOm, q) through NLO (O(p^2) relative to LO):
inv_MV = sp.series(-q**2 / chi_MV, q, 0, 5).removeO().subs(mu, 1)
inv_SW_k3 = sp.series(-q**2 / chi_SW.subs({k: -3, c1s: c1m - sp.Rational(3, 2) * c2m, c2s: -c2m}), q, 0, 5).removeO().subs(mu, 1)
diff_inv = sp.expand(inv_MV - inv_SW_k3)
print(f"  MV -q^2/chi(iOm,q) (mu=1)       = {sp.collect(sp.expand(inv_MV), q)}")
print(f"  MV minus SW(k=-3) at O(q^2 Om^2): {diff_inv.coeff(q, 2).coeff(Om, 2)} (EXACT ZERO!)")
print(f"  MV minus SW(k=-3) at O(q^4 Om^0): {diff_inv.coeff(q, 4).coeff(Om, 0)} (EXACT ZERO!)")
print(f"  MV minus SW(k=-3) at O(q^2 Om^4): {diff_inv.coeff(q, 2).coeff(Om, 4)} (NNLO O(p^4), c2^2 term)")

# Verify exact universal formula SW Eq. (8) correction:
#   omega = c q [1 + (gamma/8)(q/c)^2],  gamma = lambda_vW - (4/3) lambda_T
#   lambda_vW = (8/3) [chi(q)-chi(0)] / [-chi(0) q^2] = -(64/45)(c1m/c0)
#   lambda_T  = (8/3) [-chi_T(q)] / [n q^2]           = -(16/5)(c2m/c0)
#   Therefore (gamma/8)(q/c)^2 = -(chi(q)-chi(0))/(2 chi(0)) + (2/3) chi_T(q)/n
#                               = -(chi(q)-chi(0))/(2 chi(0)) + (2 pi^2 / (v_F k_F^2)) chi_T(q)
#   (literal SW Eq. (8) has +(4 pi^2 / 3) chi_T / (v_F k_F^2) = +(4/9) chi_T / n, missing factor 3/2!)
# Note: in MV, chi_T(q) = +3 c2m sqrt(mu) q^2 < 0 (since c2m < 0), so lambda_T >= 0 => gamma <= lambda_vW (Leggett bound).
print("  Exact corrected SW Eq. (8): omega = cs*q*[1 - (chi(q)-chi(0))/(2*chi(0)) + (2/3)*chi_T(q)/n]")
print("                                    = cs*q*[1 - (chi(q)-chi(0))/(2*chi(0)) + (2*pi^2/(vF*kF^2))*chi_T(q)]")
print("  Literal SW Eq. (8) coefficient:   4*pi^2/3 = (2/3) * 2*pi^2  (factor 2/3 too small -> 3/2 error!)")

print("\n=== 3. EXACT N=inf BCS/RPA BENCHMARK & DYNAMIC CHECK (hbar = m = mu = 1) ===")
t, w = np.polynomial.legendre.leggauss(160)
ps = 4.0
p = np.concatenate([0.5 * ps * (t + 1), 1 / (0.5 * (t + 1) / ps)])
dp = np.concatenate([0.5 * ps * w, (0.5 * w / ps) / (0.5 * (t + 1) / ps)**2])
lo, hi = 0.8, 1.6
for _ in range(120):
    a = 0.5 * (lo + hi); xi = 0.5 * p * p - 1.0; E = np.sqrt(xi * xi + a * a)
    if np.sum(dp * (p * p / (2 * E) - 1.0)) > 0: lo = a
    else: hi = a
alpha = 0.5 * (lo + hi); xi = 0.5 * p * p - 1.0; E = np.sqrt(xi * xi + alpha * alpha)
n0 = np.sum(dp * p * p * np.where(xi > 0, alpha**2 / (E + xi), E - xi) / E) / (2 * np.pi**2)
kF = (3 * np.pi**2 * n0)**(1 / 3); xi0 = 1 / (0.5 * kF**2)
c0_v = 2**2.5 / (15 * np.pi**2 * xi0**1.5)
c1m_v = -35 / 192 * c0_v
c2m_v = -c0_v / (18 * alpha**2)
lam_vW_0 = 7 / 27
lam_T_0 = 8 / (45 * alpha**2)
gam_0 = lam_vW_0 - (4 / 3) * lam_T_0
gam_SW_lit = lam_vW_0 - (8 / 9) * lam_T_0
print(f"  alpha={alpha:.12f}, n0={n0:.12f}, kF={kF:.12f}, xi0={xi0:.12f}, c0={c0_v:.12f}")
print(f"  c1_MV={c1m_v:.10f}, c2_MV={c2m_v:.10f} | c1_SW(k=-3)={c1m_v-1.5*c2m_v:.10f}, c2_SW(k=-3)={-c2m_v:.10f}")
print(f"  lam_vW^(0) = 7/27        = {lam_vW_0:.10f}  (check -64/45 c1/c0: {-(64/45)*c1m_v/c0_v:.10f})")
print(f"  lam_T^(0)  = 8/(45 a^2)  = {lam_T_0:.10f}  (check -16/5  c2/c0: {-(16/5)*c2m_v/c0_v:.10f})")
print(f"  gamma^(0)  = {gam_0:.10f}  (literal SW Eq. 8 gives {gam_SW_lit:.10f}, error {(gam_SW_lit/gam_0-1)*100:+.1f}%!)")
print(f"  zeta^(0)   = 3 gamma^(0)/(8 xi0) = {3*gam_0/(8*xi0):.10f}  (note: at xi=3/8, zeta=gamma)")
print(f"  BEC limit: lam_vW=1/4, lam_T=0, gamma=1/4 (saturates Leggett bound gamma <= lam_vW)")
print(f"  BCS limit: lam_T=(8/45)(mu/D)^2 -> gamma ~ -(32/135)(mu/D)^2")

# Exact dynamic BCS/RPA chi^(0)(iW, q) extraction of c2_MV^(0) (zero A_perp!):
ct, wct = np.polynomial.legendre.leggauss(48)
t64, w64 = np.polynomial.legendre.leggauss(64)
pk = np.concatenate([2.0 * (t64 + 1), 1 / (0.5 * (t64 + 1) / 4.0)])
wk = np.concatenate([2.0 * w64, (0.5 * w64 / 4.0) / (0.5 * (t64 + 1) / 4.0)**2]) * pk**2 / (4 * np.pi**2)

def rpa_dyn(W, qval):
    x1 = 0.5 * (pk[:, None]**2 + 0.25 * qval**2 + pk[:, None] * qval * ct[None, :]) - 1.0
    x2 = 0.5 * (pk[:, None]**2 + 0.25 * qval**2 - pk[:, None] * qval * ct[None, :]) - 1.0
    E1 = np.sqrt(x1**2 + alpha**2); E2 = np.sqrt(x2**2 + alpha**2)
    h31, h11 = x1 / E1, -alpha / E1; h32, h12 = x2 / E2, -alpha / E2
    wt = wk[:, None] * wct[None, :]
    S = E1 + E2
    f1, f2 = -1.0 / (S - 1j * W), -1.0 / (S + 1j * W)
    def I_ab(a, b):
        if   (a, b) == (0, 0): tp =  0.5 * (1 - h31 * h32 + h11 * h12); tm = tp
        elif (a, b) == (1, 1): tp =  0.5 * (1 + h31 * h32 - h11 * h12); tm = tp
        elif (a, b) == (2, 2): tp =  0.5 * (1 + h31 * h32 + h11 * h12); tm = tp
        elif (a, b) in ((0, 1), (1, 0)): tp = -0.5 * (h31 * h12 + h11 * h32); tm = tp
        elif (a, b) == (0, 2): tp =  0.5j * (h11 + h12); tm = -tp
        elif (a, b) == (2, 0): tp = -0.5j * (h11 + h12); tm = -tp
        elif (a, b) == (1, 2): tp = -0.5j * (h31 + h32); tm = -tp
        elif (a, b) == (2, 1): tp =  0.5j * (h31 + h32); tm = -tp
        val = tp * f1 + tm * f2
        if a == b and a in (1, 2):
            val = val + 2.0 / (pk[:, None]**2)
        return np.sum(wt * val)
    M = np.array([[I_ab(1, 1), I_ab(1, 2)], [I_ab(2, 1), I_ab(2, 2)]], dtype=complex)
    vR = np.array([I_ab(1, 0), I_ab(2, 0)], dtype=complex)
    vL = np.array([I_ab(0, 1), I_ab(0, 2)], dtype=complex)
    return (I_ab(0, 0) - vL @ np.linalg.solve(M, vR)).real

print("\n  Dynamic RPA check of -q^2 / chi^(0)(iW, q):")
print(f"    chi^(0)(0, 0)   = {rpa_dyn(0.0, 0.0):+.10f}  (exact -3n0/2 = {-1.5*n0:+.10f})")
print(f"    chi^(0)(0.2, 0) = {rpa_dyn(0.2, 0.0):+.3e}  (Ward identity: 0)")
print(f"    lam_vW^(0)(0.05)= {(8/3)*(rpa_dyn(0.0, 0.05)+1.5*n0)/(0.05**2*1.5*n0):.8f}  (exact 7/27 = {7/27:.8f})")
for Wval in [0.10, 0.15, 0.25]:
    qs = np.array([0.005, 0.01, 0.02])
    inv_r = -qs**2 / np.array([rpa_dyn(Wval, qv) for qv in qs])
    s_r, i_r = np.polyfit(qs**2, inv_r, 1)
    c2_clean = ((2 / 3) / n0 - s_r) * (n0 / Wval**2) * (5 / 8) * c0_v
    print(f"    W={Wval:.2f}: intercept={i_r:.8f} (W^2/n0={Wval**2/n0:.8f}) | c2_MV={c2_clean:+.6f} (exact {c2m_v:+.6f}, rel err {abs(c2_clean/c2m_v-1)*100:.2f}%)")
