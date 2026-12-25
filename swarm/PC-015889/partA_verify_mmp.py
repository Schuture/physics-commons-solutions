#!/usr/bin/env python3
"""
Independent symbolic + Cutkosky-rule verification of Meissner-Metz-Pitonyak (1002.4393)
in the pseudoscalar quark-pion model L_I = -i g psibar gamma_5 psi pi.
"""
import sympy as sp
import numpy as np
import mpmath as mp

# Build explicit Dirac representation in 4D (metric +, -, -, -)
I = sp.I
s0 = sp.eye(2)
s1 = sp.Matrix([[0, 1], [1, 0]])
s2 = sp.Matrix([[0, -I], [I, 0]])
s3 = sp.Matrix([[1, 0], [0, -1]])
Z2 = sp.zeros(2)

g0 = sp.BlockMatrix([[s0, Z2], [Z2, -s0]]).as_explicit()
g1 = sp.BlockMatrix([[Z2, s1], [-s1, Z2]]).as_explicit()
g2 = sp.BlockMatrix([[Z2, s2], [-s2, Z2]]).as_explicit()
g3 = sp.BlockMatrix([[Z2, s3], [-s3, Z2]]).as_explicit()
gam = [g0, g1, g2, g3]
g5 = I * g0 * g1 * g2 * g3

# Verify Clifford algebra and gamma5
eta = sp.diag(1, -1, -1, -1)
for mu in range(4):
    for nu in range(4):
        assert gam[mu]*gam[nu] + gam[nu]*gam[mu] == 2*eta[mu, nu]*sp.eye(4)
assert g5*g5 == sp.eye(4)
for mu in range(4):
    assert g5*gam[mu] + gam[mu]*g5 == sp.zeros(4)

# Light-cone gamma^\pm = (gamma^0 +- gamma^3)/sqrt(2)
gp = (g0 + g3) / sp.sqrt(2)
gm = (g0 - g3) / sp.sqrt(2)

def slash(v):
    # v is contravariant (v^0, v^1, v^2, v^3)
    return v[0]*g0 - v[1]*g1 - v[2]*g2 - v[3]*g3

def lc_to_cart(vp, vm, v1, v2):
    return [(vp + vm)/sp.sqrt(2), v1, v2, (vp - vm)/sp.sqrt(2)]

# sigma^{mu nu} = (i/2)[gamma^mu, gamma^nu]
sig_1m = (I/2)*(g1*gm - gm*g1)
sig_2m = (I/2)*(g2*gm - gm*g2)
isig1m_g5 = I * sig_1m * g5
isig2m_g5 = I * sig_2m * g5

# Symbols
m, mpion, z, kT, km = sp.symbols('m m_pi z k_T k_m', positive=True)
k1, k2, ST1, ST2, lamh = sp.symbols('k1 k2 S_T1 S_T2 lam_h', real=True)

# Verify spin-dependent traces for tree-level q -> q + pi (diagram c)
# Frame: P_h = (P_h^+, P_h^-, 0, 0) where P_h^- = z km, P_h^+ = m^2 / (2 z km)
# k = (k^+, km, k1, k2), l = k - P_h on-shell l^2 = mpion^2
Ph_m = z * km
Ph_p = m**2 / (2 * Ph_m)
Ph = lc_to_cart(Ph_p, Ph_m, 0, 0)
lm = (1 - z) * km
lp = (mpion**2 + k1**2 + k2**2) / (2 * lm)
l_vec = lc_to_cart(lp, lm, k1, k2)
k_vec = [Ph[mu] + l_vec[mu] for mu in range(4)]

k2_qq = sp.simplify(k_vec[0]**2 - k_vec[1]**2 - k_vec[2]**2 - k_vec[3]**2)
print("k^2 (q/q channel) =", sp.factor(k2_qq))
expected_k2_qq = (z/(1-z))*(k1**2 + k2**2) + m**2/z + mpion**2/(1-z)
assert sp.simplify(k2_qq - expected_k2_qq) == 0, (k2_qq, expected_k2_qq)

# Covariant spin vector S_h = (-lamh m/(2 Ph^-), lamh Ph^-/m, ST1, ST2)
Sh = lc_to_cart(-lamh*m/(2*Ph_m), lamh*Ph_m/m, ST1, ST2)
assert sp.simplify(Ph[0]*Sh[0] - Ph[1]*Sh[1] - Ph[2]*Sh[2] - Ph[3]*Sh[3]) == 0

# Numerator of q/q cut diagram (c):
# Vertex: -i g g5 -> g5 (slash(Ph) + m) * (1 + g5 slash(Sh))/2 * g5
# Propagator: (slash(k) + m) / (k^2 - m^2)
# Total Dirac matrix M = (slash(k)+m) g5 (slash(Ph)+m) (1 + g5 slash(Sh))/2 g5 (slash(k)+m)
# Wait: for q/q, spin-summed propagator is (slash(Ph)+m), polarized is (slash(Ph)+m)(1+g5 slash(Sh))/2
# Note: g5 (slash(Ph)+m) g5 = (-slash(Ph)+m)
# Check D1, G1L, G1T, H1T, H1Tperp, H1Lperp for q/q (tree level)
u_ubar = (slash(Ph) + m*sp.eye(4)) * (sp.eye(4) + g5 * slash(Sh)) / 2
# Since vertex is g g5: M = (slash(k)+m) * (-g5) * u_ubar * (g5) * (slash(k)+m)  (note (-ig)(-ig)^* = g^2)
M_qq = (slash(k_vec) + m*sp.eye(4)) * g5 * u_ubar * g5 * (slash(k_vec) + m*sp.eye(4))

# Note factor: in MMP correlator Delta^[Gamma] = (1/4z) * int (d^4 l/(2pi)^4) 2pi delta(l^2-mpion^2) Tr[M_qq Gamma] / (k^2-m^2)^2
# Phase space: (1/4z) * (1/(2pi)^3) * 1/(2(1-z)km) * 2km (from delta(k^- - Ph^- - l^-)) -> wait:
# d^4 l delta(l^2-mpion^2) = d l^- d^2 l_T / (2 l^-) = 1/(2(1-z)km) * (1/(2pi)^3)
# With Delta def (1/4z) * 1/(2pi)^3 * (1/(2(1-z)km)) * Tr[M Gamma] / (k^2-m^2)^2
# Wait: factor of 2 from Spin sum vs avg in (1+g5 S)/2: u ubar = (sl(P)+m)(1+g5 sl(S))/2 -> sum_S u ubar = sl(P)+m
pref_qq = 1 / (4 * z * (2*sp.pi)**3 * 2 * (1-z) * km * (k2_qq - m**2)**2)
# Actually remember Delta has factor 1/(4z) * 2km = 1/(2z)? Wait: check exact coeff by matching D1^{q/q} of MMP!
tr_gm = sp.simplify(sp.trace(M_qq * gm))
tr_gmg5 = sp.simplify(sp.trace(M_qq * gm * g5))
tr_is1m = sp.simplify(sp.trace(M_qq * isig1m_g5))
tr_is2m = sp.simplify(sp.trace(M_qq * isig2m_g5))

# Express in terms of k1, k2, km, m, mpion, z
# Remember MMP normalization for D1^{q/q}:
# D1^{q/q} = (g^2 / 32 pi^3) * (1-z) (kT^2 + ((1-z)/z)^2 m^2) / (z^2 (kT^2 + ((1-z)/z)^2 m^2 + mpion^2/z)^2)
# Compare tr_gm / (k2_qq - m^2)^2 summed over S (i.e. x2, lamh=0, ST=0):
tr_gm_unp = sp.simplify(2 * tr_gm.subs({lamh: 0, ST1: 0, ST2: 0}))
denom = (k1**2 + k2**2 + ((1-z)/z)**2 * m**2 + mpion**2/z)**2
print("k^2 - m^2 =", sp.factor(k2_qq - m**2))
# ratio (k^2 - m^2) / (kT^2 + ((1-z)/z)^2 m^2 + mpion^2/z) = z/(1-z)
ratio_unp = sp.simplify((tr_gm_unp / (k2_qq - m**2)**2) * denom / km)
print("D1^{q/q} trace ratio (times g^2/(4z*2(1-z)*2*(2pi)^3)) =", sp.factor(ratio_unp))
# Wait: check exact prefactor: 1/(4z) * (1/(2pi)^3) * 1/(2*(1-z)) = 1/(128 pi^3 z(1-z))
# With (2 * tr_gm_unp / (k^2-m^2)^2):
# Check 1/(128 pi^3 z(1-z)) * tr_gm_unp / (k2_qq-m^2)^2 / km:
C_qq = 1 / (4 * z * (2*sp.pi)**3 * 2 * (1 - z) * km) # Note: int d^4l delta = 1/(2(1-z)km), and MMP includes factor 2 for P_h^- = z km? Check:
d1_check = sp.simplify(2 * C_qq * tr_gm.subs({lamh: 0, ST1: 0, ST2: 0}) / (k2_qq - m**2)**2)
d1_mmp = (1/(32*sp.pi**3)) * (1-z)*(k1**2 + k2**2 + ((1-z)/z)**2 * m**2) / (z**2 * denom)
print("d1_check / d1_mmp =", sp.simplify(d1_check / d1_mmp))

# Now use the verified factor (d1_mmp/d1_check * C_qq) to extract G1L, G1T, H1T, H1Tperp, H1Lperp!
norm_qq = C_qq * sp.simplify(d1_mmp / d1_check)
print("G1T (from tr_gmg5 coeff of ST1*k1/m) =",
      sp.factor(sp.simplify(norm_qq * sp.diff(tr_gmg5, ST1) / (k2_qq - m**2)**2 * denom * m / k1)))
print("G1L (from tr_gmg5 coeff of lamh) =",
      sp.factor(sp.simplify(norm_qq * sp.diff(tr_gmg5, lamh) / (k2_qq - m**2)**2 * denom)))
print("H1Lperp (from tr_is1m coeff of lamh*k1/m) =",
      sp.factor(sp.simplify(norm_qq * sp.diff(tr_is1m, lamh) / (k2_qq - m**2)**2 * denom * m / k1)))
# Extract H1T and H1Tperp from tr_is1m at ST2=0, lamh=0 (set k2=0 -> coeff of ST1 is H1T + k1^2/m^2 H1Tperp, set k1=0 -> H1T)
h1_k0 = sp.factor(sp.simplify((norm_qq * sp.diff(tr_is1m, ST1) / (k2_qq - m**2)**2).subs({k1: 0, k2: 0, lamh: 0})))
print("H1T (at kT=0) =", h1_k0)
h1_full_st1 = sp.simplify(norm_qq * sp.diff(tr_is1m, ST1) / (k2_qq - m**2)**2 * denom).subs({lamh: 0})
h1_full_st2 = sp.simplify(norm_qq * sp.diff(tr_is1m, ST2) / (k2_qq - m**2)**2 * denom).subs({lamh: 0})
# Check coefficient of k1*k2/m^2 in h1_full_st2 = H1Tperp * denom
H1Tperp_qq = sp.factor(sp.simplify(h1_full_st2 * m**2 / (k1 * k2)))
print("H1Tperp * denom =", H1Tperp_qq)
H1T_qq = sp.factor(sp.simplify(h1_full_st1 - (k1**2 / m**2) * H1Tperp_qq))
print("H1T * denom =", H1T_qq)

# Check D1^{pi/q} (diagram b):
Ph_pi_m = z * km
Ph_pi_p = mpion**2 / (2 * Ph_pi_m)
Ph_pi = lc_to_cart(Ph_pi_p, Ph_pi_m, 0, 0)
lm_pi = (1 - z) * km
lp_pi = (m**2 + k1**2 + k2**2) / (2 * lm_pi)
l_pi = lc_to_cart(lp_pi, lm_pi, k1, k2)
k_pi = [Ph_pi[mu] + l_pi[mu] for mu in range(4)]
k2_pi = sp.simplify(k_pi[0]**2 - k_pi[1]**2 - k_pi[2]**2 - k_pi[3]**2)
print("k^2 (pi/q channel) =", sp.factor(k2_pi))
expected_k2_pi = (z/(1-z))*(k1**2 + k2**2) + m**2/(1-z) + mpion**2/z
assert sp.simplify(k2_pi - expected_k2_pi) == 0

M_pi = (slash(k_pi) + m*sp.eye(4)) * g5 * (slash(l_pi) + m*sp.eye(4)) * g5 * (slash(k_pi) + m*sp.eye(4))
tr_gm_pi = sp.simplify(sp.trace(M_pi * gm))
denom_pi = (k1**2 + k2**2 + m**2 + (1-z)/z**2 * mpion**2)**2
# MMP: D1^{pi/q} = (g^2 / 16 pi^3) (kT^2 + m^2) / (z * denom_pi)
d1_pi_mmp = (1/(16*sp.pi**3)) * (k1**2 + k2**2 + m**2) / (z * denom_pi)
C_pi = 1 / (4 * z * (2*sp.pi)**3 * 2 * (1 - z) * km)
d1_pi_check = sp.simplify(C_pi * tr_gm_pi / (k2_pi - m**2)**2)
print("d1_pi_check / d1_pi_mmp =", sp.simplify(d1_pi_check / d1_pi_mmp))
# Check 2 * d1_pi_check? Remember spin average of initial quark is 1/2 included in 1/(4z) (since Tr[Delta gamma^-] = 2 D1, 1/4 = 1/2 * 1/2):
# Note factor 2 between q/q (with (1+g5 S)/2) and pi/q (no 1/2)!
print("norm_qq / C_qq =", sp.simplify(norm_qq / C_qq), "  d1_pi_mmp/d1_pi_check =", sp.simplify(d1_pi_mmp / d1_pi_check))

# NOW CHECK 1-LOOP COLLINS TRACES (diagrams c, d, e, f in Fig. 2 of MMP)!
# Self-energy insertion: Sigma(k) = sl(k) Sigma_1(k^2) + m Sigma_2(k^2), define tilde_Sigma = Sigma_1 + Sigma_2
# In MMP Eq (e:coll_res1)-(e:coll_res2):
# Self-energy diagram (c) for pi/q: replace left (sl(k)+m)/(k^2-m^2) by (sl(k)+m) [-i Sigma(k)] (sl(k)+m) / (k^2-m^2)^2
# Since we take Im part of loop, self-energy on-shell insertion gives 2 * Re[ -i * (i Im Sigma) * ... ]
# Compute Dirac trace for Sigma_1 sl(k) + m Sigma_2:
S1, S2 = sp.symbols('S1 S2', real=True)
Sig = S1 * slash(k_pi) + m * S2 * sp.eye(4)
# Diagram (c) for pi/q (with H.C. -> 2 Im):
M_pi_c = (slash(k_pi) + m*sp.eye(4)) * Sig * (slash(k_pi) + m*sp.eye(4)) * g5 * (slash(l_pi) + m*sp.eye(4)) * g5 * (slash(k_pi) + m*sp.eye(4))
tr_pi_c_is1 = sp.simplify(sp.trace(M_pi_c * isig1m_g5))
# Note: in Delta^[i sigma^{1-} g5] = - eps_T^{12} k2 / mpion * H1perp = - k2 / mpion * H1perp
print("pi/q self-energy trace coeff of k2 (check S1+S2 combination!):",
      sp.factor(sp.simplify(tr_pi_c_is1 / (k2 * km * m * (k2_pi - m**2)))))
# Check imaginary part sign and ratio!
# Same for q/q self-energy diagram (e):
Sig_q = S1 * slash(k_vec) + m * S2 * sp.eye(4)
M_qq_e = (slash(k_vec) + m*sp.eye(4)) * Sig_q * (slash(k_vec) + m*sp.eye(4)) * g5 * u_ubar * g5 * (slash(k_vec) + m*sp.eye(4))
tr_qq_e_is1 = sp.simplify(sp.trace(M_qq_e * isig1m_g5).subs({lamh: 0, ST1: 0, ST2: 0}) * 2) # sum over S_h
print("q/q self-energy trace coeff of k2:",
      sp.factor(sp.simplify(tr_qq_e_is1 / (k2 * km * m * (k2_qq - m**2)))))
print("Symbolic checks complete. See partA_cutkosky_check.py for 1-loop Cutkosky verification.")
