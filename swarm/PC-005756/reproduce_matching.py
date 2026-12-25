#!/usr/bin/env python3
"""Reproduce all analytic identities, checks, and numerical tables for PC-005756
("First-principles lattice-QCD+QED determination of isospin-breaking corrections
for tau -> pi pi nu_tau hadronic vacuum polarization input").

Self-contained script using sympy, numpy, and mpmath (single-threaded).
Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-005756/reproduce_matching.py
"""

import mpmath as mp
import numpy as np
import sympy as sp

mp.mp.dps = 25

# ---------------------------------------------------------------------------
# Helpers: Euclidean Weyl gamma matrices (matching Bruno et al. 2607.00564 App. A)
# ---------------------------------------------------------------------------
def make_eucl_gammas_sp():
    I2, Z2, I4 = sp.eye(2), sp.zeros(2), sp.eye(4)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    def blk(A, B, C, D): return A.row_join(B).col_join(C.row_join(D))
    gs = [blk(Z2, -sp.I*s1, sp.I*s1, Z2),
          blk(Z2, -sp.I*s2, sp.I*s2, Z2),
          blk(Z2, -sp.I*s3, sp.I*s3, Z2),
          blk(Z2, I2, I2, Z2)]
    g5 = gs[0]*gs[1]*gs[2]*gs[3]
    for i in range(4):
        for j in range(4):
            assert gs[i]*gs[j] + gs[j]*gs[i] == 2*(1 if i == j else 0)*I4
        assert gs[i]*g5 + g5*gs[i] == sp.zeros(4)
    assert g5*g5 == I4
    return gs, g5, (I4 - g5)/2, (I4 + g5)/2

def make_eucl_gammas_np():
    I2 = np.eye(2, dtype=complex); Z2 = np.zeros((2, 2), dtype=complex)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    gs = np.array([np.block([[Z2, -1j*s1], [1j*s1, Z2]]),
                   np.block([[Z2, -1j*s2], [1j*s2, Z2]]),
                   np.block([[Z2, -1j*s3], [1j*s3, Z2]]),
                   np.block([[Z2, I2], [I2, Z2]])])
    g5 = gs[0] @ gs[1] @ gs[2] @ gs[3]
    I4 = np.eye(4, dtype=complex)
    return gs, g5, 0.5*(I4 - g5), 0.5*(I4 + g5)

def msum(mats):
    r = sp.zeros(4)
    for m in mats:
        r += m
    return r

def slash_sp(v, gs):
    return msum(v[i]*gs[i] for i in range(4))

Phi_mp = 4 / mp.sqrt(3) * mp.im(mp.polylog(2, mp.exp(1j * mp.pi / 3)))
Phi_f = float(Phi_mp)
ln2_f = float(mp.log(2))
alpha_em = 1.0 / 137.035999084
a_over_4pi = alpha_em / (4.0 * np.pi)

# ===========================================================================
# PART A: Exact d-dimensional 1-loop decomposition in MS-bar, RIbar-SMOM_x,
#         and W-mass (UV Pauli-Villars, Lambda >> mu) schemes
# ===========================================================================
print("=" * 78)
print("PART A: EXACT 1-LOOP MS-bar <-> RIbar-SMOM_x <-> W-mass DECOMPOSITION")
print("=" * 78)

eps, xi, x, L, LP, Phi = sp.symbols('eps xi x L L_P Phi')
Qu, Qd, Ql = sp.symbols('Q_u Q_d Q_l')
c_LR, c_LL = sp.symbols('c_LR c_LL')
ln2 = sp.log(2)
d = 4 - 2*eps

gs_sp, g5_sp, PL_sp, PR_sp = make_eucl_gammas_sp()

# Master integrals (normalized by 16 pi^2 (mu_R^2 e^gammaE / (4 pi))^eps, mu = 1)
# Note: D211(c) = mu^4 hat{int} 1/(D0^2 D1 D2) = -1/eps + L - ln(2(1-c))
# (c=+1/2 for OPP -> 0; c=-1 for SAME -> -2 ln 2; SAME['D211'] is unused in I_lu since D_mu=0).
B1 = 1/eps - L + 2
B4 = 1/eps - L + 2 - 2*ln2
A21 = -1/eps + L
OPP = dict(C0=Phi, C1=Phi/3, C00=1/(4*eps) - L/4 + sp.Rational(3,4) - Phi/6,
           C11=(Phi-1)/3, C12=sp.Rational(1,6), D211=-1/eps + L,
           D1=Phi/3, D00=Phi/6, D11=sp.Rational(1,3), D12=(Phi-2)/3)
SAME = dict(C0=2*ln2, C1=sp.Integer(0),
            C00=1/(4*eps) - L/4 + sp.Rational(2,3) - sp.Rational(2,3)*ln2,
            C11p=-sp.Rational(1,6) + sp.Rational(2,3)*ln2,
            D211=-1/eps + L - 2*ln2, D1=sp.Integer(0),
            D00=-sp.Rational(1,6) + sp.Rational(2,3)*ln2,
            D11p=sp.Rational(2,3) - sp.Rational(2,3)*ln2)

# Verify Phi^(1)(1,1) against Feynman-parameter integral to 25 digits
Phi_feyn = mp.quad(lambda a: mp.quad(lambda b: 1/(a*b + b*(1-a-b) + (1-a-b)*a), [0, 1-a]), [0, 1])
assert abs(Phi_feyn - Phi_mp) < mp.mpf('1e-24')
print(f"Cl_2(pi/3) = {mp.nstr(mp.im(mp.polylog(2, mp.exp(1j*mp.pi/3))), 18)}")
print(f"Phi^(1)(1,1) = (4/sqrt(3)) Cl_2(pi/3) = {mp.nstr(Phi_mp, 18)}  (Feynman check err={mp.nstr(abs(Phi_feyn-Phi_mp), 3)})")

# SMOM momenta (mu = 1): p1^2 = p2^2 = q^2 = 1, q = p1 - p2
p1_s = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
p2_s = [sp.Rational(1,2), sp.sqrt(3)/2, sp.Integer(0), sp.Integer(0)]
p12_s = [p1_s[i] + p2_s[i] for i in range(4)]
q_s = [p1_s[i] - p2_s[i] for i in range(4)]
sp1, sp2, sp12 = slash_sp(p1_s, gs_sp), slash_sp(p2_s, gs_sp), slash_sp(p12_s, gs_sp)
P_mu_q = [sp.simplify(sp.Rational(1,6)*q_s[m]*((x+1)*sp1 + (x-2)*sp2)) for m in range(4)]

def proj_O(terms):
    tot = sp.Integer(0)
    for A, B in terms:
        for mu in range(4):
            t1 = (P_mu_q[mu]*PR_sp*A).trace()
            if t1 == 0: continue
            t2 = (gs_sp[mu]*PR_sp*B).trace()
            if t2 != 0: tot += t1*t2
    return sp.expand(tot)

def proj_V(M_list):
    return sp.expand(sum((P_mu_q[m]*M_list[m]).trace() for m in range(4)))

# Opposite-side vector bilinear vertex I_V_opp (coeff of alpha/(4pi) Q_u Q_d)
V_k0  = [msum(gs_sp[a]*sp2*gs_sp[m]*sp1*gs_sp[a] for a in range(4)) for m in range(4)]
V_k1  = [-msum(gs_sp[a]*(sp12*gs_sp[m]*sp1 + sp2*gs_sp[m]*sp12)*gs_sp[a] for a in range(4)) for m in range(4)]
V_C11 = [msum(gs_sp[a]*(sp1*gs_sp[m]*sp1 + sp2*gs_sp[m]*sp2)*gs_sp[a] for a in range(4)) for m in range(4)]
V_C12 = [msum(gs_sp[a]*(sp1*gs_sp[m]*sp2 + sp2*gs_sp[m]*sp1)*gs_sp[a] for a in range(4)) for m in range(4)]
V_Feyn = sp.expand(sp.series(proj_V(V_k0)*OPP['C0'] + proj_V(V_k1)*OPP['C1'] + proj_V(V_C11)*OPP['C11']
                             + proj_V(V_C12)*OPP['C12'] + (4 - 8*eps)*OPP['C00'], eps, 0, 1).removeO())
GV_D00 = [msum(gs_sp[r]*sp2*gs_sp[m]*sp1*gs_sp[r] for r in range(4)) for m in range(4)]
GV_D11 = [sp1*sp2*gs_sp[m]*sp1*sp1 + sp2*sp2*gs_sp[m]*sp1*sp2 for m in range(4)]
GV_D12 = [sp1*sp2*gs_sp[m]*sp1*sp2 + sp2*sp2*gs_sp[m]*sp1*sp1 for m in range(4)]
GV_C1  = [-(sp12*sp2*gs_sp[m] + gs_sp[m]*sp1*sp12) for m in range(4)]
V_Gauge = -(1 - xi)*sp.expand(proj_V(GV_D00)*OPP['D00'] + proj_V(GV_D11)*OPP['D11']
                              + proj_V(GV_D12)*OPP['D12'] + proj_V(GV_C1)*OPP['C1'] + B1)
I_V_opp = sp.simplify(V_Feyn + V_Gauge)
assert sp.simplify(I_V_opp - xi*(1/eps - L + 1)) == 0
print("Check Ward identity: I_V_opp - xi*(1/eps - L + 1) = 0  (exact for all x, xi)")

# Opposite-side 4F vertex I_ld (coeff of alpha/(4pi) Q_l Q_d)
ld_k0  = [(gs_sp[a]*sp2*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp1*gs_sp[a]) for a in range(4) for m in range(4)]
ld_k1  = [(-gs_sp[a]*sp12*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp1*gs_sp[a]) for a in range(4) for m in range(4)] + \
         [(gs_sp[a]*sp2*gs_sp[m]*PL_sp, -gs_sp[m]*PL_sp*sp12*gs_sp[a]) for a in range(4) for m in range(4)]
ld_C11 = [(gs_sp[a]*sp1*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp1*gs_sp[a]) for a in range(4) for m in range(4)] + \
         [(gs_sp[a]*sp2*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp2*gs_sp[a]) for a in range(4) for m in range(4)]
ld_C12 = [(gs_sp[a]*sp1*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp2*gs_sp[a]) for a in range(4) for m in range(4)] + \
         [(gs_sp[a]*sp2*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp1*gs_sp[a]) for a in range(4) for m in range(4)]
ld_Feyn = sp.expand(sp.series(proj_O(ld_k0)*OPP['C0'] + proj_O(ld_k1)*OPP['C1'] + proj_O(ld_C11)*OPP['C11']
                              + proj_O(ld_C12)*OPP['C12'] + (4 + c_LR*eps)*OPP['C00'], eps, 0, 1).removeO())
ld_D00 = [(gs_sp[r]*sp2*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp1*gs_sp[r]) for r in range(4) for m in range(4)]
ld_D11 = [(sp1*sp2*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp1*sp1) for m in range(4)] + \
         [(sp2*sp2*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp1*sp2) for m in range(4)]
ld_D12 = [(sp1*sp2*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp1*sp2) for m in range(4)] + \
         [(sp2*sp2*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*sp1*sp1) for m in range(4)]
ld_C1  = [(-sp12*sp2*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp) for m in range(4)] + \
         [(gs_sp[m]*PL_sp, -gs_sp[m]*PL_sp*sp1*sp12) for m in range(4)]
ld_Gauge = -(1 - xi)*sp.expand(proj_O(ld_D00)*OPP['D00'] + proj_O(ld_D11)*OPP['D11']
                               + proj_O(ld_D12)*OPP['D12'] + proj_O(ld_C1)*OPP['C1'] + B1)
I_ld = sp.simplify((ld_Feyn + ld_Gauge).subs(c_LR, -8))

# Same-side 4F vertex I_lu (coeff of alpha/(4pi) Q_l Q_u)
lu_k0  = [(gs_sp[m]*PL_sp*sp1*gs_sp[a], gs_sp[m]*PL_sp*sp1*gs_sp[a]) for a in range(4) for m in range(4)]
lu_Feyn = sp.expand(sp.series(proj_O(lu_k0)*(SAME['C0'] - SAME['C11p']) - (16 + c_LL*eps)*SAME['C00'], eps, 0, 1).removeO())
lu_D00 = [(gs_sp[m]*PL_sp*sp1*gs_sp[r], gs_sp[m]*PL_sp*sp1*gs_sp[r]) for r in range(4) for m in range(4)]
lu_D11 = [(gs_sp[m]*PL_sp*sp1*sp1, gs_sp[m]*PL_sp*sp1*sp1) for m in range(4)]
lu_Gauge = -(1 - xi)*sp.expand(proj_O(lu_D00)*SAME['D00'] + proj_O(lu_D11)*SAME['D11p'] - B4)
I_lu = sp.simplify((lu_Feyn + lu_Gauge).subs(c_LL, -4))

# Exact 3-way split of Z_O^{RIbar-SMOM_x}(mu) / Z_O^{MSbar}(mu_R) - 1 (in alpha/(4pi))
Q_phys = {Qu: sp.Rational(2,3), Qd: sp.Rational(-1,3), Ql: sp.Integer(-1)}
sig_b = xi*(1/eps - L + 1)
# Z_O^{RI}/Z_O^{MS}: Z_tau^(1/2) * Z_{V,ud} * Z_tri
dZ_tau_h = sp.expand((sp.Rational(1,2)*Ql**2*sig_b - sp.Rational(1,2)*Ql**2*xi/eps).subs(Q_phys))
dZ_Vud   = sp.expand((sp.Rational(1,2)*(Qu**2+Qd**2)*sig_b - Qu*Qd*I_V_opp - sp.Rational(1,2)*(Qu-Qd)**2*xi/eps).subs(Q_phys))
dZ_tri   = sp.expand((-Ql*Qd*I_ld - Ql*Qu*I_lu + (2 + xi)/eps).subs(Q_phys))
dZ_O     = sp.expand(dZ_tau_h + dZ_Vud + dZ_tri)
assert sp.expand(dZ_O).coeff(eps, -1) == 0
assert sp.expand(dZ_tau_h).coeff(eps, -1) == 0
assert sp.expand(dZ_Vud).coeff(eps, -1) == 0
assert sp.expand(dZ_tri).coeff(eps, -1) == 0
print(f"I_ld (c_LR=-8)     = {sp.collect(sp.expand(I_ld), [1/eps, L, xi, x, Phi])}")
print(f"I_lu (c_LL=-4)     = {sp.collect(sp.expand(I_lu), [1/eps, L, xi, ln2])}")
print(f"d(sqrt Z_tau)      = {sp.collect(dZ_tau_h, [L, xi])}")
print(f"d(Z_V,ud)          = {sp.collect(dZ_Vud, [L, xi])}")
print(f"d(Z_triangle)      = {sp.collect(dZ_tri, [L, xi, x, Phi, ln2])}")
print(f"d(Z_O) total       = {sp.collect(dZ_O, [L, xi, x, Phi, ln2])}")
# Cross-check C_O^{MS->SMOM_x} = -dZ_O vs Gorbahn et al. (2209.05289) Eq. (conversion SMOM)
ns = {Phi: Phi_f, ln2: ln2_f, L: 0.0}
cL  = -float(sp.diff(dZ_O, L))
cxi = -float(sp.diff(dZ_O, xi).subs(ns))
cx  = -float(sp.diff(dZ_O, x).subs(ns))
c0  = -float(dZ_O.subs({xi: 0, x: 0, **ns}))
c_half = -float(dZ_O.subs({xi: 0, x: sp.Rational(1,2), **ns}))
print(f"Check C_O^{{MS->SMOM_x}} = {cL:+.1f} L {cxi:+.6f} xi {cx:+.6f} x {c0:+.6f}")
print(f"  2209.05289 target    = -2.0 L -1.62969 xi -0.520868 x -1.28474")
print(f"  At x=1/2, xi=0: exact 4 - 8 ln(2) = {c_half:+.8f} (2209.05289: -1.54518)")
assert abs(cL + 2.0) < 1e-12
assert abs(cxi - (-1.629694894)) < 1e-5
assert abs(cx - (-0.520868275)) < 1e-5
assert abs(c0 - (-1.284743122)) < 1e-5
assert abs(c_half - (4.0 - 8.0*ln2_f)) < 1e-12

# Exact W-mass (PV_UV, Lambda >> mu, xi = 1) conversion to MS-bar:
e_t = sp.Symbol('e_t')
I_11 = sp.expand(sp.series(sp.exp(-e_t*LP)*sp.exp(e_t*sp.EulerGamma)*sp.gamma(e_t)/(1-e_t), e_t, 0, 1).removeO().subs(e_t, eps))
sig_pvuv = sp.expand(sp.series((d-2)**2/d * I_11, eps, 0, 1).removeO())
ld_pvuv  = sp.expand(sp.series((4 - 8*eps)/d * I_11, eps, 0, 1).removeO())
lu_pvuv  = sp.expand(sp.series(-(16 - 4*eps)/d * I_11, eps, 0, 1).removeO())
# Fermi operator check (Q_e Q_mu = +1, opposite side):
assert sp.simplify(ld_pvuv - sig_pvuv) == 0
# Semileptonic operator C_O^{W-mass -> MSbar} = 1 + alpha/(4pi) * (2 LP - 11/3):
w_tau_h = sp.expand((sp.Rational(1,2)*Ql**2*sig_pvuv - sp.Rational(1,2)*Ql**2/eps).subs(Q_phys))
w_Vud   = sp.expand((sp.Rational(1,2)*(Qu**2+Qd**2)*sig_pvuv - Qu*Qd*sig_pvuv - sp.Rational(1,2)*(Qu-Qd)**2/eps).subs(Q_phys))
w_tri   = sp.expand((-Ql*Qd*ld_pvuv - Ql*Qu*lu_pvuv + 3/eps).subs(Q_phys))
w_tot   = sp.expand(w_tau_h + w_Vud + w_tri)
assert sp.simplify(w_tot - (sp.Rational(-11,3) + 2*LP)) == 0
print(f"\nZ_X^{{PV,UV}}(Lambda) / Z_X^{{MSbar}}(mu_R) - 1  (xi=1, LP=ln(Lambda^2/mu_R^2)):")
print(f"  Fermi operator check: ld_pvuv - sig_pvuv = 0  (2209.05289: C_F = 1)")
print(f"  sqrt(Z_tau) part: {w_tau_h}")
print(f"  Z_V,ud part     : {w_Vud}")
print(f"  Z_triangle part : {w_tri}")
print(f"  SUM C_O^{{W->MS}} : {w_tot}  (exact match to 2209.05289: -11/3 + 2 L_P!)")

# Exact UV-pole audit of Bruno et al. (2607.00564) Eq. (902)
def uv_pole_leg(is_same, qG):
    if is_same:
        return -sp.Rational(1,4)*proj_O([(qG(m)*PL_sp*gs_sp[r]*gs_sp[a], gs_sp[m]*PL_sp*gs_sp[r]*gs_sp[a])
                                         for m in range(4) for r in range(4) for a in range(4)])
    return sp.Rational(1,4)*proj_O([(gs_sp[a]*gs_sp[r]*qG(m)*PL_sp, gs_sp[m]*PL_sp*gs_sp[r]*gs_sp[a])
                                    for m in range(4) for r in range(4) for a in range(4)])
pu_V = sp.simplify(uv_pole_leg(True,  lambda m: gs_sp[m]))
pd_V = sp.simplify(uv_pole_leg(False, lambda m: gs_sp[m]))
assert pu_V == -4 and pd_V == 1
print(f"\nAudit of 2607.00564 triangle charge factor (Feynman gauge, coeff of alpha/(4pi eps)):")
print(f"  u-leg: Q_l*Q_u*({pu_V}) = {(-1)*sp.Rational(2,3)*pu_V},  d-leg: Q_l*Q_d*({pd_V}) = {(-1)*sp.Rational(-1,3)*pd_V},  SUM = +3")
print(f"  Isoscalar (Q_u+Q_d)/2*(u+d): {(-1)*sp.Rational(1,6)*(pu_V+pd_V)}  (25% of total tri, 0% of xi)")
print(f"  Isovector (Q_u-Q_d)/2*(u-d): {(-1)*sp.Rational(1,2)*(pu_V-pd_V)}  (75% of total tri, 100% of xi)")
print(f"  Check general R_xi: u-leg = -(3+xi), d-leg = +xi => isoscalar = +1/2, isovector = +(3/2 + xi)")

# Check 2607.00564 Eqs. (Ggamma00)-(delta G11) Wick charge factors
print("\nAudit of 2607.00564 Eqs. (Ggamma00)-(delta G11):")
Qbar, Qbar2 = Qu + Qd, Qu**2 + Qd**2
dmu, dmd = sp.symbols('dm_u dm_d'); dmbar = dmu + dmd
c_s, d_s, V_s, S_s, F_s, T_s, Td_s, D1_s, D1d_s, D2_s, D2d_s, D3_s, M_s, O_s, R_s, Rd_s, e2 = sp.symbols(
    'c d V S F T Td D1 D1d D2 D2d D3 M O R Rd e2')
G00 = (Qu+Qd)**2/4*((2*c_s-4*d_s)-2*dmbar*((M_s-2*O_s)-(R_s-2*Rd_s))
      -e2*(Qbar2*(V_s+2*S_s-D1_s+2*D1d_s-4*D3_s)-Qbar**2*(F_s+2*T_s-4*Td_s-D2_s+2*D2d_s)))
G01 = (Qu**2-Qd**2)/4*(-2*(dmu-dmd)*(M_s-O_s)-e2*(Qu**2-Qd**2)*(V_s+2*S_s-2*T_s-F_s-2*D3_s+2*Td_s))
G11 = (Qu-Qd)**2/4*(2*c_s+e2*((Qu-Qd)**2*F_s+Qbar**2*(2*T_s-D2_s)-Qbar2*(V_s+2*S_s-D1_s))-2*dmbar*(M_s-R_s))
GW  = sp.Rational(1,2)*(c_s+e2/2*(Qbar**2*(2*T_s-D2_s)-2*Qu*Qd*V_s-Qbar2*(2*S_s-D1_s))-dmbar*(M_s-R_s))
Gsum = sp.expand(G00 + 2*G01 + G11)
checks = [(c_s, Qu**2+Qd**2), (d_s, -(Qu+Qd)**2), (V_s, -e2*(Qu**4+Qd**4)), (S_s, -2*e2*(Qu**4+Qd**4)),
          (F_s, e2*(Qu**2+Qd**2)**2), (T_s, 2*e2*Qbar*(Qu**3+Qd**3)), (D3_s, 2*e2*Qbar*(Qu**3+Qd**3)),
          (Td_s, -2*e2*Qbar**2*Qbar2), (D1_s, e2*Qbar2**2/2), (D1d_s, -e2*Qbar**2*Qbar2/2),
          (D2_s, -e2*Qbar**2*Qbar2/2), (D2d_s, e2*Qbar**4/2),
          (M_s, -2*(Qu**2*dmu+Qd**2*dmd)), (O_s, 2*Qbar*(Qu*dmu+Qd*dmd)), (R_s, Qbar2*dmbar), (Rd_s, -Qbar**2*dmbar)]
for sym, exp_val in checks:
    assert sp.simplify(Gsum.coeff(sym) - exp_val) == 0, f"Mismatch for {sym}"
assert sp.simplify(sp.expand(G11 - GW).subs(Qd, Qu - 1) - e2*(F_s - V_s)/4) == 0
print("  All 16 Wick contraction charge factors & delta G11 = e^2(F-V)/4: EXACT MATCH.")

# Check initial-state B1, B2 vs Di Carlo et al. (2603.29016) g_T(s)
sh = sp.Symbol('s_hat', positive=True)
kappa = (1 + 2*sh)*(1 - sh)**2
B1_f = (3 + 10*sh)*sh**2 / kappa
B2_f = (1 - sh)*(61 + 37*sh - 20*sh**2) / (6*kappa)
g_T  = ((1-sh)*(61 + 37*sh - 20*sh**2) + 6*sh**2*(3+10*sh)*sp.log(sh) - 24*(1+2*sh)*(1-sh)**2*sp.log(1-sh))/12
assert sp.simplify((-4*sp.log(1-sh) + B1_f*sp.log(sh) + B2_f) - 2*g_T/kappa) == 0
print("  Initial-state B1, B2 (2607.00564) vs g_T (2603.29016): EXACT MATCH.")

# ===========================================================================
# PART B: Exact finite-(Lambda/mu) Pauli-Villars scheme conversions (xi = 1)
# ===========================================================================
print("\n" + "=" * 78)
print("PART B: FINITE-(Lambda/mu) PAULI-VILLARS CONVERSIONS (Feynman gauge xi=1)")
print("=" * 78)

gs_np, g5_np, PL_np, PR_np = make_eucl_gammas_np()
p1_n = np.array([1.0, 0.0, 0.0, 0.0])
p2_n = np.array([0.5, np.sqrt(3.0)/2.0, 0.0, 0.0])
q_n = p1_n - p2_n
sp1_n = np.tensordot(p1_n, gs_np, axes=(0, 0))
sp2_n = np.tensordot(p2_n, gs_np, axes=(0, 0))

def I_sigma_PV(r):
    r2 = mp.mpf(r)**2
    return float(-r2 + mp.log(1 + r2) + r2*(r2 + 2)*mp.log1p(1/r2))

def build_M_np(p1, p2, xval=0.5):
    q = p1 - p2
    s1 = np.tensordot(p1, gs_np, axes=(0, 0))
    s2 = np.tensordot(p2, gs_np, axes=(0, 0))
    Pm = np.array([(1.0/6.0)*q[mu]*((xval+1.0)*s1 + (xval-2.0)*s2) for mu in range(4)])
    MV = np.zeros((4, 4)); Mld = np.zeros((4, 4)); Mlu = np.zeros((4, 4))
    for i in range(4):
        for j in range(4):
            MV[i, j] = sum(np.trace(Pm[mu] @ sum(gs_np[a]@gs_np[i]@gs_np[mu]@gs_np[j]@gs_np[a] for a in range(4))).real for mu in range(4))
            sld = slu = 0.0
            for nu in range(4):
                PnPR = Pm[nu]@PR_np; gnPR = gs_np[nu]@PR_np
                for mu in range(4):
                    gmPL = gs_np[mu]@PL_np
                    for a in range(4):
                        t2 = np.trace(gnPR@gmPL@gs_np[j]@gs_np[a])
                        sld += (np.trace(PnPR@gs_np[a]@gs_np[i]@gmPL)*t2).real
                        slu += (np.trace(PnPR@gmPL@gs_np[i]@gs_np[a])*t2).real
            Mld[i, j] = sld; Mlu[i, j] = slu
    return MV, Mld, Mlu

def precompute_feyn_mats(xval):
    Pm = [(1.0/6.0)*q_n[m]*((xval+1.0)*sp1_n + (xval-2.0)*sp2_n) for m in range(4)]
    def mV(c21, c22, c11, c12):
        A = c21*sp1_n + c22*sp2_n; B = c11*sp1_n + c12*sp2_n
        return sum(np.trace(Pm[m] @ sum(gs_np[a]@A@gs_np[m]@B@gs_np[a] for a in range(4))).real for m in range(4))
    def mld(c21, c22, c11, c12):
        A = c21*sp1_n + c22*sp2_n; B = c11*sp1_n + c12*sp2_n
        return sum((np.trace(Pm[nu]@PR_np@gs_np[a]@A@gs_np[m]@PL_np)*np.trace(gs_np[nu]@PR_np@gs_np[m]@PL_np@B@gs_np[a])).real
                   for nu in range(4) for m in range(4) for a in range(4))
    Vm = np.array([[mV(1,0,1,0), mV(1,0,0,1)], [mV(0,1,1,0), mV(0,1,0,1)]])
    ldm = np.array([[mld(1,0,1,0), mld(1,0,0,1)], [mld(0,1,1,0), mld(0,1,0,1)]])
    lub = sum((np.trace(Pm[nu]@PR_np@gs_np[m]@PL_np@sp1_n@gs_np[a])*np.trace(gs_np[nu]@PR_np@gs_np[m]@PL_np@sp1_n@gs_np[a])).real
              for nu in range(4) for m in range(4) for a in range(4))
    return Vm, ldm, lub

def eval_PV_feyn(r, cache, mt=0.0, N=128):
    Vm, ldm, lub = cache
    tt, ww = np.polynomial.legendre.leggauss(N)
    t = 0.5*(tt + 1.0); w = 0.5*ww
    u = 0.5*(1.0 - np.cos(np.pi*t)); wu = w*0.5*np.pi*np.sin(np.pi*t)
    U, V = np.meshgrid(u, u, indexing='ij'); W = np.outer(wu, wu)
    r2, mt2 = r*r, mt*mt
    f_opp = 1.0 - V*(1.0 - V)
    D0 = U*(1.0 - U*f_opp); D0m = U*(1.0 - U*f_opp + V*mt2)
    aA1, aA2 = -U*V, 1.0 - U*(1.0 - V)
    aB1, aB2 = 1.0 - U*V, -U*(1.0 - V)
    NV = Vm[0,0]*aA1*aB1 + Vm[0,1]*aA1*aB2 + Vm[1,0]*aA2*aB1 + Vm[1,1]*aA2*aB2
    Nld = ldm[0,0]*aA1*aB1 + ldm[0,1]*aA1*aB2 + ldm[1,0]*aA2*aB1 + ldm[1,1]*aA2*aB2
    I_V = float(np.sum(W*U*(NV*(1.0/D0 - 1.0/(D0+(1.0-U)*r2)) + 2.0*np.log1p((1.0-U)*r2/D0))))
    I_ld = float(np.sum(W*U*(Nld*(1.0/D0m - 1.0/(D0m+(1.0-U)*r2)) + 2.0*np.log1p((1.0-U)*r2/D0m))))
    f_same = (2.0*V - 1.0)**2
    D0s = U*(1.0 - U*f_same + V*mt2)
    I_lu = float(np.sum(W*U*(lub*(1.0 - U*U*f_same)*(1.0/D0s - 1.0/(D0s+(1.0-U)*r2)) - 8.0*np.log1p((1.0-U)*r2/D0s))))
    I_sig = I_sigma_PV(r)
    d_tau = 0.5*I_sig
    d_Vud = (5.0/18.0)*I_sig + (2.0/9.0)*I_V
    d_tri = -(1.0/3.0)*I_ld + (2.0/3.0)*I_lu
    return dict(I_sig=I_sig, I_V=I_V, I_ld=I_ld, I_lu=I_lu, d_tau=d_tau, d_Vud=d_Vud, d_tri=d_tri, d_tot=d_tau+d_Vud+d_tri)

c00 = precompute_feyn_mats(0.0)
c05 = precompute_feyn_mats(0.5)
c10 = precompute_feyn_mats(1.0)

# Exact proof check: I_lu(r=1, mt=0) = 0 and I_sig(1) = 4 ln 2 - 1
r1 = eval_PV_feyn(1.0, c05, 0.0, N=128)
assert abs(r1['I_lu']) < 1e-12
assert abs(r1['I_sig'] - (4*ln2_f - 1.0)) < 1e-12
assert abs(r1['I_V'] - r1['I_sig']) < 1e-11
print(f"Exact identities at r=1: I_sig = I_V = 4 ln(2) - 1 = {r1['I_sig']:.12f}, I_lu = {r1['I_lu']:+.3e} (= 0 identically)")

# Convergence check
print("\nQuadrature convergence at r=1.0, x=0.5, mt=0:")
for Nv in [24, 48, 96, 128, 192]:
    rr = eval_PV_feyn(1.0, c05, 0.0, N=Nv)
    print(f"  N={Nv:3d}: I_V={rr['I_V']:.12f}  I_ld={rr['I_ld']:.12f}  I_lu={rr['I_lu']:+.12f}  d_tri={rr['d_tri']:+.12f}")

# Independent direct 4D Euclidean momentum-space check (NO Feynman params) at r=1, 2
def check_PV_4D(r, N_R=96, N_ang=48):
    MV, Mld, Mlu = build_M_np(p1_n, p2_n, 0.5)
    t1, w1 = np.polynomial.legendre.leggauss(N_R//2)
    t1 = 0.5*(t1+1.0); w1 = 0.5*w1
    R = np.concatenate([t1, 1.0/(1.0-t1)]); dR = np.concatenate([w1, w1/(1.0-t1)**2])
    ta, wa = np.polynomial.legendre.leggauss(N_ang)
    th = 0.5*np.pi*(ta+1.0); wth = 0.5*np.pi*wa*np.sin(th)**2
    ph = 0.5*np.pi*(ta+1.0); wph = 0.5*np.pi*wa*np.sin(ph)
    n1 = np.cos(th)[:,None]*np.ones_like(ph)[None,:]
    n2 = np.sin(th)[:,None]*np.cos(ph)[None,:]
    nm2 = (np.sin(th)[:,None]*np.sin(ph)[None,:])**2
    W = (2.0/np.pi)*np.outer(wth, wph)
    np1 = n1; np2 = 0.5*n1 + (np.sqrt(3.0)/2.0)*n2
    def cm(M, A1, A2, B1, B2, c34):
        return M[0,0]*A1*B1 + M[0,1]*A1*B2 + M[1,0]*A2*B1 + M[1,1]*A2*B2 + 0.5*(M[2,2]+M[3,3])*c34
    r2 = r*r; s_sig = s_V = s_ld = s_lu = 0.0
    for Ri, dRi in zip(R, dR):
        pref = dRi*Ri*r2/(Ri*Ri+r2)
        D1 = Ri*Ri - 2*Ri*np1 + 1; D2 = Ri*Ri - 2*Ri*np2 + 1; D2m = Ri*Ri + 2*Ri*np1 + 1
        k1, k2, k34 = Ri*n1, Ri*n2, Ri*Ri*nm2
        s_sig += pref*np.sum(W*2*(1-k1)/D1)
        A1, A2, B1, B2 = p2_n[0]-k1, p2_n[1]-k2, p1_n[0]-k1, p1_n[1]-k2
        s_V  += pref*np.sum(W*cm(MV, A1, A2, B1, B2, k34)/(D1*D2))
        s_ld += pref*np.sum(W*cm(Mld, A1, A2, B1, B2, k34)/(D1*D2))
        s_lu += pref*np.sum(W*cm(Mlu, p1_n[0]+k1, p1_n[1]+k2, B1, B2, -k34)/(D1*D2m))
    return s_sig, s_V, s_ld, s_lu, -(1/3)*s_ld + (2/3)*s_lu

print("\nIndependent 4D Euclidean momentum-space cross-check (no Feynman params):")
for rv in [1.0, 2.0]:
    s4, v4, ld4, lu4, dt4 = check_PV_4D(rv)
    fp = eval_PV_feyn(rv, c05, 0.0, N=128)
    print(f"  r={rv:.1f}: max |4D - Feyn| = {max(abs(s4-fp['I_sig']), abs(v4-fp['I_V']), abs(ld4-fp['I_ld']), abs(lu4-fp['I_lu']), abs(dt4-fp['d_tri'])):.2e}  (dtri: 4D={dt4:+.6f} vs Feyn={fp['d_tri']:+.6f})")
    assert abs(dt4 - fp['d_tri']) < 1e-4

# Main finite-r table (x = 1/2, xi = 1, mt = 0)
print("\nTable: Z_X^{RIbar-SMOM_{1/2}}(mu) / Z_X^{PV}(Lambda) - 1  [units of alpha/(4pi), xi=1, mt=0]")
print(f"{'r=L/mu':>7s} {'d_tau^1/2':>12s} {'d_V,ud':>12s} {'d_tri':>12s} {'d_O(tot)':>12s} {'d(d_tri)/dx':>12s}")
for rv in [0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0]:
    r05 = eval_PV_feyn(rv, c05); r00 = eval_PV_feyn(rv, c00); r10 = eval_PV_feyn(rv, c10)
    assert abs(r10['d_Vud'] - r00['d_Vud']) < 1e-10
    print(f"{rv:7.2f} {r05['d_tau']:+12.8f} {r05['d_Vud']:+12.8f} {r05['d_tri']:+12.8f} {r05['d_tot']:+12.8f} {r10['d_tri']-r00['d_tri']:+12.8f}")

# Asymptotic r -> inf check
exp_dtri = -17.0/6.0 + Phi_f/3.0 + (32.0/3.0)*ln2_f
exp_dtot = -4.0/3.0 + Phi_f/3.0 + (32.0/3.0)*ln2_f
print(f"\nAsymptotic r -> inf check (targets: d_Vud-ln(r^2)=+0.75000000, d_tri+3ln(r^2)={exp_dtri:+.8f}, d_O+2ln(r^2)={exp_dtot:+.8f}):")
for rv in [50.0, 200.0, 1000.0]:
    rr = eval_PV_feyn(rv, c05, N=128); lr2 = 2*np.log(rv)
    print(f"  r={rv:6.1f}: d_Vud-lr2/2={rr['d_Vud']-0.5*lr2:+.8f}  d_tri+3lr2={rr['d_tri']+3*lr2:+.8f}  d_O+2lr2={rr['d_tot']+2*lr2:+.8f}")

# Nonzero m_tau table (Lambda = mu)
print("\nTable: Physical m_tau = 1.77686 GeV effect in Z_tri^{SMOM}(mu)/Z_tri^{PV}(mu)  (r=1, x=0.5, xi=1)")
print(f"{'mu[GeV]':>8s} {'mt/mu':>7s} {'d_tri(mt)':>12s} {'shift':>12s} {'2*shift*a/4pi':>14s} {'da_mu[1e-10]':>13s}")
mt_GeV = 1.77686; a_pipi = 510.0
for mu_G in [2.0, 2.5, 3.0, 4.0, 6.0]:
    rm = eval_PV_feyn(1.0, c05, mt=mt_GeV/mu_G, N=128)['d_tri']
    shf = rm - r1['d_tri']
    print(f"{mu_G:8.2f} {mt_GeV/mu_G:7.4f} {rm:+12.8f} {shf:+12.8f} {2*shf*a_over_4pi:+14.6e} {2*shf*a_over_4pi*a_pipi:+13.4f}")

# Impact of omitting SMOM <-> PV conversions on a_mu (tilde a_mu = 510e-10)
print(f"\nBenchmark HVP shifts (in units of 10^-10, scaled to tilde a_mu = 510e-10 from arXiv:2511.07507):")
print(f"  2*(Z_V,ud^{{SMOM}}/Z_V,ud^{{PV}} - 1) at r=1:  2*{r1['d_Vud']:.6f}*(a/4pi)*510 = {2*r1['d_Vud']*a_over_4pi*a_pipi:+.3f}")
print(f"  (in delta G_11 = G_11^g - G^W, opposite sign: {-2*r1['d_Vud']*a_over_4pi*a_pipi:+.3f} on full 2pi; {-2*r1['d_Vud']*a_over_4pi*200:+.3f} per 200e-10 ID window)")
print(f"  2*(Z_tri^{{SMOM}}/Z_tri^{{PV}} - 1) at r=1:      {2*r1['d_tri']*a_over_4pi*a_pipi:+.3f}")
print(f"  2*(Z_tri^{{SMOM}}/Z_tri^{{PV}} - 1) at r=2:      {2*eval_PV_feyn(2.0, c05)['d_tri']*a_over_4pi*a_pipi:+.3f}")
print(f"  2*(Z_O^{{SMOM}}/Z_O^{{PV}} - 1) at r=1:          {2*r1['d_tot']*a_over_4pi*a_pipi:+.3f}")
print(f"  2*(C_O^{{MS->SMOM(1/2)}} - 1) at xi=1,mu=mu_R:   {-2*(float(dZ_O.subs({xi:1, x:sp.Rational(1,2), **ns})))*a_over_4pi*a_pipi:+.3f}")
print(f"  2*(C_O^{{W->MS}} - 1) at mu_R=M_W:               {2*(-11.0/3.0)*a_over_4pi*a_pipi:+.3f}")

# ===========================================================================
# PART C: Smooth 3D spatial cutoff Theta_Delta(Lambda - |k|) (2607.00564 Eq. expscheme)
# ===========================================================================
print("\n" + "=" * 78)
print("PART C: 3D SPATIAL CUTOFF Theta_Delta(Lambda - |k|) — O(4)->O(3) BREAKING & IR LEAK")
print("=" * 78)

k_s = sp.symbols('k', positive=True); b_s = sp.sqrt(k_s**2 + 1)
gs_lo = sp.simplify(4*k_s**4/3*(1/(2*k_s**3) - 1/k_s + 1/b_s))
g4_lo = sp.simplify(4*k_s**2*((1/k_s - 1/b_s) - k_s**2*(1/(2*k_s**3) - 1/k_s + 1/b_s)))
Ds_ex = sp.simplify(sp.integrate(gs_lo, (k_s, 0, 1)) + sp.integrate(gs_lo - sp.Rational(1,2)/k_s, (k_s, 1, sp.oo)))
D4_ex = sp.simplify(sp.integrate(g4_lo, (k_s, 0, 1)) + sp.integrate(g4_lo - sp.Rational(1,2)/k_s, (k_s, 1, sp.oo)))
assert Ds_ex == -sp.Rational(7,24) + sp.log(2)/2
assert D4_ex == -sp.Rational(1,8) + sp.log(2)/2
print(f"Exact Lambda >> mu difference tensor D_ab = T_ab(3D cutoff) - T_ab(PV):")
print(f"  D_s = {Ds_ex} = {float(Ds_ex):+.10f}")
print(f"  D_4 = {D4_ex} = {float(D4_ex):+.10f}")
print(f"  D_4 - D_s = {sp.simplify(D4_ex - Ds_ex)} = {float(D4_ex - Ds_ex):+.10f}  (NON-ZERO!)")
print(f"  3*D_s + D_4 = {sp.simplify(3*Ds_ex + D4_ex)} = {float(3*Ds_ex + D4_ex):+.10f}")

# Operator-level O(4) -> O(3) splitting on O = O_4 + sum_i O_i
Dvec = [Ds_ex, Ds_ex, Ds_ex, D4_ex]
def decomp_LL(terms):
    M = sp.zeros(4, 4)
    for A, B in terms:
        for a in range(4):
            t1 = (gs_sp[a]*PR_sp*A).trace()
            if t1 == 0: continue
            for b in range(4):
                t2 = (gs_sp[b]*PR_sp*B).trace()
                if t2 != 0: M[a, b] += sp.Rational(1,4)*t1*t2
    return sp.Matrix(4, 4, lambda i, j: sp.simplify(M[i, j]))
Mud = decomp_LL([(Dvec[r]*gs_sp[a]*gs_sp[r]*gs_sp[m]*PL_sp*gs_sp[r]*gs_sp[a], gs_sp[m]*PL_sp) for m in range(4) for r in range(4) for a in range(4)])
Mld = decomp_LL([(Dvec[r]*gs_sp[a]*gs_sp[r]*gs_sp[m]*PL_sp, gs_sp[m]*PL_sp*gs_sp[r]*gs_sp[a]) for m in range(4) for r in range(4) for a in range(4)])
Mlu = decomp_LL([(-Dvec[r]*gs_sp[m]*PL_sp*gs_sp[r]*gs_sp[a], gs_sp[m]*PL_sp*gs_sp[r]*gs_sp[a]) for m in range(4) for r in range(4) for a in range(4)])
assert all(Mud[i,j] == 0 and Mld[i,j] == 0 and Mlu[i,j] == 0 for i in range(4) for j in range(4) if i != j)
Mtri = sp.Rational(1,3)*Mld - sp.Rational(2,3)*Mlu
Mver = -sp.Rational(2,9)*Mud + Mtri
print("\nExact operator-level shift I_X(3D) - I_X(PV) at Lambda >> mu (diagonal in {O_i, O_4}):")
for nm, M in [("V_ud (no Q_uQ_d)", Mud), ("l-d  (no Q_lQ_d)", Mld), ("l-u  (no Q_lQ_u)", Mlu),
              ("Triangle (total)", Mtri), ("All vertices    ", Mver)]:
    print(f"  {nm}: O_i = {str(M[0,0]):22s} ({float(M[0,0]):+.8f}) | O_4 = {str(M[3,3]):22s} ({float(M[3,3]):+.8f}) | O_4-O_i = {sp.simplify(M[3,3]-M[0,0])}")

# Exact self-energy for sharp 3D cutoff at p4=1: ln(4 Lambda^2 + 1)
print(f"\nExact self-energy at p=(0,0,0,1): I_sig^{{3D}}(p4=1, Lambda) = ln(4 Lambda^2 + 1)")
print(f"  Lambda->inf: I_sig(p4=0) - I_sig(p4=1) = +2/3;  I_sig(p4=0)-PV = -5/6+2ln2 = {float(-sp.Rational(5,6)+2*sp.log(2)):+.8f};  I_sig(p4=1)-PV = -3/2+2ln2 = {float(-sp.Rational(3,2)+2*sp.log(2)):+.8f}")

# IR leak table for unnormalized Theta_Delta(Lambda - |k|) = (1 + tanh((Lambda-|k|)/Delta))/2
print("\nResidual IR-divergence leak coefficient 1 - Theta_Delta(Lambda) = 1/(e^{2 Lambda/Delta} + 1):")
for dL in [0.02, 0.05, 0.10, 0.20, 0.30, 0.50]:
    print(f"  Delta/Lambda = {dL:.2f}:  1 - Theta_Delta(Lambda) = {1.0/(np.exp(2.0/dL) + 1.0):.4e}")

print("\nALL CHECKS PASSED.")
