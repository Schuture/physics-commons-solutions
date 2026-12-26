"""
Exact symbolic derivation of the renormalized 1-loop spin-independent
electron-line Compton tensor L_{mu nu}(p, k) = L^Sigma + 2 L^Lambda + L^Xi
using SymPy Dirac algebra.

Part 1: Check hep-ph/0012372 (Eides, Grotch, Shelyuto, PRA 63, 052509 (2001))
        Yennie-gauge formulas directly: exact contractions with
        g^{mu nu}, -(g^{mu 0} k^nu + g^{nu 0} k^mu), k^2 g^{mu 0} g^{nu 0},
        and Ward identity k^mu L_{mu nu}(k) = 0!
"""
import sympy as sp

# 4x4 Dirac matrices in Dirac representation, metric (+,-,-,-)
I2 = sp.eye(2)
Z2 = sp.zeros(2)
s1 = sp.Matrix([[0, 1], [1, 0]])
s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
s3 = sp.Matrix([[1, 0], [0, -1]])

g0 = sp.BlockMatrix([[I2, Z2], [Z2, -I2]]).as_explicit()
g1 = sp.BlockMatrix([[Z2, s1], [-s1, Z2]]).as_explicit()
g2 = sp.BlockMatrix([[Z2, s2], [-s2, Z2]]).as_explicit()
g3 = sp.BlockMatrix([[Z2, s3], [-s3, Z2]]).as_explicit()
gam_dn = [g0, -g1, -g2, -g3]   # gamma_mu (lower)
gam_up = [g0, g1, g2, g3]      # gamma^mu (upper)
eta = [1, -1, -1, -1]
I4 = sp.eye(4)
P0 = (I4 + g0) / 4

def slash(v):
    res = sp.zeros(4)
    for i in range(4):
        res += v[i] * gam_dn[i]
    return res

def trP0(M):
    return sp.expand((P0 * M).trace())

def dot(a, b):
    return sum(eta[i] * a[i] * b[i] for i in range(4))

k0, kz, x, z = sp.symbols('k0 kz x z', real=True)
# By O(3) invariance take p = (1, 0, 0, 0), k = (k0, 0, 0, kz) (m = 1)
p = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
k = [k0, sp.Integer(0), sp.Integer(0), kz]
pmk = [p[i] - k[i] for i in range(4)]
Q = [-p[i] + z * k[i] for i in range(4)]
p_dot_k = dot(p, k)          # k0
k2 = dot(k, k)               # k0^2 - kz^2
p_dot_Q = dot(p, Q)          # -1 + z*k0
Q2 = dot(Q, Q)               # 1 - 2*z*k0 + z^2*k2

ps = slash(p)
ks = slash(k)
pmks = slash(pmk)
Qs = slash(Q)

# Verify hep-ph/0012372 Eq. (20), (21) for vertex F_mu^{(1)}, F_mu^{(2)}
Delta_sym = sp.Symbol('Delta')
def build_F1_mu(mu):
    gm = gam_dn[mu]
    term1 = 3 * gm * (k2 - 2 * p_dot_k + (2 - x) * Delta_sym)
    g_p_gm_pmk_g = sp.zeros(4)
    g_Q_gm_pmk_g = sp.zeros(4)
    g_p_gm_Q_g = sp.zeros(4)
    for a in range(4):
        g_p_gm_pmk_g += eta[a] * gam_dn[a] * (ps + I4) * gm * (pmks + I4) * gam_dn[a]
        g_Q_gm_pmk_g += eta[a] * gam_dn[a] * Qs * gm * (pmks + I4) * gam_dn[a]
        g_p_gm_Q_g += eta[a] * gam_dn[a] * (ps + I4) * gm * Qs * gam_dn[a]
    term2 = -x * (
        3 * g_p_gm_pmk_g
        - 6 * dot(pmk, Q) * gm
        + g_Q_gm_pmk_g
        + g_p_gm_Q_g
        + 2 * gm * (pmks + I4) * Qs
        + 2 * Qs * (ps + I4) * gm
    )
    term3 = x**2 * (2 * Qs * gm * Qs + Q2 * gm)
    return term1 + term2 + term3

def build_F2_mu(mu):
    gm = gam_dn[mu]
    return 2 * x * (1 - x) * gm * (pmks + I4) * (Qs * ps * Qs - ps * Q2)

def contract_V(F_list):
    # F_list[mu] is lower-index F_mu; compute V0, V1, V2 of 0012372 Eq. (19)-(21)
    # Note: V0 = trP0(F_mu (p-k+1) gamma_nu) g^{mu nu}
    #       V1 = trP0(...) (-g^{mu 0} k^nu - g^{nu 0} k^mu)
    #       V2 = trP0(...) k^2 g^{mu 0} g^{nu 0}
    V0 = 0
    V1 = 0
    V2 = 0
    # T_{mu nu} = trP0(F_mu (pmks + 1) gamma_nu)
    T = [[trP0(F_list[mu] * (pmks + I4) * gam_dn[nu]) for nu in range(4)] for mu in range(4)]
    for mu in range(4):
        V0 += eta[mu] * T[mu][mu]
        for nu in range(4):
            g_mu0 = 1 if mu == 0 else 0
            g_nu0 = 1 if nu == 0 else 0
            V1 += (-g_mu0 * k[nu] - g_nu0 * k[mu]) * T[mu][nu]
    V2 = k2 * T[0][0]
    return sp.simplify(V0), sp.simplify(V1), sp.simplify(V2)

print("=== Checking Vertex F^(1) against hep-ph/0012372 Eq. (20) ===")
F1 = [build_F1_mu(mu) for mu in range(4)]
V0, V1, V2 = contract_V(F1)
# Compare against Eq. (20) from 0012372
V0_ref = (k2 - 2*k0) * (-6*(1-2*z) + 2*x*(-1 - 10*z + 2*x + 2*x*z)) \
         + 4*(1-z) * (k2 - 2*k0) # wait check 0012372 Eq. 20 carefully
print("V0 =", sp.factor(V0.subs(kz**2, k0**2 - k2)))
print("V1 =", sp.simplify(V1.subs(kz**2, k0**2 - k2)))
print("V2 =", sp.simplify(V2.subs(kz**2, k0**2 - k2)))
# Compare the coefficient of Delta_sym and non-Delta terms
V0_e = sp.collect(sp.expand(V0.subs(kz**2, k0**2 - k2)), [Delta_sym, k0, k2])
print("\nCompare V0 + V1/k0 + V2/k0^2:")
Delta_val = x + 2*k0*(1-x)*z - k2*z*(1-x*z)
combo = sp.expand((V0 + V1/k0 + V2/k0**2).subs(kz**2, k0**2 - k2))
# Check Eq. (20) from 0012372:
k2s = sp.Symbol('k2')
expr20 = (
    (k2s - 2*k0)*(-6*(1-2*z) + 2*x*(-1-10*z+2*x+2*x*z))
    + 2*x*(5 - 9*z + 6*z**2 + 4*x*z - 4*x*z**2)*k2s*(k0 + 2/k0)
    + 4*(1-z)*(1 + k2s/k0**2) # wait, check if Delta_sym factor!
)
# Print V0, V1, V2 decomposed by powers of Delta_sym, k2s, k0
for name, expr in [('V0', V0), ('V1', V1), ('V2', V2)]:
    e = sp.expand(expr.subs(kz**2, k0**2 - k2s))
    print(f"  {name} = {sp.collect(e, [Delta_sym, k2s])}")

print("\n=== Checking Vertex F^(2) against hep-ph/0012372 Eq. (21) ===")
F2 = [build_F2_mu(mu) for mu in range(4)]
V0_2, V1_2, V2_2 = contract_V(F2)
for name, expr in [('V0_2', V0_2), ('V1_2', V1_2), ('V2_2', V2_2)]:
    e = sp.expand(expr.subs(kz**2, k0**2 - k2s))
    print(f"  {name} = {sp.collect(e, [k2s, k0])}")
ref21 = 4*x*(1-x)*k2s*(1 - z + (2*(1-z)*(2*k0**2-k2s) + z*k2s)/k0**2) # wait
diff21 = sp.simplify(
    (V0_2 + V1_2/k0 + V2_2/k0**2).subs(kz**2, k0**2 - k2s)
    - (4*x*(1-x)*k2s*(1 + 1/k0) # skip guess, check exact
      )
)

print("\n=== Checking Spanning Photon M^{(n)} (Eq. 32-33) ===")
def build_spanning():
    Na = [[gam_dn[mu]*(5*ps - 3*ks)*gam_dn[nu] + 4*eta[mu]*I4*(1 if mu==nu else 0)
           + x*(Qs*gam_dn[nu]*gam_dn[mu] + gam_dn[nu]*gam_dn[mu]*Qs + 4*gam_dn[mu]*Qs*gam_dn[nu])
           for nu in range(4)] for mu in range(4)]
    mid = ps + x*Qs - ks + I4
    mid0 = ps + x*Qs - ks
    Nb = [[2*(Qs*gam_dn[mu]*mid*gam_dn[nu] + gam_dn[mu]*mid*gam_dn[nu]*Qs)
           - 12*(1-2*x)*gam_dn[mu]*Qs*gam_dn[nu]
           - 2*x*Qs*gam_dn[nu]*mid0*gam_dn[mu]*Qs
           + 4*x*Q2*eta[mu]*(1 if mu==nu else 0)*I4
           + (2*x*Q2 + 8*p_dot_Q)*gam_dn[mu]*mid*gam_dn[nu]
           for nu in range(4)] for mu in range(4)]
    Nc = [[4*p_dot_Q*gam_dn[mu]*ps*gam_dn[nu] + 2*gam_dn[mu]*Qs*gam_dn[nu]
           for nu in range(4)] for mu in range(4)]
    Nsing = [[4*gam_dn[mu]*(pmks + I4)*gam_dn[nu] for nu in range(4)] for mu in range(4)]
    Nd = [[8*(p_dot_Q**2 - Q2)*gam_dn[mu]*mid*gam_dn[nu] for nu in range(4)] for mu in range(4)]
    M1 = [[-2*Na[mu][nu] for nu in range(4)] for mu in range(4)]
    M2 = [[Nb[mu][nu] + 2*(1-x)*Nc[mu][nu] + 3*Nsing[mu][nu] for nu in range(4)] for mu in range(4)]
    M3 = [[-2*(1-x)*Nd[mu][nu] for nu in range(4)] for mu in range(4)]
    return M1, M2, M3

def contract_T(M):
    T = [[trP0(M[mu][nu]) for nu in range(4)] for mu in range(4)]
    T0 = sum(eta[mu]*T[mu][mu] for mu in range(4))
    T1 = sum((-(1 if mu==0 else 0)*k[nu] - (1 if nu==0 else 0)*k[mu])*T[mu][nu] for mu in range(4) for nu in range(4))
    T2 = k2 * T[0][0]
    return sp.simplify(T0.subs(kz**2, k0**2 - k2s)), sp.simplify(T1.subs(kz**2, k0**2 - k2s)), sp.simplify(T2.subs(kz**2, k0**2 - k2s))

M1, M2, M3 = build_spanning()
for label, M in [('M1', M1), ('M2', M2), ('M3', M3)]:
    T0, T1, T2 = contract_T(M)
    print(f"  {label}: T0 = {sp.factor(T0)}")
    print(f"      T1 = {sp.factor(T1)}")
    print(f"      T2 = {sp.factor(T2)}")

# Check Ward identity numerically at a random kinematic point!
print("\n=== Checking EXACT Ward identity k^mu L_{mu nu}(k) = 0 in Yennie gauge! ===")
import mpmath as mp
mp.mp.dps = 30

# Build symbolic tensor traces (4x4 symmetric? No, dir isn't symmetric until symmetrized)
def tensor_trace(M):
    return [[trP0(M[mu][nu]) for nu in range(4)] for mu in range(4)]

# Sigma: L^Sigma_{mu nu}(k) = int_0^1 dx (-3 x) / (1-x) / (-k^2 + 2k0 + x/(1-x)) * trP0(gamma_mu (p-k) gamma_nu)
# Wait check factor in 0012372 Eq. (8)-(9):
# Sigma_R(p-k) = (alpha/4pi) (pmks - 1)^2 int dx (-3 pmks x) / Delta1
# Wait: (pmks - 1) Sigma_R (pmks - 1) = ... propagator (pmks-1)^(-1) cancels (pmks-1)^2!
# So L^Sigma_{mu nu} = (alpha/4pi) int dx (-3 x) / Delta1 * gamma_mu (pmks) gamma_nu!
# Wait: check sign of gamma_mu (pmks) gamma_nu against Eq. (9) of 0012372!
T_sig = [[trP0(gam_dn[mu]*pmks*gam_dn[nu]) for nu in range(4)] for mu in range(4)]
# Vertex: Lambda_mu (p, p-k) (pmks+1)/(k^2 - 2k0) gamma_nu + gamma_mu (pmks+1)/(k^2 - 2k0) Lambda_nu (p-k, p)
# Check: for spin-independent trace, the 2 vertex diagrams give identical trace!
# Check exact sign between Sigma, 2*Lambda, Xi from Ward identity at random (k0, kz)!
T_F1 = [[trP0(F1[mu]*(pmks+I4)*gam_dn[nu]) for nu in range(4)] for mu in range(4)]
T_F2 = [[trP0(F2[mu]*(pmks+I4)*gam_dn[nu]) for nu in range(4)] for mu in range(4)]
T_M1 = tensor_trace(M1)
T_M2 = tensor_trace(M2)
T_M3 = tensor_trace(M3)

# Lambdify for fast numpy Gauss-Legendre integration over x, z!
import numpy as np
gl_t, gl_w = np.polynomial.legendre.leggauss(48)
gl_x = 0.5 * (gl_t + 1.0)
gl_wx = 0.5 * gl_w

def make_func(mat):
    return [[sp.lambdify((k0, kz, x, z, Delta_sym), mat[mu][nu], 'numpy') for nu in range(4)] for mu in range(4)]

f_sig = [[sp.lambdify((k0, kz), T_sig[mu][nu], 'numpy') for nu in range(4)] for mu in range(4)]
f_F1 = make_func(T_F1)
f_F2 = make_func(T_F2)
f_M1 = [[sp.lambdify((k0, kz, x, z), T_M1[mu][nu], 'numpy') for nu in range(4)] for mu in range(4)]
f_M2 = [[sp.lambdify((k0, kz, x, z), T_M2[mu][nu], 'numpy') for nu in range(4)] for mu in range(4)]
f_M3 = [[sp.lambdify((k0, kz, x, z), T_M3[mu][nu], 'numpy') for nu in range(4)] for mu in range(4)]

X, Z = np.meshgrid(gl_x, gl_x, indexing='ij')
W2 = np.outer(gl_wx, gl_wx)

def eval_L_dir(k0v, kzv):
    k2v = k0v**2 - kzv**2
    d1 = gl_x + 2*k0v*(1-gl_x) - k2v*(1-gl_x)
    Isig = np.sum(gl_wx * (-3*gl_x / d1))
    Lsig = np.array([[Isig * f_sig[mu][nu](k0v, kzv) for nu in range(4)] for mu in range(4)], dtype=np.complex128)
    dv = X + 2*k0v*(1-X)*Z - k2v*Z*(1-X*Z)
    prop = k2v - 2*k0v
    Llam = np.zeros((4, 4), dtype=np.complex128)
    Lxi = np.zeros((4, 4), dtype=np.complex128)
    for mu in range(4):
        for nu in range(4):
            v1 = f_F1[mu][nu](k0v, kzv, X, Z, dv)
            v2 = f_F2[mu][nu](k0v, kzv, X, Z, dv)
            Llam[mu, nu] = np.sum(W2 * (v1/dv + v2/dv**2)) / prop
            m1 = f_M1[mu][nu](k0v, kzv, X, Z)
            m2 = f_M2[mu][nu](k0v, kzv, X, Z)
            m3 = f_M3[mu][nu](k0v, kzv, X, Z)
            Lxi[mu, nu] = np.sum(W2 * X * (1 - Z) * (m1/dv + m2/dv**2 + m3/dv**3))
    return Lsig, Llam, Lxi

k0t, kzt = 0.7j, 1.3
kv = np.array([k0t, 0.0, 0.0, kzt])
Ls1, Ll1, Lx1 = eval_L_dir(k0t, kzt)
Ls2, Ll2, Lx2 = eval_L_dir(-k0t, -kzt)
Lsf = Ls1 + Ls2.T
Llf = Ll1 + Ll2.T
Lxf = Lx1 + Lx2.T
print("Ward check individually: k.Lsig =", np.linalg.norm(kv * np.array(eta) @ Lsf),
      "k.Llam =", np.linalg.norm(kv * np.array(eta) @ Llf),
      "k.Lxi =", np.linalg.norm(kv * np.array(eta) @ Lxf))
for s_sig, s_lam, s_xi in [(1, 2, 1), (-1, 2, 1), (1, -2, 1), (1, 2, -1), (1, 1, 1), (1, -1, 1), (-1, 1, 1), (1, 1, -1)]:
    Lt = s_sig * Lsf + s_lam * Llf + s_xi * Lxf
    w = (kv * np.array(eta)) @ Lt
    print(f"signs=({s_sig:+d},{s_lam:+d},{s_xi:+d}): |k.L| = {np.linalg.norm(w):.3e}, w={w}")
# Also check tree-level L0 Ward identity!
L0_dir = np.array([[complex(trP0(gam_dn[mu]*(pmks+I4)*gam_dn[nu]).subs({k0:k0t, kz:kzt}))/(k0t**2-kzt**2-2*k0t) for nu in range(4)] for mu in range(4)])
L0_dir2 = np.array([[complex(trP0(gam_dn[mu]*(pmks+I4)*gam_dn[nu]).subs({k0:-k0t, kz:-kzt}))/(k0t**2-kzt**2+2*k0t) for nu in range(4)] for mu in range(4)])
print("tree |k.L0| =", np.linalg.norm((kv * np.array(eta)) @ (L0_dir + L0_dir2.T)))
# Solve least squares for (c_sig, c_lam, c_xi) with c_xi = 1:
A = np.vstack([(kv*np.array(eta)) @ Lsf, (kv*np.array(eta)) @ Llf]).T
b = -((kv*np.array(eta)) @ Lxf)
sol, *_ = np.linalg.lstsq(A, b, rcond=None)
print("Least squares (c_sig, c_lam) for c_xi=1:", sol, "residual:", np.linalg.norm(A@sol - b))
