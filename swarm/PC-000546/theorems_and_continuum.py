#!/usr/bin/env python3
"""
PC-000546 Part I: Symbolic & Numerical Verification of Theorems 1, 2, 3
and 4th-Order Oscillatory Nonlocal PB (Continuum Escape Route for Identical Plates).

Outputs structured summary JSON to data/part1_theorems.json (or argv[1])
and human-readable verification & convergence tables to stdout.
"""
import json
import os
import sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_bvp
from scipy.linalg import solve
from scipy.sparse import lil_matrix, bmat, diags
from scipy.sparse.linalg import spsolve

OUT = {}

# =============================================================================
# 1. SYMBOLIC PROOFS (Theorems 2 & 3 + 4th-order Ostrogradsky-Beltrami Escape)
# =============================================================================
print("=== 1. SYMBOLIC VERIFICATION (SymPy) ===")
x, y, z = sp.symbols('x y z', real=True)
eps_inf, K, lam = sp.symbols('eps_inf K lam', positive=True)
phi = sp.Function('phi')(x, y, z)
Px, Py, Pz = sp.Function('Px')(x, y, z), sp.Function('Py')(x, y, z), sp.Function('Pz')(x, y, z)
DeltaP = sp.Function('DeltaP')

divP = sp.diff(Px, x) + sp.diff(Py, y) + sp.diff(Pz, z)
grad_phi = [sp.diff(phi, x), sp.diff(phi, y), sp.diff(phi, z)]
Pvec = [Px, Py, Pz]
coords = [x, y, z]

L = (-eps_inf/2 * sum(g**2 for g in grad_phi)
     + sum(Pvec[i]*grad_phi[i] for i in range(3))
     - DeltaP(phi)
     + K/(2*eps_inf) * sum(p**2 for p in Pvec)
     + K*lam**2/(2*eps_inf) * divP**2)

T = [[None]*3 for _ in range(3)]
for i in range(3):
    for j in range(3):
        dL_d_djphi = -eps_inf * grad_phi[j] + Pvec[j]
        term_P = (K * lam**2 / eps_inf) * divP * sp.diff(Pvec[j], coords[i])
        T[i][j] = dL_d_djphi * grad_phi[i] + term_P - (L if i == j else 0)

EL_phi = sum(sp.diff(-eps_inf*grad_phi[j]+Pvec[j], coords[j]) for j in range(3)) - sp.diff(L, phi)
EL_P = [sp.diff(K*lam**2/eps_inf * divP, coords[k]) - (grad_phi[k] + K/eps_inf * Pvec[k]) for k in range(3)]

for i in range(3):
    div_Ti = sum(sp.diff(T[i][j], coords[j]) for j in range(3))
    rhs_i = EL_phi * grad_phi[i] + sum(EL_P[k] * sp.diff(Pvec[k], coords[i]) for k in range(3))
    assert sp.simplify(div_Ti - rhs_i) == 0

D_2d = sp.diff(Px * divP, x) + sp.diff(Py * divP, y)
expr = sp.expand(T[2][2] - Px * EL_P[0] - Py * EL_P[1] + (K*lam**2/eps_inf) * D_2d)
dzPz, dxPz, dyPz, dxzPz, dyzPz = sp.symbols('dzPz dxPz dyPz dxzPz dyzPz', real=True)
expr_safe = expr.subs({
    sp.diff(Pz, x, z): dxzPz, sp.diff(Pz, y, z): dyzPz,
    sp.diff(Pz, z): dzPz, sp.diff(Pz, x): dxPz, sp.diff(Pz, y): dyPz,
    sp.diff(phi, z): 0, sp.diff(Px, z): 0, sp.diff(Py, z): 0,
}).subs({Pz: 0, dxPz: 0, dyPz: 0})
divP_Sm = sp.diff(Px, x) + sp.diff(Py, y) + dzPz
target = (DeltaP(phi)
          + eps_inf/2 * (sp.diff(phi, x)**2 + sp.diff(phi, y)**2)
          + K/(2*eps_inf) * (Px**2 + Py**2)
          + K*lam**2/(2*eps_inf) * divP_Sm**2)
assert sp.simplify(expr_safe - target) == 0

# Theorem 3 complex square-root inequality
kr, kap, q = sp.symbols('kr kap q', real=True)
u = kr**2 - kap**2 - q**2
v = 2*kr*kap
assert sp.simplify(sp.expand((u**2 + v**2) - (u + 2*kap**2)**2) - 4*kap**2*q**2) == 0

# Quantitative lower bound on xi from Wang et al. RPP 2026 measurements
# Lorentzian max decay length: kappa_-^{-1} <= sqrt(kappa_D^{-2} + theta * xi^2)
# Exact formula: kappa_-^{-1} = sqrt( (1 + delta^2 + sqrt((1+delta^2)^2 - 4*delta^2/theta)) / 2 ) * kappa_D^{-1}
#Wait: check exact BK26 Eq (20)!
# kappa_-^2 = theta*(1+delta^2)/(2*delta^2) * (1 - sqrt(1 - 4*delta^2/(theta*(1+delta^2)^2)))
#           = 2 / [ (1 + delta^2) * (1 + sqrt(1 - 4*delta^2/(theta*(1+delta^2)^2))) ]
# => (kappa_-^{-1} / kappa_D^{-1})^2 = (1 + delta^2)/2 * [ 1 + sqrt(1 - 4*delta^2/(theta*(1+delta^2)^2)) ] <= 1 + delta^2!
# Exact inversion for delta = kappa_D * lambda = kappa_D * sqrt(theta) * xi given R = kappa_2^{-1} / kappa_D^{-1} > 1:
# Let y = 1/R^2 = kappa_-^2. From delta^2 * y^2 - theta*(1+delta^2)*y + theta = 0:
#   delta^2 * y * (theta - y) = theta * (1 - y) => delta^2 = theta*(1 - y) / (y*(theta - y)) = (R^2 - 1) / (1 - 1/(theta*R^2))!
# => xi = (kappa_D^{-1} / sqrt(theta)) * sqrt( (R^2 - 1) / (1 - 1/(theta * R^2)) )!
def exact_min_xi_lorentzian(kap_D_inv_nm, kap_2_inv_nm, theta=15.7):
    R = kap_2_inv_nm / kap_D_inv_nm
    delta = np.sqrt((R**2 - 1.0) / (1.0 - 1.0 / (theta * R**2)))
    lam_nm = delta * kap_D_inv_nm
    xi_nm = lam_nm / np.sqrt(theta)
    return xi_nm, lam_nm, delta

rpp_bounds = []
for case, kD_inv, k2_inv in [
    ("SiO2 R=2.4 um, c=10 uM (RPP26 Fig 2A)", 96.0, 1021.0),
    ("SiO2 R=1.6 um, c=10 uM (RPP26 Fig 2C)", 96.0, 720.0),
    ("SiO2 R=2.4 um, c=110 uM (RPP26 Fig 2A)", 29.0, 700.0),
    ("dsDNA-SiO2 R=2.4 um, c=10 uM (RPP26 Fig 3A)", 96.0, 1500.0),
]:
    xi_nm, lam_nm, delta = exact_min_xi_lorentzian(kD_inv, k2_inv, theta=15.7)
    rpp_bounds.append({"case": case, "kappa_D_inv_nm": kD_inv, "kappa_2_inv_nm": k2_inv,
                       "required_xi_nm": round(xi_nm, 1), "required_lambda_nm": round(lam_nm, 1)})
    print(f"  Thm 3 RPP26 bound [{case}]: kD^-1={kD_inv} nm, k2^-1={k2_inv} nm => required xi = {xi_nm:.1f} nm (lambda = {lam_nm:.1f} nm)")

OUT["symbolic_verified"] = {"thm2_3d_identity": True, "thm3_complex_pole_ineq": True, "rpp26_xi_bounds": rpp_bounds}

# =============================================================================
# 2. THEOREM 1 NUMERICAL VERIFICATION (Charge Regulation + Wang 2024 Post-Hoc)
# =============================================================================
print("\n=== 2. THEOREM 1: Variational Charge-Regulating PB vs Non-Variational Wang2024 ===")
def solve_1d_cr_pb(h, Gamma, pK_minus_pH, phi_0, consistent=True):
    phi_eff = phi_0 if consistent else 0.0
    def S_of_phi(phi_s):
        expo = np.clip(np.log(10.0)*pK_minus_pH - (phi_s + phi_eff), -100, 100)
        alpha = 1.0 / (1.0 + np.exp(expo))
        return -Gamma * alpha, alpha
    def ode(x, y): return np.vstack([y[1], np.sinh(y[0])])
    def bc(ya, yb):
        S, _ = S_of_phi(ya[0])
        return np.array([ya[1] + S, yb[1]])
    x = np.linspace(0, h/2, 400)
    y0 = np.vstack([-2.0*np.cosh(x-h/2)/np.cosh(h/2), -2.0*np.sinh(x-h/2)/np.cosh(h/2)])
    sol = solve_bvp(ode, bc, x, y0, tol=1e-10, max_nodes=30000)
    assert sol.success
    phi_s, phi_m = sol.y[0, 0], sol.y[0, -1]
    S, alpha = S_of_phi(phi_s)
    L_int = 2.0 * np.trapezoid(-0.5*sol.y[1]**2 - (np.cosh(sol.y[0]) - 1.0), sol.x)
    g_chem = Gamma * (alpha*np.log(alpha) + (1-alpha)*np.log(1-alpha) + alpha*(np.log(10.0)*pK_minus_pH - phi_eff))
    Omega_var = L_int + 2.0*(S*phi_s + g_chem)
    Omega_post = Omega_var + 2.0*S*phi_0
    return Omega_var, Omega_post, np.cosh(phi_m) - 1.0, S

thm1_rows = []
dh = 1e-4
for h0 in [0.5, 1.0, 2.0, 4.0]:
    om_m, _, _, _ = solve_1d_cr_pb(h0 - dh, 10.0, -1.5, -10.0, True)
    om_0, _, pi_mid, S_c = solve_1d_cr_pb(h0, 10.0, -1.5, -10.0, True)
    om_p, _, _, _ = solve_1d_cr_pb(h0 + dh, 10.0, -1.5, -10.0, True)
    pi_th = -(om_p - om_m) / (2*dh)
    _, op_m, _, _ = solve_1d_cr_pb(h0 - dh, 10.0, -1.5, -10.0, False)
    _, op_p, _, _ = solve_1d_cr_pb(h0 + dh, 10.0, -1.5, -10.0, False)
    pi_post = -(op_p - op_m) / (2*dh)
    rel = abs(pi_th - pi_mid) / pi_mid
    thm1_rows.append({"h": h0, "Pi_var_thermo": pi_th, "Pi_var_mid": pi_mid, "rel_err": rel, "Pi_posthoc_Wang24": pi_post})
    print(f"  h={h0:4.1f}: Pi_var_th={pi_th:+.8e}, Pi_var_mid={pi_mid:+.8e}, rel={rel:.2e} | Pi_posthoc={pi_post:+.4e}")
OUT["thm1_cr_pb"] = thm1_rows

# =============================================================================
# 3. 1D CHEBYSHEV: Theorem 2 (Lorentzian) + 4th-Order Oscillatory Escape Route
# =============================================================================
def cheb_diff(N):
    k = np.arange(N + 1)
    x = np.cos(np.pi * k / N)
    c = np.ones(N + 1); c[0] = 2.0; c[-1] = 2.0
    c = c * ((-1.0) ** k)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    th = np.pi * k / N
    w = np.zeros(N + 1); ii = np.arange(1, N); v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = 1.0 / (N**2 - 1); w[-1] = w[0]
        for j in range(1, N // 2): v -= 2.0 * np.cos(2 * j * th[ii]) / (4 * j**2 - 1)
        v -= np.cos(N * th[ii]) / (N**2 - 1)
    else:
        w[0] = 1.0 / N**2; w[-1] = w[0]
        for j in range(1, (N - 1) // 2 + 1): v -= 2.0 * np.cos(2 * j * th[ii]) / (4 * j**2 - 1)
    w[ii] = 2.0 * v / N
    return x[::-1], D[::-1, ::-1], w[::-1]

def solve_nl_1d(h, S1, P1, S2, P2, theta=16.0, lam1_sq=0.36, lam2_4=0.0, N=80, u_init=None):
    xi, D, w_cc = cheb_diff(N)
    w = 0.5 * h * w_cc; Dz = (2.0 / h) * D; D2 = Dz @ Dz
    mu = theta / (theta - 1.0); n = N + 1
    if lam2_4 == 0.0:
        def sys(u, sf=1.0):
            phi, P = u[:n], u[n:]
            pc = np.clip(phi, -40, 40)
            R1 = -(1.0/theta)*(D2@phi) + Dz@P + np.sinh(pc)
            R1[0] = Dz[0]@phi + theta*sf*(S1+P1); R1[-1] = Dz[-1]@phi - theta*sf*(S2+P2)
            R2 = mu*lam1_sq*(D2@P) - mu*P - Dz@phi
            R2[0] = P[0] + sf*P1; R2[-1] = P[-1] - sf*P2
            J = np.zeros((2*n, 2*n))
            J[:n,:n] = -(1.0/theta)*D2 + np.diag(np.cosh(pc)); J[:n,n:] = Dz
            J[0,:]=0; J[0,:n]=Dz[0]; J[n-1,:]=0; J[n-1,:n]=Dz[-1]
            J[n:,:n] = -Dz; J[n:,n:] = mu*lam1_sq*D2 - mu*np.eye(n)
            J[n,:]=0; J[n,n]=1; J[2*n-1,:]=0; J[2*n-1,2*n-1]=1
            return np.concatenate([R1, R2]), J
        u = np.zeros(2*n) if u_init is None else u_init.copy()
        for sf in ([0.3, 1.0] if u_init is None else [1.0]):
            for _ in range(35):
                R, J = sys(u, sf)
                if np.max(np.abs(R)) < 1e-11: break
                du = -solve(J, R)
                mdp = np.max(np.abs(du[:n]))
                u = u + (min(1.0, 2.5/mdp) if mdp > 2.5 else 1.0)*du
        R, _ = sys(u, 1.0)
        phi, P = u[:n], u[n:]; dphi, dP = Dz@phi, Dz@P
        L = -0.5/theta*dphi**2 + P*dphi - (np.cosh(phi)-1) + 0.5*mu*P**2 + 0.5*mu*lam1_sq*dP**2
        Tzz = (-dphi/theta + P)*dphi + mu*lam1_sq*dP**2 - L
        F_eq = np.dot(w, L) + S1*phi[0] + S2*phi[-1]
        return F_eq, Tzz, u, np.max(np.abs(R))
    else:
        def sys(u, sf=1.0):
            phi, P, Q = u[:n], u[n:2*n], u[2*n:]
            pc = np.clip(phi, -40, 40)
            R1 = -(1.0/theta)*(D2@phi) + Dz@P + np.sinh(pc)
            R1[0] = Dz[0]@phi + theta*sf*(S1+P1); R1[-1] = Dz[-1]@phi - theta*sf*(S2+P2)
            R2 = D2@P - Q; R2[0] = P[0] + sf*P1; R2[-1] = P[-1] - sf*P2
            R3 = -mu*lam2_4*(D2@Q) + mu*lam1_sq*Q - mu*P - Dz@phi
            R3[0] = Dz[0]@P; R3[-1] = Dz[-1]@P
            J = np.zeros((3*n, 3*n))
            J[:n,:n] = -(1.0/theta)*D2 + np.diag(np.cosh(pc)); J[:n,n:2*n] = Dz
            J[0,:]=0; J[0,:n]=Dz[0]; J[n-1,:]=0; J[n-1,:n]=Dz[-1]
            J[n:2*n,n:2*n] = D2; J[n:2*n,2*n:] = -np.eye(n)
            J[n,:]=0; J[n,n]=1; J[2*n-1,:]=0; J[2*n-1,2*n-1]=1
            J[2*n:,:n] = -Dz; J[2*n:,n:2*n] = -mu*np.eye(n); J[2*n:,2*n:] = -mu*lam2_4*D2 + mu*lam1_sq*np.eye(n)
            J[2*n,:]=0; J[2*n,n:2*n]=Dz[0]; J[3*n-1,:]=0; J[3*n-1,n:2*n]=Dz[-1]
            return np.concatenate([R1, R2, R3]), J
        u = np.zeros(3*n) if u_init is None else u_init.copy()
        for sf in ([0.25, 0.6, 1.0] if u_init is None else [1.0]):
            for _ in range(35):
                R, J = sys(u, sf)
                if np.max(np.abs(R)) < 1e-10: break
                du = -solve(J, R)
                mdp = np.max(np.abs(du[:n]))
                u = u + (min(1.0, 2.5/mdp) if mdp > 2.5 else 1.0)*du
        R, _ = sys(u, 1.0)
        phi, P, Q = u[:n], u[n:2*n], u[2*n:]; dphi, dP, dQ = Dz@phi, Dz@P, Dz@Q
        L = -0.5/theta*dphi**2 + P*dphi - (np.cosh(phi)-1) + 0.5*mu*P**2 + 0.5*mu*lam1_sq*dP**2 + 0.5*mu*lam2_4*Q**2
        Tzz = (-dphi/theta + P)*dphi + dP*(mu*lam1_sq*dP - mu*lam2_4*dQ) + mu*lam2_4*Q**2 - L
        F_eq = np.dot(w, L) + S1*phi[0] + S2*phi[-1]
        return F_eq, Tzz, u, np.max(np.abs(R))

print("\n=== 3A. 1D CONVERGENCE TABLE: Lorentzian (Thm 2) & 4th-Order Oscillatory Escape ===")
conv_1d = []
for N in [40, 60, 80, 120]:
    Fm_l, _, _, _ = solve_nl_1d(1.0-dh, -2.0, -3.5, -2.0, -3.5, lam1_sq=0.36, lam2_4=0.0, N=N)
    F0_l, T0_l, _, r_l = solve_nl_1d(1.0, -2.0, -3.5, -2.0, -3.5, lam1_sq=0.36, lam2_4=0.0, N=N)
    Fp_l, _, _, _ = solve_nl_1d(1.0+dh, -2.0, -3.5, -2.0, -3.5, lam1_sq=0.36, lam2_4=0.0, N=N)
    pi_th_l = -(Fp_l - Fm_l)/(2*dh); pi_m_l = T0_l[N//2]

    Fm_4, _, _, _ = solve_nl_1d(1.5-dh, -2.5, -2.5, -2.5, -2.5, lam1_sq=-0.38, lam2_4=0.04, N=N)
    F0_4, T0_4, _, r_4 = solve_nl_1d(1.5, -2.5, -2.5, -2.5, -2.5, lam1_sq=-0.38, lam2_4=0.04, N=N)
    Fp_4, _, _, _ = solve_nl_1d(1.5+dh, -2.5, -2.5, -2.5, -2.5, lam1_sq=-0.38, lam2_4=0.04, N=N)
    pi_th_4 = -(Fp_4 - Fm_4)/(2*dh); pi_m_4 = T0_4[N//2]
    row = {"N": N, "lor_Pi_th": pi_th_l, "lor_Tzz": pi_m_l, "lor_rel": abs(pi_th_l-pi_m_l)/abs(pi_m_l),
           "nl4_Pi_th": pi_th_4, "nl4_Tzz": pi_m_4, "nl4_rel": abs(pi_th_4-pi_m_4)/abs(pi_m_4)}
    conv_1d.append(row)
    print(f"  N={N:3d}: Lor(S=-2,P=-3.5,h=1.0) Tzz={pi_m_l:+.10f} (rel={row['lor_rel']:.2e}) | NL4(S=-2.5,P=-2.5,h=1.5) Tzz={pi_m_4:+.10f} (rel={row['nl4_rel']:.2e})")
OUT["conv_1d"] = conv_1d

print("\n=== 3B. 4TH-ORDER OSCILLATORY PHASE DIAGRAM (Identical Plates, lam1_sq=-0.38, lam2_4=0.04, N=80) ===")
# Sweep S in [-4.5, +4.5] for P=0.0 (control), P=-2.5 (water), and P=+2.5 (alcohol)
hs_4 = np.linspace(4.5, 0.4, 42)
nl4_sweep = []
for P0, solv in [(0.0, "zero_pol_control"), (-2.5, "water"), (+2.5, "alcohol")]:
    for S in [-4.5, -3.5, -2.5, -1.5, -0.5, 0.0, +0.5, +1.5, +2.5, +3.5, +4.5]:
        Ts, Fs = [], []
        u_p = None
        for h in hs_4:
            F, T, u_p, res = solve_nl_1d(h, S, P0, S, P0, lam1_sq=-0.38, lam2_4=0.04, N=80, u_init=u_p)
            assert res < 1e-6
            Ts.append(T[40]); Fs.append(F)
        Ts, Fs = np.array(Ts), np.array(Fs)
        F_rel = Fs - Fs[0]
        imin = int(np.argmin(F_rel)); imin_p = int(np.argmin(Ts))
        rec = {"solvent": solv, "P": P0, "S": S, "min_Pi": float(Ts[imin_p]), "h_min_Pi": float(hs_4[imin_p]),
               "min_dF": float(F_rel[imin]), "h_min_dF": float(hs_4[imin]), "attractive": bool(F_rel[imin] < -1e-6)}
        nl4_sweep.append(rec)
        if abs(S) in (0.0, 1.5, 2.5, 3.5, 4.5):
            print(f"  {solv:16s} P={P0:+.1f} S={S:+.1f}: min(Pi)={rec['min_Pi']:+.4e} @h={rec['h_min_Pi']:.2f} | min(dF)={rec['min_dF']:+.4e} @h={rec['h_min_dF']:.2f} | {'ATTRACT' if rec['attractive'] else 'REPEL'}")
OUT["nl4_phase_sweep"] = nl4_sweep

# Exact bulk dispersion poles of NL4: (1/theta)*k^2 + (1-1/theta)*k^2/(1 + lam1_sq*k^2 + lam2_4*k^4) + 1 = 0
_ys_nl4 = np.roots([0.04, -0.38 + 16.0*0.04, 16.0 + 16.0*(-0.38), 16.0])
_ks_nl4 = sorted([np.sqrt(y) if np.sqrt(y).imag > 0 else -np.sqrt(y) for y in _ys_nl4], key=lambda z: z.imag)
OUT["nl4_bulk_poles"] = [
    {"kr": float(k.real), "kappa": float(k.imag), "decay_len_kD": float(1.0 / k.imag),
     "half_period_kD": float(np.pi / abs(k.real)) if abs(k.real) > 1e-6 else None}
    for k in _ks_nl4
]

# =============================================================================
# 4. FULL 3D BISPHERICAL NONLINEAR VERIFICATION OF THEOREM 2 (Identical Spheres)
# =============================================================================
print("\n=== 4. FULL 3D (BISPHERICAL) VERIFICATION OF THEOREM 2 (Two Identical Spheres) ===")
def solve_bispherical_nl_pb(alpha, eta_sep, S, P0, theta=16.0, delta=0.5, Nmu=48, Nth=48, cluster=2.5):
    mu0 = np.arccosh(1.0 + eta_sep / (2.0 * alpha))
    c = alpha * np.sinh(mu0)
    s_mu = np.linspace(0.0, 1.0, Nmu + 1)
    mu_arr = mu0 * (1.0 - (1.0 - s_mu)**cluster)
    s_t = np.linspace(0.0, 1.0, Nth + 1)
    t_face = 0.5 * np.pi * (1.0 - np.cos(np.pi * s_t))
    t_arr = 0.5 * (t_face[:-1] + t_face[1:])
    mu_face = 0.5 * (mu_arr[:-1] + mu_arr[1:])
    dmu_step = mu_arr[1:] - mu_arr[:-1]
    N_tot = (Nmu + 1) * Nth
    def idx(i, j): return i * Nth + j

    A = lil_matrix((N_tot, N_tot))
    V_vec = np.zeros(N_tot); S_vec = np.zeros(N_tot)
    gl_x, gl_w = np.polynomial.legendre.leggauss(4)

    for i in range(Nmu + 1):
        mu_L = mu_arr[0] if i == 0 else mu_face[i - 1]
        mu_R = mu_arr[-1] if i == Nmu else mu_face[i]
        mu_g = 0.5*(mu_L + mu_R) + 0.5*(mu_R - mu_L)*gl_x
        w_mu_g = 0.5*(mu_R - mu_L)*gl_w
        for j in range(Nth):
            t_L, t_R = t_face[j], t_face[j + 1]
            t_g = 0.5*(t_L + t_R) + 0.5*(t_R - t_L)*gl_x
            w_t_g = 0.5*(t_R - t_L)*gl_w
            k = idx(i, j)
            q_mg = np.cosh(mu_g[:, None]) - np.cos(t_g[None, :])
            V_vec[k] = 2.0 * np.pi * (c**3) * np.sum((w_mu_g[:, None] * w_t_g[None, :]) * np.sin(t_g[None, :]) / (q_mg**3))
            if i == Nmu:
                q_sg = np.cosh(mu0) - np.cos(t_g)
                S_vec[k] = 2.0 * np.pi * (c**2) * np.sum(w_t_g * np.sin(t_g) / (q_sg**2))
            diag = 0.0
            if i < Nmu:
                w_p = 2.0 * np.pi * c * np.sum(w_t_g * np.sin(t_g) / (np.cosh(mu_face[i]) - np.cos(t_g))) / dmu_step[i]
                A[k, idx(i + 1, j)] = -w_p; diag += w_p
            if i > 0:
                w_m = 2.0 * np.pi * c * np.sum(w_t_g * np.sin(t_g) / (np.cosh(mu_face[i - 1]) - np.cos(t_g))) / dmu_step[i - 1]
                A[k, idx(i - 1, j)] = -w_m; diag += w_m
            if j < Nth - 1:
                w_tp = 2.0 * np.pi * c * np.sin(t_face[j + 1]) * np.sum(w_mu_g / (np.cosh(mu_g) - np.cos(t_face[j + 1]))) / (t_arr[j + 1] - t_arr[j])
                A[k, idx(i, j + 1)] = -w_tp; diag += w_tp
            if j > 0:
                w_tm = 2.0 * np.pi * c * np.sin(t_face[j]) * np.sum(w_mu_g / (np.cosh(mu_g) - np.cos(t_face[j]))) / (t_arr[j] - t_arr[j - 1])
                A[k, idx(i, j - 1)] = -w_tm; diag += w_tm
            A[k, k] = diag

    A = A.tocsr()
    rhs_psi_bc = S_vec * S; rhs_phi_bc = (delta**2) * S_vec * theta * (S + P0)
    J_lin = bmat([[delta**2 * A + diags((theta*delta**2 + theta) * V_vec), diags(-theta * V_vec)],
                  [diags(V_vec), A]], format='csr')
    u = -spsolve(J_lin, np.concatenate([-rhs_phi_bc, -rhs_psi_bc]))
    for _ in range(25):
        phi = np.clip(u[:N_tot], -40, 40); psi = u[N_tot:]
        sh, ch = np.sinh(phi), np.cosh(phi)
        R = np.concatenate([delta**2 * (A @ phi) - rhs_phi_bc + theta * delta**2 * (V_vec * sh) + theta * V_vec * (phi - psi),
                            (A @ psi) - rhs_psi_bc + V_vec * sh])
        res = np.max(np.abs(R))
        if res < 1e-11: break
        J = bmat([[delta**2 * A + diags((theta*delta**2 * ch + theta) * V_vec), diags(-theta * V_vec)],
                  [diags(V_vec * ch), A]], format='csr')
        du = -spsolve(J, R)
        mdp = np.max(np.abs(du[:N_tot]))
        u = u + (min(1.0, 2.5 / mdp) if mdp > 2.5 else 1.0) * du

    phi, psi = u[:N_tot], u[N_tot:]
    mu_const = theta / (theta - 1.0)
    F_eq = 2.0 * (np.sum(V_vec * (0.5 * phi * np.sinh(phi) - (np.cosh(phi) - 1.0)))
                  + 0.5 * np.sum(S_vec * (mu_const * (phi - psi) * P0 + S * phi)))

    phi_m, psi_m = phi[:Nth], psi[:Nth]
    dS_m = np.zeros(Nth)
    for j in range(Nth):
        t_L, t_R = t_face[j], t_face[j + 1]
        t_g = 0.5*(t_L + t_R) + 0.5*(t_R - t_L)*gl_x; w_t_g = 0.5*(t_R - t_L)*gl_w
        dS_m[j] = 2.0 * np.pi * (c**2) * np.sum(w_t_g * np.sin(t_g) / (1.0 - np.cos(t_g))**2)
    dt_step = t_arr[1:] - t_arr[:-1]
    dphi_dt = (phi_m[1:] - phi_m[:-1]) / dt_step
    dpsi_dt = (psi_m[1:] - psi_m[:-1]) / dt_step
    Ppar_dt = (1.0 / theta) * dphi_dt - dpsi_dt
    w_grad = 2.0 * np.pi * np.sin(t_face[1:-1]) * dt_step

    t_ion = float(np.sum(dS_m * (np.cosh(phi_m) - 1.0)))
    t_E = float(np.sum(w_grad * (0.5 / theta) * (dphi_dt**2)))
    t_Pp = float(np.sum(w_grad * (0.5 * mu_const) * (Ppar_dt**2)))
    t_dP = float(np.sum(dS_m * (0.5 * mu_const / (delta**2)) * ((phi_m - psi_m)**2)))
    return float(F_eq), t_ion + t_E + t_Pp + t_dP, [t_ion, t_E, t_Pp, t_dP], float(res)

dh3 = 1e-3
conv_3d = []
for N in [24, 36, 48, 64, 80, 96]:
    Fm, _, _, _ = solve_bispherical_nl_pb(2.0, 1.0 - dh3, -2.0, -3.0, Nmu=N, Nth=N, cluster=2.5)
    F0, Ft, parts, res = solve_bispherical_nl_pb(2.0, 1.0, -2.0, -3.0, Nmu=N, Nth=N, cluster=2.5)
    Fp, _, _, _ = solve_bispherical_nl_pb(2.0, 1.0 + dh3, -2.0, -3.0, Nmu=N, Nth=N, cluster=2.5)
    Fth = -(Fp - Fm) / (2 * dh3)
    rel = abs(Fth - Ft) / Ft
    conv_3d.append({"N": N, "F_thermo": Fth, "F_Thm2": Ft, "rel_err": rel, "parts": parts, "res": res})
    print(f"  3D Conv N={N:2d}x{N:2d}: F_thermo={Fth:+.6f}, F_Thm2={Ft:+.6f}, rel={rel:.2e} | [ion={parts[0]:.4f}, E={parts[1]:.4f}, Pp={parts[2]:.4f}, dP={parts[3]:.4f}]")
# Richardson extrapolation from N=80 & N=96
Fth_rich = (96**2 * conv_3d[-1]["F_thermo"] - 80**2 * conv_3d[-2]["F_thermo"]) / (96**2 - 80**2)
Ft_rich  = (96**2 * conv_3d[-1]["F_Thm2"]   - 80**2 * conv_3d[-2]["F_Thm2"])   / (96**2 - 80**2)
print(f"  Richardson (80->96): F_thermo_extrap={Fth_rich:+.6f}, F_Thm2_extrap={Ft_rich:+.6f}, rel_err={abs(Fth_rich-Ft_rich)/Ft_rich:.2e}")
OUT["thm2_3d_conv"] = {"grid_rows": conv_3d, "rich_F_thermo": Fth_rich, "rich_F_Thm2": Ft_rich, "rich_rel_err": abs(Fth_rich-Ft_rich)/Ft_rich}

cases_3d = []
for S, P0, lbl in [(-2.0, -3.0, "water_anionic"), (+2.0, -3.0, "water_cationic"), (-1.5, -5.0, "near_phis_zero"), (0.0, -3.0, "neutral_polar")]:
    Fm, _, _, _ = solve_bispherical_nl_pb(2.0, 1.0 - dh3, S, P0, Nmu=64, Nth=64, cluster=2.5)
    F0, Ft, parts, res = solve_bispherical_nl_pb(2.0, 1.0, S, P0, Nmu=64, Nth=64, cluster=2.5)
    Fp, _, _, _ = solve_bispherical_nl_pb(2.0, 1.0 + dh3, S, P0, Nmu=64, Nth=64, cluster=2.5)
    Fth = -(Fp - Fm) / (2 * dh3)
    cases_3d.append({"case": lbl, "S": S, "P": P0, "F_thermo": Fth, "F_Thm2": Ft, "rel_err": abs(Fth-Ft)/Ft, "parts": parts})
    print(f"  3D Case {lbl:16s} (S={S:+.1f}, P={P0:+.1f}): F_th={Fth:+.5f}, F_Thm2={Ft:+.5f}, rel={abs(Fth-Ft)/Ft:.2e}")
OUT["thm2_3d_cases"] = cases_3d

# =============================================================================
# 5. THEOREM 3 SCOPE ILLUSTRATION: INHOMOGENEOUS SURFACE-ENHANCED lambda(z)
# =============================================================================
print("\n=== 5. THEOREM 3 SCOPE CHECK: Inhomogeneous lam(z) = 0.25 + 4.0*(e^{-z/Ls} + e^{-(h-z)/Ls}) (theta=16) ===")
def solve_inhom_phi_m(h, S, P0, lam_bulk, lam_surf, L_s, theta=16.0, nonlinear=False, N=80):
    xi, D, _ = cheb_diff(N)
    z = 0.5 * h * (1.0 + xi); Dz = (2.0 / h) * D; D2 = Dz @ Dz
    mu = theta / (theta - 1.0); n = N + 1
    lam = np.full_like(z, lam_bulk) + (lam_surf * (np.exp(-z / L_s) + np.exp(-(h - z) / L_s)) if L_s > 0 else 0.0)
    lam2 = lam**2; d_lam2 = Dz @ lam2
    def sys_fn(u):
        phi, P = u[:n], u[n:]
        ion_rhs = np.sinh(np.clip(phi, -35, 35)) if nonlinear else phi
        ion_jac = np.cosh(np.clip(phi, -35, 35)) if nonlinear else np.ones(n)
        R1 = -(1.0/theta)*(D2@phi) + Dz@P + ion_rhs
        R1[0] = (1.0/theta)*(Dz[0]@phi) - P[0] + S; R1[-1] = -(1.0/theta)*(Dz[-1]@phi) + P[-1] + S
        R2 = mu*(lam2*(D2@P) + d_lam2*(Dz@P)) - mu*P - Dz@phi
        R2[0] = P[0] + P0; R2[-1] = P[-1] - P0
        J = np.zeros((2*n, 2*n))
        J[:n,:n] = -(1.0/theta)*D2 + np.diag(ion_jac); J[:n,n:] = Dz
        J[0,:]=0; J[0,:n]=(1.0/theta)*Dz[0]; J[0,n]=-1.0
        J[n-1,:]=0; J[n-1,:n]=-(1.0/theta)*Dz[-1]; J[n-1,2*n-1]=1.0
        J[n:,:n] = -Dz; J[n:,n:] = mu*(np.diag(lam2)@D2 + np.diag(d_lam2)@Dz) - mu*np.eye(n)
        J[n,:]=0; J[n,n]=1.0; J[2*n-1,:]=0; J[2*n-1,2*n-1]=1.0
        return np.concatenate([R1, R2]), J
    u = np.zeros(2*n)
    for _ in range(25 if nonlinear else 2):
        R, J = sys_fn(u)
        if np.max(np.abs(R)) < 1e-11: break
        du = -solve(J, R)
        u += du * min(1.0, 2.5 / max(1e-12, np.max(np.abs(du[:n]))))
    return float(abs(u[N//2]))

hs_inh = [2.0, 4.0, 6.0, 8.0, 10.0, 14.0]
inhom_rows = []
for name, lb, ls, Ls, nl in [
    ("homog_bulk_lin",    0.25, 0.0, 0.0, False),
    ("homog_bulk_nonlin", 0.25, 0.0, 0.0, True),
    ("inhom_Ls1_lin",     0.25, 4.0, 1.0, False),
    ("inhom_Ls3_lin",     0.25, 4.0, 3.0, False),
    ("inhom_Ls8_lin",     0.25, 4.0, 8.0, False),
    ("homog_surf_lin",    4.25, 0.0, 0.0, False),
]:
    pms = [solve_inhom_phi_m(h, -1.0, -2.0, lb, ls, Ls, nonlinear=nl, N=80) for h in hs_inh]
    decs = [float(-0.5*(hs_inh[i+1]-hs_inh[i])/np.log(pms[i+1]/pms[i])) for i in range(len(hs_inh)-1)]
    inhom_rows.append({"case": name, "L_s": Ls, "nonlinear": nl, "h_grid": hs_inh, "eff_decay_len_kD": decs})
    print(f"  {name:18s}: " + "  ".join(f"{hs_inh[i]:.0f}->{hs_inh[i+1]:.0f}:{d:.3f}" for i, d in enumerate(decs)))
OUT["thm3_inhom_lam_scope"] = inhom_rows

out_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "part1_theorems.json")
os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
with open(out_path, "w") as f:
    json.dump(OUT, f, indent=2)
print(f"\nSaved {out_path} successfully!")
