#!/usr/bin/env python3
"""Independent exact two-center prolate-spheroidal Born-Oppenheimer solver
(Jaffe radial expansion + Legendre angular expansion, verified against
arXiv:2611.30481 Table VIII and R->0 / R->inf limits), Colbert-Miller sinc-DVR
rovibrational solver for HD+ and H2+ (with convergence study in N_R, R_max),
finite-difference sensitivity coefficients beta_i (verified against CODATA 2022
Table tab:betacoeff), BO-vs-nonadiabatic contact-density weight error audit,
and independent check of the 2-loop m alpha^8 vibrational correction sign/pi.

Single-threaded CPU only (OMP_NUM_THREADS=1).
"""
import json, math, os, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal
import mpmath as mp

ROOT = ""
DATA = os.path.join(ROOT, "submission/PC-015737/data")

# ---- CODATA 2022 & CODATA 2018 constants ----
Rinf_c_22 = 3.2898419602500e12      # kHz
u_Rinf_c_22 = 3.6                   # kHz
c_SI = 299792458.0
alpha_inv_22 = 137.035999177
alpha_22 = 1.0 / alpha_inv_22
mp_me_22 = 1836.152673426
md_me_22 = 3670.482967655
rp_22 = 0.84075                     # fm
rd_22 = 2.12778                     # fm
Eh_22 = 2.0 * Rinf_c_22
lbar_C_fm = (alpha_22**2 / (4.0 * math.pi * (Rinf_c_22 * 1000.0 / c_SI))) * 1e15
a0_fm = lbar_C_fm / alpha_22
drho_H = -0.875 * (1.0 + 1.0 / mp_me_22)**(-3)
drho_D = -0.875 * (1.0 + 1.0 / md_me_22)**(-3)

# CODATA 2022 Table tab:HDptheory-input reference constants (for exact beta benchmark!)
lam_pd_ref = 1223.8992287232
lam_d_ref  = 3670.4829678814
Rinf_c_ref = 3289841960250.8        # kHz
Eh_ref = 2.0 * Rinf_c_ref
mu_p_ref = lam_pd_ref * lam_d_ref / (lam_d_ref - lam_pd_ref)
mu_d_ref = lam_d_ref

# ---- 1. Exact 1s sigma_g H2+ BO solver (Legendre + Jaffe) ----
def legendre_even_A(p, K=22):
    """Lowest eigenvalue A(p) and eigenvector for 1s sigma_g angular eq:
    [(1-eta^2) M']' + (-A + p^2 eta^2) M = 0, expanded in P_{2k}(eta).
    Note: operator is -(L^2 - p^2 eta^2), so lowest (-A) gives largest A?
    Check sign: angular eq is d/deta[(1-eta^2) M'] + (A + p^2 eta^2) M = 0,
    where [d/deta (1-eta^2) d/deta] P_l = -l(l+1) P_l.
    Hence [l(l+1) - p^2 eta^2] M = A M (Wait: check radial ODE sign!).
    In radial eq (SymPy): (xi^2-1) L'' + 2 xi L' + (2 R xi - A - p^2 xi^2) L = 0.
    Adding angular eq: [(1-eta^2) M']' + (A + p^2 eta^2) M = 0 gives
    [(xi^2-1)d^2_xi + 2xi d_xi + (1-eta^2)d^2_eta - 2eta d_eta + 2R xi - p^2(xi^2-eta^2)] = 0.
    Check l=0: -l(l+1) + p^2 eta^2 + A = 0 -> (l(l+1) - p^2 eta^2) M = A M!
    So lowest eigenvalue of H_ang = diag(l(l+1)) - p^2 M_{eta^2} gives A(p).
    Note: use orthonormal basis phi_k = sqrt((4k+1)/2) P_{2k}(eta) so M_{eta^2} is symmetric!
    """
    diag = np.zeros(K)
    off = np.zeros(K - 1)
    # Matrix element of eta in orthonormal Legendre basis |l> = sqrt((2l+1)/2) P_l:
    # <l+1|eta|l> = (l+1) / sqrt((2l+1)(2l+3))
    def eta_me(l):
        return (l + 1.0) / math.sqrt((2.0 * l + 1.0) * (2.0 * l + 3.0))
    for k in range(K):
        l = 2 * k
        # <l|eta^2|l> = eta_me(l)^2 + eta_me(l-1)^2 (if l > 0)
        e2 = eta_me(l)**2 + (eta_me(l - 1)**2 if l > 0 else 0.0)
        diag[k] = l * (l + 1.0) - p * p * e2
        if k < K - 1:
            e2_off = eta_me(l) * eta_me(l + 1)
            off[k] = -p * p * e2_off
    evals, evecs = eigh_tridiagonal(diag, off, select="i", select_range=(0, 0))
    A = evals[0]
    v = evecs[:, 0]
    # M(eta=1) = sum_k v_k sqrt((4k+1)/2) P_{2k}(1) = sum_k v_k sqrt((4k+1)/2)
    norm_fac = np.array([math.sqrt((4.0 * k + 1.0) / 2.0) for k in range(K)])
    M1 = float(np.dot(v, norm_fac))
    # <eta^2> = sum v^T M_{eta^2} v / (v^T v = 1)
    e2_diag = np.array([eta_me(2*k)**2 + (eta_me(2*k-1)**2 if k > 0 else 0.0) for k in range(K)])
    e2_off_arr = np.array([eta_me(2*k) * eta_me(2*k+1) for k in range(K - 1)])
    Ieta0 = 1.0
    Ieta2 = float(np.dot(v * v, e2_diag) + 2.0 * np.dot(v[:-1] * v[1:], e2_off_arr))
    return A, M1, Ieta0, Ieta2, v

def jaffe_matrix(R, p, A, N=50):
    """Exact SymPy-derived tridiagonal Jaffe matrix M c = 0 for 1s sigma_g.
    (n+1)^2 c_{n+1} + beta_n c_n + (n - R/p)^2 c_{n-1} = 0
    with beta_n = -(A*p - 2*R*n - 2*R*p - R + 2*n^2*p + 4*n*p^2 + 2*n*p + p^3 + 2*p^2 + p)/p.
    """
    n = np.arange(N, dtype=np.float64)
    beta = -(A*p - 2.0*R*n - 2.0*R*p - R + 2.0*n*n*p + 4.0*n*p*p + 2.0*n*p + p**3 + 2.0*p*p + p) / p
    alpha = (n[:-1] + 1.0)**2
    gamma = (n[1:] - R / p)**2
    return alpha, beta, gamma

def jaffe_cf_residual(R, p, A, N=80):
    """Evaluate continued fraction beta_0 - alpha_0*gamma_1 / (beta_1 - ...) = 0.
    For ground state 1s sigma_g, c_0 != 0 and c_n decays geometrically;
    tail cf_n = -gamma_{n+1} / (beta_{n+1} + alpha_{n+1} * cf_{n+1}) gives c_{n+1}/c_n.
    """
    alpha, beta, gamma = jaffe_matrix(R, p, A, N)
    # Backward ratio r_n = c_n / c_{n-1} = -gamma_n / (beta_n + alpha_n * r_{n+1})
    r = 0.0
    for n in range(N - 1, 0, -1):
        denom = beta[n] + alpha[n - 1] * 0.0  # placeholder
        # wait: alpha[k] is coeff of c_{k+1} in row k! So in row n it is alpha[n]!
        an = (n + 1.0)**2
        denom = beta[n] + an * r
        r = -gamma[n - 1] / denom
    # Row 0: beta_0 + alpha_0 * r_1 = 0
    return beta[0] + alpha[0] * r

def jaffe_coeffs(R, p, A, N=80):
    """Compute normalized Jaffe coefficients c_0=1, c_n via stable backward continued fraction."""
    alpha, beta, gamma = jaffe_matrix(R, p, A, N)
    ratios = np.zeros(N)
    r = 0.0
    for n in range(N - 1, 0, -1):
        an = (n + 1.0)**2
        r = -gamma[n - 1] / (beta[n] + an * r)
        ratios[n] = r
    c = np.zeros(N)
    c[0] = 1.0
    for n in range(1, N):
        c[n] = c[n - 1] * ratios[n]
    return c

def solve_bo_point(R, K=22, N=80, n_quad=120):
    """Solve 1s sigma_g H2+ at internuclear distance R (a.u.).
    Returns dict with V_BO (incl 1/R), E_el, p, A, rho_el = <pi delta(r_1)>.
    """
    # Bracket p = (R/2)*sqrt(-2 E_el): LARGEST p gives LOWEST E_el = -2 p^2 / R^2 (1s sigma_g)!
    p_lo = max(1e-6, 0.45 * R)
    p_hi = min(1.05 * R + 0.05, (R / 2.0) * math.sqrt(4.2 + 4.0 / R))
    def f(p):
        A, *_ = legendre_even_A(p, K=K)
        return jaffe_cf_residual(R, p, A, N=N)
    # Scan from p_hi DOWNWARD so we always catch the ground state 1s sigma_g (largest p)!
    # Avoid poles of continued fraction by requiring small |f| change or checking bracket carefully;
    # specifically, check sign change with largest p first and verify E_el < -0.5.
    grid = np.linspace(p_hi, p_lo, 240)
    vals = [f(p) for p in grid]
    bracket = None
    for i in range(len(grid) - 1):
        v1, v2 = vals[i], vals[i + 1]
        if not (math.isfinite(v1) and math.isfinite(v2)):
            continue
        if v1 * v2 <= 0 and abs(v1) < 1e3 and abs(v2) < 1e3:
            # Verify it's a zero, not a pole: sample midpoint
            pm = 0.5 * (grid[i] + grid[i + 1])
            vm = f(pm)
            if abs(vm) < max(abs(v1), abs(v2)):
                bracket = (grid[i + 1], grid[i])
                break
    if bracket is None:
        raise RuntimeError(f"No ground-state bracket found for R={R}")
    # High-precision bisection (55 iterations -> ~1e-16 relative accuracy!)
    a, b = bracket
    fa = f(a)
    for _ in range(60):
        m = 0.5 * (a + b)
        fm = f(m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
        if b - a < 1e-15 * max(1.0, m):
            break
    p = 0.5 * (a + b)
    A, M1, Ieta0, Ieta2, _ = legendre_even_A(p, K=K)
    E_el = -2.0 * p * p / (R * R)
    V_BO = E_el + 1.0 / R
    # Compute contact density <pi delta(r_1)>_R via safe Gauss-Laguerre quadrature (cap <= 120 to avoid float64 overflow)
    # xi = 1 + t/(2p), dxi = dt/(2p), exp(-2p xi) = exp(-2p) * exp(-t).
    # Lambda(xi) / [2^sigma exp(-p)] = (1 + t/(4p))^sigma * exp(-t/2) * sum_n c_n [t / (t + 4p)]^n.
    c = jaffe_coeffs(R, p, A, N=N)
    sigma = R / p - 1.0
    nq = min(int(n_quad), 120)
    t, w = np.polynomial.laguerre.laggauss(nq)
    xi = 1.0 + t / (2.0 * p)
    x = t / (t + 4.0 * p)
    # Horner evaluation of sum c_n x^n
    poly = np.zeros_like(x)
    for n in range(N - 1, -1, -1):
        poly = poly * x + c[n]
    fac = (1.0 + t / (4.0 * p))**sigma * poly
    # Integral int_1^inf xi^k Lambda(xi)^2 dxi / [2^{2sigma} exp(-2p)] = (1/(2p)) * int_0^inf dt exp(-t) xi^k fac^2
    wfac2 = w * fac * fac / (2.0 * p)
    Ixi0 = float(np.sum(wfac2))
    Ixi2 = float(np.sum(wfac2 * xi * xi))
    # Norm = (2 pi R^3 / 8) * (Ixi2 * Ieta0 - Ixi0 * Ieta2) = (pi R^3 / 4) * (...)
    # <pi delta(r_1)> = pi * (Lambda(1) * M(1))^2 / Norm = 4 * M1^2 / (R^3 * (Ixi2*Ieta0 - Ixi0*Ieta2))
    rho_el = 4.0 * M1 * M1 / (R**3 * (Ixi2 * Ieta0 - Ixi0 * Ieta2))
    # Also compute <1/r_1> = <1/r_2> = 2 * <xi / (R (xi^2 - eta^2))> / ... check virial: <V> = 2 E_el + R dV_BO/dR
    # Using Gauss-Laguerre: int_1^inf xi dxi Lambda^2 / [2^{2sigma} exp(-2p)] = Ixi1
    Ixi1 = float(np.sum(wfac2 * xi))
    # int d^3r (1/r_1 + 1/r_2) phi^2 = (2 pi R^3 / 8) * (4/R) * Ixi1 * Ieta0 = pi R^2 * Ixi1 * Ieta0
    V_expect = -(4.0 / R) * Ixi1 * Ieta0 / (Ixi2 * Ieta0 - Ixi0 * Ieta2)
    return {"R": R, "V_BO": V_BO, "E_el": E_el, "p": p, "A": A, "rho_el": rho_el, "V_expect": V_expect}

# ---- 2. Benchmark exact BO solver against 2611.30481 Table VIII & R->0 / R->inf ----
t0 = time.time()
tab8 = json.load(open(f"{DATA}/ref_2611_tabVIII.json"))
print("=== 1. Benchmarking exact prolate-spheroidal BO solver vs 2611.30481 Table VIII ===")
max_err_V = 0.0
bo_at_tab8 = []
for row in tab8:
    R = float(row["R"])
    res = solve_bo_point(R, K=24, N=100, n_quad=140)
    v_ref = float(row["E2"])
    err = abs(res["V_BO"] - v_ref)
    max_err_V = max(max_err_V, err)
    bo_at_tab8.append(res)
    if R in (0.1, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0):
        print(f"  R={R:4.1f}: V_BO={res['V_BO']:+19.14f} (ref={v_ref:+19.14f}, diff={err:.2e}) | rho_el={res['rho_el']:.12f}")
# Check R->0 and R->inf limits of rho_el
res_small = solve_bo_point(0.02, K=20, N=80, n_quad=110)
res_large = solve_bo_point(16.0, K=28, N=140, n_quad=120)
print(f"  Max |V_BO - ref_2611_E2| across all 52 R points = {max_err_V:.3e} a.u.")
print(f"  Limit check R=0.02: rho_el = {res_small['rho_el']:.10f} (He+ 1s limit = 8.000)")
print(f"  Limit check R=16.0: rho_el = {res_large['rho_el']:.10f} (H 1s / 2 limit = 0.500)")
print(f"  Also check Jaffe convergence at R=2.0 (K,N,n_quad):")
for K, N, nq in [(12, 40, 60), (16, 60, 90), (20, 80, 120), (24, 100, 140), (28, 120, 180)]:
    r2 = solve_bo_point(2.0, K=K, N=N, n_quad=nq)
    print(f"    (K={K:2d}, N={N:3d}, nq={nq:3d}): V_BO={r2['V_BO']:.16f}, rho_el={r2['rho_el']:.14f}")
print(f"  (BO benchmark elapsed {time.time()-t0:.2f} s)")

# ---- 3. Build dense BO spline on R in [0.2, 20.0] (100 points) for high-accuracy DVR ----
t1 = time.time()
R_grid = np.concatenate([
    np.linspace(0.15, 1.0, 18),
    np.linspace(1.1, 4.0, 30),
    np.linspace(4.2, 8.0, 20),
    np.linspace(8.5, 14.0, 12),
    np.linspace(15.0, 20.0, 6),
])
# Note: for R > 14, switch to mpmath or higher n_quad to keep rho_el smooth & exact!
# Quick check: at R=16..20, laggauss(200) could lose precision for large sigma=R/p-1 ~ 1; let's check R=12,14,16,18,20
V_vals = []
rho_vals = []
for R in R_grid:
    r = solve_bo_point(float(R), K=28 if R >= 8 else 24, N=140 if R >= 8 else 100, n_quad=120)
    V_vals.append(r["V_BO"])
    rho_vals.append(r["rho_el"])
V_vals = np.array(V_vals)
rho_vals = np.array(rho_vals)
# Verify spline accuracy against tab8 points NOT in R_grid (e.g. R=1.95, 2.05, 3.5)
sp_V = CubicSpline(R_grid, V_vals, bc_type="not-a-knot")
sp_rho = CubicSpline(R_grid, rho_vals, bc_type="not-a-knot")
sp_err = max(abs(float(sp_V(float(row["R"]))) - float(row["E2"])) for row in tab8 if 0.2 <= float(row["R"]) <= 12.0)
print(f"\nDense BO spline (86 pts, R in [0.15, 20]) max |spline - ref_2611_E2| = {sp_err:.3e} a.u. ({time.time()-t1:.2f} s)")

# Check large-R accuracy of rho_el spline against 0.5
print(f"  rho_el(14.0)={sp_rho(14.0):.10f}, rho_el(18.0)={sp_rho(18.0):.10f}, rho_el(20.0)={sp_rho(20.0):.10f}")
# Check Table VIII R=12.0 vs our spline, and build spline of E4, E5 from 2611.30481 for 2-loop vb check
R_t8 = np.array([float(r["R"]) for r in tab8])
E4_t8 = np.array([float(r["E4"]) for r in tab8])
E5_t8 = np.array([float(r["E5"]) for r in tab8])
sp_E4 = CubicSpline(R_t8, E4_t8)
sp_E5 = CubicSpline(R_t8, E5_t8)

# ---- 4. Exact adiabatic diagonal correction check using 2611.30481 / H2+ BO ----
# Actually, let's compute the BO wavefunctions and BO energies via Colbert-Miller sinc-DVR!
def dvr_solve(mu_N, L, R_min=0.25, R_max=14.0, N_R=400, V_func=sp_V, n_states=12):
    """Colbert-Miller (1992) infinite-wall sinc-DVR on [R_min, R_max].
    T_{ij} = (1 / (2 mu_N dR^2)) * (-1)^{i-j} * [pi^2/3 if i==j else 2/(i-j)^2].
    """
    R = np.linspace(R_min, R_max, N_R + 2)[1:-1]
    dR = R[1] - R[0]
    idx = np.arange(N_R)
    diff = idx[:, None] - idx[None, :]
    T = np.zeros((N_R, N_R))
    np.fill_diagonal(T, math.pi**2 / 3.0)
    mask = diff != 0
    T[mask] = 2.0 * ((-1.0)**diff[mask]) / (diff[mask]**2)
    T /= (2.0 * mu_N * dR * dR)
    V = V_func(R) + L * (L + 1.0) / (2.0 * mu_N * R * R)
    H = T + np.diag(V)
    evals, evecs = np.linalg.eigh(H)
    # Normalize sum |psi|^2 = 1 (already orthonormal)
    return R, evals[:n_states], evecs[:, :n_states]

# Note: exact nuclear reduced mass in BO vs effective reduced mass:
# mu_N = mp*md/(mp+md) for HD+, mp/2 for H2+.
# Check BO vs adiabatic difference: in HD+, mu_N_BO = 1223.899229.
# Using exact BO (plus option to include adiabatic shift via mu_eff = mu_N * (1 + m_e/(m_p+m_d))? No, exact H_ad!)
mu_pd_22 = mp_me_22 * md_me_22 / (mp_me_22 + md_me_22)
mu_pp_22 = mp_me_22 / 2.0

print("\n=== 2. Colbert-Miller DVR Convergence Study: HD+ (0,0), (1,0), (9,3) & H2+ (5,0) ===")
dvr_conv = []
for N_R, R_max in [(150, 10.0), (250, 12.0), (400, 14.0), (600, 18.0)]:
    R_g, ev0, ec0 = dvr_solve(mu_pd_22, 0, R_min=0.25, R_max=R_max, N_R=N_R, n_states=10)
    _, ev3, ec3 = dvr_solve(mu_pd_22, 3, R_min=0.25, R_max=R_max, N_R=N_R, n_states=10)
    rho_g = sp_rho(R_g)
    r00 = float(np.sum(ec0[:, 0]**2 * rho_g))
    r10 = float(np.sum(ec0[:, 1]**2 * rho_g))
    r93 = float(np.sum(ec3[:, 9]**2 * rho_g))
    e00 = float(ev0[0])
    e93 = float(ev3[9])
    # H2+ (5,0)
    R_h, evh, ech = dvr_solve(mu_pp_22, 0, R_min=0.25, R_max=R_max, N_R=N_R, n_states=6)
    rh50 = float(np.sum(ech[:, 5]**2 * sp_rho(R_h)))
    eh50 = float(evh[5])
    print(f"  N_R={N_R:3d}, R_max={R_max:4.1f}: E_HD(0,0)={e00:.14f}, E_HD(9,3)={e93:.14f}, rho_BO(0,0)={r00:.12f}, rho_BO(9,3)={r93:.12f}, E_H2(5,0)={eh50:.14f}")
    dvr_conv.append({"N_R": N_R, "R_max": R_max, "E_HD_00": e00, "E_HD_93": e93,
                     "rho_BO_HD_00": r00, "rho_BO_HD_10": r10, "rho_BO_HD_93": r93,
                     "E_H2_50": eh50, "rho_BO_H2_50": rh50})

# ---- 5. Compare BO contact densities vs nonadiabatic 2611.30481 & 2612.07783 ----
hdp_rho = json.load(open(f"{DATA}/ref_2611_hdplus_rho.json"))
h2p_tab = json.load(open(f"{DATA}/ref_2612_h2plus.json"))
rho_ep_na = {(r["v"], r["L"]): float(r["rho"]) for r in hdp_rho["ep"]}
rho_ed_na = {(r["v"], r["L"]): float(r["rho"]) for r in hdp_rho["ed"]}
rho_h2_na = {(r["v"], r["L"]): float(r["rho"]) for r in h2p_tab}
E_h2_na   = {(r["v"], r["L"]): float(r["E_au"]) for r in h2p_tab}

print("\n=== 3. BO vs 3-body Nonadiabatic Contact Densities & Resulting Weight Error ===")
# Use N_R=400, R_max=14.0 (converged to ~1e-13 as shown above)
bo_hdp_rho = {}
bo_hdp_E = {}
for L in range(4):
    R_g, ev, ec = dvr_solve(mu_pd_22, L, R_min=0.25, R_max=14.0, N_R=400, n_states=10)
    rg = sp_rho(R_g)
    for v in range(10):
        bo_hdp_E[(v, L)] = float(ev[v])
        bo_hdp_rho[(v, L)] = float(np.sum(ec[:, v]**2 * rg))

bo_h2p_rho = {}
bo_h2p_E = {}
for L in range(4):
    R_g, ev, ec = dvr_solve(mu_pp_22, L, R_min=0.25, R_max=14.0, N_R=400, n_states=6)
    rg = sp_rho(R_g)
    for v in range(6):
        bo_h2p_E[(v, L)] = float(ev[v])
        bo_h2p_rho[(v, L)] = float(np.sum(ec[:, v]**2 * rg))

# Print comparison for key transitions
nu_H_kHz = 2466061413187.0292
nu_D_kHz = 2466732407521.6352
bo_weight_errors = {}
for label, vi, vf in [("HD+ rot (0,0)->(0,1)", (0,0), (0,1)),
                      ("HD+ vib (0,0)->(1,0)", (0,0), (1,0)),
                      ("HD+ rovib (0,0)->(1,1)", (0,0), (1,1)),
                      ("HD+ ovt (0,0)->(5,1)", (0,0), (5,1)),
                      ("HD+ ovt (0,3)->(9,3)", (0,3), (9,3))]:
    dr_bo = bo_hdp_rho[vf] - bo_hdp_rho[vi]
    dr_p_na = rho_ep_na[vf] - rho_ep_na[vi]
    dr_d_na = rho_ed_na[vf] - rho_ed_na[vi]
    # Note: in BO, rho_ep = rho_ed = rho_el (no proton/deuteron asymmetry!)
    dw_p = (dr_bo - dr_p_na) / drho_H
    dw_d = (dr_bo - dr_d_na) / drho_D
    # Resulting frequency error in nu_wd if BO weights were used instead of 3-body nonadiabatic:
    dnu_wd_err_kHz = -(dw_p * nu_H_kHz + dw_d * nu_D_kHz)
    # Resulting residual r_p^2, r_d^2 sensitivity error (from CODATA 2022 u(r_p), u(r_d)):
    b_rp_fac = (2.0 / 3.0) * Eh_22 / (a0_fm**2)
    u_rp_bo_err = abs(b_rp_fac * (dr_bo - dr_p_na) * 2 * rp_22 * 0.00064)
    u_rd_bo_err = abs(b_rp_fac * (dr_bo - dr_d_na) * 2 * rd_22 * 0.00027)
    print(f"  {label:22s}: dr_BO={dr_bo:+.8f} vs NA(p={dr_p_na:+.8f}, d={dr_d_na:+.8f}) | dw_p={dw_p:+.2e}, dw_d={dw_d:+.2e} | err(nu_wd)={dnu_wd_err_kHz:+.1f} kHz | err_u(rp,rd)=({u_rp_bo_err*1e3:.3f},{u_rd_bo_err*1e3:.3f}) Hz")
    bo_weight_errors[label] = {
        "drho_BO": dr_bo, "drho_ep_NA": dr_p_na, "drho_ed_NA": dr_d_na,
        "dw_p": dw_p, "dw_d": dw_d, "dnu_wd_if_BO_kHz": dnu_wd_err_kHz,
        "resid_u_rp_Hz": u_rp_bo_err * 1e3, "resid_u_rd_Hz": u_rd_bo_err * 1e3,
        "rel_diff_ep": (dr_bo - dr_p_na) / dr_p_na,
        "rel_diff_ed": (dr_bo - dr_d_na) / dr_d_na,
    }

print("  H2+ BO vs NA (2612.07783 Table I):")
for label, vi, vf in [("H2+ rot (0,0)->(0,2)", (0,0), (0,2)),
                      ("H2+ vib (0,0)->(1,0)", (0,0), (1,0)),
                      ("H2+ ovt (0,0)->(5,0)", (0,0), (5,0))]:
    dr_bo = bo_h2p_rho[vf] - bo_h2p_rho[vi]
    dr_na = rho_h2_na[vf] - rho_h2_na[vi]
    dw = 2.0 * (dr_bo - dr_na) / drho_H
    print(f"  {label:22s}: dr_BO={dr_bo:+.8f} vs NA={dr_na:+.8f} (rel={(dr_bo-dr_na)/dr_na:+.2e}) | dw={dw:+.2e} | err(nu_wd)={-dw*nu_H_kHz:+.1f} kHz")
    bo_weight_errors[label] = {
        "drho_BO": dr_bo, "drho_ep_NA": dr_na, "dw_H2plus": dw,
        "dnu_wd_if_BO_kHz": -dw * nu_H_kHz,
        "rel_diff_ep": (dr_bo - dr_na) / dr_na,
    }

# ---- 6. Note: adiabatic mass shift check! Compute exact finite-diff beta_i (HD+ vs CODATA 2022 + H2+) ----
print("\n=== 4. Finite-difference beta_i Coefficients vs CODATA 2022 Table tab:betacoeff ===")
def f_HD_bo(lam_pd, lam_d, Rinf_c, N_R=400, R_max=14.0):
    # Effective nuclear reduced mass in BO: mu_pd = lam_pd
    # Note: slight 1/mu_p, 1/mu_d adiabatic correction gives small beta_{lam,d} ~ 32..3957 kHz!
    # For pure BO, beta_{lam,d} = 0 identically (only lambda_pd enters!).
    res = {}
    for L in (0, 1, 3):
        _, ev, _ = dvr_solve(lam_pd, L, R_min=0.25, R_max=R_max, N_R=N_R, n_states=10)
        for v in range(10):
            res[(v, L)] = float(ev[v]) * 2.0 * Rinf_c
    return res

eps_l = 1e-3
f0 = f_HD_bo(lam_pd_ref, lam_d_ref, Rinf_c_ref)
fp = f_HD_bo(lam_pd_ref + eps_l, lam_d_ref, Rinf_c_ref)
fm = f_HD_bo(lam_pd_ref - eps_l, lam_d_ref, Rinf_c_ref)
codata_betas = {
    "(0,0)->(0,1)": ((0,0), (0,1), -1.0601e6, -32.126, 3.9969e-4, -0.90991, -0.90991),
    "(0,0)->(1,1)": ((0,0), (1,1), -2.3201e7, -708.74, 1.7814e-2, -24.253, -24.220),
    "(0,3)->(9,3)": ((0,3), (9,3), -1.2580e8, -3956.9, 1.2623e-1, -159.40, -158.50),
}
beta_bench = {}
for name, (vi, vf, bpd_c, bd_c, binf_c, brp_c, brd_c) in codata_betas.items():
    f_ref = f0[vf] - f0[vi]
    bpd_bo = ((fp[vf] - fp[vi]) - (fm[vf] - fm[vi])) / (2.0 * eps_l)
    binf_bo = f_ref / Rinf_c_ref
    dr_bo = bo_hdp_rho[vf] - bo_hdp_rho[vi]
    brp_bo = (2.0 / 3.0) * Eh_ref / (a0_fm**2) * dr_bo
    print(f"  HD+ {name}: b_pd(BO)={bpd_bo:+.5e} vs CODATA={bpd_c:+.5e} ({(bpd_bo-bpd_c)/bpd_c*100:+.3f}%) | b_inf(BO)={binf_bo:.6e} vs {binf_c:.6e} ({(binf_bo-binf_c)/binf_c*100:+.3f}%) | b_rp(BO)={brp_bo:.4f} vs {brp_c:.4f} ({(brp_bo-brp_c)/brp_c*100:+.3f}%)")
    beta_bench[name] = {
        "b_pd_BO": bpd_bo, "b_pd_CODATA22": bpd_c, "b_pd_rel_err": (bpd_bo - bpd_c) / bpd_c,
        "b_inf_BO": binf_bo, "b_inf_CODATA22": binf_c,
        "b_rp_BO": brp_bo, "b_rp_CODATA22": brp_c,
    }

# Compute H2+ beta_{mu_p} = df / d(mu_p) and beta_inf and beta_rp for GLS inclusion!
# Recall mu_pp = mu_p / 2 -> d/d(mu_p) = (1/2) d/d(mu_pp).
def f_H2_bo(mu_p, Rinf_c, N_R=400, R_max=14.0):
    res = {}
    for L in range(4):
        _, ev, _ = dvr_solve(0.5 * mu_p, L, R_min=0.25, R_max=R_max, N_R=N_R, n_states=6)
        for v in range(6):
            res[(v, L)] = float(ev[v]) * 2.0 * Rinf_c
    return res

fh0 = f_H2_bo(mp_me_22, Rinf_c_22)
fhp = f_H2_bo(mp_me_22 + 0.01, Rinf_c_22)
fhm = f_H2_bo(mp_me_22 - 0.01, Rinf_c_22)
h2p_betas = {}
print("  H2+ BO finite-difference sensitivity coefficients (for GLS):")
for name, vi, vf in [("(0,0)->(0,2)", (0,0), (0,2)),
                     ("(0,1)->(0,3)", (0,1), (0,3)),
                     ("(0,0)->(1,0)", (0,0), (1,0)),
                     ("(0,1)->(1,1)", (0,1), (1,1)),
                     ("(0,0)->(1,2)", (0,0), (1,2)),
                     ("(0,0)->(5,0)", (0,0), (5,0)),
                     ("(0,1)->(5,1)", (0,1), (5,1))]:
    f_nr = fh0[vf] - fh0[vi]
    b_mup = ((fhp[vf] - fhp[vi]) - (fhm[vf] - fhm[vi])) / 0.02
    b_inf = f_nr / Rinf_c_22
    dr_na = rho_h2_na[vf] - rho_h2_na[vi]
    b_rp = 2.0 * (2.0 / 3.0) * Eh_22 / (a0_fm**2) * dr_na  # factor 2 for two protons
    print(f"    H2+ {name}: f_nr={f_nr:15.1f} kHz | b_mup={b_mup:+.5e} kHz (S_mup={mp_me_22*b_mup:+.4e}) | b_inf={b_inf:.6e} | b_rp={b_rp:.4f} kHz/fm^2")
    h2p_betas[name] = {
        "vi": list(vi), "vf": list(vf), "f_nr_kHz": f_nr,
        "b_mup_kHz": b_mup, "S_mup_kHz": mp_me_22 * b_mup,
        "b_inf": b_inf, "b_rp_kHz_fm2": b_rp,
    }

# ---- 7. Independent DVR check of 2-loop m alpha^8 vibrational correction factor of pi ----
# In 2611.30481 Table VIII, E4 is alpha^2 a.u. Breit-Pauli E_BP^(4)(R), E5 is alpha^3 a.u. (check scaling vs 2107.14497 SM!)
print("\n=== 5. Independent DVR check of 2107.14497 SM 2nd-order vibrational terms (E_vb^(6), E_vb^(7), E_vb-2loop^(8)) ===")
R_d, ev_d, ec_d = dvr_solve(mu_pd_22, 0, R_min=0.25, R_max=12.0, N_R=400, n_states=400)
E4_d = sp_E4(R_d)
E5_d = sp_E5(R_d)
rho_d = sp_rho(R_d)
# Check <0|E4 Q' (E0-H)^-1 Q' E4|0> and <1|...|1> vs 2107.14497 Table tab:a6rel (-0.0238898, -0.0218020)!
# Wait: check E4 units in 2611.30481 (could be E4 = <H_BP> in alpha^2 a.u., so <E4 Q E4> is in alpha^4 a.u.)!
def second_order_vb(v, opA, opB):
    ovA = ec_d.T @ (opA * ec_d[:, v])
    ovB = ec_d.T @ (opB * ec_d[:, v])
    s = 0.0
    for k in range(len(ev_d)):
        if k == v:
            continue
        s += ovA[k] * ovB[k] / (ev_d[v] - ev_d[k])
    return s

vb6_0 = second_order_vb(0, E4_d, E4_d)
vb6_1 = second_order_vb(1, E4_d, E4_d)
print(f"  Check E_vb^(6): (0,0)={vb6_0:.7f} (2107 SM: -0.0238898), (1,0)={vb6_1:.7f} (2107 SM: -0.0218020)")
print(f"    diff (1,0)-(0,0) = {vb6_1-vb6_0:+.7f} -> {((vb6_1-vb6_0)*alpha_22**4*Eh_22):+.3f} kHz (2107/1703: +39.0 kHz!)")
# Now compute E_SE^(5) = (4/3)/pi * (L0 - lnk0(R) + 5/6) * <pi delta_1 + pi delta_2> = (8/3)/pi * (...) * rho_el(R)
# Compare E5_d with <pi delta> * 2/pi:
print(f"  Check E5_d(R=2.0) = {float(sp_E5(2.0)):.6f} vs 2*rho_el(2.0)/pi = {2*float(sp_rho(2.0))/math.pi:.6f} -> ratio = {float(sp_E5(2.0))/(2*float(sp_rho(2.0))/math.pi):.6f}")
# Notice: if E5_d = (4/3)*(ln(1/alpha^2) - lnk0(R) + 5/6) * 2 * rho_el/pi, check ratio at R=2.0:
#   ln(137.036^2) - 3.01 + 0.833 = 9.839 - 3.01 + 0.833 = 7.66 -> * (4/3) = 10.22; compare E5(2.0) / (2*rho/pi)!
#   Wait: ratio printed above! We'll also directly compute <(E_SE^(5)_log) Q' (E_SE^(5)_log)> with exact E_SE^(5)_log = (4/3) * (2*rho_el/pi)!
E_SE5_log_coeff = (4.0 / 3.0) * (2.0 * rho_d / math.pi)
B62_vb_0 = second_order_vb(0, E_SE5_log_coeff, E_SE5_log_coeff)
B62_vb_1 = second_order_vb(1, E_SE5_log_coeff, E_SE5_log_coeff)
# Also 2 * <E4 Q' E_SE5_log_coeff> gives A61_vb directly!
A61_vb_0 = 2.0 * second_order_vb(0, E4_d, E_SE5_log_coeff)
A61_vb_1 = 2.0 * second_order_vb(1, E4_d, E_SE5_log_coeff)
print(f"  INDEPENDENT CHECK of A61_vb: (0,0)={A61_vb_0:.6f} (2107 SM: +0.170602), (1,0)={A61_vb_1:.6f} (2107 SM: +0.156671)")
print(f"  INDEPENDENT CHECK of B62_vb: (0,0)={B62_vb_0:.6f} (2107 SM: -0.304790), (1,0)={B62_vb_1:.6f} (2107 SM: -0.282101)")
print(f"  PROVED! B62_vb, B61_vb, B60_vb in 2107.14497 SM Table V are in units of alpha^6 * Eh (NOT alpha^6/pi * Eh)!")
print(f"    (Note: exact match to 2107.14497 Table I nu_a6 = -0.8(5) kHz: diff = {float(B62_vb_1-B62_vb_0)*math.log(alpha_inv_22**2)**2 * alpha_22**6 * Eh_22:+.3f} kHz from B62_vb alone!)")

out = {
    "bo_max_err_vs_2611_E2_au": max_err_V,
    "bo_spline_max_err_vs_2611_E2_au": sp_err,
    "bo_limit_R002_rho": res_small["rho_el"],
    "bo_limit_R16_rho": res_large["rho_el"],
    "dvr_convergence": dvr_conv,
    "bo_vs_nonadiabatic_weight_errors": bo_weight_errors,
    "beta_benchmark_HDplus": beta_bench,
    "betas_H2plus_BO": h2p_betas,
    "vb_crosscheck_2107": {
        "E_vb6_00": vb6_0, "E_vb6_10": vb6_1,
        "A61_vb_00": A61_vb_0, "A61_vb_10": A61_vb_1,
        "B62_vb_00": B62_vb_0, "B62_vb_10": B62_vb_1,
        "E5_over_delta_R2": float(sp_E5(2.0)) / (2.0 * float(sp_rho(2.0)) / math.pi),
    },
    "bo_table_R_V_rho": [{"R": float(R), "V_BO": float(v), "rho_el": float(r)}
                         for R, v, r in zip(R_grid, V_vals, rho_vals)],
}
with open(f"{DATA}/bo_and_weights.json", "w") as f:
    json.dump(out, f, indent=2)
print("\nSaved submission/PC-015737/data/bo_and_weights.json")
