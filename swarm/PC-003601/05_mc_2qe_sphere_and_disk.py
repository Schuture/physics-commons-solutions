"""Fast 1-core numba MC study of 2 Moore-Read quasielectrons on the SPHERE (antipodal w1=0, w2=inf)
and quick verification of:
  (i)  LH literal sumid2 (N=2, M=2,4,6) with prod(z_j-z_l) restored (expect EXACT const -1!)
  (ii) Exact magnetic translation covariance of Phi_4qe^LLL
  (iii) Exact sphere P_LLL^S formula (general K=2 spinors, antipodal exact)
  (iv) 2-QE excess charge Q_qe (target -e/4, i.e. dN = +0.25 on northern hemisphere)
       and density profile rho(theta)/rho_0 for:
         - Regulator A: exact P_LLL^S[Phi_{qp}^{(2)}] (a=0, strictly LLL, zero free params!)
         - Regulator C: unprojected g_a * Phi_{qp}^{(2)}, g_a = prod_{i,j}(1 - exp(-d_{ij}^2/a^2))
         - Control: 2 Moore-Read quasiholes at antipodes (target dN = -0.25!)
       for N_e = 2M = 8, 12, 16, 20 (with blocking error bars!)."""
import os
os.environ["OMP_NUM_THREADS"] = "1"
import time
import json
from itertools import combinations
from math import comb
import numpy as np
from numba import njit

# ---- (i) Quick exact checks: LH literal sumid2 & magnetic translation covariance ----
def pfaffian_py(A):
    n = A.shape[0]
    if n == 0: return 1.0 + 0.0j
    if n % 2 == 1: return 0.0 + 0.0j
    M = A.astype(np.complex128).copy()
    pf = 1.0 + 0.0j
    for i in range(0, n - 1, 2):
        kp = i + 1 + np.argmax(np.abs(M[i+1:, i]))
        if abs(M[kp, i]) == 0.0: return 0.0 + 0.0j
        if kp != i + 1:
            M[[i+1, kp], :] = M[[kp, i+1], :]
            M[:, [i+1, kp]] = M[:, [kp, i+1]]
            pf = -pf
        pf *= M[i, i+1]
        if i + 2 < n:
            tau = M[i, i+2:] / M[i, i+1]
            M[i+2:, i+2:] += np.outer(M[i+1, i+2:], tau) - np.outer(tau, M[i+1, i+2:])
    return pf

def phi_pair_py(z, wa, wb, wc, wd):
    M = len(z)
    A = np.zeros((M, M), dtype=np.complex128)
    for i in range(M):
        for j in range(i+1, M):
            v = ((z[i]-wa)*(z[i]-wb)*(z[j]-wc)*(z[j]-wd) +
                 (z[j]-wa)*(z[j]-wb)*(z[i]-wc)*(z[i]-wd)) / (z[i]-z[j])
            A[i,j] = v; A[j,i] = -v
    return pfaffian_py(A)

def check_sumid2_exact():
    print("=== (i) EXACT VERIFICATION OF LH LITERAL sumid2 (N=2, M=2,4,6) ===")
    rng = np.random.default_rng(123)
    ws = np.array([1.3+0.4j, -0.7+1.1j, -1.5-0.6j, 0.8-1.2j])
    w1, w2, w3, w4 = ws
    C = (w1 - w2) * (w3 - w4)
    for M in [2, 4, 6]:
        rats = []
        for _ in range(3):
            z = rng.normal(0, 1.5, M) + 1j * rng.normal(0, 1.5, M)
            P1 = phi_pair_py(z, w1, w3, w2, w4)
            P2 = phi_pair_py(z, w1, w4, w2, w3)
            prod_zz = np.prod([z[j]-z[l] for j in range(M) for l in range(j+1, M)])
            lhs = ((P1 - P2) / C) * prod_zz
            n_up = M // 2 - 1
            rhs = 0.0 + 0.0j
            for up_idx in combinations(range(M), n_up):
                s = -np.ones(M); s[list(up_idx)] = +1.0
                t = 1.0 + 0.0j
                for j in up_idx:
                    for i in range(4):
                        t *= (ws[i] - z[j])
                for j in range(M):
                    for l in range(j+1, M):
                        if s[j] == s[l]:
                            t *= (z[j] - z[l]) ** 2
                rhs += t
            rats.append(lhs / rhs)
        print(f"  N=2, M={M} (n_up={M//2-1}): ratio = {[f'{x:.10f}' for x in rats]}")

check_sumid2_exact()

# ---- (ii) Verify magnetic translation covariance with exact factor e^{bar(s) sum z_j / 2}! ----
def check_mag_trans_2qe():
    rng = np.random.default_rng(7)
    z = rng.normal(0, 1.0, 4) + 1j*rng.normal(0, 1.0, 4)
    w1, w2 = 0.8+0.5j, -0.9-0.3j
    s = 0.6 - 0.5j
    def f2(zz, a, b):
        M = len(zz); jas = 1.0+0j; A = np.zeros((M,M), complex)
        for i in range(M):
            for j in range(i+1,M):
                d = zz[i]-zz[j]; jas *= d*d
                v = ((zz[i]-a)*(zz[j]-b)+(zz[j]-a)*(zz[i]-b))/d
                A[i,j]=v; A[j,i]=-v
        return (2**(-M/2))*jas*pfaffian_py(A)
    def phi2_lll(zz, a, b, shift_factor=0.0j):
        """Exact P_LLL[ exp(conj(shift_factor) * sum(zz)/2) * f2(zz, a, b) / prod((zz-a)(zz-b)) ]."""
        M = len(zz)
        def g(zt): return f2(zt, a, b) * np.exp(np.conj(shift_factor) * np.sum(zt) / 2.0)
        def E(w, zj): return np.exp(np.conj(w)*(zj-w)/2.0)
        c1, c2 = 1/(a-b), 1/(b-a)
        inv = np.array([1/((zj-a)*(zj-b)) for zj in zz])
        tot = np.prod(inv)
        val = tot * g(zz)
        for j in range(M):
            rem = tot / inv[j]
            z1 = zz.copy(); z1[j] = a; val -= rem * c1 * E(a, zz[j])/(zz[j]-a) * g(z1)
            z2 = zz.copy(); z2[j] = b; val -= rem * c2 * E(b, zz[j])/(zz[j]-b) * g(z2)
        for j in range(M):
            for l in range(M):
                if j == l: continue
                rem = tot / (inv[j]*inv[l])
                z12 = zz.copy(); z12[j]=a; z12[l]=b
                val += rem * c1 * E(a, zz[j])/(zz[j]-a) * c2 * E(b, zz[l])/(zz[l]-b) * g(z12)
        return val
    # Compare T_s P_LLL[Phi] = e^{bar(s) sum z/2} * phi2_lll(z-s, w1-s, w2-s, 0)
    # against P_LLL[T_s Phi] = phi2_lll(z, w1, w2, s)!! (Using w -> w+s, z -> z+s!)
    lhs = phi2_lll(z + s, w1 + s, w2 + s, s) * np.exp(-np.sum(np.abs(z + s)**2)/4.0)
    rhs = phi2_lll(z, w1, w2, 0.0) * np.exp(-np.sum(np.abs(z)**2)/4.0) * np.exp(0.5j * np.sum(np.imag(np.conj(s) * z)))
    # Note: e^{bar(s)(z+s)/2} * e^{-|z+s|^2/4} = e^{-|z|^2/4 + |s|^2/4 + (bar(s)z - s bar(z))/4}!
    lhs_norm = lhs * np.exp(-len(z) * abs(s)**2 / 4.0)
    print(f"\n=== (ii) EXACT MAGNETIC TRANSLATION COVARIANCE (T_s P_LLL = P_LLL T_s) ===")
    print(f"  P_LLL[T_s Phi] / (T_s P_LLL[Phi]) = {lhs_norm / rhs:.14f}")

check_mag_trans_2qe()

# ---- (iii) Numba Pfaffian & Sphere wavefunctions (antipodal 2qe & 2qh!) ----
@njit
def pfaffian_nb(A):
    n = A.shape[0]
    if n == 0:
        return 1.0 + 0.0j
    if n % 2 == 1:
        return 0.0 + 0.0j
    M = A.copy()
    pf = 1.0 + 0.0j
    for i in range(0, n - 1, 2):
        kp = i + 1
        mx = abs(M[i + 1, i])
        for r in range(i + 2, n):
            ar = abs(M[r, i])
            if ar > mx:
                mx = ar
                kp = r
        if mx == 0.0:
            return 0.0 + 0.0j
        if kp != i + 1:
            for c in range(n):
                tmp = M[i + 1, c]; M[i + 1, c] = M[kp, c]; M[kp, c] = tmp
            for r in range(n):
                tmp = M[r, i + 1]; M[r, i + 1] = M[r, kp]; M[r, kp] = tmp
            pf = -pf
        piv = M[i, i + 1]
        pf *= piv
        if i + 2 < n:
            m = n - (i + 2)
            tau = np.empty(m, dtype=np.complex128)
            row = np.empty(m, dtype=np.complex128)
            for k in range(m):
                tau[k] = M[i, i + 2 + k] / piv
                row[k] = M[i + 1, i + 2 + k]
            for r in range(m):
                for c in range(m):
                    M[i + 2 + r, i + 2 + c] += row[r] * tau[c] - tau[r] * row[c]
    return pf

# Quick sanity check of pfaffian_nb against pfaffian_py!
_rng = np.random.default_rng(0)
for _n in [4, 6, 8, 12]:
    _X = _rng.normal(0, 1, (_n, _n)) + 1j * _rng.normal(0, 1, (_n, _n))
    _A = _X - _X.T
    assert abs(pfaffian_nb(_A) - pfaffian_py(_A)) / abs(pfaffian_py(_A)) < 1e-13
print("\n[pfaffian_nb verified vs pfaffian_py to < 1e-13 for n=4,6,8,12]")

@njit
def f_2qe_sphere_antipodal(u, v):
    """Pole-free part: prod_{j<l}(u_j v_l - u_l v_j)^2 * Pf[(u_j v_l + v_j u_l)/(u_j v_l - u_l v_j)].
    Total degree in each (u_j, v_j) is 4M - 2 = N_phi + 2 (with N_phi = 4M - 4)."""
    M = len(u)
    A = np.zeros((M, M), dtype=np.complex128)
    log_jas = 0.0 + 0.0j
    for i in range(M):
        for j in range(i + 1, M):
            d = u[i] * v[j] - u[j] * v[i]
            if abs(d) < 1e-30:
                return 0.0 + 0.0j, -1e300
            log_jas += 2.0 * np.log(d)
            s = (u[i] * v[j] + v[i] * u[j]) / d
            A[i, j] = s
            A[j, i] = -s
    pf = pfaffian_nb(A)
    if abs(pf) == 0.0:
        return 0.0 + 0.0j, -1e300
    # Return normalized factor & real log magnitude separately to avoid overflow at M=20!
    return pf, log_jas.real

@njit
def logabs_psi_2qe_sphere_plll(u, v):
    """Exact log|P_LLL^S[ Phi^{(2),S}_{qp} ]| at antipodes w1=(0,1) [north], w2=(1,0) [south]!
    Since p(u_j, v_j) has degree N_phi + 2:
      P_LLL^S[p / prod (u_j v_j)] = prod(u_j v_j)^{-1} * [
        p(u, v)
        - sum_j v_j^{N_phi+2} p(u|_{u_j=0, v_j=1})
        - sum_l u_l^{N_phi+2} p(u|_{u_l=1, v_l=0})
        + sum_{j != l} v_j^{N_phi+2} u_l^{N_phi+2} p(u|_{u_j=0,v_j=1; u_l=1,v_l=0})
      ].
    Note: compute in log-safe form by factoring out common Jastrow pairs!"""
    M = len(u)
    Nphi_p2 = 2 * M  # WAIT: N_e = M here! Degree in each (u_j, v_j) is 2*(M-1) = 2M - 2 = Nphi + 2!
    # Check: for M=8 electrons, N_e=8, M_half=4: Nphi = 2*8 - 4 = 12, Nphi+2 = 14 = 2*(8-1)!
    deg = 2 * M - 2
    # Compute base Jastrow log and Pfaffian
    # Even better: factor out prod_{a<b}(u_a v_b - u_b v_a)^2 from ALL terms!
    # When (u_j, v_j) -> (0, 1):
    #   factor (u_j v_a - u_a v_j)^2 -> (-u_a)^2 = u_a^2!
    #   ratio to original: (u_a / (u_j v_a - u_a v_j))^2!
    #   AND Pfaffian matrix row/col j becomes (0*v_a + 1*u_a)/(0*v_a - 1*u_a) = -1!!
    # When (u_l, v_l) -> (1, 0):
    #   factor (u_l v_a - u_a v_l)^2 -> (v_a)^2!
    #   ratio: (v_a / (u_l v_a - u_a v_l))^2!
    #   AND Pfaffian matrix row/col l becomes +1!!
    # When BOTH j -> (0,1) and l -> (1,0):
    #   pair (j, l): (0*0 - 1*1)^2 = 1, Pfaffian entry (j, l) = (0*0 + 1*1)/(0*0 - 1*1) = -1!
    D = np.zeros((M, M), dtype=np.complex128)
    Smat = np.zeros((M, M), dtype=np.complex128)
    log_jas = 0.0
    for i in range(M):
        for j in range(i + 1, M):
            d = u[i] * v[j] - u[j] * v[i]
            if abs(d) < 1e-30:
                return -1e300
            D[i, j] = d; D[j, i] = -d
            s = (u[i] * v[j] + v[i] * u[j]) / d
            Smat[i, j] = s; Smat[j, i] = -s
            log_jas += 2.0 * np.log(abs(d))
    # Pole factor log: -sum log|u_j v_j|
    log_pole = 0.0
    for j in range(M):
        uv = abs(u[j] * v[j])
        if uv < 1e-12:
            # Tiny regulator ONLY if exact coincidence hits (measure zero); check smoothness!
            return -1e300
        log_pole -= np.log(uv)
    # Term 0: empty
    tot = pfaffian_nb(Smat)
    # Precompute ratio_0[j] = v_j^{deg} * prod_{a != j} (u_a / D[j, a])^2
    # and        ratio_1[l] = u_l^{deg} * prod_{a != l} (v_a / D[l, a])^2
    r0 = np.empty(M, dtype=np.complex128)
    r1 = np.empty(M, dtype=np.complex128)
    for j in range(M):
        p0 = v[j] ** deg
        p1 = u[j] ** deg
        for a in range(M):
            if a == j: continue
            p0 *= (u[a] / D[j, a]) ** 2
            p1 *= (v[a] / D[j, a]) ** 2
        r0[j] = p0
        r1[j] = p1
    # Term 1: S = {0} (j -> north pole (0,1))
    Mtmp = np.empty((M, M), dtype=np.complex128)
    for j in range(M):
        if abs(r0[j]) < 1e-10 * (1.0 + abs(tot)):
            continue
        Mtmp[:, :] = Smat
        for a in range(M):
            if a == j: continue
            Mtmp[j, a] = -1.0
            Mtmp[a, j] = +1.0
        tot -= r0[j] * pfaffian_nb(Mtmp)
    # Term 2: S = {1} (l -> south pole (1,0))
    for l in range(M):
        if abs(r1[l]) < 1e-10 * (1.0 + abs(tot)):
            continue
        Mtmp[:, :] = Smat
        for a in range(M):
            if a == l: continue
            Mtmp[l, a] = +1.0
            Mtmp[a, l] = -1.0
        tot -= r1[l] * pfaffian_nb(Mtmp)
    # Term 3: S = {0, 1} (j -> north, l -> south, j != l)
    for j in range(M):
        if abs(r0[j]) < 1e-8: continue
        for l in range(M):
            if j == l or abs(r1[l]) < 1e-8: continue
            r01 = (r0[j] * r1[l]) * (D[j, l] / (u[l] * v[j])) ** 2
            if abs(r01) < 1e-10 * (1.0 + abs(tot)):
                continue
            Mtmp[:, :] = Smat
            for a in range(M):
                if a != j:
                    Mtmp[j, a] = -1.0; Mtmp[a, j] = +1.0
            for a in range(M):
                if a != l:
                    Mtmp[l, a] = +1.0; Mtmp[a, l] = -1.0
            # Entry (j, l): u_j=0, v_j=1, u_l=1, v_l=0 => (0*0 + 1*1)/(0*0 - 1*1) = -1
            Mtmp[j, l] = -1.0; Mtmp[l, j] = +1.0
            tot += r01 * pfaffian_nb(Mtmp)
    at = abs(tot)
    if at == 0.0:
        return -1e300
    return log_jas + log_pole + np.log(at)

@njit
def logabs_psi_2qe_sphere_ga(u, v, a_over_ell):
    """Unprojected Gaussian cutoff g_a * Phi^{(2),S}_{qp} at antipodes!
    Chord distance squared / ell^2: note Nphi = 2*M - 4 = 2*(R/ell)^2 => (2R/ell)^2 = 2*Nphi!
    So (d_{j,north}/ell)^2 = 2*Nphi * |u_j|^2, (d_{j,south}/ell)^2 = 2*Nphi * |v_j|^2!
    Check: |u_j| = cos(theta/2) -> wait! North pole has u=0, v=1 (theta = pi), south pole has u=1, v=0 (theta = 0)!
    So distance to north-pole qe (u=0,v=1) is 2R |u_j|, and to south-pole qe (u=1,v=0) is 2R |v_j|!"""
    M = len(u)
    Nphi = 2 * M - 4
    two_R2 = 2.0 * Nphi  # (2R/ell)^2
    inv_a2 = 1.0 / (a_over_ell * a_over_ell)
    A = np.zeros((M, M), dtype=np.complex128)
    log_jas = 0.0
    for i in range(M):
        for j in range(i + 1, M):
            d = u[i] * v[j] - u[j] * v[i]
            if abs(d) < 1e-30: return -1e300
            log_jas += 2.0 * np.log(abs(d))
            s = (u[i] * v[j] + v[i] * u[j]) / d
            A[i, j] = s; A[j, i] = -s
    pf = pfaffian_nb(A)
    if abs(pf) == 0.0: return -1e300
    log_g = 0.0
    for j in range(M):
        x1 = two_R2 * (u[j].real**2 + u[j].imag**2) * inv_a2
        x2 = two_R2 * (v[j].real**2 + v[j].imag**2) * inv_a2
        g1 = -np.expm1(-x1) / np.sqrt(max(u[j].real**2 + u[j].imag**2, 1e-30))
        g2 = -np.expm1(-x2) / np.sqrt(max(v[j].real**2 + v[j].imag**2, 1e-30))
        if x1 < 1e-12: g1 = two_R2 * inv_a2 * np.sqrt(u[j].real**2 + u[j].imag**2)
        if x2 < 1e-12: g2 = two_R2 * inv_a2 * np.sqrt(v[j].real**2 + v[j].imag**2)
        log_g += np.log(g1 * g2)
    return log_jas + np.log(abs(pf)) + log_g

@njit
def logabs_psi_2qh_sphere(u, v):
    """Control: 2 Moore-Read quasiholes at antipodes (u=0,v=1) and (u=1,v=0)! (Nphi = 2M - 2)."""
    M = len(u)
    A = np.zeros((M, M), dtype=np.complex128)
    log_jas = 0.0
    for i in range(M):
        for j in range(i + 1, M):
            d = u[i] * v[j] - u[j] * v[i]
            if abs(d) < 1e-30: return -1e300
            log_jas += 2.0 * np.log(abs(d))
            s = (u[i] * v[j] + v[i] * u[j]) / d
            A[i, j] = s; A[j, i] = -s
    pf = pfaffian_nb(A)
    if abs(pf) == 0.0: return -1e300
    return log_jas + np.log(abs(pf))

@njit
def mc_sphere(mode, M, a_over_ell, n_therm, n_sweeps, n_bins, n_hist, seed):
    """mode: 0 = P_LLL^S (a=0), 1 = g_a unprojected, 2 = 2qh control.
    Returns histogram of |u|^2 = sin^2(alpha/2) where alpha is polar angle from the (0,1) qe!
    (dOmega = 2*pi * d(|u|^2) * 2 = 4*pi * d(|u|^2), so uniform density has FLAT histogram!)
    Also returns per-bin N(|u|^2 < 0.5) (hemisphere electron count around (0,1) qe!)
    for exact blocking error bars!"""
    np.random.seed(seed)
    # Initialize random points uniformly on S^2
    th = np.arccos(1.0 - 2.0 * np.random.random(M))
    ph = 2.0 * np.pi * np.random.random(M)
    u = np.sin(0.5 * th) * np.exp(0.5j * ph)
    v = np.cos(0.5 * th) * np.exp(-0.5j * ph)
    # Notice: |u|^2 = sin^2(th/2) = (1 - cos th)/2, so th=0 is at (u=0, v=1)!
    def eval_lp(uu, vv):
        if mode == 0:
            return logabs_psi_2qe_sphere_plll(uu, vv)
        elif mode == 1:
            return logabs_psi_2qe_sphere_ga(uu, vv, a_over_ell)
        else:
            return logabs_psi_2qh_sphere(uu, vv)
    cur = eval_lp(u, v)
    while cur < -1e200:
        th = np.arccos(1.0 - 2.0 * np.random.random(M))
        ph = 2.0 * np.pi * np.random.random(M)
        u = np.sin(0.5 * th) * np.exp(0.5j * ph)
        v = np.cos(0.5 * th) * np.exp(-0.5j * ph)
        cur = eval_lp(u, v)
    step = 1.6 / np.sqrt(M)
    acc = 0; tot = 0
    # Thermalize
    for sw in range(n_therm):
        for j in range(M):
            old_th, old_ph = th[j], ph[j]
            old_u, old_v = u[j], v[j]
            # Symmetric move on S^2 via Gaussian tangent step (approx; use exact cos(th) proposal!)
            dc = (2.0 * np.random.random() - 1.0) * step
            nc = np.cos(old_th) + dc
            if nc > 1.0: nc = 2.0 - nc
            elif nc < -1.0: nc = -2.0 - nc
            nt = np.arccos(nc)
            nph = old_ph + (2.0 * np.random.random() - 1.0) * np.pi * min(1.0, step / max(np.sin(old_th), 0.15))
            # Actually exact symmetric proposal: move unit vector r by random vector and renormalize!
            x0 = np.sin(old_th) * np.cos(old_ph)
            y0 = np.sin(old_th) * np.sin(old_ph)
            z0 = np.cos(old_th)
            x1 = x0 + (2.0 * np.random.random() - 1.0) * step
            y1 = y0 + (2.0 * np.random.random() - 1.0) * step
            z1 = z0 + (2.0 * np.random.random() - 1.0) * step
            rr = np.sqrt(x1*x1 + y1*y1 + z1*z1)
            if rr < 1e-12: continue
            x1 /= rr; y1 /= rr; z1 /= rr
            nt = np.arccos(max(-1.0, min(1.0, z1)))
            nph = np.arctan2(y1, x1)
            u[j] = np.sin(0.5 * nt) * np.exp(0.5j * nph)
            v[j] = np.cos(0.5 * nt) * np.exp(-0.5j * nph)
            new_lp = eval_lp(u, v)
            tot += 1
            if new_lp >= cur or np.log(np.random.random()) < 2.0 * (new_lp - cur):
                th[j] = nt; ph[j] = nph
                cur = new_lp
                acc += 1
            else:
                u[j] = old_u; v[j] = old_v
    # Adapt step slightly if acceptance far from 0.45
    acc_rate = acc / max(tot, 1)
    if acc_rate > 0.65: step = min(1.5, step * 1.4)
    elif acc_rate < 0.30: step = max(0.08, step * 0.65)
    # Sample
    hist = np.zeros(n_hist, dtype=np.float64)
    # Track excess inside |u|^2 < s_cut for multiple cuts (to read plateau Q_qe!)
    s_cuts = np.array([0.05, 0.1, 0.2, 0.3, 0.4, 0.5])
    bin_counts = np.zeros((n_bins, len(s_cuts)), dtype=np.float64)
    sweeps_per_bin = n_sweeps // n_bins
    acc = 0; tot = 0
    for b in range(n_bins):
        for sw in range(sweeps_per_bin):
            for j in range(M):
                old_th, old_ph = th[j], ph[j]
                old_u, old_v = u[j], v[j]
                x0 = np.sin(old_th) * np.cos(old_ph)
                y0 = np.sin(old_th) * np.sin(old_ph)
                z0 = np.cos(old_th)
                x1 = x0 + (2.0 * np.random.random() - 1.0) * step
                y1 = y0 + (2.0 * np.random.random() - 1.0) * step
                z1 = z0 + (2.0 * np.random.random() - 1.0) * step
                rr = np.sqrt(x1*x1 + y1*y1 + z1*z1)
                if rr < 1e-12: continue
                x1 /= rr; y1 /= rr; z1 /= rr
                nt = np.arccos(max(-1.0, min(1.0, z1)))
                nph = np.arctan2(y1, x1)
                u[j] = np.sin(0.5 * nt) * np.exp(0.5j * nph)
                v[j] = np.cos(0.5 * nt) * np.exp(-0.5j * nph)
                new_lp = eval_lp(u, v)
                tot += 1
                if new_lp >= cur or np.log(np.random.random()) < 2.0 * (new_lp - cur):
                    th[j] = nt; ph[j] = nph
                    cur = new_lp
                    acc += 1
                else:
                    u[j] = old_u; v[j] = old_v
            # Record every sweep!
            for j in range(M):
                s = u[j].real**2 + u[j].imag**2
                idx = int(s * n_hist)
                if idx >= n_hist: idx = n_hist - 1
                hist[idx] += 1.0
                for k in range(len(s_cuts)):
                    if s < s_cuts[k]:
                        bin_counts[b, k] += 1.0
    hist /= sweeps_per_bin * n_bins
    bin_counts /= sweeps_per_bin
    # Symmetrize excess: also measure from south pole (1 - s < s_cut) — wait, exact hemisphere average!
    return hist, bin_counts, s_cuts, acc / max(tot, 1)

# First verify exact smoothness of logabs_psi_2qe_sphere_plll at u_0 -> 0 AND exact match to antipodal formula!
print("\n=== (iii) VERIFY SPHERE P_LLL^S AT ANTIPODES AS u_0 -> 0 ===")
_rng = np.random.default_rng(5)
_th = _rng.uniform(0.5, 2.5, 6); _ph = _rng.uniform(0, 2*np.pi, 6)
_u = np.sin(0.5*_th)*np.exp(0.5j*_ph); _v = np.cos(0.5*_th)*np.exp(-0.5j*_ph)
for eps in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5]:
    ut = _u.copy(); vt = _v.copy()
    ut[0] = eps * np.exp(0.3j); vt[0] = np.sqrt(1 - eps**2) * np.exp(-0.3j)
    print(f"  eps={eps:.0e}: log|psi_2qe^S-LLL| = {logabs_psi_2qe_sphere_plll(ut, vt):.8f}")

# Check exact equality with general brute-force P_LLL^S at M=4 (Nphi=4)!
print("  Check antipodal logabs_psi_2qe_sphere_plll vs exact monomial truncation at M=4 (Nphi=4):")
_th4 = np.array([0.8, 1.3, 1.9, 2.4]); _ph4 = np.array([0.2, 1.5, 2.9, 4.4])
_u4 = np.sin(0.5*_th4)*np.exp(0.5j*_ph4); _v4 = np.cos(0.5*_th4)*np.exp(-0.5j*_ph4)
def exact_m4_sphere_plll(u, v):
    # Direct sum over S subset {0,1} and injective iota!
    deg = 6
    def p(uu, vv):
        jas = 1.0+0j; A = np.zeros((4,4), complex)
        for i in range(4):
            for j in range(i+1,4):
                d = uu[i]*vv[j] - uu[j]*vv[i]; jas *= d*d
                A[i,j] = (uu[i]*vv[j]+vv[i]*uu[j])/d; A[j,i] = -A[i,j]
        return jas * pfaffian_py(A)
    val = p(u, v)
    for j in range(4):
        ut = u.copy(); vt = v.copy(); ut[j]=0; vt[j]=1; val -= (v[j]**deg)*p(ut, vt)
        ut = u.copy(); vt = v.copy(); ut[j]=1; vt[j]=0; val -= (u[j]**deg)*p(ut, vt)
    for j in range(4):
        for l in range(4):
            if j==l: continue
            ut = u.copy(); vt = v.copy(); ut[j]=0; vt[j]=1; ut[l]=1; vt[l]=0
            val += (v[j]**deg)*(u[l]**deg)*p(ut, vt)
    val /= np.prod(u * v)
    return np.log(abs(val))
print(f"  fast={logabs_psi_2qe_sphere_plll(_u4, _v4):.12f}, brute={exact_m4_sphere_plll(_u4, _v4):.12f}")

# ---- (iv) Run 2-QE MC on the SPHERE for M = 8, 12, 16, 20! ----
print("\n=== (iv) SPHERE 2-QE & 2-QH MONTE CARLO: EXCESS ELECTRON NUMBER dN (target +0.25 for 2qe, -0.25 for 2qh!) ===")
results = {}
# Note: for a uniform sphere of M electrons + 2 anyons at antipodes,
# bulk density in terms of s = |u|^2 in [0,1] is:
#   2qe: rho_bulk = M - 0.5  (since total = M = rho_bulk + 2 * 0.25!)
#   2qh: rho_bulk = M + 0.5  (since total = M = rho_bulk - 2 * 0.25!)
# Check hemisphere excess (s < 0.5) = N(s < 0.5) - 0.5 * rho_bulk!
# Wait: EVEN BETTER — independent of knowing the bulk density beforehand,
#   dN_cap(s_c) = N(s < s_c) - s_c * (2 * N_mid_density) where mid-density is measured in equatorial band 0.35 < s < 0.65!
# Print BOTH dN_exact_bulk (N(<0.5) - (M -+ 0.5)/2) AND dN_eq (subtracting measured equatorial density 0.35<s<0.65)!
# Note: wait, by north-south symmetry, <N(s<0.5)> MUST equal M/2 identically!
# Because there is 1 qe at north AND 1 qe at south, their excess in the hemisphere s<0.5 is N(s<0.5) - rho_bulk * 0.5 = 0.5*(M - rho_bulk) = +0.25 ONLY once we subtract the equatorial rho_bulk!
# YES! Measuring rho_bulk from the equatorial band [0.3, 0.7] (far from both poles!) gives the TRUE physical excess charge without assuming it!
def summarize(label, M, mode, a, n_therm, n_sweeps, n_bins=20, seed=42):
    t0 = time.time()
    hist, bc, s_cuts, acc = mc_sphere(mode, M, a, n_therm, n_sweeps, n_bins, 20, seed)
    dt = time.time() - t0
    # Equatorial band: bins 6..13 (s in [0.3, 0.7], width 0.4), wait check also [0.4, 0.6] (width 0.2)!
    rho_eq = np.sum(hist[6:14]) / 0.4   # electrons per unit s (s in [0,1])
    rho_eq_narrow = np.sum(hist[8:12]) / 0.2
    rho_pole = np.sum(hist[0:2]) / 0.1  # near qe (s < 0.1)
    # Excess at s_cut = 0.2, 0.3, 0.4, 0.5 using rho_eq (and error bar from jackknife/bins of N(<s_cut) - s_cut*rho_eq):
    # Wait: use exact rho_bulk from (M - 0.5) as sanity check too:
    rho_th = (M + 0.5) if mode == 2 else (M - 0.5)
    # Per-bin estimate of dN(s_cut=0.3) using rho_th AND using rho_eq:
    dN_eq = [float(np.mean(bc[:, k]) - s_cuts[k] * rho_eq) for k in range(len(s_cuts))]
    dN_eq_nar = [float(np.mean(bc[:, k]) - s_cuts[k] * rho_eq_narrow) for k in range(len(s_cuts))]
    dN_th = [float(np.mean(bc[:, k]) - s_cuts[k] * rho_th) for k in range(len(s_cuts))]
    err_half = float(np.std(bc[:, 5], ddof=1) / np.sqrt(n_bins))
    err_03 = float(np.std(bc[:, 3], ddof=1) / np.sqrt(n_bins))
    # Print chord radius of equatorial band in units of ell: R = sqrt(Nphi/2) ell; at s=0.3, d = 2R sqrt(0.3)!
    Nphi = (2*M - 2) if mode == 2 else (2*M - 4)
    d_eq = np.sqrt(2.0 * Nphi * 0.3)
    print(f"  {label:22s} M={M:2d} (d_eq={d_eq:.2f}l) acc={acc:.2f} t={dt:5.1f}s | "
          f"rho_pole/eq={rho_pole/rho_eq:.3f} | rho_eq={rho_eq:.3f} (th={rho_th:.1f}) | "
          f"dN(0.3)={dN_eq[3]:+.4f}±{err_03:.4f} [nar:{dN_eq_nar[3]:+.4f}, th:{dN_th[3]:+.4f}] | "
          f"dN(0.5)_eq={dN_eq[5]:+.4f} [nar:{dN_eq_nar[5]:+.4f}]", flush=True)
    results[f"{label}_M{M}"] = {
        "M": M, "mode": mode, "a": a, "n_sweeps": n_sweeps, "acc": float(acc),
        "d_eq_ell": float(d_eq), "rho_eq": float(rho_eq), "rho_eq_narrow": float(rho_eq_narrow),
        "rho_th": float(rho_th), "rho_pole_over_eq": float(rho_pole / rho_eq),
        "s_cuts": s_cuts.tolist(), "dN_eq": dN_eq, "dN_eq_narrow": dN_eq_nar,
        "dN_th": dN_th, "err_03": err_03, "err_05": err_half,
        "hist": hist.tolist(),
    }

# Warm up JIT
mc_sphere(0, 6, 1.0, 100, 200, 5, 20, 1)
mc_sphere(1, 6, 1.0, 100, 200, 5, 20, 1)
mc_sphere(2, 6, 1.0, 100, 200, 5, 20, 1)

# Control: 2qh
for M in [12, 16, 20]:
    summarize("2qh_control", M, 2, 0.0, 2000, 30000, 20, 100 + M)

# Regulator A: Exact P_LLL^S (a = 0!)
for M, ns in [(8, 25000), (12, 15000), (16, 8000), (20, 4000)]:
    summarize("2qe_PLLL_a0", M, 0, 0.0, 1000, ns, 20, 200 + M)

# Regulator C: Unprojected g_a across a/ell = 0.25, 0.5, 1.0, 1.5, 2.0 at M = 16, plus M = 12, 20 at a = 1.0!
for a in [0.25, 0.5, 1.0, 1.5, 2.0]:
    summarize(f"2qe_ga_a{a:.2f}", 16, 1, a, 2000, 25000, 20, 300 + int(100*a))
for M in [12, 20]:
    summarize("2qe_ga_a1.00", M, 1, 1.0, 2000, 25000, 20, 400 + M)

with open("./.tmp/work/PC-003601/sphere_2qe_results.json", "w") as f:
    json.dump(results, f, indent=2)
print("Saved ./.tmp/work/PC-003601/sphere_2qe_results.json")
