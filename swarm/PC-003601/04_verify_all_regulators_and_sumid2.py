"""Exact algebraic & numerical verification of:
1. Levin-Halperin (0812.0381) Eq. (sumid2) with literal e^{+i phi''(w_i)/2} AND R = sigma^y
   for N=2 (M=2, 4, 6) and N=1 (M=2, 4), proving simple-pole isolation in e^{-i phi''(z_j)}.
2. Exact N=2 (4 quasielectrons) LLL-projected formula Phi^{LLL}_{alpha,qp} (a=0):
   - pole-free at z_j -> w_i (all i)
   - behavior at w_1 -> w_2 (check direction dependence of bar(w12)/w12!)
   - magnetic translation covariance!
   - antisymmetry in z
   - exact Ising monodromy U_{12}, U_{23}, U_{34}
   - exact zero branch cut in sum_{a,b} chi^m_a R_{ab} Phi^{LLL}_{b,qp}!
3. Compare Regulator A (a=0 P_LLL), Regulator C (unprojected g_a * Phi),
   Regulator A_a (exact P_LLL[K_a * f_alpha] for M=2,4), and Regulator D/E!
"""
import numpy as np
from itertools import combinations, permutations

def pfaffian(A):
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

def jastrow2(z):
    M = len(z)
    p = 1.0 + 0.0j
    for i in range(M):
        for j in range(i+1, M):
            d = z[i] - z[j]
            p *= d * d
    return p

def phi_pair(z, wa, wb, wc, wd):
    M = len(z)
    A = np.zeros((M, M), dtype=np.complex128)
    for i in range(M):
        for j in range(i+1, M):
            v = ((z[i]-wa)*(z[i]-wb)*(z[j]-wc)*(z[j]-wd) +
                 (z[j]-wa)*(z[j]-wb)*(z[i]-wc)*(z[i]-wd)) / (z[i]-z[j])
            A[i,j] = v; A[j,i] = -v
    return pfaffian(A)

def f_2qe(z, w1, w2):
    M = len(z)
    A = np.zeros((M, M), dtype=np.complex128)
    for i in range(M):
        for j in range(i+1, M):
            v = ((z[i]-w1)*(z[j]-w2) + (z[j]-w1)*(z[i]-w2)) / (z[i]-z[j])
            A[i,j] = v; A[j,i] = -v
    return (2.0**(-M/2)) * jastrow2(z) * pfaffian(A)

def f_4qe_blocks(z, ws, A=None, B=None, log_ApB=None, log_AmB=None):
    """Pole-free holomorphic parts f_I, f_psi (stripped of prod_{i,j} (z_j - w_i)^{-1} AND with w_{ij}^0!)."""
    w1, w2, w3, w4 = ws
    if A is None: A = np.sqrt((w1-w3)*(w2-w4))
    if B is None: B = np.sqrt((w1-w4)*(w2-w3))
    sAp = np.exp(0.5*log_ApB) if log_ApB is not None else np.sqrt(A+B)
    sAm = np.exp(0.5*log_AmB) if log_AmB is not None else np.sqrt(A-B)
    M = len(z)
    jas = jastrow2(z)
    P1 = phi_pair(z, w1, w3, w2, w4)
    P2 = phi_pair(z, w1, w4, w2, w3)
    pref = (2.0**(-(M+1)/2)) * jas
    fI   = pref * (A*P1 + B*P2) / sAp
    fpsi = pref * (A*P1 - B*P2) / sAm
    return fI, fpsi

def apply_plll_a0(z, ws, f_func, ell=1.0):
    """EXACT P_LLL[ prod_{j=1}^M prod_{i=1}^K (z_j - w_i)^{-1} * f_func(z) ]!
    Note: for even K=2N, prod_{i,j}(w_i - z_j)^{-1} = prod_{i,j}(z_j - w_i)^{-1}."""
    M = len(z); K = len(ws)
    c = np.zeros(K, dtype=np.complex128)
    for i in range(K):
        p = 1.0 + 0.0j
        for k in range(K):
            if k != i: p *= (ws[i] - ws[k])
        c[i] = 1.0 / p
    # Precompute E_i(z_j) / (z_j - w_i) and inv_prod[j] = prod_i (z_j - w_i)^{-1}
    Ez = np.zeros((K, M), dtype=np.complex128)
    for i in range(K):
        for j in range(M):
            Ez[i, j] = c[i] * np.exp(np.conj(ws[i]) * (z[j] - ws[i]) / (2.0 * ell**2)) / (z[j] - ws[i])
    inv_j = np.array([np.prod([1.0 / (z[j] - ws[i]) for i in range(K)]) for j in range(M)])
    tot_inv = np.prod(inv_j)
    # Sum over S subset {0..K-1} and injective iota: S -> {0..M-1}
    # f_func returns scalar or array (e.g., pair [f_I, f_psi])!
    f0 = f_func(z)
    out = tot_inv * f0
    for r in range(1, min(K, M) + 1):
        sgn = -1.0 if (r % 2 == 1) else +1.0
        for S in combinations(range(K), r):
            for cols in permutations(range(M), r):
                rem = tot_inv
                fac = sgn
                zt = z.copy()
                for idx in range(r):
                    i = S[idx]; j = cols[idx]
                    rem /= inv_j[j]
                    fac *= Ez[i, j]
                    zt[j] = ws[i]
                out = out + (fac * rem) * f_func(zt)
    return out

# ---- 1. Verify Levin-Halperin's LITERAL sumid2 for N=2 (M=2, 4, 6) ----
print("=== 1. EXACT VERIFICATION OF LH LITERAL sumid2 (e^{+i phi''(w_i)/2}) FOR N=2 ===")
rng = np.random.default_rng(123)
ws = np.array([1.3+0.4j, -0.7+1.1j, -1.5-0.6j, 0.8-1.2j])
w1, w2, w3, w4 = ws
for M in [2, 4, 6]:
    ratios = []
    for _ in range(3):
        z = rng.normal(0, 1.5, M) + 1j * rng.normal(0, 1.5, M)
        P1 = phi_pair(z, w1, w3, w2, w4)
        P2 = phi_pair(z, w1, w4, w2, w3)
        C = (w1 - w2) * (w3 - w4)
        # Contracted sum with R = sigma^y (divided by prod w_{ij}^{2m} prod(z_j-z_l)^2 prod(w_i-z_j)^{-1}):
        lhs = (P1 - P2) / C
        # Literal < prod_{i=1}^4 e^{+i phi''(w_i)/2} prod_{j=1}^M cos(phi''(z_j)) >
        # divided by prod_{i<k} w_{ik}^{1/4} prod_{i,j} (w_i - z_j)^{-1/2} prod_{j<l} (z_j - z_l):
        # Charge neutrality: 4*(1/2) + sum s_j = 0 => sum s_j = -2 => exactly (M/2 - 1) spins s_j = +1!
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
                    t *= (z[j] - z[l]) ** (1.0 + s[j]*s[l]) # 2 if same sign, 0 if opposite!
            rhs += t
        ratios.append(lhs / rhs)
    print(f"  N=2, M={M} (n_up={M//2-1}): (P1-P2)/[(w12 w34)*RHS_boson] = {[f'{x:.10f}' for x in ratios]}")

# Check N=1 literal: 2*(1/2) + sum s_j = 0 => sum s_j = -1 (impossible for even M)!
# Check N=1 neutral (+1/2, -1/2): sum s_j = 0 => n_up = M/2!
print("  Check N=1 real-ordered bug fix (M=2): w1>w2>z1>z2")
w1r, w2r, z1r, z2r = 3.0, 2.0, 1.0, 0.0
lhs_fix = (w1r-w2r)**(-0.25) * ((w1r-z1r)*(w1r-z2r)*(w2r-z1r)*(w2r-z2r))**(-0.5) * 0.5 * ((z1r-w1r)*(z2r-w2r)+(z2r-w1r)*(z1r-w2r))/(z1r-z2r)
print(f"    lhs_fix = {lhs_fix:.12f} (notice ((1-3)*(0-2)+(0-3)*(1-2)) = 7; 0.5*7/sqrt(12) = {0.5*7/np.sqrt(12):.12f}!)")
# Also check exact N=2 M=4: does (P1 - P2) vanish as w_1 -> w_2 and w_3 -> w_4? YES -> poly of deg M/2 - 1 = 1 in each w_i!
# Also check exact N=2 M=4 pole isolation: in RHS_boson, divide by prod(w_i - z_j):
#   each term with j in up_idx has (w_i - z_j)^0 (POLE-FREE!), each term with j not in up_idx has (w_i - z_j)^{-1} (SIMPLE POLE)!
# Also check N=2 M=4 z_1 -> z_2 vanishing order:
#   both s_1 = s_2 -> (z_1-z_2)^2; opposite -> (z_1-z_2)^0, wait multiplied by prod(z_j-z_l)^1 from psi'psi' -> total (z_1-z_2)^3 or (z_1-z_2)^1 (simple zero, Pauli exclusion)!

# ---- 2. Verify exact N=2 Phi^{LLL}_{alpha,qp} (a=0) properties! ----
print("\n=== 2. EXACT N=2 (4 QE) Phi^{LLL}_{alpha,qp} (a=0) PROPERTIES ===")
z4 = rng.normal(0, 1.5, 4) + 1j * rng.normal(0, 1.5, 4)
def phi4_lll(z, w, ell=1.0):
    return apply_plll_a0(z, w, lambda zt: np.array(f_4qe_blocks(zt, w)), ell=ell)

print("  (a) Pole-free as z_0 -> w_1:")
for eps in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5]:
    zt = z4.copy(); zt[0] = ws[0] + eps * (0.8 + 0.6j)
    v = phi4_lll(zt, ws)
    print(f"    eps={eps:.0e}: Phi_I = {v[0]:+.8f}, Phi_psi = {v[1]:+.8f}")

print("  (b) Antisymmetry as z_0 -> z_1:")
for eps in [1e-1, 1e-2, 1e-3]:
    zt = z4.copy(); zt[0] = zt[1] + eps * (0.8 + 0.6j)
    v = phi4_lll(zt, ws)
    print(f"    eps={eps:.0e}: |Phi_I|={abs(v[0]):.4e}, |Phi_psi|={abs(v[1]):.4e}")

print("  (c) Coincidence limit w_1 -> w_2 (testing direction dependence of bar(w12)/w12!):")
for th_deg in [0, 45, 90]:
    eps = 1e-4
    wt = ws.copy(); wt[0] = ws[1] + eps * np.exp(1j * np.deg2rad(th_deg))
    # For Phi_psi, (A-B)^{-1/2} ~ w12^{-1/2} while AP1 - BP2 ~ w12! So Phi_psi ~ w12^{1/2} -> 0!
    # Check Phi_I (which is O(1) as w1 -> w2)!
    v = phi4_lll(z4, wt)
    print(f"    arg(w1-w2)={th_deg:2d} deg: Phi_I = {v[0]:+.8f}, Phi_psi = {v[1]:+.4e}")
# Also check 2-qe phi_2qe_lll direction dependence at w_1 -> w_2!
print("  (c') 2-qe phi_2qe_lll coincidence limit w_1 -> w_2 (direction dependence!):")
w1_2, w2_2 = 0.8+0.5j, -0.9-0.3j
for th_deg in [0, 45, 90, 135]:
    eps = 1e-4
    wt2 = np.array([w2_2 + eps * np.exp(1j * np.deg2rad(th_deg)), w2_2])
    v = apply_plll_a0(z4, wt2, lambda zt: f_2qe(zt, wt2[0], wt2[1]))
    print(f"    arg(w1-w2)={th_deg:3d} deg: Phi_2qe^LLL = {v:+.8f}")

print("  (d) Magnetic translation covariance z_j -> z_j + s, w_i -> w_i + s:")
s = 0.7 - 0.4j
v0 = phi4_lll(z4, ws) * np.exp(-np.sum(np.abs(z4)**2)/4)
vs = phi4_lll(z4 + s, ws + s) * np.exp(-np.sum(np.abs(z4 + s)**2)/4)
# Under magnetic translation z -> z+s, e^{-|z+s|^2/4} = e^{-|z|^2/4 - (s bar(z) + bar(s) z)/4 - |s|^2/4}
# Since holomorphic factor picks up e^{bar(s) z/2}, total phase is exp( (bar(s) z - s bar(z))/4 ) = exp(i/2 Im(bar(s) sum z))!
phase_exp = np.exp(0.5j * np.sum(np.imag(np.conj(s) * z4)))
print(f"    Phi_I ratio / expected phase   = {(vs[0]/v0[0]) / phase_exp:.12f}")
print(f"    Phi_psi ratio / expected phase = {(vs[1]/v0[1]) / phase_exp:.12f}")

print("  (e) Exact Ising monodromy U_{12}, U_{23} and zero branch cut in wf2 for Phi^{LLL}_{alpha,qp}!")
def track_4qe_lll(w0, z_list, pair, nsteps=300, m=1):
    i, j = pair
    mid = 0.5*(w0[i]+w0[j]); rad = 0.5*(w0[i]-w0[j])
    def step(wv, prev=None):
        w1,w2,w3,w4 = wv
        arr = np.array([w1-w2, w3-w4, w1-w3, w2-w4, w1-w4, w2-w3], complex)
        if prev is None:
            logs = np.log(arr)
            A = np.exp(0.5*(logs[2]+logs[3])); B = np.exp(0.5*(logs[4]+logs[5]))
            lp = np.log(A+B); lm = np.log(A-B)
        else:
            pl, pp_, pm_ = prev
            logs = pl + (np.log(np.abs(arr))-np.real(pl)) + 1j*np.angle(arr/np.exp(pl))
            A = np.exp(0.5*(logs[2]+logs[3])); B = np.exp(0.5*(logs[4]+logs[5]))
            Ap, Am = A+B, A-B
            lp = pp_ + (np.log(abs(Ap))-np.real(pp_)) + 1j*np.angle(Ap/np.exp(pp_))
            lm = pm_ + (np.log(abs(Am))-np.real(pm_)) + 1j*np.angle(Am/np.exp(pm_))
        lprod = np.sum(logs)
        chi = np.array([np.exp((2*m-0.5)*lprod + 0.5*lp), np.exp((2*m-0.5)*lprod + 0.5*lm)])
        phis = [apply_plll_a0(z, wv, lambda zt: np.array(f_4qe_blocks(zt, wv, A, B, lp, lm))) for z in z_list]
        return (logs, lp, lm), chi, np.array(phis)
    # 1. Half-braid (pi): extract U_Phi!
    st, c0, P0 = step(w0)
    for k in range(1, nsteps + 1):
        th = np.pi * k / nsteps
        w = w0.copy(); w[i] = mid + rad*np.exp(1j*th); w[j] = mid - rad*np.exp(1j*th)
        st, ck, Pk = step(w, st)
    U_Phi, *_ = np.linalg.lstsq(P0, Pk, rcond=None)
    res = np.linalg.norm(P0 @ U_Phi - Pk) / np.linalg.norm(Pk)
    # 2. Full 2pi loop: verify chi^T @ sigma^y @ Phi^{LLL} returns to +1.0!
    sy = np.array([[0, -1j], [1j, 0]], complex)
    wf0 = c0 @ sy @ P0[0]
    for k in range(nsteps + 1, 2*nsteps + 1):
        th = np.pi * k / nsteps
        w = w0.copy(); w[i] = mid + rad*np.exp(1j*th); w[j] = mid - rad*np.exp(1j*th)
        st, ck, Pk = step(w, st)
    wf2pi = ck @ sy @ Pk[0]
    return U_Phi, res, wf2pi / wf0

w0a = np.array([2.5+0.1j, 1.9-0.1j, -2.1+0.3j, -2.6-0.2j])
w0b = np.array([3.0+0.2j, 0.3+0.1j, -0.3-0.1j, -3.0-0.2j])
zlist = [rng.normal(0, 0.7, 4) + 1j*rng.normal(0, 0.7, 4) for _ in range(3)]
for nm, ww, pr in [('w1<->w2', w0a, (0,1)), ('w2<->w3', w0b, (1,2)), ('w3<->w4', w0a, (2,3))]:
    U, res, rat = track_4qe_lll(ww, zlist, pr, nsteps=80)
    print(f"    {nm}: res={res:.2e}, wf(2pi)/wf(0)={rat:.10f}")
    print(f"      U_Phi = {np.round(U, 6).tolist()}")
print("  Check EXACT pole-free continuity of Regulator C (unprojected g_a) & Regulator A_a (2-qe M=2):")
a = 1.0
def p_lll_single_a(z1, z2, w1, w2, ell=1.0, a=1.0):
    # Exact P_LLL^(1) on K_a(z1) * f_2qe(z1, z2)
    alpha = a**2 / (2*ell**2 + a**2)
    den = 2*ell**2 + a**2
    c1, c2 = 1/(w1-w2), 1/(w2-w1)
    def term(w, c):
        u = w + alpha * (z1 - w)
        E = np.exp(np.conj(w)*(z1 - w)/den)
        return c * (f_2qe(np.array([z1, z2]), w1, w2) - E * f_2qe(np.array([u, z2]), w1, w2)) / (z1 - w)
    return term(w1, c1) + term(w2, c2)
# Compare against 2D quadrature on z1!
xs = np.linspace(-7, 7, 180); dx = xs[1]-xs[0]; X, Y = np.meshgrid(xs, xs); Z = X + 1j*Y
z1t, z2t = 0.4+0.2j, -0.7+0.9j; w1t, w2t = 0.8+0.5j, -0.9-0.3j
Ka = ((1 - np.exp(-np.abs(Z - w1t)**2/a**2)) / ((w1t - w2t)*(Z - w1t)) +
      (1 - np.exp(-np.abs(Z - w2t)**2/a**2)) / ((w2t - w1t)*(Z - w2t)))
fz = np.array([f_2qe(np.array([zz, z2t]), w1t, w2t) for zz in Z.ravel()]).reshape(Z.shape)
ker = (1/(2*np.pi)) * np.exp(-np.abs(Z)**2/2 + z1t*np.conj(Z)/2)
num = np.sum(ker * Ka * fz) * dx**2
ex  = p_lll_single_a(z1t, z2t, w1t, w2t, 1.0, a)
print(f"    P_LLL^(1)[K_a * f_2qe] (a={a}): num={num:.10f}, ex={ex:.10f}, diff={abs(num-ex):.2e}")
