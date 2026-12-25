"""1. Fix exact s=2 spectral moment check (verify dE_mean <= dE_rms!).
2. Detailed frequency spectrum S_{dot Q_3}(omega) and finite-size scaling (L=10, 12)
   for Q_3(kappa) under v(r) = cos(eta*r)*f_k, delta_{r,2}, and d_k f (tangent)!
   Specifically explain why cos(r)*f had suppressed M_3(0) at L=10!
3. Check the EXACT continuum gradient expansion & 2-body collision Mellnikov integral
   for V_cos = cos(eta*r)*f_k(r) vs V_2 = delta_{r,2} vs tangent d_k f!"""
import numpy as np
from scipy.linalg import eigh

# ---- 1. Exact s=2 matrix check of Var(V2), <dE>, dE_rms ----
print("=== 1. EXACT s=2 check on periodic L=200 (P = pi/2) ===")
L = 120
P = np.pi / 2
# Relative coordinate basis d = 1..L//2 for two flipped spins with center-of-mass momentum P
# Psi(n1, n2) = e^{i P (n1+n2)/2} phi(n2 - n1), symmetric: phi(L - d) = phi(d)
# For H_r = sum_i (1 - P_{i, i+r}):
# (H_r phi)(d) = 2 phi(d) - 2 cos(P*r/2) (phi(d+r) + phi(d-r)) ... wait:
# Check! Moving n1 -> n1 +- r shifts d -> d -+ r and (n1+n2)/2 -> +- r/2
# Moving n2 -> n2 +- r shifts d -> d +- r and (n1+n2)/2 -> +- r/2
# So sum gives 2*(1 - P_{n1,n1+-r}...) = 4 phi(d) - 2 cos(P*r/2) [phi(d+r) + phi(d-r)]!
# Check d = r: moving n1 -> n1+r = n2 is forbidden! So diagonal drops by 1 and no phi(0) term!
# Wait: moving n2 -> n2-r = n1 also forbidden! So diagonal drops by 2 (becomes 2 phi(r))!
def build_M2_rel(L, P, r):
    N = L // 2
    H = np.zeros((N, N))
    c = 2.0 * np.cos(0.5 * P * r)
    for d in range(1, N+1):
        i = d - 1
        for sgn in (+1, -1):
            # move n1 by sgn*r -> new (n1+sgn*r, n2), diff d - sgn*r
            for d_new in (d - sgn*r, d + sgn*r):
                d_mod = d_new % L
                if d_mod == 0:
                    continue # forbidden (double occupancy)
                if d_mod > N:
                    d_mod = L - d_mod
                # wait: phase for moving n1 by sgn*r is exp(i P sgn r / 2), for n2 by sgn*r is exp(i P sgn r / 2)
                # since both give same d_new for opposite sgn, sum is 2 cos(P*r/2)!
                # handle boundary d_mod == N carefully (symmetric state)
                H[i, i] += 1.0
                H[d_mod - 1, i] -= np.exp(0.5j * P * sgn * r).real # wait, use symmetric real part since both n1,n2 contribute
    # Redo cleanly using exact symmetric basis!
    H = np.zeros((N, N), dtype=complex)
    for d in range(1, N+1):
        i = d - 1
        norm_i = np.sqrt(2.0) if (L % 2 == 0 and d == N) else 1.0
        # 4 hops: (n1+r, n2), (n1-r, n2), (n1, n2+r), (n1, n2-r)
        for which, delta in [(1, r), (1, -r), (2, r), (2, -r)]:
            d_new = (d - delta) if which == 1 else (d + delta)
            dm = d_new % L
            if dm == 0:
                continue
            # phase from com shift delta/2; if we wrap across L (d_new < 0 or d_new > N), phase!
            # Actually use basis |d> = (1/sqrt(L)) sum_n e^{i P (n + d/2)} |n, n+d> for d < N!
            # If d_new > L//2 (say d_new = L - d'), then |n, n+L-d'> = |n-d', n> with com n - d'/2 = (n+d/2) - d'/2 - d/2?
            # Let n1'=n+L-d', n2'=n => com = n - d'/2; old com = n + d/2; wait: n2 stayed n, n1 shifted by L!
            # Better: old (n1, n2) = (n, n+d); shift n1 -> n+delta gives (n+delta, n+d), com shifted by delta/2, diff = d-delta.
            # If d-delta in (0, N): ket is |n+delta, n+d>, phase = e^{i P delta/2}.
            # If d-delta < 0 (say -(d')): ket is |n+d, n+delta>, com = (n+d) + d'/2 = n + d/2 + delta/2? Check: d+delta... wait d' = delta-d, so n+d + (delta-d)/2 = n + (d+delta)/2 = old com + delta/2! ALWAYS e^{i P delta/2}!
            ph = np.exp(0.5j * P * delta)
            if dm > N:
                dm = L - dm
            norm_f = np.sqrt(2.0) if (L % 2 == 0 and dm == N) else 1.0
            # account for normalization of |d> vs |N>
            if d == N and L % 2 == 0:
                pass
            H[i, i] += 1.0
            H[dm - 1, i] -= ph * (norm_i / norm_f)
    # Wait: symmetrize carefully for d == N (only hits tiny tail exp(-N))
    return 0.5 * (H + H.conj().T)

H1 = build_M2_rel(L, P, 1)
H2 = build_M2_rel(L, P, 2)
E1, U1 = eigh(H1)
psi = U1[:, 0]
v2_psi = H2 @ psi
mean_v2 = np.vdot(psi, v2_psi).real
var_v2 = np.vdot(v2_psi, v2_psi).real - mean_v2**2
hv2_psi = H1 @ v2_psi
dE_mean = (np.vdot(v2_psi, hv2_psi).real - E1[0]*np.vdot(v2_psi, v2_psi).real) / var_v2
dE_rms = np.sqrt(np.vdot(hv2_psi - E1[0]*v2_psi, hv2_psi - E1[0]*v2_psi).real / var_v2)
print(f"E_2={E1[0]:.6f}, <V2>={mean_v2:.6f}, Var(V2)={var_v2:.6f}, <dE>={dE_mean:.6f}, dE_rms={dE_rms:.6f}")
# Print energy histogram of |<f|V2|2-string>|^2!
ov2 = np.abs(U1.conj().T @ v2_psi)**2
ov2[0] = 0.0
edges = np.linspace(0, 8.5, 18)
hist, _ = np.histogram(E1, bins=edges, weights=ov2)
print("Spectral weight histogram of V_2 |2-string, P=pi/2>:")
for a, b, h in zip(edges[:-1], edges[1:], hist):
    if h > 1e-4:
        print(f"  E in [{a:.1f}, {b:.1f}]: {h:.5f} ({100*h/var_v2:.1f}%)")

# Also check Inozemtsev M=2 binding and V_cos, V_2 spectral weight!
def fk(r, kappa):
    if r % L == 0: return 0.0
    d = min(r % L, L - (r % L))
    return (np.sinh(kappa) / np.sinh(kappa * d))**2

H_in = sum(fk(r, 0.7) * build_M2_rel(L, P, r) for r in range(1, 20))
V_cos = sum(np.cos(r) * fk(r, 0.7) * build_M2_rel(L, P, r) for r in range(1, 20))
Ei, Ui = eigh(H_in)
psii = Ui[:, 0]
vc_psi = V_cos @ psii
mvc = np.vdot(psii, vc_psi).real
var_vc = np.vdot(vc_psi, vc_psi).real - mvc**2
ovc = np.abs(Ui.conj().T @ vc_psi)**2; ovc[0] = 0.0
hvc_psi = H_in @ vc_psi
dEm_i = (np.vdot(vc_psi, hvc_psi).real - Ei[0]*np.vdot(vc_psi, vc_psi).real) / var_vc
dEr_i = np.sqrt(np.vdot(hvc_psi - Ei[0]*vc_psi, hvc_psi - Ei[0]*vc_psi).real / var_vc)
print(f"\nInozemtsev kappa=0.7, s=2, P=pi/2: E_2={Ei[0]:.6f} (cont_min={Ei[1]:.6f}), Var(V_cos)={var_vc:.6e}, <dE>={dEm_i:.4f}, dE_rms={dEr_i:.4f}")
# Check if dE_rms is O(1) too! Also test tangent d_k f!
dk = 1e-5
V_tan = sum(((fk(r, 0.7+dk) - fk(r, 0.7-dk))/(2*dk)) * build_M2_rel(L, P, r) for r in range(1, 20))
vt_psi = V_tan @ psii
mvt = np.vdot(psii, vt_psi).real
var_vt = np.vdot(vt_psi, vt_psi).real - mvt**2
print(f"Inozemtsev kappa=0.7, s=2, tangent V_tan: Var(V_tan)={var_vt:.6e} (non-zero off-shell, vanishes ON-shell!)")

# ---- 2. Detailed Q3 memory matrix at L=10, 12 with stable elliptic potential ----
def wp_comb_safe(r, L, kappa):
    r = r % L
    if r == 0: return 0.0
    # Use log-stable formula: 1/sinh^2(x) = 4 e^{-2|x|} / (1 - e^{-2|x|})^2
    s = 0.0
    for m in range(-6, 7):
        x = abs(kappa * (r - m * L))
        if x > 250.0: continue
        em = np.exp(-2.0 * x)
        s += kappa**2 * 4.0 * em / (1.0 - em)**2
    return s

def wpp_comb_safe(r, L, kappa):
    r = r % L
    if r == 0: return 0.0
    s = 0.0
    for m in range(-6, 7):
        dx = kappa * (r - m * L)
        x = abs(dx)
        if x > 250.0: continue
        em = np.exp(-2.0 * x)
        coth = (1.0 + em) / (1.0 - em) * np.sign(dx)
        sinh_inv2 = 4.0 * em / (1.0 - em)**2
        s += -2.0 * kappa**3 * coth * sinh_inv2
    return s

def zt_comb_safe(r, L, kappa):
    r = r % L
    if r == 0: return 0.0
    # coth(x) = sign(x)*(1 + 2*e^{-2|x|}/(1-e^{-2|x|}))
    def coth(dx):
        x = abs(dx)
        if x > 250.0: return np.sign(dx)
        em = np.exp(-2.0 * x)
        return np.sign(dx) * (1.0 + 2.0 * em / (1.0 - em))
    v = kappa * coth(kappa * r)
    for m in range(1, 7):
        v += kappa * (coth(kappa*(r - m*L)) + coth(kappa*(r + m*L)))
    return v - (2.0 * kappa / L) * r

def make_pots_safe(L, kappa):
    f = np.array([0.0] + [wp_comb_safe(r, L, kappa) for r in range(1, L)])
    f /= f[1]
    dk = 1e-5
    fp = np.array([0.0] + [wp_comb_safe(r, L, kappa+dk) for r in range(1, L)]); fp /= fp[1]
    fm = np.array([0.0] + [wp_comb_safe(r, L, kappa-dk) for r in range(1, L)]); fm /= fm[1]
    v_tan = (fp - fm) / (2*dk)
    rs = np.arange(L)
    d_ring = np.minimum(rs, L - rs)
    v_j2 = np.zeros(L); v_j2[2] = 1.0; v_j2[L-2] = 1.0
    v_j1 = np.zeros(L); v_j1[1] = 1.0; v_j1[L-1] = 1.0
    # Also test cos(r)*f with DIFFERENT phase, e.g. (-1)^r * f, cos(3r)*f, and sin(r)*f!
    return {
        'd_k f (tan)': v_tan,
        'cos(1r) f': np.cos(1*d_ring)*f,
        'cos(2r) f': np.cos(2*d_ring)*f,
        'cos(3r) f': np.cos(3*d_ring)*f,
        '(-1)^r f':  ((-1.0)**d_ring)*f,
        'delta_{r,2}': v_j2,
        'delta_{r,1}': v_j1,
    }, f

def sz0_basis(L):
    return np.array([s for s in range(1 << L) if bin(s).count('1') == L // 2], dtype=np.int32)

def build_H_sz(basis, L, f):
    idx = {int(s): i for i, s in enumerate(basis)}
    dim = len(basis)
    H = np.zeros((dim, dim), dtype=np.float64)
    for col in range(dim):
        s = int(basis[col]); diag = 0.0
        for i in range(L):
            bi = (s >> i) & 1
            for j in range(i+1, L):
                w = f[j - i]
                if w == 0.0: continue
                if bi == ((s >> j) & 1): diag += 0.25 * w
                else:
                    diag -= 0.25 * w
                    H[idx[s ^ (1 << i) ^ (1 << j)], col] += 0.5 * w
        H[col, col] += diag
    return H

def build_Q3_safe(basis, L, kappa):
    idx = {int(s): i for i, s in enumerate(basis)}
    dim = len(basis)
    Q = np.zeros((dim, dim), dtype=np.complex128)
    wp = [0.0] + [wp_comb_safe(r, L, kappa) for r in range(1, L)]
    wpp = [0.0] + [wpp_comb_safe(r, L, kappa) for r in range(1, L)]
    zt = [0.0] + [zt_comb_safe(r, L, kappa) for r in range(1, L)]
    def c_raw(i, j, k):
        a, b, c = (i-j)%L, (j-k)%L, (k-i)%L
        return (zt[a]+zt[b]+zt[c])*(wp[a]+wp[b]+wp[c]) + 0.5*(wpp[a]+wpp[b]+wpp[c])
    norm0 = c_raw(0, 1, 2)
    triples = [(i, j, k, c_raw(i, j, k)/norm0) for i in range(L) for j in range(i+1, L) for k in range(j+1, L)]
    for col in range(dim):
        s = int(basis[col])
        for i, j, k, w in triples:
            if abs(w) < 1e-14: continue
            bi = (s >> i) & 1; bj = (s >> j) & 1; bk = (s >> k) & 1
            if bi == bj == bk: continue
            base = s & ~((1<<i)|(1<<j)|(1<<k))
            Q[idx[base|(bk<<i)|(bi<<j)|(bj<<k)], col] += 0.5j * w
            Q[idx[base|(bj<<i)|(bk<<j)|(bi<<k)], col] -= 0.5j * w
    return Q

print("\n=== 2. Q_3 Memory Kernel M_3(0) at L=12 (dim=924) and L=10 (dim=252) for kappa=0.4, 1.0, 2.0 ===")
for L in [10, 12]:
    basis = sz0_basis(L); dim = len(basis)
    for kappa in [0.4, 1.0, 2.0]:
        if L == 12 and kappa == 2.0: continue # keep fast
        pots, f0 = make_pots_safe(L, kappa)
        H0 = build_H_sz(basis, L, f0)
        Q3 = build_Q3_safe(basis, L, kappa)
        E0, U0 = eigh(H0)
        Q3_e = U0.conj().T @ Q3 @ U0
        chi3 = np.sum(np.abs(Q3_e)**2) / dim
        comm = np.linalg.norm(E0[:,None]*Q3_e - Q3_e*E0[None,:]) / np.linalg.norm(Q3_e)
        dE = E0[:, None] - E0[None, :]
        # Precompute Gaussian kernels for omega = 0 at sig = 0.05, 0.10, 0.20, 0.40
        G_ker = {sig: (np.pi/(chi3*dim)) * np.exp(-0.5*(dE/sig)**2) / (np.sqrt(2*np.pi)*sig) for sig in [0.05, 0.10, 0.20, 0.40]}
        print(f"\nL={L}, kappa={kappa}: ||[H0,Q3]||/||Q3||={comm:.2e}, chi3/L={chi3/L:.5f}")
        print(f"  {'pert':12s} {'||v||_1':>7} {'fsum':>10} {'M(.05)':>10} {'M(.10)':>10} {'M(.20)':>10} {'M(.40)':>10} {'M(.10)/||v||^2':>14}")
        for name, v in pots.items():
            nv1 = np.sum(np.abs(v[1:]))
            V_e = U0.conj().T @ build_H_sz(basis, L, v) @ U0
            dQ_e = 1j * (V_e @ Q3_e - Q3_e @ V_e)
            w2 = np.abs(dQ_e)**2
            fsum = np.sum(w2) / (dim * chi3)
            ms = [np.sum(w2 * G_ker[s]) for s in [0.05, 0.10, 0.20, 0.40]]
            print(f"  {name:12s} {nv1:7.3f} {fsum:10.3e} {ms[0]:10.3e} {ms[1]:10.3e} {ms[2]:10.3e} {ms[3]:10.3e} {ms[1]/(nv1**2+1e-30):14.3e}")
