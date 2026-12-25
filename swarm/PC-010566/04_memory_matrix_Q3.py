"""Exact Mori-Zwanzig / Kubo memory-matrix decay rates for:
1. Hyperbolic/Elliptic Inozemtsev Q_3(kappa) under V = sum v(r) S_i.S_{i+r}:
   - Verify Gamma_3(kappa, d_kappa f_kappa) == 0 identically!
   - Compute exact norm ||dot Q_3||^2 / chi_3 (sum rule / f-sum) and full finite-L
     <dot Q_3(t) dot Q_3(0)>_0 / chi_3 and low-frequency memory kernel M_3(omega)!
   - Compare v(r) = cos(eta*r)*f_kappa(r) (eta=1,2,3), v(r) = delta_{r,2}, v(r) = delta_{r,1},
     v(r) = f_kappa(r) (must vanish!), and v(r) = d_kappa f_kappa(r) (must vanish!).
2. Haldane-Shastry (kappa -> 0) spin current J_S / Yangian Q_1^z memory matrix:
   - Reproduce exact Gamma_S ~ eps^2 -> t* ~ eps^{-2} (2602.15933 Fig. S7)!
3. Exact level-spacing statistics <r> (resolved by S^z=0, k, P, Z_2, AND total S!)
   for v(r) = cos(r)*f_k, cos(2r)*f_k, delta_{r,2}, and tangent d_k f_k (must stay Poisson!)."""
import numpy as np
from scipy.linalg import eigh

def wp_comb(r, L, kappa, mmax=25):
    if r % L == 0: return 0.0
    return sum(kappa**2 / np.sinh(kappa*(r - m*L))**2 for m in range(-mmax, mmax+1))

def wpp_comb(r, L, kappa, mmax=25):
    if r % L == 0: return 0.0
    return sum(-2*kappa**3 * np.cosh(kappa*(r - m*L)) / np.sinh(kappa*(r - m*L))**3 for m in range(-mmax, mmax+1))

def zt_comb(r, L, kappa, mmax=35):
    if r % L == 0: return 0.0
    v = kappa / np.tanh(kappa * r)
    for m in range(1, mmax+1):
        v += kappa * (1.0/np.tanh(kappa*(r - m*L)) + 1.0/np.tanh(kappa*(r + m*L)))
    return v - (2.0*kappa/L)*r

def make_potentials(L, kappa):
    # Normalized elliptic Inozemtsev potential: f(r) = wp(r)/wp(1)
    # Note: for kappa -> 0, f(r) -> sin^2(pi/L)/sin^2(pi*r/L); for kappa -> inf, f(r) -> delta_{d_L(r),1}!
    if kappa < 1e-6:
        f = np.array([0.0] + [np.sin(np.pi/L)**2 / np.sin(np.pi*r/L)**2 for r in range(1, L)])
        # tangent d_kappa f_kappa ~ O(kappa), compute at small kappa=1e-3
        dk = 1e-3
        fp = np.array([0.0] + [wp_comb(r, L, dk) for r in range(1, L)]); fp /= fp[1]
        v_tan = (fp - f) / (dk**2) # leading d/d(kappa^2)
    else:
        f = np.array([0.0] + [wp_comb(r, L, kappa) for r in range(1, L)])
        f /= f[1]
        dk = 1e-5
        fp = np.array([0.0] + [wp_comb(r, L, kappa+dk) for r in range(1, L)]); fp /= fp[1]
        fm = np.array([0.0] + [wp_comb(r, L, kappa-dk) for r in range(1, L)]); fm /= fm[1]
        v_tan = (fp - fm) / (2*dk)
    # Normalize v_tan to L1 = 2 (sum over r=1..L-1) for apples-to-apples comparison? No, print ||v||_1!
    rs = np.arange(L)
    d_ring = np.minimum(rs, L - rs)
    v_cos1 = np.cos(1 * d_ring) * f
    v_cos2 = np.cos(2 * d_ring) * f
    v_j2 = np.zeros(L); v_j2[2] = 1.0; v_j2[L-2] = 1.0
    v_j1 = np.zeros(L); v_j1[1] = 1.0; v_j1[L-1] = 1.0
    # HS finite-exponential truncation error-like: v_trunc = f_r * (r > L//3) or exp(-2*r) - f_r
    return {
        'f0 (self)': f,
        'd_k f (tan)': v_tan,
        'cos(r) f': v_cos1,
        'cos(2r) f': v_cos2,
        'delta_{r,2}': v_j2,
        'delta_{r,1}': v_j1,
    }

# Fast matrix builder in S^z = 0 sector for L=10 (dim=252) and L=12 (dim=924) for full matrix Q3!
def sz0_basis(L):
    return np.array([s for s in range(1 << L) if bin(s).count('1') == L // 2], dtype=np.int32)

def build_H_sz(basis, L, f):
    idx = {int(s): i for i, s in enumerate(basis)}
    dim = len(basis)
    H = np.zeros((dim, dim), dtype=np.float64)
    # S_i.S_j = 1/4 (if equal) or -1/4 + 1/2 flip
    for col in range(dim):
        s = int(basis[col])
        diag = 0.0
        for i in range(L):
            bi = (s >> i) & 1
            for j in range(i+1, L):
                w = f[j - i]
                if w == 0.0: continue
                bj = (s >> j) & 1
                if bi == bj:
                    diag += 0.25 * w
                else:
                    diag -= 0.25 * w
                    H[idx[s ^ (1 << i) ^ (1 << j)], col] += 0.5 * w
        H[col, col] += diag
    return H

def build_Q3_ell_sz(basis, L, kappa):
    """Exact quasi-local-limit elliptic Inozemtsev Q_3 (normalized so coeff of (0,1,2) -> 1 as k->inf)."""
    idx = {int(s): i for i, s in enumerate(basis)}
    dim = len(basis)
    Q = np.zeros((dim, dim), dtype=np.complex128)
    if kappa < 1e-6:
        # HS exact Q3 = sum_{i<j<k} (pi/L)^3 / (sin(pi(j-i)/L) sin(pi(k-j)/L) sin(pi(k-i)/L)) (S_i x S_j).S_k
        def c_fn(i, j, k):
            return (np.sin(np.pi/L)**2 * np.sin(2*np.pi/L)) / (np.sin(np.pi*(j-i)/L)*np.sin(np.pi*(k-j)/L)*np.sin(np.pi*(k-i)/L))
    else:
        wp = [0.0] + [wp_comb(r, L, kappa) for r in range(1, L)]
        wpp = [0.0] + [wpp_comb(r, L, kappa) for r in range(1, L)]
        zt = [0.0] + [zt_comb(r, L, kappa) for r in range(1, L)]
        def c_raw(i, j, k):
            # careful with odd signs: zt(-r) = -zt(r), wpp(-r) = -wpp(r)
            a, b, c = (i-j)%L, (j-k)%L, (k-i)%L
            return (zt[a]+zt[b]+zt[c])*(wp[a]+wp[b]+wp[c]) + 0.5*(wpp[a]+wpp[b]+wpp[c])
        norm0 = c_raw(0, 1, 2)
        def c_fn(i, j, k):
            return c_raw(i, j, k) / norm0
    # Precompute coefficients for all i<j<k
    triples = [(i, j, k, c_fn(i, j, k)) for i in range(L) for j in range(i+1, L) for k in range(j+1, L)]
    for col in range(dim):
        s = int(basis[col])
        for i, j, k, w in triples:
            if abs(w) < 1e-14: continue
            bi = (s >> i) & 1; bj = (s >> j) & 1; bk = (s >> k) & 1
            if bi == bj == bk: continue
            base = s & ~((1<<i)|(1<<j)|(1<<k))
            s1 = base | (bk<<i) | (bi<<j) | (bj<<k)
            s2 = base | (bj<<i) | (bk<<j) | (bi<<k)
            Q[idx[s1], col] += 0.5j * w
            Q[idx[s2], col] -= 0.5j * w
    return Q

def build_Q1_ell_sz(basis, L, kappa):
    """Exact Chalykh I_1 = sum_{i<j<k} (zt_ij+zt_jk+zt_ki) (S_i x S_j).S_k."""
    idx = {int(s): i for i, s in enumerate(basis)}
    dim = len(basis)
    Q = np.zeros((dim, dim), dtype=np.complex128)
    zt = [0.0] + [zt_comb(r, L, kappa) for r in range(1, L)]
    triples = [(i, j, k, zt[(i-j)%L]+zt[(j-k)%L]+zt[(k-i)%L]) for i in range(L) for j in range(i+1, L) for k in range(j+1, L)]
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

def memory_matrix_report(L=10, kappas=(0.0, 0.4, 0.8, 1.5, 3.0)):
    basis = sz0_basis(L)
    dim = len(basis)
    print(f"=== MEMORY MATRIX FOR Q_3(kappa) at L={L}, S^z=0 (dim={dim}) ===")
    for kappa in kappas:
        pots = make_potentials(L, kappa)
        H0 = build_H_sz(basis, L, pots['f0 (self)'])
        Q3 = build_Q3_ell_sz(basis, L, kappa)
        # Note: make Q3 orthogonal to Q1 if kappa > 0? No, for kappa>0 let's check both Q3 and Q3_perp!
        E0, U0 = eigh(H0)
        # Project Q3 onto eigenbasis
        Q3_e = U0.conj().T @ Q3 @ U0
        chi3 = np.sum(np.abs(Q3_e)**2) / dim # infinite-T <Q3^2>
        # Verify [H0, Q3] = 0!
        comm0 = np.linalg.norm(E0[:, None]*Q3_e - Q3_e*E0[None, :]) / np.linalg.norm(Q3_e)
        print(f"\nkappa = {kappa:.1f}: ||[H0, Q3]||/||Q3|| = {comm0:.2e}, chi3/L = {chi3/L:.5f}")
        print(f"  {'perturbation':12s} {'||v||_1':>8} {'<dotQ3^2>/chi3':>15} {'M3(0) [s=0.15]':>15} {'M3(0) [s=0.30]':>15} {'norm_M3/||v||_1^2':>17}")
        for name, v in pots.items():
            # v is symmetric on ring, L1 norm over r=1..L//2
            nv1 = np.sum(np.abs(v[1:]))
            V = build_H_sz(basis, L, v)
            V_e = U0.conj().T @ V @ U0
            # dot Q_3 = i [V, Q_3] (for epsilon = 1; rate scales as epsilon^2!)
            dQ_e = 1j * (V_e @ Q3_e - Q3_e @ V_e)
            fsum = (np.sum(np.abs(dQ_e)**2) / dim) / chi3
            # Zero-frequency memory kernel:
            # Gamma_3 = chi3^{-1} int_0^inf dt <dQ(t) dQ(0)> = (1/(2 chi3)) sum_{a,b} |dQ_{ab}|^2 * 2*pi*delta_eta(E_a - E_b) / dim
            # Using Gaussian broadening delta_sig(x) = exp(-x^2/(2*sig^2)) / (sqrt(2*pi)*sig):
            dE = E0[:, None] - E0[None, :]
            w2 = np.abs(dQ_e)**2
            # Exclude exact zero-energy sector (Wait: for tangent, dQ_{ab} ~ dE * <a|dQ3|b>, so Gaussian broadening captures O(sig^2) residual!)
            # Check both sig=0.15 and sig=0.30 (and subtract sig->0 scaling!):
            def M0(sig):
                return (np.pi / (chi3 * dim)) * np.sum(w2 * np.exp(-0.5*(dE/sig)**2) / (np.sqrt(2*np.pi)*sig))
            m1 = M0(0.15)
            m2 = M0(0.30)
            print(f"  {name:12s} {nv1:8.4f} {fsum:15.4e} {m1:15.4e} {m2:15.4e} {m1/(nv1**2 + 1e-30):17.4e}")

memory_matrix_report(L=10, kappas=(0.0, 0.4, 0.8, 1.5, 3.0))

# Also test HS Yangian Q_1^z (spin current!) memory matrix at kappa=0!
def build_Q1z_hs(basis, L):
    idx = {int(s): i for i, s in enumerate(basis)}
    dim = len(basis)
    Q = np.zeros((dim, dim), dtype=np.complex128)
    # Q1^z = sum_{i<j} cot(pi*(j-i)/L) (S_i x S_j)^z
    # (S_i x S_j)^z = (i/2)(S_i^- S_j^+ - S_i^+ S_j^-)
    pairs = [(i, j, 1.0/np.tan(np.pi*(j-i)/L)) for i in range(L) for j in range(i+1, L) if abs(np.tan(np.pi*(j-i)/L)) > 1e-12]
    for col in range(dim):
        s = int(basis[col])
        for i, j, w in pairs:
            bi = (s >> i) & 1; bj = (s >> j) & 1
            if bi == bj: continue
            s2 = s ^ (1 << i) ^ (1 << j)
            # convention: bit=1 means down, S^+ flips 1->0, S^- flips 0->1
            sgn = 1.0 if (bi == 0 and bj == 1) else -1.0
            Q[idx[s2], col] += 0.5j * w * sgn
    return Q

print("\n=== HALDANE-SHASTRY YANGIAN / SPIN CURRENT Q_1^z MEMORY MATRIX (L=10, kappa=0) ===")
L = 10
basis = sz0_basis(L)
dim = len(basis)
f_hs = np.array([0.0] + [np.sin(np.pi/L)**2 / np.sin(np.pi*r/L)**2 for r in range(1, L)])
H_hs = build_H_sz(basis, L, f_hs)
Q1z = build_Q1z_hs(basis, L)
E0, U0 = eigh(H_hs)
Q1_e = U0.conj().T @ Q1z @ U0
chi1 = np.sum(np.abs(Q1_e)**2) / dim
print(f"||[H_HS, Q1z]||/||Q1z|| = {np.linalg.norm(E0[:,None]*Q1_e - Q1_e*E0[None,:])/np.linalg.norm(Q1_e):.2e}, chi1/L = {chi1/L:.5f}")
d_ring = np.minimum(np.arange(L), L - np.arange(L))
# Compare Inozemtsev perturbation (small kappa=0.2, 0.4), cos(r)*f_hs, delta_{r,2}, delta_{r,1}!
f_k02 = np.array([0.0] + [wp_comb(r, L, 0.2) for r in range(1, L)]); f_k02 /= f_k02[1]
f_k04 = np.array([0.0] + [wp_comb(r, L, 0.4) for r in range(1, L)]); f_k04 /= f_k04[1]
v_tests = {
    'f_HS (self)': f_hs,
    'f_In(0.2)-f_HS': f_k02 - f_hs,
    'f_In(0.4)-f_HS': f_k04 - f_hs,
    'cos(r) f_HS': np.cos(1*d_ring)*f_hs,
    'cos(2r) f_HS': np.cos(2*d_ring)*f_hs,
    'delta_{r,2}': np.array([1.0 if (r==2 or r==L-2) else 0.0 for r in range(L)]),
    'delta_{r,1}': np.array([1.0 if (r==1 or r==L-1) else 0.0 for r in range(L)]),
}
dE = E0[:, None] - E0[None, :]
for name, v in v_tests.items():
    nv1 = np.sum(np.abs(v[1:]))
    V = build_H_sz(basis, L, v)
    V_e = U0.conj().T @ V @ U0
    dQ_e = 1j * (V_e @ Q1_e - Q1_e @ V_e)
    fsum = (np.sum(np.abs(dQ_e)**2) / dim) / chi1
    w2 = np.abs(dQ_e)**2
    m1 = (np.pi / (chi1 * dim)) * np.sum(w2 * np.exp(-0.5*(dE/0.15)**2) / (np.sqrt(2*np.pi)*0.15))
    m2 = (np.pi / (chi1 * dim)) * np.sum(w2 * np.exp(-0.5*(dE/0.30)**2) / (np.sqrt(2*np.pi)*0.30))
    print(f"  {name:16s} ||v||_1={nv1:6.4f}  <dQ1^2>/chi1={fsum:11.4e}  M(0)[.15]={m1:11.4e}  M(0)[.30]={m2:11.4e}  M/||v||_1^2={m1/(nv1**2+1e-30):10.4e}")
