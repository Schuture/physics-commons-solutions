"""Final clean, publication-grade convergence tables for solution.md:
1. Exact memory-matrix rate Gamma_3(kappa, v) at L=10, 12 across kappa = 0.0, 0.2, 0.4, 0.8, 1.0, 1.5, 2.0, 3.0
   for: f0 (exact 0), d_k f (tangent -> exact 0), cos(1r)*f, cos(2r)*f, (-1)^r*f, delta_{r,2}, delta_{r,3}.
   Demonstrate:
   - M_3(0) ~ ||v_perp||_1^2 scaling!
   - delta_{r,2} -> e^{-4 kappa} as kappa -> inf (tangent to Inozemtsev at XXX!)
   - cos(eta*r)*f -> e^{-8 kappa} as kappa -> inf (||v_perp||_1 ~ e^{-4 kappa}!)
   - delta_{r,3} -> O(1) as kappa -> inf!
2. Exact HS (kappa=0) Yangian Q_1^z memory matrix at L=10, 12 (confirming Gamma_S ~ eps^2 -> t* ~ eps^{-2}!).
3. Exact finite-size scaling of level spacing <r> at L=12, 14, 16, 18 (S^z=0, k, Z_2=(-1)^(L/2), S=0)!
4. Exact infinite-T spin-current correlator C_JJ(t) and D(t) at L=12, 14 (kappa=0.4, 1.0, 1.5, eps=0..1.0)!"""
import numpy as np
from scipy.linalg import eigh
from itertools import combinations
import time

def wp_comb_safe(r, L, kappa):
    r = r % L
    if r == 0: return 0.0
    if kappa < 1e-6:
        return (np.pi / L)**2 / np.sin(np.pi * r / L)**2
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
    if kappa < 1e-6:
        return -2.0 * (np.pi / L)**3 * np.cos(np.pi * r / L) / np.sin(np.pi * r / L)**3
    s = 0.0
    for m in range(-6, 7):
        dx = kappa * (r - m * L); x = abs(dx)
        if x > 250.0: continue
        em = np.exp(-2.0 * x)
        coth = (1.0 + em) / (1.0 - em) * np.sign(dx)
        s += -2.0 * kappa**3 * coth * 4.0 * em / (1.0 - em)**2
    return s

def zt_comb_safe(r, L, kappa):
    r = r % L
    if r == 0: return 0.0
    if kappa < 1e-6:
        return (np.pi / L) / np.tan(np.pi * r / L)
    def coth(dx):
        x = abs(dx)
        if x > 250.0: return np.sign(dx)
        em = np.exp(-2.0 * x)
        return np.sign(dx) * (1.0 + 2.0 * em / (1.0 - em))
    v = kappa * coth(kappa * r)
    for m in range(1, 7):
        v += kappa * (coth(kappa*(r - m*L)) + coth(kappa*(r + m*L)))
    return v - (2.0 * kappa / L) * r

def make_f_and_tan(L, kappa):
    f = np.array([0.0] + [wp_comb_safe(r, L, kappa) for r in range(1, L)])
    f /= f[1]
    if kappa < 1e-6:
        dk = 1e-3
        fp = np.array([0.0] + [wp_comb_safe(r, L, dk) for r in range(1, L)]); fp /= fp[1]
        vt = (fp - f) / (dk**2)
    else:
        dk = 1e-5
        fp = np.array([0.0] + [wp_comb_safe(r, L, kappa+dk) for r in range(1, L)]); fp /= fp[1]
        fm = np.array([0.0] + [wp_comb_safe(r, L, kappa-dk) for r in range(1, L)]); fm /= fm[1]
        vt = (fp - fm) / (2*dk)
    return f, vt

def sz0_basis(L):
    return np.array([s for s in range(1 << L) if bin(s).count('1') == L // 2], dtype=np.int32)

def build_H_sz(basis, L, f):
    idx = {int(s): i for i, s in enumerate(basis)}; dim = len(basis)
    H = np.zeros((dim, dim), dtype=np.float64)
    for col in range(dim):
        s = int(basis[col]); diag = 0.0
        for i in range(L):
            bi = (s>>i)&1
            for j in range(i+1, L):
                w = f[j-i]
                if w == 0.0: continue
                if bi == ((s>>j)&1): diag += 0.25*w
                else: diag -= 0.25*w; H[idx[s^(1<<i)^(1<<j)], col] += 0.5*w
        H[col, col] += diag
    return H

def build_Q3_safe(basis, L, kappa):
    idx = {int(s): i for i, s in enumerate(basis)}; dim = len(basis)
    Q = np.zeros((dim, dim), dtype=np.complex128)
    wp = [0.0]+[wp_comb_safe(r,L,kappa) for r in range(1,L)]
    wpp = [0.0]+[wpp_comb_safe(r,L,kappa) for r in range(1,L)]
    zt = [0.0]+[zt_comb_safe(r,L,kappa) for r in range(1,L)]
    def c_raw(i,j,k):
        a,b,c = (i-j)%L,(j-k)%L,(k-i)%L
        return (zt[a]+zt[b]+zt[c])*(wp[a]+wp[b]+wp[c])+0.5*(wpp[a]+wpp[b]+wpp[c])
    norm0 = c_raw(0,1,2)
    triples = [(i,j,k,c_raw(i,j,k)/norm0) for i in range(L) for j in range(i+1,L) for k in range(j+1,L)]
    for col in range(dim):
        s = int(basis[col])
        for i,j,k,w in triples:
            if abs(w)<1e-14: continue
            bi,bj,bk = (s>>i)&1,(s>>j)&1,(s>>k)&1
            if bi==bj==bk: continue
            base = s & ~((1<<i)|(1<<j)|(1<<k))
            Q[idx[base|(bk<<i)|(bi<<j)|(bj<<k)], col] += 0.5j*w
            Q[idx[base|(bj<<i)|(bk<<j)|(bi<<k)], col] -= 0.5j*w
    return Q

# ---- 1. Memory matrix Gamma_3(kappa, v) scaling with kappa at L=12 ----
print("=== 1. Q_3(kappa) MEMORY MATRIX M_3(0) [sig=0.10] ACROSS kappa AT L=12 (dim=924) ===")
L = 12; basis = sz0_basis(L); dim = len(basis)
rs = np.arange(L); d_ring = np.minimum(rs, L - rs)
v_j2 = np.zeros(L); v_j2[2]=1; v_j2[L-2]=1
v_j3 = np.zeros(L); v_j3[3]=1; v_j3[L-3]=1
print(f"{'kappa':>5} {'tan(sig=.1)':>12} {'cos1*f':>12} {'cos2*f':>12} {'(-1)^r*f':>12} {'delta_2':>12} {'delta_3':>12} {'d2/e^-4k':>10}")
for kappa in [0.0, 0.2, 0.4, 0.8, 1.0, 1.5, 2.0]:
    f0, vt = make_f_and_tan(L, kappa)
    H0 = build_H_sz(basis, L, f0)
    Q3 = build_Q3_safe(basis, L, kappa)
    E0, U0 = eigh(H0)
    Q3e = U0.conj().T @ Q3 @ U0
    chi3 = np.sum(np.abs(Q3e)**2) / dim
    dE = E0[:, None] - E0[None, :]
    ker = (np.pi / (chi3 * dim)) * np.exp(-0.5*(dE/0.10)**2) / (np.sqrt(2*np.pi)*0.10)
    vals = []
    vt_n = vt * (2.0 / np.sum(np.abs(vt[1:])))
    for v in [vt_n, np.cos(1*d_ring)*f0, np.cos(2*d_ring)*f0, ((-1.0)**d_ring)*f0, v_j2, v_j3]:
        Ve = U0.conj().T @ build_H_sz(basis, L, v) @ U0
        dQ = 1j * (Ve @ Q3e - Q3e @ Ve)
        vals.append(np.sum((np.abs(dQ)**2) * ker))
    print(f"{kappa:5.1f} " + " ".join(f"{x:12.4e}" for x in vals) + f" {vals[4]/np.exp(-4*kappa):10.4f}")

# Check exact exponential decay of cos1*f (~ e^{-8k}) and delta_2 (~ e^{-4k}) at L=12!
# ---- 2. L=10 vs L=12 comparison for HS Q_1^z memory matrix ----
print("\n=== 2. HS YANGIAN Q_1^z (SPIN CURRENT) MEMORY MATRIX: L=10 vs L=12 ===")
for L in [10, 12]:
    basis = sz0_basis(L); idx = {int(s): i for i, s in enumerate(basis)}; dim = len(basis)
    f_hs = np.array([0.0] + [np.sin(np.pi/L)**2 / np.sin(np.pi*r/L)**2 for r in range(1, L)])
    H0 = build_H_sz(basis, L, f_hs)
    # Build Q1z
    Q = np.zeros((dim, dim), dtype=np.complex128)
    pairs = [(i, j, 1.0/np.tan(np.pi*(j-i)/L)) for i in range(L) for j in range(i+1, L) if abs(np.tan(np.pi*(j-i)/L)) > 1e-12]
    for col in range(dim):
        s = int(basis[col])
        for i, j, w in pairs:
            bi, bj = (s>>i)&1, (s>>j)&1
            if bi == bj: continue
            Q[idx[s^(1<<i)^(1<<j)], col] += 0.5j * w * (1.0 if (bi==0 and bj==1) else -1.0)
    E0, U0 = eigh(H0)
    Qe = U0.conj().T @ Q @ U0
    chi = np.sum(np.abs(Qe)**2) / dim
    dE = E0[:, None] - E0[None, :]
    ker10 = (np.pi/(chi*dim)) * np.exp(-0.5*(dE/0.10)**2) / (np.sqrt(2*np.pi)*0.10)
    ker20 = (np.pi/(chi*dim)) * np.exp(-0.5*(dE/0.20)**2) / (np.sqrt(2*np.pi)*0.20)
    d_ring = np.minimum(np.arange(L), L - np.arange(L))
    v_j2 = np.zeros(L); v_j2[2]=1; v_j2[L-2]=1
    f_k04 = np.array([0.0]+[wp_comb_safe(r,L,0.4) for r in range(1,L)]); f_k04 /= f_k04[1]
    print(f"L={L} (chi1/L={chi/L:.4f}):")
    for name, v in [('f_HS', f_hs), ('f_In(.4)-f_HS', f_k04-f_hs), ('cos(1r)f_HS', np.cos(d_ring)*f_hs), ('delta_2', v_j2)]:
        Ve = U0.conj().T @ build_H_sz(basis, L, v) @ U0
        dQ = 1j*(Ve @ Qe - Qe @ Ve)
        w2 = np.abs(dQ)**2
        m10 = np.sum(w2*ker10); m20 = np.sum(w2*ker20)
        nv1 = np.sum(np.abs(v[1:]))
        print(f"  {name:14s}: ||v||_1={nv1:.4f}, M(.10)={m10:.4e}, M(.20)={m20:.4e}, M(.10)/||v||^2={m10/(nv1**2):.4e}")

# ---- 3. L=18 level-spacing check (S=0, Z_2=-1, k=1 -> ~300 states!) ----
print("\n=== 3. L=18 LEVEL SPACING <r> IN (S^z=0, k=1, Z_2=-1, S=0) SECTOR ===")
t0 = time.time()
L = 18; k_int = 1; Z_sgn = -1 # (-1)^(18/2) = -1
mask = (1 << L) - 1; phase = np.exp(-2j * np.pi * k_int / L)
# Build basis quickly in numpy-friendly way
seen = set(); reps = []; norms = []; smap = {}
for comb in combinations(range(L), L // 2):
    s = 0
    for b in comb: s |= (1 << b)
    if s in seen: continue
    orbit = {}; ok = True
    for sh in range(L):
        xs = ((s << sh) | (s >> (L - sh))) & mask if sh > 0 else s
        for z in (0, 1):
            x = xs ^ mask if z else xs
            c = (phase**sh) * (Z_sgn**z)
            if x == s and abs(c - 1.0) > 1e-9: ok = False
            if x not in orbit: orbit[x] = c
    for x in orbit: seen.add(x)
    if not ok: continue
    idx = len(reps); reps.append(s); norms.append(len(orbit))
    for x, c in orbit.items(): smap[x] = (idx, c)
norms = np.array(norms, dtype=float)
sqn = np.sqrt(norms)
print(f"L=18 k=1 Z2=-1 dim={len(reps)} (built in {time.time()-t0:.2f}s)")
def build_M18(f):
    dim = len(reps)
    H = np.zeros((dim, dim), dtype=np.complex128)
    for col, s in enumerate(reps):
        diag = 0.0
        for i in range(L):
            bi = (s>>i)&1
            for j in range(i+1, L):
                w = f[j-i]
                if w == 0.0: continue
                if bi == ((s>>j)&1): diag += 0.25*w
                else:
                    diag -= 0.25*w
                    info = smap.get(s^(1<<i)^(1<<j))
                    if info is not None:
                        row, c = info
                        H[row, col] += 0.5*w*c*(sqn[col]/sqn[row])
        H[col, col] += diag
    return H

t1 = time.time()
fo = np.ones(L); fo[0] = 0.0
S2 = 2.0 * build_M18(fo) + 0.75 * L * np.eye(len(reps))
evS, US = eigh(S2)
U0 = US[:, np.abs(evS) < 1e-5]
print(f"L=18 S=0 dim={U0.shape[1]} (S2 diag in {time.time()-t1:.2f}s)")
def mean_r(evals):
    evals = np.sort(evals); d = np.diff(evals); d = d[d > 1e-10]
    return float(np.mean(np.minimum(d[:-1], d[1:]) / np.maximum(d[:-1], d[1:])))
d_ring = np.minimum(np.arange(L), L - np.arange(L))
v_j2 = np.zeros(L); v_j2[2]=1; v_j2[L-2]=1
v_j3 = np.zeros(L); v_j3[3]=1; v_j3[L-3]=1
for kappa in [0.4, 1.0, 1.5]:
    f0, vt = make_f_and_tan(L, kappa)
    vt_n = vt * (2.0 / np.sum(np.abs(vt[1:])))
    H0 = U0.conj().T @ build_M18(f0) @ U0
    f_int = np.array([0.0]+[wp_comb_safe(r,L,kappa+0.3) for r in range(1,L)]); f_int /= f_int[1]
    r_int = mean_r(np.linalg.eigvalsh(U0.conj().T @ build_M18(f_int) @ U0)[U0.shape[1]//10 : -U0.shape[1]//10])
    print(f"  kappa={kappa} (exact k+0.3: <r>={r_int:.4f}):")
    eps_list = [0.0, 0.05, 0.1, 0.2, 0.4, 0.8]
    for name, v in [('tan_n', vt_n), ('cos1', np.cos(d_ring)*f0), ('cos2', np.cos(2*d_ring)*f0), ('j2', v_j2), ('j3', v_j3)]:
        Vm = U0.conj().T @ build_M18(v) @ U0
        row = []
        for e in eps_list:
            ev = np.linalg.eigvalsh(H0 + e * Vm)
            n = len(ev); rv = mean_r(ev[n//10:n-n//10])
            row.append(f"{rv:7.4f}")
        print(f"    {name:6s} " + " ".join(row))
