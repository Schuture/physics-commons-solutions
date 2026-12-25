"""1. Level-spacing statistics <r> with FIXED total-S=0 symmetry (Z_2 = (-1)^(L/2)!)
   and averaged over momenta k=1..L/2-1 (huge level counts!) at L=14, 16, 18 (kappa=0.4, 1.0, 1.5).
2. Tangent test: compare true integrable step f_{k+dk} vs linear tangent f_k + dk * d_k f_k
   vs cos(1r)*f, cos(2r)*f, (-1)^r*f, delta_{r,2}.
3. Q_3 memory matrix: check projection of cos(1r)*f onto span(f_0, d_k f_k) and check
   exact S_{dQ3}(omega) and M_3(0) vs sigma and L=10, 12!"""
import numpy as np
from scipy.linalg import eigh
from itertools import combinations
import time

def wp_comb_safe(r, L, kappa):
    r = r % L
    if r == 0: return 0.0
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
        dx = kappa * (r - m * L); x = abs(dx)
        if x > 250.0: continue
        em = np.exp(-2.0 * x)
        coth = (1.0 + em) / (1.0 - em) * np.sign(dx)
        s += -2.0 * kappa**3 * coth * 4.0 * em / (1.0 - em)**2
    return s

def zt_comb_safe(r, L, kappa):
    r = r % L
    if r == 0: return 0.0
    def coth(dx):
        x = abs(dx)
        if x > 250.0: return np.sign(dx)
        em = np.exp(-2.0 * x)
        return np.sign(dx) * (1.0 + 2.0 * em / (1.0 - em))
    v = kappa * coth(kappa * r)
    for m in range(1, 7):
        v += kappa * (coth(kappa*(r - m*L)) + coth(kappa*(r + m*L)))
    return v - (2.0 * kappa / L) * r

def make_f_and_vs(L, kappa):
    f = np.array([0.0] + [wp_comb_safe(r, L, kappa) for r in range(1, L)])
    f /= f[1]
    dk = 1e-5
    fp = np.array([0.0] + [wp_comb_safe(r, L, kappa+dk) for r in range(1, L)]); fp /= fp[1]
    fm = np.array([0.0] + [wp_comb_safe(r, L, kappa-dk) for r in range(1, L)]); fm /= fm[1]
    v_tan = (fp - fm) / (2*dk)
    v_tan_n = v_tan * (2.0 / np.sum(np.abs(v_tan[1:])))
    rs = np.arange(L); d_ring = np.minimum(rs, L - rs)
    v_j2 = np.zeros(L); v_j2[2] = 1.0; v_j2[L-2] = 1.0
    return f, {
        'tan_n': v_tan_n,
        'cos1':  np.cos(1*d_ring)*f,
        'cos2':  np.cos(2*d_ring)*f,
        'alt':   ((-1.0)**d_ring)*f,
        'j2':    v_j2,
    }, v_tan

def bit_rev(s, L):
    r = 0
    for i in range(L):
        if (s >> i) & 1: r |= (1 << (L - 1 - i))
    return r

def build_mom_Z_basis(L, k_int, Z_sgn):
    """Build basis in (S^z=0, momentum=k_int, spin-flip=Z_sgn).
    For 1 <= k_int < L/2, PT is anti-unitary symmetry -> real spectrum, GOE when chaotic!"""
    mask = (1 << L) - 1
    phase = np.exp(-2j * np.pi * k_int / L)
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
        idx = len(reps)
        reps.append(s); norms.append(len(orbit))
        for x, c in orbit.items(): smap[x] = (idx, c)
    return reps, np.array(norms, dtype=float), smap

def build_mat_mom_Z(L, f, reps, norms, smap):
    dim = len(reps)
    H = np.zeros((dim, dim), dtype=np.complex128)
    sqn = np.sqrt(norms)
    for col, s in enumerate(reps):
        diag = 0.0
        for i in range(L):
            bi = (s >> i) & 1
            for j in range(i+1, L):
                w = f[j - i]
                if w == 0.0: continue
                if bi == ((s >> j) & 1): diag += 0.25 * w
                else:
                    diag -= 0.25 * w
                    info = smap.get(s ^ (1 << i) ^ (1 << j))
                    if info is not None:
                        row, c = info
                        H[row, col] += 0.5 * w * c * (sqn[col] / sqn[row])
        H[col, col] += diag
    return H

def mean_r(evals):
    evals = np.sort(evals)
    d = np.diff(evals)
    d = d[d > 1e-10]
    if len(d) < 5: return np.nan, 0
    return float(np.mean(np.minimum(d[:-1], d[1:]) / np.maximum(d[:-1], d[1:]))), len(d)

print("=== 1. LEVEL SPACING <r> IN RESOLVED (S^z=0, k, Z_2=(-1)^(L/2), S=0) SECTOR ===")
print("Poisson = 0.3863, GOE = 0.5307 (averaged over k=1..L/2-1 for high statistics!)")
for L in [14, 16]:
    Z_sgn = 1 if (L // 2) % 2 == 0 else -1
    t0 = time.time()
    # Precompute S=0 projector for each k in 1..L/2-1
    k_list = list(range(1, L // 2))
    sectors = []
    f_ones = np.ones(L); f_ones[0] = 0.0
    for k in k_list:
        reps, norms, smap = build_mom_Z_basis(L, k, Z_sgn)
        S2 = 2.0 * build_mat_mom_Z(L, f_ones, reps, norms, smap) + 0.75 * L * np.eye(len(reps))
        ev_s, U_s = eigh(S2)
        U0 = U_s[:, np.abs(ev_s) < 1e-5]
        if U0.shape[1] > 10:
            sectors.append((k, reps, norms, smap, U0))
    tot_S0 = sum(s[4].shape[1] for s in sectors)
    print(f"\nL={L} (Z_2={Z_sgn:+d}, {len(sectors)} k-blocks, total S=0 states={tot_S0}, prep={time.time()-t0:.2f}s):")
    for kappa in [0.4, 1.0, 1.5]:
        f0, vs, vtan = make_f_and_vs(L, kappa)
        # Check orthogonal component of each v wrt span(f0, vtan)!
        B = np.column_stack([f0[1:], vtan[1:]])
        print(f"  kappa={kappa}:")
        H0_list = [s[4].conj().T @ build_mat_mom_Z(L, f0, s[1], s[2], s[3]) @ s[4] for s in sectors]
        eps_list = [0.0, 0.05, 0.1, 0.2, 0.4, 0.8]
        # Also test EXACT integrable curve f_{k+0.3} (must be Poisson!)
        f_int = np.array([0.0] + [wp_comb_safe(r, L, kappa + 0.3) for r in range(1, L)]); f_int /= f_int[1]
        r_all = []
        for H0, sec in zip(H0_list, sectors):
            Hm = sec[4].conj().T @ build_mat_mom_Z(L, f_int, sec[1], sec[2], sec[3]) @ sec[4]
            ev = np.linalg.eigvalsh(Hm); n = len(ev)
            rv, cnt = mean_r(ev[n//10:n-n//10])
            if cnt > 0: r_all.append((rv, cnt))
        r_int = sum(a*b for a,b in r_all)/sum(b for _,b in r_all)
        print(f"    {'exact_k+.3':10s} (integrable check): <r> = {r_int:.4f}")
        print(f"    {'pert':8s} {'||v||1':>6} {'||v_p||1':>8}  " + " ".join(f"e={e:<5.2f}" for e in eps_list))
        for name in ['tan_n', 'cos1', 'cos2', 'alt', 'j2']:
            v = vs[name]
            coef, *_ = np.linalg.lstsq(B, v[1:], rcond=None)
            vp = v[1:] - B @ coef
            nv1 = np.sum(np.abs(v[1:])); nvp1 = np.sum(np.abs(vp))
            V_list = [sec[4].conj().T @ build_mat_mom_Z(L, v, sec[1], sec[2], sec[3]) @ sec[4] for sec in sectors]
            row = []
            for eps in eps_list:
                r_all = []
                for H0, Vm in zip(H0_list, V_list):
                    ev = np.linalg.eigvalsh(H0 + eps * Vm)
                    n = len(ev)
                    rv, cnt = mean_r(ev[n//10:n-n//10])
                    if cnt > 0: r_all.append((rv, cnt))
                r_avg = sum(a*b for a,b in r_all)/sum(b for _,b in r_all)
                row.append(f"{r_avg:7.4f}")
            print(f"    {name:8s} {nv1:6.3f} {nvp1:8.4f}  " + " ".join(row))

# Quick check of tangent projection for cos1, cos2, alt, j2 in the INFINITE hyperbolic limit!
print("\n=== 2. INFINITE-CHAIN PROJECTION OF v(r) ONTO span(f_k, d_k f_k) ===")
rs = np.arange(1, 50, dtype=float)
for kappa in [0.4, 0.8, 1.0, 1.5, 2.0]:
    f = (np.sinh(kappa) / np.sinh(kappa * rs))**2
    dk = 1e-6
    fp = (np.sinh(kappa+dk) / np.sinh((kappa+dk) * rs))**2
    fm = (np.sinh(kappa-dk) / np.sinh((kappa-dk) * rs))**2
    vt = (fp - fm) / (2*dk)
    B = np.column_stack([f, vt])
    print(f"kappa={kappa}: ||f||_1={np.sum(f):.4f}, ||d_k f||_1={np.sum(np.abs(vt)):.4f}, f(2)={f[1]:.5f}, f(3)={f[2]:.5f}")
    for name, v in [('cos(1r)f', np.cos(1*rs)*f), ('cos(2r)f', np.cos(2*rs)*f),
                    ('(-1)^r f', ((-1)**rs)*f), ('delta_2', (rs==2).astype(float)),
                    ('delta_3', (rs==3).astype(float))]:
        coef, *_ = np.linalg.lstsq(B, v, rcond=None)
        vp = v - B @ coef
        # Also print leading non-tangent moments v_p(2), v_p(3)!
        print(f"  {name:9s}: ||v||_1={np.sum(np.abs(v)):.4f}, ||v_perp||_1={np.sum(np.abs(vp)):.5f} (ratio={np.sum(np.abs(vp))/np.sum(np.abs(v)):.4f}), c_f={coef[0]:+.4f}, c_dk={coef[1]:+.4f}")

# Check exact Q3 memory matrix at L=12 normalized by ||v_perp||_1^2!
print("\n=== 3. RECHECK Q3 M_3(0) AT L=12, k=0.4, 1.0 NORMALIZED BY ||v_perp||_1^2 ===")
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

L = 12; basis = sz0_basis(L); dim = len(basis)
for kappa in [0.4, 1.0]:
    f0, vs, vtan = make_f_and_vs(L, kappa)
    H0 = build_H_sz(basis, L, f0)
    Q3 = build_Q3_safe(basis, L, kappa)
    E0, U0 = eigh(H0)
    Q3e = U0.conj().T @ Q3 @ U0
    chi3 = np.sum(np.abs(Q3e)**2) / dim
    dE = E0[:, None] - E0[None, :]
    # Compare v_cos1 vs v_cos1_perp (subtracting span(f0, vtan))!
    B = np.column_stack([f0[1:], vtan[1:]])
    # Also test delta_{r,3}!
    v_j3 = np.zeros(L); v_j3[3] = 1.0; v_j3[L-3] = 1.0
    vs['j3'] = v_j3
    print(f"L=12, kappa={kappa}:")
    for name in ['cos1', 'cos2', 'alt', 'j2', 'j3']:
        v = vs[name]
        coef, *_ = np.linalg.lstsq(B, v[1:], rcond=None)
        vp = np.zeros(L); vp[1:] = v[1:] - B @ coef
        nvp1 = np.sum(np.abs(vp[1:]))
        Vpe = U0.conj().T @ build_H_sz(basis, L, vp) @ U0
        dQ = 1j * (Vpe @ Q3e - Q3e @ Vpe)
        w2 = np.abs(dQ)**2 / (dim * chi3)
        m05 = np.pi * np.sum(w2 * np.exp(-0.5*(dE/0.05)**2)/(np.sqrt(2*np.pi)*0.05))
        m10 = np.pi * np.sum(w2 * np.exp(-0.5*(dE/0.10)**2)/(np.sqrt(2*np.pi)*0.10))
        m20 = np.pi * np.sum(w2 * np.exp(-0.5*(dE/0.20)**2)/(np.sqrt(2*np.pi)*0.20))
        print(f"  {name:5s}: ||v_perp||_1={nvp1:.4f}, M(.05)={m05:.3e}, M(.10)={m10:.3e}, M(.20)={m20:.3e}, M(.10)/||vp||^2={m10/(nvp1**2+1e-30):.3e}")
