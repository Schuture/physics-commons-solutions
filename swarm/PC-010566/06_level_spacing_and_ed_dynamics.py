"""Exact Diagonalization (L=12, 14, 16) in resolved symmetry sectors:
1. Level-spacing ratio <r> (Poisson=0.3863 -> GOE=0.5307) in S^z=0, k, P, Z_2, AND resolved total S=0!
   Compare:
   - v(r) = d_k f_k(r) (integrable tangent -> MUST stay Poisson at small/moderate eps!)
   - v(r) = cos(1*r)*f_k(r)
   - v(r) = cos(2*r)*f_k(r)
   - v(r) = delta_{r,2}
   - v(r) = f_k(r) (exact rescaling -> identically Poisson!)
2. Infinite-T dynamics: spin current <J_S(t) J_S(0)>/L, effective D(t), and <Q_3(t) Q_3(0)>/chi_3
   (via Krylov/exact diag) across kappa = 0.4, 1.0, 1.5 and eps = 0, 0.1, 0.2, 0.4, 0.8!
Note: Keep CPU = 1 core, runtime < 60s."""
import numpy as np
from scipy.linalg import eigh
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

def make_f_and_vs(L, kappa):
    f = np.array([0.0] + [wp_comb_safe(r, L, kappa) for r in range(1, L)])
    f /= f[1]
    dk = 1e-5
    fp = np.array([0.0] + [wp_comb_safe(r, L, kappa+dk) for r in range(1, L)]); fp /= fp[1]
    fm = np.array([0.0] + [wp_comb_safe(r, L, kappa-dk) for r in range(1, L)]); fm /= fm[1]
    v_tan = (fp - fm) / (2*dk)
    # Normalize v_tan so ||v_tan||_1 (over r=1..L-1) = 2.0 (same scale as delta_{r,2}!)
    v_tan_n = v_tan * (2.0 / np.sum(np.abs(v_tan[1:])))
    rs = np.arange(L)
    d_ring = np.minimum(rs, L - rs)
    v_cos1 = np.cos(1*d_ring) * f
    v_cos2 = np.cos(2*d_ring) * f
    v_j2 = np.zeros(L); v_j2[2] = 1.0; v_j2[L-2] = 1.0
    return f, {
        'tan_n': v_tan_n,
        'cos1':  v_cos1,
        'cos2':  v_cos2,
        'j2':    v_j2,
    }

def bit_rev(s, L):
    r = 0
    for i in range(L):
        if (s >> i) & 1:
            r |= (1 << (L - 1 - i))
    return r

def build_sym_basis_k0(L, k_int, use_P=True, P_sgn=1, Z_sgn=1):
    """Basis in S^z=0 with momentum k_int, optional reflection P=P_sgn (for k=0, L/2),
    and spin-flip Z_2=Z_sgn."""
    mask = (1 << L) - 1
    def rot(s, sh):
        if sh == 0: return s
        return ((s << sh) | (s >> (L - sh))) & mask
    # Generate all S^z=0 integers fast using itertools or Gosper's hack
    from itertools import combinations
    seen = set()
    reps = []
    norms = []
    # Map any state s -> (rep_idx, coeff) where |psi_r> = (1/norm) sum_{g in G} chi(g) g|r>
    state_map = {}
    phase = np.exp(-2j * np.pi * k_int / L)
    # Group elements: (sh, p, z) where p in {0,1} (if use_P), z in {0,1}
    p_vals = (0, 1) if use_P else (0,)
    z_vals = (0, 1)
    def apply_g(s, sh, p, z):
        x = rot(s, sh)
        if p: x = bit_rev(x, L)
        if z: x = x ^ mask
        return x
    def chi_g(sh, p, z):
        # character for projecting: |rep> = C sum chi^*(g) g|r>
        return (phase**sh) * (P_sgn**p) * (Z_sgn**z)
    G_size = L * len(p_vals) * len(z_vals)
    # Actually only need k_int in {1..L//2-1} with Z_sgn=1 (no P needed -> complex -> GUE? No, PT makes it real GOE!).
    # Using k_int=1 with Z_sgn=+1 and P_sgn is NOT valid for k=1; wait: for k=1, H is symmetric under P*T,
    # so eigenvalues follow GOE! Even better: use k_int=0, P=+1, Z=+1 (purely real symmetric!).
    for comb in combinations(range(L), L // 2):
        s = 0
        for b in comb: s |= (1 << b)
        if s in seen: continue
        # Compute stabilizer and orbit
        orbit = {}
        ok = True
        for sh in range(L):
            for p in p_vals:
                for z in z_vals:
                    x = apply_g(s, sh, p, z)
                    c = chi_g(sh, p, z)
                    if x == s and abs(c - 1.0) > 1e-9:
                        ok = False
                    if x not in orbit:
                        orbit[x] = c
        for x in orbit: seen.add(x)
        if not ok: continue
        # norm^2 = (G_size^2 / |orbit|) ... actually let |r> = (1/sqrt(|orbit|)) sum_{x in orbit} chi_x |x>
        idx = len(reps)
        reps.append(s)
        norms.append(len(orbit)) # |orbit|
        for x, c in orbit.items():
            state_map[x] = (idx, c)
    return reps, np.array(norms, dtype=float), state_map, p_vals, z_vals

def build_mat_sym(L, f, reps, norms, state_map, kind='iso'):
    """Build real symmetric (for k=0, L/2) or Hermitian matrix of sum_{i<j} f(d) S_i.S_j."""
    dim = len(reps)
    H = np.zeros((dim, dim), dtype=np.float64)
    # Check if complex chars exist (here we only use k=0 or k=L/2 -> real!)
    sqn = np.sqrt(norms)
    for col, s in enumerate(reps):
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
                    if kind == 'iso':
                        s2 = s ^ (1 << i) ^ (1 << j)
                        info = state_map.get(s2)
                        if info is not None:
                            row, c = info
                            H[row, col] += 0.5 * w * c.real * (sqn[col] / sqn[row])
        H[col, col] += diag
    return H

def mean_r(evals):
    evals = np.sort(evals)
    diffs = np.diff(evals)
    # drop near-exact degeneracies < 1e-10
    diffs = diffs[diffs > 1e-10]
    if len(diffs) < 5: return np.nan, 0
    rs = np.minimum(diffs[:-1], diffs[1:]) / np.maximum(diffs[:-1], diffs[1:])
    return float(np.mean(rs)), len(diffs)

def level_spacing_study():
    print("=== 1. LEVEL SPACING STATISTICS <r> IN S^z=0, k=0, P=+1, Z_2=+1, TOTAL S=0 (even S!) ===")
    print("Note: Poisson = 0.3863, GOE = 0.5307. Resolving total S (using S^2!) is CRITICAL!")
    for L in [12, 14, 16]:
        t0 = time.time()
        reps, norms, smap, _, _ = build_sym_basis_k0(L, 0, use_P=True, P_sgn=1, Z_sgn=1)
        f_ones = np.ones(L); f_ones[0] = 0.0
        S2 = 2.0 * build_mat_sym(L, f_ones, reps, norms, smap) + 0.75 * L * np.eye(len(reps))
        evals_S2, U_S2 = eigh(S2)
        # Note Z_2=+1 in S^z=0 selects even total S (S = 0, 2, 4, ...)!
        # Restrict to S = 0!
        mask_S0 = np.abs(evals_S2) < 1e-5
        U_S0 = U_S2[:, mask_S0]
        print(f"\nL={L} (sector dim={len(reps)}, S=0 dim={U_S0.shape[1]}, build={time.time()-t0:.2f}s):")
        kappa = 1.0
        f0, vs = make_f_and_vs(L, kappa)
        H0 = U_S0.T @ build_mat_sym(L, f0, reps, norms, smap) @ U_S0
        V_mats = {name: U_S0.T @ build_mat_sym(L, v, reps, norms, smap) @ U_S0 for name, v in vs.items()}
        eps_list = [0.0, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8]
        # header
        print(f"  {'pert':8s} ||v||1  " + " ".join(f"e={e:<5.2f}" for e in eps_list))
        for name, Vm in V_mats.items():
            nv1 = np.sum(np.abs(vs[name][1:]))
            row = []
            for eps in eps_list:
                ev = np.linalg.eigvalsh(H0 + eps * Vm)
                # drop edge 10% of spectrum for bulk <r>
                n = len(ev); lo, hi = n//10, n - n//10
                rval, _ = mean_r(ev[lo:hi])
                row.append(f"{rval:7.4f}")
            print(f"  {name:8s} {nv1:6.3f}  " + " ".join(row))
        # Also test kappa = 0.4 at L=14, 16!
        if L >= 14:
            for kap in [0.4, 1.5]:
                f0k, vsk = make_f_and_vs(L, kap)
                H0k = U_S0.T @ build_mat_sym(L, f0k, reps, norms, smap) @ U_S0
                print(f"  [kappa={kap}]")
                for name in ['tan_n', 'cos1', 'cos2', 'j2']:
                    nv1 = np.sum(np.abs(vsk[name][1:]))
                    Vmk = U_S0.T @ build_mat_sym(L, vsk[name], reps, norms, smap) @ U_S0
                    row = []
                    for eps in [0.0, 0.05, 0.1, 0.2, 0.4, 0.8]:
                        ev = np.linalg.eigvalsh(H0k + eps * Vmk)
                        n = len(ev); lo, hi = n//10, n - n//10
                        rval, _ = mean_r(ev[lo:hi])
                        row.append(f"{rval:7.4f}")
                    print(f"    {name:6s} {nv1:6.3f}  " + " ".join(row))

level_spacing_study()

# ---- 2. Infinite-T Spin Current Correlator C_JJ(t) and D(t) at L=12, 14 in S^z=0, k=0, P=-1, Z_2=-1 ----
# Wait: J_S^z = sum_{i<j} d_signed(i,j) f(|i-j|) (S_i x S_j)^z is:
#   - k = 0 (translation invariant!)
#   - P = -1 (odd under spatial reflection!)
#   - Z_2 = -1 (odd under spin flip S^z -> -S^z, S^x -> S^x, S^y -> -S^y -> (S_i x S_j)^z flips sign!)
#   - S = 1 (vector operator!)
# So we can compute <J_S^z(t) J_S^z(0)> / L in exact (k=0, P=-1, Z_2=-1) sector up to L=16!!
# Actually <J_S^z | J_S^z> in the full S^z=0 sector gets weight from ALL S states via H|n> -> |n'>!
# Even simpler: work in FULL S^z=0, k=0 for L=12 (dim=80) and L=14 (dim=246) and L=16 (dim=810)!
# Check: J_S^z commutes with T, so J_S^z maps (S^z=0, k) -> (S^z=0, k)!
# And for exact full-Hilbert-space infinite-T average, we sum over ALL k=0..L-1 (or sample random states / exact k-blocks at L=12, 14)!
# At L=12, total S^z=0 dim = 924 -> sum over k=0..11, each block dim <= 80 -> takes 0.05s!
# At L=14, total S^z=0 dim = 3432 -> sum over k=0..13, each block dim <= 246 -> takes 0.5s!

def build_mom_basis_sz0(L, k_int):
    from itertools import combinations
    mask = (1 << L) - 1
    phase = np.exp(-2j * np.pi * k_int / L)
    seen = set()
    reps = []; norms = []; smap = {}
    for comb in combinations(range(L), L // 2):
        s = 0
        for b in comb: s |= (1 << b)
        if s in seen: continue
        orbit = {}
        cur = s; period = L
        for sh in range(L):
            if sh > 0:
                cur = ((cur << 1) | (cur >> (L - 1))) & mask
                if cur == s:
                    period = sh
                    break
            orbit[cur] = phase**sh
        for x in orbit: seen.add(x)
        if abs(phase**period - 1.0) > 1e-9: continue
        idx = len(reps)
        reps.append(s); norms.append(period)
        for x, c in orbit.items(): smap[x] = (idx, c)
    return reps, np.array(norms, dtype=float), smap

def build_H_and_J_k(L, f, reps, norms, smap):
    dim = len(reps)
    H = np.zeros((dim, dim), dtype=np.complex128)
    J = np.zeros((dim, dim), dtype=np.complex128)
    sqn = np.sqrt(norms)
    # Signed shortest distance on ring: for r = (j-i)%L, d_s = r if r < L/2 else (r - L if r > L/2 else 0)
    ds = np.array([r if r < L/2 else (r - L if r > L/2 else 0) for r in range(L)], dtype=float)
    for col, s in enumerate(reps):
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
                    s2 = s ^ (1 << i) ^ (1 << j)
                    info = smap.get(s2)
                    if info is not None:
                        row, c = info
                        fac = (sqn[col] / sqn[row]) * c
                        H[row, col] += 0.5 * w * fac
                        # J_S^z = sum_{i<j} d_s(j-i) f(j-i) (S_i x S_j)^z
                        # (S_i x S_j)^z = (i/2)(S_i^- S_j^+ - S_i^+ S_j^-)
                        # bit=1 is down; S^+ flips 1->0, S^- flips 0->1
                        sgn = 1.0 if (bi == 0 and bj == 1) else -1.0
                        J[row, col] += 0.5j * ds[j - i] * w * sgn * fac
        H[col, col] += diag
    return H, J

def spin_current_dynamics(L=12, kappa=1.0, eps_list=(0.0, 0.2, 0.5, 1.0)):
    print(f"\n=== 2. INFINITE-T SPIN CURRENT C_JJ(t) & D(t) AT L={L}, kappa={kappa} (all k-sectors in S^z=0!) ===")
    f0, vs = make_f_and_vs(L, kappa)
    ts = np.array([0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0])
    # Precompute bases for all k (use k and L-k symmetry: C_JJ is identical for k and L-k!)
    blocks = []
    tot_dim = 0
    for k in range(L // 2 + 1):
        mult = 1 if (k == 0 or (L % 2 == 0 and k == L // 2)) else 2
        reps, norms, smap = build_mom_basis_sz0(L, k)
        tot_dim += mult * len(reps)
        blocks.append((k, mult, reps, norms, smap))
    print(f"Total S^z=0 states checked: {tot_dim}")
    for name in ['cos1', 'cos2', 'j2', 'tan_n']:
        print(f"\n  Perturbation: {name}")
        print(f"  {'eps':>5} {'C(0)':>7} {'D(2)':>7} {'D(4)':>7} {'D(8)':>7} {'D(16)':>7} {'D(32)':>7} {'Drude':>8}")
        for eps in eps_list:
            f_tot = f0 + eps * vs[name]
            C_t = np.zeros(len(ts))
            drude = 0.0
            for k, mult, reps, norms, smap in blocks:
                H, J = build_H_and_J_k(L, f_tot, reps, norms, smap)
                E, U = eigh(H)
                Je = U.conj().T @ J @ U
                w2 = np.abs(Je)**2
                dE = E[:, None] - E[None, :]
                # C(t) = (1/(L*tot_dim)) sum w2 * cos(dE * t)
                for it, t in enumerate(ts):
                    C_t[it] += mult * np.sum(w2 * np.cos(dE * t))
                drude += mult * np.sum(w2[np.abs(dE) < 1e-8])
            C_t /= (L * tot_dim)
            drude /= (L * tot_dim)
            # Integrate D(t) using fine time grid via exact eigenvalues!
            # Actually D(t) = int_0^t C(t') dt' = sum w2 * sin(dE * t) / dE!
            # Recompute D(t) exactly at t = [2, 4, 8, 16, 32]
            t_d = [2.0, 4.0, 8.0, 16.0, 32.0]
            D_t = np.zeros(len(t_d))
            for k, mult, reps, norms, smap in blocks:
                H, J = build_H_and_J_k(L, f_tot, reps, norms, smap)
                E, U = eigh(H)
                Je = U.conj().T @ J @ U
                w2 = np.abs(Je)**2
                dE = E[:, None] - E[None, :]
                for it, t in enumerate(t_d):
                    # sin(dE*t)/dE = t * sinc(dE*t/pi)
                    D_t[it] += mult * np.sum(w2 * t * np.sinc(dE * t / np.pi))
            D_t /= (L * tot_dim)
            print(f"  {eps:5.2f} {C_t[0]:7.4f} {D_t[0]:7.4f} {D_t[1]:7.4f} {D_t[2]:7.4f} {D_t[3]:7.4f} {D_t[4]:7.4f} {drude:8.5f}")

spin_current_dynamics(L=12, kappa=1.0, eps_list=(0.0, 0.2, 0.5, 1.0))
spin_current_dynamics(L=12, kappa=0.4, eps_list=(0.0, 0.2, 0.5, 1.0))
