"""Exact diagonalization in fixed-M, fixed-momentum sectors (M=2,3,4,5) to compute:
1. Exact matrix elements |<f| V |i>| for single s-string (off-shell) and two-string collisions (s1+s2 -> s1'+s2', on-shell!)
2. Exact vanishing of on-shell matrix elements for the integrable tangent direction v(r) = d_kappa f_kappa(r)!
3. Exact scaling comparison: v(r)=cos(eta*r)*f_kappa(r), v(r)=delta_{r,2}, v(r)=d_kappa f_kappa(r), and anisotropic S^z S^z!
4. Exact s-string + 1-magnon scattering matrix elements as a function of L and s!"""
import numpy as np
from itertools import combinations

def wp_comb(r, L, kappa, mmax=20):
    if r % L == 0: return 0.0
    return sum(kappa**2 / np.sinh(kappa * (r - m*L))**2 for m in range(-mmax, mmax+1))

def dwp_comb_dkappa(r, L, kappa, mmax=20, dk=1e-6):
    # Derivative of normalized f_ell(r) = wp_comb(r)/wp_comb(1) wrt kappa
    f_p = wp_comb(r, L, kappa+dk, mmax) / wp_comb(1, L, kappa+dk, mmax)
    f_m = wp_comb(r, L, kappa-dk, mmax) / wp_comb(1, L, kappa-dk, mmax)
    return (f_p - f_m) / (2*dk)

def build_momentum_basis(L, M, k_int):
    """Translation-invariant basis of M flipped spins with total momentum 2*pi*k_int/L."""
    phase = np.exp(-2j * np.pi * k_int / L)
    # Generate canonical representatives
    reps = {}
    basis = []
    periods = []
    for comb in combinations(range(L), M):
        s = 0
        for p in comb: s |= (1 << p)
        if s in reps:
            continue
        # find orbit
        cur = s
        min_s = s
        period = None
        for shift in range(1, L+1):
            cur = ((cur << 1) | (cur >> (L-1))) & ((1 << L) - 1)
            if cur == s:
                period = shift
                break
            if cur < min_s:
                min_s = cur
        # check momentum compatibility: phase^period == 1
        for shift in range(period):
            cur2 = ((s << shift) | (s >> (L - shift))) & ((1 << L) - 1) if shift > 0 else s
            reps[cur2] = (len(basis), shift)
        if abs(phase**period - 1.0) < 1e-10:
            # update canonical rep mapping
            idx = len(basis)
            basis.append(s)
            periods.append(period)
        else:
            # remove from active index
            for shift in range(period):
                cur2 = ((s << shift) | (s >> (L - shift))) & ((1 << L) - 1) if shift > 0 else s
                reps[cur2] = (-1, 0)
    # Remap cleanly
    final_map = {}
    for idx, s in enumerate(basis):
        p = periods[idx]
        for sh in range(p):
            cur = ((s << sh) | (s >> (L - sh))) & ((1 << L) - 1) if sh > 0 else s
            final_map[cur] = (idx, sh)
    return basis, np.array(periods), final_map

def build_op_mom(L, M, k_int, f, basis, periods, final_map, kind='iso'):
    """Build operator sum_{i<j} f(|i-j|) h_{ij} in fixed (M, k) sector.
    kind='iso': h_{ij} = (1 - P_{ij})/2 = 1/4 - S_i.S_j (SU(2)-invariant)
    kind='anis': h_{ij} = 1/4 - S_i^z S_j^z (SU(2)-breaking)"""
    dim = len(basis)
    phase = np.exp(-2j * np.pi * k_int / L)
    phases = np.array([phase**sh for sh in range(L)])
    mat = np.zeros((dim, dim), dtype=np.complex128)
    inv_sqrt_p = 1.0 / np.sqrt(periods)
    for col, s in enumerate(basis):
        # act on representative |s>
        diag = 0.0
        for i in range(L):
            bi = (s >> i) & 1
            for j in range(i+1, L):
                bj = (s >> j) & 1
                w = f[j - i]
                if w == 0.0: continue
                if bi != bj:
                    diag += 0.5 * w
                    if kind == 'iso':
                        s2 = s ^ (1 << i) ^ (1 << j)
                        row, sh = final_map[s2]
                        if row >= 0:
                            # <r| T^sh |s2> = phase^(-sh) since T|k> = e^{ik}|k>, so |s2> -> e^{-ik sh}|r>
                            mat[row, col] += -0.5 * w * phases[sh] * (np.sqrt(periods[col]) / np.sqrt(periods[row]))
        mat[col, col] += diag
    return mat

def build_S2_mom(L, M, k_int, basis, periods, final_map):
    # S^2 = S^z(S^z-1) + S^+ S^- or using sum_{i<j} 2 S_i.S_j + 3L/4
    # In terms of h_ij = 1/4 - S_i.S_j: S^2 = L(L+2)/4 - 2 sum_{i<j} h_ij
    f_ones = np.ones(L); f_ones[0] = 0.0
    H_all = build_op_mom(L, M, k_int, f_ones, basis, periods, final_map, 'iso')
    return (L*(L+2)/4.0)*np.eye(len(basis)) - 2.0*H_all

# ============================================================
# TEST 1: Verify exact vanishing of on-shell matrix elements for tangent v = d_kappa f_kappa!
#         Compare with v_cos = cos(r)*f_kappa(r) and v_2 = delta_{r,2} and V_anis!
# ============================================================
print("=== TEST 1: On-shell / near-degenerate matrix elements in elliptic Inozemtsev (L=14, M=3, k=4) ===")
L, M, k_int = 14, 3, 4
kappa = 0.8
basis, periods, fmap = build_momentum_basis(L, M, k_int)
f0 = np.array([wp_comb(r, L, kappa) for r in range(L)])
f0 /= f0[1]
v_tan = np.array([dwp_comb_dkappa(r, L, kappa) for r in range(L)])
v_cos1 = np.array([np.cos(1*r)*f0[r] for r in range(L)])
v_cos2 = np.array([np.cos(2*r)*f0[r] for r in range(L)])
v_j2 = np.zeros(L); v_j2[2] = 1.0; v_j2[L-2] = 1.0
v_j1 = np.zeros(L); v_j1[1] = 1.0; v_j1[L-1] = 1.0

H0 = build_op_mom(L, M, k_int, f0, basis, periods, fmap, 'iso')
# Also build Q3_ell (or Q1_ell) to label integrable eigenstates and verify exact vanishing!
S2 = build_S2_mom(L, M, k_int, basis, periods, fmap)
# Restrict to highest-weight S = L/2 - M (eliminating trivial descendants!)
S_target = L/2 - M
evals_S2, evecs_S2 = np.linalg.eigh(S2)
hw_mask = np.abs(evals_S2 - S_target*(S_target+1)) < 1e-6
U_hw = evecs_S2[:, hw_mask]
print(f"L={L}, M={M}, k={k_int}: total dim={len(basis)}, highest-weight dim={U_hw.shape[1]}")

H0_hw = U_hw.conj().T @ H0 @ U_hw
E0, V0 = np.linalg.eigh(H0_hw)

# Build V operators in eigenbasis of H0_hw
V_ops = {
    'tan (d_k f)': build_op_mom(L, M, k_int, v_tan, basis, periods, fmap, 'iso'),
    'cos(r) f':    build_op_mom(L, M, k_int, v_cos1, basis, periods, fmap, 'iso'),
    'cos(2r) f':   build_op_mom(L, M, k_int, v_cos2, basis, periods, fmap, 'iso'),
    'delta_{r,2}': build_op_mom(L, M, k_int, v_j2, basis, periods, fmap, 'iso'),
    'anis_NN':     build_op_mom(L, M, k_int, v_j1, basis, periods, fmap, 'anis'),
}
# Remember anis_NN doesn't preserve S^2, so measure on full sector (projected onto HW initial/final!)
W = U_hw @ V0
print("Note: for an integrable tangent v_tan, off-diagonal matrix elements MUST vanish as dE -> 0")
print("      (Specifically, <f|dH0|i> = -dE * <f|dQ3|i> / dq3 -> 0 when E_f = E_i and q3_f != q3_i!)")
print("      Compute ratio |<f|V|i>| / |E_f - E_i| for closest non-degenerate pairs & RMS off-diag in energy shell |dE| < 0.05:")

# Also build Q1 (exact conserved charge from Chalykh!)
def zeta_tilde(r, L, kappa, mmax=30):
    if r % L == 0: return 0.0
    v = kappa / np.tanh(kappa * r)
    for m in range(1, mmax+1):
        v += kappa * (1.0/np.tanh(kappa*(r - m*L)) + 1.0/np.tanh(kappa*(r + m*L)))
    return v - (2.0*kappa/L)*r

def build_Q1_mom(L, M, k_int, kappa, basis, periods, fmap):
    dim = len(basis)
    phase = np.exp(-2j * np.pi * k_int / L)
    phases = np.array([phase**sh for sh in range(L)])
    Q = np.zeros((dim, dim), dtype=np.complex128)
    zt = [zeta_tilde(r, L, kappa) for r in range(L)]
    for col, s in enumerate(basis):
        for i in range(L):
            bi = (s >> i) & 1
            for j in range(i+1, L):
                bj = (s >> j) & 1
                for k in range(j+1, L):
                    bk = (s >> k) & 1
                    if bi == bj == bk: continue
                    w = zt[(i-j)%L] + zt[(j-k)%L] + zt[(k-i)%L]
                    base = s & ~((1<<i)|(1<<j)|(1<<k))
                    s1 = base | (bk<<i) | (bi<<j) | (bj<<k)
                    s2 = base | (bj<<i) | (bk<<j) | (bi<<k)
                    r1, sh1 = fmap[s1]
                    r2, sh2 = fmap[s2]
                    if r1 >= 0:
                        Q[r1, col] += 0.5j * w * phases[sh1] * np.sqrt(periods[col]/periods[r1])
                    if r2 >= 0:
                        Q[r2, col] -= 0.5j * w * phases[sh2] * np.sqrt(periods[col]/periods[r2])
    return Q

Q1 = build_Q1_mom(L, M, k_int, kappa, basis, periods, fmap)
Q1_eig = W.conj().T @ Q1 @ W
print(f"Check ||[H0, Q1]||_eig = {np.linalg.norm(np.diag(E0)@Q1_eig - Q1_eig@np.diag(E0)):.3e}")

for name, Vop in V_ops.items():
    # Normalize V_op by L1 norm of v for fair comparison (except anis)
    Vm = W.conj().T @ Vop @ W
    if name != 'anis_NN':
        dE = np.abs(E0[:, None] - E0[None, :])
        mask_shell = (dE > 1e-8) & (dE < 0.08)
        mask_all = dE > 1e-8
        rms_shell = np.sqrt(np.mean(np.abs(Vm[mask_shell])**2))
        rms_all = np.sqrt(np.mean(np.abs(Vm[mask_all])**2))
        # Also ratio |V_fi| / (|E_f - E_i| * |Q1_f - Q1_i|? actually test max(|V_fi|) on pairs with |dE|<0.01 and |dQ|>0.1!)
        # For tangent: dE*<f|dQ1|i> = (q_i - q_f)*<f|V|i> -> |<f|V|i>| <= C * |dE|!
        q1_diag = np.real(np.diag(Q1_eig))
        dQ1 = np.abs(q1_diag[:, None] - q1_diag[None, :])
        mask_diffq = (dE > 1e-8) & (dQ1 > 0.1)
        # Check slope of |V_fi| vs |dE| for small |dE|!
        ratios_small = np.abs(Vm[(dE > 1e-8) & (dE < 0.05) & (dQ1 > 0.1)]) / dE[(dE > 1e-8) & (dE < 0.05) & (dQ1 > 0.1)]
        max_small = np.max(np.abs(Vm[(dE > 1e-8) & (dE < 0.02) & (dQ1 > 0.1)])) if np.any((dE > 1e-8) & (dE < 0.02) & (dQ1 > 0.1)) else -1
        # Exact ratio: (q_f - q_i) <f|V|i> / (E_f - E_i)
        norm_v = np.sum(np.abs(v_tan)) if 'tan' in name else (np.sum(np.abs(v_cos1)) if name=='cos(r) f' else (np.sum(np.abs(v_cos2)) if name=='cos(2r) f' else np.sum(np.abs(v_j2))))
        print(f"  {name:12s} (||v||_1={norm_v:.3f}): rms_all={rms_all:.4e}, rms(|dE|<0.08)={rms_shell:.4e}, max(|dE|<0.02)={max_small:.4e}, max(|V|/dE)={np.max(ratios_small):.3f}")
        # Print the 3 closest energy pairs!
        pairs = []
        for i in range(len(E0)):
            for j in range(i+1, len(E0)):
                if dE[i,j] > 1e-8 and dQ1[i,j] > 0.1:
                    pairs.append((dE[i,j], abs(Vm[i,j]), dQ1[i,j], i, j))
        pairs.sort()
        if name in ('tan (d_k f)', 'cos(r) f', 'delta_{r,2}'):
            print(f"    closest pairs (dE, |V_fi|, |dQ1|): " + ", ".join(f"({p[0]:.4f}, {p[1]:.3e}, {p[2]:.2f})" for p in pairs[:4]))
    else:
        dE = np.abs(E0[:, None] - E0[None, :])
        mask_shell = (dE > 1e-8) & (dE < 0.08)
        rms_shell = np.sqrt(np.mean(np.abs(Vm[mask_shell])**2))
        rms_all = np.sqrt(np.mean(np.abs(Vm[dE > 1e-8])**2))
        print(f"  {name:12s} (||v||_1=2.000): rms_all={rms_all:.4e}, rms(|dE|<0.08)={rms_shell:.4e}")

# ============================================================
# TEST 2: Exact scaling of two-string / s-string+1-magnon matrix element |<f|V|i>| with L and s!
# ============================================================
print("\n=== TEST 2: Exact ground/bound-state + 1-magnon matrix elements vs system size L (scaling with 1/L check!) ===")
# Check on-shell transition (2-string + 1-magnon) <-> (3-magnon scattering) in M=3 at fixed P = pi/2!
# Wait: for M=3, a state |2-string(P1), 1-magnon(p2)> has E = E2(P1) + E1(p2).
# A state |1, p1; 1, p2; 1, p3> has E = E1(p1) + E1(p2) + E1(p3).
# In thermodynamic limit, normalized scattering states have <2+1 | V | 1+1+1> ~ L^(-3/2) * M,
# while <2+1 | V | 2+1'> ~ L^(-1) * M!
# Let's check exact scaling of max near-on-shell |<f|V|i>| between distinct (2+1) states in L = 12, 16, 20, 24!
for L in [12, 16, 20, 24]:
    k_int = L // 4 # P = pi/2
    basis, periods, fmap = build_momentum_basis(L, 3, k_int)
    # Build NN XXX Hamiltonian (faster, exact Bethe ansatz limit) and check k=1.0 Inozemtsev
    f_nn = np.zeros(L); f_nn[1] = 1.0; f_nn[L-1] = 1.0
    v_j2 = np.zeros(L); v_j2[2] = 1.0; v_j2[L-2] = 1.0
    H_nn = build_op_mom(L, 3, k_int, f_nn, basis, periods, fmap, 'iso')
    V_j2 = build_op_mom(L, 3, k_int, v_j2, basis, periods, fmap, 'iso')
    # Diagonalize in full M=3, k=L/4 sector (dim ~ C(L,3)/L ~ L^2/6: for L=24, dim=85!)
    E, U = np.linalg.eigh(H_nn)
    # Identify the 3-string (lowest energy state in M=3 at P=pi/2: E_3 = (2/3)*sin^2(pi/4) = 1/3 -> *2 = 2/3!)
    # Check our normalization: h_ij = (1-P_ij)/2 -> E_1(p) = 2*(1-cos p) = 4 sin^2(p/2), E_s(P) = (4/s) sin^2(P/2)!
    E3_exact = (4.0 / 3.0) * np.sin(np.pi / 4)**2
    i3 = np.argmin(np.abs(E - E3_exact))
    # Compute exact matrix element from 3-string to ALL states in M=3, P=pi/2!
    v_col = U.conj().T @ (V_j2 @ U[:, i3])
    # Measure ||V |3-string>||_perp^2 = sum_{f != i3} |v_col[f]|^2 (should be L-independent!)
    var_3 = np.sum(np.abs(v_col[np.arange(len(E)) != i3])**2)
    # Measure nearest energy gap to 3-string
    gaps = np.sort(np.abs(E[np.arange(len(E)) != i3] - E[i3]))
    # Measure 2+1 -> 2+1 matrix elements (states with E below 2-magnon? No, identify via E in [1.0, 3.0])
    # Better: find exact 3-string decay to closest 2+1 state (even though off-shell)
    # and sum of |<2+1'|V|2+1>|^2 * L (should approach finite const!)
    # Use the exact energy window where (2-string + 1-magnon) states live: E in [0.68, 2.5]
    # Actually at P=pi/2, E2(P1)+E1(p2) starts at 2*sin^2(pi/4)=1.0, 3-magnon starts at 3*(4 sin^2(pi/12)) = 0.804!
    print(f"L={L:2d} (dim={len(E):3d}): E3={E[i3]:.6f} (ex {E3_exact:.6f}), Var_perp(V2|3-str)={var_3:.6f}, min_gap={gaps[0]:.5f}, max|<f|V|3-str>|={np.max(np.abs(v_col[np.arange(len(E))!=i3])):.5f}")
    # Also print top 3 overlaps with 3-string scaled by sqrt(L)!
    order = np.argsort(-np.abs(v_col))
    top = [(E[j], abs(v_col[j])*np.sqrt(L)) for j in order if j != i3][:3]
    print("  top sqrt(L)*|<f|V2|3-str>| at E:", [(round(a,4), round(b,4)) for a,b in top])
    # Look at (2+1) -> (2+1') on-shell! Filter states with max(|<3-str|V2|f>|) > 1e-4? No, compute median |V_fi| * L for |dE| < 0.05!
    Vm = U.conj().T @ V_j2 @ U
    # Restrict to S = L/2 - 3! Build S2 quickly:
    S2 = build_S2_mom(L, 3, k_int, basis, periods, fmap)
    s2_diag = np.real(np.diag(U.conj().T @ S2 @ U))
    St = L/2 - 3
    hw = np.abs(s2_diag - St*(St+1)) < 1e-5
    hw_idx = np.where(hw)[0]
    # print pairs of distinct HW states with |dE| < 0.03 and both E in [0.8, 3.0]
    on_sh = []
    for a in range(len(hw_idx)):
        ia = hw_idx[a]
        for b in range(a+1, len(hw_idx)):
            ib = hw_idx[b]
            if abs(E[ia] - E[ib]) < 0.02 and 0.9 < E[ia] < 3.0:
                on_sh.append((abs(E[ia]-E[ib]), abs(Vm[ia,ib])*L, E[ia]))
    if on_sh:
        on_sh.sort()
        print(f"  on-shell HW pairs (dE<0.02): count={len(on_sh)}, median L*|V_fi|={np.median([x[1] for x in on_sh]):.4f}, max L*|V_fi|={max(x[1] for x in on_sh):.4f}")
