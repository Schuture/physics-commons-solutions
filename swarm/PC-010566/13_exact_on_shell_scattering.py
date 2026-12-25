"""1. Exact on-shell 2-string scattering matrix elements |<f| V |i>| in M=3 (s=2+1, L=20,28,36),
   M=4 (s=3+1, L=16,20) for:
   - NN XXX perturbed by V_3 = delta_{r,3} (TRUE O(eps) integrability breaker!) vs V_2 = delta_{r,2} (O(eps) tangent!)
   - Elliptic Inozemtsev (kappa=0.7) perturbed by d_k f (tangent), cos(2r)*f, delta_{r,2}, delta_{r,3}, and V_anis!
2. Check exact kinematics of single s-string decay vs (s,1) -> (s-1,2) in hyperbolic Inozemtsev (k=0.4,0.7,1.0,1.5) & XXX!
3. Exact check of <s, lam | H_2 - 4 H_1 | s, lam> at s=3 (exact rational/small-error sum) and H_3 - 9 H_1 at s=1,2,3!
4. Check exact finite-size scaling of <s,1 | V_3 | s-1,2> for s=2 (M=3) vs s=3 (M=4) vs s=4 (M=5) at fixed L=16,18!"""
import numpy as np
from scipy.linalg import eigh
from itertools import combinations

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

def build_mom_basis_M(L, M, k_int):
    mask = (1 << L) - 1; phase = np.exp(-2j * np.pi * k_int / L)
    seen = set(); reps = []; norms = []; smap = {}
    for comb in combinations(range(L), M):
        s = sum(1 << b for b in comb)
        if s in seen: continue
        orbit = {}; cur = s; per = L
        for sh in range(L):
            if sh > 0:
                cur = ((cur << 1) | (cur >> (L - 1))) & mask
                if cur == s: per = sh; break
            orbit[cur] = phase**sh
        for x in orbit: seen.add(x)
        if abs(phase**per - 1.0) > 1e-9: continue
        idx = len(reps); reps.append(s); norms.append(per)
        for x, c in orbit.items(): smap[x] = (idx, c)
    return reps, np.array(norms, dtype=float), smap

def build_op_M(L, f, reps, norms, smap, kind='iso'):
    """h_{ij} = (1 - P_{ij})/2 = 1/4 - S_i.S_j (iso) or 1/4 - S_i^z S_j^z (anis)."""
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
                if bi != ((s >> j) & 1):
                    diag += 0.5 * w
                    if kind == 'iso':
                        info = smap.get(s ^ (1 << i) ^ (1 << j))
                        if info is not None:
                            row, c = info
                            H[row, col] += -0.5 * w * c * (sqn[col] / sqn[row])
        H[col, col] += diag
    return H

# ---- 1. Test on-shell HW matrix elements in M=3 for NN XXX (V_2 vs V_3 vs V_anis!) ----
print("=== 1A. NN XXX M=3, P=pi/2: ON-SHELL HW MATRIX ELEMENTS — V_2 (O(eps) tangent!) vs V_3 (non-integrable!) ===")
for L in [16, 20, 24, 32]:
    k_int = L // 4 # P = pi/2
    reps, norms, smap = build_mom_basis_M(L, 3, k_int)
    f1 = np.zeros(L); f1[1]=1; f1[L-1]=1
    f2 = np.zeros(L); f2[2]=1; f2[L-2]=1
    f3 = np.zeros(L); f3[3]=1; f3[L-3]=1
    fo = np.ones(L); fo[0] = 0.0
    H0 = build_op_M(L, f1, reps, norms, smap)
    S2 = (L*(L+2)/4.0)*np.eye(len(reps)) - 2.0*build_op_M(L, fo, reps, norms, smap)
    evS, US = eigh(S2)
    St = L/2 - 3
    Uhw = US[:, np.abs(evS - St*(St+1)) < 1e-5]
    H0_hw = Uhw.conj().T @ H0 @ Uhw
    E, U = eigh(H0_hw)
    W = Uhw @ U
    # Exact 3-string energy for h_ij = (1-P_ij)/2: E_3(P) = (2/3) sin^2(P/2) = 1/3!
    i3 = np.argmin(np.abs(E - 1.0/3.0))
    dE = np.abs(E[:, None] - E[None, :])
    # On-shell distinct pairs (excluding exact symmetry degeneracies at E_i == E_j, check 1e-6 < dE < 0.03)
    # Also remember V_2 vs V_3 on (1+1+1) and (2+1)!
    # Note: for (2+1), E_2(P1) + E_1(P-P1) lies in [1.0, 2.5]; 3-magnon starts at 0.402!
    mask_os = (dE > 1e-7) & (dE < 0.025)
    print(f"L={L:2d} (HW dim={len(E):3d}): E3={E[i3]:.6f} (ex 0.333333), on-shell pairs={np.sum(mask_os)//2}")
    for name, fv, kd in [('V_2 (d_2)', f2, 'iso'), ('V_3 (d_3)', f3, 'iso'), ('V_anis', f1, 'anis')]:
        Vm = W.conj().T @ build_op_M(L, fv, reps, norms, smap, kd) @ W
        v_os = np.abs(Vm[mask_os]) * L
        # Also variance of V on exact 3-string!
        var3 = np.sum(np.abs(Vm[np.arange(len(E)) != i3, i3])**2)
        rms_os = np.sqrt(np.mean(v_os**2)) if len(v_os) > 0 else np.nan
        med_os = np.median(v_os) if len(v_os) > 0 else np.nan
        max_os = np.max(v_os) if len(v_os) > 0 else np.nan
        print(f"  {name:10s}: Var(3-str)={var3:.5f}, on-shell L*|V_fi|: med={med_os:.4e}, rms={rms_os:.4e}, max={max_os:.4e}")

# ---- 1B. Check Elliptic Inozemtsev kappa=0.7, M=3, P=pi/2 ----
print("\n=== 1B. ELLIPTIC INOZEMTSEV (kappa=0.7) M=3, P=pi/2: ON-SHELL HW MATRIX ELEMENTS ===")
for L in [16, 20, 24]:
    k_int = L // 4; kappa = 0.7
    reps, norms, smap = build_mom_basis_M(L, 3, k_int)
    f0 = np.array([0.0] + [wp_comb_safe(r, L, kappa) for r in range(1, L)]); f0 /= f0[1]
    dk = 1e-5
    fp = np.array([0.0] + [wp_comb_safe(r, L, kappa+dk) for r in range(1, L)]); fp /= fp[1]
    fm = np.array([0.0] + [wp_comb_safe(r, L, kappa-dk) for r in range(1, L)]); fm /= fm[1]
    v_tan = (fp - fm) / (2*dk)
    rs = np.arange(L); d_ring = np.minimum(rs, L - rs)
    v_cos1 = np.cos(1*d_ring)*f0
    v_cos2 = np.cos(2*d_ring)*f0
    v_j2 = np.zeros(L); v_j2[2]=1; v_j2[L-2]=1
    v_j3 = np.zeros(L); v_j3[3]=1; v_j3[L-3]=1
    fo = np.ones(L); fo[0] = 0.0
    H0 = build_op_M(L, f0, reps, norms, smap)
    S2 = (L*(L+2)/4.0)*np.eye(len(reps)) - 2.0*build_op_M(L, fo, reps, norms, smap)
    evS, US = eigh(S2); St = L/2 - 3
    Uhw = US[:, np.abs(evS - St*(St+1)) < 1e-5]
    E, U = eigh(Uhw.conj().T @ H0 @ Uhw)
    W = Uhw @ U
    dE = np.abs(E[:, None] - E[None, :])
    mask_os = (dE > 1e-7) & (dE < 0.025)
    print(f"L={L:2d} (HW dim={len(E):3d}): E3_min={E[0]:.5f}, on-shell pairs={np.sum(mask_os)//2}")
    for name, fv, kd in [('tan d_k f', v_tan, 'iso'), ('cos(1r)f', v_cos1, 'iso'), ('cos(2r)f', v_cos2, 'iso'),
                         ('delta_2', v_j2, 'iso'), ('delta_3', v_j3, 'iso'), ('anis_NN', np.array([1.0 if (r==1 or r==L-1) else 0.0 for r in range(L)]), 'anis')]:
        Vm = W.conj().T @ build_op_M(L, fv, reps, norms, smap, kd) @ W
        v_os = np.abs(Vm[mask_os]) * L
        # Also project out exact tangent norm ||v_perp||_1? Just print raw and RMS
        rms_os = np.sqrt(np.mean(v_os**2)) if len(v_os) > 0 else np.nan
        max_os = np.max(v_os) if len(v_os) > 0 else np.nan
        var3 = np.sum(np.abs(Vm[1:, 0])**2)
        print(f"  {name:10s}: Var(3-str)={var3:.5f}, on-shell L*|V_fi|: rms={rms_os:.4e}, max={max_os:.4e}")

# ---- 2. Verify NN XXX on-shell matrix elements scale as s^{-?} comparing M=3 (2+1), M=4 (3+1), M=5 (4+1)! ----
print("\n=== 2. ON-SHELL MATRIX ELEMENTS L*|V_fi| OF V_3 (d_3) AND V_anis IN NN XXX FOR M=3, 4, 5 AT L=16 ===")
L = 16; k_int = 4 # P = pi/2
f1 = np.zeros(L); f1[1]=1; f1[L-1]=1
f2 = np.zeros(L); f2[2]=1; f2[L-2]=1
f3 = np.zeros(L); f3[3]=1; f3[L-3]=1
fo = np.ones(L); fo[0] = 0.0
for M in [3, 4, 5]:
    reps, norms, smap = build_mom_basis_M(L, M, k_int)
    H0 = build_op_M(L, f1, reps, norms, smap)
    S2 = (L*(L+2)/4.0)*np.eye(len(reps)) - 2.0*build_op_M(L, fo, reps, norms, smap)
    evS, US = eigh(S2); St = L/2 - M
    Uhw = US[:, np.abs(evS - St*(St+1)) < 1e-5]
    E, U = eigh(Uhw.conj().T @ H0 @ Uhw)
    W = Uhw @ U
    # Exact M-string energy E_M = (2/M)*sin^2(pi/4) = 1/M
    iM = np.argmin(np.abs(E - 1.0/M))
    # Look at low-energy shell (dominated by (M-1)-string + 1-magnon and (M-2)-string + 2-string!):
    # Energy of (s + 1) at P=pi/2 spans [1/s, 2 + 1/s]. Take shell E in [0.5, 2.5]!
    dE = np.abs(E[:, None] - E[None, :])
    shell_E = (E[:, None] > 0.5) & (E[:, None] < 2.5) & (E[None, :] > 0.5) & (E[None, :] < 2.5)
    mask_os = (dE > 1e-7) & (dE < 0.02) & shell_E
    print(f"M={M} (HW dim={len(E):3d}), E_M={E[iM]:.5f} (ex {1/M:.5f}), low-E on-shell pairs={np.sum(mask_os)//2}:")
    for name, fv, kd in [('V_2 (tan)', f2, 'iso'), ('V_3', f3, 'iso'), ('V_anis', f1, 'anis')]:
        Vm = W.conj().T @ build_op_M(L, fv, reps, norms, smap, kd) @ W
        varM = np.sum(np.abs(Vm[np.arange(len(E)) != iM, iM])**2)
        v_os = np.abs(Vm[mask_os]) * L
        # Also compute integrated FGR rate proxy in energy window E in [0.5, 2.5]:
        # Gamma_proxy = (2*pi/N_init) sum_{i in win, f != i} |V_{fi}|^2 delta_sig(E_f - E_i)
        sig = 0.04
        in_win = (E > 0.5) & (E < 2.5)
        w2 = np.abs(Vm[np.ix_(np.arange(len(E)), np.where(in_win)[0])])**2
        dEw = E[:, None] - E[None, in_win]
        w2[dEw < 1e-7] = 0.0
        # Wait also zero diagonal and |dEw| < 1e-7
        dEw_abs = np.abs(dEw)
        w2[dEw_abs < 1e-7] = 0.0
        gamma_avg = (2*np.pi / np.sum(in_win)) * np.sum(w2 * np.exp(-0.5*(dEw_abs/sig)**2) / (np.sqrt(2*np.pi)*sig))
        print(f"  {name:10s}: Var(M-str)={varM:.5f}, os L*|V| rms={np.sqrt(np.mean(v_os**2)) if len(v_os) else np.nan:.4e}, FGR_avg={gamma_avg:.4e}")

# ---- 3. Verify exact H_2 - 4 H_1 and H_3 - 9 H_1 on XXX s-strings AND exact hyperbolic 2-string binding! ----
print("\n=== 3. HYPERBOLIC INOZEMTSEV SINGLE s-STRING BINDING (M=2, 3, 4 vs continuum!) ===")
for kappa in [0.4, 0.7, 1.0, 1.5, 20.0]:
    L = 16; k_int = 4 # P = pi/2
    if kappa > 10:
        f0 = np.zeros(L); f0[1]=1; f0[L-1]=1
    else:
        f0 = np.array([0.0] + [wp_comb_safe(r, L, kappa) for r in range(1, L)]); f0 /= f0[1]
    E_min_M = {}
    for M in [1, 2, 3, 4]:
        reps, norms, smap = build_mom_basis_M(L, M, k_int)
        H0 = build_op_M(L, f0, reps, norms, smap)
        E_min_M[M] = np.min(np.linalg.eigvalsh(H0))
    # Also compute E_1(p) minimum for p in (2*pi/L)*Z -> 2*E_1(pi/4) etc.
    rs = np.arange(1, L)
    # Factor 0.5 matches h_{ij} = (1 - P_{ij})/2 used in build_op_M!
    def eps1(p): return 0.5 * float(np.sum((1.0 - np.cos(p * rs)) * f0[1:]))
    # Check 2-magnon continuum min at P=pi/2:
    c2 = min(eps1(2*np.pi*j/L) + eps1(np.pi/2 - 2*np.pi*j/L) for j in range(L))
    print(f"kappa={kappa if kappa<10 else 'inf':>4}: E_1(pi/2)={eps1(np.pi/2):.5f}, E_2={E_min_M[2]:.5f} (cont={c2:.5f}, bind={c2-E_min_M[2]:+.5f}), E_3={E_min_M[3]:.5f}, E_4={E_min_M[4]:.5f}")
