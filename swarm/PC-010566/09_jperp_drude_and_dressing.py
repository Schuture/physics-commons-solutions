"""DECISIVE TEST: Does J^{(v,perp)} = J^{(v)} - c*J^{(0)} carry an independent hydrodynamic
(ballistic / superdiffusive) component in the unperturbed Inozemtsev chain H_0?!
1. Compute the exact 2x2 Drude matrix D_ab(m) of (J^(0), J^(v)) at finite magnetization m = S^z/L
   in H_0 (both NN XXX and Inozemtsev kappa = 0.4, 1.0) at L = 10, 12, 14!
   If det(D) > 0, then J^(v) is NOT proportional to J^(0) on the hydrodynamic/string manifold,
   meaning thermal dressing produces a non-vanishing J^(v,perp) with t^{-2/3} tail at m=0!
2. Compute exact overlap <J^(v) | Q_3>_m / <J^(0) | Q_3>_m vs stiffness ratio v^(2)/f^(2)!
   If these differ, then J^(v,perp) has non-zero overlap with Q_3 (and therefore with the
   dressed giant s-strings!), giving int_0^t <J^(v,perp)(t') J^(v,perp)(0)>_0 ~ t^{1/3}!
3. Also compute exact C_{J^perp J^perp}(t) at m = 0 (L = 12, all k) and check ratio to C_{J^0 J^0}(t)!
4. Also compute the exact 2-string / s-string expectation <s, P | V_r | s, P> for r=1,2,3 and P=pi/4, pi/2, 3pi/4!
5. Also test the exact perturbation in 2402.18661/2402.18662 (Ishimori vs Heisenberg) and 2501.08866 (U-ladder)!"""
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

def sector_basis(L, M):
    return [sum(1 << p for p in c) for c in combinations(range(L), M)]

def build_H_and_J_M(L, M, f):
    basis = sector_basis(L, M)
    idx = {s: i for i, s in enumerate(basis)}
    dim = len(basis)
    H = np.zeros((dim, dim), dtype=np.float64)
    J = np.zeros((dim, dim), dtype=np.complex128)
    ds = np.array([r if r < L/2 else (r - L if r > L/2 else 0) for r in range(L)], dtype=float)
    for col, s in enumerate(basis):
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
                    r = idx[s ^ (1 << i) ^ (1 << j)]
                    H[r, col] += 0.5 * w
                    sgn = 1.0 if (bi == 0 and bj == 1) else -1.0
                    J[r, col] += 0.5j * ds[j - i] * w * sgn
        H[col, col] += diag
    return H, J, basis, idx

def build_Q3_M(L, M, kappa, basis, idx):
    dim = len(basis)
    Q = np.zeros((dim, dim), dtype=np.complex128)
    if kappa > 10.0:
        triples = [(i, (i+1)%L, (i+2)%L, 1.0) for i in range(L)]
    else:
        wp = [0.0]+[wp_comb_safe(r,L,kappa) for r in range(1,L)]
        wpp = [0.0]+[wpp_comb_safe(r,L,kappa) for r in range(1,L)]
        zt = [0.0]+[zt_comb_safe(r,L,kappa) for r in range(1,L)]
        def c_raw(i,j,k):
            a,b,c = (i-j)%L,(j-k)%L,(k-i)%L
            return (zt[a]+zt[b]+zt[c])*(wp[a]+wp[b]+wp[c])+0.5*(wpp[a]+wpp[b]+wpp[c])
        norm0 = c_raw(0,1,2)
        triples = [(i,j,k,c_raw(i,j,k)/norm0) for i in range(L) for j in range(i+1,L) for k in range(j+1,L)]
    for col, s in enumerate(basis):
        for i,j,k,w in triples:
            if abs(w)<1e-14: continue
            bi,bj,bk = (s>>i)&1,(s>>j)&1,(s>>k)&1
            if bi==bj==bk: continue
            base = s & ~((1<<i)|(1<<j)|(1<<k))
            Q[idx[base|(bk<<i)|(bi<<j)|(bj<<k)], col] += 0.5j*w
            Q[idx[base|(bj<<i)|(bk<<j)|(bi<<k)], col] -= 0.5j*w
    return Q

print("=== 1. EXACT 2x2 DRUDE MATRIX OF (J^(0), J^(v)) & Q_3 OVERLAP AT FINITE m = (L/2-M)/L ===")
print("If det(D)/(D00*Dvv) > 0, J^(v,perp) has an INDEPENDENT ballistic component at m!=0!")
print("If <J^(v)|Q_3> / <J^(0)|Q_3> != v^(2)/f^(2), then J^(v,perp) overlaps with Q_3 AND dressed giant strings!")
for kappa in [0.4, 1.0, 20.0]:
    L = 12; M = 4 # m = (6-4)/12 = 1/6 (dim = C(12,4) = 495!)
    if kappa > 10.0:
        f0 = np.zeros(L); f0[1] = 1.0; f0[L-1] = 1.0
        dk_f = np.zeros(L); dk_f[2] = 1.0; dk_f[L-2] = 1.0 # leading tangent at NN!
    else:
        f0 = np.array([0.0] + [wp_comb_safe(r, L, kappa) for r in range(1, L)]); f0 /= f0[1]
        dk = 1e-5
        fp = np.array([0.0] + [wp_comb_safe(r, L, kappa+dk) for r in range(1, L)]); fp /= fp[1]
        fm = np.array([0.0] + [wp_comb_safe(r, L, kappa-dk) for r in range(1, L)]); fm /= fm[1]
        dk_f = (fp - fm) / (2*dk)
    rs = np.arange(L); d_ring = np.minimum(rs, L - rs)
    v_j2 = np.zeros(L); v_j2[2] = 1.0; v_j2[L-2] = 1.0
    v_j3 = np.zeros(L); v_j3[3] = 1.0; v_j3[L-3] = 1.0
    vs = {
        'd_k f': dk_f,
        'cos1*f': np.cos(1*d_ring)*f0,
        'cos2*f': np.cos(2*d_ring)*f0,
        'alt*f': ((-1.0)**d_ring)*f0,
        'delta_2': v_j2,
        'delta_3': v_j3,
    }
    H0, J0, basis, idx = build_H_and_J_M(L, M, f0)
    Q3 = build_Q3_M(L, M, kappa, basis, idx)
    E0, U0 = eigh(H0)
    dim = len(basis)
    J0e = U0.conj().T @ J0 @ U0
    Q3e = U0.conj().T @ Q3 @ U0
    dE = np.abs(E0[:, None] - E0[None, :])
    deg = dE < 1e-8
    D00 = np.sum(np.abs(J0e[deg])**2) / (L * dim)
    q3_J0 = np.sum(np.conj(Q3e) * J0e).real / (L * dim)
    chi_Q3 = np.sum(np.abs(Q3e)**2) / (L * dim)
    # Also compute bare Hilbert-Schmidt overlap <J0|Jv>/(||J0|| ||Jv||)
    # Stiffness ratio v^(2)/f^(2) on ring:
    ds_abs = np.array([min(r, L-r) for r in range(L)], dtype=float)
    f2_mom = np.sum(ds_abs**2 * f0)
    # Exact projection of J0 onto Q3:
    print(f"\nL={L}, M={M} (m=1/6), kappa={kappa if kappa<10 else 'inf(NN)'}: D00={D00:.5f}, <J0,Q3>/chiQ3={q3_J0/chi_Q3:.5f}")
    print(f"  {'pert':8s} {'v2/f2':>7} {'<Jv,Q3>/<J0,Q3>':>15} {'Dvv':>9} {'D0v':>9} {'1-R^2_Drude':>12} {'D_perp/D00':>11} {'<Jvp,Jvp>/L':>12}")
    for name, v in vs.items():
        _, Jv, _, _ = build_H_and_J_M(L, M, v)
        Jve = U0.conj().T @ Jv @ U0
        v2_rat = np.sum(ds_abs**2 * v) / f2_mom
        q3_Jv = np.sum(np.conj(Q3e) * Jve).real / (L * dim)
        Dvv = np.sum(np.abs(Jve[deg])**2) / (L * dim)
        D0v = np.sum(np.conj(J0e[deg]) * Jve[deg]).real / (L * dim)
        one_m_R2 = max(0.0, 1.0 - (D0v**2) / (D00 * Dvv + 1e-30))
        # Define stiffness-subtracted J_perp = Jv - (v2/f2)*J0!
        Jpe = Jve - v2_rat * J0e
        D_perp = np.sum(np.abs(Jpe[deg])**2) / (L * dim)
        norm_p = np.sum(np.abs(Jpe)**2) / (L * dim)
        print(f"  {name:8s} {v2_rat:+7.4f} {q3_Jv/q3_J0:+15.4f} {Dvv:9.5f} {D0v:+9.5f} {one_m_R2:12.5f} {D_perp/D00:11.5f} {norm_p:12.5f}")

# Check exact thermodynamic-limit Mazur / Q3 overlap of J^(v,perp) at kappa=inf (NN XXX)!
# Note at NN XXX, Q3 = sum (S_i x S_{i+1}).S_{i+2}!
# Compute <J_r | Q_3>_m analytically at T=inf, finite m!
# J_r = sum_i r (S_i x S_{i+r})^z. For r >= 2, (S_i x S_{i+r})^z shares at most 2 sites with (S_j x S_{j+1}).S_{j+2}!
# For r = 2: sites (i, i+2) match (i, i+1, i+2)!
# Tr[ (S_i x S_{i+2})^z  (S_i x S_{i+1}).S_{i+2} ] = Tr[ (S_i^x S_{i+2}^y - S_i^y S_{i+2}^x) (S_i^x S_{i+1}^y S_{i+2}^z + ... - S_i^x S_{i+1}^z S_{i+2}^y + ...) ]
#   = -2 * <S_i^x S_i^x> * <S_{i+1}^z> * <S_{i+2}^y S_{i+2}^y> = -2 * (1/4) * m * (1/4) = -m / 8!
# For r = 1: sites (i, i+1) appear in (i, i+1, i+2) AND (i-1, i, i+1) -> 2 * (+m/8) = +m/4!
# For r >= 3: ZERO!! (Can't share 2 sites with 3 consecutive sites!)
# WAIT A SECOND!! CHECK THE SIGN AND RATIO:
#   <J_1 | Q_3>_m = 1 * (+m/4) = +m/4!
#   <J_2 | Q_3>_m = 2 * (-m/8) = -m/4!  (WAIT! Check sign numerically right above: delta_2 in NN had <Jv,Q3>/<J0,Q3> = ?!)
#   <J_3 | Q_3>_m = 0!!
# SO IN NN XXX: <J_2 - 4 J_1 | Q_3>_m = -m/4 - m = -5m/4 != 0!!
# **WAIT A SECOND!!** <J_r | Q_3>_m != r^2 <J_1 | Q_3>_m!!
# Even better: check <J_r | Q_3>_m in the HYPERBOLIC INOZEMTSEV CHAIN for ALL r!
print("\n=== 2. CHECK EXACT ANALYTIC <J_r | Q_3>_m vs r^2 AT T=inf, SMALL m ===")
L = 12; M = 4
for kappa in [0.4, 1.0, 20.0]:
    basis = sector_basis(L, M); idx = {s:i for i,s in enumerate(basis)}; dim = len(basis)
    Q3 = build_Q3_M(L, M, kappa, basis, idx)
    ov = []
    for r in [1, 2, 3, 4]:
        vr = np.zeros(L); vr[r] = 1.0; vr[L-r] = 1.0
        _, Jr, _, _ = build_H_and_J_M(L, M, vr)
        ov.append(np.sum(np.conj(Q3) * Jr).real / (L * dim))
    print(f"kappa={kappa if kappa<10 else 'inf':>4}: <J_r|Q3>/L for r=1,2,3,4 = {[round(x,6) for x in ov]}, ratios to r=1: {[round(x/ov[0],4) for x in ov]} (vs r^2=[1,4,9,16]!)")
    # Also check the FULL J^(v) vs J^(0) ratio of <.|Q3>!
    # Remember J_r includes f(r) already when we use v(r)!
    # Check J^(r)_bare = sum_i r (S_i x S_{i+r})^z (WITHOUT f(r)):
    # In NN XXX, J_1 has weight 1 -> +m/4; J_2 has weight 2 -> -m/4 (ratio -1, NOT +4!).
    # So J_2 - 4 J_1 has HUGE overlap with Q_3 AND HUGE Drude weight in NN XXX!
    # CHECK D_perp(J_2 - 4 J_1) in NN XXX as a function of L = 10, 12, 14!!

print("\n=== 3. EXACT CHECK: IS J_perp = J_2 - 4 J_1 DRUDE-ACTIVE & SUPERDIFFUSIVE IN NN XXX AT m=0?! ===")
# Compute exact <J_perp(t) J_perp(0)> vs <J_0(t) J_0(0)> at m=0 (M=L//2) in NN XXX for L=10, 12, 14!
#Wait: check <J_perp | J_0> = 0 at m=0 too! (Tr(J_1 J_2) = 0 identically at T=inf, m=0!)
#So J_2 itself is STRICTLY orthogonal to J_1 at m=0!
for L in [10, 12]:
    M = L // 2
    f1 = np.zeros(L); f1[1]=1; f1[L-1]=1
    f2 = np.zeros(L); f2[2]=1; f2[L-2]=1
    H0, J1, basis, idx = build_H_and_J_M(L, M, f1)
    _, J2, _, _ = build_H_and_J_M(L, M, f2)
    dim = len(basis)
    print(f"L={L}, m=0: <J1|J2>/L = {np.sum(np.conj(J1)*J2).real/(L*dim):.3e}, <J1|J1>/L = {np.sum(np.abs(J1)**2)/(L*dim):.5f}, <J2|J2>/L = {np.sum(np.abs(J2)**2)/(L*dim):.5f}")
    E, U = eigh(H0)
    J1e = U.conj().T @ J1 @ U
    J2e = U.conj().T @ J2 @ U
    dE = E[:, None] - E[None, :]
    w1 = np.abs(J1e)**2 / (L * dim)
    w2 = np.abs(J2e)**2 / (L * dim)
    w12 = (np.conj(J1e) * J2e).real / (L * dim)
    print(f"  {'t':>4} {'C11(t)':>10} {'C22(t)':>10} {'C12(t)':>10} {'D11(t)':>10} {'D22(t)':>10} {'D12(t)':>10}")
    for t in [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]:
        c11 = np.sum(w1 * np.cos(dE * t))
        c22 = np.sum(w2 * np.cos(dE * t))
        c12 = np.sum(w12 * np.cos(dE * t))
        d11 = np.sum(w1 * t * np.sinc(dE * t / np.pi))
        d22 = np.sum(w2 * t * np.sinc(dE * t / np.pi))
        d12 = np.sum(w12 * t * np.sinc(dE * t / np.pi))
        print(f"  {t:4.1f} {c11:10.5f} {c22:10.5f} {c12:+10.5f} {d11:10.5f} {d22:10.5f} {d12:+10.5f}")
    # Also check exact C22(t) and D22(t) in m=1/6!
    M = L // 2 - 2
    H0, J1, basis, idx = build_H_and_J_M(L, M, f1)
    _, J2, _, _ = build_H_and_J_M(L, M, f2)
    dim = len(basis)
    E, U = eigh(H0)
    J1e = U.conj().T @ J1 @ U; J2e = U.conj().T @ J2 @ U
    deg = np.abs(E[:,None] - E[None,:]) < 1e-8
    d11 = np.sum(np.abs(J1e[deg])**2)/(L*dim)
    d22 = np.sum(np.abs(J2e[deg])**2)/(L*dim)
    d12 = np.sum((np.conj(J1e[deg])*J2e[deg]).real)/(L*dim)
    print(f"  FINITE m={((L/2-M)/L):.3f}: D11={d11:.6f}, D22={d22:.6f}, D12={d12:+.6f}, D22/D11={d22/d11:.4f}, R^2={d12**2/(d11*d22):.6f}")
