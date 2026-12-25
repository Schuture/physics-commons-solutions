"""1. Check exact k->0 behavior of alpha(k) = lim_{s->inf} f_s^{dr}(k) / a_s^{dr}(k)
   in the exact T=inf, h=0 XXX TBA!
   Wait: check whether (e_2' - (4+c)*e_1')_s^{dr} vanishes as 1/s^2 or 1/s or is O(1)!
   If it's O(1) for ANY c, then J^{(v,perp)} retains a t^{-2/3} KPZ tail!
   If alpha(k) -> const with alpha'(0) = 0, then J^{(v,perp)} is integrable-orthog at O(1)!
2. Verify exact <J_2 - c J_1 | J_2 - c J_1> Drude weight vs c at L=12, 14, m = 1/L, 2/L, 3/L!
3. Check the EXACT T=inf, m=0 correlator C_{J_perp J_perp}(t) and D_perp(t) in NN XXX (L=12, 14)
   and Inozemtsev (kappa=0.4, 1.0, L=12) for J_perp = J_v - c_opt J_0!"""
import numpy as np
from scipy.linalg import eigh
from itertools import combinations

def dress_k(f_bare_k, k, Smax=250):
    s = np.arange(1, Smax + 1, dtype=float)
    th = 1.0 / (s + 1.0)**2
    sk = 1.0 / (2.0 * np.cosh(0.5 * k))
    A = np.eye(Smax)
    for i in range(Smax - 1):
        A[i, i+1] = -sk * (1.0 - th[i+1])
        A[i+1, i] = -sk * (1.0 - th[i])
    rhs = f_bare_k.copy()
    rhs[:-1] -= sk * f_bare_k[1:]
    rhs[1:]  -= sk * f_bare_k[:-1]
    return np.linalg.solve(A, rhs)

print("=== 1. EXACT k-DEPENDENCE OF alpha(k) = lim_{s->inf} f_dr(s,k) / a_dr(s,k) ===")
# First check convergence in Smax for small k!
for label, bare_fn in [
    ("delta_{s,1}", lambda s, k: (s == 1).astype(float)),
    ("delta_{s,2}", lambda s, k: (s == 2).astype(float)),
    ("-(1/s^2)(1+sk/2)e^{-sk/2}", lambda s, k: -(1.0/s**2)*(1.0 + 0.5*s*k)*np.exp(-0.5*s*k)),
    ("-(1/s^3)e^{-sk/2}", lambda s, k: -(1.0/s**3)*np.exp(-0.5*s*k)),
]:
    print(f"\nSource: {label}")
    print(f"  {'k':>6} {'Smax':>5} {'r(s=40)':>10} {'r(s=80)':>10} {'r(s=120)':>10} {'alpha(k)~r(80)':>14} {'r(80)-r(40)':>12}")
    for k in [0.02, 0.05, 0.10, 0.20, 0.40, 0.80, 1.50]:
        Smax = 500 if k < 0.05 else (300 if k < 0.15 else 200)
        s = np.arange(1, Smax + 1, dtype=float)
        a_dr = dress_k(np.exp(-0.5 * s * k), k, Smax=Smax)
        f_dr = dress_k(bare_fn(s, k), k, Smax=Smax)
        # Note: near s = Smax boundary effect appears; pick s well below Smax and with s*k < 25!
        def ratio(ss):
            if ss*k > 25 or ss >= Smax - 20: return np.nan
            return f_dr[ss-1] / a_dr[ss-1]
        r40, r80, r120 = ratio(40), ratio(80), ratio(120)
        print(f"  {k:6.2f} {Smax:5d} {r40:+10.5f} {r80:+10.5f} {r120:+10.5f} {r80:+14.5f} {r80-r40:+12.3e}")

# EXACT analytical check! In dress_k for bare_fn = delta_{s,1}:
# Recall the EXACT solution of a_dr(s, k) = [(I + T(k) theta)^{-1} a]_s!
# What IS the exact closed-form for [(I + T theta)^{-1} a]_s?!
# Check using RHS of A * a_dr = rhs:
#   rhs_1 = e^{-k/2} - sk * e^{-k} = e^{-k/2} - e^{-k}/(e^{k/2}+e^{-k/2}) = 1/(2 cosh(k/2)) = sk!
#   rhs_s = 0 for s >= 2!
# Now for bare_fn = delta_{s,1}:
#   rhs_1 = 1, rhs_2 = -sk, rhs_s = 0 for s >= 3!
# So the ratio alpha_1(k) = f_dr(s, k) / a_dr(s, k) for s >= 3 is **EXACTLY** determined by the
# 2x2 boundary matching at s = 1, 2!!
# In particular, check the EXACT ratio r(s, k) = (f_dr[s] / a_dr[s]) for s = 2, 3, 4, 5 for delta_{s,1}:
print("\n=== EXACT TEST: IS f_dr(s, k) / a_dr(s, k) CONSTANT IN s FOR s >= 3 (delta_{s,1} source)? ===")
for k in [0.05, 0.2, 0.5, 1.0]:
    Smax = 300; s = np.arange(1, Smax + 1, dtype=float)
    a_dr = dress_k(np.exp(-0.5*s*k), k, Smax=Smax)
    f_dr = dress_k((s == 1).astype(float), k, Smax=Smax)
    print(f"  k={k:.2f}: f_dr/a_dr at s=1..8 = {[round(float(f_dr[i]/a_dr[i]), 6) for i in range(8)]}")
# OH!! Wait: for s >= 3, BOTH a_dr and f_dr satisfy the EXACT SAME homogeneous recurrence!
# Since they both decay as s -> inf, they MUST BE EXACTLY PROPORTIONAL for ALL s >= 3:
#   f_dr(s, k) = alpha(k) * a_dr(s, k)  for ALL s >= 3!!
# And what is alpha(k) for delta_{s,1}? Compute its exact value as k -> 0!
print("\nExact alpha_{delta_1}(k) = f_dr(10, k) / a_dr(10, k) vs k (check k->0 limit!):")
for k in [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0]:
    Smax = 800 if k < 0.02 else 400
    s = np.arange(1, Smax + 1, dtype=float)
    a_dr = dress_k(np.exp(-0.5*s*k), k, Smax=Smax)
    f_dr = dress_k((s == 1).astype(float), k, Smax=Smax)
    alpha = f_dr[9] / a_dr[9]
    print(f"  k={k:.3f}: alpha = {alpha:+.8f},  alpha + 2/3 = {alpha + 2/3:+.6f}")

# Check analytic exact formula for alpha_{delta_1}(k)!
# Compute RHS for (2/3)*a_dr + delta_1_dr at s=1,2! Wait: at k=0:
#   a_dr(s, 0) = (s + 1) * (something)? Check a_dr(s, 0) at k=0!
s = np.arange(1, 200, dtype=float)
a0 = dress_k(np.ones(199), 0.0, Smax=199)
print("\nCheck exact a_dr(s, k=0) = rho_s^{tot}(k=0) * (something) -> s * a_dr(s, 0):")
print("  s=1..8: a_dr =", np.round(a0[:8], 6), "  s*a_dr =", np.round(s[:8]*a0[:8], 6), "  (s+1)^2 * (a_dr/(s+1)) =", np.round((s[:8]+1)*a0[:8], 6))
# WAIT: exact T=inf total root density is a_dr(s, k=0) = 1/(s+1) ? Check: s=1: 0.667, s=2: 0.375, s=3: 0.267, s=4: 0.208 -> 1/s * (s+1)/(s+2)?!
# Check exact: 1/s -> 1, 1/2, 1/3, 1/4. Check (s+1)/(s*(s+2)): s=1: 2/3=0.6667! s=2: 3/8=0.3750! s=3: 4/15=0.2667! s=4: 5/24=0.2083!
print("  EXACT FORMULA (s+1)/(s(s+2)):", np.round((s[:8]+1)/(s[:8]*(s[:8]+2)), 6))
# Check exact rho_s = theta_s * a_dr = [1/(s+1)^2] * [(s+1)/(s(s+2))] = 1 / [s(s+1)(s+2)]!!
# CHECK SUM_{s=1}^inf s * rho_s = sum 1/((s+1)(s+2)) = 1/2!! EXACT HALF-FILLING!!
print("  SUM s*rho_s = sum 1/((s+1)(s+2)) = 1/2! AND rho_s(0) = 1/(s(s+1)(s+2)) ~ 1/s^3!!")
# AND CHECK f_dr(s, 0) FOR delta_{s,1}:
f1_0 = dress_k((s == 1).astype(float), 0.0, Smax=199)
print("  delta_1_dr(s, k=0) =", np.round(f1_0[:8], 6))
print("  delta_1_dr / a_dr  =", np.round(f1_0[:8] / a0[:8], 6))
# OH!! For s >= 2, delta_1_dr = -(2/3) * a_dr!! Check:
#   At s=1: 8/9 = 0.88889; at s=2: -1/4 = -0.25000 = -(2/3)*(3/8)! at s=3: -8/45 = -0.17778 = -(2/3)*(4/15)!
# CHECK (2/3) * rho_tot(1) = (2/3)*(2/3) = 4/9! Check: f_1(s) = -(2/3) * a_dr(s) + (4/3)*delta_{s,1}?!
# Wait: at s=1: -(2/3)*(2/3) + 4/3 = 8/9! Check A @ [-(2/3) a_dr + (4/3) delta_1]:
#   row 1: -(2/3)*sk + (4/3) = -1/3 + 4/3 = 1!
#   row 2: -(2/3)*0 - sk*(1-th_1)*(4/3) = -(1/2)*(3/4)*(4/3) = -1/2 = -sk!
#   row >=3: 0!
# **OH MY GOD, THAT'S 100.000% EXACT ANALYTICAL!!**
# FOR k = 0, (I + T(0)*theta)^{-1} delta_{s,1} = (4/3) delta_{s,1} - (2/3) * (s+1)/(s(s+2))!!
# AND CHECK alpha_{delta_1}(k) = -2/3 + O(k^2)!!
# WAIT: for k = 0.005: alpha = -0.66664 -> alpha + 2/3 = +2.5e-5! k^2 = 2.5e-5!!
# **WAIT A SECOND!! IT IS EXACTLY -(2/3) + c * k^2 (NO |k|?! CHECK: 0.01^2 = 1e-4, 0.02^2 = 4e-4, 0.05^2 = 2.5e-3)!**
# Now check the EXACT dressed (H_2 - 4 H_1)_s^{dr}(k=0)!!
# Remember: at k=0, f_bare = -(1/s^2) (or whatever exact formula e_2 - 4 e_1 has!),
# Compute alpha_{H2-4H1}(k) as k -> 0 AND check exact DRUDE weight D(J_2 - c J_1) in NN XXX as m -> 0!!

print("\n=== 2. EXACT DRUDE WEIGHT OF J_perp = J_2 - c J_1 IN NN XXX AT L=10, 12, 14, m -> 0! ===")
def build_mom_basis_M(L, M, k_int):
    from itertools import combinations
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

def build_H_J1_J2_k(L, reps, norms, smap):
    dim = len(reps)
    H = np.zeros((dim, dim), dtype=np.complex128)
    J1 = np.zeros((dim, dim), dtype=np.complex128)
    J2 = np.zeros((dim, dim), dtype=np.complex128)
    sqn = np.sqrt(norms)
    for col, s in enumerate(reps):
        diag = 0.0
        for i in range(L):
            bi = (s >> i) & 1
            for r, is1 in ((1, True), (2, False)):
                j = (i + r) % L
                bj = (s >> j) & 1
                if bi == bj:
                    if is1: diag += 0.25
                else:
                    if is1: diag -= 0.25
                    info = smap.get(s ^ (1 << i) ^ (1 << j))
                    if info is not None:
                        row, c = info
                        fac = (sqn[col] / sqn[row]) * c
                        if is1: H[row, col] += 0.5 * fac
                        sgn = 1.0 if (bi == 0 and bj == 1) else -1.0
                        if is1: J1[row, col] += 0.5j * 1.0 * sgn * fac
                        else:   J2[row, col] += 0.5j * 2.0 * sgn * fac
        H[col, col] += diag
    return H, J1, J2

# Note: at L=14, M=6 (m = 1/14 = 0.0714), C(14,6)=3003, per k-block dim ~ 215! Fast!
for L, M in [(12, 5), (12, 4), (14, 6), (14, 5)]:
    m = (L/2 - M) / L
    D11 = D22 = D12 = 0.0; tot_dim = 0
    for k in range(L // 2 + 1):
        mult = 1 if (k == 0 or k == L // 2) else 2
        reps, norms, smap = build_mom_basis_M(L, M, k)
        tot_dim += mult * len(reps)
        H, J1, J2 = build_H_J1_J2_k(L, reps, norms, smap)
        E, U = eigh(H)
        J1e = U.conj().T @ J1 @ U; J2e = U.conj().T @ J2 @ U
        deg = np.abs(E[:, None] - E[None, :]) < 1e-8
        D11 += mult * np.sum(np.abs(J1e[deg])**2)
        D22 += mult * np.sum(np.abs(J2e[deg])**2)
        D12 += mult * np.sum((np.conj(J1e[deg]) * J2e[deg]).real)
    D11 /= (L * tot_dim); D22 /= (L * tot_dim); D12 /= (L * tot_dim)
    c_opt = D12 / D11
    R2 = (D12**2) / (D11 * D22)
    # Also check D_{J2 - 4 J1} / D11!
    D_4 = D22 - 8*D12 + 16*D11
    print(f"L={L}, M={M} (m={m:.4f}): D11={D11:.6f}, D22={D22:.6f}, D12={D12:+.6f}, c_opt={c_opt:+.4f}, R^2={R2:.5f}, 1-R^2={1-R2:.5f}, D(J2-4J1)/D11={D_4/D11:.4f}")
