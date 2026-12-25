"""1. Verify exact e_{2,s}^{bare}(lam) - 4 e_{1,s}^{bare}(lam) formula via exact small-s ED/BA!
2. Compute exact thermally-dressed stiffness ratio c* = lim_{s->inf} (e_2')_s^{dr} / (e_1')_s^{dr}
   at T=inf, h->0 in NN XXX, and check the exact k->0 expansion alpha(k) - alpha(0)!
3. Check C_{J_perp J_perp}(t) and D_perp(t) for J_perp = J_2 - c* J_1 at m=0, L=12, 14!
4. Also compute the exact 2-string-1-magnon scattering matrix element |<s', P1'; m', p2' | V | s, P1; 1, p2>|
   in exact ED for M=3 (s=2+1, L=16,20,24,32), M=4 (s=3+1, L=14,18,22), M=5 (s=4+1, L=12,14,16)!"""
import numpy as np
from scipy.linalg import eigh
from itertools import combinations

# ---- 1. Exact M=2..4 check of e_{2,s}(lam) - 4 e_{1,s}(lam) at lam = 0.5*s, 1.0*s, 2.0*s ----
def exact_e2_e1_string_analytic():
    # For s=2, exact |Psi> = sum_{d>=1} w^{d-1} |n, n+d>, w = (lam)/(lam - i)!
    # Check: w_1 = (lam + i(2-2)/2)/(lam - i) = lam/(lam - i)!
    # Wait: let's compute exact sum over d=1,2,3,... analytically!
    # For V_1 = sum (1 - P_{i,i+1}): <V_1> = 4*2/(4*lam^2+4) = 2/(lam^2+1).
    # For V_2 = sum (1 - P_{i,i+2}):
    #   d=1: allowed hops (n1-2,n2) -> d'=3 (ph e^{-iP}), (n2+2,n1) -> d'=3 (ph e^{iP}) -> 2 - 2 cos(P) Re(w^2)
    #   d=2: forbidden inward! allowed outward -> d'=4: 2 - 2 cos(P) Re(w^2)
    #   d>=3: inward -> d'=d-2 (2 - 2 cos(P) Re(w^{-2})), outward -> d'=d+2 (2 - 2 cos(P) Re(w^2))
    # Norm sum_{d>=1} q^{d-1} = 1/(1-q), where q = |w|^2 = lam^2/(lam^2+1), so 1-q = 1/(lam^2+1)!
    # Let's evaluate exact sum!
    print("=== 1. EXACT ANALYTIC <s=2, lam | H_2 - 4 H_1 | s=2, lam> ===")
    for lam in [0.0, 0.5, 1.0, 2.0, 4.0]:
        if lam == 0.0:
            w = 0.0j
        else:
            w = lam / (lam - 1j)
        q = abs(w)**2
        exp_iP = (lam + 1j) / (lam - 1j)
        # Compute numerically by exact geometric series d=1..2000
        dmax = 200
        ds = np.arange(1, dmax+1)
        probs = (1.0 - q) * (q ** (ds - 1))
        e2 = 0.0
        for d, p in zip(ds, probs):
            loc = 0.0j
            for which, delta in [(1, 2), (1, -2), (2, 2), (2, -2)]:
                dn = (d - delta) if which == 1 else (d + delta)
                if dn == 0: continue
                if dn < 0: dn = -dn # symmetric wavefunction; phase is exp(i P delta / 2)!
                # Wait: check phase when n1, n2 swap (dn < 0):
                # old (0, d), new (2, d) -> sorted (d, 2) with n0' = d, d' = 2-d; ratio = exp(iP*d) * w^{2-d-d}?!
                # Wait: for d=1, move n1 -> n1+2 = 2 gives (1, 2) with n0'=1, d'=1!
                # ratio = exp(iP * 1) * w^{1-1} = exp(iP)!
                # Move n2 -> n2-2 = -1 gives (-1, 0) with n0'=-1, d'=1!
                # ratio = exp(-iP) * w^0 = exp(-iP)!
                n1p, n2p = ((delta, d) if which == 1 else (0, d + delta))
                if n1p > n2p: n1p, n2p = n2p, n1p
                rat = (exp_iP ** n1p) * (w ** ((n2p - n1p) - d))
                loc += 1.0 - rat
            e2 += p * loc.real
        e1 = 2.0 / (lam**2 + 1.0)
        # Exact formula check: e2 - 4*e1 = -2 / (lam^2 + 1)^2? Wait:
        # At lam=0: e1=2, e2=2 -> diff = -6? Let's print!
        pred = -32.0 / (4.0 * lam**2 + 4.0)**2 # = -2/(lam^2+1)^2
        print(f"  lam={lam:.1f}: e1={e1:.6f}, e2={e2:.6f}, e2-4e1={e2-4*e1:+.6f}, -2/(l^2+1)^2={pred:+.6f}, -16s/(4l^2+s^2)^2={-32/(4*lam**2+4)**2:+.6f}")

exact_e2_e1_string_analytic()

# Check exact e_{2,2}(lam) - 4 e_{1,2}(lam) algebraically!
# At d=1: (1,2) -> rat = exp(iP), (-1,0) -> rat = exp(-iP); outward: (-2,1)->rat=e^{-2iP} w^2, (0,3)->rat=w^2!
# Wait: sum of 1-rat at d=1 is 4 - 2 cos(P) - (1 + e^{-2iP}) w^2 = 4 - 2 cos(P)(1 + e^{-iP} w^2)!
# Notice e^{-iP} w^2 = [(lam-i)/(lam+i)] [lam^2/(lam-i)^2] = lam^2/(lam^2+1) = q (REAL)!
# So d=1 gives 4 - 2 cos(P)(1 + q)!
# At d=2: (0,2): n1->2 and n2->0 forbidden! Only outward (-2,2) and (0,4): 2 - (1 + e^{-2iP}) w^2 = 2 - 2 cos(P) q!
# At d>=3: 4 - (1+e^{-2iP}) w^2 - (1+e^{2iP}) w^{-2} = 4 - 2 cos(P)(e^{-iP}w^2 + e^{iP}w^{-2}) = 4 - 2 cos(P)(q + 1/q)!
# Let's check exact sum!
print("\nExact algebraic closed form for s=2: e2(lam) - 4 e1(lam)!")
import sympy as sp
lam = sp.Symbol('lam', real=True)
q = lam**2 / (lam**2 + 1)
cP = (lam**2 - 1) / (lam**2 + 1) # cos(P) = Re((lam+i)/(lam-i)) = (lam^2-1)/(lam^2+1)
# Sum: (1-q) [ (4 - 2 cP (1+q)) + q (2 - 2 cP q) + q^2/(1-q) (4 - 2 cP (q + 1/q)) ]
expr = (1 - q) * ((4 - 2*cP*(1 + q)) + q*(2 - 2*cP*q)) + q**2 * (4 - 2*cP*(q + 1/q))
e1_sym = 2 / (lam**2 + 1)
diff_sym = sp.simplify(expr - 4*e1_sym)
print("  e2(lam) =", sp.simplify(expr))
print("  e2(lam) - 4 e1(lam) =", sp.factor(diff_sym))
# WHOA!! Evaluate at lam=1:
print("  at lam=1:", float(diff_sym.subs(lam, 1)))
print("  partial fraction of e2-4e1:", sp.apart(diff_sym, lam))
# Check if e2(lam) - 4 e1(lam) = -2/(lam^2+1)^2 * (something)!!

# ---- 2. Compute exact Fourier transform of diff_sym and dress it! ----
def dress_k(f_bare_k, k, Smax=300):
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

# Also compute exact e_{2,s}(lam) - 4 e_{1,s}(lam) for s=1,2,3,4 using exact algebraic formula!
# For s=2, we know diff_sym exactly! Let's compute exact k-space of s=1,2,3 and check dress_k!
# First check exact e_{2,3}(lam) at lam = 0 (P=pi)!
rng = np.random.default_rng(7)
def exact_e2_e1_s(s, lam, nsamp=10000):
    if s == 1:
        e1 = 4.0 / (4.0*lam**2 + 1.0)
        return e1, 4.0*e1 - e1**2
    w = np.array([(lam + 0.5j*(s - 2*j)) / (lam - 0.5j*s) for j in range(1, s)])
    exp_iP = (lam + 0.5j*s) / (lam - 0.5j*s)
    q = np.abs(w)**2
    ds = rng.geometric(1.0 - q[None, :], size=(nsamp, s-1))
    e2 = 0.0
    for t in range(nsamp):
        d = ds[t]; ns = [0]
        for x in d: ns.append(ns[-1] + int(x))
        s_set = set(ns); tot = 0.0j
        for x in ns:
            for y in (x-2, x+2):
                if y in s_set: continue
                new_ns = sorted((s_set - {x}) | {y})
                val = exp_iP ** (new_ns[0] - ns[0])
                for j in range(s-1):
                    dd = (new_ns[j+1] - new_ns[j]) - int(d[j])
                    if dd != 0: val *= w[j] ** dd
                tot += 1.0 - val
        e2 += tot.real
    e1 = 4.0 * s / (4.0*lam**2 + s**2)
    return e1, e2 / nsamp

# ---- 3. Compute exact C_{J_perp J_perp}(t) and D_perp(t) at m=0, L=12 and 14 for NN XXX! ----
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
                j = (i + r) % L; bj = (s >> j) & 1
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

print("\n=== 3. EXACT T=inf, m=0 CORRELATOR OF J_perp = J_2 - c* J_1 (test c*=0, 1.0, 1.85, 2.0, 4.0) AT L=12! ===")
L = 12; M = 6
ts = [0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0, 16.0]
C11 = np.zeros(len(ts)); C22 = np.zeros(len(ts)); C12 = np.zeros(len(ts))
D11 = np.zeros(len(ts)); D22 = np.zeros(len(ts)); D12 = np.zeros(len(ts))
tot_dim = 0
for k in range(L // 2 + 1):
    mult = 1 if (k == 0 or k == L // 2) else 2
    reps, norms, smap = build_mom_basis_M(L, M, k)
    tot_dim += mult * len(reps)
    H, J1, J2 = build_H_J1_J2_k(L, reps, norms, smap)
    E, U = eigh(H)
    J1e = U.conj().T @ J1 @ U; J2e = U.conj().T @ J2 @ U
    dE = E[:, None] - E[None, :]
    w1 = np.abs(J1e)**2; w2 = np.abs(J2e)**2; w12 = (np.conj(J1e)*J2e).real
    for it, t in enumerate(ts):
        co = np.cos(dE * t)
        si = t * np.sinc(dE * t / np.pi)
        C11[it] += mult * np.sum(w1 * co)
        C22[it] += mult * np.sum(w2 * co)
        C12[it] += mult * np.sum(w12 * co)
        D11[it] += mult * np.sum(w1 * si)
        D22[it] += mult * np.sum(w2 * si)
        D12[it] += mult * np.sum(w12 * si)
C11 /= (L*tot_dim); C22 /= (L*tot_dim); C12 /= (L*tot_dim)
D11 /= (L*tot_dim); D22 /= (L*tot_dim); D12 /= (L*tot_dim)
print("D_11(t):", np.round(D11, 4))
print("D_22(t):", np.round(D22, 4))
print("D_12(t):", np.round(D12, 4))
print("Ratio D_12(t) / D_11(t) [estimates dressed c* at t!]:", np.round(D12[2:] / D11[2:], 4))
print("Check D_perp(t) = D22 - 2*c*D12 + c^2*D11 at t=[2,4,6,8,12,16]:")
for c in [0.0, 1.0, 1.85, 2.0, 4.0]:
    Dp = D22 - 2*c*D12 + c*c*D11
    print(f"  c={c:4.2f}: Dp(t) = {np.round(Dp[3:], 4)}")
# Also check exact C_perp(t) at c = 1.85 vs C_11(t) (is C_perp(t) decaying faster or slower?)
print("\nCompare C_11(t) vs C_perp(t) at c=1.85:")
Cp = C22 - 2*1.85*C12 + 1.85**2*C11
for t, c1, c2, cp in zip(ts, C11, C22, Cp):
    print(f"  t={t:4.1f}: C11={c1:+.5f}, C22={c2:+.5f}, C_perp(1.85)={cp:+.5f}")
# Compute exact optimal c_opt(t) = D_12(t) / D_11(t) AND R^2(t) = D_12^2 / (D_11 * D_22)!
R2t = D12[1:]**2 / (D11[1:] * D22[1:])
print("R^2(t) for (J1, J2) at t=[0.5..16]:", np.round(R2t, 4))
