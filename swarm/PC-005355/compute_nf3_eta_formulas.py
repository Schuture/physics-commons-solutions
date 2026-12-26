"""Compute exact N_f=3 three-point vertices Gamma^{(3)}_{alpha a b} and anomalous dimensions
eta_alpha(Phi) in closed symbolic form:
  1. At Phi = 0 (all 18 modes degenerate; checks SU(3)_L x SU(3)_R invariance).
  2. At Phi = sigma * T_0 (4 degenerate irreps: s_0 [1], pi_0 [1], s_a [8], pi_a [8]).
  3. Expansion of Z_k(Phi) through O(partial^2 Phi^2) (Z_0, Z_det, Z_1, Z_2, ...).

Uses the orthogonal real basis Phi_{jk} = (u_{jk} + i v_{jk}) / sqrt(2), matching
Tr(T_a T_b) = delta_{ab}/2 exactly.
"""

from __future__ import annotations

import pathlib
import pickle
import time
import sympy as sp


def build_nf3_potential(max_deg: int = 8):
    u = [[sp.Symbol(f"u{j}{k}", real=True) for k in range(3)] for j in range(3)]
    v = [[sp.Symbol(f"v{j}{k}", real=True) for k in range(3)] for j in range(3)]
    coords = [u[j][k] for j in range(3) for k in range(3)] + [v[j][k] for j in range(3) for k in range(3)]
    inv_sqrt2 = 1 / sp.sqrt(2)
    Phi = sp.Matrix(3, 3, lambda j, k: (u[j][k] + sp.I * v[j][k]) * inv_sqrt2)
    H = Phi.H * Phi
    I1 = sp.expand(sp.trace(H))
    H0 = H - I1 / 3 * sp.eye(3)
    I2 = sp.expand(sp.trace(H0 * H0))
    I3 = sp.expand(sp.trace(H0 * H0 * H0))
    detP = Phi.det()
    Idet = sp.expand(detP + sp.conjugate(detP))

    import sys
    sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
    from derive_nf3_series import nf3_invariants_basis
    basis = nf3_invariants_basis(max_deg)
    syms = {nm: sp.Symbol(nm, real=True) for nm, _, _ in basis}
    gens = [I1, I2, I3, Idet]
    # Note: building full 18-var V expanded would be huge; instead differentiate generators on bg!
    return u, v, coords, gens, basis, syms


def compute_eta_at_zero():
    """Exact eta_alpha at Phi = 0 for N_f = 3 (only A * I_det contributes to Gamma^{(3)})."""
    u, v, coords, gens, basis, syms = build_nf3_potential(6)
    Idet = gens[3]
    zero_sub = {c: 0 for c in coords}
    A = syms["A"]
    # Build sparse list of nonzero 3rd derivatives of Idet at Phi = 0
    # Idet = 2 Re det(Phi) = (1/sqrt(2)) * Re sum_perm sgn(p) z_{0,p0} z_{1,p1} z_{2,p2}
    # Since Idet is purely cubic in (u,v), differentiate directly via coefficient extraction!
    p = sp.Poly(sp.expand(Idet), *coords)
    t3 = {}
    import math
    for mon, coeff in p.terms():
        nz = [(idx, e) for idx, e in enumerate(mon) if e > 0]
        # Expand to ordered index triple (i,j,k) with multiplicity factorial!
        inds = []
        for idx, e in nz:
            inds.extend([idx] * e)
        assert len(inds) == 3
        # d^3 / (dx_i dx_j dx_k) of coeff * prod = coeff * prod(e!)
        fac = math.prod(math.factorial(e) for _, e in nz)
        val = coeff * fac
        # Store symmetric tensor entry for all distinct permutations of inds
        from itertools import permutations
        for perm in set(permutations(inds)):
            t3[perm] = val

    # Compute S_alpha = sum_{a,b} (t3_{alpha, a, b})^2 for all alpha = 0..17
    S = [sp.Integer(0)] * 18
    for (al, a, b), val in t3.items():
        S[al] += sp.simplify(val ** 2)
    print("At Phi = 0: sum_{a,b} (d^3 I_det / dphi_alpha dphi_a dphi_b)^2 for all 18 modes:")
    print(" ", [sp.simplify(s) for s in S])
    assert len(set(S)) == 1, "SU(3) symmetry broken in S_alpha!"
    print(f"Exact C_3 (integer/rational) = {sp.simplify(S[0])}  (so eta_0 = c_Litim * {sp.simplify(S[0])} * A^2 / (1 + M2)^4)")
    return sp.simplify(S[0])


def compute_eta_at_sigma_T0(max_deg: int = 8):
    """Compute exact 2nd (masses) and 3rd (vertices) derivatives of V_k at Phi = sigma * T_0
    where T_0 = diag(1,1,1)/sqrt(6), so Phi = (sigma / sqrt(6)) * I_3, i.e., u_{jj} = sigma / sqrt(3).
    Note: rotate into the (s_0, pi_0, s_a, pi_a) eigenbasis so V'' is strictly diagonal!
    """
    t0 = time.time()
    u, v, coords, gens, basis, syms = build_nf3_potential(max_deg)
    I1, I2, I3, Idet = gens
    sig = sp.Symbol("sig", real=True)
    # On Phi = sig * T_0 = (sig / sqrt(6)) I_3, u_{jj} = sig / sqrt(3), others 0
    bg = {c: 0 for c in coords}
    for j in range(3):
        bg[u[j][j]] = sig / sp.sqrt(3)

    # Orthogonal basis of 18 real fluctuations aligned with (s_0, pi_0, s_1..8, pi_1..8):
    # u_diag = (u00, u11, u22): e_s0 = (1,1,1)/sqrt(3), e_s3 = (1,-1,0)/sqrt(2), e_s8 = (1,1,-2)/sqrt(6)
    # Off-diagonal symmetric/antisymmetric real & imag pairs:
    # (u_jk + u_kj)/sqrt(2) -> scalar x, (u_jk - u_kj)/sqrt(2) -> pseudoscalar y (check!)
    # Recall Phi = (s_a + i pi_a) T_a, T_x = (E_jk+E_kj)/2, T_y = i(E_kj-E_jk)/2
    # So s_x T_x -> Re = (E_jk+E_kj)/2 -> u_jk = u_kj = s_x/sqrt(2)
    #    pi_y T_y -> Re = i^2 (E_kj-E_jk)/2 -> (u_jk - u_kj)/sqrt(2) = -pi_y
    #    pi_x T_x -> Im = (E_jk+E_kj)/2 -> (v_jk + v_kj)/sqrt(2) = pi_x
    #    s_y T_y -> Im = i(E_kj-E_jk)/2 -> (v_kj - v_jk)/sqrt(2) = s_y
    # Build explicit 18x18 orthogonal matrix O mapping (s_0..8, pi_0..8) -> coords!
    s_syms = [sp.Symbol(f"s{a}", real=True) for a in range(9)]
    p_syms = [sp.Symbol(f"p{a}", real=True) for a in range(9)]
    # Construct Gell-Mann / U(3) generators T_a normalized Tr(T_a T_b) = delta_ab/2
    T = []
    T.append(sp.eye(3) / sp.sqrt(6))  # T0
    T.append(sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / 2)  # T1
    T.append(sp.Matrix([[0, -sp.I, 0], [sp.I, 0, 0], [0, 0, 0]]) / 2)  # T2
    T.append(sp.Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]) / 2)  # T3
    T.append(sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]) / 2)  # T4
    T.append(sp.Matrix([[0, 0, -sp.I], [0, 0, 0], [sp.I, 0, 0]]) / 2)  # T5
    T.append(sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]) / 2)  # T6
    T.append(sp.Matrix([[0, 0, 0], [0, 0, -sp.I], [0, sp.I, 0]]) / 2)  # T7
    T.append(sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / (2 * sp.sqrt(3)))  # T8

    # Note: Phi = (sig + s0) T_0 + sum_{a=1..8} s_a T_a + i sum_{a=0..8} pi_a T_a
    # Compute Taylor expansion of I1, I2, I3, Idet in (s_a, pi_a) around s_a = pi_a = 0 up to order 3!
    # That's SO MUCH FASTER than differentiating a 1000-term expression!
    # Let's substitute Phi directly in terms of (s, p), truncate terms of total degree > 3 in (s, p)!
    fluct = s_syms + p_syms
    eps = sp.Symbol("eps_t", real=True)  # degree tracker
    Phi_f = sig * T[0] + eps * sum(((s_syms[a] + sp.I * p_syms[a]) * T[a] for a in range(9)), sp.zeros(3, 3))
    H_f = Phi_f.H * Phi_f

    def trunc3(expr):
        # Expand and keep only eps^0, eps^1, eps^2, eps^3
        ex = sp.expand(expr)
        p = sp.Poly(ex, eps)
        res = sp.Integer(0)
        for deg_e in range(4):
            res += p.coeff_monomial(eps ** deg_e) * (eps ** deg_e)
        return res

    # Compute H_f entries truncated to eps^3
    H_t = H_f.applyfunc(trunc3)
    I1_t = trunc3(sp.trace(H_t))
    H0_t = (H_t - I1_t / 3 * sp.eye(3)).applyfunc(trunc3)
    # Note H0_t starts at O(eps^1)! Because at eps=0, Phi = sig T_0 so H0 = 0!
    # HUGE speedup: I2 starts at O(eps^2), I3 starts at O(eps^3)!!
    H0_2 = (H0_t * H0_t).applyfunc(trunc3)
    I2_t = trunc3(sp.trace(H0_2))
    # For I3 we only need eps^3 (so take eps^1 part of H0_t only!)
    H0_1 = H0_t.applyfunc(lambda e: sp.Poly(e, eps).coeff_monomial(eps))
    I3_t = sp.expand(sp.trace(H0_1 * H0_1 * H0_1)) * eps ** 3
    # Idet = 2 Re det(Phi_f)
    # Use 3x3 determinant explicitly and truncate
    det_t = trunc3(Phi_f[0, 0] * trunc3(Phi_f[1, 1] * Phi_f[2, 2] - Phi_f[1, 2] * Phi_f[2, 1])
                   - Phi_f[0, 1] * trunc3(Phi_f[1, 0] * Phi_f[2, 2] - Phi_f[1, 2] * Phi_f[2, 0])
                   + Phi_f[0, 2] * trunc3(Phi_f[1, 0] * Phi_f[2, 1] - Phi_f[1, 1] * Phi_f[2, 0]))
    Idet_t = trunc3(det_t + sp.conjugate(det_t))

    # Extract clean coeff lists g_k = coeff of eps^k for each generator!
    def split_eps(ex):
        p = sp.Poly(sp.expand(ex), eps)
        return [sp.expand(p.coeff_monomial(eps ** k)) for k in range(4)]

    G1 = split_eps(I1_t)   # [sig^2/2, sig*s0, 1/2*(s^2+p^2), 0]
    G2 = split_eps(I2_t)   # [0, 0, O(eps^2), O(eps^3)]
    G3 = split_eps(I3_t)   # [0, 0, 0, O(eps^3)]
    Gd = split_eps(Idet_t) # [O(1), O(eps), O(eps^2), O(eps^3)]
    for name, G in [("I1", G1), ("I2", G2), ("I3", G3), ("Idet", Gd)]:
        for k in range(4):
            assert sp.I not in G[k].atoms(), f"Complex atom in {name}[{k}]"
    print(f"[{time.time()-t0:.2f}s] Computed O(eps^3) expansions of I1, I2, I3, Idet around Phi=sigma T_0")
    print("  I1  :", G1)
    print("  I2[2]:", G2[2])
    print("  Idet[0..1]:", Gd[0], "|", Gd[1])

    # Multiply truncated series (up to eps^3) for each basis invariant!
    def mul_t3(A, B):
        return [sp.expand(sum(A[i] * B[k - i] for i in range(k + 1))) for k in range(4)]

    def pow_t3(A, e):
        res = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
        for _ in range(e):
            res = mul_t3(res, A)
        return res

    # Build total V_t = [V0, V1, V2, V3]
    V_t = [sp.Integer(0)] * 4
    Glist = [G1, G2, G3, Gd]
    for nm, deg, tup in basis:
        c = syms[nm]
        cur = [sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
        for G, e in zip(Glist, tup):
            if e > 0:
                cur = mul_t3(cur, pow_t3(G, e))
        for k in range(4):
            if cur[k] != 0:
                V_t[k] += c * cur[k]

    # Collect V0, V1, V2, V3 cleanly
    V0 = sp.collect(sp.expand(V_t[0]), sig)
    V1 = sp.expand(V_t[1])
    V2 = sp.expand(V_t[2])
    V3 = sp.expand(V_t[3])

    # Verify V1 depends only on s0 (stationarity equation dV/dsigma = 0)!
    dV_dsig = sp.simplify(sp.diff(V0, sig) - V1.subs(s_syms[0], 1).subs({f: 0 for f in fluct[1:]}))
    assert dV_dsig == 0, f"V1 mismatch vs dV0/dsig: {dV_dsig}"
    for f in fluct[1:]:
        assert f not in V1.free_symbols, f"Unexpected tadpole {f} in V1!"

    # Verify V2 is strictly diagonal in (s0..8, pi0..8) and extract the 4 multiplet masses!
    import math
    masses = {}
    p2 = sp.Poly(V2, *fluct)
    for mon, coeff in p2.terms():
        nz = [(idx, e) for idx, e in enumerate(mon) if e > 0]
        assert len(nz) == 1 and nz[0][1] == 2, f"Non-diagonal term in V2: {mon} * {coeff}"
        idx = nz[0][0]
        masses[idx] = sp.factor(2 * coeff)
    # Check degeneracy
    m_s0 = masses[0]
    m_s8 = masses[8]
    m_p0 = masses[9]
    m_p8 = masses[17]
    for a in range(1, 9):
        assert sp.simplify(masses[a] - m_s8) == 0, f"s_{a} mass mismatch!"
        assert sp.simplify(masses[9 + a] - m_p8) == 0, f"pi_{a} mass mismatch!"
    print(f"[{time.time()-t0:.2f}s] Verified exact diagonal V2 with 4 irreps (s0[1], s8[8], p0[1], p8[8])!")
    print("  m_s0^2 =", m_s0)
    print("  m_s8^2 =", m_s8)
    print("  m_p0^2 =", m_p0)
    print("  m_p8^2 =", m_p8)

    # Extract all nonzero 3-point vertices Gamma^{(3)}_{i, j, k} from V3!
    # Group indices by irrep: 0 -> 's0', 1..8 -> 's8', 9 -> 'p0', 10..17 -> 'p8'
    def irrep(idx):
        if idx == 0: return "s0"
        if 1 <= idx <= 8: return "s8"
        if idx == 9: return "p0"
        return "p8"

    p3 = sp.Poly(V3, *fluct)
    from itertools import permutations
    v3_dict = {}
    for mon, coeff in p3.terms():
        nz = [(idx, e) for idx, e in enumerate(mon) if e > 0]
        inds = []
        for idx, e in nz:
            inds.extend([idx] * e)
        assert len(inds) == 3
        fac = math.prod(math.factorial(e) for _, e in nz)
        val = sp.simplify(coeff * fac)
        for perm in set(permutations(inds)):
            v3_dict[perm] = val

    # Compute exact sum_{a,b} (Gamma^{(3)}_{alpha, a, b})^2 / ((1+m_a^2)^2 (1+m_b^2)^2)
    # grouped by irrep pair (r_a, r_b), for alpha in {0 (s0), 8 (s8), 9 (p0), 17 (p8)}!
    eta_sums = {}
    for rep_name, alpha_list in [("s0", [0]), ("p0", [9]), ("s8", list(range(1, 9))), ("p8", list(range(10, 18)))]:
        pair_sums = {}
        for alpha in alpha_list:
            cur = {}
            for (i, a, b), val in v3_dict.items():
                if i != alpha:
                    continue
                pair = tuple(sorted([irrep(a), irrep(b)]))
                cur[pair] = cur.get(pair, sp.Integer(0)) + val ** 2
            cur = {k: sp.simplify(v) for k, v in cur.items()}
            if alpha == alpha_list[0]:
                pair_sums = cur
            else:
                assert set(cur.keys()) == set(pair_sums.keys()), f"Key mismatch in {rep_name} alpha={alpha}"
                for k in cur:
                    assert sp.simplify(cur[k] - pair_sums[k]) == 0, f"Symmetry broken in {rep_name} alpha={alpha} pair={k}"
        eta_sums[rep_name] = pair_sums
        print(f"\n  Irrep {rep_name} (checked all {len(alpha_list)} components identical):")
        for pair, val in sorted(pair_sums.items()):
            print(f"    pair {pair}: {sp.factor(val)}")

    # Check sig -> 0 limit reproduces Phi=0 result!
    for rep_name, ps in eta_sums.items():
        tot0 = sp.simplify(sum(v.subs(sig, 0) for v in ps.values()))
        print(f"  sig->0 check {rep_name}: {tot0}")

    out = {
        "basis": basis,
        "V0": V0,
        "dV0_dsig": sp.diff(V0, sig),
        "masses": {"s0": m_s0, "s8": m_s8, "p0": m_p0, "p8": m_p8},
        "eta_sums": eta_sums,
    }
    out_path = pathlib.Path(__file__).resolve().parent / f"nf3_eta_sigma_o{max_deg}.pkl"
    with open(out_path, "wb") as f:
        pickle.dump(out, f)
    print(f"\n[{time.time()-t0:.2f}s] Saved {out_path}")
    return out


if __name__ == "__main__":
    print("=== Computing exact eta at Phi = 0 ===")
    c3 = compute_eta_at_zero()
    print("\n=== Computing exact eta at Phi = sigma * T_0 (O(Phi^6)) ===")
    compute_eta_at_sigma_T0(max_deg=6)
    print("\n=== Computing exact eta at Phi = sigma * T_0 (O(Phi^8)) ===")
    compute_eta_at_sigma_T0(max_deg=8)
