#!/usr/bin/env python3
"""Self-contained verification script for PC-014479 (partial results on the
four-party fully separable Zhang-Yeung inequality).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014479/verify_all.py

Natural logarithms are used throughout, matching Fanizza (arXiv:2612.06097)
and Sun (arXiv:2612.03820).
"""
import itertools
import math
import numpy as np
import mpmath as mp
from scipy.optimize import linprog, minimize

mp.mp.dps = 50
RNG = np.random.default_rng(20261225)

# Bitmasks: A=1, B=2, C=4, D=8, X=16
A, B, C, D, X = 1, 2, 4, 8, 16
ZY_COEFFS = {
    A: -2, B: -2, C: -1,
    A | B: 3, A | C: 3, B | C: 3,
    A | D: 1, B | D: 1, C | D: -1,
    A | B | C: -4, A | B | D: -1,
}
ING_COEFFS = {
    A: -1, B: -1,
    A | B: 1, A | C: 1, B | C: 1,
    A | D: 1, B | D: 1, C | D: -1,
    A | B | C: -1, A | B | D: -1,
}


def cmi_dict(x, y, z):
    out = {}
    for k, v in [(x | z, 1), (y | z, 1), (z, -1), (x | y | z, -1)]:
        if k != 0:
            out[k] = out.get(k, 0) + v
            if out[k] == 0:
                del out[k]
    return out


def add_lin(acc, term, coef=1):
    for k, v in term.items():
        if k == 0:
            continue
        acc[k] = acc.get(k, 0) + coef * v
        if acc[k] == 0:
            del acc[k]


def dict_diff(d1, d2):
    return {k: d1.get(k, 0) - d2.get(k, 0) for k in set(d1) | set(d2) if d1.get(k, 0) != d2.get(k, 0)}


def vn_ent(rho):
    e = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    e = e[e > 1e-300]
    return float(-np.sum(e * np.log(e)))


def vn_ent_mp(rho_eigs):
    tot = mp.mpf(0)
    for ev in rho_eigs:
        if ev > 0:
            tot -= ev * mp.log(ev)
    return tot


def ptrace(rho, dims, keep):
    n = len(dims)
    keep = list(keep)
    drop = [i for i in range(n) if i not in keep]
    T = rho.reshape(list(dims) + list(dims))
    perm = keep + drop + [n + i for i in keep] + [n + i for i in drop]
    T = T.transpose(perm)
    dk = int(np.prod([dims[i] for i in keep])) if keep else 1
    dd = int(np.prod([dims[i] for i in drop])) if drop else 1
    T = T.reshape(dk, dd, dk, dd)
    return np.einsum("ikjk->ij", T)


def eval_S_all(rho, dims):
    n = len(dims)
    S = {0: 0.0}
    for m in range(1, 1 << n):
        keep = [i for i in range(n) if (m >> i) & 1]
        S[m] = vn_ent(ptrace(rho, dims, keep))
    return S


def eval_linear(S, coeffs):
    return sum(c * S[m] for m, c in coeffs.items())


def eval_cmi(S, x, y, z):
    return S[x | z] + S[y | z] - S[z] - S[x | y | z]


def classical_S(probs, xs, mask):
    cols = [i for i in range(4) if (mask >> i) & 1]
    buckets = {}
    for p, x in zip(probs, xs):
        if p <= 0:
            continue
        k = tuple(int(x[c]) for c in cols)
        buckets[k] = buckets.get(k, 0.0) + float(p)
    vals = np.array(list(buckets.values()), dtype=np.float64)
    vals = vals[vals > 1e-300]
    return float(-np.sum(vals * np.log(vals)))


def classical_Z_Ing(probs, xs):
    S = {m: classical_S(probs, xs, m) for m in range(1, 16)}
    return eval_linear(S, ZY_COEFFS), eval_linear(S, ING_COEFFS)


def random_density(dim):
    G = RNG.normal(size=(dim, dim)) + 1j * RNG.normal(size=(dim, dim))
    rho = G @ G.conj().T
    return rho / np.trace(rho)


def pert_mat_single(probs, xs, reg, base_val, target_val):
    """Exact quadratic form Q_{reg, base_val, target_val} for -eps^2 ln(eps^2)."""
    xs = np.asarray(xs, dtype=np.int64)
    probs = np.asarray(probs, dtype=np.float64)
    active = np.where((xs[:, reg] == base_val) & (probs > 0))[0]
    m = len(active)
    Q = np.zeros((m, m), dtype=np.float64)
    if m <= 1:
        return active, Q
    loc = {int(g): i for i, g in enumerate(active)}
    target_set = set(int(g) for g in np.where((xs[:, reg] == target_val) & (probs > 0))[0])
    for mask, c in ZY_COEFFS.items():
        if not ((mask >> reg) & 1):
            continue
        other = [i for i in range(4) if ((mask >> i) & 1) and i != reg]
        buckets = {}
        for idx in range(len(probs)):
            if probs[idx] <= 0:
                continue
            k = tuple(int(xs[idx, col]) for col in other)
            buckets.setdefault(k, []).append(idx)
        for idxs in buckets.values():
            if any(g in target_set for g in idxs):
                continue
            act = [g for g in idxs if g in loc]
            if len(act) <= 1:
                continue
            w = np.array([probs[g] for g in act], dtype=np.float64)
            PG = float(np.sum(w))
            pos = [loc[g] for g in act]
            for a_i, p_i in zip(pos, w):
                Q[a_i, a_i] += c * p_i
            for a_i, p_i in zip(pos, w):
                for a_j, p_j in zip(pos, w):
                    Q[a_i, a_j] -= c * (p_i * p_j) / PG
    return active, Q


def section1_definitions():
    print("[1] Z and Ingleton definitions & balance")
    z_from_cmi = {}
    for x, y, z, cf in [
        (A, B, C, 2), (A, C, B, 1), (B, C, A, 1), (A, B, D, 1),
        (C, D, 0, 1), (A, B, 0, -1),
    ]:
        add_lin(z_from_cmi, cmi_dict(x, y, z), cf)
    assert dict_diff(z_from_cmi, ZY_COEFFS) == {}
    ing_from_cmi = {}
    for x, y, z, cf in [(A, B, C, 1), (A, B, D, 1), (C, D, 0, 1), (A, B, 0, -1)]:
        add_lin(ing_from_cmi, cmi_dict(x, y, z), cf)
    assert dict_diff(ing_from_cmi, ING_COEFFS) == {}
    z_minus_ing = dict_diff(ZY_COEFFS, ING_COEFFS)
    rem = {}
    for x, y, z, cf in [(A, B, C, 1), (A, C, B, 1), (B, C, A, 1)]:
        add_lin(rem, cmi_dict(x, y, z), cf)
    assert dict_diff(z_minus_ing, rem) == {}
    assert sum(ZY_COEFFS.values()) == 0
    for i in range(4):
        assert sum(c for m, c in ZY_COEFFS.items() if (m >> i) & 1) == 0
    swap_ab = {}
    for k, v in ZY_COEFFS.items():
        nk = (k & ~(A | B)) | (B if k & A else 0) | (A if k & B else 0)
        swap_ab[nk] = v
    assert swap_ab == ZY_COEFFS
    print("  PASS: exact expansion, Z = Ing + I(A:B|C)+I(A:C|B)+I(B:C|A), balance, A<->B symmetry")


def section2_thm1():
    print("[2] Theorem 1: 2c(AB) + 2q(CD) (arbitrary finite dim, even entangled)")
    terms = [
        (A, B, C | X), (A, B, D | X), (A, X, C | D), (B, X, A | C | D),
        (C, D, X), (C, X, A), (C, X, B), (C, X, A | B | D),
        (D, X, A), (D, X, B), (D, X, A | B | C),
    ]
    rhs = {}
    for x, y, z in terms:
        add_lin(rhs, cmi_dict(x, y, z), 1)
    add_lin(rhs, cmi_dict(X, C | D, A | B), -3)
    sub = {}
    for k, v in rhs.items():
        nk = ((k & ~X) | C) if ((k & X) and ((k & (C | D)) == 0)) else k
        add_lin(sub, {nk: v})
    diff = dict_diff(sub, ZY_COEFFS)
    assert diff == {}, diff

    # Numerical check on 20 random entangled 2c(AB)+2q(CD) states
    max_err = 0.0
    min_z = float("inf")
    for _ in range(20):
        dA = dB = dC = dD = 2
        dims = [dA, dB, dC, dD, dC]
        p = RNG.dirichlet(np.ones(dA * dB)).reshape(dA, dB)
        rho = np.zeros((dA * dB * dC * dD * dC, dA * dB * dC * dD * dC), dtype=np.complex128)
        for a in range(dA):
            for b in range(dB):
                ab = np.zeros((dA * dB, dA * dB), dtype=np.complex128)
                ab[a * dB + b, a * dB + b] = 1.0
                rCD = random_density(dC * dD)
                rX = ptrace(rCD, [dC, dD], [0])
                blk = np.kron(np.kron(ab, rCD), rX)
                rho += p[a, b] * blk
        S = eval_S_all(rho, dims)
        z_lhs = eval_linear(S, ZY_COEFFS)
        z_rhs = sum(eval_cmi(S, x, y, z) for x, y, z in terms) - 3.0 * eval_cmi(S, X, C | D, A | B)
        cmi_zero = abs(eval_cmi(S, X, C | D, A | B))
        max_err = max(max_err, abs(z_lhs - z_rhs), cmi_zero)
        min_z = min(min_z, z_lhs)
    assert max_err < 1e-12 and min_z >= -1e-14
    print(f"  PASS: exact integer residual = {{}}, 20 random entangled states max_err={max_err:.2e}, min_Z={min_z:.6f}")


def section3_thm2_cor3():
    print("[3] Theorem 2: 2c(AC) + 2q(BD) & symmetry 2c(BC)+2q(AD) & Corollary 3: 3c+1q")
    terms = [
        (A, B, D | X), (A, C, B | X), (A, X, C | D), (B, X, A),
        (B, X, C), (B, X, A | C | D), (C, D, X), (C, X, A | B | D),
        (D, X, A), (D, X, B), (D, X, A | B | C),
    ]
    rhs = {}
    for x, y, z in terms:
        add_lin(rhs, cmi_dict(x, y, z), 1)
    add_lin(rhs, cmi_dict(X, B | D, A | C), -3)
    sub = {}
    for k, v in rhs.items():
        nk = ((k & ~X) | B) if ((k & X) and ((k & (B | D)) == 0)) else k
        add_lin(sub, {nk: v})
    assert dict_diff(sub, ZY_COEFFS) == {}

    # Check every 3-subset contains AB, AC, or BC
    for triple in itertools.combinations([A, B, C, D], 3):
        m = sum(triple)
        assert ((m & (A | B)) == (A | B)) or ((m & (A | C)) == (A | C)) or ((m & (B | C)) == (B | C))

    max_err = 0.0
    min_z = float("inf")
    for _ in range(20):
        # 2c(AC) + 2q(BD)
        dA = dB = dC = dD = 2
        dims = [dA, dB, dC, dD, dB]
        p = RNG.dirichlet(np.ones(dA * dC)).reshape(dA, dC)
        rho = np.zeros((32, 32), dtype=np.complex128)
        for a in range(dA):
            for c in range(dC):
                rBD = random_density(dB * dD)
                rX = ptrace(rBD, [dB, dD], [0])
                # Build density matrix in order (A,B,C,D,X)
                vec = rBD.reshape(dB, dD, dB, dD)
                sub_rho = np.einsum("bdBD,xX->bdxBDX", vec, rX).reshape(8, 8)
                # Place in (a, :, c, :, :)
                T = rho.reshape(dA, dB, dC, dD, dB, dA, dB, dC, dD, dB)
                T[a, :, c, :, :, a, :, c, :, :] += p[a, c] * sub_rho.reshape(dB, dD, dB, dB, dD, dB)
        S = eval_S_all(rho, dims)
        z_lhs = eval_linear(S, ZY_COEFFS)
        z_rhs = sum(eval_cmi(S, x, y, z) for x, y, z in terms) - 3.0 * eval_cmi(S, X, B | D, A | C)
        cmi_zero = abs(eval_cmi(S, X, B | D, A | C))
        max_err = max(max_err, abs(z_lhs - z_rhs), cmi_zero)
        min_z = min(min_z, z_lhs)
    # Also verify 20 random entangled 2c(BC)+2q(AD)
    min_z_bc = float("inf")
    for _ in range(20):
        dA = dB = dC = dD = 2
        p = RNG.dirichlet(np.ones(dB * dC)).reshape(dB, dC)
        rho = np.zeros((16, 16), dtype=np.complex128)
        T = rho.reshape(dA, dB, dC, dD, dA, dB, dC, dD)
        for b in range(dB):
            for c in range(dC):
                rAD = random_density(dA * dD).reshape(dA, dD, dA, dD)
                T[:, b, c, :, :, b, c, :] += p[b, c] * rAD
        S = eval_S_all(rho, [dA, dB, dC, dD])
        min_z_bc = min(min_z_bc, eval_linear(S, ZY_COEFFS))
    assert max_err < 1e-12 and min_z >= -1e-14 and min_z_bc >= -1e-14
    print(f"  PASS: exact integer residual = {{}}, 2c(AC) max_err={max_err:.2e}, min_Z={min_z:.6f}; 2c(BC) min_Z={min_z_bc:.6f}")


def section4_thm4():
    print("[4] Theorem 4: Pure 4-party quantum states")
    full = A | B | C | D

    def to_pure(expr):
        out = {}
        for k, v in expr.items():
            pk = min(k, full ^ k)
            if pk != 0:
                add_lin(out, {pk: v})
        return out

    rhs_z = {}
    for x, y, z, cf in [(A, B, C, 2), (A, C, B, 1), (B, C, A, 1), (C, D, B, 1)]:
        add_lin(rhs_z, cmi_dict(x, y, z), cf)
    assert dict_diff(to_pure(rhs_z), to_pure(ZY_COEFFS)) == {}

    rhs_ing = {}
    for x, y, z, cf in [(A, B, C, 1), (C, D, A, 1)]:
        add_lin(rhs_ing, cmi_dict(x, y, z), cf)
    assert dict_diff(to_pure(rhs_ing), to_pure(ING_COEFFS)) == {}
    assert dict_diff(to_pure(cmi_dict(C, D, A)), to_pure(cmi_dict(C, D, B))) == {}

    max_err = 0.0
    min_z = float("inf")
    min_ing = float("inf")
    for _ in range(20):
        psi = RNG.normal(size=16) + 1j * RNG.normal(size=16)
        psi /= np.linalg.norm(psi)
        rho = np.outer(psi, psi.conj())
        S = eval_S_all(rho, [2, 2, 2, 2])
        z_lhs = eval_linear(S, ZY_COEFFS)
        z_rhs = 2 * eval_cmi(S, A, B, C) + eval_cmi(S, A, C, B) + eval_cmi(S, B, C, A) + eval_cmi(S, C, D, B)
        ing_lhs = eval_linear(S, ING_COEFFS)
        ing_rhs = eval_cmi(S, A, B, C) + eval_cmi(S, C, D, A)
        max_err = max(max_err, abs(z_lhs - z_rhs), abs(ing_lhs - ing_rhs), abs(eval_cmi(S, C, D, A) - eval_cmi(S, C, D, B)))
        min_z = min(min_z, z_lhs)
        min_ing = min(min_ing, ing_lhs)
    assert max_err < 1e-12 and min_z >= -1e-14 and min_ing >= -1e-14
    print(f"  PASS: exact integer residuals = {{}}, 20 pure 4-qubit states max_err={max_err:.2e}, min_Z={min_z:.6f}, min_Ing={min_ing:.6f}")


def section5_thm5():
    print("[5] Theorem 5: I(A:B|C)=I(A:C|B)=I(B:C|A)=0 (incl. cross-block D coherence)")
    # (a) Verify decomposition identity I(A:C|B) = I(A:J|B)_tau + sum q_j I(A:C_L^j)
    max_decomp_err = 0.0
    for _ in range(20):
        dA, dB, dCL, dCR, nJ = 2, 2, 2, 2, 2
        q = RNG.dirichlet(np.ones(nJ))
        rho_ABC = np.zeros((dA * dB * nJ * dCL * dCR, dA * dB * nJ * dCL * dCR), dtype=np.complex128)
        tau_ABJ = np.zeros((dA * dB * nJ, dA * dB * nJ), dtype=np.complex128)
        sum_i_acl = 0.0
        dims_C = [dA, dB, nJ, dCL, dCR]
        T_abc = rho_ABC.reshape(dims_C + dims_C)
        T_tau = tau_ABJ.reshape([dA, dB, nJ, dA, dB, nJ])
        for j in range(nJ):
            rACL = random_density(dA * dCL)
            rCRB = random_density(dCR * dB)
            rA = ptrace(rACL, [dA, dCL], [0])
            rCL = ptrace(rACL, [dA, dCL], [1])
            rB = ptrace(rCRB, [dCR, dB], [1])
            sum_i_acl += q[j] * (vn_ent(rA) + vn_ent(rCL) - vn_ent(rACL))
            blk = np.einsum("alAL,rbRB->ablrABLR", rACL.reshape(dA, dCL, dA, dCL), rCRB.reshape(dCR, dB, dCR, dB))
            T_abc[:, :, j, :, :, :, :, j, :, :] += q[j] * blk
            T_tau[:, :, j, :, :, j] += q[j] * np.einsum("aA,bB->abAB", rA, rB)
        # Merge (J, CL, CR) into C
        rho_ABC_3 = rho_ABC.reshape(dA, dB, nJ * dCL * dCR, dA, dB, nJ * dCL * dCR).reshape(dA * dB * nJ * dCL * dCR, -1)
        S3 = eval_S_all(rho_ABC_3, [dA, dB, nJ * dCL * dCR])
        St = eval_S_all(tau_ABJ, [dA, dB, nJ])
        lhs = eval_cmi(S3, A, C, B)
        rhs = eval_cmi(St, A, C, B) + sum_i_acl  # C slot is J in tau_ABJ
        max_decomp_err = max(max_decomp_err, abs(lhs - rhs))
    assert max_decomp_err < 1e-12

    # (b) 50 random coherent-across-u mixed states with orthogonal supports on A,B,C
    max_marg_err = 0.0
    max_id_err = 0.0
    max_cmi = 0.0
    min_z = float("inf")
    for trial in range(50):
        dU = 2 if trial < 25 else 3
        dD = 2
        r = 2 * dD
        Q, _ = np.linalg.qr(RNG.normal(size=(r * dD, dU)) + 1j * RNG.normal(size=(r * dD, dU)))
        pu = RNG.dirichlet(np.ones(dU))
        # |psi_k> = sum_u sqrt(pu[u]) |u,u,u> |Q[k, :, u]>_D  => Tr_D(|u><u'|) = sum_k Q[k,:,u] Q[k,:,u']^H trace = delta_{u,u'}!
        dims = [dU, dU, dU, dD]
        dim_tot = dU * dU * dU * dD
        V = np.zeros((dim_tot, r), dtype=np.complex128)
        for u in range(dU):
            idx_abc = (u * dU + u) * dU + u
            for d in range(dD):
                for k in range(r):
                    V[idx_abc * dD + d, k] = math.sqrt(pu[u]) * Q[k * dD + d, u]
        rho = V @ V.conj().T
        # Pinched state tilde_rho
        trho = np.zeros_like(rho)
        T = rho.reshape(dims + dims)
        Tt = trho.reshape(dims + dims)
        z_blocks = 0.0
        for u in range(dU):
            Tt[u, u, u, :, u, u, u, :] = T[u, u, u, :, u, u, u, :]
            rho_u = np.zeros((dim_tot, dim_tot), dtype=np.complex128)
            rho_u.reshape(dims + dims)[u, u, u, :, u, u, u, :] = T[u, u, u, :, u, u, u, :] / pu[u]
            Su = eval_S_all(rho_u, dims)
            z_blocks += pu[u] * (eval_cmi(Su, A, B, D) + eval_cmi(Su, C, D, 0))
        # Verify all 14 proper nonempty marginals coincide!
        for m in range(1, 15):
            keep = [i for i in range(4) if (m >> i) & 1]
            max_marg_err = max(max_marg_err, float(np.linalg.norm(ptrace(rho, dims, keep) - ptrace(trho, dims, keep))))
        S = eval_S_all(rho, dims)
        z = eval_linear(S, ZY_COEFFS)
        max_cmi = max(max_cmi, abs(eval_cmi(S, A, B, C)), abs(eval_cmi(S, A, C, B)), abs(eval_cmi(S, B, C, A)))
        max_id_err = max(max_id_err, abs(z - z_blocks))
        min_z = min(min_z, z)
    print(f"  STATS: HJPW decomp err={max_decomp_err:.2e}; 50 coherent states: marg_err={max_marg_err:.2e}, cmi={max_cmi:.2e}, id_err={max_id_err:.2e}, min_Z={min_z:.2e}")
    assert max_marg_err < 1e-13 and max_cmi < 1e-12 and max_id_err < 1e-12 and min_z >= -1e-13
    print("  PASS")


def sep_Z_mixed(p, rhos):
    n = len(p)
    tot = 0.0
    for m, c in ZY_COEFFS.items():
        cols = [i for i in range(4) if (m >> i) & 1]
        dim = 1
        for i in cols:
            dim *= rhos[i][0].shape[0]
        M = np.zeros((dim, dim), dtype=np.complex128)
        for k in range(n):
            if p[k] <= 0:
                continue
            mat = rhos[cols[0]][k]
            for i in cols[1:]:
                mat = np.kron(mat, rhos[i][k])
            M += p[k] * mat
        tot += c * vn_ent(M)
    return tot


def check_multireg_trace(name, p_base, xs_base, dims, split=1):
    ps, xss = [], []
    for pk, xk in zip(p_base, xs_base):
        ws = RNG.dirichlet(np.ones(split))
        for w in ws:
            ps.append(pk * w)
            xss.append(xk)
    p = np.array(ps, dtype=np.float64)
    p /= p.sum()
    xs = np.array(xss, dtype=np.int64)
    n = len(p)
    taus = [[] for _ in range(4)]
    deltas = [[] for _ in range(4)]
    for R in range(4):
        d = dims[R]
        for k in range(n):
            r = int(xs[k, R])
            t = (RNG.normal(size=d) + 1j * RNG.normal(size=d)) * 0.4
            t[r] = 0.0
            G = RNG.normal(size=(d, d)) + 1j * RNG.normal(size=(d, d))
            Del = (G @ G.conj().T) * 0.04
            Del[r, :] = 0.0
            Del[:, r] = 0.0
            taus[R].append(t)
            deltas[R].append(Del)
    coef_th = 0.0
    for m, c in ZY_COEFFS.items():
        cols = [i for i in range(4) if (m >> i) & 1]
        for R in cols:
            other = [i for i in cols if i != R]
            buckets = {}
            for k in range(n):
                buckets.setdefault(tuple(int(xs[k, i]) for i in other), []).append(k)
            for idxs in buckets.values():
                present_r = set(int(xs[k, R]) for k in idxs)
                for u in range(dims[R]):
                    if u in present_r:
                        continue
                    delta_sum = sum(p[k] * float(np.real(deltas[R][k][u, u])) for k in idxs)
                    by_r = {}
                    for k in idxs:
                        by_r.setdefault(int(xs[k, R]), []).append(k)
                    var_sum = 0.0
                    for r_idxs in by_r.values():
                        Pr = sum(p[k] for k in r_idxs)
                        Sr = sum(p[k] * taus[R][k][u] for k in r_idxs)
                        B2 = sum(p[k] * abs(taus[R][k][u]) ** 2 for k in r_idxs)
                        var_sum += B2 - abs(Sr) ** 2 / Pr
                    coef_th += c * (var_sum + delta_sum)
    z0, _ = classical_Z_Ing(p, xs)
    # Extract coefficient of (-eps^2 ln eps^2) via 2-point difference removing O(eps^2)!
    def eval_eps(eps):
        rhos = [[] for _ in range(4)]
        for R in range(4):
            d = dims[R]
            for k in range(n):
                r = int(xs[k, R])
                ket = np.zeros(d, dtype=np.complex128)
                ket[r] = 1.0
                tau = taus[R][k]
                Sig = np.outer(tau, tau.conj()) + deltas[R][k]
                alpha = float(np.real(np.trace(Sig)))
                rho = (1.0 - eps**2 * alpha) * np.outer(ket, ket.conj()) + eps * (
                    np.outer(ket, tau.conj()) + np.outer(tau, ket.conj())
                ) + eps**2 * Sig
                rhos[R].append(rho)
        return sep_Z_mixed(p, rhos) - z0

    e1, e2 = 1e-3, 1e-4
    f1, f2 = eval_eps(e1) / (e1**2), eval_eps(e2) / (e2**2)
    est = (f2 - f1) / math.log((e1 / e2) ** 2)
    err = abs(est - coef_th)
    assert coef_th >= -1e-12 and err < 1e-2, (name, coef_th, est, err)
    print(f"  PASS {name}: th={coef_th:+.6f}, num_diff({e1:.0e},{e2:.0e})={est:+.6f}, err={err:.2e}")


def exl40_data():
    exl_cols = [
        ["0000", "0101", "1010", "1212", "2121", "2323", "3232", "3333"],
        ["0210", "0321", "1100", "1332", "2001", "2233", "3012", "3123"],
        ["0011", "0120", "1002", "1230", "2103", "2331", "3213", "3322"],
        ["0010", "0121", "1000", "1232", "2101", "2333", "3212", "3323"],
        ["0001", "0100", "1012", "1210", "2123", "2321", "3233", "3332"],
    ]
    wts = [0.09524, 0.02494, 0.00160, 0.00161, 0.00161]
    xs, ps = [], []
    for col, w in zip(exl_cols, wts):
        for s in col:
            xs.append([int(ch) for ch in s])
            ps.append(w)
    return np.array(ps, dtype=np.float64), np.array(xs, dtype=np.int64)


def section6_thm6():
    print("[6] Theorem 6: Multi-register mixed O(eps) eps^2 ln(1/eps^2) perturbation no-go")
    # (a) Trace-of-Schur-complement finite-difference verification
    xs1 = np.array([[a, b, c, a ^ b ^ c] for a in range(2) for b in range(2) for c in range(2)])
    p1 = np.ones(8) / 8.0
    check_multireg_trace("D=A^B^C (split=2, mixed+complex)", p1, xs1, [3, 3, 3, 3], split=2)

    xs2 = np.vstack([xs1, xs1 + np.array([2, 2, 2, 0])])
    p2 = np.array([0.6 / 8] * 8 + [0.4 / 8] * 8)
    check_multireg_trace("2-comp XOR H(U|D)>0 (mixed+complex)", p2, xs2, [4, 4, 4, 3], split=1)

    # (b) Check PSD of Q_{R,r,u} on all (R, r, u) over structured Z=0, Ing>=0 distributions
    worst_eig = float("inf")
    n_checked = 0

    def check_all_Q(p, xs):
        nonlocal worst_eig, n_checked
        z, ing = classical_Z_Ing(p, xs)
        assert abs(z) < 1e-11 and ing >= -1e-11, (z, ing)
        for reg in range(4):
            vals = sorted(set(int(v) for v in xs[:, reg]))
            for bv in vals:
                for tv in vals + [-1]:
                    if tv == bv:
                        continue
                    act, Q = pert_mat_single(p, xs, reg, bv, tv)
                    if len(act) <= 1:
                        continue
                    lmin = float(np.linalg.eigvalsh(0.5 * (Q + Q.T))[0])
                    worst_eig = min(worst_eig, lmin)
                    n_checked += 1

    check_all_Q(p1, xs1)
    check_all_Q(p2, xs2)
    # 3 explicit edge-case laws covering Theorem 6 Subcases 1c, 2b, and 3a
    # (Ex1: Subcase 1c, w=0 Unif{0,1}^3 x {0}, w=1 (2,2,2,0))
    ex1_x = np.array([[a, b, c, 0] for a, b, c in itertools.product(range(2), repeat=3)] + [[2, 2, 2, 0]])
    ex1_p = np.array([0.5 / 8] * 8 + [0.5])
    check_all_Q(ex1_p, ex1_x)
    # (Ex2: Subcase 2b, w=0 Unif{0,1}^3 x {0}, w=1 (2,2,2,1))
    ex2_x = np.array([[a, b, c, 0] for a, b, c in itertools.product(range(2), repeat=3)] + [[2, 2, 2, 1]])
    ex2_p = np.array([0.5 / 8] * 8 + [0.5])
    check_all_Q(ex2_p, ex2_x)
    # (Ex3: Subcase 3a, D=(DA,DB) Unif{0,1}^2, A|DA ~ Unif{DA,DA+1}, B|DB ~ Unif{DB,DB+1}, C=0)
    ex3_x, ex3_p = [], []
    for da, db in itertools.product(range(2), repeat=2):
        for a in (da, da + 1):
            for b in (db, db + 1):
                ex3_x.append([a, b, 0, 2 * da + db])
                ex3_p.append(1.0 / 16.0)
    check_all_Q(np.array(ex3_p), np.array(ex3_x))
    # 50 random Z=0, Ing>=0 distributions with 1..3 components, shared D, and optional parity correlations
    for trial in range(50):
        nU = int(RNG.integers(1, 4))
        pu = RNG.dirichlet(np.ones(nU))
        rows, probs = [], []
        mode = trial % 3
        d_offset = 0
        for u in range(nU):
            if mode == 0:
                # Independent A,B,C,D given U, shared D alphabet across U (so H(U|D)>0)
                kA, kB, kC, kD = 2, 2, 2, 2
                qa = RNG.dirichlet(np.ones(kA))
                qb = RNG.dirichlet(np.ones(kB))
                qc = RNG.dirichlet(np.ones(kC))
                qd = RNG.dirichlet(np.ones(kD))
                for a, b, c, d in itertools.product(range(kA), range(kB), range(kC), range(kD)):
                    rows.append([d_offset + a, d_offset + b, d_offset + c, d])
                    probs.append(pu[u] * qa[a] * qb[b] * qc[c] * qd[d])
                d_offset += 2
            elif mode == 1:
                # Uniform A,B,C in {0,1} + D = A^B^C (shared D={0,1})
                for a, b, c in itertools.product(range(2), range(2), range(2)):
                    rows.append([d_offset + a, d_offset + b, d_offset + c, a ^ b ^ c])
                    probs.append(pu[u] / 8.0)
                d_offset += 2
            else:
                # A,B,C indep given U, D = (A_parity, D_noise)?? Wait: I(A:B|D)=0 holds if D = f(A) or f(B) (not both)!
                # Take A in {0,1,2}, B in {0,1}, C in {0,1}, D = A % 2 (shared D={0,1}), random product probs!
                qa = RNG.dirichlet(np.ones(3))
                qb = RNG.dirichlet(np.ones(2))
                qc = RNG.dirichlet(np.ones(2))
                for a, b, c in itertools.product(range(3), range(2), range(2)):
                    rows.append([3 * u + a, 2 * u + b, 2 * u + c, a % 2])
                    probs.append(pu[u] * qa[a] * qb[b] * qc[c])
        check_all_Q(np.array(probs), np.array(rows))
    assert worst_eig >= -1e-13
    print(f"  PASS: {n_checked} Q_{{R,r,u}} blocks across 55 Z=0,Ing>=0 laws (incl. H(U|D)>0, XOR, Ex1-Ex3): min_eig={worst_eig:+.2e}")

    # (c) Sharpness: on ExL40 perm (2,3,0,1) (Ing < 0), all 4 single-register L_i have negative eigenvalues!
    p_exl, xs_exl = exl40_data()
    xs_exl_p = xs_exl[:, [2, 3, 0, 1]]
    z_exl, ing_exl = classical_Z_Ing(p_exl, xs_exl_p)
    # Build full single-register fresh-direction block matrix L_i = block_diag_{r} Q_{i, r, -1}
    lmins = []
    for reg in range(4):
        best_r = float("inf")
        for bv in sorted(set(int(v) for v in xs_exl_p[:, reg])):
            act, Q = pert_mat_single(p_exl, xs_exl_p, reg, bv, -1)
            if len(act) > 1:
                best_r = min(best_eig := float(np.linalg.eigvalsh(0.5 * (Q + Q.T))[0]), best_r)
        lmins.append(best_r)
    # Also compute exact full-register fresh-ket L_i with shared basis (summing across bv doesn't couple,
    # Wait: in #77 triage-qi reported L_i eigenvalues [-0.046219, -0.075631, -0.013283, -0.026508] on ExL40:
    # check with target_val=0..3 existing vs fresh!)
    best_all = []
    for reg in range(4):
        best_r = float("inf")
        vals = sorted(set(int(v) for v in xs_exl_p[:, reg]))
        for bv in vals:
            for tv in vals + [-1]:
                if tv == bv:
                    continue
                act, Q = pert_mat_single(p_exl, xs_exl_p, reg, bv, tv)
                if len(act) > 1:
                    best_r = min(best_r, float(np.linalg.eigvalsh(0.5 * (Q + Q.T))[0]))
        best_all.append(best_r)
    assert all(v < 0 for v in lmins)
    print(f"  PASS sharpness ExL40 (2,3,0,1): Z={z_exl:.6f}, Ing={ing_exl:.6f}; fresh min_eig={[round(v, 6) for v in lmins]}; all (bv,tv) min_eig={[round(v, 6) for v in best_all]}")


def section7_literature_mp():
    print("[7] Literature validations (mpmath 50 dps)")
    # (a) Fanizza (arXiv:2612.06097) 6-branch 5-qubit Z_Q family
    xs_f = [
        (0, 1, 0, 0), (0, 0, 1, 0), (0, 1, 1, 0),
        (1, 1, 1, 0), (1, 1, 0, 1), (0, 1, 1, 1),
    ]
    p_f = [mp.mpf(w) / 7 for w in [2, 1, 1, 1, 1, 1]]
    t_f = [mp.mpf(t) for t in [1, 0, -2, 0, 2, 2]]

    def fanizza_ZQ(eps):
        tot = mp.mpf(0)
        for m, c in ZY_COEFFS.items():
            cols = [i for i in range(4) if (m >> i) & 1]
            buckets = {}
            for idx in range(6):
                key = tuple(xs_f[idx][col] for col in cols)
                buckets.setdefault(key, []).append(idx)
            sm = mp.mpf(0)
            for idxs in buckets.values():
                # 2x2 block M = sum p_i |v_i><v_i|
                m00 = m01 = m11 = mp.mpf(0)
                for idx in idxs:
                    if xs_f[idx][1] == 0:
                        a, b = mp.mpf(1), mp.mpf(0)
                    else:
                        nrm2 = 1 + eps * eps * t_f[idx] * t_f[idx]
                        a = eps * t_f[idx] / mp.sqrt(nrm2)
                        b = 1 / mp.sqrt(nrm2)
                    m00 += p_f[idx] * a * a
                    m01 += p_f[idx] * a * b
                    m11 += p_f[idx] * b * b
                tr = m00 + m11
                det = m00 * m11 - m01 * m01
                disc = mp.sqrt(max(mp.mpf(0), tr * tr - 4 * det))
                e1 = 0.5 * (tr + disc)
                e2 = 0.5 * (tr - disc)
                sm += vn_ent_mp([e1, e2])
            tot += c * sm
        return tot

    z0 = fanizza_ZQ(mp.mpf(0))
    assert abs(z0) < mp.mpf("1e-45")
    print(f"  Fanizza Z_Q(0) = {mp.nstr(z0, 6)}")
    for exp in [5, 6, 7]:
        eps = mp.mpf(10) ** (-exp)
        ze = fanizza_ZQ(eps)
        asym = (mp.mpf(1) / 21) * eps * eps * mp.log(eps * eps)
        ratio = ze / asym
        assert ze < 0
        print(f"  Fanizza eps=1e-{exp}: Z_Q={mp.nstr(ze, 8)}, asym={mp.nstr(asym, 8)}, ratio={mp.nstr(ratio, 6)}")

    # (b) Sun (arXiv:2612.03820) Remark 1: WLK 10-atom distribution
    wlk = [
        ((0, 0, 0, 0), 5), ((1, 0, 0, 0), 1), ((1, 0, 0, 1), 240), ((1, 1, 0, 0), 3),
        ((2, 0, 0, 0), 1), ((0, 1, 1, 0), 5), ((1, 1, 1, 0), 1), ((2, 0, 1, 0), 3),
        ((2, 1, 1, 0), 1), ((2, 1, 1, 2), 240),
    ]
    def cl_S_mp(mask):
        buckets = {}
        for x, w in wlk:
            key = tuple(x[i] for i in range(4) if (mask >> i) & 1)
            buckets[key] = buckets.get(key, 0) + w
        return vn_ent_mp([mp.mpf(v) / 500 for v in buckets.values()])

    z_wlk = sum(c * cl_S_mp(m) for m, c in ZY_COEFFS.items())
    z_dual = sum(c * cl_S_mp(15 ^ m) for m, c in ZY_COEFFS.items())
    num = mp.mpf(3) ** 6 * mp.mpf(5) ** 1430 * mp.mpf(7) ** 28 * mp.mpf(241) ** 482
    den = mp.mpf(2) ** 402 * mp.mpf(13) ** 494 * mp.mpf(19) ** 494 * mp.mpf(61) ** 488
    z_exact = mp.log(num / den) / 500
    diff = abs(z_dual - z_exact)
    assert z_wlk > 0 and z_dual < 0 and diff < mp.mpf("1e-45")
    print(f"  PASS Sun/WLK: Z_cl={mp.nstr(z_wlk, 12)}, Z_dual={mp.nstr(z_dual, 12)}, exact_diff={mp.nstr(diff, 3)}")


def solve_entropy_lp(n_parties, ssa=True, mo=False, wmo=False, pure=False,
                     cl_mo_parties=None, sep_k=None, copy_constraints=None):
    """Minimize Z (on parties 0..3) subject to linear entropy cone constraints, normalized by sum S(i)=1."""
    cl_mo_parties = cl_mo_parties or []
    full = (1 << n_parties) - 1
    n_vars = 1 << n_parties
    # Variables: h[m] for m=0..2^n-1
    A_eq, b_eq = [], []
    # h[0] = 0
    row = np.zeros(n_vars); row[0] = 1.0; A_eq.append(row); b_eq.append(0.0)
    # Normalize sum_{i=0..3} h[1<<i] = 1.0
    row = np.zeros(n_vars)
    for i in range(4):
        row[1 << i] = 1.0
    A_eq.append(row); b_eq.append(1.0)
    if pure:
        row = np.zeros(n_vars); row[full] = 1.0; A_eq.append(row); b_eq.append(0.0)
        for m in range(1, n_vars):
            comp = full ^ m
            if m < comp:
                row = np.zeros(n_vars); row[m] = 1.0; row[comp] = -1.0
                A_eq.append(row); b_eq.append(0.0)
    if copy_constraints:
        for src, dst in copy_constraints:
            A_eq.append(src); b_eq.append(dst)

    A_ub, b_ub = [], []
    # Elemental SSA: I(i:j | K) >= 0 for i < j, K disjoint from {i, j}
    if ssa:
        for i in range(n_parties):
            for j in range(i + 1, n_parties):
                rem = [t for t in range(n_parties) if t != i and t != j]
                for r in range(len(rem) + 1):
                    for Ktup in itertools.combinations(rem, r):
                        K = sum(1 << t for t in Ktup)
                        row = np.zeros(n_vars)
                        row[(1 << i) | K] -= 1.0
                        row[(1 << j) | K] -= 1.0
                        if K:
                            row[K] += 1.0
                        row[(1 << i) | (1 << j) | K] += 1.0
                        A_ub.append(row); b_ub.append(0.0)
    if mo:
        for i in range(n_parties):
            row = np.zeros(n_vars)
            row[full] -= 1.0
            row[full ^ (1 << i)] += 1.0
            A_ub.append(row); b_ub.append(0.0)
    elif wmo:
        # Elemental WMO: S(i|K) + S(i|L) >= 0, i.e., S(iK)+S(iL)-S(K)-S(L) >= 0 for disjoint K, L, {i}
        for i in range(n_parties):
            others = [t for t in range(n_parties) if t != i]
            # Partition subset into K and L = full\{i}\K is sufficient by SSA (elemental WMO)
            for m in range(1 << len(others)):
                K = sum(1 << others[idx] for idx in range(len(others)) if (m >> idx) & 1)
                L = (full ^ (1 << i)) ^ K
                if K > L:
                    continue
                row = np.zeros(n_vars)
                row[(1 << i) | K] -= 1.0
                row[(1 << i) | L] -= 1.0
                if K:
                    row[K] += 1.0
                if L:
                    row[L] += 1.0
                A_ub.append(row); b_ub.append(0.0)
    for i in cl_mo_parties:
        # H(i | rest) >= 0 => S(i | K) >= 0 for all K not containing i (by SSA, K = full\{i} suffices!)
        row = np.zeros(n_vars)
        row[full] -= 1.0
        row[full ^ (1 << i)] += 1.0
        A_ub.append(row); b_ub.append(0.0)
    if sep_k is not None:
        # K = sep_k is a classical conditioning party with S(i | K) >= 0 for all i != K
        for i in range(n_parties):
            if i == sep_k:
                continue
            row = np.zeros(n_vars)
            row[(1 << i) | (1 << sep_k)] -= 1.0
            row[1 << sep_k] += 1.0
            A_ub.append(row); b_ub.append(0.0)
        # Also I(A:B:C:D|K) = 0 -> mutual independence given K: S(S|K) = sum_{i in S} S(i|K) for S subset {0,1,2,3}
        for m in range(1, 16):
            if m & (m - 1):
                row = np.zeros(n_vars)
                row[m | (1 << sep_k)] = 1.0
                row[1 << sep_k] -= 1.0
                for i in range(4):
                    if (m >> i) & 1:
                        row[(1 << i) | (1 << sep_k)] -= 1.0
                        row[1 << sep_k] += 1.0
                A_eq.append(row); b_eq.append(0.0)

    c_obj = np.zeros(n_vars)
    for m, cf in ZY_COEFFS.items():
        c_obj[m] = float(cf)
    # Use bounds (0, None) since MO/WMO+SSA => h >= 0
    res = linprog(c_obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                  bounds=[(0.0, None)] * n_vars, method="highs")
    assert res.success, res.message
    return float(res.fun)


def make_copy_eqs(n_vars, base_mask, src_bit, dst_bit):
    """Enforce S(T | dst) = S(T | src) -> actually S(T cup {dst}) = S(T cup {src}) for all T subseteq base_mask,
    and I(dst : rest | base_mask) = 0."""
    eqs = []
    bits = [i for i in range(5) if (base_mask >> i) & 1]
    for r in range(len(bits) + 1):
        for kt in itertools.combinations(bits, r):
            T = sum(1 << i for i in kt)
            row = np.zeros(n_vars)
            row[T | (1 << dst_bit)] = 1.0
            row[T | (1 << src_bit)] = -1.0
            eqs.append((row, 0.0))
    # I(dst : rest | base_mask) = 0, where rest = (1<<n)-1 ^ base_mask ^ (1<<dst_bit)
    rest = 0b1111 ^ base_mask
    row = np.zeros(n_vars)
    row[base_mask | (1 << dst_bit)] = 1.0
    row[base_mask | rest] = 1.0
    row[base_mask] = -1.0
    row[base_mask | rest | (1 << dst_bit)] = -1.0
    eqs.append((row, 0.0))
    return eqs


def section8_lps():
    print("[8] LP outer-bound sanity checks (scipy HiGHS, norm sum S(i)=1)")
    v_sh4 = solve_entropy_lp(4, ssa=True, mo=True)
    v_vn4 = solve_entropy_lp(4, ssa=True, wmo=True)
    v_pure4 = solve_entropy_lp(4, ssa=True, pure=True)
    v_sepk = solve_entropy_lp(5, ssa=True, mo=True, sep_k=4)
    v_2c_cd = solve_entropy_lp(4, ssa=True, wmo=True, cl_mo_parties=[2, 3])
    v_2c_ad = solve_entropy_lp(4, ssa=True, wmo=True, cl_mo_parties=[0, 3])
    v_1c_c = solve_entropy_lp(4, ssa=True, wmo=True, cl_mo_parties=[2])
    v_copy_ab = solve_entropy_lp(5, ssa=True, wmo=True, cl_mo_parties=[0, 1],
                                 copy_constraints=make_copy_eqs(32, A | B, 2, 4))
    v_copy_ac = solve_entropy_lp(5, ssa=True, wmo=True, cl_mo_parties=[0, 2],
                                 copy_constraints=make_copy_eqs(32, A | C, 1, 4))
    print(f"  Shannon-4 (SSA+MO):       {v_sh4:+.6f}")
    print(f"  Mixed-4 (SSA+WMO):        {v_vn4:+.6f}")
    print(f"  Pure-4 (SSA+comp sym):    {v_pure4:+.6f}")
    print(f"  Sep-K (5p SSA+MO):        {v_sepk:+.6f}")
    print(f"  2c(CD) (SSA+WMO+clMO):    {v_2c_cd:+.6f}")
    print(f"  2c(AD) (SSA+WMO+clMO):    {v_2c_ad:+.6f}")
    print(f"  1c(C)  (SSA+WMO+clMO):    {v_1c_c:+.6f}")
    print(f"  2c(AB)+Copy(C|AB) (5p):   {v_copy_ab:+.6f}")
    print(f"  2c(AC)+Copy(B|AC) (5p):   {v_copy_ac:+.6f}")
    assert abs(v_sh4 + 1.0 / 8.0) < 1e-9 and abs(v_vn4 + 1.0 / 5.0) < 1e-9 and abs(v_pure4) < 1e-9
    assert abs(v_sepk + 1.0 / 8.0) < 1e-9 and abs(v_2c_cd + 1.0 / 7.0) < 1e-9 and abs(v_2c_ad + 2.0 / 13.0) < 1e-9
    assert abs(v_1c_c + 1.0 / 6.0) < 1e-9 and abs(v_copy_ab) < 1e-9 and abs(v_copy_ac) < 1e-9
    print("  PASS: all 9 LP bounds match exact rationals (-1/8, -1/5, 0, -1/8, -1/7, -2/13, -1/6, 0, 0)")


def perm_compose(p, q):
    return tuple(p[q[i]] for i in range(len(p)))


def gen_subgroup(gens, n=5):
    id_p = tuple(range(n))
    G = {id_p}
    queue = [id_p]
    while queue:
        cur = queue.pop()
        for g in gens:
            nxt = perm_compose(cur, g)
            if nxt not in G:
                G.add(nxt)
                queue.append(nxt)
    return G


def cycle_to_perm(cycles, n=5):
    p = list(range(n))
    for cyc in cycles:
        for i in range(len(cyc)):
            p[cyc[i] - 1] = cyc[(i + 1) % len(cyc)] - 1
    return tuple(p)


def section9_benchmarks():
    print("[9] Classical Z/|Ing| benchmarks (natural logs)")
    # (a) Matúš-Csirmaz Ex:4at (arXiv:1310.5957): X_C, X_D in {0,1} exchangeable, P(00)=p, P(01)=P(10)=0.5-p, P(11)=p
    # X_A = min(X_C, X_D), X_B = max(X_C, X_D) -> Ing(A,B;C,D) < 0!
    xs_4 = np.array([[0, 0, 0, 0], [0, 1, 0, 1], [0, 1, 1, 0], [1, 1, 1, 1]])
    for label, pv in [("Ex:4at p=0.350457", 0.350457), ("Ex:4at p=1/3", 1.0 / 3.0)]:
        p4 = np.array([pv, 0.5 - pv, 0.5 - pv, pv])
        z, ing = classical_Z_Ing(p4, xs_4)
        s_all = classical_S(p4, xs_4, 15)
        assert z > 0 and ing < 0
        print(f"  {label:24s}: Z={z:.6f}, Ing={ing:.6f}, Ing/S={ing/s_all:.6f}, Z/|Ing|={z/(-ing):.6f}")

    # (b) Matúš-Csirmaz Ex:L 40-atom (arXiv:1310.5957) in perm (2,3,0,1)
    p_exl, xs_exl = exl40_data()
    xs_exl_p = xs_exl[:, [2, 3, 0, 1]]
    z, ing = classical_Z_Ing(p_exl, xs_exl_p)
    assert z > 0 and ing < 0
    print(f"  {'Ex:L 40-atom (2,3,0,1)':24s}: Z={z:.6f}, Ing={ing:.6f}, Z/|Ing|={z/(-ing):.6f}")

    # (c) Ex:L 24-atom (s=t=0), optimize (p,q,r) with p+q+r=1/8
    exl_cols_3 = [
        ["0000", "0101", "1010", "1212", "2121", "2323", "3232", "3333"],
        ["0210", "0321", "1100", "1332", "2001", "2233", "3012", "3123"],
        ["0011", "0120", "1002", "1230", "2103", "2331", "3213", "3322"],
    ]
    xs_24 = np.array([[int(ch) for ch in s] for col in exl_cols_3 for s in col])[:, [2, 3, 0, 1]]
    def obj_24(th):
        w = np.exp(np.array([th[0], th[1], 0.0]))
        w /= w.sum()
        p24 = np.repeat(w / 8.0, 8)
        zz, ii = classical_Z_Ing(p24, xs_24)
        return zz / (-ii) if ii < -1e-9 else 10.0
    res24 = minimize(obj_24, [math.log(0.77 / 0.012), math.log(0.22 / 0.012)], method="Nelder-Mead",
                     options={"xatol": 1e-10, "fatol": 1e-12})
    w24 = np.exp([res24.x[0], res24.x[1], 0.0]); w24 /= w24.sum()
    z24, i24 = classical_Z_Ing(np.repeat(w24 / 8.0, 8), xs_24)
    assert z24 > 0 and i24 < 0
    print(f"  {'Ex:L 24-atom (s=t=0)':24s}: Z={z24:.6f}, Ing={i24:.6f}, Z/|Ing|={z24/(-i24):.6f}, 8(p,q,r)=({w24[0]:.5f},{w24[1]:.5f},{w24[2]:.5f})")

    # (d) Mao-Hassibi (arXiv:0910.1335) S_5 subgroup quadruple
    # (G3, G4; G1, G2) gives Ing < 0 (check both orderings!)
    G1 = gen_subgroup([cycle_to_perm([(3, 4, 5)]), cycle_to_perm([(1, 2), (4, 5)])])
    G2 = gen_subgroup([cycle_to_perm([(1, 2, 3, 4, 5)]), cycle_to_perm([(1, 4, 3, 5)])])
    G3 = gen_subgroup([cycle_to_perm([(2, 3)]), cycle_to_perm([(1, 3, 4, 2)])])
    G4 = gen_subgroup([cycle_to_perm([(2, 4)]), cycle_to_perm([(1, 2, 5, 4)])])
    assert (len(G1), len(G2), len(G3), len(G4)) == (6, 20, 8, 8)
    G_all = sorted(gen_subgroup([cycle_to_perm([(1, 2)]), cycle_to_perm([(1, 2, 3, 4, 5)])]))
    assert len(G_all) == 120
    # Coset random variables X_i = g G_i for uniform g in S_5; Ing(G3,G4;G1,G2) or Ing(G1,G2;G3,G4)?
    # Check standard group entropy H(S) = ln(|S_5| / |bigcap_{i in S} G_i|)
    groups = [G1, G2, G3, G4]
    S_mh = {}
    for m in range(1, 16):
        inter = set(G_all)
        for i in range(4):
            if (m >> i) & 1:
                inter &= groups[i]
        S_mh[m] = math.log(120.0 / len(inter))
    z_mh = eval_linear(S_mh, ZY_COEFFS)
    ing_mh = eval_linear(S_mh, ING_COEFFS)
    print(f"  {'Mao-Hassibi S5 (12;34)':24s}: Z={z_mh:.6f}, Ing={ing_mh:.6f}, Z/|Ing|={z_mh/(-ing_mh):.6f}")
    # Also check (G3,G4;G1,G2)
    groups2 = [G3, G4, G1, G2]
    S_mh2 = {}
    for m in range(1, 16):
        inter = set(G_all)
        for i in range(4):
            if (m >> i) & 1:
                inter &= groups2[i]
        S_mh2[m] = math.log(120.0 / len(inter))
    z_mh2 = eval_linear(S_mh2, ZY_COEFFS)
    ing_mh2 = eval_linear(S_mh2, ING_COEFFS)
    print(f"  {'Mao-Hassibi S5 (34;12)':24s}: Z={z_mh2:.6f}, Ing={ing_mh2:.6f}")

    # (e) Symmetric 6-atom (2,3,2,3) at (p,r,q)=(0.38,0.48,0.14) and optimized
    xs_6 = np.array([[0, 0, 0, 0], [1, 1, 1, 1], [0, 2, 0, 2], [1, 2, 1, 2], [0, 2, 1, 0], [1, 2, 0, 1]])
    p_6 = np.array([0.19, 0.19, 0.24, 0.24, 0.07, 0.07])
    z6, i6 = classical_Z_Ing(p_6, xs_6)
    print(f"  {'6-atom (0.38,0.48,0.14)':24s}: Z={z6:.6f}, Ing={i6:.6f}, Z/|Ing|={z6/(-i6):.6f}")
    def obj_sym(xs_s, th):
        w = np.exp(np.append(th, 0.0)); w /= w.sum()
        pp = np.repeat(w / 2.0, 2)
        zz, ii = classical_Z_Ing(pp, xs_s)
        return zz / (-ii) if ii < -1e-9 else 10.0
    res6 = minimize(lambda th: obj_sym(xs_6, th), [math.log(0.38 / 0.14), math.log(0.48 / 0.14)], method="Nelder-Mead",
                    options={"xatol": 1e-10, "fatol": 1e-12})
    w6 = np.exp(np.append(res6.x, 0.0)); w6 /= w6.sum()
    z6o, i6o = classical_Z_Ing(np.repeat(w6 / 2.0, 2), xs_6)
    print(f"  {'6-atom (opt)':24s}: Z={z6o:.6f}, Ing={i6o:.6f}, Z/|Ing|={z6o/(-i6o):.6f}, w=({w6[0]:.5f},{w6[1]:.5f},{w6[2]:.5f})")

    # (f) Symmetric 10-atom (2,3,2,3) optimized over its 5 symmetric pair weights
    xs_10 = np.array([
        [0, 2, 0, 2], [1, 2, 1, 2], [0, 0, 0, 0], [1, 1, 1, 1],
        [0, 2, 1, 0], [1, 2, 0, 1], [0, 0, 1, 0], [1, 1, 0, 1],
        [0, 1, 1, 0], [1, 0, 0, 1],
    ])
    init10 = np.array([0.22955, 0.18715, 0.07586, 0.00278, 0.00237])
    res10 = minimize(lambda th: obj_sym(xs_10, th), np.log(init10[:-1] / init10[-1]), method="Nelder-Mead",
                     options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 5000})
    w10 = np.exp(np.append(res10.x, 0.0)); w10 /= w10.sum()
    z10, i10 = classical_Z_Ing(np.repeat(w10 / 2.0, 2), xs_10)
    print(f"  {'10-atom (2,3,2,3) opt':24s}: Z={z10:.6f}, Ing={i10:.6f}, Z/|Ing|={z10/(-i10):.6f}")

    # (g) 16-atom (2,3,2,4) b4 (normalized from rounded 8-decimal weights)
    b4 = [
        ([0, 0, 0, 0], 0.18701269), ([0, 0, 0, 3], 0.00088444), ([0, 0, 1, 0], 0.00284462), ([0, 1, 0, 1], 0.22843881),
        ([0, 1, 1, 0], 0.07525553), ([0, 2, 0, 3], 0.00057467), ([0, 2, 1, 0], 0.00303904), ([1, 0, 0, 3], 0.00301445),
        ([1, 0, 1, 0], 0.00049669), ([1, 1, 0, 2], 0.07609259), ([1, 1, 1, 0], 0.00044770), ([1, 1, 1, 1], 0.22899845),
        ([1, 2, 0, 2], 0.00309408), ([1, 2, 1, 0], 0.00002502), ([1, 2, 1, 2], 0.18111579), ([1, 2, 1, 3], 0.00866509),
    ]
    xs_b4 = np.array([x for x, _ in b4])
    p_b4 = np.array([w for _, w in b4]); p_b4 /= p_b4.sum()
    zb4, ib4 = classical_Z_Ing(p_b4, xs_b4)
    print(f"  {'b4 16-atom (2,3,2,4)':24s}: Z={zb4:.8f}, Ing={ib4:.8f}, Z/|Ing|={zb4/(-ib4):.8f}")
    assert z6 > 0 and z10 > 0 and zb4 > 0 and i6 < 0 and i10 < 0 and ib4 < 0
    print("  PASS: all classical benchmarks verified")


if __name__ == "__main__":
    section1_definitions()
    section2_thm1()
    section3_thm2_cor3()
    section4_thm4()
    section5_thm5()
    section6_thm6()
    section7_literature_mp()
    section8_lps()
    section9_benchmarks()
    print("\nALL CHECKS PASSED.")
