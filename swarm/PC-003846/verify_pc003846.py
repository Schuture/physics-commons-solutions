"""Self-contained verification script for PC-003846 partial solution.

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-003846/verify_pc003846.py

Writes structured summary to submission/PC-003846/verification_data.json.
"""

from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp


def perm_ops(k: int):
    sk = list(itertools.permutations(range(k)))
    idx = {p: i for i, p in enumerate(sk)}

    def mul(p, q):
        return tuple(p[q[i]] for i in range(k))

    def inv(p):
        r = [0] * k
        for i, x in enumerate(p):
            r[x] = i
        return tuple(r)

    def nc(p):
        seen = [False] * k
        c = 0
        for i in range(k):
            if not seen[i]:
                c += 1
                j = i
                while not seen[j]:
                    seen[j] = True
                    j = p[j]
        return c

    def ct(p):
        seen = [False] * k
        cy = []
        for i in range(k):
            if not seen[i]:
                length = 0
                j = i
                while not seen[j]:
                    seen[j] = True
                    j = p[j]
                    length += 1
                cy.append(length)
        return tuple(sorted(cy, reverse=True))

    return sk, idx, mul, inv, nc, ct


def fk(k: int, x: float) -> float:
    out = 1.0
    for j in range(1, k):
        out *= 1.0 + j / x
    return out


def sqrt_inv_spd(mat: np.ndarray) -> np.ndarray:
    ev, ec = np.linalg.eigh(mat)
    assert np.all(ev > 0), f"Matrix not SPD: min eig = {ev.min()}"
    return (ec / np.sqrt(ev)) @ ec.T


def sqrt_spd(mat: np.ndarray) -> np.ndarray:
    ev, ec = np.linalg.eigh(mat)
    assert np.all(ev > 0), f"Matrix not SPD: min eig = {ev.min()}"
    return (ec * np.sqrt(ev)) @ ec.T


def build_O_and_dist(q: int, k: int):
    sk, idx, mul, inv, nc, ct = perm_ops(k)
    n_s = len(sk)
    nc_arr = np.array([nc(p) for p in sk], dtype=np.int64)
    inv_arr = [inv(p) for p in sk]
    g_exp = np.empty((n_s, n_s), dtype=np.float64)
    dist = np.empty((n_s, n_s), dtype=np.float64)
    for i, a in enumerate(sk):
        ia = inv_arr[i]
        for j, s in enumerate(sk):
            c = nc_arr[idx[mul(ia, s)]]
            g_exp[i, j] = c
            dist[i, j] = k - c
    g_q2 = float(q * q) ** g_exp
    ev, ec = np.linalg.eigh(g_q2)
    tol = ev.max() * 1e-12
    pos = ev > tol
    w_q2 = (ec[:, pos] / ev[pos]) @ ec[:, pos].T
    v_mat = np.empty((n_s * n_s, n_s), dtype=np.float64)
    for i, s in enumerate(sk):
        for j, t in enumerate(sk):
            row = i * n_s + j
            for ri in range(n_s):
                ir = inv_arr[ri]
                v_mat[row, ri] = float(q) ** (
                    nc_arr[idx[mul(ir, s)]] + nc_arr[idx[mul(ir, t)]]
                )
    o_mat = (v_mat @ w_q2 @ v_mat.T) / (float(q) ** (2 * k))
    return sk, idx, mul, inv, nc, ct, o_mat, dist, int(pos.sum()), w_q2, v_mat


def check_lemma1():
    print("=== 1. Lemma 1: Choi-state formula and strict gap lambda_k(tau) < 1/(q^2+1) ===")
    # Symbolic formula for lambda_3((123))
    q = sp.Symbol("q", positive=True)
    x = sp.Symbol("x", positive=True)  # x = q^2
    sk3, _, mul3, inv3, nc3, _ = perm_ops(3)
    g3 = sp.Matrix([[q ** (2 * nc3(mul3(inv3(p), s))) for s in sk3] for p in sk3])
    w3 = g3.inv()
    tau = (1, 2, 0)
    tv3 = sp.Matrix([q ** (nc3(inv3(s)) + nc3(mul3(tau, inv3(s)))) for s in sk3])
    lam3_expr = sp.factor((tv3.T * w3 * tv3)[0] / q**6)
    lam3_x = sp.simplify(lam3_expr.subs(q, sp.sqrt(x)))
    diff_1 = sp.factor(1 / (x + 1) - lam3_x)
    num_1, den_1 = sp.fraction(diff_1)
    # Verify num_1 = x^4 - 5x^3 + 3x^2 + 6x - 2 > 0 for all x >= 4
    expected_num = x**4 - 5 * x**3 + 3 * x**2 + 6 * x - 2
    assert sp.simplify(num_1 - expected_num) == 0, f"Unexpected num: {num_1}"
    assert int(expected_num.subs(x, 4)) == 6
    assert sp.simplify(expected_num - (x**3 * (x - 5) + 3 * x**2 + 6 * x - 2)) == 0
    print(f"  lambda_3((123)) = {lam3_expr}")
    assert int(expected_num.subs(x, 5)) == 103
    print(f"  1/(x+1) - lambda_3((123)) = {diff_1}  (num(4) = 6; for x>=5, x^3(x-5)+3x^2+6x-2 >= 103 > 0)")

    # Exact rational lambda_4 values for k=4, q=2,3
    sk4, _, mul4, inv4, nc4, _ = perm_ops(4)
    from sympy import QQ
    from sympy.polys.matrices import DomainMatrix

    exact_lam4 = {}
    for qv in [2, 3]:
        m4 = DomainMatrix(
            [[QQ(int((qv * qv) ** nc4(mul4(inv4(p), s)))) for s in sk4] for p in sk4],
            (24, 24),
            QQ,
        )
        w4 = m4.inv()
        exact_lam4[str(qv)] = {}
        for cname, rep in [("(2, 2)", (1, 0, 3, 2)), ("(4,)", (1, 2, 3, 0))]:
            tv = DomainMatrix(
                [[QQ(int(qv ** (nc4(inv4(s)) + nc4(mul4(rep, inv4(s))))))] for s in sk4],
                (24, 1),
                QQ,
            )
            val = (tv.transpose() * w4 * tv)[0, 0].element / QQ(qv**8)
            exact_lam4[str(qv)][cname] = f"{val.numerator}/{val.denominator}"
            assert float(val) < 1.0 / (qv * qv + 1)
    print(f"  exact lambda_4: {exact_lam4}")

    # Numerical check across k=2..6, q=2,3,4 (k=6 for q=2,3)
    table = {}
    lam3_prev = {}
    for k, qs in [(2, [2, 3, 4]), (3, [2, 3, 4]), (4, [2, 3, 4]), (5, [2, 3, 4]), (6, [2, 3])]:
        sk, idx, mul, inv, nc, ct = perm_ops(k)
        n_s = len(sk)
        nc_arr = np.array([nc(p) for p in sk], dtype=np.int64)
        inv_arr = [inv(p) for p in sk]
        g_exp = np.empty((n_s, n_s), dtype=np.float64)
        for i, p in enumerate(sk):
            ip = inv_arr[i]
            for j, s in enumerate(sk):
                g_exp[i, j] = nc_arr[idx[mul(ip, s)]]
        reps = {}
        for p in sk:
            c = ct(p)
            if c not in reps:
                reps[c] = p
        for qv in qs:
            g_q2 = float(qv * qv) ** g_exp
            ev, ec = np.linalg.eigh(g_q2)
            pos = ev > ev.max() * 1e-12
            w_q2 = (ec[:, pos] / ev[pos]) @ ec[:, pos].T
            vals = {}
            tr_c = (2,) + (1,) * (k - 2)
            id_c = (1,) * k
            for c, rep in sorted(reps.items(), key=lambda kv: (-nc(kv[1]), kv[0])):
                tv = np.array(
                    [
                        float(qv) ** (nc_arr[idx[inv_arr[j]]] + nc_arr[idx[mul(rep, inv_arr[j])]])
                        for j in range(n_s)
                    ],
                    dtype=np.float64,
                )
                lam = float((tv @ w_q2 @ tv) / (float(qv) ** (2 * k)))
                vals[str(c)] = lam
                if c == id_c:
                    assert abs(lam - 1.0) < 1e-10
                elif c == tr_c:
                    assert abs(lam - 2.0 / (qv * qv + 1)) < 1e-10
                else:
                    assert 0.0 < lam < 1.0 / (qv * qv + 1) - 1e-5, (k, qv, c, lam)
            if k == 3:
                lam3_prev[qv] = vals["(3,)"]
            elif k >= 4:
                c3 = str((3,) + (1,) * (k - 3))
                assert abs(vals[c3] - lam3_prev[qv]) < 1e-10
            table[f"k={k},q={qv}"] = {
                "rank": int(pos.sum()),
                "dim": n_s,
                "values": {ck: round(cv, 10) for ck, cv in vals.items()},
                "max_non_tr": round(
                    max(cv for ck, cv in vals.items() if ck not in (str(id_c), str(tr_c)))
                    if k >= 3
                    else 0.0,
                    10,
                ),
            }
            if k >= 3:
                assert abs(table[f"k={k},q={qv}"]["max_non_tr"] - lam3_prev[qv]) < 1e-9
    print(f"  Verified {len(table)} (k, q) tables: max non-transposition == lambda_3((123)) < 1/(q^2+1) in every case.")

    # Haar Monte Carlo check of the Choi-state identity
    rng = np.random.default_rng(20261225)

    def haar_u(d: int) -> np.ndarray:
        z = (rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))) / math.sqrt(2.0)
        qm, rm = np.linalg.qr(z)
        ph = np.diag(rm) / np.abs(np.diag(rm))
        return qm * ph

    mc_checks = {}
    for qv, n_samp in [(2, 4000), (3, 1500)]:
        arr2, arr3, arr22, arr4 = np.empty(n_samp), np.empty(n_samp), np.empty(n_samp), np.empty(n_samp)
        for s in range(n_samp):
            u = haar_u(qv * qv).reshape(qv, qv, qv, qv)  # (a, j, b, i)
            m = u.transpose(3, 1, 0, 2).reshape(qv * qv, qv * qv) / qv
            ev = np.maximum(np.linalg.eigvalsh(m @ m.conj().T), 0.0)
            t2 = float(np.sum(ev**2))
            arr2[s] = t2
            arr3[s] = float(np.sum(ev**3))
            arr22[s] = t2 * t2
            arr4[s] = float(np.sum(ev**4))
        assert np.all(arr22 <= arr3 + 1e-12)
        ex = table[f"k=4,q={qv}"]["values"]
        row = {
            "N": n_samp,
            "Tr_rho2": {"mc": float(arr2.mean()), "se": float(arr2.std(ddof=1) / math.sqrt(n_samp)), "exact": ex["(2, 1, 1)"]},
            "Tr_rho3": {"mc": float(arr3.mean()), "se": float(arr3.std(ddof=1) / math.sqrt(n_samp)), "exact": ex["(3, 1)"]},
            "Tr_rho2_sq": {"mc": float(arr22.mean()), "se": float(arr22.std(ddof=1) / math.sqrt(n_samp)), "exact": ex["(2, 2)"]},
            "Tr_rho4": {"mc": float(arr4.mean()), "se": float(arr4.std(ddof=1) / math.sqrt(n_samp)), "exact": ex["(4,)"]},
        }
        for name, item in row.items():
            if name == "N":
                continue
            z = abs(item["mc"] - item["exact"]) / item["se"]
            assert z < 4.0, f"MC mismatch q={qv} {name}: z={z}"
        mc_checks[f"q={qv}"] = row
        print(f"  Choi MC q={qv} (N={n_samp}): all 4 moments agree with exact Weingarten (<4 SE).")

    return {
        "lambda3_expr": str(lam3_expr),
        "diff_from_1_over_q2p1": str(diff_1),
        "exact_lambda4": exact_lam4,
        "tables": table,
        "choi_mc": mc_checks,
    }


def check_lemma2_and_theorem1():
    print("\n=== 2. Lemma 2 & Theorem 1: explicit bounds & H_C checks ===")
    rows = []
    for qv, kv in [(2, 3), (3, 3), (4, 3), (2, 4), (3, 4), (2, 5)]:
        g = 1.0 / (qv * qv + 1)
        t_size = kv * (kv - 1) // 2
        kf = math.factorial(kv)
        t0 = math.ceil(math.log(8 * kf / t_size) / math.log(7.0 / 5.0))
        eps0 = 0.5 * t_size * ((2 * g) ** (t0 - 1))
        eta_req = min(g * t_size / (24 * kf), eps0 / (kf * (2 * t0 + 1)))
        delta_req = eta_req / 3.0
        m_min = 2
        while fk(kv, float(qv ** (m_min - 1))) ** 2 - 1.0 > delta_req:
            m_min += 1
        rows.append(
            {
                "q": qv,
                "k": kv,
                "t0": t0,
                "eps0": eps0,
                "eta_req": eta_req,
                "delta_req": delta_req,
                "m_min": m_min,
            }
        )
        print(f"  (q={qv}, k={kv}): t0={t0}, eps0={eps0:.3e}, eta_req={eta_req:.3e}, m_min={m_min}")

    # Verify Lemma 2 bound ||H_12 - D_12||_op <= 2*delta/(1-delta) & Theorem 1 spectral assertions
    # on balanced AND extreme unbalanced (d1, d2)!
    lem2_checks = []
    for qv, kv in [(2, 3), (3, 3), (2, 4)]:
        sk, idx, mul, inv, nc, ct, o_mat, dist, _, _, _ = build_O_and_dist(qv, kv)
        n_s = len(sk)
        assert np.max(np.abs(o_mat)) <= 1.0 + 1e-12
        d_diag = np.diag(np.diag(o_mat))
        # Test small d and exact m_min (both balanced and unbalanced d2 = 64 * d1)
        m_min = next(r["m_min"] for r in rows if r["q"] == qv and r["k"] == kv)
        test_pairs = [(qv * 4, qv * 4), (qv * 4, qv * 64), (qv * 16, qv * 16)]
        if (qv, kv) in [(2, 3), (3, 3), (2, 4)]:
            test_pairs.append((qv**m_min, qv**m_min))
            test_pairs.append((qv**m_min, qv ** (m_min + 5)))
        for d1, d2 in test_pairs:
            d1f, d2f = float(d1), float(d2)
            gamma = fk(kv, d1f) * fk(kv, d2f) - 1.0
            delta = fk(kv, d1f / qv) * fk(kv, d2f / qv) - 1.0
            g1 = d1f ** (-dist)
            g2 = d2f ** (-dist)
            g12 = np.kron(g1, g2)
            m12 = o_mat * np.kron((d1f / qv) ** (-dist), (d2f / qv) ** (-dist))
            g12_ih = np.kron(sqrt_inv_spd(g1), sqrt_inv_spd(g2))
            h12 = g12_ih @ m12 @ g12_ih
            g_err = float(np.linalg.norm(g12 - np.eye(n_s * n_s), ord=2))
            m_err = float(np.linalg.norm(m12 - d_diag, ord=2))
            h_err = float(np.linalg.norm(h12 - d_diag, ord=2))
            assert g_err <= gamma + 1e-12
            assert m_err <= delta + 1e-12
            if delta < 1.0:
                bnd = 2.0 * delta / (1.0 - delta)
                assert h_err <= bnd + 1e-12
            # If d1 >= q**m_min, verify EVERY single inequality of Theorem 1 on H_C!
            if d1 >= qv**m_min:
                cl_names = sorted(set(ct(p) for p in sk), key=lambda c: (kv - len(c), c))
                cl_map = {c: i for i, c in enumerate(cl_names)}
                p_k = len(cl_names)
                q_iso = np.zeros((n_s * n_s, p_k))
                cl_sizes = []
                for ci, cname in enumerate(cl_names):
                    pairs = [(i, j) for i in range(n_s) for j in range(n_s) if ct(mul(inv(sk[i]), sk[j])) == cname]
                    cl_sizes.append(len(pairs) // n_s)
                    for i, j in pairs:
                        q_iso[i * n_s + j, ci] = 1.0 / math.sqrt(len(pairs))
                assert np.allclose(q_iso.T @ q_iso, np.eye(p_k), atol=1e-12)
                gc = q_iso.T @ g12 @ q_iso
                hc = q_iso.T @ h12 @ q_iso
                dc = q_iso.T @ d_diag @ q_iso
                assert np.linalg.norm(hc - dc, ord=2) <= h_err + 1e-12
                ev, ec = np.linalg.eigh(hc)
                ev = ev[::-1]
                ec = ec[:, ::-1]
                g_val = 1.0 / (qv * qv + 1)
                assert abs(ev[0] - 1.0) < 1e-10
                assert 1.75 * g_val <= ev[1] <= 2.25 * g_val
                if p_k >= 3:
                    assert ev[2] / ev[1] <= 5.0 / 7.0
                # Check eigenvector closeness and Z_k / op-norm bounds across t = 0..40!
                s_vec = np.array([math.sqrt(sz) for sz in cl_sizes])
                kappa = fk(kv, d1f * d2f) / (fk(kv, d1f) * fk(kv, d2f))
                x0 = kappa * (sqrt_spd(gc) @ s_vec)
                gc_ih = sqrt_inv_spd(gc)
                t0 = next(r["t0"] for r in rows if r["q"] == qv and r["k"] == kv)
                eps0 = next(r["eps0"] for r in rows if r["q"] == qv and r["k"] == kv)
                # Check e_T = index 1 (transposition class)
                assert cl_names[1] == (2,) + (1,) * (kv - 2)
                v1 = ec[:, 1]
                if v1[1] < 0:
                    v1 = -v1
                eta_bound = 2.0 * delta / (1.0 - delta)
                assert np.linalg.norm(v1 - np.eye(p_k)[1]) <= 2.0 * eta_bound / g_val + 1e-12
                yt = x0.copy()
                max_amp_after_t0 = 0.0
                min_ze_before_t0 = 1e9
                for t in range(45):
                    yh = gc_ih @ yt
                    # Z_k/Z_k(H) - 1 = sum_C sqrt(|C|) yh_C - 1
                    ze = float(np.dot(s_vec, yh) - 1.0)
                    # Upper bound on ||D_sym M_k - Pi_sym||_inf: |yh_0/1 - 1| + sum_{C!=e} sqrt(|C|) |yh_C|
                    op_ub = float(abs(yh[0] - 1.0) + np.sum(s_vec[1:] * np.abs(yh[1:])))
                    if t < t0:
                        min_ze_before_t0 = min(min_ze_before_t0, ze)
                        assert ze >= eps0 - 1e-12
                    else:
                        if ze > 1e-13:
                            amp = op_ub / ze
                            max_amp_after_t0 = max(max_amp_after_t0, amp)
                            assert amp <= 3.0 + 1e-12
                    yt = hc @ yt
                print(
                    f"  Thm 1 verified (q={qv},k={kv},d1={d1:.2e},d2={d2:.2e}): "
                    f"min_ze(t<t0)={min_ze_before_t0:.3e} >= eps0={eps0:.3e}, max_amp(t>=t0)={max_amp_after_t0:.6f} <= 3"
                )
            lem2_checks.append(
                {
                    "q": qv,
                    "k": kv,
                    "d1": f"{d1:.3e}",
                    "d2": f"{d2:.3e}",
                    "gamma": round(gamma, 8),
                    "delta": round(delta, 8),
                    "g_err": round(g_err, 8),
                    "m_err": round(m_err, 8),
                    "h_err": round(h_err, 8),
                    "h_bound": round(2.0 * delta / (1.0 - delta), 8) if delta < 1.0 else None,
                }
            )
    return {"thresholds": rows, "lemma2_and_thm1_checks": lem2_checks}


def check_corollary1b():
    print("\n=== 3. Corollary 1b: Exact B=2, q=2, k=3 for ALL d1, d2 >= 4 ===")
    sk, idx, mul, inv, nc, _ = perm_ops(3)
    g4 = sp.Matrix([[4 ** nc(mul(inv(p), s)) for s in sk] for p in sk])
    w4 = g4.inv()
    v_sp = sp.Matrix([[2 ** (nc(mul(inv(r), s)) + nc(mul(inv(r), t))) for r in sk] for s in sk for t in sk])
    o_sp = (v_sp * w4 * v_sp.T) / 64
    cls = [3 - nc(mul(inv(s), t)) for s in sk for t in sk]
    d1, d2 = sp.symbols("d1 d2", positive=True)
    gc = sp.zeros(3, 3)
    mc = sp.zeros(3, 3)
    for iu in range(36):
        cu = cls[iu]
        su, tu = iu // 6, iu % 6
        for iv in range(36):
            cv = cls[iv]
            sv, tv = iv // 6, iv % 6
            dup = 3 - nc(mul(inv(sk[su]), sk[sv]))
            dvp = 3 - nc(mul(inv(sk[tu]), sk[tv]))
            gc[cu, cv] += d1 ** (-dup) * d2 ** (-dvp)
            mc[cu, cv] += (d1 / 2) ** (-dup) * (d2 / 2) ** (-dvp) * o_sp[iu, iv]
    k3 = gc.inv() * mc
    k3_factored = [[sp.factor(k3[i, j]) for j in range(3)] for i in range(3)]
    for i in range(3):
        print(f"  K3[{i}, :] = {k3_factored[i]}")
    # Verify exact claimed formulas
    assert sp.simplify(k3[0, 0] - 1) == 0
    assert sp.simplify(k3[1, 0]) == 0 and sp.simplify(k3[2, 0]) == 0 and sp.simplify(k3[2, 1]) == 0
    assert sp.simplify(k3[0, 1] - 9 * (d1 + d2) * (d1 * d2 - 1) / (5 * (d1**2 - 1) * (d2**2 - 1))) == 0
    assert sp.simplify(k3[1, 1] - (2 * d1**2 * d2**2 - 5 * d1**2 - 5 * d2**2 + 8) / (5 * (d1**2 - 1) * (d2**2 - 1))) == 0
    assert sp.simplify(k3[0, 2] - 3 * (10 * d1**2 + 63 * d1 * d2 + 10 * d2**2 - 68) / (80 * (d1**2 - 1) * (d2**2 - 1))) == 0
    assert sp.simplify(k3[1, 2] - 3 * (d1 + d2) * (11 * d1 * d2 - 26) / (80 * (d1**2 - 1) * (d2**2 - 1))) == 0
    assert sp.simplify(k3[2, 2] - (31 * d1**2 * d2**2 - 160 * d1**2 - 54 * d1 * d2 - 160 * d2**2 + 568) / (160 * (d1**2 - 1) * (d2**2 - 1))) == 0

    # Verify exact alpha(T), alpha(C), alpha(T) - alpha(C), and (1+aT)/(1-aT)
    alpha_t = sp.factor(sum(d1 ** nc(p) * d2 ** nc(mul(p, (1, 0, 2))) for p in sk) / (d1 * d2 * (d1 * d2 + 1) * (d1 * d2 + 2)))
    alpha_c = sp.factor(sum(d1 ** nc(p) * d2 ** nc(mul(p, (1, 2, 0))) for p in sk) / (d1 * d2 * (d1 * d2 + 1) * (d1 * d2 + 2)))
    assert sp.simplify(alpha_t - (d1 + d2) / (d1 * d2 + 1)) == 0
    assert sp.simplify(alpha_c - (d1**2 + 3 * d1 * d2 + d2**2 + 1) / ((d1 * d2 + 1) * (d1 * d2 + 2))) == 0
    assert sp.simplify((alpha_t - alpha_c) - (d1 - 1) * (d2 - 1) * (d1 + d2 - 1) / ((d1 * d2 + 1) * (d1 * d2 + 2))) == 0
    amp_expr = sp.factor((1 + alpha_t) / (1 - alpha_t))
    assert sp.simplify(amp_expr - (d1 + 1) * (d2 + 1) / ((d1 - 1) * (d2 - 1))) == 0
    print(f"  alpha(T) = {alpha_t}, alpha(C) = {alpha_c}, (1+aT)/(1-aT) = {amp_expr}")

    # Verify trace preservation of K3 on indicator basis (6, 18*aT, 12*aC)
    tr_vec = sp.Matrix([[6, 18 * alpha_t, 12 * alpha_c]])
    diff_tr = [sp.simplify((tr_vec * k3)[0, j] - tr_vec[0, j]) for j in range(3)]
    assert all(x == 0 for x in diff_tr)

    # Exact Schur-Weyl test across (d1, d2) for t=0..30
    chi21 = np.array([2, 0, 0, -1, -1, 0], dtype=float)
    sgn = np.array([1, -1, -1, 1, 1, -1], dtype=float)
    eb = np.zeros((3, 36))
    for i, c in enumerate(cls):
        eb[c, i] = 1.0
    sweep = []
    for a, b in [(4, 4), (4, 8), (4, 64), (4, 1024), (8, 8), (8, 64), (16, 16), (64, 64), (1024, 1024)]:
        km = np.array(k3.subs({d1: a, d2: b}).tolist(), dtype=float)
        assert km.min() >= 0.0
        ds_tot = float(a * b) * (a * b + 1) * (a * b + 2) / 6.0
        # Cancellation-free: track w = D_sym * v in basis 1_{C_b} relative to w_inf = (1/6, 0, 0)!
        # Then w[0] = (1/6) * (1 - delta), so w[0] - 1/6 = -delta/6, and ze = S - delta!
        a_t = (a + b) / (a * b + 1.0)
        a_c = (a * a + 3 * a * b + b * b + 1.0) / ((a * b + 1.0) * (a * b + 2.0))
        v = np.ones(3) * (ds_tot / (float(a) * (a + 1) * (a + 2) * float(b) * (b + 1) * (b + 2)))
        bnd = (a + 1) * (b + 1) / ((a - 1) * (b - 1))
        mx_amp = 0.0
        for t in range(31):
            assert v.min() >= 0.0
            # Exact delta = 18*a_t*v[1] + 12*a_c*v[2], S = 18*v[1] + 12*v[2], w0 = (1 - delta)/6
            delta_t = 18.0 * a_t * v[1] + 12.0 * a_c * v[2]
            s_t = 18.0 * v[1] + 12.0 * v[2]
            assert abs(6.0 * v[0] + delta_t - 1.0) < 1e-11
            ze = float(s_t - delta_t)
            # In blocks (2,1) and (1,1,1), 1_{C_0} = 6*Pi_sym gives 1 - delta;
            # traceless part is v[1]*1_{C_1} + v[2]*1_{C_2} (no catastrophic cancellation!)
            dv = np.array([-delta_t / 6.0, v[1], v[2]])
            cm = (dv @ eb).reshape(6, 6)
            dr21 = float(sum(cm[i, j] * chi21[idx[mul(sk[i], inv(sk[j]))]] for i in range(6) for j in range(6)) / 2.0)
            dr111 = float(sum(cm[i, j] * sgn[idx[mul(sk[i], inv(sk[j]))]] for i in range(6) for j in range(6)))
            assert max(dr21, dr111) <= ze + 1e-12
            if ze > 1e-15:
                amp = max(-dr21, -dr111, dr21, dr111) / ze
                mx_amp = max(mx_amp, amp)
                assert amp <= bnd + 1e-10, f"({a},{b}) t={t}: ze={ze}, amp={amp}, bnd={bnd}"
            v = km @ v
        sweep.append({"d1": a, "d2": b, "max_amp": round(mx_amp, 6), "exact_bound": round(bnd, 6)})
        print(f"  (d1={a:4d}, d2={b:4d}): max_amp={mx_amp:.6f} <= exact_bound={bnd:.6f}")

    # Note q=3,4 K3 >= 0 numeric checks at d1=d2=d
    extra_q = {}
    for qv, ds in [(3, [9, 27, 81]), (4, [16, 64])]:
        _, _, _, _, _, _, o_m, dist, _, _, _ = build_O_and_dist(qv, 3)
        for dv in ds:
            gd = np.kron(float(dv) ** (-dist), float(dv) ** (-dist))
            mm = o_m * np.kron((float(dv) / qv) ** (-dist), (float(dv) / qv) ** (-dist))
            gc_n = np.zeros((3, 3))
            mc_n = np.zeros((3, 3))
            for iu in range(36):
                for iv in range(36):
                    gc_n[cls[iu], cls[iv]] += gd[iu, iv]
                    mc_n[cls[iu], cls[iv]] += mm[iu, iv]
            kc_n = np.linalg.solve(gc_n, mc_n)
            extra_q[f"q={qv},d={dv}"] = float(kc_n.min())
            assert kc_n.min() > -1e-13
    # Verify exact K3(q, d, d) symbolically at q=3,4 too (for d >= q^2)
    return {
        "K3_entries": [[str(k3_factored[i][j]) for j in range(3)] for i in range(3)],
        "alpha_T": str(alpha_t),
        "alpha_C": str(alpha_c),
        "amp_bound": str(amp_expr),
        "sweep": sweep,
        "extra_q_min_entries": extra_q,
    }


def check_theorem2_multiblock():
    print("\n=== 4. Theorem 2: B=3 unique min-cut (2a) and general path (2b) ===")
    sk, idx, mul, inv, nc, ct, o_mat, dist, _, _, _ = build_O_and_dist(2, 3)
    n_s = 6

    def build_h(du: int, dv: int) -> np.ndarray:
        g1 = float(du) ** (-dist)
        g2 = float(dv) ** (-dist)
        m = o_mat * np.kron((float(du) / 2.0) ** (-dist), (float(dv) / 2.0) ** (-dist))
        ih = np.kron(sqrt_inv_spd(g1), sqrt_inv_spd(g2))
        return ih @ m @ ih

    def apply_pair(vec: np.ndarray, h: np.ndarray, u: int, v: int, b_cnt: int) -> np.ndarray:
        arr = vec.reshape((n_s,) * b_cnt)
        arr = np.moveaxis(arr, [u, v], [0, 1])
        out = (h @ arr.reshape(36, -1)).reshape((n_s, n_s) + (n_s,) * (b_cnt - 2))
        return np.moveaxis(out, [0, 1], [u, v]).reshape(-1)

    # Build Schur-Weyl evaluator for B=3, q=2, k=3
    perms_8 = np.zeros((6, 8, 8))
    for pi, p in enumerate(sk):
        ip = inv(p)
        for b in range(8):
            bits = [(b >> (2 - j)) & 1 for j in range(3)]
            nb = sum(bits[ip[j]] << (2 - j) for j in range(3))
            perms_8[pi, nb, b] = 1.0
    e1 = np.array([0, 1, -1, 0, 0, 0, 0, 0], dtype=float) / math.sqrt(2)
    e2 = np.array([0, 1, 1, 0, -2, 0, 0, 0], dtype=float) / math.sqrt(6)
    qm = np.vstack([e1, e2])
    d21 = np.array([qm @ perms_8[i] @ qm.T for i in range(6)])
    sgn = np.array([1, -1, -1, 1, 1, -1], dtype=float)
    f6 = np.zeros((6, 6))
    f6[0] = 1
    f6[1] = sgn
    f6[2:] = d21.reshape(6, 4).T

    b3_cache = {}
    for n21 in range(4):
        for n111 in range(4 - n21):
            if n21 == 0:
                b3_cache[(n21, n111)] = np.ones((1, 1)) if n111 % 2 == 0 else np.zeros((1, 0))
            else:
                dim = 2**n21
                pm = np.zeros((dim, dim))
                for s in range(6):
                    mt = d21[s]
                    for _ in range(n21 - 1):
                        mt = np.kron(mt, d21[s])
                    if n111 % 2 == 1:
                        mt = sgn[s] * mt
                    pm += mt
                pm /= 6.0
                vs, vc = np.linalg.eigh(pm)
                b3_cache[(n21, n111)] = vc[:, vs > 0.5]

    def eval_3block(c_arr: np.ndarray, d0: int, d1: int, d2: int):
        d_tot = float(d0 * d1 * d2)
        ds = d_tot * (d_tot + 1) * (d_tot + 2) / 6.0
        ze = float(c_arr.sum() * ds - 1.0)
        arr = c_arr
        for ax in range(3):
            arr = np.moveaxis(np.tensordot(f6, arr, axes=([1], [ax])), 0, ax)
        mn, mx = 1e9, -1e9
        for a in itertools.product([0, 1, 2], repeat=3):
            n21 = a.count(2)
            n111 = a.count(1)
            bm = b3_cache[(n21, n111)]
            if bm.shape[1] == 0:
                continue
            sl = tuple(0 if x == 0 else (1 if x == 1 else slice(2, 6)) for x in a)
            sub = arr[sl]
            op = (
                np.array([[float(sub)]])
                if n21 == 0
                else np.transpose(
                    sub.reshape((2, 2) * n21),
                    list(range(0, 2 * n21, 2)) + list(range(1, 2 * n21, 2)),
                ).reshape(2**n21, 2**n21)
            )
            bl = bm.T @ op @ bm
            bl = 0.5 * (bl + bl.T)
            r = ds * np.linalg.eigvalsh(bl)
            mn = min(mn, float(r.min()))
            mx = max(mx, float(r.max()))
        return ze, mn, mx

    def run_sweep_3block(edges, ds, n_sweeps: int, symmetric: bool):
        d0, d1, d2 = ds
        hs = [build_h(ds[u], ds[v]) for (u, v) in edges]
        gh = [sqrt_spd(float(d) ** (-dist)) for d in ds]
        gih = [sqrt_inv_spd(float(d) ** (-dist)) for d in ds]
        d_tot = float(d0 * d1 * d2)
        c0 = np.ones((6, 6, 6)) / (
            float(d0) * (d0 + 1) * (d0 + 2)
            * float(d1) * (d1 + 1) * (d1 + 2)
            * float(d2) * (d2 + 1) * (d2 + 2)
        )
        # Convert c0 (coeff of P_s) to e_sigma coords: e = G^{-1/2} (D^{-k/2} P), so alpha = D^{k/2} G^{1/2} c
        arr = c0 * (d_tot**1.5)
        for ax in range(3):
            arr = np.moveaxis(np.tensordot(gh[ax], arr, axes=([1], [ax])), 0, ax)
        vec = arr.reshape(-1)
        out = []
        mx_amp = 0.0
        for r in range(1, n_sweeps + 1):
            for (u, v), h in zip(edges, hs):
                vec = apply_pair(vec, h, u, v, 3)
            if symmetric:
                for (u, v), h in reversed(list(zip(edges, hs))):
                    vec = apply_pair(vec, h, u, v, 3)
            if r in (1, 2, 5, 10, 15, 20, 24):
                # Convert back to c_arr = D^{-k/2} G^{-1/2} alpha
                ca = vec.reshape(6, 6, 6)
                for ax in range(3):
                    ca = np.moveaxis(np.tensordot(gih[ax], ca, axes=([1], [ax])), 0, ax)
                ca = ca / (d_tot**1.5)
                ze, mn, mx = eval_3block(ca, d0, d1, d2)
                amp = max(1.0 - mn, mx - 1.0) / max(abs(ze), 1e-14)
                if abs(ze) > 1e-12:
                    mx_amp = max(mx_amp, amp)
                out.append({"r": r, "ze": ze, "mn": mn, "mx": mx, "amp": amp})
        return mx_amp, out

    # Theorem 2a: B=3 unique min-cut graph E = [(0,1), (0,1), (1,2)] (min-cut {2}|{0,1}, c_min=1!)
    # Check eigenvalues on S_3-invariant 216D space via exact power/Krylov or full 216x216 matrix!
    results = {}
    for label, edges, symmetric, dlist in [
        ("2a_unique_mincut_01_01_12_sym", [(0, 1), (0, 1), (1, 2)], True, [(8, 16, 32), (64, 64, 64), (4, 16, 4)]),
        ("2b_path_01_12", [(0, 1), (1, 2)], False, [(8, 16, 32), (64, 64, 64), (4, 8, 1024), (4, 1024, 4)]),
    ]:
        results[label] = {}
        for ds in dlist:
            mx_amp, trace = run_sweep_3block(edges, ds, 24, symmetric)
            results[label][str(ds)] = {"max_amp": round(mx_amp, 6), "trace": trace}
            print(f"  {label} ds={ds}: max_amp={mx_amp:.4f}, r=24 eig=[{trace[-1]['mn']:.6f},{trace[-1]['mx']:.6f}]")

    # Verify exact spectral gap for 2a on the full 216x216 operator at (64, 64, 64)
    edges_2a = [(0, 1), (0, 1), (1, 2)]
    h01 = build_h(64, 64)
    h12 = build_h(64, 64)
    # Build full 216x216 S_sym matrix projected onto (S_3 x S_3)-invariant subspace!
    orbits = {}
    for s0 in range(6):
        for s1 in range(6):
            for s2 in range(6):
                # Canonical rep under left g (set s0=0) and right h (conjugate (s0^{-1}s1, s0^{-1}s2) to min tuple)
                r1 = mul(inv(sk[s0]), sk[s1])
                r2 = mul(inv(sk[s0]), sk[s2])
                key = min((mul(inv(h), mul(r1, h)), mul(inv(h), mul(r2, h))) for h in sk)
                orbits.setdefault(key, []).append((s0 * 6 + s1) * 6 + s2)
    q_orb = np.zeros((216, len(orbits)))
    for oi, members in enumerate(orbits.values()):
        for m in members:
            q_orb[m, oi] = 1.0 / math.sqrt(len(members))
    assert np.allclose(q_orb.T @ q_orb, np.eye(len(orbits)), atol=1e-12)
    s_mat = np.zeros((len(orbits), len(orbits)))
    for oi in range(len(orbits)):
        v = q_orb[:, oi].copy()
        for (u, v_b), h in [(edges_2a[0], h01), (edges_2a[1], h01), (edges_2a[2], h12)]:
            v = apply_pair(v, h, u, v_b, 3)
        for (u, v_b), h in reversed([(edges_2a[0], h01), (edges_2a[1], h01), (edges_2a[2], h12)]):
            v = apply_pair(v, h, u, v_b, 3)
        s_mat[:, oi] = q_orb.T @ v
    s_mat = 0.5 * (s_mat + s_mat.T)
    ev = np.sort(np.linalg.eigvalsh(s_mat))[::-1]
    assert abs(ev[0] - 1.0) < 1e-10
    assert abs(ev[1] - 0.16) < 0.01  # Lambda_2 = (2/5)^2 = 0.16
    assert ev[2] < 0.5 * ev[1]
    results["2a_orbit_dim"] = len(orbits)
    results["2a_top5_eigs_64"] = [round(float(x), 8) for x in ev[:5]]
    print(f"  2a (64,64,64) orbit dim={len(orbits)}, top 5 eigs={np.round(ev[:5], 6)} (Lambda_2=0.16, ev[2]/ev[1]={ev[2]/ev[1]:.4f} < 0.5)")
    return results


def check_prop3_n3_and_t2_and_bw():
    print("\n=== 5. Proposition 3: exact n=3,q=2,k=3; symbolic T_2; BW-OBC d=2 L1/Z3 ===")
    # 5a. Exact n=3, q=2, k=3
    sk, idx, mul, inv, nc, _ = perm_ops(3)
    g4 = sp.Matrix([[4 ** nc(mul(inv(p), s)) for s in sk] for p in sk])
    w4 = g4.inv()
    t2 = {}
    for i1, p1 in enumerate(sk):
        for i2, p2 in enumerate(sk):
            tv = sp.Matrix([2 ** (nc(mul(p1, inv(s))) + nc(mul(p2, inv(s)))) for s in sk])
            col = w4 * tv
            for ir in range(6):
                t2[(i1, i2, ir)] = col[ir]
    chi21 = [sp.Integer(2), 0, 0, -1, -1, 0]
    blocks = [(0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]
    basis = {}
    for a in blocks:
        n21 = sum(a)
        if n21 == 0:
            c = {(i0, i1, i2): sp.Rational(1, 216) for i0 in range(6) for i1 in range(6) for i2 in range(6)}
        elif n21 == 2:
            j0, j1 = [j for j in range(3) if a[j] == 1]
            c = {
                (i0, i1, i2): sp.Rational(2, 216) * chi21[idx[mul(sk[[i0, i1, i2][j0]], inv(sk[[i0, i1, i2][j1]]))]]
                for i0 in range(6)
                for i1 in range(6)
                for i2 in range(6)
            }
        else:
            c = {}
            for i0 in range(6):
                for i1 in range(6):
                    for i2 in range(6):
                        sm = sum(
                            chi21[idx[mul(sk[i0], sk[g])]]
                            * chi21[idx[mul(sk[i1], sk[g])]]
                            * chi21[idx[mul(sk[i2], sk[g])]]
                            for g in range(6)
                        )
                        c[(i0, i1, i2)] = sp.Rational(8, 6**4) * sm
        basis[a] = c

    def eval_block(c, b):
        if sum(b) == 0:
            return sum(c.values())
        if sum(b) == 2:
            j0, j1 = [j for j in range(3) if b[j] == 1]
            return sp.Rational(1, 2) * sum(
                v * chi21[idx[mul(sk[k[j0]], inv(sk[k[j1]]))]] for k, v in c.items()
            )
        val = sp.Integer(0)
        for k, v in c.items():
            if v == 0:
                continue
            sm = sum(
                chi21[idx[mul(sk[k[0]], sk[g])]]
                * chi21[idx[mul(sk[k[1]], sk[g])]]
                * chi21[idx[mul(sk[k[2]], sk[g])]]
                for g in range(6)
            )
            val += v * sm
        return val / 6

    bmat = sp.Matrix([[eval_block(basis[a], b) for a in blocks] for b in blocks])
    assert bmat == sp.eye(5)
    m01 = sp.zeros(5, 5)
    for ja, a in enumerate(blocks):
        cout = {}
        for (i0, i1, i2), v in basis[a].items():
            if v == 0:
                continue
            for r in range(6):
                tv = v * t2[(i0, i1, r)]
                if tv != 0:
                    cout[(r, r, i2)] = cout.get((r, r, i2), 0) + tv
        for ib, b in enumerate(blocks):
            m01[ib, ja] = eval_block(cout, b)
    expected_m01 = sp.Matrix(
        [
            [sp.Rational(4, 5), sp.Rational(1, 5), 0, 0, 0],
            [sp.Rational(4, 5), sp.Rational(1, 5), 0, 0, 0],
            [0, 0, sp.Rational(2, 5), sp.Rational(2, 5), sp.Rational(1, 5)],
            [0, 0, sp.Rational(2, 5), sp.Rational(2, 5), sp.Rational(1, 5)],
            [0, 0, sp.Rational(2, 5), sp.Rational(2, 5), sp.Rational(1, 5)],
        ]
    )
    assert m01 == expected_m01
    # Test 200 random gate sequences on n=3 qubits
    g01 = np.array(m01.tolist(), dtype=float)
    perm_12 = [0, 3, 1, 2, 4]  # swaps (110)<->(011)
    perm_02 = [0, 2, 1, 3, 4]  # swaps (110)<->(101)
    g12 = g01[np.ix_(perm_12, perm_12)]
    g02 = g01[np.ix_(perm_02, perm_02)]
    gates = [g01, g12, g02]
    rng = np.random.default_rng(7)
    r_init = np.array([15.0 / 8.0, 0.0, 0.0, 0.0, 0.0])
    weights = np.array([64.0, 16.0, 16.0, 16.0, 8.0])
    for _ in range(200):
        r = r_init.copy()
        depth = int(rng.integers(1, 20))
        for _ in range(depth):
            r = gates[int(rng.integers(0, 3))] @ r
            assert r[0] >= max(r[1:4]) - 1e-13 and min(r[1:4]) >= r[4] - 1e-13 and r[4] >= -1e-13
            assert abs(np.dot(weights, r) - 120.0) < 1e-11
        eps = r[0] - 1.0
        assert eps >= -1e-13
        assert abs((1.0 - r[4]) - 2.0 * eps) < 1e-12
    print("  n=3, q=2, k=3: exact 5x5 matrix G_01 verified & 200 random circuits obey 1 - r_min = 2(r_000 - 1).")

    # 5b. Symbolic T_2[e, p2, tau] for k=3, general q
    q = sp.Symbol("q", positive=True)
    gq = sp.Matrix([[q ** (2 * nc(mul(inv(p), s))) for s in sk] for p in sk])
    wq = gq.inv()
    t2_sym = {}
    for p2_name, p2_idx in [("e", 0), ("(12)", 2), ("(123)", 3)]:
        p2 = sk[p2_idx]
        tv = sp.Matrix([q ** (nc(inv(s)) + nc(mul(p2, inv(s)))) for s in sk])
        col = [sp.factor(x) for x in (wq * tv)]
        t2_sym[p2_name] = {str(sk[i]): str(col[i]) for i in range(6)}
    # Check exact (132) entry for p2 = (123): -2(q^2-1)/((q^2-2)(q^2+1)(q^2+2))
    p2_123 = sk[3]
    idx_132 = idx[inv(p2_123)]
    tv_123 = sp.Matrix([q ** (nc(inv(s)) + nc(mul(p2_123, inv(s)))) for s in sk])
    col_123 = wq * tv_123
    expected_neg = -2 * (q**2 - 1) / ((q**2 - 2) * (q**2 + 1) * (q**2 + 2))
    assert sp.simplify(col_123[idx_132] - expected_neg) == 0
    # Verify exact sum of T_2[e, (123), :] = (5q^2 + 1)/((q^2+1)(q^2+2))
    assert sp.simplify(sum(col_123) - (5 * q**2 + 1) / ((q**2 + 1) * (q**2 + 2))) == 0
    print(f"  Symbolic T_2[e, (123), (132)] = {sp.factor(col_123[idx_132])} (strictly < 0 for all q >= 2)")

    # 5c. Exact BW-OBC depth-2 L1 / Z3 for q=2, k=3, n=4,6,8,10,12 via transfer matrix
    t2_np = np.array(
        [[[float(t2[(i, j, r)]) for r in range(6)] for j in range(6)] for i in range(6)],
        dtype=np.float64,
    )
    # Depth-2 BW-OBC on 2m qubits: layer 1 applies G on (0,1),(2,3),...,(2m-2,2m-1) to |0>^{2m}
    # giving (1/20)^m sum_{r_1,...,r_m} (P_{r1} x P_{r1}) x ... x (P_{rm} x P_{rm}).
    # Layer 2 applies G on (1,2),(3,4),...,(2m-3,2m-2).
    # So each inner bond (r_b, r_{b+1}) is mapped independently to sum_s T2[r_b, r_{b+1}, s] (P_s x P_s)!
    # Both Z3 and L1 are exact 6x6 matrix products!
    #   Z3 = (1/20)^m * 1^T * M_z^{m-1} * 1,  M_z[r', r] = sum_s T2[r, r', s] = Z_row[r, r']
    #   L1 = (1/20)^m * 1^T * M_l^{m-1} * 1,  M_l[r', r] = sum_s |T2[r, r', s]|!
    # Wait: check! In layer 2, output permutations on distinct sites are (r1, s1, s1, s2, s2, ..., s_{m-1}, s_{m-1}, r_m),
    # which are ALL DISTINCT basis elements of S_3^{2m} as (r1, s1, ..., s_{m-1}, r_m) vary!
    # So summing over inner r_2, ..., r_{m-1} DOES cancel signs in Z3, wait: in Z3 we sum c[r1, s1, ..., s_{m-1}, rm],
    # while in L1 we must sum |c[r1, s1, ..., s_{m-1}, rm]|, which does NOT factor as M_l unless r_2..r_{m-1} are fixed!
    # So compute L1 by exact DP over fixed outer output tuples (s_1, ..., s_{m-1})? Wait: s_b depends on (r_b, r_{b+1}),
    # so for a fixed s_1..s_{m-1}, c = sum_{r1..rm} prod_{b=1}^{m-1} T2[r_b, r_{b+1}, s_b] -> exact 6-state matrix product!
    # Wait: we can sum over all 6^{m-1} choices of (s_1..s_{m-1}) for m=2..5 (6^4 = 1296!), or check m=2..6 (6^5 = 7776)!
    m_z = np.sum(t2_np, axis=2)  # (r_b, r_{b+1})
    bw_l1_z3 = {}
    for m in [2, 3, 4, 5, 6]:
        # Each layer-1 gate gives (1/120) sum_r P_r x P_r (since P_sym / D_sym = (1/6) sum P_r / 20).
        # Output tuple (r_1, s_1, s_1, ..., s_{m-1}, s_{m-1}, r_m) has distinct coordinates for all (r_1, s_1..s_{m-1}, r_m)!
        z3 = float(np.ones(6) @ np.linalg.matrix_power(m_z, m - 1) @ np.ones(6)) / (120.0**m)
        ds_n = float(2**(2 * m)) * (2**(2 * m) + 1) * (2**(2 * m) + 2) / 6.0
        # Exact matrix products preserving endpoints (r_1, r_m) for each (s_1, ..., s_{m-1})
        mats = np.eye(6, dtype=np.float64)[None, :, :]  # (1, 6_r1, 6_rcurr)
        for _ in range(m - 1):
            mats = np.einsum("nar,rks->nsak", mats, t2_np).reshape(-1, 6, 6)
        l1 = float(np.sum(np.abs(mats))) / (120.0**m)
        z3_check = float(np.sum(mats)) / (120.0**m)
        assert abs(z3 - z3_check) < 1e-14 * z3
        bw_l1_z3[f"n={2*m}"] = {"Z3": z3, "Z3_over_Z3H": z3 * ds_n, "L1": l1, "L1_over_Z3": l1 / z3}
        print(f"  BW-OBC d=2 n={2*m:2d}: L1/Z3 = {l1/z3:.6f}  (Z3={z3:.6e}, Z3/Z3H={z3*ds_n:.4f})")
    assert abs(bw_l1_z3["n=4"]["L1_over_Z3"] - 13.0 / 12.0) < 1e-12
    assert abs(bw_l1_z3["n=4"]["Z3"] - 0.002) < 1e-14
    # Also verify q=3, k=3 BW-OBC d=2 (where S_3^n IS linearly independent on (C^3)^n, no P_(111)=0 quotient!)
    g9 = np.array([[9.0 ** nc(mul(inv(p), s)) for s in sk] for p in sk])
    w9 = np.linalg.inv(g9)
    t2_q3 = np.zeros((6, 6, 6))
    for i1, p1 in enumerate(sk):
        for i2, p2 in enumerate(sk):
            t2_q3[i1, i2, :] = w9 @ np.array([3.0 ** (nc(mul(p1, inv(s))) + nc(mul(p2, inv(s)))) for s in sk])
    m_z3 = np.sum(t2_q3, axis=2)
    bw_l1_z3_q3 = {}
    for m in [2, 3, 4]:
        # D_sym(9, 3) = C(11, 3) = 165; 6 * 165 = 990
        z3 = float(np.ones(6) @ np.linalg.matrix_power(m_z3, m - 1) @ np.ones(6)) / (990.0**m)
        mats = np.eye(6, dtype=np.float64)[None, :, :]
        for _ in range(m - 1):
            mats = np.einsum("nar,rks->nsak", mats, t2_q3).reshape(-1, 6, 6)
        l1 = float(np.sum(np.abs(mats))) / (990.0**m)
        assert abs(z3 - float(np.sum(mats)) / (990.0**m)) < 1e-14 * z3
        bw_l1_z3_q3[f"n={2*m}"] = {"Z3": z3, "L1": l1, "L1_over_Z3": l1 / z3}
        print(f"  BW-OBC d=2 q=3 n={2*m:2d}: L1/Z3 = {l1/z3:.6f}  (linearly independent S_3^n basis)")
    return {
        "n3_M01": [[str(m01[i, j]) for j in range(5)] for i in range(5)],
        "T2_sym_q": t2_sym,
        "bw_obc_d2_L1_over_Z3": bw_l1_z3,
        "bw_obc_d2_q3_L1_over_Z3": bw_l1_z3_q3,
    }


def main():
    out = {
        "lemma1": check_lemma1(),
        "lemma2_and_theorem1": check_lemma2_and_theorem1(),
        "corollary1b": check_corollary1b(),
        "theorem2": check_theorem2_multiblock(),
        "proposition3": check_prop3_n3_and_t2_and_bw(),
    }
    out_path = Path(__file__).resolve().parent / "verification_data.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nALL CHECKS PASSED. Wrote {out_path}")


if __name__ == "__main__":
    main()
