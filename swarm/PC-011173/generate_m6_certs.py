#!/usr/bin/env python3
"""Generate exact-integer RLT+Schur LP dual certificates proving that for m=6 and every
6 <= n <= 22, F(lam) <= (6n+8)/(6n+2)^2 for all lam in A_{6,n}, uniquely attained at
lam^one_{6,n} = (3, 1^{[6n-1]})/(6n+2).

Outputs gzipped JSON certificates in `submission/PC-011173/certs/m6_nXX.json.gz`,
each independently verifiable with ZERO floating-point trust by `verify_m6.py`.
"""
import gzip
import json
import os
import sys
import time
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog
from scipy import sparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_m6 as vm


def Hv_coeff_y_np(v_int, m, d):
    return np.array(vm.hv_y_coeff(v_int, m, d), dtype=np.float64)


def build_z_objects(m, d):
    """Build T (lam = T z where z_j = (j+1) y_j), C_z, and quad_mats in z-space."""
    T = np.zeros((d, d), dtype=np.float64)
    for i in range(d):
        T[:i + 1, i] = 1.0 / (i + 1)
    C_z = T.T @ T
    quads_y = vm.build_quads_y_coeff(m, d)
    # Convert each quad (a_y, b_y, us_y) -> M_z where z^T M_z z = y^T M_y y!
    inv_w = 1.0 / np.arange(1, d + 1, dtype=np.float64)
    quad_mats_z = []
    for name, a_y, b_y, us_y in quads_y:
        az = np.array(a_y, dtype=np.float64) * inv_w
        bz = np.array(b_y, dtype=np.float64) * inv_w
        M = 0.5 * (np.outer(az, bz) + np.outer(bz, az))
        for uy in us_y:
            uz = np.array(uy, dtype=np.float64) * inv_w
            M -= np.outer(uz, uz)
        quad_mats_z.append((name, M))
    return T, C_z, quad_mats_z


def solve_rlt_with_dual(d, C_z, A_cuts_y_int, quad_mats_z, target_ub, scale_init=10**16, time_limit=30.0):
    """Solve RLT+Schur LP in z-space and extract exact integer dual certificate in y-space."""
    inv_w = 1.0 / np.arange(1, d + 1, dtype=np.float64)
    A_cuts_z = []
    s_scales = []
    for ay in A_cuts_y_int:
        az = np.array(ay, dtype=np.float64) * inv_w
        s = float(np.max(np.abs(az)))
        assert s > 0
        A_cuts_z.append(az / s)
        s_scales.append(s)

    iu_r, iu_c = np.triu_indices(d)
    nv = len(iu_r)
    w = np.where(iu_r == iu_c, 1.0, 2.0)
    idx_map = np.empty((d, d), dtype=np.int32)
    idx_map[iu_r, iu_c] = np.arange(nv)
    idx_map[iu_c, iu_r] = np.arange(nv)

    c_obj = -(w * C_z[iu_r, iu_c])
    A_eq = sparse.csr_matrix(w.reshape(1, -1))
    b_eq = np.array([1.0])

    rows_r, rows_c, rows_v = [], [], []
    row_idx = 0
    az_meta = []
    aa_meta = []
    q_meta = []

    for ci, a in enumerate(A_cuts_z):
        nz = np.nonzero(np.abs(a) > 1e-14)[0]
        for k in range(d):
            for j in nz:
                rows_r.append(row_idx)
                rows_c.append(idx_map[k, j])
                rows_v.append(-a[j])
            az_meta.append((row_idx, ci, k))
            row_idx += 1

    for i in range(len(A_cuts_z)):
        ai = A_cuts_z[i]
        for j in range(i, len(A_cuts_z)):
            aj = A_cuts_z[j]
            M = 0.5 * (np.outer(ai, aj) + np.outer(aj, ai))
            vals = w * M[iu_r, iu_c]
            mx = float(np.max(np.abs(vals)))
            if mx <= 1e-14:
                continue
            vals = vals / mx
            nz = np.nonzero(np.abs(vals) > 1e-14)[0]
            for p in nz:
                rows_r.append(row_idx)
                rows_c.append(p)
                rows_v.append(-vals[p])
            aa_meta.append((row_idx, i, j, mx))
            row_idx += 1

    for qi, (_, M) in enumerate(quad_mats_z):
        vals = w * M[iu_r, iu_c]
        mx = float(np.max(np.abs(vals)))
        assert mx > 1e-14
        vals = vals / mx
        nz = np.nonzero(np.abs(vals) > 1e-14)[0]
        for p in nz:
            rows_r.append(row_idx)
            rows_c.append(p)
            rows_v.append(-vals[p])
        q_meta.append((row_idx, qi, mx))
        row_idx += 1

    A_ub = sparse.coo_matrix((rows_v, (rows_r, rows_c)), shape=(row_idx, nv)).tocsr()
    b_ub = np.zeros(row_idx)
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method='highs',
                  options={'presolve': True, 'time_limit': time_limit,
                           'dual_feasibility_tolerance': 1e-9, 'primal_feasibility_tolerance': 1e-9})
    if res.status == 2:
        raise RuntimeError("Infeasible leaf encountered - handle with Farkas certificate if needed!")
    if not res.success:
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method='highs-ipm',
                      options={'presolve': True, 'time_limit': time_limit})
        if not res.success:
            raise RuntimeError(f"HiGHS failed: {res.message}")

    ub = -float(res.fun)
    Xv = np.zeros((d, d))
    Xv[iu_r, iu_c] = res.x
    Xv[iu_c, iu_r] = res.x

    # Check if strictly below target_ub with enough slack for exact integer certification
    if ub >= target_ub - 5e-9:
        return ub, Xv, None

    # Extract nonnegative dual multipliers (res.ineqlin.marginals <= 0 for A_ub u <= 0 in min)
    duals = np.maximum(-res.ineqlin.marginals, 0.0)
    dp2sq = float((d + 2) ** 2)

    for scale in [scale_init, scale_init * 100, scale_init * 10000]:
        az_out = []
        for ridx, ci, k in az_meta:
            val = duals[ridx]
            if val <= 0.0:
                continue
            mult = int(round(val * dp2sq * scale * (k + 1) / s_scales[ci]))
            if mult > 0:
                az_out.append([ci, k, mult])
        aa_out = []
        for ridx, i, j, mx in aa_meta:
            val = duals[ridx]
            if val <= 0.0:
                continue
            mult = int(round(val * dp2sq * scale / (s_scales[i] * s_scales[j] * mx)))
            if mult > 0:
                aa_out.append([i, j, mult])
        q_out = [0] * len(quad_mats_z)
        for ridx, qi, mx in q_meta:
            val = duals[ridx]
            if val <= 0.0:
                continue
            q_out[qi] = int(round(val * dp2sq * scale / mx))
        cert = {
            "scale": str(scale),
            "n_cuts": len(A_cuts_y_int),
            "az": az_out,
            "aa": aa_out,
            "q": q_out,
        }
        return ub, Xv, cert
    return ub, Xv, None


def min_Hv_int(head, tail, m):
    iu_p = np.triu_indices(m, 0)
    iu_m = np.triu_indices(m, 1)
    rm, sm = len(head), len(tail)
    tail_asc = tail[::-1]
    rng = np.random.default_rng(0)
    vs = [np.pad(np.ones(k), (0, m - k)) for k in range(2, m + 1)]
    for a in [1.3, 1.8, 2.5, 4.0, 8.0]:
        for p in range(1, min(m, 4)):
            for k in range(p + 1, m + 1):
                v = np.zeros(m); v[:p] = a; v[p:k] = 1.0; vs.append(v)
    for _ in range(60):
        vs.append(rng.exponential(1.0, size=m))
    best_val, best_v = 1e9, None
    for v in vs:
        v = np.sort(np.abs(v))[::-1]
        v /= np.linalg.norm(v)
        for _ in range(10):
            op = np.argsort(-(v[iu_p[0]] * v[iu_p[1]]))
            om = np.argsort(-(v[iu_m[0]] * v[iu_m[1]]))
            L = np.zeros((m, m))
            for k in range(sm):
                i, j, ev = iu_p[0][op[k]], iu_p[1][op[k]], tail_asc[k]
                if i == j: L[i, i] += 2.0 * ev
                else: L[i, j] += ev; L[j, i] += ev
            for k in range(rm):
                i, j, ev = iu_m[0][om[k]], iu_m[1][om[k]], head[k]
                L[i, j] -= ev; L[j, i] -= ev
            _, V = np.linalg.eigh(L)
            u = np.sort(np.abs(V[:, 0]))[::-1]
            u /= np.linalg.norm(u)
            wpu = np.sort(u[iu_p[0]] * u[iu_p[1]])[::-1]
            wmu = np.sort(u[iu_m[0]] * u[iu_m[1]])[::-1]
            val = float(np.dot(wpu, tail_asc) - np.dot(wmu, head))
            if val < best_val:
                best_val, best_v = val, u.copy()
            if np.linalg.norm(u - v) < 1e-10:
                break
            v = u
    if best_v is not None and best_v[0] > 1e-9:
        v_scaled = np.round(12.0 * best_v / best_v[0]).astype(int)
        if v_scaled[0] > 0:
            return best_val, sorted([int(x) for x in v_scaled], reverse=True)
    return best_val, None


BASE_V_LIST = [
    [1, 1, 0, 0, 0, 0],
    [1, 1, 1, 0, 0, 0],
    [1, 1, 1, 1, 0, 0],
    [1, 1, 1, 1, 1, 0],
    [1, 1, 1, 1, 1, 1],
    [9, 8, 4, 0, 0, 0],
    [7, 5, 5, 0, 0, 0],
    [12, 12, 3, 1, 0, 0],
    [12, 12, 2, 0, 0, 0],
    [4, 4, 3, 3, 2, 0],
    [2, 2, 1, 1, 1, 0],
    [2, 2, 1, 1, 0, 0],
    [3, 3, 1, 1, 1, 1],
    [2, 2, 1, 1, 1, 1],
    [6, 6, 5, 5, 5, 5],
    [6, 6, 4, 4, 4, 4],
    [12, 10, 7, 0, 0, 0],
    [12, 12, 2, 1, 1, 1],
    [12, 11, 9, 5, 0, 0],
    [12, 11, 7, 3, 0, 0],
    [12, 12, 9, 9, 0, 0],
]


def build_node_cuts_y(m, d, v_list, bounds):
    cuts_y = [vm.hv_y_coeff(v, m, d) for v in v_list]
    for idx in sorted(bounds.keys()):
        lo, hi = bounds[idx]
        if lo is not None:
            c = [0] * d
            c[idx] = lo.denominator
            c[d - 1] = -lo.numerator
            cuts_y.append(vm.lam_to_y_coeff(c))
        if hi is not None:
            c = [0] * d
            c[idx] = -hi.denominator
            c[d - 1] = hi.numerator
            cuts_y.append(vm.lam_to_y_coeff(c))
    return cuts_y


def build_cert_tree(m, n, T, C_z, quad_mats_z, quads_y, bounds, v_list, depth=0, max_cuts=8, max_depth=8):
    d = m * n
    rm, sm = m * (m - 1) // 2, m * (m + 1) // 2
    p_one = (d + 8) / (d + 2) ** 2
    cur_vs = list(v_list)

    for step in range(max_cuts + 1):
        cuts_y = build_node_cuts_y(m, d, cur_vs, bounds)
        ub, Xv, raw_cert = solve_rlt_with_dual(d, C_z, cuts_y, quad_mats_z, p_one)
        if raw_cert is not None:
            # Verify EXACTLY in pure integer arithmetic immediately!
            leaf = {
                "type": "leaf",
                "v_list": cur_vs,
                "scale": raw_cert["scale"],
                "n_cuts": raw_cert["n_cuts"],
                "az": raw_cert["az"],
                "aa": raw_cert["aa"],
                "q": raw_cert["q"],
            }
            try:
                min_r, is_strict = vm.verify_leaf(m, d, bounds, leaf, quads_y)
                assert is_strict, f"Not strictly positive: min_r={min_r}"
                print(f"    {'  '*depth}LEAF CERT ub-P1={ub-p_one:+.2e} cuts={len(cur_vs)} min_r={min_r}", flush=True)
                return leaf
            except AssertionError as e:
                # Retry with larger scale
                print(f"    {'  '*depth}Retry scale (err: {e})", flush=True)
                ub, Xv, raw_cert2 = solve_rlt_with_dual(d, C_z, cuts_y, quad_mats_z, p_one, scale_init=10**20)
                if raw_cert2 is not None:
                    leaf["scale"] = raw_cert2["scale"]
                    leaf["az"] = raw_cert2["az"]
                    leaf["aa"] = raw_cert2["aa"]
                    leaf["q"] = raw_cert2["q"]
                    min_r, is_strict = vm.verify_leaf(m, d, bounds, leaf, quads_y)
                    if is_strict:
                        print(f"    {'  '*depth}LEAF CERT(20) ub-P1={ub-p_one:+.2e} cuts={len(cur_vs)} min_r={min_r}", flush=True)
                        return leaf

        if step == max_cuts:
            break
        # Try adding one exact integer H_v cut
        cs = Xv.sum(axis=0)
        cands = [T @ (Xv @ np.ones(d))]
        for k in np.argsort(-cs)[:6]:
            if cs[k] > 1e-4:
                cands.append(T @ (Xv[:, k] / cs[k]))
        best_neg, best_v = 0.0, None
        for lc in cands:
            vn, vi = min_Hv_int(lc[:rm], lc[d - sm:], m)
            if vi is not None and vi not in cur_vs:
                cy = vm.hv_y_coeff(vi, m, d)
                # convert lc -> y
                y_lc = np.empty(d)
                y_lc[:-1] = lc[:-1] - lc[1:]
                y_lc[-1] = lc[-1]
                ev = float(np.dot(cy, y_lc)) / (vi[0] ** 2)
                if ev < best_neg:
                    best_neg, best_v = ev, vi
        if best_v is not None and best_neg < -1e-5:
            print(f"    {'  '*depth}+cut v={best_v} (gap={ub-p_one:+.2e}, ev={best_neg:.2e})", flush=True)
            cur_vs.append(best_v)
        else:
            break

    assert depth < max_depth, f"Exceeded max_depth={max_depth} at n={n}, gap={ub-p_one:+.2e}"
    # Spatial branch on lam_i / lam_d
    z_mean = Xv @ np.ones(d)
    lam_mean = T @ z_mean
    best_score = -1.0
    best_choice = None
    for i in [1, 2, 0, 3, 4, 5, 14, d // 3]:
        if i >= d - 1:
            continue
        r = lam_mean[i] / lam_mean[d - 1]
        lo, hi = bounds.get(i, (Fraction(1, 1), None))
        lo_f = float(lo)
        hi_f = float(hi) if hi is not None else 1e9
        if hi is not None and (hi_f - lo_f) < 0.25:
            sf = (lo + hi) / 2
        else:
            s = r
            if s <= lo_f + 0.005:
                s = lo_f + 0.03 if hi is None else 0.5 * (lo_f + hi_f)
            if hi is not None and s >= hi_f - 0.005:
                s = 0.5 * (lo_f + hi_f)
            sf = Fraction(int(round(s * 100)), 100)
            if sf <= lo:
                sf = (lo + (hi if hi is not None else lo + Fraction(1, 10))) / 2
            if hi is not None and sf >= hi:
                sf = (lo + hi) / 2
        if sf <= lo or (hi is not None and sf >= hi):
            continue
        g = T[i, :] - float(sf) * T[d - 1, :]
        sc = float(g @ Xv @ g) * (2.0 if i in (0, 1, 2) else 1.0)
        if sc > best_score:
            best_score = sc
            best_choice = (i, sf, lo, hi)
    assert best_choice is not None, f"Stalled at n={n}"
    bi, sf, lo, hi = best_choice
    print(f"    {'  '*depth}SPLIT gap={ub-p_one:+.2e} l_{bi+1}/l_d @ {sf}", flush=True)
    b_lo = dict(bounds); b_lo[bi] = (lo, sf)
    b_hi = dict(bounds); b_hi[bi] = (sf, hi)
    return {
        "type": "split",
        "idx": bi,
        "num": sf.numerator,
        "den": sf.denominator,
        "left": build_cert_tree(m, n, T, C_z, quad_mats_z, quads_y, b_lo, cur_vs, depth + 1, max_cuts=6, max_depth=max_depth),
        "right": build_cert_tree(m, n, T, C_z, quad_mats_z, quads_y, b_hi, cur_vs, depth + 1, max_cuts=6, max_depth=max_depth),
    }


def main():
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "certs")
    os.makedirs(out_dir, exist_ok=True)
    ns = [int(x) for x in sys.argv[1:]] if len(sys.argv) > 1 else list(range(6, 23))
    for n in ns:
        t0 = time.time()
        m, d = 6, 6 * n
        print(f"=== Generating exact certificate for m=6, n={n:2d} (d={d:3d}) ===", flush=True)
        T, C_z, quad_mats_z = build_z_objects(m, d)
        quads_y = vm.build_quads_y_coeff(m, d)
        init_bounds = {1: (Fraction(d + 5, d + 2), None)}
        tree = build_cert_tree(m, n, T, C_z, quad_mats_z, quads_y, init_bounds, list(BASE_V_LIST), depth=0, max_cuts=6, max_depth=8)
        cert = {
            "m": m,
            "n": n,
            "d": d,
            "target_num": d + 8,
            "target_den": (d + 2) ** 2,
            "case1_cut": {"lam2_le": [d + 5, d + 2]},
            "tree": tree,
        }
        path = os.path.join(out_dir, f"m6_n{n:02d}.json.gz")
        with gzip.open(path, "wt") as f:
            json.dump(cert, f)
        sz = os.path.getsize(path) / 1024.0
        print(f"  -> saved {path} ({sz:.1f} KB) in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
