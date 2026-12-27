#!/usr/bin/env python3
"""Generate the Case 2 certificates of Theorem 1 for m=6 and 6 <= n <= 22.

Each LP relaxes the products z_i*z_j to variables X_ij >= 0. It maximizes
the linearized purity subject to sum(X)=1, the products of valid linear
cuts with coordinates and one another, and the linearized Schur forms.
The search rescales dual multipliers back into the unnormalized gap basis.

Search uses floating point. Check the resulting certificates with verify_m6.py.
The default destination is certs/ beside this script. Use --output-dir to keep
an existing set intact. Optional positional arguments select individual n.
"""

import argparse
import gzip
import io
import json
import os
import sys
import time
import warnings
from fractions import Fraction
import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from scipy import sparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_m6 as vm


def build_z_objects(m, d):
    """Build T (lam = T z where z_j = (j+1) y_j), C_z, and quad_mats in z-space."""
    T = np.zeros((d, d), dtype=np.float64)
    for i in range(d):
        T[: i + 1, i] = 1.0 / (i + 1)
    C_z = T.T @ T
    quads_y = vm.build_quads_y_coeff(m, d)
    # Convert each (a_y, b_y, us_y) to M_z with z^T M_z z = y^T M_y y.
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


def solve_rlt_with_dual(d, C_z, A_cuts_y_int, quad_mats_z, target_ub, scale_init=10**16):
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

    # Store rows in CSR order without a Python object per nonzero.
    indptr, columns, entries = [0], [], []
    az_meta, aa_meta, q_meta = [], [], []

    def append_normalized(vals, meta, *keys):
        mx = float(np.max(np.abs(vals)))
        if mx <= 1e-14:
            return False
        vals = vals / mx
        nz = np.flatnonzero(np.abs(vals) > 1e-14)
        meta.append((len(indptr) - 1, *keys, mx))
        columns.append(nz)
        entries.append(-vals[nz])
        indptr.append(indptr[-1] + len(nz))
        return True

    for ci, a in enumerate(A_cuts_z):
        nz = np.flatnonzero(np.abs(a) > 1e-14)
        # Each k has a row for (a.z)*z_k. The map stores z_i*z_j once.
        columns.append(idx_map[:, nz].ravel())
        entries.append(np.tile(-a[nz], d))
        for k in range(d):
            az_meta.append((len(indptr) - 1, ci, k))
            indptr.append(indptr[-1] + len(nz))

    for i, ai in enumerate(A_cuts_z):
        for j in range(i, len(A_cuts_z)):
            aj = A_cuts_z[j]
            M = 0.5 * (np.outer(ai, aj) + np.outer(aj, ai))
            append_normalized(w * M[iu_r, iu_c], aa_meta, i, j)

    for qi, (_, M) in enumerate(quad_mats_z):
        if not append_normalized(w * M[iu_r, iu_c], q_meta, qi):
            raise ValueError("zero Schur row")

    row_count = len(indptr) - 1
    A_ub = sparse.csr_matrix(
        (np.concatenate(entries), np.concatenate(columns), np.array(indptr)), shape=(row_count, nv)
    )
    b_ub = np.zeros(row_count)

    # SciPy passes the native HiGHS thread option through with a warning.
    def solve(method, **options):
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore", message="Unrecognized options detected: .*threads.*", category=OptimizeWarning
            )
            return linprog(
                c_obj,
                A_ub=A_ub,
                b_ub=b_ub,
                A_eq=A_eq,
                b_eq=b_eq,
                bounds=(0, None),
                method=method,
                options={"presolve": True, "threads": 1, **options},
            )

    res = solve("highs", dual_feasibility_tolerance=1e-9, primal_feasibility_tolerance=1e-9)
    if res.status == 2:
        raise RuntimeError("Infeasible leaf without a certificate")
    if not res.success:
        res = solve("highs-ipm")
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

    scale = scale_init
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


def min_Hv_int(head, tail, m):
    """Try to separate the candidate by a linear cut, rounding v to integers."""
    iu_p = np.triu_indices(m, 0)
    iu_m = np.triu_indices(m, 1)
    rm, sm = len(head), len(tail)
    tail_asc = tail[::-1]
    rng = np.random.default_rng(0)
    vs = [np.pad(np.ones(k), (0, m - k)) for k in range(2, m + 1)]
    for a in [1.3, 1.8, 2.5, 4.0, 8.0]:
        for p in range(1, min(m, 4)):
            for k in range(p + 1, m + 1):
                v = np.zeros(m)
                v[:p] = a
                v[p:k] = 1.0
                vs.append(v)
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
                if i == j:
                    L[i, i] += 2.0 * ev
                else:
                    L[i, j] += ev
                    L[j, i] += ev
            for k in range(rm):
                i, j, ev = iu_m[0][om[k]], iu_m[1][om[k]], head[k]
                L[i, j] -= ev
                L[j, i] -= ev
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


def build_cert_tree(
    m, n, T, C_z, quad_mats_z, quads_y, bounds, v_list, depth=0, max_cuts=8, max_depth=8
):
    d = m * n
    rm, sm = m * (m - 1) // 2, m * (m + 1) // 2
    p_one = (d + 8) / (d + 2) ** 2
    cur_vs = list(v_list)

    for step in range(max_cuts + 1):
        cuts_y = build_node_cuts_y(m, d, cur_vs, bounds)
        ub, Xv, raw_cert = solve_rlt_with_dual(d, C_z, cuts_y, quad_mats_z, p_one)
        if raw_cert is not None:
            # Certify before accepting a leaf, independently of the LP status.
            leaf = {"type": "leaf", "v_list": cur_vs, **raw_cert}
            try:
                min_r, is_strict = vm.verify_leaf(m, d, bounds, leaf, quads_y)
                assert is_strict, f"Not strictly positive: min_r={min_r}"
                print(
                    f"    {'  ' * depth}LEAF CERT ub-P1={ub - p_one:+.2e} cuts={len(cuts_y)} min_r={min_r}",
                    flush=True,
                )
                return leaf
            except AssertionError as e:
                # Retry with larger scale
                print(f"    {'  ' * depth}Retry scale (err: {e})", flush=True)
                ub, Xv, raw_cert2 = solve_rlt_with_dual(
                    d, C_z, cuts_y, quad_mats_z, p_one, scale_init=10**20
                )
                if raw_cert2 is not None:
                    leaf.update(raw_cert2)
                    min_r, is_strict = vm.verify_leaf(m, d, bounds, leaf, quads_y)
                    if is_strict:
                        print(
                            f"    {'  ' * depth}LEAF CERT(20) ub-P1={ub - p_one:+.2e} cuts={len(cuts_y)} min_r={min_r}",
                            flush=True,
                        )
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
            _, vi = min_Hv_int(lc[:rm], lc[d - sm :], m)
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
            print(
                f"    {'  ' * depth}+cut v={best_v} (gap={ub - p_one:+.2e}, ev={best_neg:.2e})",
                flush=True,
            )
            cur_vs.append(best_v)
        else:
            break

    assert depth < max_depth, f"Exceeded max_depth={max_depth} at n={n}, gap={ub - p_one:+.2e}"
    # Use the LP estimate only to choose a rational homogeneous split.
    z_mean = Xv @ np.ones(d)
    lam_mean = T @ z_mean
    best_score = -1.0
    best_choice = None
    for i in [1, 2, 0, 3, 4, 5, 14, d // 3]:
        if i >= d - 1:
            continue
        r = lam_mean[i] / lam_mean[d - 1] if lam_mean[d - 1] > 0 else 1.0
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
    print(
        f"    {'  ' * depth}SPLIT gap={ub - p_one:+.2e} lambda[{bi}] vs {sf}*lambda[{d - 1}]", flush=True
    )
    b_lo = dict(bounds)
    b_lo[bi] = (lo, sf)
    b_hi = dict(bounds)
    b_hi[bi] = (sf, hi)
    return {
        "type": "split",
        "idx": bi,
        "num": sf.numerator,
        "den": sf.denominator,
        "left": build_cert_tree(
            m, n, T, C_z, quad_mats_z, quads_y, b_lo, cur_vs, depth + 1, max_cuts=6, max_depth=max_depth
        ),
        "right": build_cert_tree(
            m, n, T, C_z, quad_mats_z, quads_y, b_hi, cur_vs, depth + 1, max_cuts=6, max_depth=max_depth
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "certs")
    )
    parser.add_argument("n", type=int, nargs="*", help="dimensions in 6..22 (all by default)")
    args = parser.parse_args()
    ns = args.n or list(range(6, 23))
    if any(n < 6 or n > 22 for n in ns):
        parser.error("each n must be in 6..22")
    out_dir = args.output_dir
    os.makedirs(out_dir, exist_ok=True)
    for n in ns:
        t0 = time.monotonic()
        m, d = 6, 6 * n
        print(f"=== Generating exact certificate for m=6, n={n:2d} (d={d:3d}) ===", flush=True)
        T, C_z, quad_mats_z = build_z_objects(m, d)
        quads_y = vm.build_quads_y_coeff(m, d)
        init_bounds = {1: (Fraction(d + 5, d + 2), None)}
        tree = build_cert_tree(
            m,
            n,
            T,
            C_z,
            quad_mats_z,
            quads_y,
            init_bounds,
            list(BASE_V_LIST),
            depth=0,
            max_cuts=6,
            max_depth=8,
        )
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
        # Fix mtime and the embedded file name for repeatable packaging.
        with gzip.GzipFile(path, "wb", mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8") as f:
                json.dump(cert, f)
        print(
            f"  -> saved {path} ({os.path.getsize(path)} bytes) in {time.monotonic() - t0:.1f}s",
            flush=True,
        )


if __name__ == "__main__":
    main()
