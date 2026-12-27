#!/usr/bin/env python3
"""Richard et al. (2023) Stage-2 spring-biasing QLE catalog extractor for 2D harmonic spheres.

Self-contained, deterministic, and reproducible:
- Generates 2D N=4096 harmonic-sphere packings across p in [1e-4, 1e-1] using the exact
  decompression + L-BFGS-B + SuperLU Newton pipeline of hybrid_suite.py (seeds 701-704),
  and saves the rattler-free positive-definite packings to data/spring_bias_packings_2d4k.npz.
- Extracts spatially separated quartic and cubic NQEs via Stage-2 Hookean spring biasing
  (k_b = median(g2) = 1.0), using an exact Woodbury rank-m update for (H + k_b V V^T)^{-1}
  (mathematically identical to direct sparse LU refactorization of H + dH).
- Evaluates every harvested mode on the ORIGINAL unbiased packing (w_raw, Ne_raw, xi1_raw,
  xi2_raw, ov_h0) and tests whether it sits at an unbiased stationary point (ok_unb, w_unb,
  Ne_unb, xi1_unb, ov_unb), writing data/spring_bias_2d4k.csv (including the N column).

Usage:
  # Full regeneration from scratch (packings + CSV):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 spring_bias_check.py
  # Fast replay directly from shipped packings:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 spring_bias_check.py --from-packings
"""
import argparse
import csv
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.spatial import cKDTree

WORKDIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, WORKDIR)
import nqe_solver as ns
import hybrid_suite as hs

DEFAULT_SEEDS = [701, 702, 703, 704]
DEFAULT_PRESSURES = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4]
DEFAULT_N = 4096
DEFAULT_MAX_BLOCKS_Q = 12
DEFAULT_MAX_BLOCKS_C = 12
DEFAULT_MAX_BIAS = 5


class _BiasedH:
    """Linear operator H_b = H + k_b * V V^T."""
    def __init__(self, H_base, V, kb):
        self.H_base = H_base
        self.V = V
        self.kb = kb

    def __matmul__(self, z):
        return self.H_base @ z + self.kb * (self.V @ (self.V.T @ z))


def make_biased_ops_woodbury(ops_base, spring_pairs, V_cols=None, W_cols=None):
    """Build biased PackingOps adding unstrained Hookean springs of stiffness kb=median(g2)
    between particle pairs (i, j) in spring_pairs.

    Uses the exact Woodbury identity:
      (H + k_b V V^T)^{-1} r = u_0 - W (k_b^{-1} I + V^T W)^{-1} (V^T u_0),
    where u_0 = H^{-1} r and W = H^{-1} V (computed incrementally, 1 solve per added spring).
    Springs stiffen kappa only; chi/tau/D remain those of the underlying packing.
    """
    if not spring_pairs:
        return ops_base, [], []
    dim, N, L = ops_base.dim, ops_base.N, ops_base.L
    kb = float(np.median(ops_base.ct["g2"]))
    V_cols = list(V_cols) if V_cols is not None else []
    W_cols = list(W_cols) if W_cols is not None else []

    for idx in range(len(V_cols), len(spring_pairs)):
        si, sj = spring_pairs[idx]
        dx = ops_base.pos[sj] - ops_base.pos[si]
        dx -= L * np.rint(dx / L)
        sr = float(np.linalg.norm(dx))
        if sr <= 1e-12:
            continue
        nhat = dx / sr
        v = np.zeros(ops_base.ndof, dtype=np.float64)
        v[sj * dim:(sj + 1) * dim] = nhat
        v[si * dim:(si + 1) * dim] = -nhat
        w = ops_base.solve_H(v)
        V_cols.append(v)
        W_cols.append(w)

    m = len(V_cols)
    if m == 0:
        return ops_base, V_cols, W_cols

    V = np.column_stack(V_cols)
    W = np.column_stack(W_cols)
    M = np.eye(m, dtype=np.float64) / kb + V.T @ W
    M = 0.5 * (M + M.T)
    M_chol = np.linalg.cholesky(M)

    class BiasedOps(ns.PackingOps):
        pass

    bo = BiasedOps.__new__(BiasedOps)
    bo.dim = dim
    bo.N = N
    bo.ndof = ops_base.ndof
    bo.hk = ops_base.hk
    bo.L = L
    bo.alpha = ops_base.alpha
    bo.rad = ops_base.rad
    bo.pos = ops_base.pos
    bo.ct = ops_base.ct
    bo.H = _BiasedH(ops_base.H, V, kb)
    bo.dmax = ops_base.dmax
    bo.tvecs = ops_base.tvecs
    bo.lu = None
    bo.hdiag = ops_base.hdiag

    def _solve_H(rhs, rtol=1e-11):
        r = ops_base.proj_com(rhs)
        u0 = ops_base.solve_H(r)
        vt_u0 = V.T @ u0
        y = np.linalg.solve(M_chol.T, np.linalg.solve(M_chol, vt_u0))
        return ops_base.proj_com(u0 - W @ y)

    def _eval_scalars_b(z):
        _, t, c, D = ops_base.eval_scalars(z)
        vtz = V.T @ z
        k = float(z @ (ops_base.H @ z) + kb * np.dot(vtz, vtz))
        return k, t, c, D

    def _eval_rhs_b(kind, z):
        _, denom, rhs = ops_base.eval_rhs(kind, z)
        vtz = V.T @ z
        k = float(z @ (ops_base.H @ z) + kb * np.dot(vtz, vtz))
        return k, denom, rhs

    bo.solve_H = _solve_H
    bo.eval_scalars = _eval_scalars_b
    bo.eval_rhs = _eval_rhs_b
    return bo, V_cols, W_cols


def extract_catalog(ops, psi0, xi_block=6.0, max_blocks=16, max_bias=8,
                    kind="quartic", seed=0, spring_mode="contact"):
    """Harvest up to max_blocks spatially separated NQEs via Stage-2 spring biasing."""
    dim, N, L = ops.dim, ops.N, ops.L
    ct = ops.ct
    rng = np.random.default_rng(seed)
    n_side = max(2, int(np.round(L / xi_block)))
    grid_1d = (np.arange(n_side) + 0.5) * (L / n_side)
    centers = np.array([(x, y) for x in grid_1d for y in grid_1d]) if dim == 2 else \
              np.array([(x, y, z) for x in grid_1d for y in grid_1d for z in grid_1d])
    if len(centers) > max_blocks:
        idx_c = rng.choice(len(centers), size=max_blocks, replace=False)
        centers = centers[idx_c]
    half_b = 0.75 * (L / n_side)
    mids = np.mod(ops.pos[ct["i"]] + 0.5 * ct["dx"], L)

    nb_i = nb_j = nb_nhat = None
    if spring_mode == "neighbor":
        pw = np.mod(ops.pos, L)
        nb_pairs = cKDTree(pw, boxsize=L).query_pairs(r=2.5, output_type="ndarray")
        nb_i, nb_j = nb_pairs[:, 0], nb_pairs[:, 1]
        nb_dx = ops.pos[nb_j] - ops.pos[nb_i]
        nb_dx -= L * np.rint(nb_dx / L)
        nb_r = np.linalg.norm(nb_dx, axis=1)
        keep = nb_r > 1e-12
        nb_i, nb_j, nb_dx, nb_r = nb_i[keep], nb_j[keep], nb_dx[keep], nb_r[keep]
        nb_nhat = nb_dx / nb_r[:, None]

    catalog = []
    seen = []
    for ctr in centers:
        dr = mids - ctr
        dr -= L * np.rint(dr / L)
        cidx = int(np.argmin(np.sum(dr * dr, axis=1)))
        springs, Vc, Wc = [], [], []
        found = None
        for _attempt in range(max_bias):
            bo, Vc, Wc = make_biased_ops_woodbury(ops, springs, Vc, Wc)
            u, _ = bo.dipole_response(cidx)
            r = bo.minimize_nqe(kind, u, rtol=1e-8, max_iter=200)
            if not r["ok"]:
                break
            z = r["z"]
            Z = z.reshape(N, dim)
            n2 = np.sum(Z * Z, axis=1)
            core_i = int(np.argmax(n2))
            dc = ops.pos[core_i] - ctr
            dc -= L * np.rint(dc / L)
            if np.max(np.abs(dc)) <= half_b:
                found = z
                break
            if spring_mode == "contact":
                dz = Z[ct["j"]] - Z[ct["i"]]
                score = np.sum(dz * dz, axis=1)
                pi, pj = ct["i"], ct["j"]
            elif spring_mode == "neighbor":
                dz = Z[nb_j] - Z[nb_i]
                score = np.sum(nb_nhat * dz, axis=1) ** 2
                pi, pj = nb_i, nb_j
            else:
                raise ValueError(f"Unknown spring_mode={spring_mode}")
            ord_s = np.argsort(-score)
            added = False
            for bi in ord_s[:30]:
                pair = (int(pi[bi]), int(pj[bi]))
                if pair not in springs:
                    springs.append(pair)
                    added = True
                    break
            if not added:
                break
        if found is None:
            continue
        if all(abs(float(found @ v)) < 0.9 for v in seen):
            seen.append(found)
            st = ops.analyze_mode(found)
            r_unb = ops.minimize_nqe(kind, found, rtol=1e-9, max_iter=150)
            st_unb = ops.analyze_mode(r_unb["z"]) if r_unb["ok"] else None
            ov_unb = abs(float(found @ r_unb["z"])) if r_unb["ok"] else np.nan
            ov_h0 = abs(float(found @ psi0)) if psi0 is not None else np.nan
            catalog.append(dict(
                w_raw=st["omega"], Ne_raw=st["Ne"], xi1_raw=st["xi1"], xi2_raw=st["xi2"],
                n_springs=len(springs),
                ok_unb=int(r_unb["ok"]),
                w_unb=st_unb["omega"] if st_unb else np.nan,
                Ne_unb=st_unb["Ne"] if st_unb else np.nan,
                xi1_unb=st_unb["xi1"] if st_unb else np.nan,
                ov_unb=ov_unb,
                ov_h0=ov_h0,
            ))
    return catalog


def generate_seed_packings(task):
    """Generate one 2D harmonic decompression chain and return all PD rattler-free packings."""
    seed, N, pressures = task
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    dim, alpha, hk = 2, 2.0, True
    t0 = time.time()

    rng = np.random.default_rng(seed)
    rad = np.array([0.5] * (N // 2) + [0.7] * (N - N // 2), dtype=np.float64)
    rng.shuffle(rad)
    vpart = float(np.sum(np.pi * rad ** 2))
    L = (vpart / 1.02) ** 0.5
    pos = rng.uniform(0.0, L, size=(N, dim))
    pos, U, P, gn, ct, ok = hs.min_hybrid(
        dim, N, hk, L, alpha, rad, pos, g_tol=1e-9, lb_gtol=1e-6, lb_maxit=1500
    )

    records = []
    for pt in sorted(pressures, reverse=True):
        tg = time.time()
        g_stop = max(1e-14, 1e-8 * pt)
        lb_g = max(1e-9, 1e-3 * pt)
        L_lo = P_lo = pos_lo = None
        L_hi = P_hi = pos_hi = None
        if P > pt:
            L_lo, P_lo, pos_lo = L, P, pos.copy()
        else:
            L_hi, P_hi, pos_hi = L, P, pos.copy()
        for outer in range(10):
            if abs(P - pt) <= 0.04 * pt and gn <= g_stop:
                break
            if abs(P - pt) <= 0.04 * pt:
                pos, U, P, gn, ct, ok = hs.min_hybrid(
                    dim, N, hk, L, alpha, rad, pos, g_tol=g_stop, lb_gtol=lb_g, lb_maxit=1500
                )
                if abs(P - pt) <= 0.04 * pt:
                    break
            if L_lo is not None and L_hi is not None:
                if P_hi <= 1e-20 or outer % 3 == 2:
                    Ln = 0.5 * (L_lo + L_hi)
                else:
                    w = float(np.clip((np.log(pt) - np.log(P_hi)) / (np.log(P_lo) - np.log(P_hi)), 0.15, 0.85))
                    Ln = L_hi + w * (L_lo - L_hi)
                bL, bp = (L_lo, pos_lo) if abs(Ln - L_lo) < abs(Ln - L_hi) else (L_hi, pos_hi)
                pos = bp * (Ln / bL)
                L = Ln
            else:
                if P <= 1e-18:
                    dlnL = -0.005
                else:
                    dlnL = 0.5 * float(np.clip(((P / 0.55) - (pt / 0.55)) * 0.92, -0.04, 0.04))
                Ln = L * np.exp(dlnL)
                pos = pos * (Ln / L)
                L = Ln
            gt_cur = g_stop if abs(P - pt) < 0.12 * pt else max(1e-9, 1e-4 * pt)
            pos, U, P, gn, ct, ok = hs.min_hybrid(
                dim, N, hk, L, alpha, rad, pos, g_tol=gt_cur, lb_gtol=lb_g, lb_maxit=1500
            )
            if P > pt:
                if L_lo is None or L > L_lo:
                    L_lo, P_lo, pos_lo = L, P, pos.copy()
            else:
                if L_hi is None or L < L_hi:
                    L_hi, P_hi, pos_hi = L, P, pos.copy()
        if gn > g_stop:
            pos, U, P, gn, ct, ok = hs.min_hybrid(
                dim, N, hk, L, alpha, rad, pos, g_tol=g_stop, lb_gtol=max(1e-10, g_stop * 10), lb_maxit=2000
            )

        N_nr, r_nr, p_nr = hs.remove_rattlers(dim, N, hk, L, alpha, rad.copy(), pos.copy())
        if N_nr < max(50, int(0.5 * N)):
            continue
        ops = hs.make_ops_mmd(dim, N_nr, hk, L, alpha, r_nr, p_nr, build_lu=True)
        evals, vecs, _ = ops.low_modes(k=2)
        lam1 = float(evals[0])
        if lam1 <= 0.0 and N_nr == N:
            kick = 1e-4 * np.sqrt(max(pt, 1e-6)) / max(float(np.max(np.abs(vecs[0]))), 1e-6)
            pos_try = np.mod(p_nr + kick * vecs[0].reshape(N, dim), L)
            pos_try, U_t, P_t, gn_t, ct_t, ok_t = hs.min_hybrid(
                dim, N, hk, L, alpha, r_nr, pos_try, g_tol=g_stop, lb_gtol=lb_g, lb_maxit=1500
            )
            if gn_t <= max(1e-9, 1e-4 * pt) and abs(P_t - pt) <= 0.1 * pt:
                pos, rad, U, P, gn, ok = pos_try, r_nr, U_t, P_t, gn_t, ok_t
                N_nr, r_nr, p_nr = hs.remove_rattlers(dim, N, hk, L, alpha, rad.copy(), pos.copy())
                ops = hs.make_ops_mmd(dim, N_nr, hk, L, alpha, r_nr, p_nr, build_lu=True)
                evals, vecs, _ = ops.low_modes(k=2)
                lam1 = float(evals[0])

        is_pd = (lam1 > 0.0) and (gn <= max(1e-9, 1e-4 * pt))
        dz_iso = 2.0 * len(ops.ct["i"]) / N_nr - 4.0 + 2.0 / N_nr
        print(
            f"[gen] seed={seed} pt={pt:.0e} P={P:.4e} N_nr={N_nr} dz={dz_iso:.4f} "
            f"gn={gn:.2e} pd={int(is_pd)} w_min={np.sqrt(max(lam1, 0.0)):.3e} ({time.time()-tg:.1f}s)",
            flush=True,
        )
        records.append(dict(
            seed=int(seed), N=int(N), N_nr=int(N_nr), pt=float(pt), p=float(P),
            L=float(L), dz_iso=float(dz_iso), max_f=float(gn), lam1=float(lam1),
            w_min=float(np.sqrt(max(lam1, 0.0))), is_pd=int(is_pd),
            rad=r_nr.astype(np.float64), pos=p_nr.astype(np.float64),
        ))
    print(f"[gen] DONE seed={seed} ({len(records)} packings, {sum(r['is_pd'] for r in records)} PD) in {time.time()-t0:.1f}s", flush=True)
    return records


def save_packings_npz(path, records):
    records = sorted(records, key=lambda r: (r["seed"], -r["pt"]))
    npz = {}
    meta_keys = []
    for idx, r in enumerate(records):
        tag = f"s{r['seed']}_p{r['pt']:.0e}".replace("-", "m").replace("+", "p")
        meta_keys.append(tag)
        npz[f"{tag}__rad"] = r["rad"]
        npz[f"{tag}__pos"] = r["pos"]
        npz[f"{tag}__meta"] = np.array([
            r["seed"], r["N"], r["N_nr"], r["pt"], r["p"], r["L"],
            r["dz_iso"], r["max_f"], r["lam1"], r["w_min"], r["is_pd"]
        ], dtype=np.float64)
    npz["keys"] = np.array(meta_keys)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    np.savez_compressed(path, **npz)
    print(f"Saved {len(records)} packings to {path} ({os.path.getsize(path)/1e6:.2f} MB)", flush=True)


def load_packings_npz(path):
    d = np.load(path, allow_pickle=False)
    records = []
    for tag in d["keys"]:
        tag = str(tag)
        m = d[f"{tag}__meta"]
        records.append(dict(
            seed=int(round(m[0])), N=int(round(m[1])), N_nr=int(round(m[2])),
            pt=float(m[3]), p=float(m[4]), L=float(m[5]),
            dz_iso=float(m[6]), max_f=float(m[7]), lam1=float(m[8]),
            w_min=float(m[9]), is_pd=int(round(m[10])),
            rad=d[f"{tag}__rad"].astype(np.float64),
            pos=d[f"{tag}__pos"].astype(np.float64),
        ))
    return records


def process_packing_catalog(task):
    """Run Stage-2 spring-biasing catalog extraction on one saved PD packing."""
    rec, max_blocks_q, max_blocks_c, max_bias, spring_mode = task
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    if not rec["is_pd"]:
        return []
    t0 = time.time()
    seed, N, N_nr, pt, P, L = rec["seed"], rec["N"], rec["N_nr"], rec["pt"], rec["p"], rec["L"]
    ops = hs.make_ops_mmd(2, N_nr, True, L, 2.0, rec["rad"], rec["pos"], build_lu=True)
    evals, vecs, _ = ops.low_modes(k=2)
    if evals[0] <= 0.0:
        return []
    psi0 = vecs[0]
    w_min = float(np.sqrt(evals[0]))
    dz_iso = 2.0 * len(ops.ct["i"]) / N_nr - 4.0 + 2.0 / N_nr
    xi_blk = max(6.0, min(15.0, 2.0 / np.sqrt(max(dz_iso, 0.01))))

    cat_q = extract_catalog(
        ops, psi0, xi_block=xi_blk, max_blocks=max_blocks_q, max_bias=max_bias,
        kind="quartic", seed=seed * 100, spring_mode=spring_mode,
    )
    cat_c = extract_catalog(
        ops, psi0, xi_block=xi_blk, max_blocks=max_blocks_c, max_bias=max_bias,
        kind="cubic", seed=seed * 100 + 7, spring_mode=spring_mode,
    )
    rows = []
    for kind, cat in [("quartic", cat_q), ("cubic", cat_c)]:
        for item in cat:
            rows.append(dict(
                seed=seed, N=N, N_nr=N_nr, pt=pt, p=P, dz_iso=dz_iso, w_min=w_min,
                kind=kind, **item,
            ))
    wq = float(np.median([x["w_raw"] for x in cat_q])) if cat_q else np.nan
    wc = float(np.median([x["w_raw"] for x in cat_c])) if cat_c else np.nan
    print(
        f"[cat:{spring_mode}] s={seed} pt={pt:.0e} dz={dz_iso:.4f} xi_blk={xi_blk:.1f} "
        f"n_q={len(cat_q)} w_q={wq:.3e} n_c={len(cat_c)} w_c={wc:.3e} ({time.time()-t0:.1f}s)",
        flush=True,
    )
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-csv", default=os.path.join(WORKDIR, "data", "spring_bias_2d4k.csv"))
    ap.add_argument("--packings", default=os.path.join(WORKDIR, "data", "spring_bias_packings_2d4k.npz"))
    ap.add_argument("--from-packings", action="store_true",
                    help="Load existing packings archive instead of regenerating from scratch.")
    ap.add_argument("--gen-only", action="store_true",
                    help="Only generate and save packings archive, skip catalog extraction.")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--seeds", default=",".join(str(s) for s in DEFAULT_SEEDS))
    ap.add_argument("--N", type=int, default=DEFAULT_N)
    ap.add_argument("--max-blocks-q", type=int, default=DEFAULT_MAX_BLOCKS_Q)
    ap.add_argument("--max-blocks-c", type=int, default=DEFAULT_MAX_BLOCKS_C)
    ap.add_argument("--max-bias", type=int, default=DEFAULT_MAX_BIAS)
    ap.add_argument("--spring-mode", choices=["contact", "neighbor"], default="contact")
    args = ap.parse_args()

    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]
    t_start = time.time()

    if args.from_packings:
        records = load_packings_npz(args.packings)
        print(f"Loaded {len(records)} packings from {args.packings}", flush=True)
    else:
        tasks = [(s, args.N, DEFAULT_PRESSURES) for s in seeds]
        records = []
        if args.workers <= 1:
            for t in tasks:
                records.extend(generate_seed_packings(t))
        else:
            with ProcessPoolExecutor(max_workers=args.workers) as ex:
                for res in ex.map(generate_seed_packings, tasks):
                    records.extend(res)
        save_packings_npz(args.packings, records)

    if args.gen_only:
        print(f"Done --gen-only in {time.time()-t_start:.1f}s")
        return

    records = sorted(records, key=lambda r: (r["seed"], -r["pt"]))
    cat_tasks = [
        (r, args.max_blocks_q, args.max_blocks_c, args.max_bias, args.spring_mode)
        for r in records
    ]
    all_rows = []
    if args.workers <= 1:
        for ct in cat_tasks:
            all_rows.extend(process_packing_catalog(ct))
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for res in ex.map(process_packing_catalog, cat_tasks):
                all_rows.extend(res)

    fieldnames = [
        "seed", "N", "N_nr", "pt", "p", "dz_iso", "w_min", "kind",
        "w_raw", "Ne_raw", "xi1_raw", "xi2_raw", "n_springs",
        "ok_unb", "w_unb", "Ne_unb", "xi1_unb", "ov_unb", "ov_h0",
    ]
    os.makedirs(os.path.dirname(os.path.abspath(args.out_csv)), exist_ok=True)
    with open(args.out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(all_rows)
    print(f"Wrote {len(all_rows)} rows to {args.out_csv} in {time.time()-t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
