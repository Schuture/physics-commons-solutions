#!/usr/bin/env python3
"""Richard et al. (2023) Stage-2 spring-biasing QLE catalog extractor for harmonic spheres.
Eliminates the halo effect near unjamming so we can directly measure the BULK
characteristic NQE frequency omega_pi(delta z) and core size xi(delta z) (not just omega_min!).

Runs on 1 core (OMP_NUM_THREADS=1). Reuses PackingOps from nqe_solver.py and
min_hybrid / remove_rattlers from hybrid_suite.py."""
import csv, json, os, sys, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

WORKDIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, WORKDIR)
import nqe_solver as ns
import hybrid_suite as hs

def add_spring_to_hess(ops_base, spring_pairs):
    """Build biased PackingOps adding Hookean springs of stiffness kb=1.0 (unstrained, g1=0, g2=1)
    between particle pairs (i, j) in spring_pairs. Note: spring does not add prestress."""
    if not spring_pairs:
        return ops_base
    ct = ops_base.ct
    dim, N, L = ops_base.dim, ops_base.N, ops_base.L
    si = np.array([p[0] for p in spring_pairs], dtype=np.int64)
    sj = np.array([p[1] for p in spring_pairs], dtype=np.int64)
    sdx = ops_base.pos[sj] - ops_base.pos[si]
    sdx -= L * np.rint(sdx / L)
    sr = np.linalg.norm(sdx, axis=1)
    valid = sr > 1e-12
    si, sj, sdx, sr = si[valid], sj[valid], sdx[valid], sr[valid]
    kb = float(np.median(ct["g2"]))
    s_psi1 = np.zeros_like(sr)
    s_psi2 = kb / (sr * sr)
    # Build extra sparse matrix dH
    K = s_psi2[:, None, None] * (sdx[:, :, None] * sdx[:, None, :])
    rows, cols, vals = [], [], []
    for a in range(dim):
        ia, ja = si * dim + a, sj * dim + a
        for b in range(dim):
            ib, jb = si * dim + b, sj * dim + b
            kab = K[:, a, b]
            rows.extend([ia, ja, ia, ja])
            cols.extend([ib, jb, jb, ib])
            vals.extend([kab, kab, -kab, -kab])
    dH = sp.coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                       shape=(ops_base.ndof, ops_base.ndof)).tocsc()
    H_b = (ops_base.H + dH).tocsc()
    # Lightweight wrapper cloning ops_base with modified H + LU (springs affect kappa in cost,
    # NOT chi/tau/D of the underlying packing — exact Richard et al. 2023 biasing!)
    class BiasedOps(ns.PackingOps):
        pass
    bo = BiasedOps.__new__(BiasedOps)
    bo.dim = dim; bo.N = N; bo.ndof = ops_base.ndof
    bo.hk = ops_base.hk; bo.L = L; bo.alpha = ops_base.alpha
    bo.rad = ops_base.rad; bo.pos = ops_base.pos
    bo.ct = ct  # keep base contacts for D/chi/tau (only H is stiffened!)
    bo.H = 0.5 * (H_b + H_b.T)
    bo.dmax = float(bo.H.diagonal().max())
    bo.tvecs = ops_base.tvecs
    bo.shift_lu = 1e-13 * bo.dmax
    bo.lu = spla.splu((bo.H + bo.shift_lu * sp.eye(bo.ndof, format="csc")).tocsc(),
                      permc_spec="MMD_AT_PLUS_A")
    bo.hdiag = np.maximum(bo.H.diagonal(), 1e-14 * bo.dmax)
    # Override eval_scalars / eval_rhs so kappa uses bo.H (including biasing springs!)
    def _eval_scalars_b(z):
        _, t, c, D = ops_base.eval_scalars(z)
        k = float(z @ (bo.H @ z))
        return k, t, c, D
    def _eval_rhs_b(kind, z):
        _, denom, rhs = ops_base.eval_rhs(kind, z)
        k = float(z @ (bo.H @ z))
        return k, denom, rhs
    bo.eval_scalars = _eval_scalars_b
    bo.eval_rhs = _eval_rhs_b
    return bo

def extract_catalog(ops, xi_block=6.0, max_blocks=16, max_bias=10, kind="quartic", seed=0):
    """Harvest up to max_blocks spatially separated NQEs via Richard et al. 2023 spring biasing."""
    dim, N, L = ops.dim, ops.N, ops.L
    ct = ops.ct
    rng = np.random.default_rng(seed)
    n_side = max(2, int(np.round(L / xi_block)))
    # Sample block centers on grid, subsample up to max_blocks
    grid_1d = (np.arange(n_side) + 0.5) * (L / n_side)
    centers = np.array([(x, y) for x in grid_1d for y in grid_1d]) if dim == 2 else \
              np.array([(x, y, z) for x in grid_1d for y in grid_1d for z in grid_1d])
    if len(centers) > max_blocks:
        idx_c = rng.choice(len(centers), size=max_blocks, replace=False)
        centers = centers[idx_c]
    half_b = 0.75 * (L / n_side)  # slightly generous block half-width
    # Midpoints of contacts
    mids = np.mod(ops.pos[ct["i"]] + 0.5 * ct["dx"], L)

    catalog = []
    seen = []
    for ctr in centers:
        # Closest contact to center
        dr = mids - ctr
        dr -= L * np.rint(dr / L)
        cidx = int(np.argmin(np.sum(dr * dr, axis=1)))
        springs = []
        found = None
        for attempt in range(max_bias):
            bo = add_spring_to_hess(ops, springs)
            u, _ = bo.dipole_response(cidx)
            r = bo.minimize_nqe(kind, u, rtol=1e-8, max_iter=200)
            if not r["ok"]:
                break
            z = r["z"]
            # Check if core particle lies in block
            Z = z.reshape(N, dim)
            n2 = np.sum(Z * Z, axis=1)
            core_i = int(np.argmax(n2))
            dc = ops.pos[core_i] - ctr
            dc -= L * np.rint(dc / L)
            if np.max(np.abs(dc)) <= half_b:
                found = z
                break
            # Else stiffen the contact pair with largest longitudinal displacement inside mode core
            dz = Z[ct["j"]] - Z[ct["i"]]
            upar2 = (np.sum(ct["dx"] * dz, axis=1) / ct["r"]) ** 2
            # Wait: for buckling modes, perp motion dominates core! Stiffen pair with largest |z_ij|^2
            b = np.sum(dz * dz, axis=1)
            # Pick top contact not already in springs
            ord_b = np.argsort(-b)
            added = False
            for bi in ord_b[:20]:
                pair = (int(ct["i"][bi]), int(ct["j"][bi]))
                if pair not in springs:
                    springs.append(pair)
                    added = True
                    break
            if not added:
                break
        if found is None:
            continue
        # Evaluate on ORIGINAL (unbiased!) ops!
        if all(abs(float(found @ v)) < 0.9 for v in seen):
            seen.append(found)
            st = ops.analyze_mode(found)
            # Also refine slightly on unbiased ops? No, Richard 2023 evaluates unbiased frequency directly!
            # We ALSO record whether it sits at a local minimum of unbiased cost:
            r_unb = ops.minimize_nqe(kind, found, rtol=1e-9, max_iter=150)
            st_unb = ops.analyze_mode(r_unb["z"]) if r_unb["ok"] else None
            ov_unb = abs(float(found @ r_unb["z"])) if r_unb["ok"] else np.nan
            catalog.append(dict(
                w_raw=st["omega"], Ne_raw=st["Ne"], xi1_raw=st["xi1"], xi2_raw=st["xi2"],
                n_springs=len(springs),
                ok_unb=int(r_unb["ok"]),
                w_unb=st_unb["omega"] if st_unb else np.nan,
                Ne_unb=st_unb["Ne"] if st_unb else np.nan,
                xi1_unb=st_unb["xi1"] if st_unb else np.nan,
                ov_unb=ov_unb,
            ))
    return catalog

def run_check(out_csv):
    dim, N, alpha = 2, 4096, 2.0
    hk = True
    ps = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4]
    seeds = [701, 702, 703]
    rows = []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        rad = np.array([0.5] * (N // 2) + [0.7] * (N - N // 2), dtype=np.float64)
        rng.shuffle(rad)
        vpart = float(np.sum(np.pi * rad ** 2))
        L = (vpart / 1.02) ** 0.5
        pos = rng.uniform(0.0, L, size=(N, dim))
        pos, U, P, gn, ct, ok = hs.min_hybrid(dim, N, hk, L, alpha, rad, pos, g_tol=1e-9, lb_gtol=1e-6, lb_maxit=1500)
        for pt in ps:
            g_stop = max(1e-14, 1e-8 * pt)
            lb_g = max(1e-9, 1e-3 * pt)
            L_lo = P_lo = pos_lo = L_hi = P_hi = pos_hi = None
            if P > pt: L_lo, P_lo, pos_lo = L, P, pos.copy()
            else:      L_hi, P_hi, pos_hi = L, P, pos.copy()
            for outer in range(10):
                if abs(P - pt) <= 0.04 * pt and gn <= g_stop: break
                if L_lo is not None and L_hi is not None:
                    w = 0.5 if (P_hi <= 1e-20 or outer % 3 == 2) else float(np.clip((np.log(pt)-np.log(P_hi))/(np.log(P_lo)-np.log(P_hi)), 0.15, 0.85))
                    Ln = L_hi + w * (L_lo - L_hi)
                    bL, bp = (L_lo, pos_lo) if abs(Ln - L_lo) < abs(Ln - L_hi) else (L_hi, pos_hi)
                    pos = bp * (Ln / bL); L = Ln
                else:
                    dlnL = 0.5 * float(np.clip(((P/0.55) - (pt/0.55)) * 0.92, -0.04, 0.04))
                    Ln = L * np.exp(dlnL); pos = pos * (Ln / L); L = Ln
                pos, U, P, gn, ct, ok = hs.min_hybrid(dim, N, hk, L, alpha, rad, pos, g_tol=g_stop if abs(P-pt)<0.12*pt else max(1e-9,1e-4*pt), lb_gtol=lb_g, lb_maxit=1500)
                if P > pt:
                    if L_lo is None or L > L_lo: L_lo, P_lo, pos_lo = L, P, pos.copy()
                else:
                    if L_hi is None or L < L_hi: L_hi, P_hi, pos_hi = L, P, pos.copy()
            N_nr, r_nr, p_nr = hs.remove_rattlers(dim, N, hk, L, alpha, rad.copy(), pos.copy())
            ops = hs.make_ops_mmd(dim, N_nr, hk, L, alpha, r_nr, p_nr, build_lu=True)
            evals, _, _ = ops.low_modes(k=2)
            if evals[0] <= 0: continue
            dz_iso = 2 * len(ops.ct["i"]) / N_nr - 4 + 2 / N_nr
            xi_blk = max(6.0, min(15.0, 2.0 / np.sqrt(max(dz_iso, 0.01))))
            cat_q = extract_catalog(ops, xi_block=xi_blk, max_blocks=16, max_bias=8, kind="quartic", seed=seed*100)
            # Also check cubic seeded from catalog? Use kind="cubic" directly too!
            cat_c = extract_catalog(ops, xi_block=xi_blk, max_blocks=12, max_bias=8, kind="cubic", seed=seed*100+7)
            for kind, cat in [("quartic", cat_q), ("cubic", cat_c)]:
                for item in cat:
                    rows.append(dict(seed=seed, pt=pt, p=P, dz_iso=dz_iso, w_min=float(np.sqrt(evals[0])), kind=kind, **item))
            print(f"seed={seed} pt={pt:.0e} dz={dz_iso:.4f} xi_blk={xi_blk:.1f} n_q={len(cat_q)} w_q_med={np.median([x['w_raw'] for x in cat_q]) if cat_q else np.nan:.4e} n_c={len(cat_c)} w_c_med={np.median([x['w_raw'] for x in cat_c]) if cat_c else np.nan:.4e}", flush=True)
    if rows:
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader(); w.writerows(rows)

if __name__ == "__main__":
    out_csv = sys.argv[1] if len(sys.argv) > 1 else os.path.join(WORKDIR, "data", "spring_bias_2d4k.csv")
    run_check(out_csv)
