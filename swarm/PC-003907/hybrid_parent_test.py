#!/usr/bin/env python3
"""Deduplicated parent-link and within-packing control test for PC-003907.

Tests whether quartic, cubic, and pseudo-harmonic (PHM) NQEs continue to
represent their specific hybridized parent harmonic vibrations (rather than
merely lying generically inside the low-frequency harmonic subspace).

Methodology:
- Reproduces the exact 2D harmonic decompression chains of hybrid_suite.py
  (N=1024 seeds 1..14 and N=4096 seeds 101..102, bit-for-bit matching
  data/main2d_pack.csv) plus loads the shipped independent 4-chain N=4096
  archive (data/spring_bias_packings_2d4k.npz, seeds 701..704).
- At every strictly positive-definite packing (verified with k=12 lowest modes)
  with p_target <= 1e-2:
  1. Computes lowest K=12 harmonic eigenmodes {psi_0, ..., psi_11}.
  2. Runs quartic, cubic, and PHM NQE minimization from seeds m=0,1,2
     (exact hybrid_suite.py protocol) and clusters converged NQEs by
     exact vector overlap |pi_a . pi_b| >= 0.99 so every distinct NQE can be
     counted strictly once (primary attribution: first-discovery seed m_first,
     completely blind to overlap; strictly unshared single-seed subset also
     flagged).
  3. Evaluates parent-specific metrics and multiple within-packing controls:
     - Direct parent overlap |pi_m . psi_m| vs:
       * other low harmonic modes j in {0,1,2}\\{m} and {0..5}\\{m},
       * closest-in-frequency other harmonic mode j_near in {0..11}\\{m},
       * other distinct seed-NQEs pi_{c'} in the same packing on psi_m,
       * distinct dipole-seeded NQEs pi_d in the same packing on psi_m.
     - Exact rank of parent seed m among {0,1,2}, {0..5}, and {0..11}.
     - Core-restricted (50% and 80% norm) cosine similarity and spatial
       enrichment ratio vs non-parent, frequency-neighbor, and swapped controls.
     - Plane-wave-subtracted (|k|=2pi/L and |k|<=sqrt(2)*2pi/L) alignment
       vs frequency-neighbor, swapped-NQE, and dipole-NQE controls.
     - 6-mode and 12-mode subspace projections for both matched and control
       NQEs (directly testing why sub6 alone is not parent-specific).

Usage:
  # Full regeneration (main2d N=1024 seeds 1..14 + N=4096 seeds 101..102 + archive 701..704):
  PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
    python3 hybrid_parent_test.py --workers 2
  # Fast check on shipped 4K archive only (~30s):
  PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \\
    python3 hybrid_parent_test.py --archive-only --workers 2
"""
import argparse
import csv
import itertools
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np

WORKDIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, WORKDIR)
import hybrid_suite as hs
import spring_bias_check as sbc

MAIN2D_PRESSURES = [1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]
K_LOW = 12
N_DIP_CTRL = 6
OV_DUP_THR = 0.99
OV_DIP_DIST_THR = 0.95


def build_plane_wave_bases(ops):
    """Build orthonormal bases Q8 (|k|=2pi/L) and Q16 (|k|<=sqrt(2)*2pi/L) in 2D."""
    L = ops.L
    pos = ops.pos
    N_nr = ops.N
    pw8, pw16 = [], []
    for kx, ky in [(1, 0), (0, 1), (1, 1), (1, -1)]:
        ph = 2.0 * np.pi * (kx * pos[:, 0] + ky * pos[:, 1]) / L
        for fn in (np.cos, np.sin):
            val = fn(ph)
            for pol in range(2):
                v = np.zeros((N_nr, 2), dtype=np.float64)
                v[:, pol] = val
                v = ops.proj_com(v.ravel())
                pw16.append(v)
                if kx * kx + ky * ky == 1:
                    pw8.append(v)
    Q8, _ = np.linalg.qr(np.column_stack(pw8))
    Q16, _ = np.linalg.qr(np.column_stack(pw16))
    return Q8, Q16


def core_metrics(z_nqe, vec_harm, N_nr, cidx):
    """Core-restricted cosine similarity and spatial enrichment ratio."""
    Z = z_nqe.reshape(N_nr, 2)[cidx]
    V = vec_harm.reshape(N_nr, 2)[cidx]
    n2_v = float(np.sum(V * V))
    enrich = n2_v * N_nr / len(cidx)
    denom = float(np.linalg.norm(Z)) * np.sqrt(n2_v)
    cos = abs(float(np.sum(Z * V))) / denom if denom > 1e-30 else 0.0
    return cos, enrich


def nonpw_cosine(v1, v2, Q):
    """Cosine similarity after projecting out plane-wave subspace Q."""
    p1 = v1 - Q @ (Q.T @ v1)
    p2 = v2 - Q @ (Q.T @ v2)
    d = float(np.linalg.norm(p1) * np.linalg.norm(p2))
    return abs(float(p1 @ p2)) / d if d > 1e-30 else np.nan


def get_core_indices(z_nqe, N_nr):
    """Top particles carrying 50% and 80% of |z_nqe|^2."""
    Z = z_nqe.reshape(N_nr, 2)
    n2 = np.sum(Z * Z, axis=1)
    ord_p = np.argsort(-n2)
    cs = np.cumsum(n2[ord_p])
    k50 = max(4, int(np.searchsorted(cs, 0.50)) + 1)
    k80 = max(8, int(np.searchsorted(cs, 0.80)) + 1)
    return ord_p[:k50], ord_p[:k80]


def analyze_packing(source, N, seed, pt, P, L, N_nr, rad_nr, pos_nr, n_seeds=3, n_dip=N_DIP_CTRL):
    """Run full parent-link and control diagnostics on one 2D harmonic packing."""
    ops = hs.make_ops_mmd(2, N_nr, True, L, 2.0, rad_nr, pos_nr, build_lu=True)
    nct = len(ops.ct["i"])
    dz_iso = 2.0 * nct / N_nr - 4.0 + 2.0 / N_nr
    mu, _, _ = ops.shear_modulus()
    rho = N_nr / (L ** 2)
    w_ph1 = 2.0 * np.pi * np.sqrt(max(mu, 0.0) / rho) / L if mu > 0 else np.nan

    evals, vecs, eres = ops.low_modes(k=K_LOW)
    lam1 = float(evals[0])
    if lam1 <= 0.0:
        return [], dict(source=source, N=N, seed=seed, pt=pt, dz_iso=dz_iso,
                        lam1_k12=lam1, mu=mu, is_pd_k12=0)

    omegas_h = np.sqrt(np.maximum(evals, 0.0))
    Ne_h = []
    for j in range(K_LOW):
        Vj = vecs[j].reshape(N_nr, 2)
        n2 = np.sum(Vj * Vj, axis=1)
        Ne_h.append(float((n2.sum() ** 2) / np.sum(n2 * n2)))

    Q8, Q16 = build_plane_wave_bases(ops)

    # Solve quartic, cubic, phm from m=0..n_seeds-1 (exact hybrid_suite.py protocol)
    seed_vecs = {k: [] for k in ("quartic", "cubic", "phm")}
    seed_stats = {k: [] for k in ("quartic", "cubic", "phm")}
    for m in range(n_seeds):
        z0 = vecs[m]
        rq = ops.minimize_nqe("quartic", z0, rtol=1e-10, max_iter=300)
        zq = rq["z"] if rq["ok"] else None
        init_c = zq if zq is not None else z0
        rc = ops.minimize_nqe("cubic", init_c, rtol=1e-10, max_iter=350)
        if not rc["ok"] and zq is not None:
            rc = ops.minimize_nqe("cubic", z0, rtol=1e-10, max_iter=350)
        zc = rc["z"] if rc["ok"] else None
        rp = ops.minimize_nqe("phm", z0, rtol=1e-10, max_iter=300)
        zp = rp["z"] if rp["ok"] else None

        for kind, zv in [("quartic", zq), ("cubic", zc), ("phm", zp)]:
            seed_vecs[kind].append(zv)
            if zv is not None:
                st = ops.analyze_mode(zv)
                seed_stats[kind].append(dict(omega=st["omega"], Ne=st["Ne"]))
            else:
                seed_stats[kind].append(None)

    # Dipole-seeded control NQEs in the same packing (deterministic seed)
    rng_d = np.random.default_rng(100000 * seed + 17 * N + 6 + int(round(-np.log10(pt) * 10)))
    dip_vecs = {k: [] for k in ("quartic", "cubic", "phm")}
    if nct > 0 and n_dip > 0:
        cidxs = rng_d.choice(nct, size=min(n_dip, nct), replace=False)
        for cidx in cidxs:
            u, _ = ops.dipole_response(int(cidx))
            rq = ops.minimize_nqe("quartic", u, rtol=1e-9, max_iter=250)
            zq = rq["z"] if rq["ok"] else None
            rc = ops.minimize_nqe("cubic", zq if zq is not None else u, rtol=1e-9, max_iter=300)
            zc = rc["z"] if rc["ok"] else None
            rp = ops.minimize_nqe("phm", u, rtol=1e-9, max_iter=250)
            zp = rp["z"] if rp["ok"] else None
            for kind, zv in [("quartic", zq), ("cubic", zc), ("phm", zp)]:
                if zv is not None and all(abs(float(zv @ v)) < OV_DUP_THR for v in dip_vecs[kind]):
                    dip_vecs[kind].append(zv)

    rows = []
    for kind in ("quartic", "cubic", "phm"):
        zs = seed_vecs[kind]
        sts = seed_stats[kind]
        # Cluster seeds by exact vector overlap >= 0.99
        clusters = []
        seed_to_cl = {}
        for m in range(n_seeds):
            z = zs[m]
            if z is None:
                continue
            placed = None
            for ci, cl in enumerate(clusters):
                if abs(float(z @ cl[0][1])) >= OV_DUP_THR:
                    cl.append((m, z, sts[m]))
                    placed = ci
                    break
            if placed is None:
                placed = len(clusters)
                clusters.append([(m, z, sts[m])])
            seed_to_cl[m] = placed

        # Precompute canonical vector and core indices for each cluster
        cl_rep = []
        for cl in clusters:
            z_rep = cl[0][1]
            c50, c80 = get_core_indices(z_rep, N_nr)
            ovs_rep = np.array([abs(float(z_rep @ vecs[j])) for j in range(K_LOW)])
            cl_rep.append(dict(
                first_m=cl[0][0],
                size=len(cl),
                z=z_rep,
                c50=c50,
                c80=c80,
                ovs=ovs_rep,
                sub6=float(np.sum(ovs_rep[:6] ** 2)),
                sub12=float(np.sum(ovs_rep[:K_LOW] ** 2)),
                best_seed_m=max([x[0] for x in cl], key=lambda mm: ovs_rep[mm]),
                best_seed_ov=float(max(ovs_rep[x[0]] for x in cl)),
            ))

        # Precompute dipole overlaps and cores
        dip_info = []
        for zd in dip_vecs[kind]:
            ovd = np.array([abs(float(zd @ vecs[j])) for j in range(K_LOW)])
            dc50, dc80 = get_core_indices(zd, N_nr)
            dip_info.append(dict(
                z=zd,
                c50=dc50,
                c80=dc80,
                ovs=ovd,
                sub6=float(np.sum(ovd[:6] ** 2)),
                sub12=float(np.sum(ovd[:K_LOW] ** 2)),
            ))

        # Exact within-packing permutation test over the r distinct first-discovery NQEs
        r_cl = len(cl_rep)
        perm_diag = perm_null = perm_max_off = perm_p = np.nan
        perm_id_best = -1
        if r_cl >= 2:
            M = np.array([[cl_rep[a]["ovs"][cl_rep[b]["first_m"]] ** 2 for b in range(r_cl)] for a in range(r_cl)])
            perm_diag = float(np.trace(M))
            perm_null = float(np.sum(M) / r_cl)
            n_ge = 0
            max_off = -1.0
            n_tot_p = 0
            for perm in itertools.permutations(range(r_cl)):
                n_tot_p += 1
                val = float(sum(M[a, perm[a]] for a in range(r_cl)))
                if val >= perm_diag - 1e-12:
                    n_ge += 1
                if perm != tuple(range(r_cl)) and val > max_off:
                    max_off = val
            perm_max_off = max_off
            perm_p = float(n_ge / n_tot_p)
            perm_id_best = int(perm_diag > max_off + 1e-12)

        for m in range(n_seeds):
            z = zs[m]
            if z is None:
                continue
            ci = seed_to_cl[m]
            cl_i = cl_rep[ci]
            st = sts[m]
            w_h = float(omegas_h[m])
            w_ratio = w_h / w_ph1 if (np.isfinite(w_ph1) and w_ph1 > 0) else np.nan
            w_nqe_ratio = st["omega"] / w_ph1 if (np.isfinite(w_ph1) and w_ph1 > 0) else np.nan

            ovs = np.array([abs(float(z @ vecs[j])) for j in range(K_LOW)])
            ov_own = float(ovs[m])
            sub6 = float(np.sum(ovs[:6] ** 2))
            sub12 = float(np.sum(ovs[:K_LOW] ** 2))
            rank3 = int(np.sum(ovs[:3] > ov_own)) + 1
            rank6 = int(np.sum(ovs[:6] > ov_own)) + 1
            rank12 = int(np.sum(ovs[:K_LOW] > ov_own)) + 1
            best_j12 = int(np.argmax(ovs))
            best_ov12 = float(ovs[best_j12])

            other3 = np.array([ovs[j] for j in range(3) if j != m])
            other6 = np.array([ovs[j] for j in range(6) if j != m])
            # Closest-in-frequency other harmonic mode among 0..11
            other_js = [j for j in range(K_LOW) if j != m]
            j_near = min(other_js, key=lambda j: abs(omegas_h[j] - w_h))
            ov_fnear = float(ovs[j_near])
            dw_fnear_rel = abs(float(omegas_h[j_near]) - w_h) / max(w_h, 1e-30)

            # Control 2: other distinct seed-NQEs in same packing evaluated on psi_m
            oth_cls = [cl_rep[cj] for cj in range(len(cl_rep)) if cj != ci]
            swap_ovs = [float(oc["ovs"][m]) for oc in oth_cls]
            swap_sub6 = [oc["sub6"] for oc in oth_cls]
            swap_sub12 = [oc["sub12"] for oc in oth_cls]

            # Control 3: distinct dipole NQEs in same packing evaluated on psi_m
            oth_dips = [di for di in dip_info if abs(float(di["z"] @ z)) < OV_DIP_DIST_THR]
            dip_ovs = [float(di["ovs"][m]) for di in oth_dips]
            dip_sub6 = [di["sub6"] for di in oth_dips]
            dip_sub12 = [di["sub12"] for di in oth_dips]

            # Core metrics on C50 and C80
            c50, c80 = get_core_indices(z, N_nr)
            c50_own, e50_own = core_metrics(z, vecs[m], N_nr, c50)
            c50_oth6 = [core_metrics(z, vecs[j], N_nr, c50) for j in range(6) if j != m]
            c50_fn, e50_fn = core_metrics(z, vecs[j_near], N_nr, c50)
            c50_swaps = [core_metrics(oc["z"], vecs[m], N_nr, oc["c50"]) for oc in oth_cls]

            c80_own, e80_own = core_metrics(z, vecs[m], N_nr, c80)
            c80_oth6 = [core_metrics(z, vecs[j], N_nr, c80) for j in range(6) if j != m]
            c80_fn, e80_fn = core_metrics(z, vecs[j_near], N_nr, c80)
            c80_swaps = [core_metrics(oc["z"], vecs[m], N_nr, oc["c80"]) for oc in oth_cls]
            c80_dips = [core_metrics(di["z"], vecs[m], N_nr, di["c80"]) for di in oth_dips]

            # Plane-wave-subtracted overlaps
            psi_pw8_wt = float(np.sum((Q8.T @ vecs[m]) ** 2))
            psi_pw16_wt = float(np.sum((Q16.T @ vecs[m]) ** 2))
            nqe_pw16_wt = float(np.sum((Q16.T @ z) ** 2))
            npw8_own = nonpw_cosine(z, vecs[m], Q8)
            npw16_own = nonpw_cosine(z, vecs[m], Q16)
            npw16_fn = nonpw_cosine(z, vecs[j_near], Q16)
            npw16_swap = [nonpw_cosine(oc["z"], vecs[m], Q16) for oc in oth_cls]
            npw16_dip = [nonpw_cosine(di["z"], vecs[m], Q16) for di in oth_dips]

            rows.append(dict(
                source=source, N=N, N_nr=N_nr, seed=seed, p_target=pt, p=P, L=L,
                dz_iso=dz_iso, mu=mu, w_ph1=w_ph1, kind=kind, mode_idx=m,
                cluster_id=ci, cluster_size=cl_i["size"], n_uniq_clusters=len(cl_rep),
                is_first_discovery=int(m == cl_i["first_m"]),
                is_unshared=int(cl_i["size"] == 1),
                is_max_ov_in_cluster=int(m == cl_i["best_seed_m"]),
                best_seed_in_cluster=cl_i["best_seed_m"],
                best_seed_ov=cl_i["best_seed_ov"],
                w_h=w_h, w_over_wph1=w_ratio, w_nqe=st["omega"], w_nqe_over_wph1=w_nqe_ratio,
                Ne_h=Ne_h[m], Ne_nqe=st["Ne"], Ne_ratio=st["Ne"] / Ne_h[m],
                ov_own=ov_own, ov2_own=ov_own * ov_own,
                sub6=sub6, sub12=sub12,
                sub6_excl_m=sub6 - ov_own * ov_own,
                sub12_excl_m=sub12 - ov_own * ov_own,
                rank3=rank3, rank6=rank6, rank12=rank12,
                best_j12=best_j12, best_ov12=best_ov12,
                ctrl_other3_med=float(np.median(other3)),
                ctrl_other3_max=float(np.max(other3)),
                ctrl_other6_med=float(np.median(other6)),
                ctrl_other6_max=float(np.max(other6)),
                ctrl_freq_near_j=j_near,
                ctrl_freq_near_dw_rel=dw_fnear_rel,
                ctrl_freq_near_ov=ov_fnear,
                n_other_seed_nqe=len(oth_cls),
                ctrl_swap_ov_med=float(np.median(swap_ovs)) if swap_ovs else np.nan,
                ctrl_swap_ov_max=float(np.max(swap_ovs)) if swap_ovs else np.nan,
                ctrl_swap_sub6_med=float(np.median(swap_sub6)) if swap_sub6 else np.nan,
                ctrl_swap_sub12_med=float(np.median(swap_sub12)) if swap_sub12 else np.nan,
                n_other_dip_nqe=len(oth_dips),
                ctrl_dip_ov_med=float(np.median(dip_ovs)) if dip_ovs else np.nan,
                ctrl_dip_sub6_med=float(np.median(dip_sub6)) if dip_sub6 else np.nan,
                ctrl_dip_sub12_med=float(np.median(dip_sub12)) if dip_sub12 else np.nan,
                k50=len(c50), k80=len(c80),
                core50_cos_own=c50_own,
                core50_cos_other6_med=float(np.median([x[0] for x in c50_oth6])),
                core50_cos_freqnear=c50_fn,
                core50_enrich_own=e50_own,
                core50_enrich_other6_med=float(np.median([x[1] for x in c50_oth6])),
                core50_cos_swap_med=float(np.median([x[0] for x in c50_swaps])) if c50_swaps else np.nan,
                core50_enrich_swap_med=float(np.median([x[1] for x in c50_swaps])) if c50_swaps else np.nan,
                core80_cos_own=c80_own,
                core80_cos_other6_med=float(np.median([x[0] for x in c80_oth6])),
                core80_cos_freqnear=c80_fn,
                core80_enrich_own=e80_own,
                core80_enrich_other6_med=float(np.median([x[1] for x in c80_oth6])),
                core80_enrich_freqnear=e80_fn,
                core80_cos_swap_med=float(np.median([x[0] for x in c80_swaps])) if c80_swaps else np.nan,
                core80_enrich_swap_med=float(np.median([x[1] for x in c80_swaps])) if c80_swaps else np.nan,
                core80_cos_dip_med=float(np.median([x[0] for x in c80_dips])) if c80_dips else np.nan,
                core80_enrich_dip_med=float(np.median([x[1] for x in c80_dips])) if c80_dips else np.nan,
                psi_pw8_wt=psi_pw8_wt, psi_pw16_wt=psi_pw16_wt, nqe_pw16_wt=nqe_pw16_wt,
                nonpw8_ov_own=npw8_own, nonpw16_ov_own=npw16_own,
                nonpw16_ov_freqnear=npw16_fn,
                nonpw16_ov_swap_med=float(np.median(npw16_swap)) if npw16_swap else np.nan,
                nonpw16_ov_dip_med=float(np.median(npw16_dip)) if npw16_dip else np.nan,
                perm_diag_sum=perm_diag,
                perm_null_mean=perm_null,
                perm_max_offdiag=perm_max_off,
                perm_exact_p=perm_p,
                perm_id_unique_best=perm_id_best,
            ))

    return rows, dict(source=source, N=N, seed=seed, pt=pt, dz_iso=dz_iso,
                      lam1_k12=lam1, mu=mu, is_pd_k12=1)


def run_main2d_seed(task):
    """Exact hybrid_suite.py decompression for one 2D harmonic chain, analyzing p<=1e-2."""
    N, seed, n_seeds, n_dip = task
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    t0 = time.time()
    dim, alpha, hk = 2, 2.0, True
    rng_g = np.random.default_rng(seed)
    rad = np.array([0.5] * (N // 2) + [0.7] * (N - N // 2), dtype=np.float64)
    rng_g.shuffle(rad)
    vpart = float(np.sum(np.pi * rad ** 2))
    L = (vpart / 1.02) ** 0.5
    pos = rng_g.uniform(0.0, L, size=(N, dim))
    pos, U, P, gn, ct, ok = hs.min_hybrid(
        dim, N, hk, L, alpha, rad, pos, g_tol=1e-9, lb_gtol=1e-6, lb_maxit=1500, use_newton=True
    )

    all_rows, meta_rows = [], []
    for pt in MAIN2D_PRESSURES:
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
                    dim, N, hk, L, alpha, rad, pos, g_tol=g_stop, lb_gtol=lb_g, lb_maxit=1500, use_newton=True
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
                dim, N, hk, L, alpha, rad, pos, g_tol=gt_cur, lb_gtol=lb_g, lb_maxit=1500, use_newton=True
            )
            if P > pt:
                if L_lo is None or L > L_lo:
                    L_lo, P_lo, pos_lo = L, P, pos.copy()
            else:
                if L_hi is None or L < L_hi:
                    L_hi, P_hi, pos_hi = L, P, pos.copy()
        if gn > g_stop:
            pos, U, P, gn, ct, ok = hs.min_hybrid(
                dim, N, hk, L, alpha, rad, pos, g_tol=g_stop, lb_gtol=max(1e-10, g_stop * 10), lb_maxit=2000, use_newton=True
            )

        # Reproduce exact saddle-kick branch of hybrid_suite.py so trajectory stays bit-for-bit identical!
        N_nr, rad_nr, pos_nr = hs.remove_rattlers(dim, N, hk, L, alpha, rad.copy(), pos.copy())
        if N_nr < max(50, int(0.5 * N)):
            continue
        ops_chk = hs.make_ops_mmd(dim, N_nr, hk, L, alpha, rad_nr, pos_nr, build_lu=True)
        ev6, vec6, _ = ops_chk.low_modes(k=6)
        lam1_k6 = float(ev6[0])
        if lam1_k6 <= 0.0 and N_nr == N:
            kick = 1e-4 * np.sqrt(max(pt, 1e-6)) / max(float(np.max(np.abs(vec6[0]))), 1e-6)
            pos_try = np.mod(pos_nr + kick * vec6[0].reshape(N, dim), L)
            pos_try, U_t, P_t, gn_t, ct_t, ok_t = hs.min_hybrid(
                dim, N, hk, L, alpha, rad_nr, pos_try, g_tol=g_stop, lb_gtol=lb_g, lb_maxit=1500, use_newton=True
            )
            if gn_t <= max(1e-9, 1e-4 * pt) and abs(P_t - pt) <= 0.1 * pt:
                pos, rad, U, P, gn, ok = pos_try, rad_nr, U_t, P_t, gn_t, ok_t
                N_nr, rad_nr, pos_nr = hs.remove_rattlers(dim, N, hk, L, alpha, rad.copy(), pos.copy())
                if N_nr < max(50, int(0.5 * N)):
                    continue
                ops_chk = hs.make_ops_mmd(dim, N_nr, hk, L, alpha, rad_nr, pos_nr, build_lu=True)
                ev6, vec6, _ = ops_chk.low_modes(k=6)
                lam1_k6 = float(ev6[0])

        is_pd_k6 = (lam1_k6 > 0.0) and (gn <= max(1e-9, 1e-4 * pt))
        if pt > 1e-2 or not is_pd_k6:
            continue

        rows, meta = analyze_packing("main2d", N, seed, pt, P, L, N_nr, rad_nr, pos_nr,
                                     n_seeds=n_seeds, n_dip=n_dip)
        meta["lam1_k6"] = lam1_k6
        all_rows.extend(rows)
        meta_rows.append(meta)

    n_pd12 = sum(m["is_pd_k12"] for m in meta_rows)
    print(f"[main2d] N={N} seed={seed}: {n_pd12}/{len(meta_rows)} PD(k=12) at p<=1e-2, {len(all_rows)} rows ({time.time()-t0:.1f}s)", flush=True)
    return all_rows, meta_rows


def run_archive_record(task):
    rec, n_seeds, n_dip = task
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    if not rec["is_pd"] or rec["pt"] > 1e-2:
        return [], None
    rows, meta = analyze_packing(
        "archive4k", rec["N"], rec["seed"], rec["pt"], rec["p"],
        rec["L"], rec["N_nr"], rec["rad"], rec["pos"],
        n_seeds=n_seeds, n_dip=n_dip,
    )
    return rows, meta


def write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out-csv", default=os.path.join(WORKDIR, "data", "hybrid_parent_test.csv"))
    ap.add_argument("--archive", default=os.path.join(WORKDIR, "data", "spring_bias_packings_2d4k.npz"))
    ap.add_argument("--archive-only", action="store_true")
    ap.add_argument("--skip-4k-main", action="store_true")
    ap.add_argument("--m6", action="store_true",
                    help="Extended m=0..5 phonon-band & exact permutation test (N=1024 seeds 1..14 + archive4k, writes data/hybrid_parent_m6.csv by default).")
    args = ap.parse_args()

    n_seeds = 6 if args.m6 else 3
    n_dip = 0 if args.m6 else N_DIP_CTRL
    out_csv = args.out_csv
    if args.m6 and out_csv == os.path.join(WORKDIR, "data", "hybrid_parent_test.csv"):
        out_csv = os.path.join(WORKDIR, "data", "hybrid_parent_m6.csv")

    t0 = time.time()
    all_rows = []
    all_meta = []

    if not args.archive_only:
        tasks = [(1024, s, n_seeds, n_dip) for s in range(1, 15)]
        if not args.skip_4k_main and not args.m6:
            tasks.extend([(4096, 101, n_seeds, n_dip), (4096, 102, n_seeds, n_dip)])
        print(f"Running {len(tasks)} main2d chains (n_seeds={n_seeds}, n_dip={n_dip}) with workers={args.workers}", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(run_main2d_seed, t) for t in tasks]
            for fut in as_completed(futs):
                rs, ms = fut.result()
                all_rows.extend(rs)
                all_meta.extend(ms)

    if os.path.exists(args.archive):
        recs = sbc.load_packings_npz(args.archive)
        recs_low = [(r, n_seeds, n_dip) for r in recs if r["is_pd"] and r["pt"] <= 1e-2]
        print(f"Running {len(recs_low)} archive4k packings (n_seeds={n_seeds}, n_dip={n_dip}) from {args.archive}", flush=True)
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for rs, m in ex.map(run_archive_record, recs_low):
                all_rows.extend(rs)
                if m is not None:
                    all_meta.append(m)

    all_rows.sort(key=lambda r: (r["source"], r["N"], r["seed"], -r["p_target"], r["kind"], r["mode_idx"]))
    write_csv(out_csv, all_rows)

    # Cross-check exact packing match against shipped data/main2d_pack.csv if present
    m2d_pack = os.path.join(WORKDIR, "data", "main2d_pack.csv")
    if not args.archive_only and os.path.exists(m2d_pack):
        ref_pk = {}
        with open(m2d_pack) as f:
            for r in csv.DictReader(f):
                ref_pk[(int(r["N"]), int(r["seed"]), float(r["p_target"]))] = r
        max_dz_err = 0.0
        max_L_err = 0.0
        n_matched = 0
        seen_pk = set()
        for r in all_rows:
            if r["source"] != "main2d":
                continue
            k = (r["N"], r["seed"], r["p_target"])
            if k in seen_pk or k not in ref_pk:
                continue
            seen_pk.add(k)
            n_matched += 1
            max_dz_err = max(max_dz_err, abs(r["dz_iso"] - float(ref_pk[k]["dz_iso"])))
            max_L_err = max(max_L_err, abs(r["L"] - float(ref_pk[k]["L"])))
        print(f"Exact match vs data/main2d_pack.csv: {n_matched} packings, max|ddz|={max_dz_err:.2e}, max|dL|={max_L_err:.2e}", flush=True)

    n_nonpd12 = [m for m in all_meta if not m["is_pd_k12"]]
    print(f"Wrote {len(all_rows)} rows to {out_csv} in {time.time()-t0:.1f}s (k=12 non-PD excluded: {len(n_nonpd12)}: {[(m['source'], m['N'], m['seed'], m['pt'], round(m['lam1_k12'], 8)) for m in n_nonpd12]})", flush=True)


if __name__ == "__main__":
    main()
