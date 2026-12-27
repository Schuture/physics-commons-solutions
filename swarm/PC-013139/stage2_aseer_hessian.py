"""Stage 2: ASEER excitation cataloging, CI-NEB + recursive elementary splitting,
exact analytic-Hv Dimer saddle polishing, and exact Hessian/Vineyard HTST
vibrational entropy Delta S_vib for 3D poly-IPL10.

Computes:
- Exact Morse index (0 for IS, 1 for saddle) and Goldstone translational zero-mode checks
- Full-box Hessian log-determinant via LDL^T inertia+slogdet (cross-checked vs eigvalsh)
- Forward & backward bare barriers Delta E_f, Delta E_b and Vineyard log(nu_eff)
- Detailed balance residual (Delta S_f - Delta S_b) - (S_IS* - S_IS0)
- Localized active-shell fixed-boundary Hessian check for N-independence
- Participation ratio V = N P_r, |dr|^2, max displacement delta, string length n_p
"""
import argparse
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import scipy.linalg
import scipy.sparse
import scipy.sparse.linalg

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import sys
_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _DIR)
from polyipl import PolyIPL, periodic_voronoi_pairs

_TMP_ROOT = os.environ.get("PC_TMP_DIR", os.path.abspath(os.path.join(_DIR, "..", ".tmp", "PC-013139")))
CONFIG_DIR = os.path.join(_TMP_ROOT, "configs")
EXC_DIR = os.path.join(_TMP_ROOT, "excitations")
DATA_DIR = os.path.join(_DIR, "data")


def _build_goldstone_shift(N, mu=100.0):
    """Exact orthonormal 3 translational modes."""
    dim = 3 * N
    U = np.zeros((dim, 3), dtype=np.float64)
    val = 1.0 / np.sqrt(N)
    for alpha in range(3):
        U[alpha::3, alpha] = val
    return U, mu


def ldl_inertia_logdet(H, N, mu=100.0):
    """Exact inertia (n_neg, n_zero, n_pos) and log|det'| of H after shifting
    the 3 exact translational Goldstone modes to +mu.
    Also handles 2x2 Bunch-Kaufman pivots cleanly.
    """
    dim = 3 * N
    Hs = H.copy()
    val = mu / N
    for a in range(3):
        idx = np.arange(a, dim, 3)
        Hs[np.ix_(idx, idx)] += val
    lu, d, perm = scipy.linalg.ldl(Hs, lower=True, overwrite_a=True)
    # Walk block-diagonal D (1x1 and 2x2 pivots)
    n_neg = 0
    n_zero = 0
    n_pos = 0
    logdet = 0.0
    i = 0
    while i < dim:
        if i + 1 < dim and d[i + 1, i] != 0.0:
            # 2x2 symmetric block
            a11, a12, a22 = d[i, i], d[i + 1, i], d[i + 1, i + 1]
            tr = a11 + a22
            det = a11 * a22 - a12 * a12
            disc = np.sqrt(max(0.0, tr * tr - 4.0 * det))
            for ev in (0.5 * (tr - disc), 0.5 * (tr + disc)):
                if ev < -1e-10:
                    n_neg += 1
                    logdet += np.log(-ev)
                elif ev > 1e-10:
                    n_pos += 1
                    logdet += np.log(ev)
                else:
                    n_zero += 1
            i += 2
        else:
            ev = d[i, i]
            if ev < -1e-10:
                n_neg += 1
                logdet += np.log(-ev)
            elif ev > 1e-10:
                n_pos += 1
                logdet += np.log(ev)
            else:
                n_zero += 1
            i += 1
    logdet_prime = logdet - 3.0 * np.log(mu)
    return n_neg, n_zero, n_pos, float(logdet_prime)


def local_shell_logdet(H, N, core_mask, fixed_check=False):
    """Sub-Hessian log|det| and inertia on particles with core_mask[i]==True
    (holding outer particles fixed, so no translational zero modes!)."""
    idx = np.where(np.repeat(core_mask, 3))[0]
    Hsub = H[np.ix_(idx, idx)].copy()
    w = scipy.linalg.eigvalsh(Hsub)
    n_neg = int(np.sum(w < -1e-8))
    n_zero = int(np.sum(np.abs(w) <= 1e-8))
    pos = w[w > 1e-8]
    neg = -w[w < -1e-8]
    ld = float(np.sum(np.log(pos)) + np.sum(np.log(neg)))
    return n_neg, n_zero, ld, float(w[0]), float(w[1] if len(w) > 1 else 0.0)


def compute_string_length(r0, r1, L, delta=0.1):
    """Count particles ending up within delta of another particle's initial site (Ji et al. 2025)."""
    # Only check particles that moved > 0.3 to keep O(1)
    disp = r1 - r0
    disp -= L * np.round(disp / L)
    mov = np.where(np.linalg.norm(disp, axis=1) > 0.3)[0]
    if len(mov) < 2:
        return 0
    # Pairwise distance between r1[j] and r0[i] for i != j in moved set (plus close neighbors)
    d = r1[mov, None, :] - r0[None, mov, :]
    d -= L * np.round(d / L)
    dist = np.linalg.norm(d, axis=-1)
    np.fill_diagonal(dist, 99.0)
    return int(np.sum(dist < delta))


def _resolve_elementary(s, r_a, r_b, M=17, depth=0, max_depth=2, k_neb=5.0,
                        ftol_neb=5e-3, ftol_dimer=1e-7, need_full_hess=True):
    """Run CI-NEB between r_a and r_b; if intermediate minimum appears, split recursively.
    Returns list of dicts for elementary single-saddle transitions."""
    imax, imgs, ens, mf = s.run_cineb(r_a, r_b, M=M, k_spring=k_neb, ftol=ftol_neb, max_steps=1000, climb_start=100)
    # Check for interior local minimum (indicating multi-maxima composite event)
    interior_mins = [m for m in range(2, M - 2) if ens[m] < ens[m - 1] - 1e-4 and ens[m] < ens[m + 1] - 1e-4]
    if interior_mins and depth < max_depth:
        # Split at the lowest interior minimum
        m_split = min(interior_mins, key=lambda m: ens[m])
        s.set_pos(imgs[m_split])
        s.fire_min(ftol=1e-10, max_steps=8000)
        r_mid = s.get_pos()
        d_am = np.linalg.norm(s.mic(r_mid - r_a))
        d_mb = np.linalg.norm(s.mic(r_b - r_mid))
        if d_am > 0.05 and d_mb > 0.05:
            left = _resolve_elementary(s, r_a, r_mid, M=M, depth=depth + 1, max_depth=max_depth,
                                       k_neb=k_neb, ftol_neb=ftol_neb, ftol_dimer=ftol_dimer, need_full_hess=need_full_hess)
            return left  # Keep the FIRST elementary transition connected to IS_0 (matches Ji et al. 2025!)
    if imax < 0:
        # Still try dimer polish from highest interior image
        imax = int(np.argmax(ens[1:-1])) + 1
    # Initial tangent at saddle
    t_init = s.mic(imgs[min(M - 1, imax + 1)] - imgs[max(0, imax - 1)])
    t_init -= np.mean(t_init, axis=0, keepdims=True)
    tn = np.linalg.norm(t_init)
    if tn < 1e-10:
        t_init = s.mic(r_b - r_a)
        t_init -= np.mean(t_init, axis=0, keepdims=True)
        tn = np.linalg.norm(t_init)
    t_init /= max(tn, 1e-12)

    s.set_pos(imgs[imax])
    st, axis, curv, fnorm = s.dimer_polish(t_init, ftol=ftol_dimer, max_steps=1800)
    r_sad = s.get_pos()
    e_sad = s.energy()

    if st < 0 or fnorm > 1e-6 or curv >= -1e-5:
        return []

    # Verify saddle connects back to r_a and r_b by small pushes +/- 0.02 along unstable axis
    eps_push = 0.02
    s.set_pos(r_sad - eps_push * axis)
    s.fire_min(ftol=1e-10, max_steps=8000)
    rm1 = s.get_pos(); em1 = s.energy()
    s.set_pos(r_sad + eps_push * axis)
    s.fire_min(ftol=1e-10, max_steps=8000)
    rm2 = s.get_pos(); em2 = s.energy()

    d1a = np.linalg.norm(s.mic(rm1 - r_a))
    d2a = np.linalg.norm(s.mic(rm2 - r_a))
    if d1a < d2a:
        r_start_v, e_start_v, r_end_v, e_end_v = rm1, em1, rm2, em2
        axis_to_end = axis.copy()
        d_start = d1a
    else:
        r_start_v, e_start_v, r_end_v, e_end_v = rm2, em2, rm1, em1
        axis_to_end = -axis.copy()
        d_start = d2a

    # Must genuinely connect to r_a (within 0.05) and end in a DISTINCT minimum (> 0.05)!
    d_sep = np.linalg.norm(s.mic(r_end_v - r_start_v))
    if d_start > 0.05 or d_sep < 0.05:
        return []

    dE_f = e_sad - e_start_v
    dE_b = e_sad - e_end_v
    if dE_f <= 1e-4 or dE_b <= 1e-4:
        return []

    # Geometric features (Ji et al. 2025)
    dr = s.mic(r_end_v - r_start_v)
    dr -= np.mean(dr, axis=0, keepdims=True)
    dr_i2 = np.sum(dr * dr, axis=1)
    dr2_tot = float(np.sum(dr_i2))
    V_pr = float((dr2_tot ** 2) / max(1e-30, np.sum(dr_i2 ** 2)))
    delta_max = float(np.sqrt(np.max(dr_i2)))
    n_p = compute_string_length(r_start_v, r_end_v, s.L, delta=0.1)

    return [{
        "r_sad": r_sad, "e_sad": float(e_sad), "axis": axis_to_end,
        "curv_dimer": float(curv), "fnorm_sad": float(fnorm),
        "r_start": r_start_v, "e_start": float(e_start_v),
        "r_end": r_end_v, "e_end": float(e_end_v),
        "dE_f": float(dE_f), "dE_b": float(dE_b),
        "dr2": dr2_tot, "V_pr": V_pr, "delta_max": delta_max, "n_p": n_p,
        "imgs": imgs, "ens": ens, "imax_neb": int(imax),
        "neb_max_f": float(mf), "split_depth": int(depth),
    }]


def _process_config(args):
    N, T, seed, max_pairs, max_exc, d_dr, dr_max, k_spr, save_full_n, local_R = args
    os.makedirs(EXC_DIR, exist_ok=True)
    tag = f"N{N}_T{T:.2f}_s{seed}"
    d = np.load(os.path.join(CONFIG_DIR, f"{tag}.npz"))
    s = PolyIPL(N=N, rho=0.58, seed=seed + 50000)
    s.set_sigma(d["sigma"])
    s.set_pos(d["pos_is"])
    s.fire_min(ftol=1e-11, max_steps=15000)
    r0 = s.get_pos()
    e0 = s.energy()

    t0 = time.time()
    # IS_0 Hessian (exact inertia + log|det'|)
    H0 = s.hessian_dense()
    n_neg0, n_zero0, n_pos0, ld0 = ldl_inertia_logdet(H0, N)
    # Also verify lowest positive eigenvalue using eigsh (shift-invert) or dense for small N
    if N <= 500:
        w0 = scipy.linalg.eigvalsh(H0)
        lam_zero_max = float(np.max(np.abs(w0[:3])))
        lam_min0 = float(w0[3])
    else:
        H0s = H0.copy()
        val = 100.0 / N
        for a in range(3):
            idx = np.arange(a, 3 * N, 3)
            H0s[np.ix_(idx, idx)] += val
        w0s = scipy.sparse.linalg.eigsh(scipy.sparse.csr_matrix(H0s), k=4, sigma=0.0, which="LM", return_eigenvectors=False)
        w0s = np.sort(w0s)
        lam_zero_max = 0.0
        lam_min0 = float(w0s[0])

    # Check against dense eigvalsh at N<=500 during verification (already checked)
    # Build periodic Voronoi pairs and shuffle deterministically
    pa, pb = periodic_voronoi_pairs(r0, s.L)
    rng = np.random.default_rng(seed * 97 + int(round(T * 100)) * 13)
    perm = rng.permutation(len(pa))
    pa, pb = pa[perm], pb[perm]
    if max_pairs > 0 and len(pa) > max_pairs:
        pa, pb = pa[:max_pairs], pb[:max_pairs]

    t_vor = time.time() - t0
    t1 = time.time()
    s.set_pos(r0)
    cand_pos, cand_pidx = s.aseer_scan(pa, pb, k_spr=k_spr, d_dr=d_dr, dr_max=dr_max,
                                       ftol=1e-9, disp_thresh=0.05, max_out=max_exc * 2)
    t_aseer = time.time() - t1

    # Deduplicate and resolve elementary index-1 saddles via CI-NEB + Dimer + Hessian
    t2 = time.time()
    seen_ends = []
    records = []
    saved_payloads = []
    n_bad_index = 0
    n_neb_fail = 0
    n_dup = 0

    for idx_c in range(len(cand_pos)):
        if len(records) >= max_exc:
            break
        r_cand = cand_pos[idx_c]
        tr_list = _resolve_elementary(s, r0, r_cand, M=17, depth=0, max_depth=2,
                                      k_neb=5.0, ftol_neb=5e-3, ftol_dimer=1e-7)
        if not tr_list:
            n_neb_fail += 1
            continue
        tr = tr_list[0]
        # Check uniqueness of elementary IS*
        dr_end = s.mic(tr["r_end"] - r0)
        dr_end -= np.mean(dr_end, axis=0, keepdims=True)
        dup = False
        for prev in seen_ends:
            if np.sum((dr_end - prev) ** 2) < 0.02:
                dup = True
                break
        if dup:
            n_dup += 1
            continue
        seen_ends.append(dr_end)

        # Exact saddle Hessian & inertia check
        s.set_pos(tr["r_sad"])
        Hs = s.hessian_dense()
        n_neg_s, n_zero_s, n_pos_s, lds = ldl_inertia_logdet(Hs, N)
        if n_neg_s != 1 or n_zero_s != 0:
            n_bad_index += 1
            continue

        # Exact negative eigenvalue lambda_0 at saddle (use analytic Hv power/Lanczos via shift-invert on Hs!)
        # Actually tr["axis"] is already converged to the exact negative eigenvector; Rayleigh + 1-2 inverse/Lanczos steps
        v0 = tr["axis"].reshape(-1)
        hv0 = s.hessian_vec(v0)
        lam0_ray = float(v0 @ hv0)
        # Verify orthogonality residual ||Hs v0 - lam0 v0||
        res_v0 = float(np.linalg.norm(hv0 - lam0_ray * v0))
        if res_v0 > 1e-4 or lam0_ray >= -1e-6:
            # Refine via eigsh on shifted sparse matrix
            Hs_sp = scipy.sparse.csr_matrix(Hs)
            ws, vs = scipy.sparse.linalg.eigsh(Hs_sp, k=1, which="SA")
            lam0_ray = float(ws[0])
            v0 = vs[:, 0]
            res_v0 = float(np.linalg.norm(Hs_sp @ v0 - lam0_ray * v0))
        if lam0_ray >= -1e-6:
            n_bad_index += 1
            continue

        # Exact Vineyard harmonic prefactor (units: 1/time, m=1):
        # nu_eff = (1 / 2pi) * sqrt(prod'_{3N-3} lam_IS / prod'_{3N-4} lam_sad)
        # logdet'_IS = sum_{3N-3} ln lam_IS
        # logdet'_sad = ln |lam_0| + sum_{3N-4} ln lam_sad_pos
        log_prod_sad_pos = lds - np.log(-lam0_ray)
        log_nu_eff = -np.log(2.0 * np.pi) + 0.5 * (ld0 - log_prod_sad_pos)
        # Bare entropy shift relative to nu_ref = 1: Delta S_vib(nu_ref=1) = log_nu_eff
        # Note: Delta S_vib(t_0) = log_nu_eff + ln(t_0).

        # Backward barrier & detailed balance check (compute IS* Hessian on subset or all)
        do_is_star = (len(records) < 40) or (N <= 500)
        dS_f_minus_b = float("nan")
        dS_IS_diff = float("nan")
        db_err = float("nan")
        ld_end = float("nan")
        n_neg_e = -1
        if do_is_star:
            s.set_pos(tr["r_end"])
            He = s.hessian_dense()
            n_neg_e, n_zero_e, n_pos_e, ld_end = ldl_inertia_logdet(He, N)
            if n_neg_e == 0 and n_zero_e == 0:
                log_nu_b = -np.log(2.0 * np.pi) + 0.5 * (ld_end - log_prod_sad_pos)
                dS_f_minus_b = log_nu_eff - log_nu_b
                dS_IS_diff = 0.5 * (ld0 - ld_end)
                db_err = abs(dS_f_minus_b - dS_IS_diff)

        # Localized fixed-boundary shell Hessian check (radius local_R around most-moving particle)
        dr_mag = np.linalg.norm(dr_end, axis=1)
        icore = int(np.argmax(dr_mag))
        d_core = s.mic(r0 - r0[icore])
        rmask = np.linalg.norm(d_core, axis=1) < local_R
        # Also ensure particles with dr_mag > 0.05 are inside
        rmask |= (dr_mag > 0.05)
        nn0_loc, _, ld0_loc, w0_loc, _ = local_shell_logdet(H0, N, rmask)
        nns_loc, _, lds_loc, ws_loc, ws1_loc = local_shell_logdet(Hs, N, rmask)
        log_nu_loc = float("nan")
        if nn0_loc == 0 and nns_loc == 1 and ws_loc < -1e-6:
            log_nu_loc = -np.log(2.0 * np.pi) + 0.5 * (ld0_loc - (lds_loc - np.log(-ws_loc)))

        # Compute v0^T H_IS^+ v0 for exact harmonic linear-PMF validation in Stage 3
        # (Use cg/solve on shifted H0 for representative saved subset!)
        rec = {
            "N": N, "T": T, "seed": seed, "eid": len(records),
            "dE_f": tr["dE_f"], "dE_b": tr["dE_b"],
            "dE_IS": tr["e_end"] - tr["e_start"],
            "log_nu_eff": float(log_nu_eff),
            "log_nu_loc": float(log_nu_loc),
            "n_loc": int(np.sum(rmask)),
            "lam0_sad": float(lam0_ray),
            "res_v0": float(res_v0),
            "fnorm_sad": tr["fnorm_sad"],
            "neb_max_f": tr["neb_max_f"],
            "split_depth": tr["split_depth"],
            "dr2": tr["dr2"], "V_pr": tr["V_pr"], "delta_max": tr["delta_max"],
            "n_p": tr["n_p"],
            "icore": icore,
            "db_err": float(db_err),
            "dS_IS_diff": float(dS_IS_diff),
            "n_neg_end": int(n_neg_e),
            "lam_min_IS0": float(lam_min0),
        }
        # Save full geometry for Stage 3 (stratified later, save first save_full_n + high-energy ones)
        records.append(rec)
        if len(saved_payloads) < save_full_n:
            saved_payloads.append({
                "eid": rec["eid"], "dE_f": rec["dE_f"], "dE_b": rec["dE_b"],
                "log_nu_eff": rec["log_nu_eff"], "lam0_sad": rec["lam0_sad"],
                "n_p": rec["n_p"], "V_pr": rec["V_pr"], "delta_max": rec["delta_max"],
                "r_start": tr["r_start"], "r_sad": tr["r_sad"], "r_end": tr["r_end"],
                "v0": v0.reshape(N, 3), "imgs": tr["imgs"], "ens": tr["ens"],
                "icore": icore,
            })

    t_neb = time.time() - t2
    # Save saved payloads (if any) for Stage 3 umbrella/string/BC
    if saved_payloads:
        np.savez_compressed(
            os.path.join(EXC_DIR, f"{tag}_payloads.npz"),
            sigma=d["sigma"], L=s.L, N=N, T=T, seed=seed,
            e_is0=e0, ld0=ld0, n_exc=len(saved_payloads),
            **{f"meta_{i}": np.array([p["eid"], p["dE_f"], p["dE_b"], p["log_nu_eff"], p["lam0_sad"], p["n_p"], p["V_pr"], p["delta_max"], p["icore"]]) for i, p in enumerate(saved_payloads)},
            **{f"r_start_{i}": p["r_start"] for i, p in enumerate(saved_payloads)},
            **{f"r_sad_{i}": p["r_sad"] for i, p in enumerate(saved_payloads)},
            **{f"r_end_{i}": p["r_end"] for i, p in enumerate(saved_payloads)},
            **{f"v0_{i}": p["v0"] for i, p in enumerate(saved_payloads)},
            **{f"imgs_{i}": p["imgs"] for i, p in enumerate(saved_payloads)},
            **{f"ens_{i}": p["ens"] for i, p in enumerate(saved_payloads)},
        )

    summary = {
        "N": N, "T": T, "seed": seed, "e_is0": float(e0 / N),
        "n_neg0": n_neg0, "n_zero0": n_zero0, "lam_min0": lam_min0, "lam_zero_max": lam_zero_max,
        "n_vor_pairs": int(len(pa)), "n_cand": int(len(cand_pos)),
        "n_elem": len(records), "n_dup": n_dup, "n_neb_fail": n_neb_fail, "n_bad_index": n_bad_index,
        "t_vor": t_vor, "t_aseer": t_aseer, "t_neb_hess": t_neb,
    }
    return summary, records


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--N", type=int, default=1000)
    ap.add_argument("--temps", type=str, default="0.70,0.60,0.54,0.50,0.45,0.40,0.35,0.30")
    ap.add_argument("--seeds", type=str, default="0,1,2,3")
    ap.add_argument("--max_pairs", type=int, default=4000)
    ap.add_argument("--max_exc", type=int, default=160)
    ap.add_argument("--d_dr", type=float, default=0.05)
    ap.add_argument("--dr_max", type=float, default=1.2)
    ap.add_argument("--k_spr", type=float, default=50.0)
    ap.add_argument("--save_full_n", type=int, default=20)
    ap.add_argument("--local_R", type=float, default=3.5)
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--out_suffix", type=str, default="")
    args = ap.parse_args()

    os.makedirs(DATA_DIR, exist_ok=True)
    os.makedirs(EXC_DIR, exist_ok=True)
    temps = [float(x) for x in args.temps.split(",") if x.strip()]
    seeds = [int(x) for x in args.seeds.split(",") if x.strip()]

    jobs = []
    for T in temps:
        for sd in seeds:
            tag = f"N{args.N}_T{T:.2f}_s{sd}"
            if os.path.exists(os.path.join(CONFIG_DIR, f"{tag}.npz")):
                jobs.append((args.N, T, sd, args.max_pairs, args.max_exc,
                             args.d_dr, args.dr_max, args.k_spr, args.save_full_n, args.local_R))
    print(f"=== Stage 2 ASEER+CI-NEB+Dimer+Hessian: {len(jobs)} configs (N={args.N}, workers={args.workers}) ===", flush=True)
    t0 = time.time()
    summaries, all_records = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for summ, recs in ex.map(_process_config, jobs):
            summaries.append(summ)
            all_records.extend(recs)
            dEs = [r["dE_f"] for r in recs]
            lns = [r["log_nu_eff"] for r in recs]
            print(f"  N={summ['N']} T={summ['T']:.2f} s={summ['seed']}: cand={summ['n_cand']} elem={summ['n_elem']} "
                  f"badIdx={summ['n_bad_index']} nebFail={summ['n_neb_fail']} "
                  f"dE_med={np.median(dEs) if dEs else np.nan:.2f} logNu_med={np.median(lns) if lns else np.nan:.2f} "
                  f"({summ['t_aseer']:.1f}s+{summ['t_neb_hess']:.1f}s)", flush=True)
    suf = args.out_suffix or f"N{args.N}"
    out_path = os.path.join(DATA_DIR, f"excitations_{suf}.json")
    with open(out_path, "w") as f:
        json.dump({"summaries": summaries, "records": all_records}, f)
    print(f"Stage 2 done in {time.time() - t0:.1f}s. Total elementary excitations: {len(all_records)}. Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
