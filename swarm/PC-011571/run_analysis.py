#!/usr/bin/env python3
"""Parallel batch spectral extraction + compact .npz saver for PC-011571."""
import argparse
import glob
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analyze2d as a2


def _worker(args):
    path, n_modes, n_bond, do_phm, phm_stride, pw_nmax = args
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    t0 = time.time()
    r = a2.analyze_single_config(
        path, n_modes=n_modes, n_bond=n_bond, do_phm=do_phm,
        phm_stride=phm_stride, dense_full=False, pw_nmax=pw_nmax,
    )
    dt = time.time() - t0
    return path, r, dt


def run_ensemble(pattern, out_npz, n_modes=160, n_bond=30, do_phm_count=0,
                 phm_stride=7.0, pw_nmax=6, workers=2, delete_bins_after=False):
    files = sorted(glob.glob(pattern))
    if not files:
        print(f"[WARN] No files matched {pattern}")
        return
    t_start = time.time()
    jobs = []
    for idx, fp in enumerate(files):
        do_phm = (idx < do_phm_count)
        jobs.append((fp, n_modes, n_bond, do_phm, phm_stride, pw_nmax))

    scalars = []
    cfg_idx_list, om_list, pr_list, wcr_list, prcr_list, sb_list = [], [], [], [], [], []
    wnpw2_list, wnpw4_list, wnpw6_list, wnpwb_list = [], [], [], []
    wap_list, wapd_list, wphm_list = [], [], []
    blam_list, phm_w_list = [], []
    # Aggregate plane-wave S(k, w) peak data
    pw_k_ref, pw_pol_ref, pw_cr_acc, pw_ov_acc, pw_wf_acc = None, None, [], [], []

    done = 0
    if workers <= 1:
        it_res = map(_worker, jobs)
    else:
        ex = ProcessPoolExecutor(max_workers=workers)
        it_res = ex.map(_worker, jobs)

    try:
        for idx, (fp, r, dt) in enumerate(it_res):
            done += 1
            scalars.append([
                r["N"], r["L"], r["E_per_N"], r["p"], r["sxx"], r["syy"], r["sxy"],
                r["frms"], r["psi6"], r["z_mean"], r["K"], r["G_simple"], r["G_pure"],
                r["C11"], r["C22"], r["C12"], r["C66"], r["cT"], r["cT2"], r["cL"],
                r["eh_min_sym"], r["eh_min_uni"], r["neg_count"],
            ])
            m = len(r["omegas"])
            cfg_idx_list.append(np.full(m, idx, dtype=np.int32))
            om_list.append(r["omegas"].astype(np.float64))
            pr_list.append(r["PR"].astype(np.float32))
            wcr_list.append(r["w_cr"].astype(np.float32))
            prcr_list.append(r["PR_cr"].astype(np.float32))
            sb_list.append(r["s_bond"].astype(np.float32))
            wnpw2_list.append(r["w_nonPW"].get("2", np.full(m, np.nan)).astype(np.float32))
            wnpw4_list.append(r["w_nonPW"].get("4", np.full(m, np.nan)).astype(np.float32))
            wnpw6_list.append(r["w_nonPW"].get("6", np.full(m, np.nan)).astype(np.float32))
            wnpwb_list.append(r["w_nonPW_band"].astype(np.float32))
            wap_list.append(r["w_Aproj"].astype(np.float32))
            wapd_list.append(r["w_Aproj_d"].astype(np.float32))
            wphm_list.append(r["w_PHM"].astype(np.float32))
            if len(r["blam"]) > 0:
                blam_list.append(r["blam"].astype(np.float64))
            if len(r["phm_freqs"]) > 0:
                phm_w_list.append(r["phm_freqs"].astype(np.float64))
            if pw_k_ref is None:
                pw_k_ref = r["pw_k"].astype(np.float64)
                pw_pol_ref = r["pw_pol"].astype(np.int32)
            if len(r["pw_k"]) == len(pw_k_ref):
                pw_cr_acc.append(r["pw_cr_val"])
                pw_ov_acc.append(r["pw_ov2_sum_per_pw"])
                pw_wf_acc.append(r["pw_w_first"])
    finally:
        if workers > 1:
            ex.shutdown(wait=True)

    sc = np.array(scalars, dtype=np.float64)
    os.makedirs(os.path.dirname(os.path.abspath(out_npz)), exist_ok=True)
    np.savez_compressed(
        out_npz,
        scalars=sc,
        scalar_cols=np.array([
            "N", "L", "E_per_N", "p", "sxx", "syy", "sxy", "frms", "psi6", "z_mean",
            "K", "G_simple", "G_pure", "C11", "C22", "C12", "C66", "cT", "cT2", "cL",
            "eh_min_sym", "eh_min_uni", "neg_count",
        ]),
        cfg_idx=np.concatenate(cfg_idx_list),
        omegas=np.concatenate(om_list),
        PR=np.concatenate(pr_list),
        w_cr=np.concatenate(wcr_list),
        PR_cr=np.concatenate(prcr_list),
        s_bond=np.concatenate(sb_list),
        w_nonPW_2=np.concatenate(wnpw2_list),
        w_nonPW_4=np.concatenate(wnpw4_list),
        w_nonPW_6=np.concatenate(wnpw6_list),
        w_nonPW_band=np.concatenate(wnpwb_list),
        w_Aproj=np.concatenate(wap_list),
        w_Aproj_d=np.concatenate(wapd_list),
        w_PHM=np.concatenate(wphm_list),
        blam=np.concatenate(blam_list) if blam_list else np.array([]),
        phm_freqs=np.concatenate(phm_w_list) if phm_w_list else np.array([]),
        phm_n_cfg=np.array([do_phm_count], dtype=np.int32),
        n_cfg=np.array([done], dtype=np.int32),
        pw_k=pw_k_ref if pw_k_ref is not None else np.array([]),
        pw_pol=pw_pol_ref if pw_pol_ref is not None else np.array([]),
        pw_cr_mean=np.mean(pw_cr_acc, axis=0) if pw_cr_acc else np.array([]),
        pw_ov_mean=np.mean(pw_ov_acc, axis=0) if pw_ov_acc else np.array([]),
        pw_wf_mean=np.mean(pw_wf_acc, axis=0) if pw_wf_acc else np.array([]),
    )
    if delete_bins_after:
        for fp in files[2:]:  # always keep first 2 configs for audit/repro!
            os.remove(fp)
    print(f"[saved] {out_npz}: n_cfg={done}, n_modes={len(np.concatenate(om_list))}, "
          f"n_phm={sum(len(x) for x in phm_w_list)}, e_IS={sc[:,2].mean():.6f}, "
          f"p={sc[:,3].mean():.4f}, cT={sc[:,17].mean():.4f}, cL={sc[:,19].mean():.4f}, "
          f"psi6={sc[:,8].mean():.4f}, neg_cfgs={int((sc[:,22]>0).sum())}, "
          f"eh_uni_unst={int((sc[:,21]<0).sum())}, wall={time.time()-t_start:.1f}s")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pattern", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-modes", type=int, default=160)
    ap.add_argument("--n-bond", type=int, default=30)
    ap.add_argument("--do-phm", type=int, default=0)
    ap.add_argument("--phm-stride", type=float, default=7.0)
    ap.add_argument("--pw-nmax", type=int, default=6)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--prune-bins", action="store_true")
    args = ap.parse_args()
    run_ensemble(args.pattern, args.out, args.n_modes, args.n_bond,
                 args.do_phm, args.phm_stride, args.pw_nmax, args.workers, args.prune_bins)
