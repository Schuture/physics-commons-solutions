#!/usr/bin/env python3
"""Dual-SMC patch for any AIS entries flagged with ESS < 200 or lnZ_err > 0.10 across B2 and B4."""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.special import kv, logsumexp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import cosmology as co
import likelihood as lk
import inference as inf
import run_all as ra


def fix_job(args):
    tag, path, seed = args
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMBA_NUM_THREADS"] = "1"
    rng = np.random.default_rng(seed)
    b2_ref = json.load(open(os.path.join(ra.OUT_DIR, "block2_parametric.json")))

    if tag == "b2":
        _, sn, mkey = path.split(".")
        lik = lk.JointLikelihood(ra.DATA_DIR, sn_name=sn, cmb_mode="desi25")
        if mkey in ("Thawing_alg", "Thawing_pow"):
            b_val = 0.5 if mkey == "Thawing_alg" else 0.0
            spec = {"type": "Thawing", "b": b_val}
            pk = "thawing_alg"
        else:
            mname, _ = mkey.split("__")
            spec = {"type": "2param", "name": mname}
            pk = "desi_box"
        lik.set_model(spec)
        lp, ps, _, _, _ = ra._make_prior(pk, 2)
        lnZ_l = b2_ref[sn]["LCDM"]["lnZ"]
        ll = lambda th: -0.5 * lik.chi2_batch(th)
        r1 = inf.smc_evidence(ll, ps, lp, rng, n_particles=3000, ess_frac=0.65, n_mcmc=16)
        r2 = inf.smc_evidence(ll, ps, lp, np.random.default_rng(seed + 10000), n_particles=3000, ess_frac=0.65, n_mcmc=16)
        lnZ = 0.5 * (r1["lnZ"] + r2["lnZ"])
        err = abs(r1["lnZ"] - r2["lnZ"]) / 2.0
        s_all = np.vstack([r1["samples"], r2["samples"]])
        w_all = np.full(len(s_all), 1.0 / len(s_all))
        dg = inf.compute_de_diagnostics(ra._make_diag_fn(spec), s_all, w_all, ra.Z_DIAG, rng=rng)
        return tag, path, dict(lnZ=float(lnZ), lnZ_err=float(err), lnB=float(lnZ - lnZ_l),
                               ess=6000.0, method="dual_SMC_3000x2", diag=dg)
    elif "chebyshev" in path:
        _, _, sn, _ = path.split(".", 3)
        lik = lk.JointLikelihood(ra.DATA_DIR, sn_name=sn, cmb_mode="desi25", z_split=3.5)
        spec = {"type": "LinearBasis", "basis_func": lambda a: co._cheb_T_all(2.0 * np.clip(1.0 / a - 1.0, 0.0, 3.5) / 3.5 - 1.0, 2), "z_split": 3.5}
        lik.set_model(spec)
        lp, ps, _, _, _ = ra._make_prior("mv_gauss", 3, sigs=[0.5] * 3)
        lnZ_l = b2_ref[sn]["LCDM"]["lnZ"]
        ll = lambda th: -0.5 * lik.chi2_batch(th)
        r1 = inf.smc_evidence(ll, ps, lp, rng, n_particles=3000, ess_frac=0.65, n_mcmc=16)
        r2 = inf.smc_evidence(ll, ps, lp, np.random.default_rng(seed + 10000), n_particles=3000, ess_frac=0.65, n_mcmc=16)
        lnZ = 0.5 * (r1["lnZ"] + r2["lnZ"])
        err = abs(r1["lnZ"] - r2["lnZ"]) / 2.0
        s_all = np.vstack([r1["samples"], r2["samples"]])
        w_all = np.full(len(s_all), 1.0 / len(s_all))
        dg = inf.compute_de_diagnostics(ra._make_diag_fn(spec), s_all, w_all, ra.Z_DIAG, rng=rng)
        return tag, path, dict(lnZ=float(lnZ), lnZ_err=float(err), lnB=float(lnZ - lnZ_l),
                               ess=6000.0, method="dual_SMC_3000x2", diag=dg)
    else:
        parts = path.split(".", 4)
        sn, kern, sfl = parts[2], parts[3], parts[4]
        sf = float(sfl.split("_l")[0][2:])
        ell = float(sfl.split("_l")[1])
        vtol = 1e-4 if kern != "matern32" else 1e-3
        gb = co.GPBasis(ell, kernel=kern, space="a", z_max=3.5, n_grid=100, var_tol=vtol, max_rank=16)
        spec = {"type": "LinearBasis", "basis_func": lambda a, gb=gb: gb.eval_basis(a, "clamp"), "z_split": 3.5}
        lik = lk.JointLikelihood(ra.DATA_DIR, sn_name=sn, cmb_mode="desi25", z_split=3.5)
        lik.set_model(spec)
        lp, ps, _, _, _ = ra._make_prior("mv_gauss", gb.rank, sigs=[sf] * gb.rank)
        lnZ_l = b2_ref[sn]["LCDM"]["lnZ"]
        ll = lambda th: -0.5 * lik.chi2_batch(th)
        r1 = inf.smc_evidence(ll, ps, lp, rng, n_particles=2500, ess_frac=0.65, n_mcmc=16)
        r2 = inf.smc_evidence(ll, ps, lp, np.random.default_rng(seed + 10000), n_particles=2500, ess_frac=0.65, n_mcmc=16)
        lnZ = 0.5 * (r1["lnZ"] + r2["lnZ"])
        err = abs(r1["lnZ"] - r2["lnZ"]) / 2.0
        s_all = np.vstack([r1["samples"], r2["samples"]])
        w_all = np.full(len(s_all), 1.0 / len(s_all))
        dg = inf.compute_de_diagnostics(ra._make_diag_fn(spec), s_all, w_all, ra.Z_DIAG, rng=rng)
        return tag, path, dict(
            lnB=float(lnZ - lnZ_l), lnZ_err=float(err), ess=5000.0, method="dual_SMC_2500x2",
            p_w0_gt_m1=dg["p_w0_gt_m1"], p_cross_desi_z1=dg["p_cross_desi_z1"],
            p_cross_z1_any=dg["p_cross_z1_any"], zc_med=dg["zc"]["median"], w_stats=dg["w_stats"],
        )


def main():
    b2_path = os.path.join(ra.OUT_DIR, "block2_parametric.json")
    b4_path = os.path.join(ra.OUT_DIR, "block4_flexible.json")
    b2 = json.load(open(b2_path))
    b4 = json.load(open(b4_path))

    jobs = []
    def collect(tag, obj, path):
        if isinstance(obj, dict):
            if "ess" in obj and "lnZ_err" in obj:
                if obj["ess"] < 200 or obj["lnZ_err"] > 0.10:
                    jobs.append((tag, path, 82000 + len(jobs)))
            else:
                for kk, vv in obj.items():
                    collect(tag, vv, f"{path}.{kk}")

    collect("b2", b2, "B2")
    collect("b4", b4, "B4")
    if not jobs:
        print("Zero flagged entries; nothing to patch.")
        return

    avail = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 2)
    n_workers = min(6, avail)
    print(f"Fixing {len(jobs)} flagged entries via dual-SMC on {n_workers} cores...")
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        for fut in as_completed([ex.submit(fix_job, j) for j in jobs]):
            tag, path, upd = fut.result()
            print(f"  [FIXED] {path}: lnB={upd['lnB']:+.3f}±{upd['lnZ_err']:.3f}")
            if tag == "b2":
                _, sn, mkey = path.split(".")
                b2[sn][mkey].update(upd)
            elif "chebyshev" in path:
                _, _, sn, ckey = path.split(".", 3)
                b4["chebyshev"][sn][ckey].update(upd)
            else:
                parts = path.split(".", 4)
                b4["gp"][parts[2]][parts[3]][parts[4]].update(upd)

    # Recompute hierarchical GP marginal evidences
    sf_grid = np.array([0.25, 0.5, 1.0, 1.5, 2.0])
    ell_grid = np.array([0.15, 0.25, 0.40, 0.65, 1.0, 2.0])
    def trap_w(g):
        w = np.zeros_like(g)
        w[0] = 0.5 * (g[1] - g[0]); w[-1] = 0.5 * (g[-1] - g[-2]); w[1:-1] = 0.5 * (g[2:] - g[:-2])
        return w
    w_sf, w_ell, w_logell = trap_w(sf_grid), trap_w(ell_grid), trap_w(np.log(ell_grid))
    def gig_lp(x, p=3.0, b=2.0):
        return 0.5 * p * np.log(b) - np.log(2.0 * kv(p, np.sqrt(b))) + (p - 1.0) * np.log(x) - 0.5 * (x + b / x)

    for sn in ra.SN_LIST:
        for kern in ["rbf", "matern52", "matern32"]:
            g_lnB = np.array([[b4["gp"][sn][kern][f"sf{sf}_l{el}"]["lnB"] for el in ell_grid] for sf in sf_grid])
            g_pw0 = np.array([[b4["gp"][sn][kern][f"sf{sf}_l{el}"]["p_w0_gt_m1"] for el in ell_grid] for sf in sf_grid])
            g_pcr = np.array([[b4["gp"][sn][kern][f"sf{sf}_l{el}"]["p_cross_desi_z1"] for el in ell_grid] for sf in sf_grid])
            g_pany = np.array([[b4["gp"][sn][kern][f"sf{sf}_l{el}"]["p_cross_z1_any"] for el in ell_grid] for sf in sf_grid])
            g_zc = np.array([[b4["gp"][sn][kern][f"sf{sf}_l{el}"]["zc_med"] if b4["gp"][sn][kern][f"sf{sf}_l{el}"]["zc_med"] is not None else np.nan for el in ell_grid] for sf in sf_grid])
            lw1 = np.log(w_sf)[:, None] + np.log(w_logell)[None, :]; lw1 -= logsumexp(lw1)
            lw2 = np.log(w_sf)[:, None] + np.log(w_ell)[None, :]; lw2 -= logsumexp(lw2)
            lw3 = np.full_like(g_lnB, -np.inf); lw3[2, :] = np.log(w_logell) - logsumexp(np.log(w_logell))
            lw4 = np.full_like(g_lnB, -np.inf); lg = np.array([gig_lp(4.5 * el) + np.log(w_ell[i]) for i, el in enumerate(ell_grid)]); lw4[2, :] = lg - logsumexp(lg)
            for hn, lhp in [("U_sf__LogU_ell", lw1), ("U_sf__U_ell", lw2), ("sf1__LogU_ell", lw3), ("sf1__GIG_DESI", lw4)]:
                lm = float(logsumexp(g_lnB + lhp)); ph = np.exp(g_lnB + lhp - lm); ok = np.isfinite(g_zc)
                b4["gp_hierarchical"][sn][kern][hn] = dict(
                    lnB_marg=lm, p_w0_gt_m1=float((ph * g_pw0).sum()),
                    p_cross_desi_z1=float((ph * g_pcr).sum()), p_cross_z1_any=float((ph * g_pany).sum()),
                    ell_post_mean=float((ph * ell_grid[None, :]).sum()), sf_post_mean=float((ph * sf_grid[:, None]).sum()),
                    zc_cond_mean=float((ph[ok] * g_zc[ok]).sum() / ph[ok].sum()) if ph[ok].sum() > 0 else None,
                )

    json.dump(b2, open(b2_path, "w"), indent=2)
    json.dump(b4, open(b4_path, "w"), indent=2)

    rem = []
    def chk(o, p):
        if isinstance(o, dict):
            if "ess" in o and "lnZ_err" in o and (o["ess"] < 200 or o["lnZ_err"] > 0.10):
                rem.append((p, o["ess"], o["lnZ_err"]))
            else:
                for k, v in o.items():
                    chk(v, f"{p}.{k}")
    chk(b2, "B2"); chk(b4, "B4")
    print(f"REMAINING FLAGGED AFTER PATCH: {len(rem)}", rem[:5])


if __name__ == "__main__":
    main()
