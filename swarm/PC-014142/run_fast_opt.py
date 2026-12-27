"""Fast targeted lmax=6505 PyBOBYQA optimizer for PC-014142 remaining slots.

Uses exact P-ACT-L (l_max_scalars=6505, hmcode 2020) and checkpoints every new best
to submission/PC-014142/stageB/<TAG>.json, then verifies the final best with
SPT-3G D1, KiDS-Legacy DMO/bf/dz/ratio/linear, and 12k Bessel check.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict

import numpy as np
import pybobyqa

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if not (ROOT / ".tmp").is_dir():
    ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
if (ROOT / "submission" / "PC-003797").is_dir():
    sys.path.insert(0, str(ROOT / "submission" / "PC-003797"))

from classy import Class
from ede_stageA_scan import compute_baryon_boost_grid, kids_chi2_with_boost
from ede_stageB_opt import SPECS, build_pars, kids_chi2_multi_boost_cached
from kids_legacy_xipm import KiDSLegacyXiPM
from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2


def make_pars(model: str, vec: np.ndarray, fast_no_kids: bool = False) -> Dict[str, Any]:
    pars = build_pars(model, vec, lmax=6505, high_prec=False)
    if fast_no_kids:
        pars["P_k_max_1/Mpc"] = 8.0
        pars["z_max_pk"] = 4.0
    return pars


def eval_point(suite, kl, kb, zb, boosts, model, vec, dataset, full_verify=False):
    fast_no_kids = (not full_verify) and ("KIDS" not in dataset)
    pars = make_pars(model, vec, fast_no_kids=fast_no_kids)
    c = Class()
    c.set(pars)
    c.compute()
    if full_verify:
        comp = suite.evaluate_components(c, lmax=6505, profile_cal=True)
        c2_pactl = comp["low_tt"] + comp["low_ee"] + comp["plik_cut"] + comp["act_dr6"] + comp["prior_pa"] + comp["lensing"]
        c2_spt = comp["spt_d1"] + comp["prior_spt"]
        prior_spt = comp["prior_spt"]
    else:
        c2_pactl, comp = suite.profile_dataset_chi2(c, "P_ACT_L", lmax=6505)
        c2_spt = None
        prior_spt = None
    c2_desi = float(suite.desi_dr2.chi2(c))
    c2_pp = float(suite.pp.chi2(c))
    c2_pps = float(suite.pps.chi2(c))
    s8 = float(c.sigma8())
    Om = float(c.Omega_m())
    S8 = float(s8 * (Om / 0.3) ** 0.5)
    rs = float(c.rs_drag())
    h = float(c.h())
    c2_des_g = float(s8_prior_chi2(S8, "DES_Y6"))
    c2_kids_g = float(s8_prior_chi2(S8, "KiDS_Legacy"))

    c2_dmo = a_dmo = c2_bf = a_bf = logT_bf = None
    c2_bf_dz = a_bf_dz = dz_best = None
    c2_rat = a_rat = c2_lin = a_lin = None
    if ("KIDS" in dataset) or full_verify:
        c2_dmo, a_dmo, c2_bf, logT_bf, a_bf = kids_chi2_multi_boost_cached(kl, c, kb, boosts, dz=None)
    if full_verify:
        k_ref = np.geomspace(1e-4, 20.0, 130)
        z_ref = kl.z_int
        nl_over_lin = np.array([[float(c.pk(float(k), float(zz))) / max(float(c.pk_lin(float(k), float(zz))), 1e-40) for k in k_ref] for zz in z_ref])
        c2_rat, a_rat, _ = kl.chi2_profile_aia(c, pk_mode="ratio", pk_ref_ratio=(k_ref, z_ref, nl_over_lin), dz=None)
        c2_lin, a_lin, _ = kl.chi2_profile_aia(c, pk_mode="linear", dz=None)
        bmat = boosts[logT_bf]
        L = kl.nz_chol[0]
        from scipy.optimize import minimize

        def obj_dz(u):
            if np.any(np.abs(u) > 4.0):
                return 1e12
            cb, _, _ = kids_chi2_with_boost(kl, c, kb, zb, bmat, dz=L @ u)
            return cb + float(u @ u)

        res_dz = minimize(obj_dz, np.zeros(6), method="Powell", options={"xtol": 0.08, "ftol": 0.05, "maxiter": 2, "maxfev": 45})
        dz_cand = L @ res_dz.x
        c_dz, a_dz, _ = kids_chi2_with_boost(kl, c, kb, zb, bmat, dz=dz_cand)
        c_dz_tot = c_dz + kl.dz_prior_chi2(dz_cand)
        if c_dz_tot < c2_bf:
            c2_bf_dz, a_bf_dz, dz_best = float(c_dz_tot), float(a_dz), dz_cand.tolist()
        else:
            c2_bf_dz, a_bf_dz, dz_best = float(c2_bf), float(a_bf), [0.0] * 6

    c.struct_cleanup()
    c.empty()

    obj = c2_pactl + c2_desi + (c2_pps if "PPS" in dataset else c2_pp)
    if dataset.endswith("_KIDS"):
        obj += float(c2_bf)
    elif dataset.endswith("_KIDSDMO"):
        obj += float(c2_dmo)
    elif dataset.endswith("_DESY6"):
        obj += c2_des_g

    return {
        "chi2_obj": float(obj),
        "model": model,
        "dataset": dataset,
        "params": {k: float(v) for k, v in zip(SPECS[model][0], vec)},
        "h": h, "Om": Om, "s8": s8, "S8": S8, "rs": rs,
        "c2_pactl": float(c2_pactl), "c2_desi": c2_desi,
        "c2_pp": c2_pp, "c2_pps": c2_pps,
        "c2_des_g": c2_des_g, "c2_kids_g": c2_kids_g,
        "c2_kids_dmo": float(c2_dmo) if c2_dmo is not None else None,
        "a_dmo": float(a_dmo) if a_dmo is not None else None,
        "c2_kids_bf": float(c2_bf) if c2_bf is not None else None,
        "logT_bf": float(logT_bf) if logT_bf is not None else None,
        "a_bf": float(a_bf) if a_bf is not None else None,
        "c2_kids_rat": float(c2_rat) if c2_rat is not None else None,
        "a_rat": float(a_rat) if a_rat is not None else None,
        "c2_kids_lin": float(c2_lin) if c2_lin is not None else None,
        "a_lin": float(a_lin) if a_lin is not None else None,
        "c2_spt": float(c2_spt) if c2_spt is not None else None,
        "prior_spt": float(prior_spt) if prior_spt is not None else None,
        "c2_kids_bf_dz": c2_bf_dz,
        "a_bf_dz": a_bf_dz,
        "dz_best": dz_best,
        "cal": {k: float(comp[k]) for k in ("low_tt", "low_ee", "plik_cut", "act_dr6", "prior_pa", "lensing", "spt_d1", "A_planck", "A_act", "P_act") if k in comp},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--maxfun", type=int, default=26)
    ap.add_argument("--seed-json", default="")
    ap.add_argument("--override-log10G0", type=float, default=None)
    args = ap.parse_args()

    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"

    suite = CosmologyLikelihoodSuite(root=ROOT)
    kl = KiDSLegacyXiPM(n_ell=110, n_ell_fine=6000, n_z_int=88)
    ede_ref = {
        "omega_b": 0.02265, "omega_cdm": 0.130, "h": 0.715,
        "A_s": float(np.exp(3.076) * 1e-10), "n_s": 0.985, "tau_reio": 0.060,
        "N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06, "T_ncdm": 0.71611,
        "scf_potential": "axion", "n_axion": 3.0, "log10_axion_ac": -3.56, "fraction_axion_ac": 0.10,
        "scf_parameters": "2.75,0.0", "scf_tuning_index": 0,
        "do_shooting": "yes", "do_shooting_scf": "yes", "attractor_ic_scf": "no",
        "include_scf_in_delta_m": "yes", "include_scf_in_delta_cb": "yes",
        "scf_has_perturbations": "yes", "scf_evolve_as_fluid": "no", "scf_evolve_like_axionCAMB": "no",
    }
    kb, zb, boosts = compute_baryon_boost_grid(kl, ede_ref, logT_grid=(7.3, 7.6, 7.8, 8.0, 8.3))

    names, ref, scale, lo, hi = SPECS[args.model]
    if args.seed_json and Path(args.seed_json).exists():
        d = json.loads(Path(args.seed_json).read_text())
        if "params" in d:
            x0_phys = np.array([d["params"][k] for k in names], dtype=float)
        else:
            x0_phys = np.array(d[args.tag], dtype=float)
    else:
        sfile = HERE / "stageB_seeds.json"
        seeds = json.loads(sfile.read_text())
        x0_phys = np.array(seeds.get(args.tag, ref.tolist()), dtype=float)
    if args.override_log10G0 is not None and "log10_G0" in names:
        x0_phys[names.index("log10_G0")] = args.override_log10G0

    out_path = HERE / "stageB" / f"{args.tag}.json"
    x0 = np.clip((x0_phys - ref) / scale, (lo - ref) / scale + 1e-4, (hi - ref) / scale - 1e-4)
    lb = (lo - ref) / scale
    ub = (hi - ref) / scale

    best: Dict[str, Any] = {"chi2_obj": 1e12}
    n_eval = [0]
    t0 = time.time()

    def obj(x):
        n_eval[0] += 1
        vec = ref + scale * x
        try:
            res = eval_point(suite, kl, kb, zb, boosts, args.model, vec, args.dataset, full_verify=False)
            val = res["chi2_obj"]
            if not np.isfinite(val):
                return 1e9
            if val < best["chi2_obj"]:
                best.clear()
                best.update(res)
                best["n_eval"] = n_eval[0]
                best["elapsed_s"] = round(time.time() - t0, 1)
                best["tag"] = args.tag
                out_path.write_text(json.dumps(best, indent=2))
                kd = f"{res['c2_kids_bf']:.1f}(dmo:{res['c2_kids_dmo']:.1f})" if res["c2_kids_bf"] is not None else "n/a"
                print(f"  [{args.tag}] eval={n_eval[0]:3d} t={best['elapsed_s']:5.1f}s BEST={val:.2f} H0={res['h']*100:.2f} S8={res['S8']:.4f} PACL={res['c2_pactl']:.1f} DESI={res['c2_desi']:.1f} DESg={res['c2_des_g']:.2f} KiDS={kd}", flush=True)
            return float(val)
        except Exception as e:
            print(f"  [{args.tag}] eval={n_eval[0]:3d} ERR: {e}", flush=True)
            return 1e9

    npt_val = min(2 * len(x0) + 1, len(x0) + 3)
    pybobyqa.solve(obj, x0, bounds=(lb, ub), npt=npt_val, rhobeg=0.28, rhoend=0.02, maxfun=args.maxfun, scaling_within_bounds=False, seek_global_minimum=False)
    vec_b = np.array([best["params"][k] for k in names])
    verified = eval_point(suite, kl, kb, zb, boosts, args.model, vec_b, args.dataset, full_verify=True)
    verified["tag"] = args.tag
    verified["n_eval"] = n_eval[0]
    verified["opt_elapsed_s"] = round(time.time() - t0, 1)
    out_path.write_text(json.dumps(verified, indent=2))
    print(f"DONE [{args.tag}] ({verified['opt_elapsed_s']:.0f}s, {n_eval[0]} evals): obj={verified['chi2_obj']:.2f} H0={verified['h']*100:.2f} S8={verified['S8']:.4f} rs={verified['rs']:.2f} PACL={verified['c2_pactl']:.2f} SPT={verified['c2_spt']:.2f} DESI={verified['c2_desi']:.2f} PPS={verified['c2_pps']:.2f} KiDS_bf={verified['c2_kids_bf']:.2f}(dz:{verified['c2_kids_bf_dz']:.2f}) dmo={verified['c2_kids_dmo']:.2f} DESg={verified['c2_des_g']:.2f}", flush=True)


if __name__ == "__main__":
    main()
