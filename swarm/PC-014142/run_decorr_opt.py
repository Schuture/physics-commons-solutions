"""Decorrelated (100*theta_s, ln10As - 2*tau) PyBOBYQA optimizer for PC-014142.

Eliminates the dominant CMB acoustic-scale (h vs omega_cdm / f_ede / log10_ac)
and amplitude-optical-depth (ln10As vs tau_reio) degeneracies by optimizing in
a smooth bijection of the physical parameters:
  - LCDM (d=6): [omega_b, omega_cdm, theta_s_100, ln10As_m2tau, n_s, tau_reio]
  - EDE  (d=9): [omega_b, omega_cdm_tilde, theta_s_100, ln10As_m2tau,
                 n_s_tilde, tau_reio, f_ede, log10_ac, theta_i]
    where:
      omega_cdm = omega_cdm_tilde + 0.11 * (f_ede - 0.105)
      ln10As    = ln10As_m2tau    + 2.0  * (tau_reio - 0.06)
      n_s       = n_s_tilde       + 0.18 * (f_ede - 0.105)
      100*theta_s = theta_s_100   (solved natively in AxiCLASS for exact h)

Evaluates the exact same uniform l_max_scalars=6505 BASE_PPS_KIDS objective as
run_joint_opt.py (P-ACT-L + DESI DR2 + Pantheon+SH0ES + KiDS-Legacy_bf) and
uses PyBOBYQA with npt = 2*d + 1 by default for full diagonal quadratic
modeling and reliable multi-start convergence testing.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pybobyqa

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if not (ROOT / ".tmp").is_dir():
    ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

from classy import Class
from ede_stageA_scan import compute_baryon_boost_grid
from ede_stageB_opt import kids_chi2_multi_boost_cached
from kids_legacy_xipm import KiDSLegacyXiPM
from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2
from run_joint_opt import (
    EDE_BOOST_REF,
    LOGT_GRID,
    SPECS as PHYS_SPECS,
    build_pars as build_phys_pars,
    compute_objective,
    eval_point as eval_phys_point,
)

# Decorrelated parameter specifications: (names, ref, scale, lo, hi)
DECORR_SPECS: Dict[str, Tuple[List[str], np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {
    "LCDM": (
        ["omega_b", "omega_cdm", "theta_s_100", "ln10As_m2tau", "n_s", "tau_reio"],
        np.array([0.02233, 0.1180, 1.04155, 3.054, 0.9695, 0.060]),
        np.array([0.00018, 0.0015, 0.00040, 0.012, 0.0045, 0.008]),
        np.array([0.0205, 0.102, 1.0350, 2.85, 0.91, 0.025]),
        np.array([0.0250, 0.150, 1.0480, 3.25, 1.05, 0.105]),
    ),
    "EDE": (
        [
            "omega_b",
            "omega_cdm_tilde",
            "theta_s_100",
            "ln10As_m2tau",
            "n_s_tilde",
            "tau_reio",
            "f_ede",
            "log10_ac",
            "theta_i",
        ],
        np.array([0.02265, 0.1281, 1.04100, 3.070, 0.9860, 0.060, 0.105, -3.56, 2.75]),
        np.array([0.00022, 0.0022, 0.00040, 0.012, 0.0055, 0.008, 0.025, 0.07, 0.15]),
        np.array([0.0205, 0.105, 1.0350, 2.85, 0.92, 0.025, 0.005, -3.95, 0.50]),
        np.array([0.0250, 0.155, 1.0480, 3.28, 1.05, 0.105, 0.220, -3.10, 3.05]),
    ),
}

F_EDE_PIVOT = 0.105
TAU_PIVOT = 0.060
C_OMEGA_F = 0.11
C_NS_F = 0.18


def decorr_to_class_pars(model: str, uvec: np.ndarray, lmax: int = 6505) -> Tuple[Dict[str, Any], Dict[str, float]]:
    names = DECORR_SPECS[model][0]
    u = {k: float(v) for k, v in zip(names, uvec)}
    tau = u["tau_reio"]
    ln10As = u["ln10As_m2tau"] + 2.0 * (tau - TAU_PIVOT)
    if model == "LCDM":
        omega_cdm = u["omega_cdm"]
        n_s = u["n_s"]
    elif model == "EDE":
        df = u["f_ede"] - F_EDE_PIVOT
        omega_cdm = u["omega_cdm_tilde"] + C_OMEGA_F * df
        n_s = u["n_s_tilde"] + C_NS_F * df
    else:
        raise ValueError(f"Unsupported model: {model}")

    pars: Dict[str, Any] = {
        "output": "tCl,pCl,lCl,mPk",
        "lensing": "yes",
        "l_max_scalars": lmax,
        "P_k_max_1/Mpc": 20.0,
        "z_max_pk": 6.0,
        "non linear": "hmcode",
        "hmcode_version": "2020",
        "omega_b": u["omega_b"],
        "omega_cdm": omega_cdm,
        "100*theta_s": u["theta_s_100"],
        "A_s": float(np.exp(ln10As) * 1e-10),
        "n_s": n_s,
        "tau_reio": tau,
        "N_ur": 2.0328,
        "N_ncdm": 1,
        "deg_ncdm": 1,
        "m_ncdm": 0.06,
        "T_ncdm": 0.71611,
    }
    phys_partial: Dict[str, float] = {
        "omega_b": u["omega_b"],
        "omega_cdm": omega_cdm,
        "ln10As": ln10As,
        "n_s": n_s,
        "tau_reio": tau,
    }
    if model == "EDE":
        pars.update({
            "scf_potential": "axion",
            "n_axion": 3.0,
            "log10_axion_ac": u["log10_ac"],
            "fraction_axion_ac": u["f_ede"],
            "scf_parameters": f"{u['theta_i']:.6f},0.0",
            "scf_tuning_index": 0,
            "do_shooting": "yes",
            "do_shooting_scf": "yes",
            "attractor_ic_scf": "no",
            "include_scf_in_delta_m": "yes",
            "include_scf_in_delta_cb": "yes",
            "scf_has_perturbations": "yes",
            "scf_evolve_as_fluid": "no",
            "scf_evolve_like_axionCAMB": "no",
        })
        phys_partial.update({
            "f_ede": u["f_ede"],
            "log10_ac": u["log10_ac"],
            "theta_i": u["theta_i"],
        })
    return pars, phys_partial


def phys_to_decorr(model: str, pdict: Dict[str, float], theta_s_100: Optional[float] = None) -> np.ndarray:
    if theta_s_100 is None:
        names_p = PHYS_SPECS[model][0]
        vec_p = np.array([float(pdict[k]) for k in names_p], dtype=float)
        pars = build_phys_pars(model, vec_p, lmax=6505)
        pars.update({"output": "", "lensing": "no"})
        for k in ("l_max_scalars", "non linear", "hmcode_version", "P_k_max_1/Mpc", "z_max_pk"):
            pars.pop(k, None)
        c = Class()
        c.set(pars)
        c.compute()
        theta_s_100 = float(c.theta_s_100())
        c.struct_cleanup()
        c.empty()

    tau = float(pdict["tau_reio"])
    ln10As_m2tau = float(pdict["ln10As"]) - 2.0 * (tau - TAU_PIVOT)
    if model == "LCDM":
        return np.array([
            float(pdict["omega_b"]),
            float(pdict["omega_cdm"]),
            float(theta_s_100),
            ln10As_m2tau,
            float(pdict["n_s"]),
            tau,
        ], dtype=float)
    elif model == "EDE":
        f_ede = float(pdict["f_ede"])
        df = f_ede - F_EDE_PIVOT
        return np.array([
            float(pdict["omega_b"]),
            float(pdict["omega_cdm"]) - C_OMEGA_F * df,
            float(theta_s_100),
            ln10As_m2tau,
            float(pdict["n_s"]) - C_NS_F * df,
            tau,
            f_ede,
            float(pdict["log10_ac"]),
            float(pdict["theta_i"]),
        ], dtype=float)
    raise ValueError(f"Unsupported model: {model}")


def eval_decorr(
    suite: CosmologyLikelihoodSuite,
    kl: KiDSLegacyXiPM,
    kb: np.ndarray,
    boosts: Dict[float, np.ndarray],
    model: str,
    uvec: np.ndarray,
    dataset: str,
) -> Dict[str, Any]:
    pars, phys_partial = decorr_to_class_pars(model, uvec, lmax=6505)
    # Guard physical bounds
    if not (0.095 <= phys_partial["omega_cdm"] <= 0.165):
        raise ValueError(f"omega_cdm out of bounds: {phys_partial['omega_cdm']}")
    if not (0.90 <= phys_partial["n_s"] <= 1.08):
        raise ValueError(f"n_s out of bounds: {phys_partial['n_s']}")
    if not (2.80 <= phys_partial["ln10As"] <= 3.35):
        raise ValueError(f"ln10As out of bounds: {phys_partial['ln10As']}")

    c = Class()
    c.set(pars)
    c.compute()

    h = float(c.h())
    th100 = float(c.theta_s_100())
    if not (0.60 <= h <= 0.80):
        c.struct_cleanup()
        c.empty()
        raise ValueError(f"h out of bounds: {h}")

    c2_pactl, comp = suite.profile_dataset_chi2(c, "P_ACT_L", lmax=6505)
    c2_pactl = float(c2_pactl)
    c2_desi = float(suite.desi_dr2.chi2(c))
    c2_pp = float(suite.pp.chi2(c))
    c2_pps = float(suite.pps.chi2(c))
    s8 = float(c.sigma8())
    Om = float(c.Omega_m())
    S8 = float(s8 * (Om / 0.3) ** 0.5)
    rs = float(c.rs_drag())
    c2_des_g = float(s8_prior_chi2(S8, "DES_Y6"))
    c2_kids_g = float(s8_prior_chi2(S8, "KiDS_Legacy"))

    c2_dmo = a_dmo = c2_bf = a_bf = logT_bf = None
    if "KIDS" in dataset:
        c2_dmo, a_dmo, c2_bf, logT_bf, a_bf = kids_chi2_multi_boost_cached(kl, c, kb, boosts, dz=None)

    c.struct_cleanup()
    c.empty()

    obj = compute_objective(dataset, c2_pactl, c2_desi, c2_pp, c2_pps, c2_dmo, c2_bf, c2_des_g)
    phys_params = dict(phys_partial)
    phys_params["h"] = h
    # Keep canonical parameter ordering
    phys_ordered = {k: float(phys_params[k]) for k in PHYS_SPECS[model][0]}
    decorr_ordered = {k: float(v) for k, v in zip(DECORR_SPECS[model][0], uvec)}

    return {
        "chi2_obj": obj,
        "model": model,
        "dataset": dataset,
        "k_params": len(PHYS_SPECS[model][0]),
        "params": phys_ordered,
        "decorr_params": decorr_ordered,
        "theta_s_100": th100,
        "h": h,
        "H0": h * 100.0,
        "Om": Om,
        "s8": s8,
        "S8": S8,
        "rs": rs,
        "c2_pactl": c2_pactl,
        "c2_desi": c2_desi,
        "c2_pp": c2_pp,
        "c2_pps": c2_pps,
        "c2_des_g": c2_des_g,
        "c2_kids_g": c2_kids_g,
        "c2_kids_dmo": float(c2_dmo) if c2_dmo is not None else None,
        "a_dmo": float(a_dmo) if a_dmo is not None else None,
        "c2_kids_bf": float(c2_bf) if c2_bf is not None else None,
        "logT_bf": float(logT_bf) if logT_bf is not None else None,
        "a_bf": float(a_bf) if a_bf is not None else None,
        "cal": {k: float(comp[k]) for k in ("low_tt", "low_ee", "plik_cut", "act_dr6", "prior_pa", "lensing", "A_planck", "A_act", "P_act") if k in comp},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--model", required=True, choices=["LCDM", "EDE"])
    ap.add_argument("--dataset", default="BASE_PPS_KIDS")
    ap.add_argument("--maxfun", type=int, default=80)
    ap.add_argument("--npt", type=int, default=0, help="0 => 2*d + 1")
    ap.add_argument("--rhobeg", type=float, default=0.6)
    ap.add_argument("--rhoend", type=float, default=0.02)
    ap.add_argument("--seed-decorr", default="", help="Comma-separated decorrelated vector")
    ap.add_argument("--seed-json", default="", help="JSON file with physical params dict")
    ap.add_argument("--out-dir", default=str(HERE / "stageB"))
    args = ap.parse_args()

    t0 = time.time()
    suite = CosmologyLikelihoodSuite(root=ROOT)
    kl = KiDSLegacyXiPM(n_ell=110, n_ell_fine=6000, n_z_int=88)
    boost_cache = ROOT / ".tmp" / "baryon_boost_grid_88.npz"
    if boost_cache.exists():
        npz = np.load(boost_cache)
        kb, zb = npz["kb"], npz["zb"]
        boosts = {float(lt): npz[f"b_{lt}"] for lt in LOGT_GRID}
    else:
        kb, zb, boosts = compute_baryon_boost_grid(kl, EDE_BOOST_REF, logT_grid=LOGT_GRID)
        boost_cache.parent.mkdir(parents=True, exist_ok=True)
        np.savez(boost_cache, kb=kb, zb=zb, **{f"b_{lt}": boosts[float(lt)] for lt in LOGT_GRID})

    # LCDM reference nl/lin ratio for final_verify KiDS_rat
    lcdm_base_f = HERE / "stageB" / "LCDM_BASE.json"
    lcdm_nl_over_lin = None
    if lcdm_base_f.exists():
        lb = json.loads(lcdm_base_f.read_text())["params"]
        p_ref = build_phys_pars("LCDM", np.array([lb[k] for k in PHYS_SPECS["LCDM"][0]]), lmax=2500)
        p_ref.update({"output": "mPk", "lensing": "no"})
        p_ref.pop("l_max_scalars", None)
        cref = Class()
        cref.set(p_ref)
        cref.compute()
        lcdm_nl_over_lin = np.array([
            [float(cref.pk(float(k), float(z))) / max(float(cref.pk_lin(float(k), float(z))), 1e-40) for k in kb]
            for z in zb
        ])
        cref.struct_cleanup()
        cref.empty()

    names, ref, scale, lo, hi = DECORR_SPECS[args.model]
    if args.seed_decorr:
        u0 = np.array([float(s) for s in args.seed_decorr.split(",")], dtype=float)
    elif args.seed_json and Path(args.seed_json).exists():
        sd = json.loads(Path(args.seed_json).read_text())
        u0 = phys_to_decorr(args.model, sd["params"])
    else:
        u0 = ref.copy()

    lb = (lo - ref) / scale
    ub = (hi - ref) / scale
    x0 = np.clip((u0 - ref) / scale, lb + 1e-4, ub - 1e-4)
    npt = args.npt if args.npt > 0 else 2 * len(x0) + 1

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{args.tag}.json"

    best: Dict[str, Any] = {"chi2_obj": 1e12}
    history: List[Dict[str, Any]] = []
    n_eval = [0]

    def obj(x):
        n_eval[0] += 1
        uvec = ref + scale * x
        try:
            res = eval_decorr(suite, kl, kb, boosts, args.model, uvec, args.dataset)
            val = res["chi2_obj"]
            if not np.isfinite(val):
                return 1e9
            hrec = {
                "eval": n_eval[0],
                "t_s": round(time.time() - t0, 1),
                "chi2_obj": round(val, 3),
                "H0": round(res["H0"], 3),
                "S8": round(res["S8"], 5),
                "theta_s_100": round(res["theta_s_100"], 6),
                "c2_pactl": round(res["c2_pactl"], 2),
                "c2_desi": round(res["c2_desi"], 2),
                "c2_pps": round(res["c2_pps"], 2),
                "c2_kids_bf": round(res["c2_kids_bf"], 2) if res["c2_kids_bf"] is not None else None,
                "c2_des_g": round(res["c2_des_g"], 2),
            }
            if args.model == "EDE":
                hrec["f_ede"] = round(res["params"]["f_ede"], 5)
                hrec["log10_ac"] = round(res["params"]["log10_ac"], 4)
                hrec["theta_i"] = round(res["params"]["theta_i"], 4)
            history.append(hrec)
            if val < best["chi2_obj"]:
                best.clear()
                best.update(res)
                best["tag"] = args.tag
                best["parameterization"] = "decorrelated_theta_s"
                best["seed_decorr"] = {k: float(v) for k, v in zip(names, u0)}
                best["npt"] = npt
                best["rhobeg"] = args.rhobeg
                best["rhoend"] = args.rhoend
                best["n_eval"] = n_eval[0]
                best["n_eval_best"] = n_eval[0]
                best["elapsed_s"] = round(time.time() - t0, 1)
                best["pybobyqa_flag"] = None
                best["history"] = history
                out_path.write_text(json.dumps(best, indent=2))
                extra = f" fEDE={res['params']['f_ede']:.4f} ac={res['params']['log10_ac']:.3f} th={res['params']['theta_i']:.3f}" if args.model == "EDE" else ""
                print(
                    f"  [{args.tag}] eval={n_eval[0]:3d}/{args.maxfun} t={best['elapsed_s']:6.1f}s BEST={val:.3f} "
                    f"H0={res['H0']:.3f} S8={res['S8']:.4f}{extra} | PACL={res['c2_pactl']:.2f} DESI={res['c2_desi']:.2f} "
                    f"PPS={res['c2_pps']:.2f} KiDS={res['c2_kids_bf']:.2f}",
                    flush=True,
                )
            elif n_eval[0] % 5 == 0:
                extra = f" fEDE={res['params']['f_ede']:.4f}" if args.model == "EDE" else ""
                print(
                    f"  [{args.tag}] eval={n_eval[0]:3d}/{args.maxfun} t={time.time()-t0:6.1f}s cur={val:.3f} "
                    f"H0={res['H0']:.2f}{extra} (best={best['chi2_obj']:.3f} @{best.get('n_eval_best')})",
                    flush=True,
                )
            return float(val)
        except Exception as e:
            print(f"  [{args.tag}] eval={n_eval[0]:3d} ERR: {str(e)[:140]}", flush=True)
            return 1e9

    print(
        f"START [{args.tag}] model={args.model} (d={len(x0)}, npt={npt}, decorr=100*theta_s) "
        f"dataset={args.dataset} maxfun={args.maxfun} rhobeg={args.rhobeg} rhoend={args.rhoend}",
        flush=True,
    )
    soln = pybobyqa.solve(
        obj,
        x0,
        bounds=(lb, ub),
        npt=npt,
        rhobeg=args.rhobeg,
        rhoend=args.rhoend,
        maxfun=args.maxfun,
        scaling_within_bounds=False,
        seek_global_minimum=False,
    )
    # Full exact physical verification via run_joint_opt.eval_point!
    phys_names = PHYS_SPECS[args.model][0]
    vec_b = np.array([best["params"][k] for k in phys_names], dtype=float)
    verified = eval_phys_point(
        suite, kl, kb, zb, boosts, args.model, vec_b, args.dataset,
        full_verify=True, lcdm_nl_over_lin=lcdm_nl_over_lin,
    )
    verified["tag"] = args.tag
    verified["parameterization"] = "decorrelated_theta_s"
    verified["seed_decorr"] = {k: float(v) for k, v in zip(names, u0)}
    verified["seed_eval1_H0"] = history[0]["H0"] if history else None
    verified["seed_eval1_chi2"] = history[0]["chi2_obj"] if history else None
    if args.model == "EDE" and history:
        verified["seed_eval1_f_ede"] = history[0]["f_ede"]
    verified["decorr_params"] = best["decorr_params"]
    verified["theta_s_100"] = best["theta_s_100"]
    verified["npt"] = npt
    verified["rhobeg"] = args.rhobeg
    verified["rhoend"] = args.rhoend
    verified["n_eval"] = int(n_eval[0])
    verified["n_eval_best"] = int(best["n_eval_best"])
    verified["pybobyqa_flag"] = int(soln.flag)
    verified["pybobyqa_msg"] = str(soln.msg)
    verified["opt_elapsed_s"] = round(time.time() - t0, 1)
    verified["history"] = history
    out_path.write_text(json.dumps(verified, indent=2))
    extra = f" fEDE={verified['params']['f_ede']:.5f} ac={verified['params']['log10_ac']:.4f} th={verified['params']['theta_i']:.4f}" if args.model == "EDE" else ""
    print(
        f"DONE [{args.tag}] flag={soln.flag} ({soln.msg}) evals={n_eval[0]} (best@{verified['n_eval_best']}, npt={npt}) "
        f"t={verified['opt_elapsed_s']:.0f}s | obj={verified['chi2_obj']:.3f} H0={verified['H0']:.3f} S8={verified['S8']:.4f} "
        f"rs={verified['rs']:.3f}{extra} | PACL={verified['c2_pactl']:.2f} SPT={verified['c2_spt']:.2f} DESI={verified['c2_desi']:.2f} "
        f"PPS={verified['c2_pps']:.2f} | dmo={verified['c2_kids_dmo']:.2f} bf={verified['c2_kids_bf']:.2f}(T={verified['logT_bf']},dz={verified['c2_kids_bf_dz']:.2f},12k={verified['c2_kids_bf_12k']:.2f}) "
        f"DESg={verified['c2_des_g']:.2f} | TOT_bf={verified['tot_pps_kids_bf']:.2f} TOT_bf+DY6={verified['tot_pps_kids_bf_desy6']:.2f}",
        flush=True,
    )


if __name__ == "__main__":
    main()
