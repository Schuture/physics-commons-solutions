"""Converged uniform l_max_scalars=6505 PyBOBYQA joint optimizer & verifier for PC-014142.

Optimizes LCDM, pure Axion EDE (n=3), and EDE+IDM-DR (NADM n=0, f_idm=1) on the
exact same joint likelihood:
  - BASE_PPS_KIDS:       P-ACT-L (lmax=6505) + DESI DR2 + Pantheon+SH0ES + KiDS-Legacy (HMCode2020 baryon-feedback profiled)
  - BASE_PPS_KIDS_DESY6: BASE_PPS_KIDS + DES Y6 S_8 = 0.789 +/- 0.012 Gaussian prior
  - BASE_PPS_DESY6:      P-ACT-L (lmax=6505) + DESI DR2 + Pantheon+SH0ES + DES Y6 S_8 (no KiDS in objective)
  - BASE_PPS_KIDSDMO:    P-ACT-L (lmax=6505) + DESI DR2 + Pantheon+SH0ES + KiDS-Legacy (DMO)

Every run logs its full evaluation trajectory, PyBOBYQA exit flag/message, npt,
n_eval_best, and performs complete final verification at l_max_scalars=6505 with:
  - SPT-3G D1 TnE lite post-check
  - KiDS-Legacy DMO, baryon-feedback profiled (log10 T_AGN in {7.3,7.6,7.8,8.0,8.3}),
    correlated 6-bin photo-z shift profiling (KiDS_bf_dz), linear-ratio (KiDS_rat),
    linear (KiDS_lin), and n_ell_fine=12000 Bessel convergence check
  - Explicit, unambiguous totals both with and without KiDS-Legacy and DES Y6.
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
from scipy.optimize import minimize

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if not (ROOT / ".tmp").is_dir():
    ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
if (ROOT / ".tmp" / "pc003797").is_dir():
    sys.path.insert(0, str(ROOT / ".tmp" / "pc003797"))

from classy import Class
from ede_stageA_scan import compute_baryon_boost_grid, kids_chi2_with_boost
from ede_stageB_opt import kids_chi2_multi_boost_cached
from kids_legacy_xipm import KiDSLegacyXiPM
from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2

LOGT_GRID = (7.3, 7.6, 7.8, 8.0, 8.3)

# Parameter specifications: (names, ref, scale, lo, hi)
# Note: N_idr lower bound lowered to 0.005 and log10_G0 to -10.0 so EDE+IDM-DR
# can smoothly approach the nested pure-EDE limit if data disfavor scattering.
SPECS: Dict[str, Tuple[List[str], np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {
    "LCDM": (
        ["omega_b", "omega_cdm", "h", "ln10As", "n_s", "tau_reio"],
        np.array([0.02235, 0.1175, 0.681, 3.054, 0.970, 0.060]),
        np.array([0.00018, 0.0015, 0.0045, 0.015, 0.0045, 0.008]),
        np.array([0.0205, 0.102, 0.60, 2.85, 0.91, 0.025]),
        np.array([0.0250, 0.150, 0.78, 3.25, 1.05, 0.105]),
    ),
    "EDE": (
        ["omega_b", "omega_cdm", "h", "ln10As", "n_s", "tau_reio", "f_ede", "log10_ac", "theta_i"],
        np.array([0.02265, 0.1280, 0.716, 3.070, 0.986, 0.060, 0.105, -3.56, 2.75]),
        np.array([0.00020, 0.0020, 0.0050, 0.016, 0.0050, 0.008, 0.020, 0.08, 0.15]),
        np.array([0.0205, 0.105, 0.64, 2.85, 0.92, 0.025, 0.005, -3.95, 0.50]),
        np.array([0.0250, 0.155, 0.78, 3.28, 1.05, 0.105, 0.22, -3.10, 3.05]),
    ),
    "EDE_IDM": (
        ["omega_b", "omega_idm", "h", "ln10As", "n_s", "tau_reio", "f_ede", "log10_ac", "theta_i", "N_idr", "log10_G0"],
        np.array([0.02265, 0.1280, 0.716, 3.070, 0.986, 0.060, 0.105, -3.56, 2.75, 0.04, -7.5]),
        np.array([0.00020, 0.0020, 0.0050, 0.016, 0.0050, 0.008, 0.020, 0.08, 0.15, 0.020, 0.40]),
        np.array([0.0205, 0.105, 0.64, 2.85, 0.92, 0.025, 0.005, -3.95, 0.50, 0.005, -10.0]),
        np.array([0.0250, 0.155, 0.78, 3.28, 1.05, 0.105, 0.22, -3.10, 3.05, 0.70, -6.2]),
    ),
    "EDE_DR": (
        ["omega_b", "omega_idm", "h", "ln10As", "n_s", "tau_reio", "f_ede", "log10_ac", "theta_i", "N_idr"],
        np.array([0.02265, 0.1280, 0.716, 3.070, 0.986, 0.060, 0.105, -3.56, 2.75, 0.04]),
        np.array([0.00020, 0.0020, 0.0050, 0.016, 0.0050, 0.008, 0.020, 0.08, 0.15, 0.020]),
        np.array([0.0205, 0.105, 0.64, 2.85, 0.92, 0.025, 0.005, -3.95, 0.50, 0.005]),
        np.array([0.0250, 0.155, 0.78, 3.28, 1.05, 0.105, 0.22, -3.10, 3.05, 0.70]),
    ),
}

EDE_BOOST_REF = {
    "omega_b": 0.02265, "omega_cdm": 0.130, "h": 0.715,
    "A_s": float(np.exp(3.076) * 1e-10), "n_s": 0.985, "tau_reio": 0.060,
    "N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06, "T_ncdm": 0.71611,
    "scf_potential": "axion", "n_axion": 3.0, "log10_axion_ac": -3.56, "fraction_axion_ac": 0.10,
    "scf_parameters": "2.75,0.0", "scf_tuning_index": 0,
    "do_shooting": "yes", "do_shooting_scf": "yes", "attractor_ic_scf": "no",
    "include_scf_in_delta_m": "yes", "include_scf_in_delta_cb": "yes",
    "scf_has_perturbations": "yes", "scf_evolve_as_fluid": "no", "scf_evolve_like_axionCAMB": "no",
}


def build_pars(model: str, vec: np.ndarray, lmax: int = 6505) -> Dict[str, Any]:
    names = SPECS[model][0]
    d = {k: float(v) for k, v in zip(names, vec)}
    pars: Dict[str, Any] = {
        "output": "tCl,pCl,lCl,mPk",
        "lensing": "yes",
        "l_max_scalars": lmax,
        "P_k_max_1/Mpc": 20.0,
        "z_max_pk": 6.0,
        "non linear": "hmcode",
        "hmcode_version": "2020",
        "omega_b": d["omega_b"],
        "h": d["h"],
        "A_s": float(np.exp(d["ln10As"]) * 1e-10),
        "n_s": d["n_s"],
        "tau_reio": d["tau_reio"],
        "N_ur": 2.0328,
        "N_ncdm": 1,
        "deg_ncdm": 1,
        "m_ncdm": 0.06,
        "T_ncdm": 0.71611,
    }
    if "omega_idm" in d:
        pars["omega_cdm"] = 0.0
        pars["omega_idm"] = d["omega_idm"]
        pars["N_idr"] = d["N_idr"]
        pars["Gamma_0_nadm"] = float(10.0 ** d["log10_G0"]) if "log10_G0" in d else 0.0
        pars["idr_nature"] = "fluid"
    else:
        pars["omega_cdm"] = d["omega_cdm"]
    if "f_ede" in d:
        pars.update({
            "scf_potential": "axion",
            "n_axion": 3.0,
            "log10_axion_ac": d["log10_ac"],
            "fraction_axion_ac": d["f_ede"],
            "scf_parameters": f"{d['theta_i']:.6f},0.0",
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
    return pars


def compute_objective(dataset: str, c2_pactl: float, c2_desi: float, c2_pp: float, c2_pps: float,
                      c2_kids_dmo: Optional[float], c2_kids_bf: Optional[float], c2_des_g: float) -> float:
    obj = c2_pactl + c2_desi + (c2_pps if "PPS" in dataset else c2_pp)
    if dataset == "BASE_PPS_KIDS":
        obj += float(c2_kids_bf)
    elif dataset == "BASE_PPS_KIDS_DESY6":
        obj += float(c2_kids_bf) + c2_des_g
    elif dataset == "BASE_PPS_KIDSDMO":
        obj += float(c2_kids_dmo)
    elif dataset == "BASE_PPS_DESY6":
        obj += c2_des_g
    elif dataset == "BASE":
        pass
    else:
        raise ValueError(f"Unknown dataset {dataset}")
    return float(obj)


def eval_point(
    suite: CosmologyLikelihoodSuite,
    kl: KiDSLegacyXiPM,
    kb: np.ndarray,
    zb: np.ndarray,
    boosts: Dict[float, np.ndarray],
    model: str,
    vec: np.ndarray,
    dataset: str,
    full_verify: bool = False,
    lcdm_nl_over_lin: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    pars = build_pars(model, vec, lmax=6505)
    c = Class()
    c.set(pars)
    c.compute()

    if full_verify:
        comp = suite.evaluate_components(c, lmax=6505, profile_cal=True)
        c2_pactl = float(comp["low_tt"] + comp["low_ee"] + comp["plik_cut"] + comp["act_dr6"] + comp["prior_pa"] + comp["lensing"])
        c2_spt = float(comp["spt_d1"] + comp["prior_spt"])
        prior_spt = float(comp["prior_spt"])
    else:
        c2_pactl, comp = suite.profile_dataset_chi2(c, "P_ACT_L", lmax=6505)
        c2_pactl = float(c2_pactl)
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
    c2_bf_dz = a_bf_dz = dz_prior_chi2 = dz_best = None
    c2_dmo_12k = c2_bf_12k = c2_rat = a_rat = c2_lin = a_lin = None

    if ("KIDS" in dataset) or full_verify:
        c2_dmo, a_dmo, c2_bf, logT_bf, a_bf = kids_chi2_multi_boost_cached(kl, c, kb, boosts, dz=None)

    if full_verify:
        # 12k Bessel convergence check
        kl12 = KiDSLegacyXiPM(n_ell=150, n_ell_fine=12000, n_z_int=len(kl.z_int))
        c2_dmo_12k, _, c2_bf_12k, _, _ = kids_chi2_multi_boost_cached(kl12, c, kb, boosts, dz=None)
        # Linear & ratio checks
        c2_lin, a_lin, _ = kl.chi2_profile_aia(c, pk_mode="linear", dz=None)
        if lcdm_nl_over_lin is not None:
            c2_rat, a_rat, _ = kl.chi2_profile_aia(c, pk_mode="ratio", pk_ref_ratio=(kb, zb, lcdm_nl_over_lin), dz=None)
        # Correlated 6-bin photo-z shift profiling at best logT_AGN
        bmat = boosts[logT_bf]
        L = kl.nz_chol[0]
        def obj_dz(u):
            if np.any(np.abs(u) > 4.0):
                return 1e12
            cb, _, _ = kids_chi2_with_boost(kl, c, kb, zb, bmat, dz=L @ u)
            return cb + float(u @ u)
        res_dz = minimize(obj_dz, np.zeros(6), method="Powell", options={"xtol": 0.06, "ftol": 0.03, "maxiter": 2, "maxfev": 55})
        dz_cand = L @ res_dz.x
        c_dz, a_dz, _ = kids_chi2_with_boost(kl, c, kb, zb, bmat, dz=dz_cand)
        dz_pr = float(kl.dz_prior_chi2(dz_cand))
        c_dz_tot = float(c_dz + dz_pr)
        if c_dz_tot < c2_bf:
            c2_bf_dz, a_bf_dz, dz_prior_chi2, dz_best = c_dz_tot, float(a_dz), dz_pr, [round(float(x), 5) for x in dz_cand]
        else:
            c2_bf_dz, a_bf_dz, dz_prior_chi2, dz_best = float(c2_bf), float(a_bf), 0.0, [0.0] * 6

    c.struct_cleanup()
    c.empty()

    obj = compute_objective(dataset, c2_pactl, c2_desi, c2_pp, c2_pps, c2_dmo, c2_bf, c2_des_g)
    tot_pps_kids_bf = float(c2_pactl + c2_desi + c2_pps + c2_bf) if c2_bf is not None else None
    tot_pps_kids_dmo = float(c2_pactl + c2_desi + c2_pps + c2_dmo) if c2_dmo is not None else None
    tot_pps_kids_bf_desy6 = float(tot_pps_kids_bf + c2_des_g) if tot_pps_kids_bf is not None else None
    tot_pps_kids_dmo_desy6 = float(tot_pps_kids_dmo + c2_des_g) if tot_pps_kids_dmo is not None else None
    tot_pps_nokids_desy6 = float(c2_pactl + c2_desi + c2_pps + c2_des_g)
    tot_spa_pps_kids_bf = float(tot_pps_kids_bf + c2_spt) if (tot_pps_kids_bf is not None and c2_spt is not None) else None

    return {
        "chi2_obj": obj,
        "model": model,
        "dataset": dataset,
        "k_params": len(SPECS[model][0]),
        "params": {k: float(v) for k, v in zip(SPECS[model][0], vec)},
        "h": h, "H0": h * 100.0, "Om": Om, "s8": s8, "S8": S8, "rs": rs,
        "c2_pactl": c2_pactl, "c2_desi": c2_desi, "c2_pp": c2_pp, "c2_pps": c2_pps,
        "c2_des_g": c2_des_g, "c2_kids_g": c2_kids_g,
        "c2_kids_dmo": float(c2_dmo) if c2_dmo is not None else None,
        "a_dmo": float(a_dmo) if a_dmo is not None else None,
        "c2_kids_dmo_12k": float(c2_dmo_12k) if c2_dmo_12k is not None else None,
        "c2_kids_bf": float(c2_bf) if c2_bf is not None else None,
        "logT_bf": float(logT_bf) if logT_bf is not None else None,
        "a_bf": float(a_bf) if a_bf is not None else None,
        "c2_kids_bf_12k": float(c2_bf_12k) if c2_bf_12k is not None else None,
        "c2_kids_bf_dz": float(c2_bf_dz) if c2_bf_dz is not None else None,
        "a_bf_dz": float(a_bf_dz) if a_bf_dz is not None else None,
        "dz_prior_chi2": float(dz_prior_chi2) if dz_prior_chi2 is not None else None,
        "dz_best": dz_best,
        "c2_kids_rat": float(c2_rat) if c2_rat is not None else None,
        "a_rat": float(a_rat) if a_rat is not None else None,
        "c2_kids_lin": float(c2_lin) if c2_lin is not None else None,
        "a_lin": float(a_lin) if a_lin is not None else None,
        "c2_spt": c2_spt, "prior_spt": prior_spt,
        "tot_pps_kids_bf": tot_pps_kids_bf,
        "tot_pps_kids_dmo": tot_pps_kids_dmo,
        "tot_pps_kids_bf_desy6": tot_pps_kids_bf_desy6,
        "tot_pps_kids_dmo_desy6": tot_pps_kids_dmo_desy6,
        "tot_pps_nokids_desy6": tot_pps_nokids_desy6,
        "tot_spa_pps_kids_bf": tot_spa_pps_kids_bf,
        "cal": {k: float(comp[k]) for k in ("low_tt", "low_ee", "plik_cut", "act_dr6", "prior_pa", "lensing", "spt_d1", "prior_spt", "A_planck", "A_act", "P_act") if k in comp},
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--model", required=True, choices=list(SPECS.keys()))
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--maxfun", type=int, default=50)
    ap.add_argument("--npt", type=int, default=0, help="0 => d + 2")
    ap.add_argument("--rhobeg", type=float, default=0.25)
    ap.add_argument("--rhoend", type=float, default=0.015)
    ap.add_argument("--seed-json", default="")
    ap.add_argument("--seed-vec", default="", help="Comma-separated physical parameter vector")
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
        p_ref = build_pars("LCDM", np.array([lb[k] for k in SPECS["LCDM"][0]]), lmax=2500)
        p_ref.update({"output": "mPk", "lensing": "no"}); p_ref.pop("l_max_scalars", None)
        cref = Class(); cref.set(p_ref); cref.compute()
        lcdm_nl_over_lin = np.array([[float(cref.pk(float(k), float(z))) / max(float(cref.pk_lin(float(k), float(z))), 1e-40) for k in kb] for z in zb])
        cref.struct_cleanup(); cref.empty()

    names, ref, scale, lo, hi = SPECS[args.model]
    if args.seed_vec:
        x0_phys = np.array([float(s) for s in args.seed_vec.split(",")], dtype=float)
    elif args.seed_json and Path(args.seed_json).exists():
        sd = json.loads(Path(args.seed_json).read_text())
        if "params" in sd:
            pdict = sd["params"]
            x0_phys = np.array([
                pdict.get(k, pdict.get("omega_cdm", ref[i]) if k == "omega_idm" else ref[i])
                for i, k in enumerate(names)
            ], dtype=float)
        else:
            x0_phys = np.array(sd[args.tag], dtype=float)
    else:
        x0_phys = ref.copy()

    lb = (lo - ref) / scale
    ub = (hi - ref) / scale
    x0 = np.clip((x0_phys - ref) / scale, lb + 1e-4, ub - 1e-4)
    npt = args.npt if args.npt > 0 else len(x0) + 2

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{args.tag}.json"

    best: Dict[str, Any] = {"chi2_obj": 1e12}
    history: List[Dict[str, Any]] = []
    n_eval = [0]

    def obj(x):
        n_eval[0] += 1
        vec = ref + scale * x
        try:
            res = eval_point(suite, kl, kb, zb, boosts, args.model, vec, args.dataset, full_verify=False)
            val = res["chi2_obj"]
            if not np.isfinite(val):
                return 1e9
            hrec = {
                "eval": n_eval[0], "t_s": round(time.time() - t0, 1),
                "chi2_obj": round(val, 3), "H0": round(res["H0"], 3), "S8": round(res["S8"], 5),
                "c2_pactl": round(res["c2_pactl"], 2), "c2_kids_bf": round(res["c2_kids_bf"], 2) if res["c2_kids_bf"] is not None else None,
                "c2_des_g": round(res["c2_des_g"], 2),
            }
            history.append(hrec)
            if val < best["chi2_obj"]:
                best.clear()
                best.update(res)
                best["tag"] = args.tag
                best["npt"] = npt
                best["n_eval"] = n_eval[0]
                best["n_eval_best"] = n_eval[0]
                best["elapsed_s"] = round(time.time() - t0, 1)
                best["converged_flag"] = None
                best["history"] = history
                out_path.write_text(json.dumps(best, indent=2))
                kd = f"{res['c2_kids_bf']:.2f}(dmo:{res['c2_kids_dmo']:.2f})" if res["c2_kids_bf"] is not None else "n/a"
                print(
                    f"  [{args.tag}] eval={n_eval[0]:3d}/{args.maxfun} t={best['elapsed_s']:6.1f}s BEST={val:.2f} "
                    f"H0={res['H0']:.2f} S8={res['S8']:.4f} PACL={res['c2_pactl']:.2f} DESI={res['c2_desi']:.2f} "
                    f"PPS={res['c2_pps']:.2f} KiDS={kd} DESg={res['c2_des_g']:.2f}",
                    flush=True,
                )
            elif n_eval[0] % 5 == 0:
                print(f"  [{args.tag}] eval={n_eval[0]:3d}/{args.maxfun} t={time.time()-t0:6.1f}s cur={val:.2f} (best={best['chi2_obj']:.2f} @{best.get('n_eval_best')})", flush=True)
            return float(val)
        except Exception as e:
            print(f"  [{args.tag}] eval={n_eval[0]:3d} ERR: {str(e)[:120]}", flush=True)
            return 1e9

    print(f"START [{args.tag}] model={args.model} (d={len(x0)}, npt={npt}) dataset={args.dataset} maxfun={args.maxfun} rhobeg={args.rhobeg} rhoend={args.rhoend}", flush=True)
    soln = pybobyqa.solve(
        obj, x0, bounds=(lb, ub), npt=npt,
        rhobeg=args.rhobeg, rhoend=args.rhoend, maxfun=args.maxfun,
        scaling_within_bounds=False, seek_global_minimum=False,
    )
    vec_b = np.array([best["params"][k] for k in names], dtype=float)
    verified = eval_point(suite, kl, kb, zb, boosts, args.model, vec_b, args.dataset, full_verify=True, lcdm_nl_over_lin=lcdm_nl_over_lin)
    verified["tag"] = args.tag
    verified["npt"] = npt
    verified["n_eval"] = int(n_eval[0])
    verified["n_eval_best"] = int(best["n_eval_best"])
    verified["pybobyqa_flag"] = int(soln.flag)
    verified["pybobyqa_msg"] = str(soln.msg)
    verified["opt_elapsed_s"] = round(time.time() - t0, 1)
    verified["history"] = history
    out_path.write_text(json.dumps(verified, indent=2))
    print(
        f"DONE [{args.tag}] flag={soln.flag} ({soln.msg}) evals={n_eval[0]} (best@{verified['n_eval_best']}, npt={npt}) "
        f"t={verified['opt_elapsed_s']:.0f}s | obj={verified['chi2_obj']:.2f} H0={verified['H0']:.2f} S8={verified['S8']:.4f} "
        f"rs={verified['rs']:.2f} | PACL={verified['c2_pactl']:.2f} SPT={verified['c2_spt']:.2f} DESI={verified['c2_desi']:.2f} "
        f"PPS={verified['c2_pps']:.2f} | dmo={verified['c2_kids_dmo']:.2f} bf={verified['c2_kids_bf']:.2f}(T={verified['logT_bf']},dz={verified['c2_kids_bf_dz']:.2f},12k={verified['c2_kids_bf_12k']:.2f}) "
        f"rat={verified['c2_kids_rat']:.2f} DESg={verified['c2_des_g']:.2f} | TOT_bf={verified['tot_pps_kids_bf']:.2f} TOT_bf+DY6={verified['tot_pps_kids_bf_desy6']:.2f}",
        flush=True,
    )


if __name__ == "__main__":
    main()
