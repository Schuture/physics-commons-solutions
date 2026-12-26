"""Checkpointed, multi-start PyBOBYQA profile-likelihood driver for PC-003797 & PC-013790.

Evaluates exact AxiCLASS (l_max_scalars=6505, P_k_max=2.0 h/Mpc, sum m_nu=0.06 eV)
against public likelihoods wrapped in likelihoods.py:
  - Planck 2018 low-ell TT (Commander) + SRoll2 low-ell EE + plik_lite cut (TT<=1000, TE/EE<=600)
  - ACT DR6 CMB-only lite (122 bandpowers, ell_max window = 6502)
  - SPT-3G D1 TnE lite (196 bandpowers via candl, internal tau prior disabled)
  - ACT DR6 + Planck PR4 CMB lensing (actplanck_baseline v1.2)
  - DESI DR2 BAO (13 points + cov)
  - Pantheon+ (uncalibrated zHD>0.01 analytic M_B marg., or SH0ES diagnostic)
  - Optional external compressed LSS S_8 priors (DES_Y6, KiDS_Legacy, eRASS1)

All calibration nuisance parameters are profiled internally at every evaluation.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pybobyqa

THIS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(THIS_DIR))

from classy import Class
from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2

# Global worker-local suite (initialized once per process)
_SUITE: Optional[CosmologyLikelihoodSuite] = None


def _init_worker() -> None:
    global _SUITE
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    _SUITE = CosmologyLikelihoodSuite()


# Reference scaling for PyBOBYQA (maps all parameters to ~O(1) steps)
LCDM_NAMES = ["omega_b", "omega_cdm", "h", "ln10As", "n_s", "tau_reio"]
LCDM_REF = np.array([0.02255, 0.1200, 0.685, 3.060, 0.974, 0.060])
LCDM_SCALE = np.array([0.00025, 0.0030, 0.010, 0.020, 0.006, 0.010])
LCDM_LO = np.array([0.0200, 0.100, 0.58, 2.80, 0.90, 0.020])
LCDM_HI = np.array([0.0255, 0.160, 0.80, 3.30, 1.06, 0.110])

EDE_OPT_NAMES = ["log10_ac", "theta_i"]
EDE_OPT_REF = np.array([-3.55, 2.65])
EDE_OPT_SCALE = np.array([0.15, 0.40])
EDE_OPT_LO = np.array([-4.00, 0.20])
EDE_OPT_HI = np.array([-3.00, 3.05])

# Default LCDM best-fit seed (updated after LCDM optimization)
LCDM_SEED = {
    "omega_b": 0.02253, "omega_cdm": 0.1180, "h": 0.6839,
    "ln10As": 3.0587, "n_s": 0.9732, "tau_reio": 0.0620,
}


def build_class_params(
    lcdm_vec: np.ndarray,
    f_ede: float = 0.0,
    log10_ac: float = -3.55,
    theta_i: float = 2.70,
    mode: str = "KG",
    n_axion: float = 3.0,
    nonlinear: str = "hmcode",
    lmax: int = 6505,
    pkmax: float = 2.0,
    high_prec: bool = False,
    free_mnu: Optional[float] = None,
    cs2_fld: float = 1.0,
) -> Dict[str, Any]:
    ob, oc, h, lnAs, ns, tau = [float(x) for x in lcdm_vec]
    pars: Dict[str, Any] = {
        "output": "tCl,pCl,lCl,mPk",
        "lensing": "yes",
        "l_max_scalars": lmax,
        "P_k_max_h/Mpc": pkmax,
        "non linear": nonlinear,
        "omega_b": ob,
        "omega_cdm": oc,
        "h": h,
        "A_s": float(np.exp(lnAs) * 1e-10),
        "n_s": ns,
        "tau_reio": tau,
        "N_ur": 2.0328,
        "N_ncdm": 1,
        "deg_ncdm": 1,
        "m_ncdm": 0.06 if free_mnu is None else float(free_mnu),
        "T_ncdm": 0.71611,
    }
    if high_prec:
        pars["background_Nloga"] = 100000
        pars["tol_perturbations_integration"] = 1e-6
        pars["l_switch_limber"] = 30
    if f_ede > 0.0:
        if mode == "PHENO_FLD":
            # Pure phenomenological EDE fluid with constant cs2_fld (AxiCLASS fluid_equation_of_state=EDE)
            pars.update({
                "Omega_Lambda": 0.0,
                "Omega_fld": 0.0,
                "fluid_equation_of_state": "EDE",
                "ede_parametrization": "pheno_axion",
                "w_f": (n_axion - 1.0) / (n_axion + 1.0),
                "w_i": -1.0,
                "nu_fld": 1.0,
                "cs2_fld": cs2_fld,
                "a_c": 10.0 ** log10_ac,
                "Omega_EDE": f_ede,
                "Theta_initial_fld": theta_i,
            })
        else:
            pars.update({
                "scf_potential": "axion",
                "n_axion": float(n_axion),
                "log10_axion_ac": float(log10_ac),
                "fraction_axion_ac": float(f_ede),
                "scf_parameters": f"{theta_i:.6f},0.0",
                "scf_tuning_index": 0,
                "do_shooting": "yes",
                "do_shooting_scf": "yes",
                "attractor_ic_scf": "no",
                "include_scf_in_delta_m": "yes",
                "include_scf_in_delta_cb": "yes",
            })
            if mode == "KG":
                pars.update({
                    "scf_has_perturbations": "yes",
                    "scf_evolve_as_fluid": "no",
                    "scf_evolve_like_axionCAMB": "no",
                })
            elif mode == "EFA":
                pars.update({
                    "scf_has_perturbations": "yes",
                    "scf_evolve_as_fluid": "yes",
                    "scf_evolve_like_axionCAMB": "yes",
                    "threshold_scf_fluid_m_over_H": 3.0,
                })
            elif mode == "NOPERT":
                pars.update({
                    "scf_has_perturbations": "no",
                    "scf_evolve_as_fluid": "no",
                    "scf_evolve_like_axionCAMB": "no",
                })
            else:
                raise ValueError(f"Unknown mode {mode}")
    return pars


def eval_single(
    suite: CosmologyLikelihoodSuite,
    lcdm_vec: np.ndarray,
    dataset: str,
    f_ede: float = 0.0,
    log10_ac: float = -3.55,
    theta_i: float = 2.70,
    mode: str = "KG",
    n_axion: float = 3.0,
    nonlinear: str = "hmcode",
    lmax: int = 6505,
    pkmax: float = 2.0,
    high_prec: bool = False,
    s8_prior: Optional[str] = None,
    tie_planck_act: bool = False,
    cs2_fld: float = 1.0,
) -> Tuple[float, Dict[str, Any]]:
    pars = build_class_params(
        lcdm_vec, f_ede=f_ede, log10_ac=log10_ac, theta_i=theta_i,
        mode=mode, n_axion=n_axion, nonlinear=nonlinear, lmax=lmax,
        pkmax=pkmax, high_prec=high_prec, cs2_fld=cs2_fld,
    )
    cosmo = Class()
    try:
        cosmo.set(pars)
        cosmo.compute()
        chi2, parts = suite.profile_dataset_chi2(
            cosmo, dataset=dataset, lmax=lmax, tie_planck_act=tie_planck_act, s8_prior=s8_prior
        )
        s8 = float(cosmo.sigma8())
        om = float(cosmo.Omega_m())
        if not np.isfinite(chi2) or not np.isfinite(s8) or s8 > 5.0 or s8 <= 0.0:
            return 1e9, {"error": f"unphysical state chi2={chi2} s8={s8}"}
        S8 = s8 * (om / 0.3) ** 0.5
        rs = float(cosmo.rs_drag())
        info = {
            "chi2": float(chi2),
            "parts": parts,
            "H0": float(lcdm_vec[2] * 100.0),
            "omega_b": float(lcdm_vec[0]),
            "omega_cdm": float(lcdm_vec[1]),
            "ln10As": float(lcdm_vec[3]),
            "n_s": float(lcdm_vec[4]),
            "tau_reio": float(lcdm_vec[5]),
            "Omega_m": om,
            "sigma8": s8,
            "S8": S8,
            "rs_drag": rs,
            "f_ede": float(f_ede),
            "log10_ac": float(log10_ac),
            "theta_i": float(theta_i),
        }
        return float(chi2), info
    except Exception as e:
        return 1e9, {"error": str(e).splitlines()[-1][:160]}
    finally:
        try:
            cosmo.struct_cleanup()
            cosmo.empty()
        except Exception:
            pass


def run_task(job: Dict[str, Any]) -> Dict[str, Any]:
    """Worker entry point: runs one PyBOBYQA optimization job."""
    global _SUITE
    if _SUITE is None:
        _init_worker()
    assert _SUITE is not None

    t0 = time.time()
    dataset = job["dataset"]
    kind = job["kind"]  # 'lcdm', 'ede_fixed_f', 'ede_free'
    mode = job.get("mode", "KG")
    n_axion = job.get("n_axion", 3.0)
    nonlinear = job.get("nonlinear", "hmcode")
    lmax = job.get("lmax", 6505)
    high_prec = job.get("high_prec", False)
    s8_prior = job.get("s8_prior", None)
    tie_pa = job.get("tie_planck_act", False)
    cs2_fld = job.get("cs2_fld", 1.0)
    maxfun = job.get("maxfun", 180)
    rhobeg = job.get("rhobeg", 0.5)
    rhoend = job.get("rhoend", 0.02)
    f_fixed = job.get("f_ede", 0.0)
    fix_zc = job.get("fix_zc", False)
    fix_theta = job.get("fix_theta", False)

    seed = job["seed"]
    l0 = np.array([seed[k] for k in LCDM_NAMES], dtype=float)

    if kind == "lcdm":
        ref, scale, lo, hi = LCDM_REF, LCDM_SCALE, LCDM_LO, LCDM_HI
        x0 = (l0 - ref) / scale
        blo = (lo - ref) / scale
        bhi = (hi - ref) / scale

        def unpack(x):
            return ref + x * scale, 0.0, -3.55, 2.70
    elif kind == "ede_fixed_f":
        # Optimize 6 LCDM + (log10_ac if not fix_zc) + (theta_i if not fix_theta)
        opt_refs = list(LCDM_REF)
        opt_scales = list(LCDM_SCALE)
        opt_los = list(LCDM_LO)
        opt_his = list(LCDM_HI)
        opt_x0 = list(l0)
        idx_zc = idx_th = None
        if not fix_zc:
            idx_zc = len(opt_refs)
            opt_refs.append(EDE_OPT_REF[0]); opt_scales.append(EDE_OPT_SCALE[0])
            opt_los.append(EDE_OPT_LO[0]); opt_his.append(EDE_OPT_HI[0])
            opt_x0.append(seed.get("log10_ac", -3.55))
        if not fix_theta:
            idx_th = len(opt_refs)
            opt_refs.append(EDE_OPT_REF[1]); opt_scales.append(EDE_OPT_SCALE[1])
            opt_los.append(EDE_OPT_LO[1]); opt_his.append(EDE_OPT_HI[1])
            opt_x0.append(seed.get("theta_i", 2.70))
        ref, scale, lo, hi = map(np.array, (opt_refs, opt_scales, opt_los, opt_his))
        x0 = (np.array(opt_x0) - ref) / scale
        blo = (lo - ref) / scale
        bhi = (hi - ref) / scale
        zc_fix_val = float(seed.get("log10_ac", -3.55))
        th_fix_val = float(seed.get("theta_i", 2.70))

        def unpack(x):
            v = ref + x * scale
            zc = v[idx_zc] if idx_zc is not None else zc_fix_val
            th = v[idx_th] if idx_th is not None else th_fix_val
            return v[:6], f_fixed, zc, th
    elif kind == "ede_free":
        ref = np.concatenate([LCDM_REF, [0.08], EDE_OPT_REF])
        scale = np.concatenate([LCDM_SCALE, [0.03], EDE_OPT_SCALE])
        lo = np.concatenate([LCDM_LO, [0.005], EDE_OPT_LO])
        hi = np.concatenate([LCDM_HI, [0.22], EDE_OPT_HI])
        x0_raw = np.concatenate([l0, [seed.get("f_ede", 0.09), seed.get("log10_ac", -3.55), seed.get("theta_i", 2.70)]])
        x0 = (x0_raw - ref) / scale
        blo = (lo - ref) / scale
        bhi = (hi - ref) / scale

        def unpack(x):
            v = ref + x * scale
            return v[:6], float(v[6]), float(v[7]), float(v[8])
    elif kind == "ede_free_no_theta":
        ref = np.concatenate([LCDM_REF, [0.08, EDE_OPT_REF[0]]])
        scale = np.concatenate([LCDM_SCALE, [0.03, EDE_OPT_SCALE[0]]])
        lo = np.concatenate([LCDM_LO, [0.005, EDE_OPT_LO[0]]])
        hi = np.concatenate([LCDM_HI, [0.22, EDE_OPT_HI[0]]])
        x0_raw = np.concatenate([l0, [seed.get("f_ede", 0.09), seed.get("log10_ac", -3.55)]])
        x0 = (x0_raw - ref) / scale
        blo = (lo - ref) / scale
        bhi = (hi - ref) / scale
        th_fix_val = float(seed.get("theta_i", 2.70))

        def unpack(x):
            v = ref + x * scale
            return v[:6], float(v[6]), float(v[7]), th_fix_val
    else:
        raise ValueError(f"Unknown kind {kind}")

    best = {"chi2": np.inf, "info": None}
    n_eval = [0]
    n_fail = [0]
    # PyBOBYQA minimizes sum of squares; wrap sqrt(max(chi2 - shift, 1e-6)) or use scalar objective via solve!
    # Wait: PyBOBYQA accepts objective f(x) directly!
    def obj(x):
        x_c = np.clip(x, blo, bhi)
        lv, fe, zc, th = unpack(x_c)
        val, info = eval_single(
            _SUITE, lv, dataset=dataset, f_ede=fe, log10_ac=zc, theta_i=th,
            mode=mode, n_axion=n_axion, nonlinear=nonlinear, lmax=lmax,
            high_prec=high_prec, s8_prior=s8_prior, tie_planck_act=tie_pa,
            cs2_fld=cs2_fld,
        )
        n_eval[0] += 1
        if val >= 1e8:
            n_fail[0] += 1
            return 1e6
        if val < best["chi2"]:
            best["chi2"] = val
            best["info"] = info
        if n_eval[0] % 15 == 0:
            bi = best["info"] or {}
            print(f"  .. {job['job_id']} eval={n_eval[0]}/{maxfun} best_chi2={best['chi2']:.2f} H0={bi.get('H0',-1):.2f} f={bi.get('f_ede',0):.3f} t={time.time()-t0:.0f}s", flush=True)
        return val

    x0_c = np.clip(x0, blo + 1e-4, bhi - 1e-4)
    res = pybobyqa.solve(
        obj, x0_c, bounds=(blo, bhi), rhobeg=rhobeg, rhoend=rhoend,
        maxfun=maxfun, seek_global_minimum=False, objfun_has_noise=False,
    )
    dt = time.time() - t0
    return {
        "job_id": job["job_id"],
        "dataset": dataset,
        "kind": kind,
        "mode": mode,
        "n_axion": n_axion,
        "nonlinear": nonlinear,
        "lmax": lmax,
        "high_prec": high_prec,
        "s8_prior": s8_prior,
        "tie_planck_act": tie_pa,
        "cs2_fld": cs2_fld,
        "f_fixed": f_fixed,
        "elapsed_s": round(dt, 2),
        "n_eval": n_eval[0],
        "n_fail": n_fail[0],
        "bobyqa_flag": int(res.flag),
        "bobyqa_msg": str(res.msg),
        "best": best["info"],
    }


def run_batch(jobs: List[Dict[str, Any]], out_path: Path, n_workers: int = 3) -> List[Dict[str, Any]]:
    done: Dict[str, Dict[str, Any]] = {}
    if out_path.exists():
        with open(out_path) as f:
            for line in f:
                s = line.strip()
                if s:
                    rec = json.loads(s)
                    done[rec["job_id"]] = rec
    todo = [j for j in jobs if j["job_id"] not in done]
    print(f"Batch {out_path.name}: {len(done)} already done, {len(todo)} to run on {n_workers} workers.", flush=True)
    if not todo:
        return list(done.values())

    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker) as ex:
        futs = {ex.submit(run_task, j): j["job_id"] for j in todo}
        with open(out_path, "a") as fout:
            for fut in as_completed(futs):
                rec = fut.result()
                done[rec["job_id"]] = rec
                fout.write(json.dumps(rec) + "\n")
                fout.flush()
                b = rec["best"] or {}
                print(
                    f"[{rec['job_id']}] chi2={b.get('chi2', -1):.2f} H0={b.get('H0', -1):.2f} "
                    f"f={b.get('f_ede', 0):.3f} S8={b.get('S8', -1):.4f} "
                    f"evals={rec['n_eval']} fail={rec['n_fail']} t={rec['elapsed_s']:.0f}s",
                    flush=True,
                )
    return list(done.values())


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--plan", required=True, help="JSON file with list of job dicts")
    ap.add_argument("--out", required=True, help="Output JSONL checkpoint path")
    ap.add_argument("--workers", type=int, default=3)
    args = ap.parse_args()
    with open(args.plan) as f:
        jobs = json.load(f)
    run_batch(jobs, Path(args.out), n_workers=args.workers)
