"""Parallel fixed-background perturbation, dilution, nonlinear & precision ablation for PC-003797."""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np

THIS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(THIS_DIR))

from classy import Class
from likelihoods import CosmologyLikelihoodSuite
from run_profiles import build_class_params, LCDM_NAMES

_SUITE: Optional[CosmologyLikelihoodSuite] = None


def _init_worker() -> None:
    global _SUITE
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    _SUITE = CosmologyLikelihoodSuite()


def _run_case(item: Tuple[str, np.ndarray, Dict[str, Any]]) -> Dict[str, Any]:
    global _SUITE
    if _SUITE is None:
        _init_worker()
    assert _SUITE is not None
    name, lv, cfg = item
    cfg = dict(cfg)
    tie = cfg.pop("tie", False)
    lmax = cfg["lmax"]
    pars = build_class_params(lv, **cfg)
    c = Class()
    t0 = time.time()
    try:
        c.set(pars)
        c.compute()
        chi2, parts = _SUITE.profile_dataset_chi2(c, "CMB_SPA_DESI_PP", lmax=lmax, tie_planck_act=tie)
        # Also evaluate P_ACT_L_DESI_PP and CMB_SPA_DESI sums
        bg = c.get_background()
        f_max = zc_eff = om_2000 = None
        key = "(.)rho_scf" if "(.)rho_scf" in bg else ("(.)rho_fld" if "(.)rho_fld" in bg else None)
        if key is not None:
            om_s = bg[key] / bg["(.)rho_crit"]
            im = int(np.argmax(om_s))
            f_max = float(om_s[im])
            zc_eff = float(bg["z"][im])
            om_2000 = float(np.interp(2000.0, bg["z"][::-1], om_s[::-1]))
        s8 = float(c.sigma8())
        om = float(c.Omega_m())
        rec = {
            "name": name, "elapsed_s": round(time.time() - t0, 2),
            "chi2": float(chi2), "parts": parts,
            "rs_drag": float(c.rs_drag()), "sigma8": s8, "Omega_m": om,
            "S8": s8 * (om / 0.3) ** 0.5, "f_max": f_max, "z_c_eff": zc_eff,
            "Om_ede_z2000": om_2000,
        }
    except Exception as e:
        rec = {"name": name, "elapsed_s": round(time.time() - t0, 2), "error": str(e).splitlines()[-1][:200]}
    finally:
        try:
            c.struct_cleanup(); c.empty()
        except Exception:
            pass
    return rec


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage1", required=True)
    ap.add_argument("--stage2", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    lcdm_bf = None
    with open(args.stage1) as f:
        for line in f:
            r = json.loads(line)
            if r["job_id"] == "lcdm_CMB_SPA_DESI_PP":
                lcdm_bf = r["best"]
    best_rec = None
    with open(args.stage2) as f:
        for line in f:
            r = json.loads(line)
            if r["job_id"] == "ede_free_CMB_SPA_DESI_PP":
                best_rec = r["best"]
    assert lcdm_bf is not None and best_rec is not None

    def get_lv(rec):
        return np.array([rec["H0"] / 100.0 if k == "h" else rec[k] for k in LCDM_NAMES], dtype=float)
    lv_e = get_lv(best_rec)
    lv_l = get_lv(lcdm_bf)
    f_bf, zc_bf, th_bf = best_rec["f_ede"], best_rec["log10_ac"], best_rec["theta_i"]
    print(f"EDE ref: f={f_bf:.4f} log10_ac={zc_bf:.4f} th={th_bf:.4f} H0={best_rec['H0']:.2f}", flush=True)

    items = [
        # LCDM systematics (for exact matched Delta-chi2!)
        ("LCDM_hmcode_ref", lv_l, dict(f_ede=0.0, nonlinear="hmcode", lmax=6505)),
        ("LCDM_hmcode_highprec", lv_l, dict(f_ede=0.0, nonlinear="hmcode", lmax=6505, high_prec=True)),
        ("LCDM_hmcode_lmax7000", lv_l, dict(f_ede=0.0, nonlinear="hmcode", lmax=7000)),
        ("LCDM_hmcode_tiecal", lv_l, dict(f_ede=0.0, nonlinear="hmcode", lmax=6505, tie=True)),
        ("LCDM_halofit", lv_l, dict(f_ede=0.0, nonlinear="halofit", lmax=6505)),
        ("LCDM_linear", lv_l, dict(f_ede=0.0, nonlinear="none", lmax=6505)),
        # EDE precision & nonlinear checks
        ("KG_n3_hmcode_ref", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="KG", n_axion=3.0, nonlinear="hmcode", lmax=6505)),
        ("KG_n3_hmcode_highprec", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="KG", n_axion=3.0, nonlinear="hmcode", lmax=6505, high_prec=True)),
        ("KG_n3_hmcode_lmax7000", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="KG", n_axion=3.0, nonlinear="hmcode", lmax=7000)),
        ("KG_n3_hmcode_tiecal", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="KG", n_axion=3.0, nonlinear="hmcode", lmax=6505, tie=True)),
        ("KG_n3_halofit", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="KG", n_axion=3.0, nonlinear="halofit", lmax=6505)),
        ("KG_n3_linear", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="KG", n_axion=3.0, nonlinear="none", lmax=6505)),
        # Perturbation treatments (at exact same background params!)
        ("EFA_n3_hmcode", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="EFA", n_axion=3.0, nonlinear="hmcode", lmax=6505)),
        ("NOPERT_n3_hmcode", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="NOPERT", n_axion=3.0, nonlinear="hmcode", lmax=6505)),
        ("PHENO_cs2_1.0", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="PHENO_FLD", n_axion=3.0, nonlinear="hmcode", lmax=6505, cs2_fld=1.0)),
        ("PHENO_cs2_0.5", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="PHENO_FLD", n_axion=3.0, nonlinear="hmcode", lmax=6505, cs2_fld=0.5)),
        ("PHENO_cs2_0.0", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="PHENO_FLD", n_axion=3.0, nonlinear="hmcode", lmax=6505, cs2_fld=0.0)),
        # Post-peak dilution exponents (exact KG)
        ("KG_n2.1_halofit", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="KG", n_axion=2.1, nonlinear="halofit", lmax=6505)),
        ("KG_n2.5_hmcode", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="KG", n_axion=2.5, nonlinear="hmcode", lmax=6505)),
        ("KG_n4.0_hmcode", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=th_bf, mode="KG", n_axion=4.0, nonlinear="hmcode", lmax=6505)),
        ("KG_n2.0_th2.0_halofit", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=2.0, mode="KG", n_axion=2.0, nonlinear="halofit", lmax=6505)),
        # Secondary theta_i minimum check (per 2611.38373 Sec. III.3)
        ("KG_n3_th1.3_hmcode", lv_e, dict(f_ede=f_bf, log10_ac=zc_bf, theta_i=1.3, mode="KG", n_axion=3.0, nonlinear="hmcode", lmax=6505)),
    ]

    results = []
    with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker) as ex:
        futs = [ex.submit(_run_case, it) for it in items]
        for fut in as_completed(futs):
            rec = fut.result()
            results.append(rec)
            if "error" in rec:
                print(f"{rec['name']:24s}: ERR {rec['error']}", flush=True)
            else:
                print(
                    f"{rec['name']:24s}: chi2={rec['chi2']:8.2f} rs={rec['rs_drag']:.3f} "
                    f"S8={rec['S8']:.4f} fmax={rec['f_max']} om2k={rec['Om_ede_z2000']} t={rec['elapsed_s']:.1f}s",
                    flush=True,
                )
    order = {it[0]: i for i, it in enumerate(items)}
    results.sort(key=lambda r: order[r["name"]])
    with open(args.out, "w") as f:
        json.dump({"lcdm_baseline": lcdm_bf, "ede_baseline": best_rec, "cases": results}, f, indent=2)
    print(f"Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
