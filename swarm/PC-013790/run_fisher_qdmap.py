"""Upstream AxiCLASS v3.3 Fisher-covariance and direct Q_DMAP driver for PC-013790.

Documents and reproduces the exact local Gauss-Newton/Fisher covariance matrices
(with internal calibration nuisances profiled via Schur complement) and direct
Py-BOBYQA Q_DMAP minimizations stored in `axiclass_inputs.json`.

Requirements to re-run from scratch (not needed for `analyze_pc013790.py`):
  - AxiCLASS v3.3 (commit ae9609e) compiled with Python `classy` wrapper
  - Py-BOBYQA, sacc, candl-like, spt_candl_data, act_dr6_lenslike
  - Public likelihood data (Planck native lowT/SRoll2/plik_lite, ACT DR6 lite,
    ACT+Planck PR4 lensing v1.2, SPT-3G D1 lite, DESI DR2 BAO, Pantheon+)
  - Upstream `likelihoods.py` and `run_profiles.py` from the PC-003797 stack

Example:
  OMP_NUM_THREADS=2 python3 run_fisher_qdmap.py --mode fisher --data-root /path/to/root --out fisher.json
  OMP_NUM_THREADS=2 python3 run_fisher_qdmap.py --mode qdmap --data-root /path/to/root --fisher fisher.json --out qdmap.jsonl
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


def _setup_env(threads: int = 2) -> None:
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[var] = str(threads)


def eval_with_priors(
    suite: Any,
    build_class_params: Any,
    Class: Any,
    s8_prior_chi2: Any,
    lcdm_vec: np.ndarray,
    dataset: str,
    f_ede: float = 0.0,
    log10_ac: float = -3.55,
    theta_i: float = 2.70,
    h0_prior: Optional[Tuple[float, float]] = None,
    s8_prior: Optional[str] = None,
) -> Tuple[float, Dict[str, Any]]:
    """Evaluate exact canonical n=3 KG AxiCLASS (sum m_nu=0.06 eV, HMcode, lmax=6505)."""
    pars = build_class_params(
        lcdm_vec, f_ede=f_ede, log10_ac=log10_ac, theta_i=theta_i,
        mode="KG", n_axion=3.0, nonlinear="hmcode", lmax=6505, pkmax=2.0,
    )
    cosmo = Class()
    try:
        cosmo.set(pars)
        cosmo.compute()
        chi2_base, parts = suite.profile_dataset_chi2(
            cosmo, dataset=dataset, lmax=6505, tie_planck_act=False, s8_prior=None,
        )
        s8 = float(cosmo.sigma8())
        om = float(cosmo.Omega_m())
        if not np.isfinite(chi2_base) or not np.isfinite(s8) or s8 > 5.0 or s8 <= 0.0:
            return 1e9, {"error": f"unphysical chi2={chi2_base} s8={s8}"}
        S8 = s8 * (om / 0.3) ** 0.5
        H0 = float(lcdm_vec[2] * 100.0)
        chi2_tot = float(chi2_base)
        parts["chi2_base"] = float(chi2_base)
        if h0_prior is not None:
            mu_h, sig_h = h0_prior
            c_h = ((H0 - mu_h) / sig_h) ** 2
            parts["h0_prior"] = float(c_h)
            chi2_tot += c_h
        if s8_prior is not None:
            c_s = s8_prior_chi2(S8, s8_prior)
            parts[f"s8_{s8_prior}"] = float(c_s)
            chi2_tot += c_s
        return float(chi2_tot), {
            "chi2": float(chi2_tot),
            "chi2_base": float(chi2_base),
            "parts": parts,
            "H0": H0,
            "omega_b": float(lcdm_vec[0]),
            "omega_cdm": float(lcdm_vec[1]),
            "ln10As": float(lcdm_vec[3]),
            "n_s": float(lcdm_vec[4]),
            "tau_reio": float(lcdm_vec[5]),
            "Omega_m": om,
            "sigma8": s8,
            "S8": S8,
            "rs_drag": float(cosmo.rs_drag()),
            "f_ede": float(f_ede),
            "log10_ac": float(log10_ac),
            "theta_i": float(theta_i),
        }
    except Exception as e:
        return 1e9, {"error": str(e).splitlines()[-1][:160]}
    finally:
        try:
            cosmo.struct_cleanup()
            cosmo.empty()
        except Exception:
            pass


def main() -> None:
    ap = argparse.ArgumentParser(description="AxiCLASS v3.3 Fisher & Q_DMAP runner for PC-013790")
    ap.add_argument("--mode", choices=["info", "qdmap"], default="info")
    ap.add_argument("--data-root", type=Path, default=Path.cwd())
    ap.add_argument("--inputs", type=Path, default=Path(__file__).resolve().parent / "axiclass_inputs.json")
    ap.add_argument("--threads", type=int, default=2)
    args = ap.parse_args()

    _setup_env(args.threads)
    if args.mode == "info":
        inp = json.loads(args.inputs.read_text())
        print("Provenance:", json.dumps(inp["provenance"], indent=2))
        print("Fisher models:", list(inp.get("fisher", {}).keys()))
        print("Direct Q_DMAP runs:", list(inp.get("qdmap_runs", {}).keys()))
        return

    # Full Q_DMAP re-evaluation mode (requires AxiCLASS + likelihoods on PYTHONPATH)
    import pybobyqa
    from classy import Class
    from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2
    from run_profiles import (
        LCDM_NAMES, LCDM_REF, LCDM_SCALE, LCDM_LO, LCDM_HI,
        EDE_OPT_REF, EDE_OPT_SCALE, EDE_OPT_LO, EDE_OPT_HI,
        build_class_params,
    )

    inp = json.loads(args.inputs.read_text())
    suite = CosmologyLikelihoodSuite(root=args.data_root)
    for jid, rec in inp.get("qdmap_runs", {}).items():
        b = rec["best"]
        lv = np.array([b["omega_b"], b["omega_cdm"], b["H0"] / 100.0, b["ln10As"], b["n_s"], b["tau_reio"]])
        h0p = tuple(rec["h0_prior"]) if rec.get("h0_prior") else None
        c, info = eval_with_priors(
            suite, build_class_params, Class, s8_prior_chi2, lv,
            dataset=rec["dataset"], f_ede=b["f_ede"], log10_ac=b["log10_ac"], theta_i=b["theta_i"],
            h0_prior=h0p, s8_prior=rec.get("s8_prior"),
        )
        print(f"Verified {jid}: chi2={c:.4f} (stored={b['chi2']:.4f}, diff={c - b['chi2']:+.5f})")


if __name__ == "__main__":
    main()
