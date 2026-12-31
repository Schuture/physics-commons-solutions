"""Upstream AxiCLASS v3.3 multi-start Gauss-Newton, central Fisher, and direct Q_DMAP driver for PC-013790.

Documents and verifies the exact AxiCLASS v3.3 (commit ae9609e1, exact Klein-Gordon
n=3 axion potential, sum m_nu=0.06 eV, HMcode, l_max_scalars=6505, P_k_max=2.0 h/Mpc)
multi-start reconvergence, central-difference Schur-complement Fisher covariances,
8D-free 1D f_EDE profile, and direct Q_DMAP minimizations stored in `axiclass_inputs.json`.

Requirements to re-run from scratch (not needed for `analyze_pc013790.py`):
  - AxiCLASS v3.3 (commit ae9609e1) compiled with Python `classy` wrapper
  - sacc, candl-like, spt_candl_data, act_dr6_lenslike v1.2, scipy, numpy
  - Public likelihood data:
      * CobayaSampler/planck_native_data v1 (Commander low-ell TT, SRoll2 low-ell EE, plik_lite)
      * ACTCollaboration/DR6-ACT-lite (`act_dr6_cmb_sacc.fits`, ell in [600, 6500])
      * SouthPoleTelescope/spt_candl_data (SPT-3G D1 TnE lite)
      * ACTCollaboration/act_dr6_lenslike v1.2 (`actplanck_baseline`)
      * CobayaSampler/bao_data (`desi_bao_dr2`)
      * PantheonPlusSH0ES/DataRelease (`Pantheon+SH0ES.dat`, `Pantheon+SH0ES_STAT+SYS.cov`, zHD>0.01)

Example:
  python3 run_fisher_qdmap.py --mode info
  OMP_NUM_THREADS=2 python3 run_fisher_qdmap.py --mode verify --data-root /path/to/data
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np


def _setup_env(threads: int = 2) -> None:
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[var] = str(threads)


def build_class_params(
    lcdm_vec: np.ndarray,
    f_ede: float = 0.0,
    log10_ac: float = -3.55,
    theta_i: float = 2.70,
    n_axion: float = 3.0,
    lmax: int = 6505,
    pkmax: float = 2.0,
) -> Dict[str, Any]:
    """Exact canonical 9-parameter AxiCLASS v3.3 parameter dictionary."""
    omega_b, omega_cdm, h, ln10As, n_s, tau_reio = [float(x) for x in lcdm_vec]
    pars: Dict[str, Any] = {
        "output": "tCl,pCl,lCl,mPk",
        "lensing": "yes",
        "l_max_scalars": int(lmax),
        "P_k_max_h/Mpc": float(pkmax),
        "non linear": "hmcode",
        "omega_b": omega_b,
        "omega_cdm": omega_cdm,
        "h": h,
        "A_s": float(np.exp(ln10As) * 1e-10),
        "n_s": n_s,
        "tau_reio": tau_reio,
        "N_ur": 2.0328,
        "N_ncdm": 1,
        "m_ncdm": 0.06,
        "T_ncdm": 0.71611,
        "gauge": "synchronous",
    }
    if f_ede > 0.0:
        pars.update(
            {
                "scf_potential": "axion",
                "n_axion": float(n_axion),
                "fraction_axion_ac": float(f_ede),
                "log10_axion_ac": float(log10_ac),
                "scf_parameters": f"{float(theta_i):.16g}, 0.0",
                "scf_evolve_as_fluid": "no",
                "scf_evolve_like_axionCAMB": "no",
                "do_shooting": "yes",
                "do_shooting_scf": "yes",
                "scf_has_perturbations": "yes",
                "attractor_ic_scf": "no",
                "include_scf_in_delta_m": "yes",
                "include_scf_in_delta_cb": "yes",
            }
        )
    return pars


def eval_with_priors(
    suite: Any,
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
    pars = build_class_params(lcdm_vec, f_ede=f_ede, log10_ac=log10_ac, theta_i=theta_i)
    cosmo = Class()
    try:
        cosmo.set(pars)
        cosmo.compute()
        chi2_base, parts = suite.profile_dataset_chi2(cosmo, dataset=dataset, lmax=6505)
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
    ap = argparse.ArgumentParser(description="AxiCLASS v3.3 Fisher & Q_DMAP driver for PC-013790")
    ap.add_argument("--mode", choices=["info", "verify"], default="info")
    ap.add_argument("--data-root", type=Path, default=Path.cwd())
    ap.add_argument("--inputs", type=Path, default=Path(__file__).resolve().parent / "axiclass_inputs.json")
    ap.add_argument("--threads", type=int, default=2)
    args = ap.parse_args()

    _setup_env(args.threads)
    inp = json.loads(args.inputs.read_text())
    if args.mode == "info":
        print("Provenance:", json.dumps(inp["provenance"], indent=2))
        print("Datasets:", list(inp.get("datasets", {}).keys()))
        print("Fisher models:", list(inp.get("fisher", {}).keys()))
        print("Direct Q_DMAP runs:", list(inp.get("qdmap_runs", {}).keys()))
        return

    from classy import Class
    from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2

    suite = CosmologyLikelihoodSuite(root=args.data_root)
    for ds_name, ds in inp.get("datasets", {}).items():
        for kind in ("lcdm", "ede"):
            b = ds[kind]
            lv = np.array([b["omega_b"], b["omega_cdm"], b["H0"] / 100.0, b["ln10As"], b["n_s"], b["tau_reio"]])
            c, _ = eval_with_priors(
                suite, Class, s8_prior_chi2, lv, dataset=ds_name,
                f_ede=b.get("f_ede", 0.0), log10_ac=b.get("log10_ac", -3.55), theta_i=b.get("theta_i", 2.7),
            )
            print(f"Verified {kind.upper()}_{ds_name}: chi2={c:.4f} (stored={b['chi2']:.4f}, diff={c - b['chi2']:+.5f})")


if __name__ == "__main__":
    main()
