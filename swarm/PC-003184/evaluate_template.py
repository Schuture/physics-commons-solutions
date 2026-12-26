#!/usr/bin/env python3
"""
Standalone evaluator for the parametrized Abelian-Higgs cosmic-string SGWB
template with particle losses (PC-003184).

Example usage:
    OMP_NUM_THREADS=1 python3 submission/PC-003184/evaluate_template.py \
        --Gmu 1e-10 --sigma 0 --f-ng 0.0 --model BOS --f-min 1e-17 --f-max 1e9 --n-f 120
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cosmology import Cosmology
from gw_spectrum import (
    ShrinkageLaw,
    analytic_cutoff_freq,
    analytic_rd_plateau_sigma0,
    omega_gw_h2,
)


def evaluate(
    Gmu: float,
    f_hz: np.ndarray,
    sigma: float = 0.0,
    kappa_p: float | None = None,
    Gamma_net: float = 8.0 * 54.0 / math.pi,
    Gamma_art: float = 8.0 * 24.2 / math.pi,
    Gamma_ng: float = 50.0,
    f_ng: float = 0.0,
    ng_branch_sigma: float = 1.0,
    kappa_p_ng: float = 65.34 / math.pi,
    lam: float = 0.5,
    model: str = "BOS",
    q: float = 4.0 / 3.0,
    use_sm_dof: bool = True,
    n_max: int = 1000000000,
    n_log: int = 180,
    n_z: int = 800,
) -> dict:
    cosmo = Cosmology(use_sm_dof=use_sm_dof)
    if kappa_p is None:
        if abs(sigma) < 1e-12:
            kappa_p = 1.0 / 0.2464793381184921  # arXiv:2408.02364v2 Table 2 refit
        elif abs(sigma - 1.0) < 1e-12:
            kappa_p = 65.335 / math.pi  # matches run_analysis.py NLS Type I C_art(r_c)
        elif abs(sigma - 0.5) < 1e-12:
            kappa_p = 88.0 / (2.0 * math.sqrt(math.pi))
        elif abs(sigma - 1.0 / 3.0) < 1e-12:
            kappa_p = 81.0 / (1792.0 * math.pi * (2.0 * math.pi) ** 4)
        else:
            kappa_p = 1.0 / 0.2464793381184921

    if abs(sigma) < 1e-12:
        Gamma_main = Gamma_net
    elif abs(sigma - 1.0) < 1e-12:
        Gamma_main = Gamma_art
    else:
        Gamma_main = Gamma_ng

    # Match run_analysis.py: when lattice_fits.json exists, use exact C_art_rc_nls for sigma=1
    lat_json = Path(__file__).resolve().parent / "data" / "lattice_fits.json"
    if lat_json.exists() and abs(sigma - 1.0) < 1e-12 and abs(kappa_p - 65.335 / math.pi) < 1e-3:
        lat = json.loads(lat_json.read_text())
        kappa_p = lat["artificial_type1_fits"]["C_art_rc_nls"][0] / math.pi
        kappa_p_ng = kappa_p
    elif lat_json.exists() and abs(ng_branch_sigma - 1.0) < 1e-12 and abs(kappa_p_ng - 65.34 / math.pi) < 1e-3:
        lat = json.loads(lat_json.read_text())
        kappa_p_ng = lat["artificial_type1_fits"]["C_art_rc_nls"][0] / math.pi

    law_main = ShrinkageLaw(Gmu=Gmu, Gamma=Gamma_main, kappa_p=kappa_p, sigma=sigma, lam=lam)
    spec_main = omega_gw_h2(f_hz, law_main, cosmo, model=model, q=q, n_max=n_max, n_log=n_log, n_z=n_z)

    if f_ng > 0.0:
        Gamma_branch = Gamma_art if abs(ng_branch_sigma - 1.0) < 1e-12 else Gamma_ng
        law_ng = ShrinkageLaw(
            Gmu=Gmu, Gamma=Gamma_branch,
            kappa_p=kappa_p_ng if ng_branch_sigma > 0.0 else 0.0,
            sigma=ng_branch_sigma, lam=lam,
        )
        spec_ng = omega_gw_h2(f_hz, law_ng, cosmo, model=model, q=q, n_max=n_max, n_log=n_log, n_z=n_z)
        spec_tot = (1.0 - f_ng) * spec_main + f_ng * spec_ng
    else:
        spec_ng = np.zeros_like(spec_main)
        spec_tot = spec_main

    meta = {
        "Gmu": Gmu, "sigma": sigma, "Gamma_main": Gamma_main, "kappa_p": kappa_p, "lam": lam,
        "f_ng": f_ng, "ng_branch_sigma": ng_branch_sigma,
        "model": model, "q": q, "use_sm_dof": use_sm_dof, "n_max": n_max, "n_z": n_z,
        "scales": analytic_cutoff_freq(law_main, cosmo),
    }
    if abs(sigma) < 1e-12:
        meta["analytic_rd_plateau_const_dof_h2"] = analytic_rd_plateau_sigma0(Gmu, Gamma_net, kappa_p, cosmo)
    return {"meta": meta, "f_hz": f_hz.tolist(), "omega_gw_h2_main": spec_main.tolist(), "omega_gw_h2_ng_branch": spec_ng.tolist(), "omega_gw_h2_total": spec_tot.tolist()}


def main() -> None:
    p = argparse.ArgumentParser(description="Evaluate Abelian-Higgs cosmic string SGWB template")
    p.add_argument("--Gmu", type=float, default=1e-10)
    p.add_argument("--sigma", type=float, default=0.0)
    p.add_argument("--kappa-p", type=float, default=None)
    p.add_argument("--f-ng", type=float, default=0.0)
    p.add_argument("--ng-branch-sigma", type=float, default=1.0)
    p.add_argument("--lam", type=float, default=0.5)
    p.add_argument("--model", type=str, default="BOS", choices=["BOS", "VOS", "LRS"])
    p.add_argument("--q", type=float, default=4.0 / 3.0)
    p.add_argument("--no-sm-dof", action="store_true")
    p.add_argument("--f-min", type=float, default=1e-12)
    p.add_argument("--f-max", type=float, default=1e10)
    p.add_argument("--n-f", type=int, default=60)
    p.add_argument("--n-max", type=int, default=1000000000)
    p.add_argument("--n-log", type=int, default=180)
    p.add_argument("--n-z", type=int, default=800)
    p.add_argument("--out", type=str, default=None)
    args = p.parse_args()

    f_hz = np.geomspace(args.f_min, args.f_max, args.n_f)
    res = evaluate(
        Gmu=args.Gmu, f_hz=f_hz, sigma=args.sigma, kappa_p=args.kappa_p,
        f_ng=args.f_ng, ng_branch_sigma=args.ng_branch_sigma, lam=args.lam,
        model=args.model, q=args.q, use_sm_dof=not args.no_sm_dof,
        n_max=args.n_max, n_log=args.n_log, n_z=args.n_z,
    )
    if args.out:
        Path(args.out).write_text(json.dumps(res, indent=2))
        print(f"Wrote {args.out}")
    else:
        print(json.dumps(res["meta"], indent=2))
        for fv, ov in list(zip(res["f_hz"], res["omega_gw_h2_total"]))[:: max(1, args.n_f // 12)]:
            print(f"  f={fv:.3e} Hz : h^2 Omega_GW = {ov:.4e}")


if __name__ == "__main__":
    main()
