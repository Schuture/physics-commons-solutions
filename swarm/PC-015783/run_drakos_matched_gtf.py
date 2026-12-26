#!/usr/bin/env python3
"""
Generate matched Drakos et al. (2017) r_cut=200 (M_tot=45.0441) 1D GTF baselines
so kinetic SphDSMC runs start from the exact same initial density profile.

Outputs: submission/PC-015783/results/gtf_drakos200_matched.json
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import gtf_solver as gtf
import make_ics


def build_drakos200_profile(r_cut: float = 200.0):
    r_grid = np.geomspace(1e-6, 5000.0, 6000)
    rho_nfw = 1.0 / (r_grid * (1.0 + r_grid) ** 2)
    _, _, Psi_nfw, (Eps_nfw, f_nfw) = make_ics.build_eddington_df(r_grid, rho_nfw)
    Eps_t = float(np.interp(r_cut, r_grid, Psi_nfw))
    lEps = np.log(Eps_nfw)
    lf = np.log(np.maximum(f_nfw, 1e-300))
    f_Et = float(np.exp(np.interp(math.log(Eps_t), lEps, lf)))

    def eval_f_trunc(e):
        fq = np.exp(np.interp(np.log(np.maximum(e, Eps_nfw[0])), lEps, lf, left=-700.0, right=-700.0))
        return np.where(e > Eps_t, np.maximum(fq - f_Et, 0.0), 0.0)

    q_v = np.linspace(0.0, 1.0, 160)
    qw = np.ones_like(q_v)
    qw[0] = qw[-1] = 0.5
    qw *= q_v[1] - q_v[0]
    omq2 = 1.0 - q_v**2
    pr_max = float(Psi_nfw[0] - Eps_t) * 1.02
    pr_tab = np.concatenate([[0.0], np.geomspace(1e-7, pr_max, 500)])
    rho_tab = np.array([
        float(4.0 * math.pi * ((2.0 * p) ** 1.5) * np.dot(eval_f_trunc(Eps_t + p * omq2), q_v**2 * qw)) if p > 0 else 0.0
        for p in pr_tab
    ])
    u_grid = np.linspace(math.log(1e-5), math.log(400.0), 4000)
    du = u_grid[1] - u_grid[0]
    r_out = np.exp(u_grid)
    rho_out = np.zeros_like(r_out)
    Mc = float(4.0 * math.pi * (np.log1p(r_out[0]) - r_out[0] / (1.0 + r_out[0])))
    pc = float(np.interp(r_out[0], r_grid, Psi_nfw) - Eps_t)
    for i in range(len(r_out)):
        rho_out[i] = float(np.interp(pc, pr_tab, rho_tab)) if pc > 0 else 0.0
        if i == len(r_out) - 1 or pc <= 0:
            break

        def rhs(u, M, p):
            rv = math.exp(u)
            rh = float(np.interp(p, pr_tab, rho_tab)) if p > 0 else 0.0
            return 4.0 * math.pi * rv**3 * rh, -M / rv

        k1M, k1p = rhs(u_grid[i], Mc, pc)
        k2M, k2p = rhs(u_grid[i] + 0.5 * du, Mc + 0.5 * du * k1M, pc + 0.5 * du * k1p)
        k3M, k3p = rhs(u_grid[i] + 0.5 * du, Mc + 0.5 * du * k2M, pc + 0.5 * du * k2p)
        k4M, k4p = rhs(u_grid[i] + du, Mc + du * k3M, pc + du * k3p)
        Mc += (du / 6.0) * (k1M + 2.0 * k2M + 2.0 * k3M + k4M)
        pc += (du / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
    mask = rho_out > 0
    return r_out[mask], rho_out[mask]


def main():
    r_dr, rho_dr = build_drakos200_profile(200.0)

    def rho_drakos(rr):
        out = np.interp(rr, r_dr, rho_dr, left=0.0, right=0.0)
        lo = rr < r_dr[0]
        if np.any(lo):
            out[lo] = 1.0 / (rr[lo] * (1.0 + rr[lo]) ** 2)
        return out

    res_dr = {}
    for st in [0.2, 0.5, 1.0, 2.0, 5.0]:
        r = gtf.run_gtf(st, alpha=0.5, beta=0.90, n_shells=300, r_min=5e-4, r_max=r_dr[-1] * 0.98,
                        eps_u=1e-3, target_rhoc=1e4, max_t0=2500.0, rho_override=rho_drakos, save_rhoc_targets=[300.0, 1000.0, 3000.0])
        rh = gtf.run_gtf(st, alpha=1.0, beta=0.75, n_shells=300, r_min=5e-4, r_max=r_dr[-1] * 0.98,
                         eps_u=1e-3, target_rhoc=1e4, max_t0=2500.0, rho_override=rho_drakos, save_rhoc_targets=[300.0, 1000.0, 3000.0])
        res_dr[f"vdbt26_s{st}"] = {
            "t3_t0": r["tn_t0"].get(3, float("nan")),
            "t4_t0": r["tn_t0"].get(4, float("nan")),
            "rho0_min": r["rho0_min"],
            "saved_rhoc": {
                str(k): {"t_t0": v["t_t0"], "rho0": v["rho0"], "r_core": v["r_core"], "r_c": v["r_c"].tolist(), "rho": v["rho"].tolist(), "v": v["v"].tolist()}
                for k, v in r["saved_rhoc"].items()
            },
        }
        res_dr[f"harm075_s{st}"] = {
            "t3_t0": rh["tn_t0"].get(3, float("nan")),
            "t4_t0": rh["tn_t0"].get(4, float("nan")),
            "rho0_min": rh["rho0_min"],
        }
    out_path = ROOT / "results" / "gtf_drakos200_matched.json"
    out_path.write_text(json.dumps(res_dr))
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
