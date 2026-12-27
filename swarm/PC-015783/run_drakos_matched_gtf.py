#!/usr/bin/env python3
"""
Generate matched-initial-condition 1D GTF baselines (Drakos et al. 2017
r_cut=200 for isolated DMO and smooth (1+r/r_t)^(-5) taper for tidal r_t=2)
with BOTH innermost-shell central density (rho_c[0] = 10^3 rho_s) and the
exact SphDSMC central-density definition (mean density within the innermost
250 particles, rho_bar(< M_250) = 10^3 rho_s) so kinetic-versus-fluid
comparisons use identical initial conditions and identical central-density
definitions.

Outputs: results/gtf_drakos200_matched.json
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


def build_drakos200_profile(
    r_cut: float = 200.0,
    Mb: float = 0.0,
    rH: float = 0.1,
    clean_pr_tab: bool = False,
) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Reproduce the exact self-consistent outward Poisson ODE density profile
    sampled by make_ics.py for Drakos et al. (2017) energy-truncated NFW
    (optionally in a static Hernquist potential Mb, rH).

    Returns (r_out, rho_out, M_tot).
    """
    r_grid = np.geomspace(1e-6, 5000.0, 6000)
    rho_nfw = 1.0 / (r_grid * (1.0 + r_grid) ** 2)
    _, _, Psi_nfw, (Eps_nfw, f_nfw) = make_ics.build_eddington_df(r_grid, rho_nfw, Mb=Mb, rH=rH)
    Eps_t = float(np.interp(r_cut, r_grid, Psi_nfw))
    lEps = np.log(Eps_nfw)
    lf = np.log(np.maximum(f_nfw, 1e-300))
    f_Et = float(np.exp(np.interp(math.log(Eps_t), lEps, lf)))

    def eval_f_trunc(e):
        fq = np.exp(np.interp(np.log(np.maximum(e, Eps_nfw[0])), lEps, lf, left=-700.0, right=-700.0))
        if clean_pr_tab:
            return np.where((e > Eps_t) & (e <= Eps_nfw[-1]), np.maximum(fq - f_Et, 0.0), 0.0)
        return np.where(e > Eps_t, np.maximum(fq - f_Et, 0.0), 0.0)

    q_v = np.linspace(0.0, 1.0, 200 if clean_pr_tab else 160)
    qw = np.ones_like(q_v)
    qw[0] = qw[-1] = 0.5
    qw *= q_v[1] - q_v[0]
    omq2 = 1.0 - q_v**2

    if clean_pr_tab:
        pr_top = float(Eps_nfw[-1] - Eps_t)
        d_from_top = np.geomspace(1e-5, pr_top, 600)
        pr_tab = np.unique(np.concatenate([[0.0], np.geomspace(1e-7, pr_top * 0.9, 300), pr_top - d_from_top[::-1]]))
        pr_tab = pr_tab[(pr_tab >= 0.0) & (pr_tab <= pr_top)]
    else:
        pr_top = float("inf")
        pr_max = float(Psi_nfw[0] - Eps_t) * 1.02
        pr_tab = np.concatenate([[0.0], np.geomspace(1e-7, pr_max, 500)])

    rho_tab = np.array([
        float(4.0 * math.pi * ((2.0 * p) ** 1.5) * np.dot(eval_f_trunc(Eps_t + p * omq2), q_v**2 * qw)) if p > 0 else 0.0
        for p in pr_tab
    ])

    def rho_fast(p: float, rv: float) -> float:
        if p <= 0.0:
            return 0.0
        if clean_pr_tab and p > pr_top:
            return 1.0 / (rv * (1.0 + rv) ** 2)
        return float(np.interp(p, pr_tab, rho_tab))

    u_grid = np.linspace(math.log(1e-5), math.log(max(r_cut * 2.0, 20.0)), 4000)
    du = u_grid[1] - u_grid[0]
    r_out = np.exp(u_grid)
    rho_out = np.zeros_like(r_out)
    Mc = float(4.0 * math.pi * (np.log1p(r_out[0]) - r_out[0] / (1.0 + r_out[0])))
    pc = float(np.interp(r_out[0], r_grid, Psi_nfw) - Eps_t)
    for i in range(len(r_out)):
        rho_out[i] = rho_fast(pc, r_out[i])
        if i == len(r_out) - 1 or pc <= 0:
            break

        def rhs(u, M, p):
            rv = math.exp(u)
            if p <= 0.0:
                return 0.0, 0.0
            rh = rho_fast(p, rv)
            Mb_v = Mb * (rv / (rv + rH)) ** 2 if Mb > 0.0 else 0.0
            return 4.0 * math.pi * rv**3 * rh, -(M + Mb_v) / rv

        k1M, k1p = rhs(u_grid[i], Mc, pc)
        k2M, k2p = rhs(u_grid[i] + 0.5 * du, Mc + 0.5 * du * k1M, pc + 0.5 * du * k1p)
        k3M, k3p = rhs(u_grid[i] + 0.5 * du, Mc + 0.5 * du * k2M, pc + 0.5 * du * k2p)
        k4M, k4p = rhs(u_grid[i] + du, Mc + du * k3M, pc + du * k3p)
        Mc += (du / 6.0) * (k1M + 2.0 * k2M + 2.0 * k3M + k4M)
        pc += (du / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
    mask = rho_out > 0
    return r_out[mask], rho_out[mask], float(Mc)


def _pack_snap(v: dict) -> dict:
    out = {
        "t_t0": float(v["t_t0"]),
        "rho0": float(v["rho0"]),
        "r_core": float(v["r_core"]),
        "r_c": v["r_c"].tolist(),
        "rho": v["rho"].tolist(),
        "v": v["v"].tolist(),
    }
    if "rho_bar_M" in v:
        out["rho_bar_M"] = float(v["rho_bar_M"])
    if "M_core" in v:
        out["M_core"] = float(v["M_core"])
    return out


def _pack_run(r: dict, include_snaps: bool = True) -> dict:
    out = {
        "t3_t0": float(r["tn_t0"].get(3, float("nan"))),
        "t4_t0": float(r["tn_t0"].get(4, float("nan"))),
        "rho0_min": float(r["rho0_min"]),
        "max_abs_dE_E0": float(r["max_abs_dE_E0"]),
        "t3_mass_t0": {mk: float(d.get(3, float("nan"))) for mk, d in r["tn_mass_t0"].items()},
        "t4_mass_t0": {mk: float(d.get(4, float("nan"))) for mk, d in r["tn_mass_t0"].items()},
        "rho_mass_min": {mk: float(v) for mk, v in r["rho_mass_min"].items()},
    }
    if include_snaps:
        out["saved_rhoc"] = {str(k): _pack_snap(v) for k, v in r["saved_rhoc"].items()}
        out["saved_rhoc_mass"] = {
            mk: {str(k): _pack_snap(v) for k, v in d.items()}
            for mk, d in r["saved_rhoc_mass"].items()
        }
    return out


def main():
    r_dr, rho_dr, Mtot_dr = build_drakos200_profile(200.0, Mb=0.0, rH=0.1)
    mp_100k = Mtot_dr / 100000.0

    def rho_drakos(rr):
        out = np.interp(rr, r_dr, rho_dr, left=0.0, right=0.0)
        lo = rr < r_dr[0]
        if np.any(lo):
            out[lo] = 1.0 / (rr[lo] * (1.0 + rr[lo]) ** 2)
        return out

    res_dr = {"M_tot_drakos200": Mtot_dr}
    for st in [0.2, 0.5, 1.0, 2.0, 5.0]:
        mass_tgts = {"n100k": 250.0 * mp_100k}
        if st == 1.0:
            mass_tgts["n300k"] = 250.0 * (Mtot_dr / 300000.0)
            mass_tgts["n30k"] = 250.0 * (Mtot_dr / 30000.0)
        r = gtf.run_gtf(
            st, alpha=0.5, beta=0.90, n_shells=300, r_min=5e-4, r_max=r_dr[-1] * 0.98,
            eps_u=1e-3, target_rhoc=2e4, max_t0=2500.0, rho_override=rho_drakos,
            save_rhoc_targets=[300.0, 1000.0, 3000.0], rho_mass_targets=mass_tgts,
        )
        rh = gtf.run_gtf(
            st, alpha=1.0, beta=0.75, n_shells=300, r_min=5e-4, r_max=r_dr[-1] * 0.98,
            eps_u=1e-3, target_rhoc=2e4, max_t0=2500.0, rho_override=rho_drakos,
            save_rhoc_targets=[300.0, 1000.0, 3000.0], rho_mass_targets=mass_tgts,
        )
        res_dr[f"vdbt26_s{st}"] = _pack_run(r, include_snaps=True)
        res_dr[f"harm075_s{st}"] = _pack_run(rh, include_snaps=False)
        print(
            f"DMO s={st:3.1f}: vdbT26 t3_inner={res_dr[f'vdbt26_s{st}']['t3_t0']:.3f}, "
            f"t3_m250(100k)={res_dr[f'vdbt26_s{st}']['t3_mass_t0']['n100k']:.3f}; "
            f"harm075 t3_inner={res_dr[f'harm075_s{st}']['t3_t0']:.3f}, "
            f"t3_m250(100k)={res_dr[f'harm075_s{st}']['t3_mass_t0']['n100k']:.3f}",
            flush=True,
        )

    # Also match tidal r_t/r_s = 2.0 (r_cut = 50, smooth (1+r/r_t)^(-5) taper)
    # Exact M_tot inside r_cut=50 from make_ics.py: 1.058827874
    r_f = np.geomspace(1e-6, 50.0, 6000)
    rho_t = gtf.tnfw_rho(r_f, 2.0, 5.0)
    Mtot_t2 = float(np.trapezoid(4.0 * math.pi * r_f**2 * rho_t, r_f) + 2.0 * math.pi * r_f[0] ** 2)
    t2_tgts = {"n100k": 250.0 * (Mtot_t2 / 100000.0)}
    rt2_v = gtf.run_gtf(
        0.5, alpha=0.5, beta=0.90, n_shells=300, r_min=5e-4, r_max=50.0, rt=2.0,
        eps_u=1e-3, target_rhoc=2e4, max_t0=500.0,
        save_rhoc_targets=[300.0, 1000.0, 3000.0], rho_mass_targets=t2_tgts,
    )
    rt2_h = gtf.run_gtf(
        0.5, alpha=1.0, beta=0.75, n_shells=300, r_min=5e-4, r_max=50.0, rt=2.0,
        eps_u=1e-3, target_rhoc=2e4, max_t0=500.0,
        save_rhoc_targets=[300.0, 1000.0, 3000.0], rho_mass_targets=t2_tgts,
    )
    res_dr["M_tot_tidal_rt2"] = Mtot_t2
    res_dr["vdbt26_rt2_s0.5"] = _pack_run(rt2_v, include_snaps=True)
    res_dr["harm075_rt2_s0.5"] = _pack_run(rt2_h, include_snaps=False)
    print(
        f"Tidal rt=2 s=0.5: vdbT26 t3_inner={res_dr['vdbt26_rt2_s0.5']['t3_t0']:.3f}, "
        f"t3_m250(100k)={res_dr['vdbt26_rt2_s0.5']['t3_mass_t0']['n100k']:.3f}",
        flush=True,
    )

    out_path = ROOT / "results" / "gtf_drakos200_matched.json"
    out_path.write_text(json.dumps(res_dr))
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
