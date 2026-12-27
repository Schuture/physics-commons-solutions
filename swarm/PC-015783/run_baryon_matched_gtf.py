#!/usr/bin/env python3
"""
Generate matched-initial-condition 1D GTF baselines for the compact static
Hernquist baryon benchmark (BM10_c shape, sigma_tilde = 0.5) using BOTH:
  - innermost-shell central density (rho_c[0] = 10^3 rho_s), and
  - the exact SphDSMC central-density definition (mean density within the
    innermost 250 particles, rho_bar(< M_250) = 10^3 rho_s, for N_p = 1e5
    and N_p = 3e5).

Computes:
  1. Primary matched-IC baseline: exact smooth Drakos+2017+Hernquist ODE
     profile sampled by make_ics.py (r_cut = 200, M_tot = 44.0454), for
     vdbT26 (0.5, 0.90) and harm075 (1.0, 0.75), plus GTF resolution and
     timestep checks (n_shells = 600, eps_u = 5e-4).
  2. Realization-profile cross-check: initialized directly from the binned
     SphDSMC initial profile results/dsmc/baryon_n100k_BM10c_s05_prof_init.txt
     (reproducing the ~151.6 innermost-shell and ~155.6 250-particle-mean
     values discussed during review).
  3. Clean-pr_tab control: matched to make_ics.py --clean-pr-tab (r_cut = 200,
     M_tot = 44.6106), confirming the kinetic-vs-fluid baryon timing offset is
     independent of the inner pr_tab grid resolution in make_ics.py.
  4. Untruncated NFW + Hernquist reference (r_max = 200).

Outputs: results/gtf_baryon_matched.json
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
from run_drakos_matched_gtf import build_drakos200_profile, _pack_run

# BM10_c Hernquist parameters in code units (G=1, r_s=1, rho_s=1, M_s=4*pi)
MB_BM10C = 2.0 * math.pi * (237314011.448 / 36977584.43603558) * (1.4052631578947368 / 3.8) ** 3
RH_BM10C = 1.4052631578947368 / 3.8
SIGMA_TILDE = 0.5


def make_ode_rho_fn(r_dr: np.ndarray, rho_dr: np.ndarray):
    def rho_fn(rr: np.ndarray) -> np.ndarray:
        out = np.interp(rr, r_dr, rho_dr, left=0.0, right=0.0)
        lo = rr < r_dr[0]
        if np.any(lo):
            out[lo] = 1.0 / (rr[lo] * (1.0 + rr[lo]) ** 2)
        return out

    return rho_fn


def make_prof_init_rho_fn(prof_path: Path):
    arr = np.loadtxt(prof_path, comments="#")
    r_p, rho_p = arr[:, 2], arr[:, 4]

    def rho_fn(rr: np.ndarray) -> np.ndarray:
        out = np.interp(rr, r_p, rho_p, left=0.0, right=0.0)
        lo = rr < r_p[0]
        if np.any(lo):
            out[lo] = 1.0 / (rr[lo] * (1.0 + rr[lo]) ** 2)
        return out

    return rho_fn


def main():
    out = {
        "Mb": MB_BM10C,
        "rH": RH_BM10C,
        "sigma_tilde": SIGMA_TILDE,
    }

    # 1. Exact smooth make_ics.py Drakos+2017+Hernquist ODE profile (primary baseline)
    r_dr, rho_dr, Mtot_ode = build_drakos200_profile(200.0, Mb=MB_BM10C, rH=RH_BM10C, clean_pr_tab=False)
    rho_ode = make_ode_rho_fn(r_dr, rho_dr)
    m_tgts = {
        "n100k": 250.0 * (Mtot_ode / 100000.0),
        "n300k": 250.0 * (Mtot_ode / 300000.0),
    }
    out["M_tot_ode"] = Mtot_ode
    out["M_250_ode"] = m_tgts

    r_ode_v = gtf.run_gtf(
        SIGMA_TILDE, alpha=0.5, beta=0.90, n_shells=300, r_min=5e-4, r_max=r_dr[-1] * 0.98,
        Mb=MB_BM10C, rH=RH_BM10C, eps_u=1e-3, target_rhoc=2e4, max_t0=500.0,
        rho_override=rho_ode, save_rhoc_targets=[300.0, 1000.0, 3000.0], rho_mass_targets=m_tgts,
    )
    r_ode_h = gtf.run_gtf(
        SIGMA_TILDE, alpha=1.0, beta=0.75, n_shells=300, r_min=5e-4, r_max=r_dr[-1] * 0.98,
        Mb=MB_BM10C, rH=RH_BM10C, eps_u=1e-3, target_rhoc=2e4, max_t0=500.0,
        rho_override=rho_ode, save_rhoc_targets=[300.0, 1000.0, 3000.0], rho_mass_targets=m_tgts,
    )
    r_ode_n600 = gtf.run_gtf(
        SIGMA_TILDE, alpha=0.5, beta=0.90, n_shells=600, r_min=5e-4, r_max=r_dr[-1] * 0.98,
        Mb=MB_BM10C, rH=RH_BM10C, eps_u=1e-3, target_rhoc=2e4, max_t0=500.0,
        rho_override=rho_ode, save_rhoc_targets=[1000.0], rho_mass_targets=m_tgts,
    )
    r_ode_eps5 = gtf.run_gtf(
        SIGMA_TILDE, alpha=0.5, beta=0.90, n_shells=300, r_min=5e-4, r_max=r_dr[-1] * 0.98,
        Mb=MB_BM10C, rH=RH_BM10C, eps_u=5e-4, target_rhoc=2e4, max_t0=500.0,
        rho_override=rho_ode, save_rhoc_targets=[1000.0], rho_mass_targets=m_tgts,
    )
    out["bm10c_ode_vdbt26"] = _pack_run(r_ode_v, include_snaps=True)
    out["bm10c_ode_harm075"] = _pack_run(r_ode_h, include_snaps=False)
    out["bm10c_ode_vdbt26_n600"] = _pack_run(r_ode_n600, include_snaps=False)
    out["bm10c_ode_vdbt26_eps5e4"] = _pack_run(r_ode_eps5, include_snaps=False)

    # 2. Binned realization profile cross-check (baryon_n100k_BM10c_s05_prof_init.txt)
    prof_path = ROOT / "results" / "dsmc" / "baryon_n100k_BM10c_s05_prof_init.txt"
    if prof_path.exists():
        rho_pi = make_prof_init_rho_fn(prof_path)
        r_pi_v = gtf.run_gtf(
            SIGMA_TILDE, alpha=0.5, beta=0.90, n_shells=300, r_min=5e-4, r_max=200.0,
            Mb=MB_BM10C, rH=RH_BM10C, eps_u=1e-3, target_rhoc=2e4, max_t0=500.0,
            rho_override=rho_pi, save_rhoc_targets=[300.0, 1000.0, 3000.0], rho_mass_targets=m_tgts,
        )
        r_pi_h = gtf.run_gtf(
            SIGMA_TILDE, alpha=1.0, beta=0.75, n_shells=300, r_min=5e-4, r_max=200.0,
            Mb=MB_BM10C, rH=RH_BM10C, eps_u=1e-3, target_rhoc=2e4, max_t0=500.0,
            rho_override=rho_pi, save_rhoc_targets=[1000.0], rho_mass_targets=m_tgts,
        )
        out["bm10c_prof_init_vdbt26"] = _pack_run(r_pi_v, include_snaps=True)
        out["bm10c_prof_init_harm075"] = _pack_run(r_pi_h, include_snaps=False)

    # 3. Clean-pr_tab ODE control (matches make_ics.py --clean-pr-tab)
    r_cl, rho_cl, Mtot_cl = build_drakos200_profile(200.0, Mb=MB_BM10C, rH=RH_BM10C, clean_pr_tab=True)
    rho_clean = make_ode_rho_fn(r_cl, rho_cl)
    m_tgts_cl = {"n100k": 250.0 * (Mtot_cl / 100000.0)}
    out["M_tot_clean_ode"] = Mtot_cl
    out["M_250_clean_ode"] = m_tgts_cl
    r_cl_v = gtf.run_gtf(
        SIGMA_TILDE, alpha=0.5, beta=0.90, n_shells=300, r_min=5e-4, r_max=r_cl[-1] * 0.98,
        Mb=MB_BM10C, rH=RH_BM10C, eps_u=1e-3, target_rhoc=2e4, max_t0=500.0,
        rho_override=rho_clean, save_rhoc_targets=[300.0, 1000.0, 3000.0], rho_mass_targets=m_tgts_cl,
    )
    r_cl_h = gtf.run_gtf(
        SIGMA_TILDE, alpha=1.0, beta=0.75, n_shells=300, r_min=5e-4, r_max=r_cl[-1] * 0.98,
        Mb=MB_BM10C, rH=RH_BM10C, eps_u=1e-3, target_rhoc=2e4, max_t0=500.0,
        rho_override=rho_clean, save_rhoc_targets=[1000.0], rho_mass_targets=m_tgts_cl,
    )
    out["bm10c_clean_ode_vdbt26"] = _pack_run(r_cl_v, include_snaps=True)
    out["bm10c_clean_ode_harm075"] = _pack_run(r_cl_h, include_snaps=False)

    # 4. Untruncated NFW + Hernquist reference (r_max = 200)
    r_un_v = gtf.run_gtf(
        SIGMA_TILDE, alpha=0.5, beta=0.90, n_shells=300, r_min=5e-4, r_max=200.0,
        Mb=MB_BM10C, rH=RH_BM10C, eps_u=1e-3, target_rhoc=2e4, max_t0=500.0,
        save_rhoc_targets=[300.0, 1000.0, 3000.0], rho_mass_targets=m_tgts,
    )
    out["bm10c_untrunc_vdbt26"] = _pack_run(r_un_v, include_snaps=True)

    out_path = ROOT / "results" / "gtf_baryon_matched.json"
    out_path.write_text(json.dumps(out))

    print("Matched-IC BM10_c (sigma_tilde=0.5) 1D GTF summary:")
    for k in [
        "bm10c_ode_vdbt26",
        "bm10c_ode_vdbt26_n600",
        "bm10c_ode_vdbt26_eps5e4",
        "bm10c_ode_harm075",
        "bm10c_prof_init_vdbt26",
        "bm10c_prof_init_harm075",
        "bm10c_clean_ode_vdbt26",
        "bm10c_clean_ode_harm075",
        "bm10c_untrunc_vdbt26",
    ]:
        if k not in out:
            continue
        d = out[k]
        m100 = d["t3_mass_t0"].get("n100k", float("nan"))
        m300 = d["t3_mass_t0"].get("n300k", float("nan"))
        print(f"  {k:26s}  t3_inner={d['t3_t0']:7.3f}  t3_m250(100k)={m100:7.3f}  t3_m250(300k)={m300:7.3f}  rho0_min={d['rho0_min']:6.3f}")
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
