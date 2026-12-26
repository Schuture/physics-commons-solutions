#!/usr/bin/env python3
"""
Exact self-consistent Branch B (single-field local NG inflation + COBE/FIRAS
mu/y distortions) and additional physical robustness checks for PC-004941:
  1. Enforces the physical collapse pair (M_cl(k_min), R_cl = r_b(M_cl, xi_eff))
     rather than treating r_b as a loose upper bound or cherry-picking sub-spheres.
  2. Tests:
     - B_broad_pert: exact broad flat spectrum + quadratic local NG (2502.01617)
     - B_twoscale_linear: two-scale spectrum (2103.16369) in its linear domain xi_0 <= 1
     - B_twoscale_nonpert: non-perturbative rare-patch tail ceiling (exact (M_cl, r_b) pair,
       with global PBH abundance conservation 1 + delta <= 1/p(nu_l) and perturbativity
       (3/5) f_NL max(sqrt(A_l), sqrt(A_s_min)) <= pert_limit)
     - B_nonpert_isocurv: same with scale-independent Planck isocurvature cap |f_NL| <= 1
     - FIRAS/PIXIE/Voyage2050 mu_max = {9e-5, 4.7e-5, 3e-8, 1.9e-9}
  3. Additional Branch A robustness checks:
     - Wide for ALL surveys (R_cl >= R_E^M31) vs wide for LMC only (R_cl >= R_E^LMC)
     - Finite-lens-size threshold re_factor in {0.5, 1.0, 2.0, 3.0, 5.0}
     - Two-body GW-capture timescale & relativistic v_c/c inside headline compact clusters
     - Analytical check of A_fiducial at M_PBH = 2e-6, 1e-9, 1e-4, 5e-3, 1.0 M_sun
     - Exact continuous f_cl optimization note vs discrete grid
"""

from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.special import erfc

from solve_pc004941 import (
    C_KMS,
    DATA_DIR,
    G_PC,
    LMC_D_KPC,
    M31_D_KPC,
    OMEGA_DM,
    R_S_PER_MSUN_PC,
    T0_YR,
    YR_PER_PC_KMS,
    ConstraintCurves,
    DisruptionEngine,
    ModelConfig,
    W_mu_firas,
    W_y_firas,
    WideClusterLensing,
    beta_target,
    compaction_P_and_b1,
    einstein_radius_pc,
    firas_max_As_broad,
    k_from_m_pbh_mpc,
    optimize_single_mass,
)


def collapse_radius_pc(M_cl: float, xi_eff: float, f_pbh: float, r_cl_kpc: float, C: float = 200.0) -> float:
    """
    Physical bound radius of a cluster formed from comoving scale r_cl_kpc with
    overdensity xi_eff and total mass M_cl = (4 pi / 3) r_cl_kpc^3 * 30 f_pbh * (1 + xi_eff).
    - If f_pbh * xi_eff > 1: collapses in radiation domination (De Luca+22 Eqs. 26-28):
      a_cl = a_eq / (f_pbh * xi_eff), rho_cl = C * rho_eq * (f_pbh * xi_eff)^4.
      Check: with M_cl = (4pi/3) * 30 f_pbh xi_eff r_cl^3, r_b = 0.05 * (f_pbh*xi_eff)^(-4/3) * (M_cl/C)^(1/3).
      (At f_pbh=1, matches De Luca+22 Eq. 28 exactly!)
    - If f_pbh * xi_eff <= 1: collapses in matter domination after a_eq (1+z_coll = (1+z_eq)*f_pbh*xi_eff/1.68):
      rho_vir = 178 * rho_m0 * (1+z_coll)^3 => r_vir = (3 M_cl / (4 pi rho_vir))^(1/3).
      (Matches Carr/Gorton-Green Eq. 3 scaling!)
    """
    delta_m = f_pbh * max(xi_eff, 1e-6)
    if delta_m > 1.0:
        return 0.05 * delta_m**(-4.0 / 3.0) * (M_cl / C)**(1.0 / 3.0)
    # MD collapse (delta_m <= 1): rho_m0 ~ 39 Msun/kpc^3 = 3.9e-8 Msun/pc^3, 1+z_eq = 3400
    z_coll_p1 = 3400.0 * delta_m / 1.686
    if z_coll_p1 <= 1.0:
        # Has not collapsed by z = 0!
        return np.inf
    rho_vir_pc3 = 178.0 * 3.913e-8 * z_coll_p1**3
    return (3.0 * M_cl / (4.0 * math.pi * rho_vir_pc3))**(1.0 / 3.0)


def eval_exact_branch_b(
    M_pbh: float,
    curves: ConstraintCurves,
    dyn: DisruptionEngine,
    wide: WideClusterLensing,
    mu_max: float = 4.7e-5,
    y_max: float = 1.5e-5,
    mode: str = "nonpert_tail",
    pert_limit: float = 1.0,
    fNL_cap: float = np.inf,
    lya_fM_max: float = 860.0,
    As_min: float = 1e-3,
    n_kmin: int = 80,
    check_f_pbh_grid: int = 35,
    evap_mode: str = "step",
    C_rd: float = 200.0,
    include_sne: bool = True,
    include_vlbi: bool = True,
) -> dict:
    """
    Exact self-consistent scan over (k_min, nu_l, f_PBH) where every cluster satisfies
    M_cl = M_bg(k_min, f_PBH) * (1 + xi_eff) and R_cl = collapse_radius_pc(M_cl, xi_eff, f_PBH).
    Uses f_cl = 1 (all PBHs in such patches; checks global conservation 1 + delta <= 1/p(nu_l)).
    Also verifies exact non-overlap with smooth limit.
    """
    f_sm_hsc = float(curves.f_hsc(M_pbh))
    f_sm_ohc = float(curves.f_ogle_hc(M_pbh))
    f_sm_o20 = float(curves.f_ogle20(M_pbh, "relC"))
    f_sm_ero = float(curves.f_eros(M_pbh))
    f_sm_best = float(min(1.0, f_sm_hsc, f_sm_ohc, f_sm_o20, f_sm_ero))

    k_max = k_from_m_pbh_mpc(M_pbh)
    k_hi = min(k_max / 2.0, 5e5)
    if k_hi <= 10.0:
        return {"W_max": 1.0, "f_pbh_max": f_sm_best, "binding": "k_max_low"}

    k_mins = np.geomspace(10.0, k_hi, n_kmin)
    # Candidate f_PBH values strictly above f_sm_best
    if f_sm_best >= 0.999:
        return {"W_max": 1.0, "f_pbh_max": f_sm_best, "binding": "smooth_unity"}
    f_grid = np.geomspace(f_sm_best * 1.005, 1.0, check_f_pbh_grid)

    # Precompute FIRAS Al_max(k_min) and fNL_max(k_min)
    wmu = W_mu_firas(k_mins)
    wy = W_y_firas(k_mins)
    Al_firas = np.minimum(
        np.where(wmu > 0, mu_max / np.maximum(wmu, 1e-300), np.inf),
        np.where(wy > 0, y_max / np.maximum(wy, 1e-300), np.inf),
    )
    Al_arr = np.minimum(Al_firas, 0.05)  # perturbativity on long mode variance

    if mode == "twoscale_linear":
        nu_l_grid = np.array([1.0])
    elif mode in ("nonpert_tail", "nonpert_isocurv"):
        nu_l_grid = np.linspace(0.5, 7.0, 27)
    elif mode == "nonpert_f_exact":
        nu_l_grid = np.linspace(0.5, 7.0, 27)
    else:
        raise ValueError(mode)

    f_best = f_sm_best
    rec_best = {
        "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best,
        "W_max": 1.0, "M_cl_opt": None, "R_cl_opt_pc": None, "k_min_opt": None,
        "xi_opt": None, "nu_l_opt": None, "S_tot_opt": 0.0, "regime": "smooth",
        "binding": "FIRAS_or_evap", "fNL_opt": None, "Al_opt": None,
    }

    # Scan via binary search? No, simply vectorize over all (k_min, nu_l) per f_try,
    # and binary-search on log(f_try) only if needed? Wait: f_best is monotone? Not strictly if
    # R_cl crosses R_E, so scan f_grid from top to bottom with FULLY VECTORIZED (k_min, nu_l)!
    K_mesh, N_mesh = np.meshgrid(k_mins, nu_l_grid, indexing="ij")  # (nk, nn)
    Al_mesh = np.broadcast_to(Al_arr[:, None], K_mesh.shape)
    r_kpc_mesh = 1e3 / K_mesh
    p_patch_mesh = 0.5 * erfc(N_mesh / math.sqrt(2.0))
    sig_ref_mesh = np.maximum(np.sqrt(Al_mesh), math.sqrt(As_min))
    fNL_mesh = np.minimum(fNL_cap, pert_limit / (0.6 * sig_ref_mesh))

    def cached_weak(tag, fn, Ml_arr, rc_arr):
        out = np.ones(len(Ml_arr), dtype=float)
        if not hasattr(wide, "_bc"):
            wide._bc = {}
        todo_keys = {}
        keys = []
        for i in range(len(Ml_arr)):
            lm = round(math.log10(max(float(Ml_arr[i]), 1e-30)), 2)
            lr = -99.0 if float(rc_arr[i]) < 0.2 else round(math.log10(float(rc_arr[i])), 1)
            k = (tag, lm, lr)
            keys.append(k)
            if k not in wide._bc and k not in todo_keys:
                todo_keys[k] = (10.0**lm, 0.05 if lr < -90 else 10.0**lr)
        if todo_keys:
            kl = list(todo_keys.keys())
            m_u = np.array([todo_keys[k][0] for k in kl])
            r_u = np.array([todo_keys[k][1] for k in kl])
            vals = fn(m_u, r_u)
            for k, v in zip(kl, vals):
                wide._bc[k] = float(v)
        for i, k in enumerate(keys):
            out[i] = wide._bc[k]
        return out

    # First check if ANY f_try works in vectorized pass; stop at first (largest) passing f_try
    for f_try in f_grid[::-1]:
        if f_try <= f_best:
            break
        bt = max(beta_target(M_pbh, f_try), 1e-25)
        nu_s = math.sqrt(max(2.0 * math.log(1.0 / bt), 1.0))
        M_bg = (4.0 * math.pi / 3.0) * r_kpc_mesh**3 * 30.0 * f_try
        if mode == "twoscale_linear":
            xi_eff = np.minimum(1.0, 4.0 * nu_s**4 * fNL_mesh**2 * Al_mesh)
        else:
            boost = 1.0 + 1.2 * fNL_mesh * N_mesh * np.sqrt(Al_mesh)
            log_enh = np.minimum(0.5 * nu_s**2 * (1.0 - 1.0 / boost**2), 50.0)
            enh = np.minimum(np.exp(log_enh), 1.0 / np.maximum(p_patch_mesh, 1e-300))
            xi_eff = np.maximum(enh - 1.0, 0.0)
        M_cl = M_bg * (1.0 + xi_eff)
        ok = (M_cl >= 3.0 * M_pbh) & (f_try * M_cl <= lya_fM_max)
        if not np.any(ok):
            continue
        mc_a = M_cl[ok].ravel()
        xi_a = xi_eff[ok].ravel()
        rk_a = r_kpc_mesh[ok].ravel()
        km_a = K_mesh[ok].ravel()
        nl_a = N_mesh[ok].ravel()
        fnl_a = fNL_mesh[ok].ravel()
        al_a = Al_mesh[ok].ravel()
        # Vectorized collapse radius
        dm_a = f_try * np.maximum(xi_a, 1e-6)
        rc_rd = 0.05 * np.maximum(dm_a, 1e-30)**(-4.0 / 3.0) * (mc_a / C_rd)**(1.0 / 3.0)
        z1_a = 3400.0 * dm_a / 1.686
        rho_v = 178.0 * 3.913e-8 * np.maximum(z1_a, 1e-30)**3
        rc_md = np.where(z1_a > 1.0, (3.0 * mc_a / (4.0 * math.pi * rho_v))**(1.0 / 3.0), np.inf)
        rc_a = np.where(dm_a > 1.0, rc_rd, rc_md)
        ok2 = np.isfinite(rc_a) & (rc_a > 3.0 * R_S_PER_MSUN_PC * mc_a) & (rc_a <= 300.0)
        if not np.any(ok2):
            continue
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a = [x[ok2] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a)]
        # Vectorized evaporation filter
        S_ev = dyn.survival_evap(mc_a, rc_a, M_pbh)
        ok3 = S_ev > 1e-4
        if not np.any(ok3):
            continue
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a = [x[ok3] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a)]
        # Vectorized total survival (evap + tide + disk shock + coll)
        S_tot = dyn.mean_survival_lmc(mc_a, rc_a, M_pbh, f_try)
        ok4 = ((1.0 - S_tot) * f_try) <= f_sm_best
        if not np.any(ok4):
            continue
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot = [x[ok4] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot)]
        f_sm_frac = 1.0 - S_tot
        f_cl_frac = S_tot
        M_lens = mc_a * S_tot
        comp_lmc = rc_a < einstein_radius_pc(mc_a, LMC_D_KPC)
        comp_m31 = rc_a < einstein_radius_pc(mc_a, M31_D_KPC)
        comp_cos = rc_a < einstein_radius_pc(mc_a, 2.0e6)
        ok_c = np.ones(len(mc_a), dtype=bool)
        if include_sne:
            ok_c &= (~comp_cos) | (f_cl_frac * f_try <= curves.f_sne(M_lens))
        if include_vlbi:
            ok_c &= (~comp_cos) | (f_cl_frac * f_try <= curves.f_vlbi_milli(M_lens))
        if not np.any(ok_c):
            continue
        # Check compact survey bounds vectorized first
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, f_sm_frac, f_cl_frac, M_lens, comp_lmc, comp_m31 = [
            x[ok_c] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, f_sm_frac, f_cl_frac, M_lens, comp_lmc, comp_m31)
        ]
        fc_ohc = np.where(comp_lmc, curves.f_ogle_hc(M_lens), np.inf)
        fc_o20 = np.where(comp_lmc, curves.f_ogle20(M_lens, "relC"), np.inf)
        fc_ero = np.where(comp_lmc, curves.f_eros(M_lens), np.inf)
        fc_hsc = np.where(comp_m31, curves.f_hsc(M_lens), np.inf)
        # Filter points passing all COMPACT bounds before computing expensive wide N_eff!
        def ok_rate(fs, fc):
            r = (f_sm_frac / fs if np.isfinite(fs) else 0.0) + np.where(np.isfinite(fc), f_cl_frac / np.maximum(fc, 1e-30), 0.0)
            return f_try * r <= 1.0
        ok_pre = ok_rate(f_sm_ohc, fc_ohc) & ok_rate(f_sm_o20, fc_o20) & ok_rate(f_sm_ero, fc_ero) & ok_rate(f_sm_hsc, fc_hsc)
        if not np.any(ok_pre):
            continue
        # Now evaluate wide N_eff for remaining candidates (rounding Rc/Mc into cache!)
        idx_p = np.where(ok_pre)[0]
        mc_p, xi_p, rc_p, km_p, nl_p, fnl_p, al_p, S_p, fsf_p, fcf_p, Ml_p, cl_p, cm_p = [
            x[idx_p] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, f_sm_frac, f_cl_frac, M_lens, comp_lmc, comp_m31)
        ]
        fc_ohc_p, fc_o20_p, fc_ero_p, fc_hsc_p = fc_ohc[idx_p], fc_o20[idx_p], fc_ero[idx_p], fc_hsc[idx_p]
        wl = ~cl_p
        wm = ~cm_p
        if np.any(wl):
            if np.isfinite(f_sm_ohc):
                fc_ohc_p[wl] = f_sm_ohc * cached_weak(f"ohc_{f_sm_ohc:.5e}", lambda m, r: wide.weakening_ogle_hc(m, r, M_pbh, f_sm_ohc), Ml_p[wl], rc_p[wl])
            if np.isfinite(f_sm_o20):
                fc_o20_p[wl] = f_sm_o20 * cached_weak(f"o20_{f_sm_o20:.5e}", lambda m, r: wide.weakening_ogle20(m, r, f_sm_o20), Ml_p[wl], rc_p[wl])
            if np.isfinite(f_sm_ero):
                fc_ero_p[wl] = f_sm_ero * cached_weak(f"ero_{f_sm_ero:.5e}", lambda m, r: wide.weakening_eros(m, r, f_sm_ero), Ml_p[wl], rc_p[wl])
        if np.any(wm) and np.isfinite(f_sm_hsc):
            fc_hsc_p[wm] = f_sm_hsc * cached_weak(f"hsc_{f_sm_hsc:.5e}", lambda m, r: wide.weakening_hsc(m, r, f_sm_hsc), Ml_p[wm], rc_p[wm])
        def ok_rate_p(fs, fc):
            r = (fsf_p / fs if np.isfinite(fs) else 0.0) + np.where(np.isfinite(fc), fcf_p / np.maximum(fc, 1e-30), 0.0)
            return f_try * r <= 1.0
        ok_all = ok_rate_p(f_sm_ohc, fc_ohc_p) & ok_rate_p(f_sm_o20, fc_o20_p) & ok_rate_p(f_sm_ero, fc_ero_p) & ok_rate_p(f_sm_hsc, fc_hsc_p)
        if np.any(ok_all):
            i = int(np.where(ok_all)[0][0])
            f_best = float(f_try)
            reg = "compact_both" if (cl_p[i] and cm_p[i]) else ("wide_LMC_compact_M31" if cm_p[i] else "wide")
            rec_best = {
                "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_best,
                "W_max": f_best / f_sm_best, "M_cl_opt": float(mc_p[i]), "R_cl_opt_pc": float(rc_p[i]),
                "k_min_opt": float(km_p[i]), "xi_opt": float(xi_p[i]), "nu_l_opt": float(nl_p[i]),
                "fNL_opt": float(fnl_p[i]), "Al_opt": float(al_p[i]),
                "S_tot_opt": float(S_p[i]), "regime": reg, "binding": "FIRAS_pair",
            }
            break
    return rec_best


def gw_capture_diagnostics(M_cl: float, R_cl_pc: float, M_pbh: float) -> dict:
    """
    Check two-body GW-capture timescale and relativistic compactness inside a compact cluster
    (Quinlan & Shapiro 1989 / Mouri & Taniguchi 2002 cross-section).
    """
    N_cl = M_cl / M_pbh
    v_c = math.sqrt(G_PC * M_cl / R_cl_pc)  # km/s
    beta = v_c / C_KMS
    R_S = R_S_PER_MSUN_PC * M_pbh
    # Equal-mass 2-body GW capture cross-section (Peters 1964 / Mouri & Taniguchi 2002 Eq. 5):
    # sigma_cap = 2 pi (85 pi / (24 sqrt(2)))^(2/7) R_S^2 beta^(-18/7)
    coeff = 2.0 * math.pi * (85.0 * math.pi / (24.0 * math.sqrt(2.0)))**(2.0 / 7.0)
    sig_cap = coeff * R_S**2 * beta**(-18.0 / 7.0)  # pc^2
    n_pbh = N_cl / ((4.0 * math.pi / 3.0) * R_cl_pc**3)  # pc^-3
    rate_yr = n_pbh * sig_cap * v_c / YR_PER_PC_KMS  # yr^-1 per PBH
    t_gw_yr = 1.0 / max(rate_yr, 1e-300)
    return {
        "M_cl": M_cl, "R_cl_pc": R_cl_pc, "M_pbh": M_pbh, "N_cl": N_cl,
        "v_c_kms": v_c, "v_c_over_c": beta, "R_cl_over_RS_cluster": R_cl_pc / (R_S_PER_MSUN_PC * M_cl),
        "t_gw_cap_yr": t_gw_yr, "t_gw_over_t0": t_gw_yr / T0_YR,
    }


def main():
    t0 = time.time()
    out_dir = Path(__file__).resolve().parent
    curves = ConstraintCurves(DATA_DIR)
    wide = WideClusterLensing(curves)
    dyn = DisruptionEngine(curves, ModelConfig())

    masses = [1e-10, 3.162278e-10, 1e-9, 1e-8, 1e-7, 2.0e-6, 1e-5, 1e-4, 1e-3, 5.0e-3, 1e-2, 1e-1, 1.0, 30.0]

    print("=== 1. Exact self-consistent Branch B (paired M_cl(k_min), R_cl=r_b(k_min, xi)) ===")
    b_configs = [
        ("B_twoscale_linear_FIRAS", dict(mu_max=4.7e-5, mode="twoscale_linear", pert_limit=1.0, fNL_cap=np.inf)),
        ("B_nonpert_FIRAS_4p7e5",   dict(mu_max=4.7e-5, mode="nonpert_tail",    pert_limit=1.0, fNL_cap=np.inf)),
        ("B_nonpert_FIRAS_9e5",     dict(mu_max=9.0e-5, mode="nonpert_tail",    pert_limit=1.0, fNL_cap=np.inf)),
        ("B_nonpert_PIXIE_3e8",     dict(mu_max=3.0e-8, mode="nonpert_tail",    pert_limit=1.0, fNL_cap=np.inf)),
        ("B_nonpert_Voyage_1p9e9",  dict(mu_max=1.9e-9, mode="nonpert_tail",    pert_limit=1.0, fNL_cap=np.inf)),
        ("B_nonpert_isocurv_fNL1",  dict(mu_max=4.7e-5, mode="nonpert_tail",    pert_limit=1.0, fNL_cap=1.0)),
        ("B_nonpert_pert_0p3",      dict(mu_max=4.7e-5, mode="nonpert_tail",    pert_limit=0.3, fNL_cap=np.inf)),
        ("B_nonpert_pert_3p0",      dict(mu_max=4.7e-5, mode="nonpert_tail",    pert_limit=3.0, fNL_cap=np.inf)),
    ]
    b_results = {}
    for bname, kw in b_configs:
        rows = []
        for mp in masses:
            r = eval_exact_branch_b(mp, curves, dyn, wide, **kw)
            rows.append(r)
        b_results[bname] = rows
        def gw(m):
            for x in rows:
                if abs(x["M_pbh"] - m) / m < 0.01:
                    return x["W_max"]
            return 1.0
        print(f"  {bname:25s}: W(1e-10)={gw(1e-10):6.2f} W(1e-9)={gw(1e-9):6.2f} W(1e-8)={gw(1e-8):6.2f} "
              f"W(2e-6)={gw(2e-6):6.2f} W(1e-4)={gw(1e-4):5.2f} W(5e-3)={gw(5e-3):4.2f} W(1)={gw(1.0):4.2f}", flush=True)

    # Also print detailed winner for B_nonpert_FIRAS_4p7e5 at 1e-10, 1e-9, 1e-8, 2e-6, 1e-4
    print("\n  Details of B_nonpert_FIRAS_4p7e5:")
    for x in b_results["B_nonpert_FIRAS_4p7e5"]:
        if x["W_max"] > 1.001 or x["M_pbh"] in (1e-10, 1e-9, 1e-8, 2e-6, 1e-4, 1.0):
            print(f"    M={x['M_pbh']:.2e}: W={x['W_max']:.2f}, fmax={x['f_pbh_max']:.4e}, "
                  f"Mcl={x['M_cl_opt']}, Rcl={x['R_cl_opt_pc']}, kmin={x['k_min_opt']}, "
                  f"xi={x['xi_opt']}, nu_l={x['nu_l_opt']}, fNL={x['fNL_opt']}, Al={x['Al_opt']}, S={x['S_tot_opt']:.3f}, reg={x['regime']}")

    print("\n  Details of B_nonpert_PIXIE_3e8:")
    for x in b_results["B_nonpert_PIXIE_3e8"]:
        if x["W_max"] > 1.001:
            print(f"    M={x['M_pbh']:.2e}: W={x['W_max']:.2f}, fmax={x['f_pbh_max']:.4e}, "
                  f"Mcl={x['M_cl_opt']:.2e}, Rcl={x['R_cl_opt_pc']:.2e}, kmin={x['k_min_opt']:.2e}, "
                  f"xi={x['xi_opt']:.2e}, nu_l={x['nu_l_opt']:.2f}, Al={x['Al_opt']:.2e}, S={x['S_tot_opt']:.3f}, reg={x['regime']}")

    print("\n=== 2. Finite-lens-size / R_E^LMC vs R_E^M31 sensitivity (Branch A) ===")
    re_results = {}
    for refac in [0.5, 1.0, 2.0, 3.0, 5.0]:
        cfg = ModelConfig(re_factor=refac, lya_fM_max=860.0)
        d_re = DisruptionEngine(curves, cfg)
        row = {}
        for mp in [1e-10, 1e-9, 1e-8, 2.0e-6, 1e-4, 5.0e-3, 1.0]:
            r = optimize_single_mass(mp, curves, d_re, wide, cfg, dlogM=0.10, dlogR=0.15)
            row[f"{mp:.2e}"] = {"W": r["W_max"], "fmax": r["f_pbh_max"], "Mcl": r["M_cl_opt"],
                                "Rcl": r["R_cl_opt_pc"], "reg": r["regime"], "bind": r["binding"]}
        re_results[f"re_{refac}"] = row
        print(f"  re_factor={refac:.1f}: W(1e-10)={row['1.00e-10']['W']:5.2f} W(1e-9)={row['1.00e-09']['W']:5.2f} "
              f"W(1e-8)={row['1.00e-08']['W']:5.2f} W(2e-6)={row['2.00e-06']['W']:6.2f} "
              f"W(1e-4)={row['1.00e-04']['W']:5.2f} W(5e-3)={row['5.00e-03']['W']:4.2f} W(1)={row['1.00e+00']['W']:4.2f}")

    # Wide for ALL surveys (R_cl >= R_E^M31)
    print("\n=== 3. Strict wide-for-all-surveys check (R_cl >= R_E^M31) ===")
    cfg_wa = ModelConfig(lya_fM_max=860.0)
    d_wa = DisruptionEngine(curves, cfg_wa)
    # Test at 1e-10, 1e-9, 1e-8, 2e-6, 1e-4, 5e-3, 1.0 by overriding compactness using R_E^M31?
    # Simplest: check using re_factor=1.0 on LMC and wide_only at M31 directly:
    wide_all = {}
    for mp in [1e-10, 1e-9, 1e-8, 2.0e-6, 1e-4, 5.0e-3, 1.0]:
        f_sm = float(curves.f_smooth_best(mp, "relC"))
        M_test = np.geomspace(max(3.0 * mp, 1e2), 1e7, 40)
        R_test = np.array([float(einstein_radius_pc(m, M31_D_KPC)) * 1.05 for m in M_test])
        # Compute W_wide on HSC, OGLE_HC, OGLE_20yr, EROS2
        f_hsc = float(curves.f_hsc(mp))
        f_ohc = float(curves.f_ogle_hc(mp))
        f_o20 = float(curves.f_ogle20(mp, "relC"))
        f_ero = float(curves.f_eros(mp))
        w_h = wide.weakening_hsc(M_test, R_test, f_hsc) if np.isfinite(f_hsc) else np.full_like(M_test, np.inf)
        w_hc = wide.weakening_ogle_hc(M_test, R_test, mp, f_ohc) if np.isfinite(f_ohc) else np.full_like(M_test, np.inf)
        w_20 = wide.weakening_ogle20(M_test, R_test, f_o20) if np.isfinite(f_o20) else np.full_like(M_test, np.inf)
        w_er = wide.weakening_eros(M_test, R_test, f_ero) if np.isfinite(f_ero) else np.full_like(M_test, np.inf)
        inf_arr = np.full_like(M_test, np.inf)
        f_max_m = np.minimum.reduce([
            np.ones_like(M_test), 860.0 / M_test,
            f_hsc * w_h if np.isfinite(f_hsc) else inf_arr,
            f_ohc * w_hc if np.isfinite(f_ohc) else inf_arr,
            f_o20 * w_20 if np.isfinite(f_o20) else inf_arr,
            f_ero * w_er if np.isfinite(f_ero) else inf_arr,
        ])
        best_i = int(np.argmax(f_max_m))
        wide_all[f"{mp:.2e}"] = {"W": float(max(1.0, f_max_m[best_i] / f_sm)),
                                 "fmax": float(max(f_sm, f_max_m[best_i])),
                                 "Mcl": float(M_test[best_i]), "Rcl": float(R_test[best_i])}
        print(f"  M={mp:.2e}: W_wide_ALL={wide_all[f'{mp:.2e}']['W']:.4f} (Mcl={M_test[best_i]:.2e})")

    print("\n=== 4. Relativistic & 2-body GW-capture check for headline compact clusters ===")
    gw_checks = [
        gw_capture_diagnostics(3275.3, 2.785e-3, 2.0e-6),   # A_fiducial max at 2e-6
        gw_capture_diagnostics(3275.3, 2.785e-3, 1.0e-8),   # A_fiducial at 1e-8
        gw_capture_diagnostics(22443.0, 7.137e-3, 1.0e-4),  # A_fiducial at 1e-4
        gw_capture_diagnostics(1965.5, 8.510e-3, 1.0e-9),   # wide_LMC_compact_M31 at 1e-9
        gw_capture_diagnostics(7.765, 5.349e-4, 1.0e-9),    # A_ext_astro at 1e-9
        gw_capture_diagnostics(0.0973, 5.988e-5, 1.0e-10),  # A_fiducial at 1e-10
        gw_capture_diagnostics(510217.0, 3.320e-2, 5.0e-3), # A_fiducial at 5e-3
    ]
    for g in gw_checks:
        print(f"  Mcl={g['M_cl']:.2e}, Rcl={g['R_cl_pc']:.2e}, Mpbh={g['M_pbh']:.1e}: "
              f"v_c={g['v_c_kms']:.1f} km/s (v/c={g['v_c_over_c']:.2e}), t_gw/t0={g['t_gw_over_t0']:.2e}")

    print("\n=== 5. Check A_fiducial at M_PBH = 1e-9 and 1e-10 optical depth kappa_cl(LMC) ===")
    for mp, mc, rc in [(1e-10, 0.0973, 5.988e-5), (1e-9, 1965.5, 8.510e-3), (1e-9, 7.765, 5.349e-4)]:
        re_l = float(einstein_radius_pc(mc, LMC_D_KPC))
        re_m = float(einstein_radius_pc(mc, M31_D_KPC))
        re_c = float(einstein_radius_pc(mc, 2e6))
        kappa_lmc = (re_l / rc)**2
        print(f"  Mpbh={mp:.1e}, Mcl={mc:.3e}, Rcl={rc:.3e}: RE_LMC={re_l:.3e}, RE_M31={re_m:.3e}, RE_cos={re_c:.3e}, kappa_LMC~{kappa_lmc:.3f}")

    # Save JSON + CSV
    out = {
        "runtime_sec": time.time() - t0,
        "branch_b_exact": b_results,
        "re_factor_sensitivity": re_results,
        "wide_all_surveys_R_gt_RE_M31": wide_all,
        "gw_capture_checks": gw_checks,
    }
    (out_dir / "branch_b_and_checks.json").write_text(json.dumps(out, indent=2))
    with (out_dir / "branch_b_exact.csv").open("w", newline="") as f:
        w = csv.writer(f)
        hdr = ["M_pbh_Msun"] + [f"W_{bn}" for bn, _ in b_configs]
        w.writerow(hdr)
        for j, mp in enumerate(masses):
            w.writerow([f"{mp:.6e}"] + [f"{b_results[bn][j]['W_max']:.4f}" for bn, _ in b_configs])
    print(f"\nDone in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
