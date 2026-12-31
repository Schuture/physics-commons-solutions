#!/usr/bin/env python3
"""
Extension diagnostics for PC-004941:
  1. Quantitative z=600 collective CMB accretion thermodynamics for all compact
     A_headline optima (v_c, T_vir, eps_grav=(v_c/c)^2, t_dyn, t_Comp/t_H,
     Delta M_gas(lambda=0.1)/M_cl, and single-crossing PBH capture fraction 1/N_cl).
  2. Local 2D continuous-grid polish check (dlogM=0.01, dlogR=0.015 fine box around
     each optimum in sightline_resolved.json) on A_headline and A_CMB_Agius24.
  3. Realistic single-field transient-USR short-scale |f_NL| in {2.5, 5.0, 10.0}
     sensitivity on the scale-dependent f_NL(k_CMB)=0 Branch B FIRAS ceiling
     (both without CMB accretion and with Agius+24 CMB accretion).

Produces:
  - diagnostics_extension.json

Runs cleanly within <=2 CPU cores and <1 GB RAM.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from solve_pc004941 import (
    C_KMS,
    DATA_DIR,
    G_PC,
    R_S_PER_MSUN_PC,
    YR_PER_PC_KMS,
    ConstraintCurves,
    DisruptionEngine,
    ModelConfig,
    WideClusterLensing,
)
from sightline_resolved import (
    SightlineLensing,
    eval_branch_b_sr,
    get_cmb_accretion_limit,
    opt_fcl_exact,
)


def compute_z600_thermodynamics(sr_ba: Dict) -> Dict:
    """Exact z=600 collective baryonic-infall thermodynamics for compact optima (A_EriII_eq77 & A_GR24_nomig)."""
    h, Om, Ob, z_eq, z = 0.674, 0.315, 0.0493, 3400.0, 600.0
    rho_crit0 = 2.7754e11 * h**2 * 1e-18  # M_sun / pc^3
    rho_b = Ob * rho_crit0 * (1.0 + z)**3
    H0_yr = (h * 100.0) / 3.08567758e19 * 3.15576e7
    H_z = H0_yr * math.sqrt(Om * (1.0 + z)**3 * (1.0 + (1.0 + z) / z_eq))
    t_H_yr = 1.0 / H_z
    t_age_yr = 2.0 / (3.0 * H_z)
    T_cmb = 2.7255 * (1.0 + z)
    u_cmb = 7.5657e-16 * T_cmb**4
    # Fully ionized H plasma inverse-Compton cooling time (factor 2 for e+p thermal energy)
    t_comp_yr = 2.0 * (3.0 * 9.1093837e-31 * 2.99792458e8 / (4.0 * 6.6524587e-29 * u_cmb)) / 3.15576e7
    cs_kms = 4.4

    out_models = {}
    for vtag in ("A_EriII_eq77", "A_GR24_nomig"):
        rows = {}
        for m_str in ["1.00e-10", "3.16e-10", "1.00e-09", "3.16e-09", "1.00e-08",
                      "1.00e-07", "3.16e-07", "1.00e-06", "2.00e-06", "1.00e-05", "1.00e-04"]:
            rec = sr_ba[vtag][m_str]
            M_pbh, M_cl, R_cl = rec["M_pbh"], rec["M_cl_opt"], rec["R_cl_opt_pc"]
            N_cl = M_cl / M_pbh
            R_B = G_PC * M_cl / (cs_kms**2)
            vc = math.sqrt(G_PC * M_cl / R_cl)
            eps_grav = (vc / C_KMS)**2
            T_vir_K = 0.6 * 121.16 * vc**2 / 2.0
            t_dyn_yr = math.sqrt(R_cl**3 / (G_PC * M_cl)) * YR_PER_PC_KMS
            Mdot_B_lam01 = 4.0 * math.pi * 0.1 * (G_PC * M_cl)**2 * rho_b / (cs_kms**3) / YR_PER_PC_KMS
            dM_over_M = Mdot_B_lam01 * t_age_yr / M_cl
            rows[m_str] = {
                "M_pbh": M_pbh,
                "M_cl_opt": round(M_cl, 3),
                "R_cl_opt_pc": R_cl,
                "N_cl": N_cl,
                "R_Bondi_over_R_cl": round(R_B / R_cl, 1),
                "v_c_kms": round(vc, 2),
                "T_vir_K": T_vir_K,
                "eps_grav": eps_grav,
                "t_dyn_yr": round(t_dyn_yr, 3),
                "dM_gas_lam01_over_M_cl": dM_over_M,
                "rBi_over_dPBH": N_cl**(-2.0 / 3.0),
                "single_crossing_capture_frac": 1.0 / N_cl,
            }
        out_models[vtag] = rows
    return {
        "background_z600": {
            "z": z,
            "rho_b_Msun_pc3": round(rho_b, 4),
            "T_CMB_K": round(T_cmb, 1),
            "c_s_kms": cs_kms,
            "t_H_yr": t_H_yr,
            "t_age_yr": t_age_yr,
            "t_Comp_ionized_yr": round(t_comp_yr, 2),
        },
        "compact_optima": out_models,
    }


def local_polish_a(M_pbh: float, cfg: ModelConfig, M_center: float, R_center: float,
                   curves: ConstraintCurves, sl: SightlineLensing) -> Tuple[float, float, float]:
    """Fine 2D local box (dlogM=0.01, dlogR=0.015) around a grid optimum."""
    dyn = DisruptionEngine(curves, cfg)
    f_sm_hsc = float(curves.f_hsc(M_pbh))
    f_sm_ohc = float(curves.f_ogle_hc(M_pbh))
    f_sm_o20 = float(curves.f_ogle20(M_pbh, cfg.ogle20_mode))
    f_sm_ero = float(curves.f_eros(M_pbh))
    f_sm_best = float(min(1.0, f_sm_hsc, f_sm_ohc, f_sm_o20, f_sm_ero))
    sr_ohc = (1.0 / f_sm_ohc) if np.isfinite(f_sm_ohc) else 0.0
    sr_o20 = (1.0 / f_sm_o20) if np.isfinite(f_sm_o20) else 0.0
    sr_ero = (1.0 / f_sm_ero) if np.isfinite(f_sm_ero) else 0.0
    sr_hsc = (1.0 / f_sm_hsc) if np.isfinite(f_sm_hsc) else 0.0

    lm0, lr0 = math.log10(M_center), math.log10(R_center)
    Ms = 10.0**np.linspace(lm0 - 0.20, lm0 + 0.20, 41)
    Rs = 10.0**np.linspace(lr0 - 0.25, lr0 + 0.25, 35)
    MM, RR = np.meshgrid(Ms, Rs, indexing="ij")
    M_v, R_v = MM.ravel(), RR.ravel()
    if cfg.cmb_accretion_mode != "none":
        Rb = G_PC * Ms / (cfg.cmb_bondi_veff_kms**2)
        M_v = np.concatenate([M_v, Ms, Ms])
        R_v = np.concatenate([R_v, Rb * 1.0005, Rb * 0.9995])
    ok = (M_v >= 3.0 * M_pbh) & (R_v > 3.0 * R_S_PER_MSUN_PC * M_v)
    M_v, R_v = M_v[ok], R_v[ok]
    S_ev = dyn.survival_evap(M_v, R_v, M_pbh)
    keep = S_ev > 1e-4
    M_v, R_v = M_v[keep], R_v[keep]
    S_stat_los = dyn.mean_survival_lmc_static_parts(M_v, R_v, M_pbh)
    S_stat_avg = S_stat_los @ dyn.w_lmc
    keep = S_stat_avg > 1e-3
    M_v, R_v, S_stat_los, S_stat_avg = M_v[keep], R_v[keep], S_stat_los[keep], S_stat_avg[keep]
    M_lens = M_v * S_stat_avg
    M_eff_re = M_lens if cfg.use_surv_mass_for_re else M_v
    fc_cos = sl.compact_frac_cosmo(M_eff_re, R_v, cfg.re_factor)
    rate_cos = np.zeros(len(M_v))
    if cfg.include_sne:
        rate_cos = np.maximum(rate_cos, fc_cos / np.maximum(curves.f_sne(M_lens), 1e-30))
    if cfg.include_vlbi:
        fv = curves.f_vlbi_milli(M_lens)
        rate_cos = np.maximum(rate_cos, np.where(np.isfinite(fv), fc_cos / np.maximum(fv, 1e-30), 0.0))
    f_ext = np.ones(len(M_v))
    if cfg.include_external_astro:
        rho_s = 3.0 * M_lens / (4.0 * np.pi * np.maximum(R_v, 1e-30)**3)
        u = (R_v < cfg.ufd_rcut_pc) & (rho_s >= cfg.ufd_rho_min)
        w = R_v < cfg.wb_rcut_pc
        if np.any(u):
            f_ext[u] = np.minimum(f_ext[u], curves.f_ufd(M_lens[u], mode=cfg.ufd_mode))
        if np.any(w):
            f_ext[w] = np.minimum(f_ext[w], curves.f_wb(M_lens[w]))
        if cfg.include_gc_eq76:
            g = R_v < 10.0
            if np.any(g):
                f_ext[g] = np.minimum(f_ext[g], curves.f_gc(M_lens[g]))
    f_cmb = np.ones(len(M_v))
    if cfg.cmb_accretion_mode != "none":
        Rb = G_PC * M_v / (cfg.cmb_bondi_veff_kms**2)
        cm = R_v < Rb
        if np.any(cm):
            f_cmb[cm] = np.minimum(f_cmb[cm], get_cmb_accretion_limit(curves, M_v[cm], cfg.cmb_accretion_mode))
    f_c_ohc = curves.f_ogle_hc(M_lens)
    f_c_o20 = curves.f_ogle20(M_lens, cfg.ogle20_mode)
    f_c_ero = curves.f_eros(M_lens)
    f_c_hsc = curves.f_hsc(M_lens)
    rate_ohc, _ = sl.effective_cluster_rate_factor("ohc", M_lens, R_v, M_eff_re, f_sm_ohc, f_c_ohc, cfg.re_factor, False)
    rate_o20, _ = sl.effective_cluster_rate_factor("o20", M_lens, R_v, M_eff_re, f_sm_o20, f_c_o20, cfg.re_factor, False)
    rate_ero, _ = sl.effective_cluster_rate_factor("ero", M_lens, R_v, M_eff_re, f_sm_ero, f_c_ero, cfg.re_factor, False)
    rate_hsc, _ = sl.effective_cluster_rate_factor("hsc", M_lens, R_v, M_eff_re, f_sm_hsc, f_c_hsc, cfg.re_factor, False)

    def eval_f(i: int, S_tot: float, f_cl: float) -> float:
        fsm, fcl = 1.0 - f_cl * S_tot, f_cl * S_tot
        lims = [1.0, cfg.lya_fM_max / max((1.0 - f_cl) * M_pbh + f_cl * M_v[i], 1e-30)]
        if f_cl > 0 and f_cmb[i] < 1.0:
            lims.append(f_cmb[i] / f_cl)
        if fcl > 0:
            if rate_cos[i] > 0:
                lims.append(1.0 / (fcl * rate_cos[i]))
            if f_ext[i] < 1.0:
                lims.append(f_ext[i] / fcl)
        for sr, cr in ((sr_ohc, rate_ohc[i]), (sr_o20, rate_o20[i]), (sr_ero, rate_ero[i]), (sr_hsc, rate_hsc[i])):
            r = fsm * sr + fcl * cr
            if r > 0:
                lims.append(1.0 / r)
        return min(lims)

    best_f, best_M, best_R = f_sm_best, M_center, R_center
    for i in range(len(M_v)):
        S0 = float(S_stat_avg[i])
        a_l = [1.0, M_pbh / cfg.lya_fM_max, 0.0, 0.0, 0.0, sr_ohc, sr_o20, sr_ero, sr_hsc]
        b_l = [
            0.0, (M_v[i] - M_pbh) / cfg.lya_fM_max,
            (1.0 / f_cmb[i]) if f_cmb[i] < 1.0 else 0.0,
            S0 * rate_cos[i], (S0 / f_ext[i]) if f_ext[i] < 1.0 else 0.0,
            S0 * (rate_ohc[i] - sr_ohc), S0 * (rate_o20[i] - sr_o20),
            S0 * (rate_ero[i] - sr_ero), S0 * (rate_hsc[i] - sr_hsc),
        ]
        fcl_opt, f_up_opt = opt_fcl_exact(a_l, b_l)
        if f_up_opt <= best_f:
            continue
        def S_at_f(ft: float) -> float:
            sc = dyn.survival_coll_los(M_v[i:i+1], R_v[i:i+1], ft * fcl_opt)[0]
            return float((S_stat_los[i] * sc) @ dyn.w_lmc)
        S_hi = S_at_f(f_up_opt)
        if eval_f(i, S_hi, fcl_opt) >= f_up_opt - 1e-9:
            f_sol = f_up_opt
        else:
            lo, hi = 0.0, f_up_opt
            for _ in range(24):
                mid = 0.5 * (lo + hi)
                if eval_f(i, S_at_f(mid), fcl_opt) >= mid:
                    lo = mid
                else:
                    hi = mid
            f_sol = lo
        if f_sol > best_f:
            best_f, best_M, best_R = f_sol, float(M_v[i]), float(R_v[i])
    return best_f / f_sm_best, best_M, best_R


def _run_usr_worker(args: Tuple[str, str, float, float, List[float], List[float]]) -> Dict:
    cmb_mode, ufd_mode, ufd_rcut, ufd_rhomin, caps, masses = args
    curves = ConstraintCurves(DATA_DIR)
    wide = WideClusterLensing(curves)
    sl = SightlineLensing(wide, weight_mode="rate")
    dyn_lin = DisruptionEngine(curves, ModelConfig(evap_mode="spitzer_linear"))
    out = {}
    for cap in caps:
        row = {}
        for mp in masses:
            r = eval_branch_b_sr(
                mp, curves, dyn_lin, sl, mu_max=4.7e-5, mode="nonpert_tail",
                enforce_planck_isocurv=False, include_external_astro=True,
                ufd_mode=ufd_mode, ufd_rcut_pc=ufd_rcut, ufd_rho_min=ufd_rhomin,
                cmb_accretion_mode=cmb_mode, fNL_cap=cap,
            )
            row[f"{mp:.2e}"] = round(float(r["W_max"]), 4)
        out[f"fNL_le_{cap:g}"] = row
    return out


def main():
    t0 = time.time()
    sr_data = json.loads((HERE / "sightline_resolved.json").read_text())
    sr_ba = sr_data["branch_A_rate_weighted"]

    print("=== 1. z=600 collective CMB accretion thermodynamics ===", flush=True)
    thermo = compute_z600_thermodynamics(sr_ba)
    for vtag in ("A_EriII_eq77", "A_GR24_nomig"):
        print(f"  -- {vtag} --", flush=True)
        for m_str, d in thermo["compact_optima"][vtag].items():
            print(f"    M={m_str}: M_cl={d['M_cl_opt']:8.1f}, R_B/R={d['R_Bondi_over_R_cl']:7.1f}, "
                  f"vc={d['v_c_kms']:5.1f} km/s, T_vir={d['T_vir_K']:.1e} K, eps_g={d['eps_grav']:.2e}, "
                  f"dM(0.1)/M={d['dM_gas_lam01_over_M_cl']:.2e}", flush=True)

    print("\n=== 2. Local 2D fine-box polish check (dlogM=0.01, dlogR=0.015) ===", flush=True)
    curves = ConstraintCurves(DATA_DIR)
    wide = WideClusterLensing(curves)
    sl = SightlineLensing(wide, weight_mode="rate")
    polish_out = {}
    for tag, cfg, mlist in [
        ("A_EriII_eq77", ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0),
         ["1.00e-10", "3.16e-10", "1.00e-09", "1.00e-08", "1.00e-07", "3.16e-07", "1.00e-06", "2.00e-06", "1.00e-05", "1.00e-04"]),
        ("A_GR24_nomig", ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="gr24_nomig", ufd_rcut_pc=24.73, ufd_rho_min=25.0),
         ["1.00e-09", "1.00e-07", "3.16e-07", "2.00e-06", "1.00e-05", "1.00e-04"]),
        ("A_CMB_Agius24", ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0, cmb_accretion_mode="agius24"),
         ["1.00e-10", "3.16e-10", "1.00e-09", "1.00e-08", "1.00e-07", "2.00e-06"]),
    ]:
        polish_out[tag] = {}
        for m_str in mlist:
            rec = sr_ba[tag][m_str]
            Wp, Mp, Rp = local_polish_a(rec["M_pbh"], cfg, rec["M_cl_opt"], rec["R_cl_opt_pc"], curves, sl)
            dpct = 100.0 * (Wp - rec["W_max"]) / rec["W_max"]
            polish_out[tag][m_str] = {
                "W_grid": round(rec["W_max"], 4),
                "W_polish": round(Wp, 4),
                "diff_pct": round(dpct, 2),
                "M_cl_polish": round(Mp, 2),
                "R_cl_polish_pc": Rp,
            }
            print(f"  {tag:14s} M={m_str}: grid={rec['W_max']:.4f} -> polish={Wp:.4f} ({dpct:+.2f}%)", flush=True)

    print("\n=== 3. Scale-dependent Branch B (f_NL(k_CMB)=0) USR |f_NL| cap sweep ===", flush=True)
    masses_b = [1e-10, 1e-9, 1e-8, 1e-7, 3.162278e-7, 2.0e-6, 1e-5, 1e-4, 5.0e-3, 1.0]
    caps = [2.5, 5.0, 10.0]
    with ProcessPoolExecutor(max_workers=2) as pool:
        f_eq77 = pool.submit(_run_usr_worker, ("none",    "brandt_eq77", 13.0,  0.0,  caps, masses_b))
        f_ag24 = pool.submit(_run_usr_worker, ("agius24", "brandt_eq77", 13.0,  0.0,  caps, masses_b))
        usr_eq77 = f_eq77.result()
        usr_ag24 = f_ag24.result()
    usr_out = {"no_CMB_acc_eq77": usr_eq77, "CMB_Agius24": usr_ag24}
    for mode_k, res_d in usr_out.items():
        for ck, row in res_d.items():
            print(f"  {mode_k:15s} {ck:10s}: " + " ".join(f"{k}:{v:.2f}" for k, v in row.items()), flush=True)

    out_path = HERE / "diagnostics_extension.json"
    out_path.write_text(json.dumps({
        "runtime_sec": round(time.time() - t0, 1),
        "z600_collective_accretion_thermodynamics": thermo,
        "local_2d_polish_check": polish_out,
        "branch_b_scaledep_usr_fNL_caps": usr_out,
    }, indent=2))
    print(f"\nDone in {time.time() - t0:.1f}s -> {out_path.name}", flush=True)


if __name__ == "__main__":
    main()
