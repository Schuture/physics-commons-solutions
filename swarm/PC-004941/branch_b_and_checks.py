#!/usr/bin/env python3
"""
Standalone Branch B cross-checks (broad-spectrum compaction-function model +
midpoint paired Branch B with exact Planck 2018 isocurvature) and finite-lens-size
re_factor sensitivity around the revised sightline-resolved headline (PC-004941).

Produces:
  - branch_b_exact.csv
  - branch_b_exact.json
  - extra_checks.json

Single-core execution (OMP_NUM_THREADS=1, <500 MB RAM).
"""

from __future__ import annotations

import csv
import json
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy.special import erfc

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from solve_pc004941 import (
    C_KMS,
    DATA_DIR,
    G_PC,
    LMC_D_KPC,
    M31_D_KPC,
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
    branch_b_max_cluster_mass,
    einstein_radius_pc,
    k_from_m_pbh_mpc,
)
from sightline_resolved import (
    SightlineLensing,
    fNL_max_from_planck_isocurv,
    gw_and_bondi,
    optimize_branch_a_sr,
)


def eval_exact_branch_b_midpoint(
    M_pbh: float,
    curves: ConstraintCurves,
    dyn: DisruptionEngine,
    wide: WideClusterLensing,
    mu_max: float = 4.7e-5,
    y_max: float = 1.5e-5,
    mode: str = "nonpert_tail",
    pert_limit: float = 1.0,
    enforce_planck_isocurv: bool = True,
    include_external_astro: bool = True,
    lya_fM_max: float = 860.0,
    As_min: float = 1e-3,
    n_kmin: int = 80,
    check_f_pbh_grid: int = 35,
    C_rd: float = 200.0,
    include_sne: bool = True,
    include_vlbi: bool = True,
) -> dict:
    """
    Midpoint-R_E(0.5) paired (M_cl(k_min), R_cl=r_b) Branch B cross-check.
    Enforces exact Planck 2018 isocurvature (-0.0327 < b*f_PBH < 0.0308) when
    enforce_planck_isocurv=True (scale-independent local NG); sets f_NL(k_CMB)=0
    only when enforce_planck_isocurv=False (explicitly labeled scale-dependent).
    """
    f_sm_hsc = float(curves.f_hsc(M_pbh))
    f_sm_ohc = float(curves.f_ogle_hc(M_pbh))
    f_sm_o20 = float(curves.f_ogle20(M_pbh, "relC"))
    f_sm_ero = float(curves.f_eros(M_pbh))
    f_sm_best = float(min(1.0, f_sm_hsc, f_sm_ohc, f_sm_o20, f_sm_ero))

    k_max = k_from_m_pbh_mpc(M_pbh)
    k_hi = min(k_max / 2.0, 5e5)
    if k_hi <= 10.0 or f_sm_best >= 0.999:
        return {"M_pbh": M_pbh, "W_max": 1.0, "f_pbh_max": f_sm_best, "binding": "smooth_limit"}

    k_mins = np.geomspace(10.0, k_hi, n_kmin)
    f_grid = np.geomspace(f_sm_best * 1.005, 1.0, check_f_pbh_grid)

    wmu = W_mu_firas(k_mins)
    wy = W_y_firas(k_mins)
    Al_firas = np.minimum(
        np.where(wmu > 0, mu_max / np.maximum(wmu, 1e-300), np.inf),
        np.where(wy > 0, y_max / np.maximum(wy, 1e-300), np.inf),
    )
    Al_arr = np.minimum(Al_firas, 0.05)

    nu_l_grid = np.array([1.0]) if mode == "twoscale_linear" else np.linspace(0.5, 7.0, 27)
    K_mesh, N_mesh = np.meshgrid(k_mins, nu_l_grid, indexing="ij")
    Al_mesh = np.broadcast_to(Al_arr[:, None], K_mesh.shape)
    r_kpc_mesh = 1e3 / K_mesh
    p_patch_mesh = 0.5 * erfc(N_mesh / math.sqrt(2.0))
    sig_ref_mesh = np.maximum(np.sqrt(Al_mesh), math.sqrt(As_min))
    fNL_pert_mesh = pert_limit / (0.6 * sig_ref_mesh)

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

    rec_best = {
        "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best,
        "W_max": 1.0, "M_cl_opt": None, "R_cl_opt_pc": None, "k_min_opt": None,
        "xi_opt": None, "nu_l_opt": None, "S_tot_opt": 0.0, "regime": "smooth",
        "binding": "FIRAS_isocurv_or_evap", "fNL_opt": None, "Al_opt": None,
    }

    for f_try in f_grid[::-1]:
        bt = max(beta_target(M_pbh, f_try), 1e-300)
        nu_s = math.sqrt(max(2.0 * math.log(1.0 / bt), 1.0))
        fNL_iso = fNL_max_from_planck_isocurv(f_try, nu_s, bf_lim=0.0327) if enforce_planck_isocurv else np.inf
        fNL_mesh = np.minimum(fNL_pert_mesh, fNL_iso)
        M_bg = (4.0 * math.pi / 3.0) * r_kpc_mesh**3 * 30.0 * f_try
        if mode == "twoscale_linear":
            xi_eff = np.minimum(1.0, 4.0 * nu_s**4 * fNL_mesh**2 * Al_mesh)
            fcl_patch_mesh = np.ones_like(xi_eff)
        else:
            boost = 1.0 + 1.2 * fNL_mesh * N_mesh * np.sqrt(Al_mesh)
            log_enh = np.minimum(0.5 * nu_s**2 * (1.0 - 1.0 / boost**2), 50.0)
            enh_raw = np.exp(log_enh)
            enh = np.minimum(enh_raw, 1.0 / np.maximum(p_patch_mesh, 1e-300))
            fcl_patch_mesh = np.minimum(1.0, p_patch_mesh * enh_raw)
            xi_eff = np.maximum(enh - 1.0, 0.0)
        M_cl = M_bg * (1.0 + xi_eff)
        ok = (M_cl >= 3.0 * M_pbh) & (f_try * ((1.0 - fcl_patch_mesh) * M_pbh + fcl_patch_mesh * M_cl) <= lya_fM_max)
        if not np.any(ok):
            continue
        mc_a, xi_a, km_a, nl_a, fnl_a, al_a, fclp_a = [
            x[ok].ravel() for x in (M_cl, xi_eff, K_mesh, N_mesh, fNL_mesh, Al_mesh, fcl_patch_mesh)
        ]
        dm_a = f_try * np.maximum(xi_a, 1e-6)
        rc_rd = 0.05 * np.maximum(dm_a, 1e-30)**(-4.0 / 3.0) * (mc_a / C_rd)**(1.0 / 3.0)
        z1_a = 3400.0 * dm_a / 1.686
        rho_v = 178.0 * 3.913e-8 * np.maximum(z1_a, 1e-30)**3
        rc_md = np.where(z1_a > 1.0, (3.0 * mc_a / (4.0 * math.pi * rho_v))**(1.0 / 3.0), np.inf)
        rc_a = np.where(dm_a > 1.0, rc_rd, rc_md)
        ok2 = np.isfinite(rc_a) & (rc_a > 3.0 * R_S_PER_MSUN_PC * mc_a) & (rc_a <= 300.0)
        if not np.any(ok2):
            continue
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, fclp_a = [x[ok2] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, fclp_a)]
        S_ev = dyn.survival_evap(mc_a, rc_a, M_pbh)
        ok3 = S_ev > 1e-4
        if not np.any(ok3):
            continue
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, fclp_a = [x[ok3] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, fclp_a)]
        S_tot = dyn.mean_survival_lmc(mc_a, rc_a, M_pbh, f_try)
        f_cl_frac = fclp_a * S_tot
        f_sm_frac = 1.0 - f_cl_frac
        ok4 = (f_sm_frac * f_try) <= f_sm_best
        if not np.any(ok4):
            continue
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, f_sm_frac, f_cl_frac = [
            x[ok4] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, f_sm_frac, f_cl_frac)
        ]
        M_lens = mc_a * S_tot
        ok_c = np.ones(len(mc_a), dtype=bool)
        if include_external_astro:
            f_ext = np.ones(len(mc_a))
            u = rc_a < 13.0
            w = rc_a < 0.3
            if np.any(u):
                f_ext[u] = np.minimum(f_ext[u], curves.f_ufd(M_lens[u], mode="brandt_eq77"))
            if np.any(w):
                f_ext[w] = np.minimum(f_ext[w], curves.f_wb(M_lens[w]))
            g = rc_a < 10.0
            if np.any(g):
                f_ext[g] = np.minimum(f_ext[g], curves.f_gc(M_lens[g]))
            ok_c &= (f_cl_frac * f_try) <= f_ext
        comp_lmc = rc_a < einstein_radius_pc(mc_a, LMC_D_KPC)
        comp_m31 = rc_a < einstein_radius_pc(mc_a, M31_D_KPC)
        comp_cos = rc_a < einstein_radius_pc(mc_a, 2.0e6)
        if include_sne:
            ok_c &= (~comp_cos) | (f_cl_frac * f_try <= curves.f_sne(M_lens))
        if include_vlbi:
            ok_c &= (~comp_cos) | (f_cl_frac * f_try <= curves.f_vlbi_milli(M_lens))
        if not np.any(ok_c):
            continue
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, f_sm_frac, f_cl_frac, M_lens, comp_lmc, comp_m31 = [
            x[ok_c] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, f_sm_frac, f_cl_frac, M_lens, comp_lmc, comp_m31)
        ]
        fc_ohc = np.where(comp_lmc, curves.f_ogle_hc(M_lens), np.inf)
        fc_o20 = np.where(comp_lmc, curves.f_ogle20(M_lens, "relC"), np.inf)
        fc_ero = np.where(comp_lmc, curves.f_eros(M_lens), np.inf)
        fc_hsc = np.where(comp_m31, curves.f_hsc(M_lens), np.inf)

        def ok_rate(fs, fc):
            r = (f_sm_frac / fs if np.isfinite(fs) else 0.0) + np.where(np.isfinite(fc), f_cl_frac / np.maximum(fc, 1e-30), 0.0)
            return f_try * r <= 1.0

        ok_pre = ok_rate(f_sm_ohc, fc_ohc) & ok_rate(f_sm_o20, fc_o20) & ok_rate(f_sm_ero, fc_ero) & ok_rate(f_sm_hsc, fc_hsc)
        if not np.any(ok_pre):
            continue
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
            reg = "compact_both" if (cl_p[i] and cm_p[i]) else ("wide_LMC_compact_M31" if cm_p[i] else "wide")
            rec_best = {
                "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": float(f_try),
                "W_max": float(f_try / f_sm_best), "M_cl_opt": float(mc_p[i]), "R_cl_opt_pc": float(rc_p[i]),
                "k_min_opt": float(km_p[i]), "xi_opt": float(xi_p[i]), "nu_l_opt": float(nl_p[i]),
                "fNL_opt": float(fnl_p[i]), "Al_opt": float(al_p[i]),
                "S_tot_opt": float(S_p[i]), "regime": reg, "binding": "FIRAS_pair",
            }
            break
    return rec_best


def main():
    t0 = time.time()
    curves = ConstraintCurves(DATA_DIR)
    wide = WideClusterLensing(curves)
    sl_rate = SightlineLensing(wide, weight_mode="rate")
    dyn_lin = DisruptionEngine(curves, ModelConfig(evap_mode="spitzer_linear"))
    dyn_step = DisruptionEngine(curves, ModelConfig(evap_mode="step"))

    masses = [1e-10, 1e-9, 1e-8, 1e-7, 2.0e-6, 1e-4, 5.0e-3, 1.0]

    print("=== 1. Broad flat spectrum compaction-function check (B_broad_pert, 2502.01617) ===", flush=True)
    broad_res = {}
    for mp in masses:
        M_cap, rcom_kpc, info = branch_b_max_cluster_mass(mp, 1.0, mu_max=4.7e-5, y_max=1.5e-5, mode="broad_pert", pert_limit=1.0)
        broad_res[f"{mp:.2e}"] = {"M_cl_max_Msun": M_cap, "r_com_kpc": rcom_kpc, "info": info}
        print(f"  M={mp:7.1e}: M_cl_max={M_cap:.4e} M_sun (k_min={info.get('k_min')}, xi_bar={info.get('xi_bar')})", flush=True)

    print("\n=== 2. Midpoint paired Branch B cross-check (Planck 2018 isocurv vs scale-dep) ===", flush=True)
    b_configs = [
        ("B_twoscale_lin_FIRAS_iso",       dyn_lin,  dict(mu_max=4.7e-5, mode="twoscale_linear", enforce_planck_isocurv=True,  include_external_astro=True)),
        ("B_nonpert_FIRAS_isocurv",        dyn_lin,  dict(mu_max=4.7e-5, mode="nonpert_tail",    enforce_planck_isocurv=True,  include_external_astro=True)),
        ("B_nonpert_FIRAS_isocurv_step",   dyn_step, dict(mu_max=4.7e-5, mode="nonpert_tail",    enforce_planck_isocurv=True,  include_external_astro=False)),
        ("B_scaledep_FIRAS_lin_ext",       dyn_lin,  dict(mu_max=4.7e-5, mode="nonpert_tail",    enforce_planck_isocurv=False, include_external_astro=True)),
        ("B_scaledep_PIXIE_lin_ext",       dyn_lin,  dict(mu_max=3.0e-8, mode="nonpert_tail",    enforce_planck_isocurv=False, include_external_astro=True)),
        ("B_scaledep_Voyage_lin_ext",      dyn_lin,  dict(mu_max=1.9e-9, mode="nonpert_tail",    enforce_planck_isocurv=False, include_external_astro=True)),
    ]
    b_summary = {}
    for bname, d_use, kw in b_configs:
        b_summary[bname] = {}
        line = []
        for mp in masses:
            r = eval_exact_branch_b_midpoint(mp, curves, d_use, wide, **kw)
            b_summary[bname][f"{mp:.2e}"] = round(r["W_max"], 4)
            line.append(f"{mp:.0e}:{r['W_max']:.2f}")
        print(f"  {bname:28s} " + " ".join(line), flush=True)

    print("\n=== 3. Sightline-resolved finite-lens-size re_factor sensitivity (A_EriII_eq77 & A_GR24_nomig) ===", flush=True)
    re_results = {"A_EriII_eq77": {}, "A_GR24_nomig": {}}
    for ufd_tag, ufd_m, rcut, rhomin in [
        ("A_EriII_eq77", "brandt_eq77", 13.0, 0.0),
        ("A_GR24_nomig", "gr24_nomig", 24.73, 25.0),
    ]:
        for refac in (0.5, 1.0, 2.0, 5.0):
            cfg = ModelConfig(evap_mode="spitzer_linear", include_external_astro=True,
                              ufd_mode=ufd_m, ufd_rcut_pc=rcut, ufd_rho_min=rhomin, re_factor=refac)
            d_re = DisruptionEngine(curves, cfg)
            row = {}
            line = []
            for mp in masses:
                r = optimize_branch_a_sr(mp, cfg, curves, d_re, sl_rate, dlogM=0.10, dlogR=0.15)
                row[f"{mp:.2e}"] = round(r["W_max"], 4)
                line.append(f"{mp:.0e}:{r['W_max']:.2f}")
            re_results[ufd_tag][f"re_{refac}"] = row
            print(f"  {ufd_tag} re_factor={refac:.1f}: " + " ".join(line), flush=True)

    # Save JSONs + CSV cleanly
    (HERE / "branch_b_exact.json").write_text(json.dumps({
        "runtime_sec": time.time() - t0,
        "B_broad_pert_max_Mcl": broad_res,
        "branch_b_midpoint_paired": b_summary,
        "re_factor_sensitivity_sr_headline": re_results,
    }, indent=2))

    with (HERE / "branch_b_exact.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["variant"] + [f"W_{m:.2e}" for m in masses])
        for bname, _, _ in b_configs:
            w.writerow([bname] + [f"{b_summary[bname][f'{m:.2e}']:.4f}" for m in masses])

    # Extra checks JSON (strict wide-all + re_factor summary)
    (HERE / "extra_checks.json").write_text(json.dumps({
        "re_factor_sensitivity_sr_headline": re_results,
        "B_broad_pert_max_Mcl": broad_res,
    }, indent=2))

    print(f"\nDone in {time.time() - t0:.1f}s -> branch_b_exact.{{csv,json}}, extra_checks.json", flush=True)


if __name__ == "__main__":
    main()
