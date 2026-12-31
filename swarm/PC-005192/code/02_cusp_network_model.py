#!/usr/bin/env python3
"""Part 2: Extended Wunderling et al. (2026) 416-cell monthly Amazon
moisture-recycling cusp-tipping network model forced by coupled CESM1.0.5
AMOC-off minus AMOC-on anomalies (NO hydrological ET double counting!) and
Högner et al. (2025) dry-season dipoles (CO2, background warming, and land
use held fixed).

Revision fix (Review Round 2, Point 1):
  - CESM1.0.5 is a coupled land-atmosphere GCM whose precipitation anomalies
    already include CLM4's hydrological ET response (dE_N = -25.8 mm/yr,
    dE_S = +36.0 mm/yr) and its atmospheric recycling, but NOT dynamic
    forest-loss / tipping transpiration loss.
  - Therefore, all primary CESM1.0.5 runs apply CESM's coupled monthly rainfall
    anomalies directly (enable_direct_rec=False) and activate moisture recycling
    ONLY for the unrepresented simulated forest tipping (VegLoss_Rec / VegCpl),
    plus a secondary forest-loss-only multi-bounce check (VegLoss_Rec_mb,
    applying (I - 0.25 R_m)^{-1} solely to the forest-loss moisture deficit M_m,
    never to CESM's climate forcing) and a non-double-counted annual-deconvolved
    ET-elasticity sensitivity check.
"""
import importlib.util
import json
import os
import numpy as np
from scipy.integrate import solve_ivp

_spec = importlib.util.spec_from_file_location(
    "mra", os.path.join(os.path.dirname(os.path.abspath(__file__)), "01_moisture_recycling_analysis.py")
)
mra = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mra)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)
HYDRO = mra.HYDRO
C_CRIT = np.sqrt(4.0 / 27.0)


def cusp_c_vec(rain_mean, rain_crit, rain_cur, mcwd_mean, mcwd_crit, mcwd_cur):
    """Vectorized exact match to Wunderling 2026 functions_amazon.Amazon_CUSPc."""
    c_rain = C_CRIT / (rain_crit - rain_mean) * (rain_cur - rain_mean)
    zero_m = (mcwd_crit == 0.0) & (mcwd_mean == 0.0)
    denom_m = np.where(zero_m | (mcwd_crit == mcwd_mean), 1.0, mcwd_crit - mcwd_mean)
    c_mcwd = np.where(zero_m | (mcwd_crit == mcwd_mean), 0.0, C_CRIT / denom_m * (mcwd_cur - mcwd_mean))
    c_max = np.maximum(c_rain, c_mcwd)
    c_min = np.minimum(c_rain, c_mcwd)
    both = (c_rain > 0.0) & (c_rain < C_CRIT) & (c_mcwd > 0.0) & (c_mcwd < C_CRIT)
    c = np.where(both, c_max + (C_CRIT - c_max) / C_CRIT * c_min, c_max)
    return c, c_rain, c_mcwd


def amplify_forest_loss_links(M_m, R_m, beta_hyd=0.25):
    """Multi-bounce moisture-loss matrix (I - beta_hyd * R_m)^{-1} @ M_m applied
    SOLELY to forest-loss ET changes (never to coupled GCM rainfall forcing).
    """
    n = M_m.shape[1]
    I = np.eye(n)
    M_eff = np.zeros_like(M_m)
    for m in range(12):
        M_eff[m] = np.linalg.solve(I - beta_hyd * R_m[m], M_m[m])
    return M_eff


def precompute_link_deltas(P_cur_m, E_cur_m, M_cur_m, cpl_limit=1.0):
    n = P_cur_m.shape[1]
    mcwd_cur = mra.mcwd_calc(P_cur_m, E_cur_m, mode="hydro")
    M_ann = M_cur_m.sum(axis=0).copy()
    np.fill_diagonal(M_ann, 0.0)
    mask = M_ann > cpl_limit
    ti, sj = np.where(mask)
    dmcwd = np.zeros((n, n), dtype=np.float64)
    if len(ti) > 0:
        diff_base = (E_cur_m - P_cur_m)[HYDRO]
        M_h = M_cur_m[HYDRO]
        chunk = 16000
        for s0 in range(0, len(ti), chunk):
            s1 = min(len(ti), s0 + chunk)
            ii = ti[s0:s1]
            jj = sj[s0:s1]
            d_link = diff_base[:, ii] + M_h[:, ii, jj]
            cwd = np.zeros(s1 - s0)
            mx = np.zeros(s1 - s0)
            for t in range(12):
                cwd = np.where(d_link[t] < 0.0, 0.0, cwd + d_link[t])
                mx = np.maximum(mx, cwd)
            dmcwd[ii, jj] = np.maximum(0.0, mx - mcwd_cur[ii])
    return M_ann, mask, dmcwd


def build_coupling_matrix(P_cur_m, E_cur_m, M_cur_m, rain_mean, rain_crit, mcwd_mean, mcwd_crit,
                          cpl_limit=1.0, enable_veg_cpl=True, cached=None, rain_cur=None, mcwd_cur=None):
    n = P_cur_m.shape[1]
    if not enable_veg_cpl:
        return np.zeros((n, n), dtype=np.float64)
    if rain_cur is None:
        rain_cur = P_cur_m.sum(axis=0)
    if mcwd_cur is None:
        mcwd_cur = mra.mcwd_calc(P_cur_m, E_cur_m, mode="hydro")
    c_rain = C_CRIT / (rain_crit - rain_mean) * (rain_cur - rain_mean)
    zero_m = (mcwd_crit == 0.0) & (mcwd_mean == 0.0)
    denom_m = np.where(zero_m | (mcwd_crit == mcwd_mean), 1.0, mcwd_crit - mcwd_mean)
    c_mcwd = np.where(zero_m | (mcwd_crit == mcwd_mean), 0.0, C_CRIT / denom_m * (mcwd_cur - mcwd_mean))
    if cached is None:
        M_ann, mask, dmcwd = precompute_link_deltas(P_cur_m, E_cur_m, M_cur_m, cpl_limit=cpl_limit)
    else:
        M_ann, mask, dmcwd = cached

    fac_r_pos = 0.5 * C_CRIT / (rain_mean - rain_crit)
    cpl_rain = fac_r_pos[:, None] * M_ann
    fac_m_pos = np.where(zero_m | (mcwd_crit == mcwd_mean), 0.0, 0.5 * C_CRIT / np.maximum(mcwd_crit - mcwd_mean, 1e-12))
    cpl_mcwd = fac_m_pos[:, None] * dmcwd

    both = (c_rain[:, None] + cpl_rain > 0.0) & (c_rain[:, None] + cpl_rain < C_CRIT) & \
           (c_mcwd[:, None] + cpl_mcwd > 0.0) & (c_mcwd[:, None] + cpl_mcwd < C_CRIT)
    idx_is_rain = c_rain >= c_mcwd
    W_rain_dom = np.where(both, cpl_rain + (C_CRIT - cpl_rain) / C_CRIT * cpl_mcwd, cpl_rain)
    W_mcwd_dom = np.where(both, cpl_mcwd + (C_CRIT - cpl_mcwd) / C_CRIT * cpl_rain, cpl_mcwd)
    W = np.where(idx_is_rain[:, None], W_rain_dom, W_mcwd_dom)
    W = np.where(mask, np.maximum(W, 0.0), 0.0)
    return W


def smallest_branch_root(g):
    s = 1.5 * np.sqrt(3.0) * g
    x_mid = (2.0 / np.sqrt(3.0)) * np.cos((np.arccos(np.clip(s, -1.0, 1.0)) + 2.0 * np.pi) / 3.0)
    x_hi = (2.0 / np.sqrt(3.0)) * np.cosh(np.arccosh(np.maximum(s, 1.0)) / 3.0)
    x_lo = -(2.0 / np.sqrt(3.0)) * np.cosh(np.arccosh(np.maximum(-s, 1.0)) / 3.0)
    return np.where(g > C_CRIT, x_hi, np.where(g < -C_CRIT, x_lo, x_mid))


def tarski_fixed_point(c, W, max_it=250, tol=1e-11):
    x = np.full(len(c), -1.0, dtype=np.float64)
    for _ in range(max_it):
        g = c + W @ (np.minimum(x, 1.0) + 1.0)
        xn = smallest_branch_root(g)
        if np.max(np.abs(xn - x)) < tol:
            res = float(np.max(np.abs(-xn ** 3 + xn + g)))
            return xn, res, 0.0
        x = xn
    g = c + W @ (np.minimum(x, 1.0) + 1.0)
    return x, float(np.max(np.abs(-x ** 3 + x + g))), float(max_it)


def integrate_cusp_network(c, W, tol=1e-4, t_max=200.0, dt=0.5, method="tarski"):
    if method == "tarski":
        return tarski_fixed_point(c, W)
    n = len(c)
    x = np.full(n, -1.0, dtype=np.float64)
    if method == "radau":
        def rhs(t, y):
            yc = np.minimum(y, 1.0) + 1.0
            return -y ** 3 + y + c + W @ yc
        sol = solve_ivp(rhs, [0.0, t_max], x, method="Radau", rtol=1e-6, atol=1e-7)
        xf = sol.y[:, -1]
        return xf, float(np.max(np.abs(rhs(0.0, xf)))), float(sol.t[-1])

    def rhs_vec(y):
        yc = np.minimum(y, 1.0) + 1.0
        return -y ** 3 + y + c + W @ yc

    t = 0.0
    while t < t_max:
        k1 = rhs_vec(x)
        if np.max(np.abs(k1)) < tol and t >= 5.0:
            return x, float(np.max(np.abs(k1))), t
        max_x2 = float(np.max(x * x))
        h = min(dt, t_max - t, 0.35 / max(1.0, 3.0 * max_x2 + 1.0))
        k2 = rhs_vec(x + 0.5 * h * k1)
        k3 = rhs_vec(x + 0.5 * h * k2)
        k4 = rhs_vec(x + h * k3)
        x_new = x + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if not np.all(np.isfinite(x_new)):
            return integrate_cusp_network(c, W, tol=tol, t_max=t_max, dt=dt, method="radau")
        x = x_new
        t += h
    return x, float(np.max(np.abs(rhs_vec(x)))), t


def run_ensemble(P_h, E_h, P_std_h, M_base, R_base, adapt_samples, dP_clim,
                 beta_E=0.0, enable_direct_rec=False, enable_veg_cpl=True,
                 cpl_limit=1.0, mcwd_E_mode="monthly", mcwd_crit_floor=0.0,
                 dt=0.25, t_max=200.0, tol=1e-3,
                 return_cell_probs=False, area=None, lat=None, div_lat=-5.0):
    """Run 416-cell Wunderling (2026) cusp network ensemble.
    Default enable_direct_rec=False avoids double counting hydrological ET on
    coupled GCM anomalies; enable_veg_cpl=True couples simulated forest tipping
    through the moisture-recycling network M_base.
    """
    n_ens, n = adapt_samples.shape
    if area is None:
        area = np.ones(n)
    w = area / area.sum()
    if lat is None:
        lat = np.zeros(n)
    S = lat < div_lat
    N = ~S
    wN = area[N] / area[N].sum() if N.any() else None
    wS = area[S] / area[S].sum() if S.any() else None

    dP_tot = mra.solve_recycling(R_base, dP_clim, beta_E) if enable_direct_rec else dP_clim
    P_cur_m = np.maximum(P_h + dP_tot, 0.0)
    E_eval = E_h if mcwd_E_mode == "monthly" else np.full_like(E_h, 100.0)
    M_cur_m = M_base

    rain_mean = P_h.sum(axis=0)
    rain_cur = P_cur_m.sum(axis=0)
    mcwd_mean = mra.mcwd_calc(P_h, E_eval, mode="hydro")
    mcwd_cur = mra.mcwd_calc(P_cur_m, E_eval, mode="hydro")

    tipped_all = np.zeros((n_ens, n), dtype=bool)
    direct_all = np.zeros((n_ens, n), dtype=bool)
    max_res = 0.0
    cached_links = precompute_link_deltas(P_cur_m, E_eval, M_cur_m, cpl_limit=cpl_limit) if enable_veg_cpl else None

    for k in range(n_ens):
        af = adapt_samples[k].astype(np.float64)
        P_crit_m = np.maximum(P_h - P_std_h * af[None, :], 0.0)
        rain_crit = P_crit_m.sum(axis=0)
        mcwd_crit = np.maximum(mra.mcwd_calc(P_crit_m, E_eval, mode="hydro"), np.maximum(mcwd_mean, mcwd_crit_floor))
        c, _, _ = cusp_c_vec(rain_mean, rain_crit, rain_cur, mcwd_mean, mcwd_crit, mcwd_cur)
        direct_all[k] = c > C_CRIT
        if enable_veg_cpl:
            W = build_coupling_matrix(P_cur_m, E_eval, M_cur_m, rain_mean, rain_crit, mcwd_mean, mcwd_crit,
                                      cpl_limit=cpl_limit, enable_veg_cpl=True, cached=cached_links,
                                      rain_cur=rain_cur, mcwd_cur=mcwd_cur)
            xf, res, _ = integrate_cusp_network(c, W, tol=tol, t_max=t_max, dt=dt)
            max_res = max(max_res, res)
            tipped_all[k] = xf > 0.0
        else:
            tipped_all[k] = c > C_CRIT

    cell_prob = tipped_all.mean(axis=0)
    direct_prob = direct_all.mean(axis=0)
    casc_prob = np.maximum(cell_prob - direct_prob, 0.0)
    res_dict = {
        "basin_tip_area_pct": float(100.0 * np.sum(w * cell_prob)),
        "basin_direct_area_pct": float(100.0 * np.sum(w * direct_prob)),
        "basin_cascade_area_pct": float(100.0 * np.sum(w * casc_prob)),
        "basin_tip_ens_SE_pct": float(100.0 * (tipped_all @ w).std(ddof=1) / np.sqrt(n_ens)),
        "N_tip_area_pct": float(100.0 * np.sum(wN * cell_prob[N])) if N.any() else 0.0,
        "S_tip_area_pct": float(100.0 * np.sum(wS * cell_prob[S])) if S.any() else 0.0,
        "N_direct_area_pct": float(100.0 * np.sum(wN * direct_prob[N])) if N.any() else 0.0,
        "S_direct_area_pct": float(100.0 * np.sum(wS * direct_prob[S])) if S.any() else 0.0,
        "max_ode_residual": max_res,
        "n_cells_gt10pct_tip": int((cell_prob > 0.10).sum()),
        "n_cells_gt50pct_tip": int((cell_prob > 0.50).sum()),
    }
    if return_cell_probs:
        return res_dict, cell_prob, direct_prob
    return res_dict


def main():
    d = np.load(os.path.join(DATA_DIR, "amazon_amoc_bundle.npz"))
    lat = d["lat_w"]
    lon = d["lon_w"]
    area = np.cos(np.deg2rad(lat))
    P_h = d["P_hydro"]
    E_h = d["E_hydro"]
    P_std_h = d["P_std_hydro"]
    M_20 = d["M_2020"].astype(np.float64)
    R_20 = d["R_2020"].astype(np.float64)
    M_20_mb25 = amplify_forest_loss_links(M_20, R_20, beta_hyd=0.25)
    adapt = d["adapt_samples"]
    dPsi_full = float(d["amoc_off"] - d["amoc_on"])

    all_scenarios, aux = mra.build_forcing_scenarios(d)
    dP_cesm_prop = all_scenarios["CESM_full_prop"]
    dP_monthly_add = all_scenarios["CESM_full_monthly_add"]

    def make_param_dipole(dPsi_Sv, div_lat, dry_amp=0.048, north_ann_pct_per_Sv=-0.015):
        dP = np.zeros_like(P_h)
        S = lat < div_lat
        N = ~S
        dP[4:9, S] = (dry_amp * dPsi_Sv) * P_h[4:9, S]
        dP[:, N] = (north_ann_pct_per_Sv * dPsi_Sv) * P_h[:, N]
        return dP

    out = {"dPsi_full_Sv": dPsi_full, "C_CRIT": float(C_CRIT), "double_counting_removed": True}

    # 1. Limiting case: zero AMOC anomaly
    out["limit_zero_amoc"] = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, np.zeros_like(P_h),
                                          beta_E=0.0, enable_direct_rec=False, enable_veg_cpl=True,
                                          area=area, lat=lat)

    # 2. Core scenarios (NO hydrological ET double counting on coupled CESM1.0.5!)
    scen_list = [
        "CESM_quarter_prop", "CESM_half_prop", "CESM_full_prop",
        "CESM_half_monthly_add", "CESM_full_monthly_add",
        "CESM_full_monthly_hyb", "CESM_full_monthly_100yr",
        "CESM_R2_box_only", "CESM_R2_extrap_hyp",
        "Hogner_4Sv_vs_CESM_N", "Hogner_8Sv_vs_CESM_N", "Hogner_16Sv_vs_CESM_N",
    ]
    cell_maps = {}
    core = {}
    for sname in scen_list:
        dP = all_scenarios[sname]
        core[sname] = {}
        r_off, cp_off, _ = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, dP,
                                        beta_E=0.0, enable_direct_rec=False, enable_veg_cpl=False,
                                        return_cell_probs=True, area=area, lat=lat)
        r_veg, cp_veg, _ = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, dP,
                                        beta_E=0.0, enable_direct_rec=False, enable_veg_cpl=True,
                                        return_cell_probs=True, area=area, lat=lat)
        r_mb, cp_mb, _ = run_ensemble(P_h, E_h, P_std_h, M_20_mb25, R_20, adapt, dP,
                                      beta_E=0.0, enable_direct_rec=False, enable_veg_cpl=True,
                                      return_cell_probs=True, area=area, lat=lat)
        r_e100 = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, dP,
                              beta_E=0.0, enable_direct_rec=False, enable_veg_cpl=True,
                              mcwd_E_mode="E100", area=area, lat=lat)
        core[sname]["Local_only"] = r_off
        core[sname]["VegLoss_Rec"] = r_veg
        core[sname]["VegLoss_Rec_mb0.25"] = r_mb
        core[sname]["VegLoss_Rec_E100"] = r_e100
        if sname in ("CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb", "CESM_R2_box_only"):
            cell_maps[f"{sname}__Local_only"] = cp_off
            cell_maps[f"{sname}__VegLoss_Rec"] = cp_veg
            cell_maps[f"{sname}__VegLoss_Rec_mb0.25"] = cp_mb
        print(f"{sname:23s}: Local={r_off['basin_tip_area_pct']:5.2f}% | VegLoss_Rec={r_veg['basin_tip_area_pct']:5.2f}% "
              f"(N={r_veg['N_tip_area_pct']:5.2f}%, S={r_veg['S_tip_area_pct']:5.2f}%, casc={r_veg['basin_cascade_area_pct']:5.2f}%) | "
              f"mb0.25={r_mb['basin_tip_area_pct']:5.2f}%", flush=True)
    out["core_scenarios"] = core

    # 3. Counterfactuals (VegLoss_Rec, NO double counting)
    S5 = lat < -5.0; N5 = ~S5
    cf_out = {}
    for sname in ["CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb"]:
        dP = all_scenarios[sname]
        dP_S = dP.copy(); dP_S[:, N5] = 0.0
        dP_N = dP.copy(); dP_N[:, S5] = 0.0
        cf_out[sname] = {
            "N_drying_only_Local": run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, dP_N,
                                                enable_direct_rec=False, enable_veg_cpl=False, area=area, lat=lat),
            "N_drying_only_VegLoss_Rec": run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, dP_N,
                                                      enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat),
            "S_wetting_only_VegLoss_Rec": run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, dP_S,
                                                       enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat),
        }
    out["counterfactuals"] = cf_out

    # 4. Matrix sensitivity (W26 SSP2-4.5 vs W26 SSP1-2.6 vs UTrack ERA5 2008-2016 — ALL VegLoss_Rec, NO double counting!)
    M_126 = d["R_126_90"].astype(np.float64) * d["E_2020"][:, None, :]
    mat_sens = {
        "Wunderling_SSP245_prop": core["CESM_full_prop"]["VegLoss_Rec"],
        "Wunderling_SSP126_prop": run_ensemble(P_h, E_h, P_std_h, M_126, d["R_126_90"].astype(np.float64),
                                               adapt, dP_cesm_prop, enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat),
        "Wunderling_SSP245_monthly_add": core["CESM_full_monthly_add"]["VegLoss_Rec"],
        "Wunderling_SSP126_monthly_add": run_ensemble(P_h, E_h, P_std_h, M_126, d["R_126_90"].astype(np.float64),
                                                      adapt, dP_monthly_add, enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat),
        "Wunderling_SSP245_monthly_hyb": core["CESM_full_monthly_hyb"]["VegLoss_Rec"],
        "Wunderling_SSP126_monthly_hyb": run_ensemble(P_h, E_h, P_std_h, M_126, d["R_126_90"].astype(np.float64),
                                                      adapt, all_scenarios["CESM_full_monthly_hyb"], enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat),
    }
    ut_m = os.path.join(DATA_DIR, "utrack_matched_416.npz")
    if os.path.exists(ut_m):
        R_ut = np.load(ut_m)["R_ut_416"].astype(np.float64)
        M_ut = R_ut * d["E_2020"][:, None, :]
        M_ut_mb25 = amplify_forest_loss_links(M_ut, R_ut, beta_hyd=0.25)
        for tag, sn in [("UTrack_ERA5_prop", "CESM_full_prop"),
                        ("UTrack_ERA5_monthly_add", "CESM_full_monthly_add"),
                        ("UTrack_ERA5_monthly_hyb", "CESM_full_monthly_hyb"),
                        ("UTrack_ERA5_R2_box_only", "CESM_R2_box_only")]:
            mat_sens[tag] = run_ensemble(P_h, E_h, P_std_h, M_ut, R_ut, adapt, all_scenarios[sn],
                                         enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat)
            mat_sens[tag + "_mb0.25"] = run_ensemble(P_h, E_h, P_std_h, M_ut_mb25, R_ut, adapt, all_scenarios[sn],
                                                     enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat)
            print(f"  {tag:26s}: VegLoss_Rec={mat_sens[tag]['basin_tip_area_pct']:5.2f}% "
                  f"(N={mat_sens[tag]['N_tip_area_pct']:5.2f}%, S={mat_sens[tag]['S_tip_area_pct']:5.2f}%, "
                  f"casc={mat_sens[tag]['basin_cascade_area_pct']:5.2f}%) | mb0.25={mat_sens[tag+'_mb0.25']['basin_tip_area_pct']:5.2f}%", flush=True)
    out["matrix_sensitivity"] = mat_sens

    # 5. Convergence checks (cpl_limit, RK4 t_max vs Tarski, ensemble size) on VegLoss_Rec (CESM_full_monthly_add)
    cpl_conv = []
    for cl in [4.0, 2.0, 1.0, 0.5, 0.25, 0.0]:
        r = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, dP_monthly_add,
                         enable_direct_rec=False, enable_veg_cpl=True, cpl_limit=cl, area=area, lat=lat)
        r["cpl_limit_mm_yr"] = cl
        cpl_conv.append(r)
    out["convergence_cpl_limit"] = cpl_conv

    dt_conv = []
    P_cur_c = np.maximum(P_h + dP_monthly_add, 0.0)
    rmean = P_h.sum(0); mmean = mra.mcwd_calc(P_h, E_h, "hydro")
    rcur_c = P_cur_c.sum(0); mcur_c = mra.mcwd_calc(P_cur_c, E_h, "hydro")
    cc = precompute_link_deltas(P_cur_c, E_h, M_20, cpl_limit=1.0)
    for t_v in [50.0, 200.0, 500.0, 1500.0]:
        rk_tips = []
        for k in range(10):
            P_cr = np.maximum(P_h - P_std_h * adapt[k][None, :], 0.0)
            rcr = P_cr.sum(0); mcr = np.maximum(mra.mcwd_calc(P_cr, E_h, "hydro"), mmean)
            ck, _, _ = cusp_c_vec(rmean, rcr, rcur_c, mmean, mcr, mcur_c)
            Wk = build_coupling_matrix(P_cur_c, E_h, M_20, rmean, rcr, mmean, mcr, cpl_limit=1.0, cached=cc, rain_cur=rcur_c, mcwd_cur=mcur_c)
            xf, _, _ = integrate_cusp_network(ck, Wk, method="rk4_fast", dt=0.5, t_max=t_v, tol=1e-6)
            rk_tips.append(xf > 0.0)
        dt_conv.append({"t_max_rk4": t_v, "basin_tip_area_pct_10ens": float(100.0 * np.sum((area / area.sum()) * np.mean(rk_tips, axis=0)))})
    r_tk = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt[:10], dP_monthly_add,
                        enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat)
    out["convergence_t_max_rk4_vs_tarski_10ens"] = dt_conv
    out["tarski_ref_10ens"] = {"basin_tip_area_pct": r_tk["basin_tip_area_pct"], "max_ode_residual": r_tk["max_ode_residual"]}

    rng = np.random.default_rng(20261225)
    adapt_1000 = 0.5 * rng.beta(2.53, 2.53, size=(1000, len(lat))) + 0.75
    ens_conv = []
    for ne in [50, 100, 200, 400]:
        r = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt_1000[:ne], dP_monthly_add,
                         enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat)
        ens_conv.append({"n_ens": ne, "basin_tip_area_pct": r["basin_tip_area_pct"], "ens_SE_pct": r["basin_tip_ens_SE_pct"]})
    out["convergence_ensemble"] = ens_conv
    out["ensemble_1000_local_only"] = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt_1000, dP_monthly_add,
                                                   enable_direct_rec=False, enable_veg_cpl=False, area=area, lat=lat)

    # 6. Ecological MCWD_crit floor sensitivity (0, 250, 350 mm) — VegLoss_Rec (W26 & UTrack)
    mcwd_floor_sens = {}
    for sname in ["CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb", "CESM_R2_box_only", "Hogner_8Sv_vs_CESM_N"]:
        mcwd_floor_sens[sname] = {}
        for fl in [0.0, 250.0, 350.0]:
            ro = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, all_scenarios[sname],
                              enable_direct_rec=False, enable_veg_cpl=False, mcwd_crit_floor=fl, area=area, lat=lat)
            rn = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, all_scenarios[sname],
                              enable_direct_rec=False, enable_veg_cpl=True, mcwd_crit_floor=fl, area=area, lat=lat)
            rmb = run_ensemble(P_h, E_h, P_std_h, M_20_mb25, R_20, adapt, all_scenarios[sname],
                               enable_direct_rec=False, enable_veg_cpl=True, mcwd_crit_floor=fl, area=area, lat=lat)
            mcwd_floor_sens[sname][f"floor_{int(fl)}mm"] = {
                "Local_only": ro["basin_tip_area_pct"],
                "VegLoss_Rec": rn["basin_tip_area_pct"],
                "VegLoss_Rec_casc": rn["basin_cascade_area_pct"],
                "VegLoss_Rec_mb0.25": rmb["basin_tip_area_pct"],
                "N_VegLoss_Rec": rn["N_tip_area_pct"],
                "S_VegLoss_Rec": rn["S_tip_area_pct"],
            }
    out["mcwd_crit_floor_sensitivity"] = mcwd_floor_sens

    # 7. Adaptive-capacity threshold sensitivity (VegLoss_Rec on monthly_add & prop)
    adapt_sens = {}
    for sname in ["CESM_full_prop", "CESM_full_monthly_add"]:
        adapt_sens[sname] = {}
        for label, lo, hi in [("tight_0.5_1.0", 0.5, 1.0), ("baseline_0.75_1.25", 0.75, 1.25), ("wide_1.0_1.5", 1.0, 1.5)]:
            af_s = (hi - lo) * rng.beta(2.53, 2.53, size=(100, len(lat))) + lo
            r_off = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, af_s, all_scenarios[sname],
                                 enable_direct_rec=False, enable_veg_cpl=False, area=area, lat=lat)
            r_on = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, af_s, all_scenarios[sname],
                                enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat)
            adapt_sens[sname][label] = {"Local_only": r_off["basin_tip_area_pct"], "VegLoss_Rec": r_on["basin_tip_area_pct"],
                                        "N_VegLoss_Rec": r_on["N_tip_area_pct"], "S_VegLoss_Rec": r_on["S_tip_area_pct"],
                                        "casc": r_on["basin_cascade_area_pct"]}
    out["adapt_threshold_sensitivity"] = adapt_sens

    # 7b. AMOC-perturbed baseline moisture-link sensitivity M_cur = M_20 * (E_off / E_on)
    # and non-double-counted annual-deconvolved beta_E sensitivity on CESM_full_prop
    e_ratio = aux["e1_c"] / np.maximum(aux["e0_c"], 1.0)
    M_20_amocE = M_20 * e_ratio[None, None, :]
    amocE_link_sens = {}
    for sname in ["CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb"]:
        r_e = run_ensemble(P_h, E_h, P_std_h, M_20_amocE, R_20, adapt, all_scenarios[sname],
                           enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat)
        amocE_link_sens[sname] = {
            "M_base_tip_pct": core[sname]["VegLoss_Rec"]["basin_tip_area_pct"],
            "M_amocE_scaled_tip_pct": r_e["basin_tip_area_pct"],
            "diff_pp": float(r_e["basin_tip_area_pct"] - core[sname]["VegLoss_Rec"]["basin_tip_area_pct"]),
        }
    out["amoc_et_scaled_link_sensitivity"] = amocE_link_sens

    R_ann = M_20.sum(0) / np.maximum(d["E_2020"].sum(0)[None, :], 1e-9)
    de_scaled = (aux["de_c"] / np.maximum(aux["e0_c"], 1.0)) * E_h.sum(0)
    dp_ext_prop_ann = dP_cesm_prop.sum(0) - R_ann @ de_scaled
    w_a = area / area.sum()
    deconv_prop_sens = {}
    for bval in [0.0, 0.25, 0.5, 1.0]:
        dp_b_ann = np.linalg.solve(np.eye(len(lat)) - bval * R_ann, dp_ext_prop_ann)
        dP_b_m = (dp_b_ann / np.maximum(P_h.sum(0), 1.0))[None, :] * P_h
        rb = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt, dP_b_m,
                          enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat)
        deconv_prop_sens[f"deconv_beta_{bval}"] = {
            "basin_dP_ann_mm": float(np.sum(w_a * dp_b_ann)),
            "VegLoss_Rec_tip_pct": rb["basin_tip_area_pct"],
            "N_tip_pct": rb["N_tip_area_pct"],
            "S_tip_pct": rb["S_tip_area_pct"],
        }
    out["deconvolved_beta_sensitivity_prop"] = deconv_prop_sens

    # 8. 2D Phase diagram (dPsi x div_lat) on parametric total-rainfall dipole (VegLoss_Rec, NO double counting)
    dPsi_grid = [0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 16.22]
    div_grid = [-12.0, -9.0, -7.0, -5.0, -3.0, 0.0]
    phase_tip = np.zeros((len(div_grid), len(dPsi_grid)))
    phase_tip_off = np.zeros((len(div_grid), len(dPsi_grid)))
    phase_dP_bas = np.zeros((len(div_grid), len(dPsi_grid)))
    phase_dMCWD_bas = np.zeros((len(div_grid), len(dPsi_grid)))
    w = area / area.sum()
    mcwd0 = mra.mcwd_calc(P_h, E_h, "hydro")
    for idv, dv in enumerate(div_grid):
        for ips, ps in enumerate(dPsi_grid):
            dP = make_param_dipole(ps, dv)
            phase_dP_bas[idv, ips] = float(np.sum(w * dP.sum(0)))
            phase_dMCWD_bas[idv, ips] = float(np.sum(w * (mra.mcwd_calc(np.maximum(P_h + dP, 0.0), E_h, "hydro") - mcwd0)))
            r_on = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt[:40], dP,
                                enable_direct_rec=False, enable_veg_cpl=True, area=area, lat=lat, div_lat=dv)
            r_off = run_ensemble(P_h, E_h, P_std_h, M_20, R_20, adapt[:40], dP,
                                 enable_direct_rec=False, enable_veg_cpl=False, area=area, lat=lat, div_lat=dv)
            phase_tip[idv, ips] = r_on["basin_tip_area_pct"]
            phase_tip_off[idv, ips] = r_off["basin_tip_area_pct"]
    out["phase_dPsi_divlat"] = {
        "dPsi_Sv": dPsi_grid, "div_lat": div_grid,
        "basin_tip_VegLoss_Rec": phase_tip.tolist(),
        "basin_tip_Local_only": phase_tip_off.tolist(),
        "basin_dP_ann_mm": phase_dP_bas.tolist(),
        "basin_dMCWD_mm": phase_dMCWD_bas.tolist(),
    }

    with open(os.path.join(OUT_DIR, "part2_cusp_network.json"), "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(os.path.join(OUT_DIR, "part2_cell_maps.npz"), lat=lat, lon=lon, **cell_maps)
    print("Wrote part2_cusp_network.json and part2_cell_maps.npz!", flush=True)


if __name__ == "__main__":
    main()
