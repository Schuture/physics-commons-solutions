#!/usr/bin/env python3
"""Part 5: Quantitative wind-advection sensitivity of moisture recycling (R_m)
and Part 3 structural robustness (MODIS potential weighting & threshold).

Directly addresses two core modeling sensitivities using only self-contained
data in submission/data/:
  (A) Perturbing the 416-cell monthly moisture-recycling matrices R_m (both
      Wunderling 2026 SSP2-4.5 and UTrack ERA5 2008-2016) with CESM1.0.5's
      spatially resolved AMOC-off 850 hPa wind anomalies (dU_850, dV_850):
        1. Lagrangian velocity-anomaly displacement with transport-time cap
           tau_cap in {0, 2, 4, 6} days (van der Ent & Tuinenburg 2017 Amazon
           atmospheric moisture residence time ~4-7 days);
        2. Local 850 hPa wind-vector rotation (1x and 2x CESM1.0.5 angle shift).
      Deposits displaced moisture bilinearly onto the regular 28x24 grid; mass
      advected outside the 416-cell Amazon mask physically exits the basin.
      Evaluates directional S<->N transport, annual & May-Sep S->N offsets,
      basin dP, N dMCWD, and Part 2 Tarski-exact cusp network tipping.
  (B) Part 3 MODIS-KDE structural sensitivity across:
        1. Potential weighting w_MCWD in {0.0 (MAP-only), 0.5 (baseline),
           1.0 (MCWD-only)} on 416 cells and the 802-cell Greater Amazon +
           Guiana Shield (+5N, +9N);
        2. Forest-degradation threshold T_THRESH in {0.50, 0.60, 0.70},
           validated at each threshold against Wunderling (2026) 2015
           observed 416-cell Amazon forest cover.

Outputs:
  - <submission>/results/part5_wind_and_structural_sensitivity.json
"""
import importlib.util
import json
import os
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)


def load_module(name, fname):
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), fname)
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def interp_cesm_winds_to_416(d, lat, lon):
    """Interpolate CESM1.0.5 850 hPa winds to 416 cells, filling Andes masks by NN."""
    clat, clon = d["c_lat"].astype(np.float64), d["c_lon"].astype(np.float64)
    pts = np.column_stack([lat, lon])
    out = {}
    for k in ["cesm_U850_on", "cesm_V850_on", "cesm_U850_off", "cesm_V850_off"]:
        arr = d[k].astype(np.float64).copy()
        arr[np.abs(arr) >= 100.0] = np.nan
        # Fill NaN on CESM grid by nearest valid CESM cell before bilinear interp
        valid = np.isfinite(arr)
        glat, glon = np.meshgrid(clat, clon, indexing="ij")
        tree = cKDTree(np.column_stack([glat[valid], glon[valid]]))
        vals_valid = arr[valid]
        if (~valid).any():
            _, idx = tree.query(np.column_stack([glat[~valid], glon[~valid]]))
            arr[~valid] = vals_valid[idx]
        out[k] = RegularGridInterpolator((clat, clon), arr, bounds_error=False, fill_value=None)(pts)
    return out["cesm_U850_on"], out["cesm_V850_on"], out["cesm_U850_off"], out["cesm_V850_off"]


def build_advection_transfer_matrix(lat, lon, U_on, V_on, U_off, V_off, mode="lagrangian", param=0.0):
    """For each source j and baseline sink i, return bilinear deposition weights
    onto the 416-cell mask after perturbing displacement r_ij by CESM1.0.5 850 hPa
    wind shifts. Mass advected outside the 416-cell mask leaves the basin.
    """
    n = len(lat)
    R_E = 6.371e6
    ul = np.sort(np.unique(np.round(lat, 4)))
    uo = np.sort(np.unique(np.round(lon, 4)))
    nlat, nlon = len(ul), len(uo)
    lat0, dlat = float(lat.min()), float((lat.max() - lat.min()) / (nlat - 1))
    lon0, dlon = float(lon.min()), float((lon.max() - lon.min()) / (nlon - 1))

    # Map regular (ir, ic) -> cell index in [0..415] or -1 outside Amazon
    grid_id = np.full((nlat, nlon), -1, dtype=np.int32)
    for k in range(n):
        ir = int(np.round((lat[k] - lat0) / dlat))
        ic = int(np.round((lon[k] - lon0) / dlon))
        grid_id[ir, ic] = k

    # Displacement vectors from source j to sink i in meters: shape (n_sink, n_src)
    lat_i = lat[:, None]; lat_j = lat[None, :]
    lon_i = lon[:, None]; lon_j = lon[None, :]
    cos_mid = np.cos(np.deg2rad(0.5 * (lat_i + lat_j)))
    dy = R_E * np.deg2rad(lat_i - lat_j)
    dx = R_E * cos_mid * np.deg2rad(lon_i - lon_j)

    if mode == "lagrangian":
        tau_cap_s = float(param) * 86400.0
        dist = np.hypot(dx, dy)
        v0 = np.maximum(np.hypot(U_on, V_on), 2.0)  # (n,)
        t_ij = np.minimum(dist / v0[None, :], tau_cap_s)
        dU = (U_off - U_on)[None, :]
        dV = (V_off - V_on)[None, :]
        dx_new = dx + t_ij * dU
        dy_new = dy + t_ij * dV
    elif mode == "rotation":
        scale = float(param)
        v0 = np.maximum(np.hypot(U_on, V_on), 1e-6)
        v1 = np.maximum(np.hypot(U_off, V_off), 1e-6)
        ux0, uy0 = U_on / v0, V_on / v0
        ux1, uy1 = U_off / v1, V_off / v1
        cos1 = np.clip(ux0 * ux1 + uy0 * uy1, -1.0, 1.0)
        sin1 = ux0 * uy1 - uy0 * ux1
        ang = scale * np.arctan2(sin1, cos1)
        ca = np.cos(ang)[None, :]
        sa = np.sin(ang)[None, :]
        dx_new = ca * dx - sa * dy
        dy_new = sa * dx + ca * dy
    else:
        raise ValueError(mode)

    lat_new = lat_j + np.rad2deg(dy_new / R_E)
    cos_new = np.cos(np.deg2rad(0.5 * (lat_new + lat_j)))
    lon_new = lon_j + np.rad2deg(dx_new / (R_E * np.maximum(cos_new, 0.2)))

    # Bilinear indices on regular 28x24 grid
    fr = (lat_new - lat0) / dlat
    fc = (lon_new - lon0) / dlon
    r0 = np.floor(fr).astype(np.int32)
    c0 = np.floor(fc).astype(np.int32)
    dr = fr - r0
    dc = fc - c0

    # Snap tiny float rounding at exact grid boundaries (e.g. -1e-12 -> 0)
    near_r = np.abs(fr - np.round(fr)) < 1e-10
    r0 = np.where(near_r, np.round(fr).astype(np.int32), r0)
    dr = np.where(near_r, 0.0, dr)
    near_c = np.abs(fc - np.round(fc)) < 1e-10
    c0 = np.where(near_c, np.round(fc).astype(np.int32), c0)
    dc = np.where(near_c, 0.0, dc)

    corners = [
        (r0, c0, (1.0 - dr) * (1.0 - dc)),
        (r0 + 1, c0, dr * (1.0 - dc)),
        (r0, c0 + 1, (1.0 - dr) * dc),
        (r0 + 1, c0 + 1, dr * dc),
    ]
    # Precompute target cell indices & weights for the 4 corners: shapes (4, n, n)
    tgt_k = np.full((4, n, n), -1, dtype=np.int32)
    tgt_w = np.zeros((4, n, n), dtype=np.float64)
    for q, (rr, cc, ww) in enumerate(corners):
        inb = (rr >= 0) & (rr < nlat) & (cc >= 0) & (cc < nlon) & (ww > 0.0)
        kk = np.full((n, n), -1, dtype=np.int32)
        kk[inb] = grid_id[rr[inb], cc[inb]]
        tgt_k[q] = kk
        tgt_w[q] = np.where(kk >= 0, ww, 0.0)
    return tgt_k, tgt_w


def apply_wind_advection(R_m, area, tgt_k, tgt_w):
    """Apply precomputed bilinear advection map to monthly recycling matrices R_m (12, n, n).
    Works in mass-conserving evaporation-fraction space F_ij = R_ij * (A_i / A_j).
    """
    n = R_m.shape[1]
    R_out = np.zeros_like(R_m)
    ratio_in = area[:, None] / area[None, :]
    ratio_out = area[None, :] / area[:, None]
    for m in range(12):
        F_old = R_m[m] * ratio_in  # (n_sink, n_src), colsum = fraction of E_j landing in basin
        F_new = np.zeros((n, n), dtype=np.float64)
        for q in range(4):
            kk = tgt_k[q]
            ww = tgt_w[q]
            valid = kk >= 0
            if not valid.any():
                continue
            ii, jj = np.where(valid)
            np.add.at(F_new, (kk[ii, jj], jj), F_old[ii, jj] * ww[ii, jj])
        R_out[m] = F_new * ratio_out
    return R_out


def simulate_weighted_kde(ftm, P_h, E_h, R_m, dP_ext, area, lat, tc_g, map_g, mcwd_g,
                          gU_map, gU_mcwd, T0, w_mcwd=0.5, beta_E=0.5, f_T=0.30,
                          sigma_jump=1.25e-4, dt=0.2, dt_rec=1.0, events=None,
                          enable_direct_rec=True, enable_veg_rec=True,
                          thresholds=(0.50, 0.60, 0.70)):
    """Weighted MODIS-KDE potential + dynamic recycling + CRN wildfire simulation,
    evaluating multiple degradation thresholds simultaneously on identical trajectories.
    """
    n = P_h.shape[1]
    w = area / area.sum()
    S = lat < -5.0
    N = ~S
    n_mc = len(events)
    n_steps = int(round(200.0 / dt))
    rec_every = max(1, int(round(dt_rec / dt)))

    if enable_direct_rec and np.any(dP_ext != 0.0):
        dP_amoc = ftm.mra.solve_recycling(R_m, dP_ext, beta_E)
    else:
        dP_amoc = dP_ext.copy()

    P_base = np.maximum(P_h + dP_amoc, 0.0)
    MAP_base = P_base.sum(axis=0)
    MCWD_base = ftm.mcwd_e100_batch(P_base)
    tx0, inv_dt, ntc = float(tc_g[0]), 1.0 / float(tc_g[1] - tc_g[0]), len(tc_g)
    mx0, inv_dm, nmp = float(map_g[0]), 1.0 / float(map_g[1] - map_g[0]), len(map_g)
    cx0, inv_dc, nmc = float(mcwd_g[0]), 1.0 / float(mcwd_g[1] - mcwd_g[0]), len(mcwd_g)

    T = np.broadcast_to(T0[None, :], (n_mc, n)).copy()
    MAP_cur = np.broadcast_to(MAP_base[None, :], (n_mc, n)).copy()
    MCWD_cur = np.broadcast_to(MCWD_base[None, :], (n_mc, n)).copy()

    # Pre-bin CRN fire events onto steps
    step_events = [[] for _ in range(n_steps)]
    for mc_i, (times, cidx, amps) in enumerate(events):
        st = np.minimum((times / dt).astype(np.int64), n_steps - 1)
        for s_k, ci, am in zip(st, cidx, amps):
            step_events[s_k].append((mc_i, int(ci), float(am)))

    fT_E_over_T0 = f_T * E_h / np.maximum(T0[None, :], 0.2)
    T0_safe = np.maximum(T0, 0.2)

    for step in range(n_steps):
        if enable_veg_rec and f_T > 0.0 and (step % rec_every == 0):
            dT_rel = (T - T0[None, :]) / T0_safe[None, :]  # (n_mc, n)
            # Monthly recycled vegetation anomaly: P_cur(m, mc, i) = P_base(m,i) + sum_j R_m(i,j)*f_T*E_h(m,j)*dT_rel(mc,j)
            dE_m = dT_rel[:, None, :] * (f_T * E_h)[None, :, :]  # (n_mc, 12, n)
            dP_veg = np.einsum("mij,kmj->kmi", R_m, dE_m)
            P_cur = np.maximum(P_base[None, :, :] + dP_veg, 0.0)  # (n_mc, 12, n)
            MAP_cur = P_cur.sum(axis=1)
            # Vectorized periodic E=100 MCWD across (n_mc, n)
            diff = 100.0 - P_cur  # (n_mc, 12, n)
            cwd = np.zeros((n_mc, n), dtype=np.float64)
            mx = np.zeros((n_mc, n), dtype=np.float64)
            for rep in range(2):
                for m_idx in range(12):
                    cwd = np.maximum(0.0, cwd + diff[:, m_idx, :])
                    if rep == 1:
                        mx = np.maximum(mx, cwd)
            MCWD_cur = mx

        gm = ftm.lookup_2d(tx0, inv_dt, ntc, mx0, inv_dm, nmp, gU_map, T, MAP_cur)
        gc = ftm.lookup_2d(tx0, inv_dt, ntc, cx0, inv_dc, nmc, gU_mcwd, T, -MCWD_cur)
        drift = -((1.0 - w_mcwd) * gm + w_mcwd * gc)
        T = np.clip(T + dt * drift, 0.0, 1.0)

        ev_list = step_events[step]
        if ev_list and sigma_jump > 0.0:
            mc_arr = np.array([e[0] for e in ev_list], dtype=np.int64)
            ci_arr = np.array([e[1] for e in ev_list], dtype=np.int64)
            am_arr = np.array([e[2] for e in ev_list], dtype=np.float64)
            Tc = T[mc_arr, ci_arr]
            mp = MAP_cur[mc_arr, ci_arr]
            mcw = MCWD_cur[mc_arr, ci_arr]
            dmg = sigma_jump * ftm.fire_damage(Tc, mp, mcw, fire_mode="map_mcwd") * am_arr
            np.subtract.at(T, (mc_arr, ci_arr), dmg)
            np.clip(T, 0.0, 1.0, out=T)

    # Summarize across all thresholds
    T_mean = T.mean(axis=0)
    res = {
        "T_mean_cell": T_mean,
        "basin_mean_T": float(np.sum(w * T_mean)),
        "N_mean_T": float(np.sum((w[N] / w[N].sum()) * T_mean[N])),
        "S_mean_T": float(np.sum((w[S] / w[S].sum()) * T_mean[S])),
        "by_threshold": {},
    }
    for thr in thresholds:
        f0 = T0 >= thr
        wf = (area * f0) / np.maximum((area * f0).sum(), 1e-12)
        wfN = (area * f0 * N) / np.maximum((area * f0 * N).sum(), 1e-12)
        wfS = (area * f0 * S) / np.maximum((area * f0 * S).sum(), 1e-12)
        deg_mc = ((T < thr) * wf[None, :]).sum(axis=1)
        degN_mc = ((T < thr) * wfN[None, :]).sum(axis=1)
        degS_mc = ((T < thr) * wfS[None, :]).sum(axis=1)
        res["by_threshold"][f"T{int(round(thr * 100))}"] = {
            "n_forest0": int(f0.sum()),
            "deg_pct": float(100.0 * deg_mc.mean()),
            "N_deg_pct": float(100.0 * degN_mc.mean()),
            "S_deg_pct": float(100.0 * degS_mc.mean()),
            "_deg_mc": deg_mc,
            "_degN_mc": degN_mc,
            "_degS_mc": degS_mc,
        }
    return res


def det_weighted_eq(ftm, MAP, MCWD, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, w_mcwd=0.5, T_init=0.85):
    tx0, inv_dt, ntc = float(tc_g[0]), 1.0 / float(tc_g[1] - tc_g[0]), len(tc_g)
    mx0, inv_dm, nmp = float(map_g[0]), 1.0 / float(map_g[1] - map_g[0]), len(map_g)
    cx0, inv_dc, nmc = float(mcwd_g[0]), 1.0 / float(mcwd_g[1] - mcwd_g[0]), len(mcwd_g)
    T = np.full(len(MAP), float(T_init), dtype=np.float64)
    for _ in range(4000):
        gm = ftm.lookup_2d(tx0, inv_dt, ntc, mx0, inv_dm, nmp, gU_map, T, MAP)
        gc = ftm.lookup_2d(tx0, inv_dt, ntc, cx0, inv_dc, nmc, gU_mcwd, T, -MCWD)
        T = np.clip(T - 0.05 * ((1.0 - w_mcwd) * gm + w_mcwd * gc), 0.0, 1.0)
    return T


def main():
    t0 = time.time()
    mra = load_module("mra", "01_moisture_recycling_analysis.py")
    cnm = load_module("cnm", "02_cusp_network_model.py")
    ftm = load_module("ftm", "03_fire_treecover_model.py")

    d = np.load(os.path.join(DATA_DIR, "amazon_amoc_bundle.npz"))
    uts = np.load(os.path.join(DATA_DIR, "utrack_matched_416.npz"))
    lat = d["lat_w"].astype(np.float64)
    lon = d["lon_w"].astype(np.float64)
    area = np.cos(np.deg2rad(lat))
    w = area / area.sum()
    N5 = lat >= -5.0; S5 = ~N5
    wN = w[N5] / w[N5].sum(); wS = w[S5] / w[S5].sum()
    P_h = d["P_hydro"].astype(np.float64)
    E_h = d["E_hydro"].astype(np.float64)
    P_std_h = d["P_std_hydro"].astype(np.float64)
    E_std_h = d["E_std_hydro"].astype(np.float64)
    E_20 = d["E_2020"].astype(np.float64)
    P_20 = d["P_2020"].astype(np.float64)
    R_20 = d["R_2020"].astype(np.float64)
    R_ut = uts["R_ut_416"].astype(np.float64)
    adapt = d["adapt_samples"].astype(np.float64)
    fc2015 = d["forest_cover_2015"].astype(np.float64)

    scens, _ = mra.build_forcing_scenarios(d)
    mcwd_base_h = mra.mcwd_calc(P_h, E_h, "hydro")
    mcwd_base_100 = mra.mcwd_calc(P_h, np.full_like(P_h, 100.0), "periodic")
    beta_bud = mra.budyko_beta(P_h, E_h)

    # =========================================================================
    # PART A: CESM1.0.5 850 hPa WIND-ADVECTION PERTURBATION OF R_m
    # =========================================================================
    print("=== PART A: Wind-advection sensitivity of R_m ===", flush=True)
    U_on, V_on, U_off, V_off = interp_cesm_winds_to_416(d, lat, lon)
    # Verify exact zero-perturbation identity first
    tk0, tw0 = build_advection_transfer_matrix(lat, lon, U_on, V_on, U_off, V_off, "lagrangian", 0.0)
    R_chk = apply_wind_advection(R_20, area, tk0, tw0)
    zero_err = float(np.max(np.abs(R_chk - R_20)))
    print(f"  Zero-wind-shift identity check: max|R' - R_20| = {zero_err:.3e}", flush=True)
    assert zero_err < 1e-13, f"Zero-perturbation identity failed: {zero_err}"

    wind_configs = [
        ("baseline_fixed_wind", "lagrangian", 0.0),
        ("lagrangian_2d", "lagrangian", 2.0),
        ("lagrangian_4d", "lagrangian", 4.0),
        ("lagrangian_6d", "lagrangian", 6.0),
        ("rotation_1x", "rotation", 1.0),
        ("rotation_2x", "rotation", 2.0),
    ]
    wind_results = {"zero_shift_max_abs_err": zero_err, "W26": {}, "UTrack416": {}}
    for cname, mode, param in wind_configs:
        tk, tw = build_advection_transfer_matrix(lat, lon, U_on, V_on, U_off, V_off, mode, param)
        for mname, R_base in [("W26", R_20), ("UTrack416", R_ut)]:
            R_p = apply_wind_advection(R_base, area, tk, tw)
            M_p = R_p * E_20[:, None, :]
            col_before = float(((R_base * area[None, :] / area[:, None]).mean(0)).sum(0).mean()) if False else float((R_base.mean(0) * area[:, None] / area[None, :]).sum(0).mean())
            col_after = float((R_p.mean(0) * area[:, None] / area[None, :]).sum(0).mean())
            dir_s = mra.two_region_summary(M_p, E_20, P_20, area, lat, -5.0)
            # Part 1 key scenarios
            p1_hog_b05 = mra.eval_scenario(R_p, P_h, E_h, scens["Hogner_8Sv_vs_CESM_N"], 0.5, area, lat, mcwd_base_h, mcwd_base_100)
            p1_hog_b10 = mra.eval_scenario(R_p, P_h, E_h, scens["Hogner_8Sv_vs_CESM_N"], 1.0, area, lat, mcwd_base_h, mcwd_base_100)
            p1_add_b05 = mra.eval_scenario(R_p, P_h, E_h, scens["CESM_full_monthly_add"], 0.5, area, lat, mcwd_base_h, mcwd_base_100)
            p1_hyb_b05 = mra.eval_scenario(R_p, P_h, E_h, scens["CESM_full_monthly_hyb"], 0.5, area, lat, mcwd_base_h, mcwd_base_100)
            entry = {
                "mean_basin_retention_ratio": float(col_after / max(col_before, 1e-12)),
                "rho_ann": float(mra.spectral_radius(R_p.mean(0))),
                "dir_ANN": {k: dir_s["ANN"][k] for k in ["r_NN", "r_NS", "r_SN", "r_SS", "e_N", "e_S"]},
                "dir_MJJAS": {k: dir_s["MJJAS"][k] for k in ["r_NN", "r_NS", "r_SN", "r_SS", "e_N", "e_S"]},
                "dir_DJF": {k: dir_s["DJF"][k] for k in ["r_NN", "r_NS", "r_SN", "r_SS", "e_N", "e_S"]},
                "Hogner_8Sv_b0.5": {
                    "SN_offset_ANN_pct": p1_hog_b05["SN_offset_of_N_ext_pct"],
                    "SN_offset_MJJAS_pct": p1_hog_b05["SN_offset_of_N_MJJAS_pct"],
                    "basin_dP_ann": p1_hog_b05["basin_dP_ann"],
                },
                "Hogner_8Sv_b1.0": {
                    "SN_offset_ANN_pct": p1_hog_b10["SN_offset_of_N_ext_pct"],
                    "SN_offset_MJJAS_pct": p1_hog_b10["SN_offset_of_N_MJJAS_pct"],
                },
                "CESM_monthly_add_b0.5": {
                    "basin_dP_ann": p1_add_b05["basin_dP_ann"],
                    "N_dP_ann": p1_add_b05["N_dP_ann"],
                    "S_dP_ann": p1_add_b05["S_dP_ann"],
                    "N_dMCWD_mm": p1_add_b05["N_dMCWD_hydro_mm"],
                    "SN_offset_ANN_pct": p1_add_b05["SN_offset_of_N_ext_pct"],
                    "SN_offset_DJF_pct": p1_add_b05["SN_offset_of_N_DJF_pct"],
                },
                "CESM_monthly_hyb_b0.5": {
                    "basin_dP_ann": p1_hyb_b05["basin_dP_ann"],
                    "N_dMCWD_mm": p1_hyb_b05["N_dMCWD_hydro_mm"],
                    "SN_offset_ANN_pct": p1_hyb_b05["SN_offset_of_N_ext_pct"],
                    "SN_offset_DJF_pct": p1_hyb_b05["SN_offset_of_N_DJF_pct"],
                },
            }
            # Part 2 Tarski-exact cusp network tipping (for W26 on all 6 configs; for UTrack on baseline, 4d, rot1x)
            if mname == "W26" or cname in ("baseline_fixed_wind", "lagrangian_4d", "rotation_1x"):
                p2_out = {}
                for sn in ["CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb"]:
                    r_b05 = cnm.run_ensemble(P_h, E_h, P_std_h, M_p, R_p, adapt, scens[sn], beta_E=0.5, enable_direct_rec=True, enable_veg_cpl=True, area=area, lat=lat)
                    r_bud = cnm.run_ensemble(P_h, E_h, P_std_h, M_p, R_p, adapt, scens[sn], beta_E=beta_bud, enable_direct_rec=True, enable_veg_cpl=True, area=area, lat=lat)
                    p2_out[sn] = {
                        "FULL_b0.5_tip_pct": r_b05["basin_tip_area_pct"],
                        "FULL_b0.5_N_pct": r_b05["N_tip_area_pct"],
                        "FULL_b0.5_S_pct": r_b05["S_tip_area_pct"],
                        "FULL_b0.5_casc_pct": r_b05["basin_cascade_area_pct"],
                        "FULL_budyko_tip_pct": r_bud["basin_tip_area_pct"],
                    }
                entry["part2_tipping"] = p2_out
            wind_results[mname][cname] = entry
        w26e = wind_results["W26"][cname]
        ute = wind_results["UTrack416"][cname]
        print(f"  {cname:20s}: W26 r_SN={100*w26e['dir_ANN']['r_SN']:.2f}% (MJJAS {100*w26e['dir_MJJAS']['r_SN']:.2f}%) | "
              f"Hog8 MJJAS={w26e['Hogner_8Sv_b0.5']['SN_offset_MJJAS_pct']:.2f}% (UT {ute['Hogner_8Sv_b0.5']['SN_offset_MJJAS_pct']:.2f}%) | "
              f"P2 add={w26e['part2_tipping']['CESM_full_monthly_add']['FULL_b0.5_tip_pct']:.2f}% hyb={w26e['part2_tipping']['CESM_full_monthly_hyb']['FULL_b0.5_tip_pct']:.2f}% [{time.time()-t0:.1f}s]", flush=True)

    # =========================================================================
    # PART B: PART 3 STRUCTURAL ROBUSTNESS (w_MCWD & T_THRESH)
    # =========================================================================
    print("\n=== PART B: Part 3 potential-weighting & threshold sensitivity ===", flush=True)
    tc_g = d["kde_tc_grid"].astype(np.float64)
    map_g = d["kde_map_grid"].astype(np.float64)
    mcwd_g = d["kde_mcwd_grid"].astype(np.float64)
    gU_map = d["kde_gU_map"].astype(np.float64)
    gU_mcwd = d["kde_gU_mcwd"].astype(np.float64)
    SIG_JD = 0.05 * (0.05 ** 2)

    obs_by_thr = {}
    for thr in (0.50, 0.60, 0.70):
        obs_by_thr[f"T{int(round(thr*100))}"] = {
            "basin_lt_pct": float(100.0 * w[fc2015 < thr].sum()),
            "N_lt_pct": float(100.0 * wN[fc2015[N5] < thr].sum()),
            "S_lt_pct": float(100.0 * wS[fc2015[S5] < thr].sum()),
        }

    events_50 = ftm.precompute_fire_events(50, len(lat), t_max=200.0, seed=202605)
    p3_struct = {"observed_W26_2015_by_threshold": obs_by_thr, "potential_weighting_416": {}, "extended_802_by_w_mcwd": {}}

    for w_m, wname in [(0.0, "MAP_only_w0.0"), (0.5, "Combined_w0.5"), (1.0, "MCWD_only_w1.0")]:
        T0_w = det_weighted_eq(ftm, P_h.sum(0), mcwd_base_100, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, w_mcwd=w_m)
        rb_off = simulate_weighted_kde(ftm, P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g,
                                       gU_map, gU_mcwd, T0_w, w_mcwd=w_m, beta_E=0.0, f_T=0.0, sigma_jump=SIG_JD,
                                       events=events_50, enable_direct_rec=False, enable_veg_rec=False)
        rb_on = simulate_weighted_kde(ftm, P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g,
                                      gU_map, gU_mcwd, T0_w, w_mcwd=w_m, beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD,
                                      events=events_50, enable_direct_rec=True, enable_veg_rec=True)
        # Spatial correlation vs observed 2015
        Tm = rb_on["T_mean_cell"]
        w_entry = {
            "w_mcwd": w_m,
            "baseline_validation": {
                "det_T0_mean": float(np.sum(w * T0_w)),
                "base_ON_mean_T": rb_on["basin_mean_T"],
                "base_ON_N_mean_T": rb_on["N_mean_T"],
                "base_ON_S_mean_T": rb_on["S_mean_T"],
                "bias_vs_obs2015": float(np.sum(w * (Tm - fc2015))),
                "RMSE_vs_obs2015": float(np.sqrt(np.sum(w * (Tm - fc2015) ** 2))),
                "spatial_r_vs_obs2015": float(np.corrcoef(Tm, fc2015)[0, 1]),
                "by_threshold": {
                    tk: {k: v for k, v in tv.items() if not k.startswith("_")}
                    for tk, tv in rb_on["by_threshold"].items()
                },
            },
            "scenarios": {},
        }
        for sn in ["CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb", "Hogner_8Sv_vs_CESM_N"]:
            r_off = simulate_weighted_kde(ftm, P_h, E_h, R_20, scens[sn], area, lat, tc_g, map_g, mcwd_g,
                                          gU_map, gU_mcwd, T0_w, w_mcwd=w_m, beta_E=0.0, f_T=0.0, sigma_jump=SIG_JD,
                                          events=events_50, enable_direct_rec=False, enable_veg_rec=False)
            r_on = simulate_weighted_kde(ftm, P_h, E_h, R_20, scens[sn], area, lat, tc_g, map_g, mcwd_g,
                                         gU_map, gU_mcwd, T0_w, w_mcwd=w_m, beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD,
                                         events=events_50, enable_direct_rec=True, enable_veg_rec=True)
            s_out = {
                "R_OFF_dT": float(r_off["basin_mean_T"] - rb_off["basin_mean_T"]),
                "R_ON_dT": float(r_on["basin_mean_T"] - rb_on["basin_mean_T"]),
                "by_threshold": {},
            }
            for tk in ["T50", "T60", "T70"]:
                dd_off = 100.0 * (r_off["by_threshold"][tk]["_deg_mc"] - rb_off["by_threshold"][tk]["_deg_mc"])
                dd_on = 100.0 * (r_on["by_threshold"][tk]["_deg_mc"] - rb_on["by_threshold"][tk]["_deg_mc"])
                ddN_on = 100.0 * (r_on["by_threshold"][tk]["_degN_mc"] - rb_on["by_threshold"][tk]["_degN_mc"])
                ddS_on = 100.0 * (r_on["by_threshold"][tk]["_degS_mc"] - rb_on["by_threshold"][tk]["_degS_mc"])
                s_out["by_threshold"][tk] = {
                    "R_OFF_ddeg_pct": float(dd_off.mean()),
                    "R_OFF_SE_pct": float(dd_off.std(ddof=1) / np.sqrt(len(dd_off))),
                    "R_ON_ddeg_pct": float(dd_on.mean()),
                    "R_ON_SE_pct": float(dd_on.std(ddof=1) / np.sqrt(len(dd_on))),
                    "R_ON_N_ddeg_pct": float(ddN_on.mean()),
                    "R_ON_S_ddeg_pct": float(ddS_on.mean()),
                }
            w_entry["scenarios"][sn] = s_out
        p3_struct["potential_weighting_416"][wname] = w_entry
        t60_add = w_entry["scenarios"]["CESM_full_monthly_add"]["by_threshold"]["T60"]
        t60_hyb = w_entry["scenarios"]["CESM_full_monthly_hyb"]["by_threshold"]["T60"]
        print(f"  {wname:16s}: base60={w_entry['baseline_validation']['by_threshold']['T60']['deg_pct']:.2f}% (r={w_entry['baseline_validation']['spatial_r_vs_obs2015']:.3f}) | "
              f"add R_OFF={t60_add['R_OFF_ddeg_pct']:+.2f}% R_ON={t60_add['R_ON_ddeg_pct']:+.2f}% [N{t60_add['R_ON_N_ddeg_pct']:+.2f}/S{t60_add['R_ON_S_ddeg_pct']:+.2f}] | "
              f"hyb R_OFF={t60_hyb['R_OFF_ddeg_pct']:+.2f}% R_ON={t60_hyb['R_ON_ddeg_pct']:+.2f}% [N{t60_hyb['R_ON_N_ddeg_pct']:+.2f}/S{t60_hyb['R_ON_S_ddeg_pct']:+.2f}] [{time.time()-t0:.1f}s]", flush=True)

    # Extended 802-cell (+5N and +9N) deterministic & stochastic check across w_MCWD = 0.0, 0.5, 1.0
    elat, elon, earea = uts["ext_lat"].astype(np.float64), uts["ext_lon"].astype(np.float64), uts["ext_area"].astype(np.float64)
    mlat, mlon = d["cesm_mon_lat"].astype(np.float64), d["cesm_mon_lon"].astype(np.float64)
    epts = np.column_stack([elat, elon])
    ep_on = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_on_50"][m])(epts) for m in range(12)])
    ep_off = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_off_50"][m])(epts) for m in range(12)])
    e0_s = np.maximum(uts["ext_E0_cesm"].astype(np.float64), 100.0)
    e_mo = np.broadcast_to((e0_s / 12.0)[None, :], (12, len(elat)))
    R_ext_m = uts["ext_R_m"].astype(np.float64)
    R_ext_rec = np.zeros_like(R_ext_m)
    for m in range(12):
        Mm = R_ext_m[m] * e_mo[m][None, :]
        lm = 0.90 * np.maximum(ep_on[m], 0.0)
        Mm *= np.where(Mm.sum(1) > lm, lm / np.maximum(Mm.sum(1), 1e-12), 1.0)[:, None]
        Mm *= np.where(Mm.sum(0) > e_mo[m], e_mo[m] / np.maximum(Mm.sum(0), 1e-12), 1.0)[None, :]
        R_ext_rec[m] = Mm / np.maximum(e_mo[m][None, :], 1e-9)
    dP_ext_m = ep_off - ep_on
    dP_tot_m = mra.solve_recycling(R_ext_rec, dP_ext_m, 0.5)
    ep_rec = np.maximum(ep_on + dP_tot_m, 0.0)

    for w_m, wname in [(0.0, "MAP_only_w0.0"), (0.5, "Combined_w0.5"), (1.0, "MCWD_only_w1.0")]:
        T0_e = det_weighted_eq(ftm, ep_on.sum(0), ftm.mcwd_e100_batch(ep_on), tc_g, map_g, mcwd_g, gU_map, gU_mcwd, w_mcwd=w_m)
        Toff_e = det_weighted_eq(ftm, ep_off.sum(0), ftm.mcwd_e100_batch(ep_off), tc_g, map_g, mcwd_g, gU_map, gU_mcwd, w_mcwd=w_m)
        Trec_e = det_weighted_eq(ftm, ep_rec.sum(0), ftm.mcwd_e100_batch(ep_rec), tc_g, map_g, mcwd_g, gU_map, gU_mcwd, w_mcwd=w_m)
        p3_struct["extended_802_by_w_mcwd"][wname] = {}
        for mlat_c in [5.0, 9.0]:
            idx = np.where(elat <= mlat_c)[0]
            a_ = earea[idx]
            f0 = T0_e[idx] >= 0.60
            wf_ = (a_ * f0) / np.maximum((a_ * f0).sum(), 1e-12)
            ev_e = ftm.precompute_fire_events(30, len(idx), t_max=200.0, seed=202606)
            rb_on = simulate_weighted_kde(ftm, ep_on[:, idx], e_mo[:, idx], R_ext_rec[:, idx, :][:, :, idx],
                                          np.zeros_like(ep_on[:, idx]), a_, elat[idx], tc_g, map_g, mcwd_g,
                                          gU_map, gU_mcwd, T0_e[idx], w_mcwd=w_m, beta_E=0.5, f_T=0.30,
                                          sigma_jump=SIG_JD, events=ev_e, thresholds=(0.60,))
            rb_off = simulate_weighted_kde(ftm, ep_on[:, idx], e_mo[:, idx], R_ext_rec[:, idx, :][:, :, idx],
                                           np.zeros_like(ep_on[:, idx]), a_, elat[idx], tc_g, map_g, mcwd_g,
                                           gU_map, gU_mcwd, T0_e[idx], w_mcwd=w_m, beta_E=0.0, f_T=0.0,
                                           sigma_jump=SIG_JD, events=ev_e, enable_direct_rec=False, enable_veg_rec=False, thresholds=(0.60,))
            r_off = simulate_weighted_kde(ftm, ep_on[:, idx], e_mo[:, idx], R_ext_rec[:, idx, :][:, :, idx],
                                          dP_ext_m[:, idx], a_, elat[idx], tc_g, map_g, mcwd_g,
                                          gU_map, gU_mcwd, T0_e[idx], w_mcwd=w_m, beta_E=0.0, f_T=0.0,
                                          sigma_jump=SIG_JD, events=ev_e, enable_direct_rec=False, enable_veg_rec=False, thresholds=(0.60,))
            r_on = simulate_weighted_kde(ftm, ep_on[:, idx], e_mo[:, idx], R_ext_rec[:, idx, :][:, :, idx],
                                         dP_ext_m[:, idx], a_, elat[idx], tc_g, map_g, mcwd_g,
                                         gU_map, gU_mcwd, T0_e[idx], w_mcwd=w_m, beta_E=0.5, f_T=0.30,
                                         sigma_jump=SIG_JD, events=ev_e, thresholds=(0.60,))
            dd_off = 100.0 * (r_off["by_threshold"]["T60"]["_deg_mc"] - rb_off["by_threshold"]["T60"]["_deg_mc"])
            dd_on = 100.0 * (r_on["by_threshold"]["T60"]["_deg_mc"] - rb_on["by_threshold"]["T60"]["_deg_mc"])
            p3_struct["extended_802_by_w_mcwd"][wname][f"max_lat_{int(mlat_c)}N"] = {
                "det_deg_R_OFF_pct": float(100.0 * np.sum(wf_ * (Toff_e[idx] < 0.60))),
                "det_deg_R_ON_b0.5_pct": float(100.0 * np.sum(wf_ * (Trec_e[idx] < 0.60))),
                "stoch_R_OFF_ddeg_pct": float(dd_off.mean()),
                "stoch_R_OFF_SE_pct": float(dd_off.std(ddof=1) / np.sqrt(len(dd_off))),
                "stoch_R_ON_b0.5_ddeg_pct": float(dd_on.mean()),
                "stoch_R_ON_b0.5_SE_pct": float(dd_on.std(ddof=1) / np.sqrt(len(dd_on))),
            }
        e5 = p3_struct["extended_802_by_w_mcwd"][wname]["max_lat_5N"]
        e9 = p3_struct["extended_802_by_w_mcwd"][wname]["max_lat_9N"]
        print(f"  802-cell {wname:16s}: +5N stoch R_OFF={e5['stoch_R_OFF_ddeg_pct']:+.2f}% R_ON={e5['stoch_R_ON_b0.5_ddeg_pct']:+.2f}% | "
              f"+9N stoch R_OFF={e9['stoch_R_OFF_ddeg_pct']:+.2f}% R_ON={e9['stoch_R_ON_b0.5_ddeg_pct']:+.2f}% [{time.time()-t0:.1f}s]", flush=True)

    out = {
        "wind_advection_sensitivity": wind_results,
        "part3_structural_sensitivity": p3_struct,
    }
    out_path = os.path.join(OUT_DIR, "part5_wind_and_structural_sensitivity.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
