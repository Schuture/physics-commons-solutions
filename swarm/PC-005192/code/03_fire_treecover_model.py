#!/usr/bin/env python3
"""Part 3: MODIS-calibrated 2D Amazon tree-cover + wildfire + dynamic
moisture-recycling model (2D + recycling generalization of Jacques-Dumas &
Dijkstra 2026, arXiv:2508.13383v2).

Revision upgrades addressing Reviewer Points 1 & 2:
  1. Replaces the uncalibrated analytic cubic potential with the empirical
     full-2D-covariance MODIS VCF KDE potentials U_MAP(T, MAP) and
     U_MCWD(T, MCWD) derived from 287,483 Flores et al. (2024) no-deforestation
     Amazon observations (fixing JD2026's digit_mcwd indexing typo).
  2. Restores JD2026's physical Levy wildfire jump amplitude
     sigma_jump = sigma_tc * dt_JD^(1/alpha) = 0.05 * 0.05^2 = 1.25e-4
     (held dt-independent for exact compound-Poisson dt convergence), plus a
     higher calibrated fire scale sigma_jump = 1.0e-3 matching observed
     present-day <60% cover fraction (16.2% in Wunderling 2026 / 2015).
  3. Explicitly validates the zero-AMOC baseline against observed present-day
     Amazon forest cover (Wunderling 2026 416-cell 2015/2020 forest cover,
     Flores 2024 MODIS conditional means, and ERA5 2014-2024 cvh regions).
  4. Drives all runs with spatially resolved monthly CESM1.0.5 precipitation
     (direct additive & hybrid multiplicative/additive), plus proportional,
     Region 2 box-limited, and Hogner 8 Sv scenarios, and checks the extended
     802-cell Greater Amazon + Guiana Shield domain (+5N to +9N).
"""
import importlib.util
import json
import os
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.stats import levy_stable

_spec = importlib.util.spec_from_file_location(
    "mra", os.path.join(os.path.dirname(os.path.abspath(__file__)), "01_moisture_recycling_analysis.py")
)
mra = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mra)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)
T_THRESH = 0.60


def lookup_2d(grid_x0, inv_dx, nx, grid_y0, inv_dy, ny, Z, x, y):
    """Fast vectorized bilinear lookup on uniform 2D grid Z[nx, ny]."""
    ix = np.clip((x - grid_x0) * inv_dx, 0.0, nx - 1.0001)
    iy = np.clip((y - grid_y0) * inv_dy, 0.0, ny - 1.0001)
    i0 = ix.astype(np.int64)
    j0 = iy.astype(np.int64)
    fx = ix - i0
    fy = iy - j0
    return ((1.0 - fx) * (1.0 - fy) * Z[i0, j0] +
            fx * (1.0 - fy) * Z[i0 + 1, j0] +
            (1.0 - fx) * fy * Z[i0, j0 + 1] +
            fx * fy * Z[i0 + 1, j0 + 1])


def mcwd_e100_batch(P_m):
    """Periodic steady-state MCWD (positive deficit mm, E = 100 mm/mo, matching
    Aragao 2007 / Flores 2024 / JD2026 Eq. 2) for shape (..., 12, n).
    """
    d = 100.0 - P_m
    cwd = np.zeros(P_m.shape[:-2] + (P_m.shape[-1],), dtype=np.float64)
    mx = np.zeros_like(cwd)
    for rep in range(2):
        for m in range(12):
            cwd = np.maximum(0.0, cwd + d[..., m, :])
            if rep == 1:
                mx = np.maximum(mx, cwd)
    return mx


def fire_damage(T, MAP, MCWD=None, fire_mode="map_only",
                hC=0.57, beta=6.0, hSMI=1800.0, delta=4.0, hI=0.15, gamma=6.0):
    """Exact JD2026 Eq. (4) wildfire damage f(T, MAP), plus optional MCWD dry-season stress."""
    Tp = np.clip(T, 0.0, 1.0)
    C = (hC ** beta) / (hC ** beta + Tp ** beta)
    if fire_mode == "map_only" or MCWD is None:
        M_eff = np.maximum(MAP, 1.0)
    elif fire_mode == "map_mcwd":
        M_eff = np.maximum(MAP - 2.0 * np.maximum(MCWD - 100.0, 0.0), 1.0)
    else:
        raise ValueError(fire_mode)
    SMI = (hSMI ** delta) / (hSMI ** delta + M_eff ** delta)
    I = C * SMI
    return Tp * (I ** gamma) / (hI ** gamma + I ** gamma)


def precompute_fire_events(n_mc, n_cells, t_max=200.0, rate=1.0 / 7.0, seed=20261225):
    """Generate dt-independent compound-Poisson one-sided Levy(0.5, +1) fire events."""
    rng = np.random.default_rng(seed)
    events = []
    for _ in range(n_mc):
        counts = rng.poisson(rate * t_max, size=n_cells)
        tot = int(counts.sum())
        cell_idx = np.repeat(np.arange(n_cells), counts)
        times = rng.uniform(0.0, t_max, size=tot)
        z = rng.standard_normal(tot)
        amps = 1.0 / np.maximum(z * z, 1e-12)
        order = np.argsort(times)
        events.append((times[order], cell_idx[order], amps[order]))
    return events


def deterministic_kde_eq(MAP, MCWD, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T_init=0.85, n_iter=4000, dt=0.05):
    """Relax tree cover from forest branch T_init to deterministic MODIS KDE equilibrium."""
    tx0, inv_dt, ntc = float(tc_g[0]), 1.0 / float(tc_g[1] - tc_g[0]), len(tc_g)
    mx0, inv_dm, nmp = float(map_g[0]), 1.0 / float(map_g[1] - map_g[0]), len(map_g)
    cx0, inv_dc, nmc = float(mcwd_g[0]), 1.0 / float(mcwd_g[1] - mcwd_g[0]), len(mcwd_g)
    T = np.full(len(MAP), float(T_init), dtype=np.float64)
    for _ in range(n_iter):
        gm = lookup_2d(tx0, inv_dt, ntc, mx0, inv_dm, nmp, gU_map, T, MAP)
        gc = lookup_2d(tx0, inv_dt, ntc, cx0, inv_dc, nmc, gU_mcwd, T, -MCWD)
        T = np.clip(T - dt * 0.5 * (gm + gc), 0.0, 1.0)
    return T


def simulate_kde_ensemble(P_h, E_h, R_m, dP_ext, area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd,
                          T0, div_lat=-5.0, beta_E=0.5, f_T=0.30, sigma_jump=1.25e-4,
                          fire_mode="map_only", t_max=200.0, dt=0.2, dt_rec=1.0,
                          events=None, enable_direct_rec=True, enable_veg_rec=True):
    """Run coupled 2D MODIS-KDE tree-cover + dynamic recycling + CRN wildfire simulation."""
    n = P_h.shape[1]
    w = area / area.sum()
    S = lat < div_lat
    N = ~S
    forest0 = T0 >= T_THRESH
    wf = (area * forest0) / np.maximum((area * forest0).sum(), 1e-12)
    wfN = (area * (forest0 & N)) / np.maximum((area * (forest0 & N)).sum(), 1e-12)
    wfS = (area * (forest0 & S)) / np.maximum((area * (forest0 & S)).sum(), 1e-12)

    dP_amoc = mra.solve_recycling(R_m, dP_ext, beta_E) if enable_direct_rec else dP_ext
    P_amoc_m = np.maximum(P_h + dP_amoc, 0.0)
    MAP_amoc = P_amoc_m.sum(axis=0)
    MCWD_amoc = mcwd_e100_batch(P_amoc_m)

    n_steps = int(round(t_max / dt))
    rec_every = max(1, int(round(dt_rec / dt)))
    n_mc = len(events) if events is not None else 1

    if enable_veg_rec and f_T > 0.0:
        K_T = (R_m * (f_T * E_h / np.maximum(T0, 0.1))[:, None, :]).reshape(12 * n, n).T.copy()
    else:
        K_T = None

    step_events = None
    if events is not None and sigma_jump > 0.0:
        step_events = [[] for _ in range(n_steps)]
        for k in range(n_mc):
            ev_t, ev_c, ev_a = events[k]
            sidx = np.minimum((ev_t / dt).astype(np.int64), n_steps - 1)
            for si, ci, am in zip(sidx, ev_c, ev_a):
                step_events[int(si)].append((k, int(ci), float(am)))
        step_events = [
            (np.array([e[0] for e in lst], dtype=np.int64),
             np.array([e[1] for e in lst], dtype=np.int64),
             np.array([e[2] for e in lst], dtype=np.float64)) if lst else None
            for lst in step_events
        ]

    tx0, inv_dt, ntc = float(tc_g[0]), 1.0 / float(tc_g[1] - tc_g[0]), len(tc_g)
    mx0, inv_dm, nmp = float(map_g[0]), 1.0 / float(map_g[1] - map_g[0]), len(map_g)
    cx0, inv_dc, nmc = float(mcwd_g[0]), 1.0 / float(mcwd_g[1] - mcwd_g[0]), len(mcwd_g)

    T = np.broadcast_to(T0[None, :], (n_mc, n)).copy()
    degraded_ever = np.zeros((n_mc, n), dtype=bool)
    MAP = np.broadcast_to(MAP_amoc[None, :], (n_mc, n)).copy()
    MCWD = np.broadcast_to(MCWD_amoc[None, :], (n_mc, n)).copy()

    for s in range(n_steps):
        if K_T is not None and (s % rec_every == 0):
            dT_rel = np.clip(T, 0.0, 0.90) - T0[None, :]
            if np.max(np.abs(dT_rel)) > 1e-4:
                dP_veg = (dT_rel @ K_T).reshape(n_mc, 12, n)
                P_cur = np.maximum(P_amoc_m[None, :, :] + dP_veg, 0.0)
                MAP = P_cur.sum(axis=1)
                MCWD = mcwd_e100_batch(P_cur)
            else:
                MAP = np.broadcast_to(MAP_amoc[None, :], (n_mc, n))
                MCWD = np.broadcast_to(MCWD_amoc[None, :], (n_mc, n))

        gm = lookup_2d(tx0, inv_dt, ntc, mx0, inv_dm, nmp, gU_map, T, MAP)
        gc = lookup_2d(tx0, inv_dt, ntc, cx0, inv_dc, nmc, gU_mcwd, T, -MCWD)
        T = T - dt * 0.5 * (gm + gc)

        if step_events is not None and step_events[s] is not None:
            kk, cc, aa = step_events[s]
            fd = fire_damage(T[kk, cc], MAP[kk, cc], MCWD[kk, cc], fire_mode=fire_mode)
            np.add.at(T, (kk, cc), -sigma_jump * fd * aa)

        np.clip(T, 0.0, 1.0, out=T)
        degraded_ever |= (forest0[None, :] & (T < T_THRESH))

    dT_vec = T - T0[None, :]
    final_deg = (forest0[None, :] & (T < T_THRESH)).mean(axis=0)
    mean_dT_mc = dT_vec @ wf
    final_deg_mc = (forest0[None, :] & (T < T_THRESH)) @ wf
    return {
        "n_forest0_cells": int(forest0.sum()),
        "forest0_area_pct": float(100.0 * w[forest0].sum()),
        "mean_T0_forest": float(np.sum(wf * T0)),
        "mean_T_final_forest": float(np.sum(wf * T.mean(0))),
        "mean_T_final_N": float(np.sum(wfN * T.mean(0))),
        "mean_T_final_S": float(np.sum(wfS * T.mean(0))),
        "mean_dT_forest": float(mean_dT_mc.mean()),
        "mean_dT_forest_SE": float(mean_dT_mc.std(ddof=1) / np.sqrt(n_mc)) if n_mc > 1 else 0.0,
        "mean_dT_N_forest": float(np.sum(wfN * dT_vec.mean(0))),
        "mean_dT_S_forest": float(np.sum(wfS * dT_vec.mean(0))),
        "final_deg_area_pct": float(100.0 * final_deg_mc.mean()),
        "final_deg_SE_pct": float(100.0 * final_deg_mc.std(ddof=1) / np.sqrt(n_mc)) if n_mc > 1 else 0.0,
        "ever_deg_area_pct": float(100.0 * np.sum(wf * degraded_ever.mean(axis=0))),
        "N_final_deg_pct": float(100.0 * np.sum(wfN * final_deg)),
        "S_final_deg_pct": float(100.0 * np.sum(wfS * final_deg)),
        "_mean_dT_mc": mean_dT_mc,
        "_final_deg_mc": final_deg_mc,
        "_T_final_mean": T.mean(0),
        "_final_deg_cell": final_deg,
    }


def strip_private(r):
    return {k: v for k, v in r.items() if not k.startswith("_")}


def main():
    d = np.load(os.path.join(DATA_DIR, "amazon_amoc_bundle.npz"))
    lat = d["lat_w"]
    lon = d["lon_w"]
    area = np.cos(np.deg2rad(lat))
    w = area / area.sum()
    S5 = lat < -5.0
    N5 = ~S5
    wN = area[N5] / area[N5].sum()
    wS = area[S5] / area[S5].sum()

    P_h = d["P_hydro"]
    E_h = d["E_hydro"]
    R_20 = d["R_2020"].astype(np.float64)
    fc2015 = d["forest_cover_2015"]
    fc2020 = d["forest_cover_2020"]

    tc_g = d["kde_tc_grid"]
    map_g = d["kde_map_grid"]
    mcwd_g = d["kde_mcwd_grid"]
    gU_map = d["kde_gU_map"].astype(np.float64)
    gU_mcwd = d["kde_gU_mcwd"].astype(np.float64)

    all_scenarios, _ = mra.build_forcing_scenarios(d)
    beta_budyko = mra.budyko_beta(P_h, E_h, omega=2.6)

    # Verify Levy(0.5, -1) convention matches -1/Z^2
    rng_chk = np.random.default_rng(0)
    z = rng_chk.standard_normal(50000)
    l_fast = 1.0 / np.maximum(z * z, 1e-12)
    l_scipy = -levy_stable.rvs(0.5, -1.0, size=50000, random_state=0)
    print(f"Levy(0.5,1) median check: 1/Z^2={np.median(l_fast):.3f}, -scipy(0.5,-1)={np.median(l_scipy):.3f}", flush=True)

    # Deterministic MODIS KDE baseline equilibrium T0 on 416 cells
    MAP0 = P_h.sum(axis=0)
    MCWD0 = mcwd_e100_batch(P_h)
    T0 = deterministic_kde_eq(MAP0, MCWD0, tc_g, map_g, mcwd_g, gU_map, gU_mcwd)

    # Precompute CRN fire events
    events_200 = precompute_fire_events(200, len(lat), t_max=200.0, seed=20261225)
    events_100 = events_200[:100]

    # Exact zero-AMOC no-fire stability check
    base_nofire = simulate_kde_ensemble(
        P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
        beta_E=0.5, f_T=0.30, sigma_jump=0.0, dt=0.2, events=None,
    )
    assert abs(base_nofire["mean_dT_forest"]) < 1e-3, f"Baseline no-fire drifted: {base_nofire['mean_dT_forest']}"

    # Primary calibrated fire scale: JD2026 exact jump amplitude sigma_jump = 0.05 * 0.05^2 = 1.25e-4
    SIG_JD = 1.25e-4
    # Secondary calibrated fire scale: sigma_jump = 1.0e-3 (matches observed ~16% <60% cover fraction)
    SIG_HI = 1.0e-3

    configs = [
        ("NOFIRE_R_OFF", 0.0, 0.0, 0.0, "map_only", False, False),
        ("NOFIRE_R_ON", 0.5, 0.30, 0.0, "map_only", True, True),
        ("FIRE_MAP_R_OFF", 0.0, 0.0, SIG_JD, "map_only", False, False),
        ("FIRE_MAP_R_ON_b0.5", 0.5, 0.30, SIG_JD, "map_only", True, True),
        ("FIRE_MAP_R_ON_budyko", beta_budyko, 0.30, SIG_JD, "map_only", True, True),
        ("FIRE_MCWD_R_OFF", 0.0, 0.0, SIG_JD, "map_mcwd", False, False),
        ("FIRE_MCWD_R_ON_b0.5", 0.5, 0.30, SIG_JD, "map_mcwd", True, True),
        ("FIRE_MCWD_R_ON_budyko", beta_budyko, 0.30, SIG_JD, "map_mcwd", True, True),
        ("FIRE_MCWD_HI_R_OFF", 0.0, 0.0, SIG_HI, "map_mcwd", False, False),
        ("FIRE_MCWD_HI_R_ON_b0.5", 0.5, 0.30, SIG_HI, "map_mcwd", True, True),
    ]

    baselines = {}
    for cname, bE, fT, sig, fmode, dir_r, veg_r in configs:
        evs = None if sig == 0.0 else events_100
        baselines[cname] = simulate_kde_ensemble(
            P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
            beta_E=bE, f_T=fT, sigma_jump=sig, fire_mode=fmode, dt=0.2, events=evs,
            enable_direct_rec=dir_r, enable_veg_rec=veg_r,
        )

    # Observational baseline validation summary
    T_map_b = baselines["FIRE_MAP_R_ON_b0.5"]["_T_final_mean"]
    T_mcwd_b = baselines["FIRE_MCWD_R_ON_b0.5"]["_T_final_mean"]
    T_hi_b = baselines["FIRE_MCWD_HI_R_ON_b0.5"]["_T_final_mean"]

    def obs_metrics(T_mod):
        return {
            "basin_mean_T": float(np.sum(w * T_mod)),
            "N_mean_T": float(np.sum(wN * T_mod[N5])),
            "S_mean_T": float(np.sum(wS * T_mod[S5])),
            "bias_vs_W26_2015": float(np.sum(w * (T_mod - fc2015))),
            "RMSE_vs_W26_2015": float(np.sqrt(np.sum(w * (T_mod - fc2015) ** 2))),
            "spatial_corr_vs_W26_2015": float(np.corrcoef(T_mod, fc2015)[0, 1]),
        }

    # Also check model vs ERA5 4 regions from JD2026
    era5_check = []
    for ri in range(4):
        lo_lat, hi_lat, lo_lon, hi_lon = d["era5_reg_bounds"][ri]
        rmask = (lat >= lo_lat) & (lat <= hi_lat) & (lon >= lo_lon) & (lon <= hi_lon)
        era5_check.append({
            "region": ri + 1,
            "n_416_cells": int(rmask.sum()),
            "era5_cvh_mean": float(d["era5_reg_cvh_mean"][ri]),
            "modis_kde_T0_mean": float(T0[rmask].mean()) if rmask.any() else None,
            "modis_kde_MAP_fire_mean": float(T_map_b[rmask].mean()) if rmask.any() else None,
        })

    baseline_validation = {
        "observed_W26_2015": {
            "basin_mean": float(np.sum(w * fc2015)),
            "N_mean": float(np.sum(wN * fc2015[N5])),
            "S_mean": float(np.sum(wS * fc2015[S5])),
            "area_lt60_pct": float(100.0 * w[fc2015 < 0.60].sum()),
            "N_lt60_pct": float(100.0 * wN[fc2015[N5] < 0.60].sum()),
            "S_lt60_pct": float(100.0 * wS[fc2015[S5] < 0.60].sum()),
        },
        "observed_W26_2020": {
            "basin_mean": float(np.sum(w * fc2020)),
            "N_mean": float(np.sum(wN * fc2020[N5])),
            "S_mean": float(np.sum(wS * fc2020[S5])),
            "area_lt60_pct": float(100.0 * w[fc2020 < 0.60].sum()),
            "N_lt60_pct": float(100.0 * wN[fc2020[N5] < 0.60].sum()),
            "S_lt60_pct": float(100.0 * wS[fc2020[S5] < 0.60].sum()),
        },
        "model_det_T0": {**obs_metrics(T0), "area_lt60_pct": float(100.0 * w[T0 < 0.60].sum())},
        "model_MAP_ON_sigJD": {
            **obs_metrics(T_map_b),
            "deg_pct": baselines["FIRE_MAP_R_ON_b0.5"]["final_deg_area_pct"],
            "N_deg_pct": baselines["FIRE_MAP_R_ON_b0.5"]["N_final_deg_pct"],
            "S_deg_pct": baselines["FIRE_MAP_R_ON_b0.5"]["S_final_deg_pct"],
        },
        "model_MCWD_ON_sigJD": {
            **obs_metrics(T_mcwd_b),
            "deg_pct": baselines["FIRE_MCWD_R_ON_b0.5"]["final_deg_area_pct"],
            "N_deg_pct": baselines["FIRE_MCWD_R_ON_b0.5"]["N_final_deg_pct"],
            "S_deg_pct": baselines["FIRE_MCWD_R_ON_b0.5"]["S_final_deg_pct"],
        },
        "model_MCWD_ON_sigHI": {
            **obs_metrics(T_hi_b),
            "deg_pct": baselines["FIRE_MCWD_HI_R_ON_b0.5"]["final_deg_area_pct"],
            "N_deg_pct": baselines["FIRE_MCWD_HI_R_ON_b0.5"]["N_final_deg_pct"],
            "S_deg_pct": baselines["FIRE_MCWD_HI_R_ON_b0.5"]["S_final_deg_pct"],
        },
        "era5_region_comparison": era5_check,
    }
    print("Baseline validation:", json.dumps({k: baseline_validation[k] for k in ["observed_W26_2015", "model_det_T0", "model_MAP_ON_sigJD", "model_MCWD_ON_sigJD", "model_MCWD_ON_sigHI"]}, indent=2), flush=True)

    # Core paired CRN experiments
    scen_names = [
        "CESM_full_prop", "CESM_half_prop",
        "CESM_full_monthly_add", "CESM_half_monthly_add",
        "CESM_full_monthly_hyb", "CESM_R2_box_only",
        "Hogner_8Sv_vs_CESM_N",
    ]
    core = {}
    cell_maps = {"T0": T0, "fc2015": fc2015, "base_MCWD_ON_T": T_mcwd_b}
    for sname in scen_names:
        dP = all_scenarios[sname]
        core[sname] = {}
        for cname, bE, fT, sig, fmode, dir_r, veg_r in configs:
            evs = None if sig == 0.0 else events_100
            r = simulate_kde_ensemble(
                P_h, E_h, R_20, dP, area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                beta_E=bE, f_T=fT, sigma_jump=sig, fire_mode=fmode, dt=0.2, events=evs,
                enable_direct_rec=dir_r, enable_veg_rec=veg_r,
            )
            rb = baselines[cname]
            ddT = r["_mean_dT_mc"] - rb["_mean_dT_mc"]
            ddeg = 100.0 * (r["_final_deg_mc"] - rb["_final_deg_mc"])
            entry = strip_private(r)
            entry["delta_dT_vs_base"] = float(ddT.mean())
            entry["delta_dT_SE"] = float(ddT.std(ddof=1) / np.sqrt(len(ddT))) if len(ddT) > 1 else 0.0
            entry["delta_final_deg_pct"] = float(ddeg.mean())
            entry["delta_final_deg_SE_pct"] = float(ddeg.std(ddof=1) / np.sqrt(len(ddeg))) if len(ddeg) > 1 else 0.0
            entry["delta_N_deg_pct"] = float(r["N_final_deg_pct"] - rb["N_final_deg_pct"])
            entry["delta_S_deg_pct"] = float(r["S_final_deg_pct"] - rb["S_final_deg_pct"])
            core[sname][cname] = entry
            if sname in ("CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb") and \
                    cname in ("FIRE_MCWD_R_OFF", "FIRE_MCWD_R_ON_b0.5", "FIRE_MCWD_HI_R_ON_b0.5"):
                cell_maps[f"{sname}__{cname}__dT"] = r["_T_final_mean"] - rb["_T_final_mean"]
                cell_maps[f"{sname}__{cname}__ddeg"] = r["_final_deg_cell"] - rb["_final_deg_cell"]
        r1 = core[sname]["FIRE_MCWD_R_OFF"]
        r2 = core[sname]["FIRE_MCWD_R_ON_b0.5"]
        r3 = core[sname]["FIRE_MCWD_HI_R_ON_b0.5"]
        print(f"{sname:22s}: MCWD_OFF={r1['delta_final_deg_pct']:+5.2f}+-{r1['delta_final_deg_SE_pct']:.2f}% | "
              f"MCWD_ON(sigJD)={r2['delta_final_deg_pct']:+5.2f}+-{r2['delta_final_deg_SE_pct']:.2f}% (N={r2['delta_N_deg_pct']:+5.2f}, S={r2['delta_S_deg_pct']:+5.2f}) | "
              f"MCWD_ON(sigHI)={r3['delta_final_deg_pct']:+5.2f}+-{r3['delta_final_deg_SE_pct']:.2f}%", flush=True)

    # Fire amplitude sweep (sigma_jump = 0, 1.25e-4, 5e-4, 1e-3, 2e-3; n_mc = 50)
    sig_sens = {}
    for sj in [0.0, 1.25e-4, 5.0e-4, 1.0e-3, 2.0e-3]:
        evs = None if sj == 0.0 else events_100[:50]
        rb = simulate_kde_ensemble(P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   beta_E=0.5, f_T=0.30, sigma_jump=sj, fire_mode="map_mcwd", dt=0.2, events=evs)
        ra = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_add"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   beta_E=0.5, f_T=0.30, sigma_jump=sj, fire_mode="map_mcwd", dt=0.2, events=evs)
        rh = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   beta_E=0.5, f_T=0.30, sigma_jump=sj, fire_mode="map_mcwd", dt=0.2, events=evs)
        rp = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_prop"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   beta_E=0.5, f_T=0.30, sigma_jump=sj, fire_mode="map_mcwd", dt=0.2, events=evs)
        sig_sens[f"sigma_{sj}"] = {
            "base_deg_pct": rb["final_deg_area_pct"],
            "base_N_deg_pct": rb["N_final_deg_pct"],
            "base_S_deg_pct": rb["S_final_deg_pct"],
            "CESM_prop_delta_deg_pct": float(rp["final_deg_area_pct"] - rb["final_deg_area_pct"]),
            "CESM_monthly_add_delta_deg_pct": float(ra["final_deg_area_pct"] - rb["final_deg_area_pct"]),
            "CESM_monthly_hyb_delta_deg_pct": float(rh["final_deg_area_pct"] - rb["final_deg_area_pct"]),
            "CESM_monthly_hyb_delta_N_pct": float(rh["N_final_deg_pct"] - rb["N_final_deg_pct"]),
            "CESM_monthly_hyb_delta_S_pct": float(rh["S_final_deg_pct"] - rb["S_final_deg_pct"]),
        }

    # KDE bandwidth sensitivity (h_s = 2, 3, 5; n_mc = 50, sig = SIG_JD)
    bw_sens = {}
    for hs_lbl, gm_k, gc_k in [
        ("hs_2", d["kde_gU_map_hs2"].astype(np.float64), d["kde_gU_mcwd_hs2"].astype(np.float64)),
        ("hs_3", gU_map, gU_mcwd),
        ("hs_5", d["kde_gU_map_hs5"].astype(np.float64), d["kde_gU_mcwd_hs5"].astype(np.float64)),
    ]:
        T0_k = deterministic_kde_eq(MAP0, MCWD0, tc_g, map_g, mcwd_g, gm_k, gc_k)
        rb = simulate_kde_ensemble(P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gm_k, gc_k, T0_k,
                                   beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50])
        ra = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_add"], area, lat, tc_g, map_g, mcwd_g, gm_k, gc_k, T0_k,
                                   beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50])
        rh = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gm_k, gc_k, T0_k,
                                   beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50])
        bw_sens[hs_lbl] = {
            "base_deg_pct": rb["final_deg_area_pct"],
            "CESM_monthly_add_delta_deg_pct": float(ra["final_deg_area_pct"] - rb["final_deg_area_pct"]),
            "CESM_monthly_hyb_delta_deg_pct": float(rh["final_deg_area_pct"] - rb["final_deg_area_pct"]),
        }

    # Transpiration sensitivity f_T = 0.0, 0.2, 0.3, 0.45 on CESM_full_monthly_hyb
    ft_sens = {}
    for fT_v in [0.0, 0.20, 0.30, 0.45]:
        rb = simulate_kde_ensemble(P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   beta_E=0.5, f_T=fT_v, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50])
        rh = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   beta_E=0.5, f_T=fT_v, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50])
        ft_sens[f"fT_{fT_v}"] = {
            "delta_deg_pct": float(rh["final_deg_area_pct"] - rb["final_deg_area_pct"]),
            "delta_N_deg_pct": float(rh["N_final_deg_pct"] - rb["N_final_deg_pct"]),
            "delta_S_deg_pct": float(rh["S_final_deg_pct"] - rb["S_final_deg_pct"]),
        }

    # Convergence checks: dt, dt_rec, n_mc (on CESM_full_monthly_hyb, FIRE_MCWD_R_ON_b0.5)
    dt_conv = []
    for dt_v in [0.4, 0.2, 0.1, 0.05]:
        rb = simulate_kde_ensemble(P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=dt_v, events=events_100[:40])
        rh = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=dt_v, events=events_100[:40])
        dd = 100.0 * (rh["_final_deg_mc"] - rb["_final_deg_mc"])
        dt_conv.append({"dt": dt_v, "delta_dT": float(rh["mean_dT_forest"] - rb["mean_dT_forest"]),
                        "delta_deg_pct": float(dd.mean()), "delta_deg_SE_pct": float(dd.std(ddof=1) / np.sqrt(len(dd)))})

    dt_rec_conv = []
    for dr_v in [2.0, 1.0, 0.5, 0.2]:
        rh = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, dt_rec=dr_v, events=events_100[:40])
        dt_rec_conv.append({"dt_rec": dr_v, "final_deg_pct": rh["final_deg_area_pct"], "mean_dT_forest": rh["mean_dT_forest"]})

    rb200 = simulate_kde_ensemble(P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                  beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_200)
    r200 = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                 beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_200)
    mc_conv = []
    for nm in [25, 50, 100, 200]:
        dd = 100.0 * (r200["_final_deg_mc"][:nm] - rb200["_final_deg_mc"][:nm])
        mc_conv.append({"n_mc": nm, "delta_deg_pct": float(dd.mean()), "delta_deg_SE_pct": float(dd.std(ddof=1) / np.sqrt(nm))})

    # UTrack ERA5 416 cross-validation
    ut_sens = {}
    ut_m = os.path.join(DATA_DIR, "utrack_matched_416.npz")
    if os.path.exists(ut_m):
        R_ut = np.load(ut_m)["R_ut_416"].astype(np.float64)
        rb_ut = simulate_kde_ensemble(P_h, E_h, R_ut, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                      beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100)
        for sname in ["CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb"]:
            r_ut = simulate_kde_ensemble(P_h, E_h, R_ut, all_scenarios[sname], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                         beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100)
            dd = 100.0 * (r_ut["_final_deg_mc"] - rb_ut["_final_deg_mc"])
            ut_sens[sname] = {
                "delta_dT": float(r_ut["mean_dT_forest"] - rb_ut["mean_dT_forest"]),
                "delta_deg_pct": float(dd.mean()),
                "delta_deg_SE_pct": float(dd.std(ddof=1) / np.sqrt(len(dd))),
                "delta_N_deg_pct": float(r_ut["N_final_deg_pct"] - rb_ut["N_final_deg_pct"]),
                "delta_S_deg_pct": float(r_ut["S_final_deg_pct"] - rb_ut["S_final_deg_pct"]),
            }

    # 100-yr CESM1.0.5 sampling-window sensitivity check (yr 1-100 vs 2101-2200)
    r100 = simulate_kde_ensemble(
        P_h, E_h, R_20, all_scenarios["CESM_full_monthly_100yr"], area, lat,
        tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
        beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100,
    )
    rb_mcwd = baselines["FIRE_MCWD_R_ON_b0.5"]
    dd100 = 100.0 * (r100["_final_deg_mc"] - rb_mcwd["_final_deg_mc"])
    win_100yr = {
        "CESM_full_monthly_100yr_MCWD_ON": {
            "delta_dT": float(r100["mean_dT_forest"] - rb_mcwd["mean_dT_forest"]),
            "delta_deg_pct": float(dd100.mean()),
            "delta_deg_SE_pct": float(dd100.std(ddof=1) / np.sqrt(len(dd100))),
            "delta_N_deg_pct": float(r100["N_final_deg_pct"] - rb_mcwd["N_final_deg_pct"]),
            "delta_S_deg_pct": float(r100["S_final_deg_pct"] - rb_mcwd["S_final_deg_pct"]),
        }
    }

    # Extended 802-cell Greater Amazon + Guiana Shield (+5N to +9N) MODIS KDE check (det + stochastic fire)
    ext_802_kde = {}
    if os.path.exists(ut_m):
        uts = np.load(ut_m)
        elat, elon, earea = uts["ext_lat"], uts["ext_lon"], uts["ext_area"]
        mlat, mlon = d["cesm_mon_lat"], d["cesm_mon_lon"]
        epts = np.column_stack([elat, elon])
        ep_on = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_on_50"][m])(epts) for m in range(12)])
        ep_off = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_off_50"][m])(epts) for m in range(12)])
        e0_s = np.maximum(uts["ext_E0_cesm"], 100.0)
        R_ext_m = uts["ext_R_m"].astype(np.float64)
        e_mo = np.broadcast_to((e0_s / 12.0)[None, :], (12, len(elat)))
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
        T0_e = deterministic_kde_eq(ep_on.sum(0), mcwd_e100_batch(ep_on), tc_g, map_g, mcwd_g, gU_map, gU_mcwd)
        T_off_e = deterministic_kde_eq(ep_off.sum(0), mcwd_e100_batch(ep_off), tc_g, map_g, mcwd_g, gU_map, gU_mcwd)
        T_rec_e = deterministic_kde_eq(ep_rec.sum(0), mcwd_e100_batch(ep_rec), tc_g, map_g, mcwd_g, gU_map, gU_mcwd)
        for mlat_c in [5.0, 6.0, 7.0, 8.0, 9.0]:
            idx = np.where(elat <= mlat_c)[0]
            a_ = earea[idx]
            f0 = T0_e[idx] >= T_THRESH
            wf_ = (a_ * f0) / np.maximum((a_ * f0).sum(), 1e-12)
            # Paired CRN stochastic fire+recycling run on the same subdomain (n_mc=50)
            ev_e = precompute_fire_events(50, len(idx), t_max=200.0, seed=202604)
            P_sub = ep_on[:, idx]; E_sub = e_mo[:, idx]; dP_sub = dP_ext_m[:, idx]
            R_sub = R_ext_rec[:, idx, :][:, :, idx]
            T0_sub = T0_e[idx]; l_sub = elat[idx]
            rb_on_e = simulate_kde_ensemble(
                P_sub, E_sub, R_sub, np.zeros_like(P_sub), a_, l_sub, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_sub,
                beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev_e,
            )
            rb_off_e = simulate_kde_ensemble(
                P_sub, E_sub, R_sub, np.zeros_like(P_sub), a_, l_sub, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_sub,
                beta_E=0.0, f_T=0.0, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev_e,
                enable_direct_rec=False, enable_veg_rec=False,
            )
            roff_e = simulate_kde_ensemble(
                P_sub, E_sub, R_sub, dP_sub, a_, l_sub, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_sub,
                beta_E=0.0, f_T=0.0, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev_e,
                enable_direct_rec=False, enable_veg_rec=False,
            )
            ron_e = simulate_kde_ensemble(
                P_sub, E_sub, R_sub, dP_sub, a_, l_sub, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_sub,
                beta_E=0.5, f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev_e,
            )
            dd_off = 100.0 * (roff_e["_final_deg_mc"] - rb_off_e["_final_deg_mc"])
            dd_on = 100.0 * (ron_e["_final_deg_mc"] - rb_on_e["_final_deg_mc"])
            ext_802_kde[f"max_lat_{int(mlat_c)}N"] = {
                "n_cells": int(len(idx)),
                "n_forest0": int(f0.sum()),
                "det_deg_R_OFF_pct": float(100.0 * np.sum(wf_ * (T_off_e[idx] < T_THRESH))),
                "det_deg_R_ON_b0.5_pct": float(100.0 * np.sum(wf_ * (T_rec_e[idx] < T_THRESH))),
                "det_dT_R_OFF": float(np.sum(wf_ * (T_off_e[idx] - T0_e[idx]))),
                "det_dT_R_ON_b0.5": float(np.sum(wf_ * (T_rec_e[idx] - T0_e[idx]))),
                "stoch_MCWD_base_OFF_deg_pct": float(rb_off_e["final_deg_area_pct"]),
                "stoch_MCWD_base_ON_deg_pct": float(rb_on_e["final_deg_area_pct"]),
                "stoch_MCWD_R_OFF_ddeg_pct": float(dd_off.mean()),
                "stoch_MCWD_R_OFF_SE_pct": float(dd_off.std(ddof=1) / np.sqrt(len(dd_off))),
                "stoch_MCWD_R_ON_b0.5_ddeg_pct": float(dd_on.mean()),
                "stoch_MCWD_R_ON_b0.5_SE_pct": float(dd_on.std(ddof=1) / np.sqrt(len(dd_on))),
                "stoch_MCWD_R_ON_b0.5_dT": float(ron_e["mean_dT_forest"] - rb_on_e["mean_dT_forest"]),
            }

    out = {
        "model_type": "Flores2024_MODIS_VCF_full_cov_KDE_2D_with_dynamic_recycling_and_calibrated_Levy_fire",
        "parameters": {
            "T_THRESH": T_THRESH, "kde_h_s": 3.0, "modis_n_obs": int(d["modis_n_obs"]),
            "t_max_yr": 200.0, "dt_yr": 0.2, "dt_rec_yr": 1.0,
            "fire_rate_yr_inv": 1.0 / 7.0, "levy_alpha": 0.5, "levy_beta": -1.0,
            "sigma_jump_JD": SIG_JD, "sigma_jump_HI": SIG_HI, "f_T": 0.30,
        },
        "baseline_validation": baseline_validation,
        "baselines": {k: strip_private(v) for k, v in baselines.items()},
        "core_scenarios": core,
        "window_100yr_sensitivity": win_100yr,
        "sigma_jump_sensitivity": sig_sens,
        "kde_bandwidth_sensitivity": bw_sens,
        "transpiration_sensitivity_monthly_hyb": ft_sens,
        "convergence_dt": dt_conv,
        "convergence_dt_rec": dt_rec_conv,
        "convergence_n_mc": mc_conv,
        "utrack_crossval_416": ut_sens,
        "extended_greater_amazon_det_kde": ext_802_kde,
    }
    with open(os.path.join(OUT_DIR, "part3_fire_treecover.json"), "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(os.path.join(OUT_DIR, "part3_cell_maps.npz"), lat=lat, lon=lon, **cell_maps)
    print("Wrote part3_fire_treecover.json and part3_cell_maps.npz!", flush=True)


if __name__ == "__main__":
    main()
