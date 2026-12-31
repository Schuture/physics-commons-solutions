#!/usr/bin/env python3
"""Part 3: MODIS-calibrated 2D Amazon tree-cover + wildfire + dynamic
vegetation-transpiration moisture-recycling model (2D + recycling generalization
of Jacques-Dumas & Dijkstra 2026, arXiv:2508.13383v2).

Review Round 2 updates:
  1. Removes hydrological ET double counting on coupled CESM1.0.5 forcing:
     CESM1.0.5 monthly anomalies are applied directly (enable_direct_rec=False),
     and moisture recycling acts ONLY on the dynamic tree-cover / forest-loss
     transpiration changes dE_veg = f_T * E_h * (T - T_0)/T_0 that CESM1.0.5's
     static-vegetation land model (CLM4) does not represent (VegRec, plus
     sensitivities to f_T=0.50 and multi-bounce amplification (I - 0.25 R_m)^{-1}
     applied solely to dE_veg).
  2. Replaces the raw-CESM +5N to +9N Greater Amazon + Guiana Shield extension
     with a CRU TS v4.08 (1991-2020) bias-corrected monthly climatology
     (testing both additive and hybrid bias correction), validated directly
     against observed MODIS-TERRA C6.1 MOD44B 0.5 deg forest cover (UHH-ICDC,
     DOI 10.25592/uhhfdm.16656), with both all-land (n=756) and observed
     forested-cell (MODIS VCF >= 0.45, n=479) evaluations and ZERO ET double
     counting.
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


def build_veg_kernel(R_m, E_h, T0, f_T, veg_mb_beta=0.0):
    """Linear operator K_T mapping dT = clip(T,0,0.9) - T0 to monthly dP_veg.
    When veg_mb_beta > 0, applies (I - veg_mb_beta * R_m)^{-1} SOLELY to the
    unrepresented vegetation-transpiration anomaly dE_veg (never to dP_CESM).
    """
    n = len(T0)
    if veg_mb_beta > 0.0:
        I = np.eye(n)
        R_eff = np.array([np.linalg.solve(I - veg_mb_beta * R_m[m], R_m[m]) for m in range(12)])
    else:
        R_eff = R_m
    return (R_eff * (f_T * E_h / np.maximum(T0, 0.1))[:, None, :]).reshape(12 * n, n).T.copy()


def simulate_kde_ensemble(P_h, E_h, R_m, dP_clim, area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd,
                          T0, div_lat=-5.0, beta_E=0.0, f_T=0.30, sigma_jump=1.25e-4,
                          fire_mode="map_only", t_max=200.0, dt=0.2, dt_rec=1.0,
                          events=None, enable_direct_rec=False, enable_veg_rec=True,
                          veg_mb_beta=0.0):
    """Run coupled 2D MODIS-KDE tree-cover + dynamic vegetation recycling + CRN wildfire simulation.
    Default enable_direct_rec=False avoids double counting hydrological ET on coupled GCM anomalies.
    """
    n = P_h.shape[1]
    w = area / area.sum()
    S = lat < div_lat
    N = ~S
    forest0 = T0 >= T_THRESH
    wf = (area * forest0) / np.maximum((area * forest0).sum(), 1e-12)
    wfN = (area * (forest0 & N)) / np.maximum((area * (forest0 & N)).sum(), 1e-12)
    wfS = (area * (forest0 & S)) / np.maximum((area * (forest0 & S)).sum(), 1e-12)

    dP_amoc = mra.solve_recycling(R_m, dP_clim, beta_E) if enable_direct_rec else dP_clim
    P_amoc_m = np.maximum(P_h + dP_amoc, 0.0)
    MAP_amoc = P_amoc_m.sum(axis=0)
    MCWD_amoc = mcwd_e100_batch(P_amoc_m)

    n_steps = int(round(t_max / dt))
    rec_every = max(1, int(round(dt_rec / dt)))
    n_mc = len(events) if events is not None else 1

    K_T = build_veg_kernel(R_m, E_h, T0, f_T, veg_mb_beta=veg_mb_beta) if (enable_veg_rec and f_T > 0.0) else None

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
    deg_mask_mc = (forest0[None, :] & (T < T_THRESH)).astype(np.float64)
    final_deg = deg_mask_mc.mean(axis=0)
    mean_dT_mc = dT_vec @ wf
    final_deg_mc = deg_mask_mc @ wf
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
        "_deg_mask_mc": deg_mask_mc,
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
    S5 = lat < -5.0; N5 = ~S5
    wN = area[N5] / area[N5].sum(); wS = area[S5] / area[S5].sum()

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

    # Verify Levy(0.5, -1) convention matches -1/Z^2
    rng_chk = np.random.default_rng(0)
    z = rng_chk.standard_normal(50000)
    l_fast = 1.0 / np.maximum(z * z, 1e-12)
    l_scipy = -levy_stable.rvs(0.5, -1.0, size=50000, random_state=0)
    print(f"Levy(0.5,1) median check: 1/Z^2={np.median(l_fast):.3f}, -scipy(0.5,-1)={np.median(l_scipy):.3f}", flush=True)

    MAP0 = P_h.sum(axis=0)
    MCWD0 = mcwd_e100_batch(P_h)
    T0 = deterministic_kde_eq(MAP0, MCWD0, tc_g, map_g, mcwd_g, gU_map, gU_mcwd)

    events_200 = precompute_fire_events(200, len(lat), t_max=200.0, seed=20261225)
    events_100 = events_200[:100]

    base_nofire = simulate_kde_ensemble(
        P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
        f_T=0.30, sigma_jump=0.0, dt=0.2, events=None, enable_direct_rec=False, enable_veg_rec=True,
    )
    assert abs(base_nofire["mean_dT_forest"]) < 1e-3, f"Baseline no-fire drifted: {base_nofire['mean_dT_forest']}"

    SIG_JD = 1.25e-4
    SIG_HI = 1.0e-3

    # ALL configurations below have enable_direct_rec=False (ZERO ET double counting on coupled CESM1.0.5!)
    configs = [
        ("NOFIRE_R_OFF", 0.0, 0.0, "map_only", False, 0.0),
        ("NOFIRE_VegRec", 0.30, 0.0, "map_only", True, 0.0),
        ("FIRE_MAP_R_OFF", 0.0, SIG_JD, "map_only", False, 0.0),
        ("FIRE_MAP_VegRec", 0.30, SIG_JD, "map_only", True, 0.0),
        ("FIRE_MCWD_R_OFF", 0.0, SIG_JD, "map_mcwd", False, 0.0),
        ("FIRE_MCWD_VegRec", 0.30, SIG_JD, "map_mcwd", True, 0.0),
        ("FIRE_MCWD_VegRec_fT0.5", 0.50, SIG_JD, "map_mcwd", True, 0.0),
        ("FIRE_MCWD_VegRec_mb0.25", 0.30, SIG_JD, "map_mcwd", True, 0.25),
        ("FIRE_MCWD_HI_R_OFF", 0.0, SIG_HI, "map_mcwd", False, 0.0),
        ("FIRE_MCWD_HI_VegRec", 0.30, SIG_HI, "map_mcwd", True, 0.0),
    ]

    baselines = {}
    for cname, fT, sig, fmode, veg_r, mb_b in configs:
        evs = None if sig == 0.0 else events_100
        baselines[cname] = simulate_kde_ensemble(
            P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
            f_T=fT, sigma_jump=sig, fire_mode=fmode, dt=0.2, events=evs,
            enable_direct_rec=False, enable_veg_rec=veg_r, veg_mb_beta=mb_b,
        )

    T_map_b = baselines["FIRE_MAP_VegRec"]["_T_final_mean"]
    T_mcwd_b = baselines["FIRE_MCWD_VegRec"]["_T_final_mean"]
    T_hi_b = baselines["FIRE_MCWD_HI_VegRec"]["_T_final_mean"]

    def obs_metrics(T_mod):
        return {
            "basin_mean_T": float(np.sum(w * T_mod)),
            "N_mean_T": float(np.sum(wN * T_mod[N5])),
            "S_mean_T": float(np.sum(wS * T_mod[S5])),
            "bias_vs_W26_2015": float(np.sum(w * (T_mod - fc2015))),
            "RMSE_vs_W26_2015": float(np.sqrt(np.sum(w * (T_mod - fc2015) ** 2))),
            "spatial_corr_vs_W26_2015": float(np.corrcoef(T_mod, fc2015)[0, 1]),
        }

    era5_check = []
    for ri in range(4):
        lo_lat, hi_lat, lo_lon, hi_lon = d["era5_reg_bounds"][ri]
        rmask = (lat >= lo_lat) & (lat <= hi_lat) & (lon >= lo_lon) & (lon <= hi_lon)
        era5_check.append({
            "region": ri + 1, "n_416_cells": int(rmask.sum()),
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
        "model_MAP_VegRec_sigJD": {
            **obs_metrics(T_map_b),
            "deg_pct": baselines["FIRE_MAP_VegRec"]["final_deg_area_pct"],
            "N_deg_pct": baselines["FIRE_MAP_VegRec"]["N_final_deg_pct"],
            "S_deg_pct": baselines["FIRE_MAP_VegRec"]["S_final_deg_pct"],
        },
        "model_MCWD_VegRec_sigJD": {
            **obs_metrics(T_mcwd_b),
            "deg_pct": baselines["FIRE_MCWD_VegRec"]["final_deg_area_pct"],
            "N_deg_pct": baselines["FIRE_MCWD_VegRec"]["N_final_deg_pct"],
            "S_deg_pct": baselines["FIRE_MCWD_VegRec"]["S_final_deg_pct"],
        },
        "model_MCWD_VegRec_sigHI": {
            **obs_metrics(T_hi_b),
            "deg_pct": baselines["FIRE_MCWD_HI_VegRec"]["final_deg_area_pct"],
            "N_deg_pct": baselines["FIRE_MCWD_HI_VegRec"]["N_final_deg_pct"],
            "S_deg_pct": baselines["FIRE_MCWD_HI_VegRec"]["S_final_deg_pct"],
        },
        "era5_region_comparison": era5_check,
    }

    scen_names = [
        "CESM_full_prop", "CESM_half_prop",
        "CESM_full_monthly_add", "CESM_half_monthly_add",
        "CESM_full_monthly_hyb", "CESM_R2_box_only",
        "Hogner_8Sv_vs_CESM_N",
    ]
    core = {}
    cell_maps = {"T0": T0, "fc2015": fc2015, "base_MCWD_VegRec_T": T_mcwd_b}
    for sname in scen_names:
        dP = all_scenarios[sname]
        core[sname] = {}
        for cname, fT, sig, fmode, veg_r, mb_b in configs:
            evs = None if sig == 0.0 else events_100
            r = simulate_kde_ensemble(
                P_h, E_h, R_20, dP, area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                f_T=fT, sigma_jump=sig, fire_mode=fmode, dt=0.2, events=evs,
                enable_direct_rec=False, enable_veg_rec=veg_r, veg_mb_beta=mb_b,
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
                    cname in ("FIRE_MCWD_R_OFF", "FIRE_MCWD_VegRec", "FIRE_MCWD_HI_VegRec"):
                cell_maps[f"{sname}__{cname}__dT"] = r["_T_final_mean"] - rb["_T_final_mean"]
                cell_maps[f"{sname}__{cname}__ddeg"] = r["_final_deg_cell"] - rb["_final_deg_cell"]
        r1 = core[sname]["FIRE_MCWD_R_OFF"]
        r2 = core[sname]["FIRE_MCWD_VegRec"]
        r3 = core[sname]["FIRE_MCWD_HI_VegRec"]
        print(f"{sname:22s}: MCWD_OFF={r1['delta_final_deg_pct']:+5.2f}+-{r1['delta_final_deg_SE_pct']:.2f}% | "
              f"VegRec(sigJD)={r2['delta_final_deg_pct']:+5.2f}+-{r2['delta_final_deg_SE_pct']:.2f}% (N={r2['delta_N_deg_pct']:+5.2f}, S={r2['delta_S_deg_pct']:+5.2f}) | "
              f"VegRec(sigHI)={r3['delta_final_deg_pct']:+5.2f}+-{r3['delta_final_deg_SE_pct']:.2f}%", flush=True)

    # Fire amplitude sweep (VegRec, NO double counting; n_mc = 50)
    sig_sens = {}
    for sj in [0.0, 1.25e-4, 5.0e-4, 1.0e-3, 2.0e-3]:
        evs = None if sj == 0.0 else events_100[:50]
        rb = simulate_kde_ensemble(P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   f_T=0.30, sigma_jump=sj, fire_mode="map_mcwd", dt=0.2, events=evs, enable_direct_rec=False, enable_veg_rec=True)
        ra = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_add"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   f_T=0.30, sigma_jump=sj, fire_mode="map_mcwd", dt=0.2, events=evs, enable_direct_rec=False, enable_veg_rec=True)
        rh = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   f_T=0.30, sigma_jump=sj, fire_mode="map_mcwd", dt=0.2, events=evs, enable_direct_rec=False, enable_veg_rec=True)
        rp = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_prop"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   f_T=0.30, sigma_jump=sj, fire_mode="map_mcwd", dt=0.2, events=evs, enable_direct_rec=False, enable_veg_rec=True)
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

    # KDE bandwidth sensitivity (h_s = 2, 3, 5; n_mc = 50, VegRec)
    bw_sens = {}
    for hs_lbl, gm_k, gc_k in [
        ("hs_2", d["kde_gU_map_hs2"].astype(np.float64), d["kde_gU_mcwd_hs2"].astype(np.float64)),
        ("hs_3", gU_map, gU_mcwd),
        ("hs_5", d["kde_gU_map_hs5"].astype(np.float64), d["kde_gU_mcwd_hs5"].astype(np.float64)),
    ]:
        T0_k = deterministic_kde_eq(MAP0, MCWD0, tc_g, map_g, mcwd_g, gm_k, gc_k)
        rb = simulate_kde_ensemble(P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gm_k, gc_k, T0_k,
                                   f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50], enable_direct_rec=False, enable_veg_rec=True)
        ra = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_add"], area, lat, tc_g, map_g, mcwd_g, gm_k, gc_k, T0_k,
                                   f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50], enable_direct_rec=False, enable_veg_rec=True)
        rh = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gm_k, gc_k, T0_k,
                                   f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50], enable_direct_rec=False, enable_veg_rec=True)
        bw_sens[hs_lbl] = {
            "base_deg_pct": rb["final_deg_area_pct"],
            "CESM_monthly_add_delta_deg_pct": float(ra["final_deg_area_pct"] - rb["final_deg_area_pct"]),
            "CESM_monthly_hyb_delta_deg_pct": float(rh["final_deg_area_pct"] - rb["final_deg_area_pct"]),
        }

    # Transpiration sensitivity f_T = 0.0, 0.2, 0.3, 0.45, 0.60 on CESM_full_monthly_hyb (VegRec)
    ft_sens = {}
    for fT_v in [0.0, 0.20, 0.30, 0.45, 0.60]:
        rb = simulate_kde_ensemble(P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   f_T=fT_v, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50], enable_direct_rec=False, enable_veg_rec=(fT_v > 0))
        rh = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   f_T=fT_v, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50], enable_direct_rec=False, enable_veg_rec=(fT_v > 0))
        ft_sens[f"fT_{fT_v}"] = {
            "delta_deg_pct": float(rh["final_deg_area_pct"] - rb["final_deg_area_pct"]),
            "delta_N_deg_pct": float(rh["N_final_deg_pct"] - rb["N_final_deg_pct"]),
            "delta_S_deg_pct": float(rh["S_final_deg_pct"] - rb["S_final_deg_pct"]),
        }

    # Convergence checks: dt, dt_rec, n_mc (on CESM_full_monthly_hyb, FIRE_MCWD_VegRec)
    dt_conv = []
    for dt_v in [0.4, 0.2, 0.1, 0.05]:
        rb = simulate_kde_ensemble(P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=dt_v, events=events_100[:40], enable_direct_rec=False, enable_veg_rec=True)
        rh = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=dt_v, events=events_100[:40], enable_direct_rec=False, enable_veg_rec=True)
        dd = 100.0 * (rh["_final_deg_mc"] - rb["_final_deg_mc"])
        dt_conv.append({"dt": dt_v, "delta_dT": float(rh["mean_dT_forest"] - rb["mean_dT_forest"]),
                        "delta_deg_pct": float(dd.mean()), "delta_deg_SE_pct": float(dd.std(ddof=1) / np.sqrt(len(dd)))})

    dt_rec_conv = []
    for dr_v in [2.0, 1.0, 0.5, 0.2]:
        rh = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                   f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, dt_rec=dr_v, events=events_100[:40], enable_direct_rec=False, enable_veg_rec=True)
        dt_rec_conv.append({"dt_rec": dr_v, "final_deg_pct": rh["final_deg_area_pct"], "mean_dT_forest": rh["mean_dT_forest"]})

    rb200 = simulate_kde_ensemble(P_h, E_h, R_20, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                  f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_200, enable_direct_rec=False, enable_veg_rec=True)
    r200 = simulate_kde_ensemble(P_h, E_h, R_20, all_scenarios["CESM_full_monthly_hyb"], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                 f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_200, enable_direct_rec=False, enable_veg_rec=True)
    mc_conv = []
    for nm in [25, 50, 100, 200]:
        dd = 100.0 * (r200["_final_deg_mc"][:nm] - rb200["_final_deg_mc"][:nm])
        mc_conv.append({"n_mc": nm, "delta_deg_pct": float(dd.mean()), "delta_deg_SE_pct": float(dd.std(ddof=1) / np.sqrt(nm))})

    # UTrack ERA5 416 cross-validation (VegRec, NO double counting)
    ut_sens = {}
    ut_m = os.path.join(DATA_DIR, "utrack_matched_416.npz")
    if os.path.exists(ut_m):
        R_ut = np.load(ut_m)["R_ut_416"].astype(np.float64)
        rb_ut = simulate_kde_ensemble(P_h, E_h, R_ut, np.zeros_like(P_h), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                      f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100, enable_direct_rec=False, enable_veg_rec=True)
        for sname in ["CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb"]:
            r_ut = simulate_kde_ensemble(P_h, E_h, R_ut, all_scenarios[sname], area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
                                         f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100, enable_direct_rec=False, enable_veg_rec=True)
            dd = 100.0 * (r_ut["_final_deg_mc"] - rb_ut["_final_deg_mc"])
            ut_sens[sname] = {
                "delta_dT": float(r_ut["mean_dT_forest"] - rb_ut["mean_dT_forest"]),
                "delta_deg_pct": float(dd.mean()),
                "delta_deg_SE_pct": float(dd.std(ddof=1) / np.sqrt(len(dd))),
                "delta_N_deg_pct": float(r_ut["N_final_deg_pct"] - rb_ut["N_final_deg_pct"]),
                "delta_S_deg_pct": float(r_ut["S_final_deg_pct"] - rb_ut["S_final_deg_pct"]),
            }

    # 100-yr CESM1.0.5 sampling-window sensitivity check (VegRec)
    r100 = simulate_kde_ensemble(
        P_h, E_h, R_20, all_scenarios["CESM_full_monthly_100yr"], area, lat,
        tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0,
        f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100,
        enable_direct_rec=False, enable_veg_rec=True,
    )
    rb_mcwd = baselines["FIRE_MCWD_VegRec"]
    dd100 = 100.0 * (r100["_final_deg_mc"] - rb_mcwd["_final_deg_mc"])
    win_100yr = {
        "CESM_full_monthly_100yr_MCWD_VegRec": {
            "delta_dT": float(r100["mean_dT_forest"] - rb_mcwd["mean_dT_forest"]),
            "delta_deg_pct": float(dd100.mean()),
            "delta_deg_SE_pct": float(dd100.std(ddof=1) / np.sqrt(len(dd100))),
            "delta_N_deg_pct": float(r100["N_final_deg_pct"] - rb_mcwd["N_final_deg_pct"]),
            "delta_S_deg_pct": float(r100["S_final_deg_pct"] - rb_mcwd["S_final_deg_pct"]),
        }
    }

    # =========================================================================
    # CRU TS v4.08 BIAS-CORRECTED & MODIS-VCF-VALIDATED GREATER AMAZON + GUIANA SHIELD (+5N..+9N)
    # (Replaces unvalidated raw-CESM extension; ZERO ET double counting!)
    # =========================================================================
    ext_cru_bc = {}
    if os.path.exists(ut_m):
        uts = np.load(ut_m)
        elat, elon, earea = uts["ext_lat"].astype(np.float64), uts["ext_lon"].astype(np.float64), uts["ext_area"].astype(np.float64)
        epts = np.column_stack([elat, elon])
        mlat, mlon = d["cesm_mon_lat"].astype(np.float64), d["cesm_mon_lon"].astype(np.float64)
        cru_lat, cru_lon, cru_P = d["cru_lat"].astype(np.float64), d["cru_lon"].astype(np.float64), d["cru_P_clim"].astype(np.float64)
        mv_lat, mv_lon, mv_fc = d["modis_vcf_lat"].astype(np.float64), d["modis_vcf_lon"].astype(np.float64), d["modis_vcf_2023"].astype(np.float64)

        cru_ext = np.array([RegularGridInterpolator((cru_lat, cru_lon), cru_P[m], bounds_error=False, fill_value=np.nan)(epts) for m in range(12)])
        mod_ext = RegularGridInterpolator((mv_lat, mv_lon), mv_fc, bounds_error=False, fill_value=np.nan)(epts)
        valid_land = np.all(np.isfinite(cru_ext), axis=0) & np.isfinite(mod_ext)
        vidx = np.where(valid_land)[0]

        lat_v, lon_v, a_v, mod_v = elat[vidx], elon[vidx], earea[vidx], mod_ext[vidx]
        P_cru_v = cru_ext[:, vidx]
        ep_on = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_on_50"][m])(epts[vidx]) for m in range(12)])
        ep_off = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_off_50"][m])(epts[vidx]) for m in range(12)])
        dP_add_v = ep_off - ep_on
        dp_rel_v = (ep_off.sum(0) - ep_on.sum(0)) / np.maximum(ep_on.sum(0), 1.0)
        p_tgt_v = np.maximum(P_cru_v.sum(0) * (1.0 + dp_rel_v), 0.0)
        p_hr_v = np.where(ep_on >= 20.0, P_cru_v * (ep_off / np.maximum(ep_on, 1.0)), np.maximum(P_cru_v + dP_add_v, 0.0))
        dP_hyb_v = p_hr_v * (p_tgt_v[None, :] / np.maximum(p_hr_v.sum(0)[None, :], 1e-9)) - P_cru_v

        # Reconcile monthly UTrack matrix on valid land cells against CRU P and bounded CESM E
        e0_v = np.minimum(np.maximum(uts["ext_E0_cesm"][vidx].astype(np.float64), 100.0), 0.95 * np.maximum(P_cru_v.sum(0), 100.0))
        e_mo_v = np.broadcast_to((e0_v / 12.0)[None, :], (12, len(vidx)))
        R_ext_sub = uts["ext_R_m"][:, vidx, :][:, :, vidx].astype(np.float64)
        R_ext_rec = np.zeros_like(R_ext_sub)
        for m in range(12):
            Mm = R_ext_sub[m] * e_mo_v[m][None, :]
            lm = 0.90 * np.maximum(P_cru_v[m], 0.0)
            Mm *= np.where(Mm.sum(1) > lm, lm / np.maximum(Mm.sum(1), 1e-12), 1.0)[:, None]
            Mm *= np.where(Mm.sum(0) > e_mo_v[m], e_mo_v[m] / np.maximum(Mm.sum(0), 1e-12), 1.0)[None, :]
            R_ext_rec[m] = Mm / np.maximum(e_mo_v[m][None, :], 1e-9)

        T0_cru = deterministic_kde_eq(P_cru_v.sum(0), mcwd_e100_batch(P_cru_v), tc_g, map_g, mcwd_g, gU_map, gU_mcwd)
        T0_raw = deterministic_kde_eq(ep_on.sum(0), mcwd_e100_batch(ep_on), tc_g, map_g, mcwd_g, gU_map, gU_mcwd)
        T_add_det = deterministic_kde_eq(np.maximum(P_cru_v + dP_add_v, 0.0).sum(0), mcwd_e100_batch(np.maximum(P_cru_v + dP_add_v, 0.0)), tc_g, map_g, mcwd_g, gU_map, gU_mcwd)
        T_hyb_det = deterministic_kde_eq(np.maximum(P_cru_v + dP_hyb_v, 0.0).sum(0), mcwd_e100_batch(np.maximum(P_cru_v + dP_hyb_v, 0.0)), tc_g, map_g, mcwd_g, gU_map, gU_mcwd)

        # Observational baseline validation across all land cells vs raw CESM
        w_all = a_v / a_v.sum()
        sub5 = lat_v <= 5.0; w5 = a_v[sub5] / a_v[sub5].sum()
        ext_val = {
            "all_land_le_9N": {
                "n_cells": int(len(vidx)),
                "obs_MODIS_VCF_mean": float(np.sum(w_all * mod_v)),
                "T0_CRU_mean": float(np.sum(w_all * T0_cru)),
                "T0_CRU_corr_vs_MODIS": float(np.corrcoef(T0_cru, mod_v)[0, 1]),
                "T0_CRU_RMSE_vs_MODIS": float(np.sqrt(np.sum(w_all * (T0_cru - mod_v) ** 2))),
                "T0_rawCESM_mean": float(np.sum(w_all * T0_raw)),
                "T0_rawCESM_corr_vs_MODIS": float(np.corrcoef(T0_raw, mod_v)[0, 1]),
                "T0_rawCESM_RMSE_vs_MODIS": float(np.sqrt(np.sum(w_all * (T0_raw - mod_v) ** 2))),
            },
            "all_land_le_5N": {
                "n_cells": int(sub5.sum()),
                "obs_MODIS_VCF_mean": float(np.sum(w5 * mod_v[sub5])),
                "T0_CRU_corr_vs_MODIS": float(np.corrcoef(T0_cru[sub5], mod_v[sub5])[0, 1]),
                "T0_rawCESM_corr_vs_MODIS": float(np.corrcoef(T0_raw[sub5], mod_v[sub5])[0, 1]),
            },
        }

        # Run full-domain paired CRN stochastic fire + VegRec (n_mc=50, ZERO double counting!)
        # on BOTH all valid land cells (n=756) AND observed forested cells (MODIS VCF >= 0.45, n=479)
        ext_sweeps = {}
        for dom_name, dom_mask in [
            ("all_land_756", np.ones(len(vidx), dtype=bool)),
            ("forested_MODIS_ge_0.45", mod_v >= 0.45),
        ]:
            di = np.where(dom_mask)[0]
            ev_d = precompute_fire_events(50, len(di), t_max=200.0, seed=202604)
            P_d = P_cru_v[:, di]; E_d = e_mo_v[:, di]; R_d = R_ext_rec[:, di, :][:, :, di]
            a_d = a_v[di]; l_d = lat_v[di]; T0_d = T0_cru[di]; m_d = mod_v[di]
            dP_add_d = dP_add_v[:, di]; dP_hyb_d = dP_hyb_v[:, di]

            rb_off = simulate_kde_ensemble(P_d, E_d, R_d, np.zeros_like(P_d), a_d, l_d, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_d,
                                           f_T=0.0, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev_d, enable_direct_rec=False, enable_veg_rec=False)
            rb_veg = simulate_kde_ensemble(P_d, E_d, R_d, np.zeros_like(P_d), a_d, l_d, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_d,
                                           f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev_d, enable_direct_rec=False, enable_veg_rec=True)
            r_add_off = simulate_kde_ensemble(P_d, E_d, R_d, dP_add_d, a_d, l_d, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_d,
                                              f_T=0.0, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev_d, enable_direct_rec=False, enable_veg_rec=False)
            r_add_veg = simulate_kde_ensemble(P_d, E_d, R_d, dP_add_d, a_d, l_d, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_d,
                                              f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev_d, enable_direct_rec=False, enable_veg_rec=True)
            r_hyb_off = simulate_kde_ensemble(P_d, E_d, R_d, dP_hyb_d, a_d, l_d, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_d,
                                              f_T=0.0, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev_d, enable_direct_rec=False, enable_veg_rec=False)
            r_hyb_veg = simulate_kde_ensemble(P_d, E_d, R_d, dP_hyb_d, a_d, l_d, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_d,
                                              f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev_d, enable_direct_rec=False, enable_veg_rec=True)

            # Evaluate latitude cutoffs from the full-domain coupled trajectories (also run isolated <=5N check for VegRec!)
            sweeps_lat = {}
            wd = a_d / a_d.sum()
            sweeps_lat["baseline_stoch_validation"] = {
                "n_cells": int(len(di)),
                "obs_MODIS_VCF_mean": float(np.sum(wd * m_d)),
                "stoch_VegRec_mean_T": float(np.sum(wd * rb_veg["_T_final_mean"])),
                "stoch_VegRec_corr_vs_MODIS": float(np.corrcoef(rb_veg["_T_final_mean"], m_d)[0, 1]),
                "stoch_base_OFF_deg_pct": float(rb_off["final_deg_area_pct"]),
                "stoch_base_VegRec_deg_pct": float(rb_veg["final_deg_area_pct"]),
            }
            for mlat_c in [5.0, 6.0, 7.0, 8.0, 9.0]:
                sub = l_d <= mlat_c
                f0 = sub & (T0_d >= T_THRESH)
                wf_ = (a_d * f0) / np.maximum((a_d * f0).sum(), 1e-12)
                w_sub = (a_d * sub) / np.maximum((a_d * sub).sum(), 1e-12)
                da_off_mc = 100.0 * ((r_add_off["_deg_mask_mc"] - rb_off["_deg_mask_mc"]) @ wf_)
                da_veg_mc = 100.0 * ((r_add_veg["_deg_mask_mc"] - rb_veg["_deg_mask_mc"]) @ wf_)
                dh_off_mc = 100.0 * ((r_hyb_off["_deg_mask_mc"] - rb_off["_deg_mask_mc"]) @ wf_)
                dh_veg_mc = 100.0 * ((r_hyb_veg["_deg_mask_mc"] - rb_veg["_deg_mask_mc"]) @ wf_)
                sweeps_lat[f"max_lat_{int(mlat_c)}N"] = {
                    "n_cells": int(sub.sum()),
                    "n_forest0": int(f0.sum()),
                    "CRU_dP_add_mm": float(np.sum(w_sub * dP_add_d.sum(0))),
                    "CRU_dP_hyb_mm": float(np.sum(w_sub * dP_hyb_d.sum(0))),
                    "det_deg_add_pct": float(100.0 * np.sum(wf_ * (T_add_det[di] < T_THRESH))),
                    "det_deg_hyb_pct": float(100.0 * np.sum(wf_ * (T_hyb_det[di] < T_THRESH))),
                    "stoch_add_R_OFF_ddeg_pct": float(da_off_mc.mean()),
                    "stoch_add_R_OFF_SE_pct": float(da_off_mc.std(ddof=1) / np.sqrt(50)),
                    "stoch_add_VegRec_ddeg_pct": float(da_veg_mc.mean()),
                    "stoch_add_VegRec_SE_pct": float(da_veg_mc.std(ddof=1) / np.sqrt(50)),
                    "stoch_hyb_R_OFF_ddeg_pct": float(dh_off_mc.mean()),
                    "stoch_hyb_R_OFF_SE_pct": float(dh_off_mc.std(ddof=1) / np.sqrt(50)),
                    "stoch_hyb_VegRec_ddeg_pct": float(dh_veg_mc.mean()),
                    "stoch_hyb_VegRec_SE_pct": float(dh_veg_mc.std(ddof=1) / np.sqrt(50)),
                    "stoch_add_VegRec_dT": float(np.sum(wf_ * (r_add_veg["_T_final_mean"] - rb_veg["_T_final_mean"]))),
                    "stoch_hyb_VegRec_dT": float(np.sum(wf_ * (r_hyb_veg["_T_final_mean"] - rb_veg["_T_final_mean"]))),
                }
            if dom_name == "all_land_756":
                # MODIS forest-mask threshold sensitivity evaluated directly from the full 756-cell VegRec run
                mask_sens = {}
                for mthr in [0.40, 0.45, 0.50, 0.60]:
                    m5 = (l_d <= 5.0) & (m_d >= mthr) & (T0_d >= T_THRESH)
                    m9 = (m_d >= mthr) & (T0_d >= T_THRESH)
                    w5_ = (a_d * m5) / np.maximum((a_d * m5).sum(), 1e-12)
                    w9_ = (a_d * m9) / np.maximum((a_d * m9).sum(), 1e-12)
                    a5_mc = 100.0 * ((r_add_veg["_deg_mask_mc"] - rb_veg["_deg_mask_mc"]) @ w5_)
                    a9_mc = 100.0 * ((r_add_veg["_deg_mask_mc"] - rb_veg["_deg_mask_mc"]) @ w9_)
                    h5_mc = 100.0 * ((r_hyb_veg["_deg_mask_mc"] - rb_veg["_deg_mask_mc"]) @ w5_)
                    h9_mc = 100.0 * ((r_hyb_veg["_deg_mask_mc"] - rb_veg["_deg_mask_mc"]) @ w9_)
                    mask_sens[f"MODIS_ge_{mthr:.2f}"] = {
                        "n_5N": int(m5.sum()), "n_9N": int(m9.sum()),
                        "add_5N_pct": float(a5_mc.mean()), "add_9N_pct": float(a9_mc.mean()), "add_9N_SE_pct": float(a9_mc.std(ddof=1) / np.sqrt(50)),
                        "hyb_5N_pct": float(h5_mc.mean()), "hyb_9N_pct": float(h9_mc.mean()), "hyb_9N_SE_pct": float(h9_mc.std(ddof=1) / np.sqrt(50)),
                    }
                sweeps_lat["modis_forest_mask_threshold_sensitivity"] = mask_sens

                # Guiana Shield (+5..+9N) -> <=5N southward VegRec cascade check (isolated <=5N with identical CRN fires)
                sub5_i = np.where(l_d <= 5.0)[0]
                imap = {int(o): nw for nw, o in enumerate(sub5_i)}
                ev5_iso = [(ta[np.isin(ca, sub5_i)], np.array([imap[int(c)] for c in ca[np.isin(ca, sub5_i)]], dtype=np.int64), aa[np.isin(ca, sub5_i)]) for ta, ca, aa in ev_d]
                rb_5iso = simulate_kde_ensemble(P_d[:, sub5_i], E_d[:, sub5_i], R_d[:, sub5_i, :][:, :, sub5_i], np.zeros_like(P_d[:, sub5_i]), a_d[sub5_i], l_d[sub5_i], tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_d[sub5_i],
                                                f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev5_iso, enable_direct_rec=False, enable_veg_rec=True)
                rh_5iso = simulate_kde_ensemble(P_d[:, sub5_i], E_d[:, sub5_i], R_d[:, sub5_i, :][:, :, sub5_i], dP_hyb_d[:, sub5_i], a_d[sub5_i], l_d[sub5_i], tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_d[sub5_i],
                                                f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=ev5_iso, enable_direct_rec=False, enable_veg_rec=True)
                d5_iso = float(100.0 * (rh_5iso["_final_deg_mc"] - rb_5iso["_final_deg_mc"]).mean())
                d5_cpl = sweeps_lat["max_lat_5N"]["stoch_hyb_VegRec_ddeg_pct"]
                sweeps_lat["guiana_to_le5N_southward_cascade_hyb"] = {
                    "le5N_inside_9N_coupled_pct": d5_cpl,
                    "le5N_isolated_pct": d5_iso,
                    "southward_cascade_pp": float(d5_cpl - d5_iso),
                }
            ext_sweeps[dom_name] = sweeps_lat
            print(f"Ext CRU-BC [{dom_name}]: +5N add={sweeps_lat['max_lat_5N']['stoch_add_VegRec_ddeg_pct']:+.2f}% hyb={sweeps_lat['max_lat_5N']['stoch_hyb_VegRec_ddeg_pct']:+.2f}% | "
                  f"+9N add={sweeps_lat['max_lat_9N']['stoch_add_VegRec_ddeg_pct']:+.2f}% hyb={sweeps_lat['max_lat_9N']['stoch_hyb_VegRec_ddeg_pct']:+.2f}% "
                  f"(r_MODIS={sweeps_lat['baseline_stoch_validation']['stoch_VegRec_corr_vs_MODIS']:.3f})", flush=True)

        # Overlap cross-check: CRU TS 4.08 precipitation baseline on the exact 416 Wunderling cells (n_mc=50)
        pts_w = np.column_stack([lat, lon])
        P_cru_416 = np.array([RegularGridInterpolator((cru_lat, cru_lon), cru_P[m])(pts_w) for m in range(12)])
        c_on_w = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_on_50"][m])(pts_w) for m in range(12)])
        c_off_w = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_off_50"][m])(pts_w) for m in range(12)])
        dP_add_w = c_off_w - c_on_w
        dp_rel_w = (c_off_w.sum(0) - c_on_w.sum(0)) / np.maximum(c_on_w.sum(0), 1.0)
        p_tgt_w = np.maximum(P_cru_416.sum(0) * (1.0 + dp_rel_w), 0.0)
        p_hr_w = np.where(c_on_w >= 20.0, P_cru_416 * (c_off_w / np.maximum(c_on_w, 1.0)), np.maximum(P_cru_416 + dP_add_w, 0.0))
        dP_hyb_w = p_hr_w * (p_tgt_w[None, :] / np.maximum(p_hr_w.sum(0)[None, :], 1e-9)) - P_cru_416
        T0_c416 = deterministic_kde_eq(P_cru_416.sum(0), mcwd_e100_batch(P_cru_416), tc_g, map_g, mcwd_g, gU_map, gU_mcwd)
        rb_c4 = simulate_kde_ensemble(P_cru_416, E_h, R_20, np.zeros_like(P_cru_416), area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_c416,
                                      f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50], enable_direct_rec=False, enable_veg_rec=True)
        ra_c4 = simulate_kde_ensemble(P_cru_416, E_h, R_20, dP_add_w, area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_c416,
                                      f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50], enable_direct_rec=False, enable_veg_rec=True)
        rh_c4 = simulate_kde_ensemble(P_cru_416, E_h, R_20, dP_hyb_w, area, lat, tc_g, map_g, mcwd_g, gU_map, gU_mcwd, T0_c416,
                                      f_T=0.30, sigma_jump=SIG_JD, fire_mode="map_mcwd", dt=0.2, events=events_100[:50], enable_direct_rec=False, enable_veg_rec=True)
        da_c4 = 100.0 * (ra_c4["_final_deg_mc"] - rb_c4["_final_deg_mc"])
        dh_c4 = 100.0 * (rh_c4["_final_deg_mc"] - rb_c4["_final_deg_mc"])
        cru_416_overlap = {
            "base_deg_pct": rb_c4["final_deg_area_pct"],
            "spatial_r_vs_W26_2015": float(np.corrcoef(rb_c4["_T_final_mean"], fc2015)[0, 1]),
            "add_ddeg_pct": float(da_c4.mean()), "add_SE_pct": float(da_c4.std(ddof=1) / np.sqrt(50)),
            "add_N_pct": float(ra_c4["N_final_deg_pct"] - rb_c4["N_final_deg_pct"]),
            "add_S_pct": float(ra_c4["S_final_deg_pct"] - rb_c4["S_final_deg_pct"]),
            "hyb_ddeg_pct": float(dh_c4.mean()), "hyb_SE_pct": float(dh_c4.std(ddof=1) / np.sqrt(50)),
            "hyb_N_pct": float(rh_c4["N_final_deg_pct"] - rb_c4["N_final_deg_pct"]),
            "hyb_S_pct": float(rh_c4["S_final_deg_pct"] - rb_c4["S_final_deg_pct"]),
        }
        ext_cru_bc = {"baseline_validation": ext_val, "cru_416_overlap_check": cru_416_overlap, "domain_sweeps": ext_sweeps}

    out = {
        "model_type": "Flores2024_MODIS_VCF_full_cov_KDE_2D_with_dynamic_veg_recycling_and_calibrated_Levy_fire",
        "double_counting_removed": True,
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
        "extended_greater_amazon_CRU_BC": ext_cru_bc,
    }
    with open(os.path.join(OUT_DIR, "part3_fire_treecover.json"), "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(os.path.join(OUT_DIR, "part3_cell_maps.npz"), lat=lat, lon=lon, **cell_maps)
    print("Wrote part3_fire_treecover.json and part3_cell_maps.npz!", flush=True)


if __name__ == "__main__":
    main()
