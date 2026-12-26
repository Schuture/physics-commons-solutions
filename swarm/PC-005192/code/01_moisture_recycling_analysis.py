#!/usr/bin/env python3
"""Part 1: Exact directional moisture-recycling budget, Neumann-series linear
response, analytical two-region sign-reversal criterion, wind-shift test, and
Wunderling (416-cell) vs UTrack (ERA5 2008-2016) cross-validation.
"""
import json
import os
import numpy as np
from scipy.interpolate import RegularGridInterpolator

OUT_DIR = "submission/PC-005192/results"
os.makedirs(OUT_DIR, exist_ok=True)
HYDRO = np.array([9, 10, 11, 0, 1, 2, 3, 4, 5, 6, 7, 8])  # Oct..Sep (Wunderling 2026)


def mcwd_calc(P_m, E_m, mode="hydro"):
    """Compute MCWD (negative deficit, mm) for shape (12, N) monthly P, E.
    Returns positive deficit D = -min(CWD) >= 0 (matching Wunderling 2026 convention).
    """
    diff = E_m - P_m  # positive = water deficit
    n = P_m.shape[1]
    if mode == "hydro":
        order = HYDRO
        d = diff[order]
        cwd = np.zeros(n)
        mx = np.zeros(n)
        for t in range(12):
            cwd = np.where(d[t] < 0.0, 0.0, cwd + d[t])
            mx = np.maximum(mx, cwd)
        return mx
    elif mode == "wettest":
        # Aragao 2007 / JD2026 Eq. 2: start CWD=0 at wettest month (min E-P)
        mx = np.zeros(n)
        for i in range(n):
            k0 = int(np.argmin(diff[:, i]))
            cwd = 0.0
            mxi = 0.0
            for s in range(12):
                val = diff[(k0 + s) % 12, i]
                cwd = max(0.0, cwd + val)
                if cwd > mxi:
                    mxi = cwd
            mx[i] = mxi
        return mx
    elif mode == "periodic":
        # Exact steady-state periodic cycle (run 2 years)
        d = diff[HYDRO]
        cwd = np.zeros(n)
        mx = np.zeros(n)
        for rep in range(2):
            for t in range(12):
                cwd = np.maximum(0.0, cwd + d[t])
                if rep == 1:
                    mx = np.maximum(mx, cwd)
        return mx
    raise ValueError(mode)


def spectral_radius(A, niter=120):
    v = np.ones(A.shape[1], dtype=np.float64)
    v /= np.linalg.norm(v)
    lam = 0.0
    for _ in range(niter):
        w = A @ v
        n = np.linalg.norm(w)
        if n == 0.0:
            return 0.0
        lam = n
        v = w / n
    return float(lam)


def solve_recycling(R_m, dP_ext, beta_E, n_terms=None):
    """Solve dP_tot = (I - R_m @ diag(beta_E))^{-1} @ dP_ext (or truncated Neumann).
    R_m: (12, N, N) depth-flux matrix [target, source] such that dP_rec = R_m @ dE.
    dP_ext: (12, N) mm/mo.
    beta_E: scalar or (12, N) array.
    """
    n = dP_ext.shape[1]
    I = np.eye(n)
    out = np.zeros_like(dP_ext)
    for m in range(12):
        b = beta_E[m] if np.ndim(beta_E) == 2 else np.full(n, float(beta_E))
        Q = R_m[m] * b[None, :]
        if n_terms is None:
            out[m] = np.linalg.solve(I - Q, dP_ext[m])
        else:
            term = dP_ext[m].copy()
            s = term.copy()
            for _ in range(n_terms):
                term = Q @ term
                s += term
            out[m] = s
    return out


def two_region_summary(M_m, E_m, P_m, area, lat, div_lat):
    """Compute volume-weighted directional recycling fractions for N (lat>=div) and S (lat<div)."""
    S = lat < div_lat
    N = lat >= div_lat
    out = {}
    for sname, midx in [("ANN", list(range(12))), ("MJJAS", [4, 5, 6, 7, 8]),
                         ("JAS", [6, 7, 8]), ("DJF", [11, 0, 1]), ("NDJFM", [10, 11, 0, 1, 2])]:
        Ms = M_m[midx].sum(axis=0)  # [target, source]
        Es = E_m[midx].sum(axis=0)
        Ps = P_m[midx].sum(axis=0)
        aN, aS = area[N], area[S]
        VN_E = float((Es[N] * aN).sum())
        VS_E = float((Es[S] * aS).sum())
        VN_P = float((Ps[N] * aN).sum())
        VS_P = float((Ps[S] * aS).sum())
        # Target-area weighted volume flux (note: check M_m volume consistency)
        f_NN = float((Ms[np.ix_(N, N)] * aN[:, None]).sum())
        f_NS = float((Ms[np.ix_(S, N)] * aS[:, None]).sum())
        f_SN = float((Ms[np.ix_(N, S)] * aN[:, None]).sum())
        f_SS = float((Ms[np.ix_(S, S)] * aS[:, None]).sum())
        r_NN, r_NS = f_NN / VN_E, f_NS / VN_E
        r_SN, r_SS = f_SN / VS_E, f_SS / VS_E
        out[sname] = {
            "r_NN": r_NN, "r_NS": r_NS, "r_SN": r_SN, "r_SS": r_SS,
            "e_N": r_NN + r_NS, "e_S": r_SS + r_SN,
            "imp_SN_over_PN": f_SN / VN_P,
            "imp_NS_over_PS": f_NS / VS_P,
            "imp_NN_over_PN": f_NN / VN_P,
            "imp_SS_over_PS": f_SS / VS_P,
            "area_frac_N": float(aN.sum() / area.sum()),
            "area_frac_S": float(aS.sum() / area.sum()),
            "P_N_mm": float(VN_P / aN.sum()), "P_S_mm": float(VS_P / aS.sum()),
            "E_N_mm": float(VN_E / aN.sum()), "E_S_mm": float(VS_E / aS.sum()),
        }
    return out


def analytical_thresholds(r, beta_N, beta_S):
    """Exact 2-region Neumann criterion for Q = [[r_NN*bN, r_SN*bS],[r_NS*bN, r_SS*bS]]."""
    qNN, qNS = r["r_NN"] * beta_N, r["r_NS"] * beta_N
    qSN, qSS = r["r_SN"] * beta_S, r["r_SS"] * beta_S
    det = (1.0 - qNN) * (1.0 - qSS) - qNS * qSN
    ratio_offset_N = (1.0 - qSS) / max(qSN, 1e-12) if qSN > 0 else float("inf")
    ratio_basin_zero = (1.0 - qSS + qNS) / max(1.0 - qNN + qSN, 1e-12)
    # Also recycling-amplification factor of a unit N-drying and S-wetting on basin sum
    amp_N = (1.0 - qSS + qNS) / det
    amp_S = (1.0 - qNN + qSN) / det
    return {
        "det": float(det),
        "dVS_over_dVN_to_offset_N": float(ratio_offset_N),
        "dVS_over_dVN_for_zero_basin_dP": float(ratio_basin_zero),
        "basin_amp_per_unit_N": float(amp_N),
        "basin_amp_per_unit_S": float(amp_S),
        "recycling_helps_basin": bool(amp_S > amp_N),
    }


def budyko_beta(P_m, E_m, PET_m=None, omega=2.6):
    """Exact derivative dE/dP of Fu (1981) Budyko curve at fixed PET:
        E = P + PET - (P^w + PET^w)^(1/w)
        dE/dP = 1 - (1 + (PET/P)^w)^(1/w - 1)
    Note: approaches 0 as phi=PET/P -> 0 (energy-limited) and 1 as phi -> inf (water-limited).
    If PET_m is None, use local baseline PET = max(110, 1.15 * max_m(E_m)).
    """
    if PET_m is None:
        pet_cell = np.maximum(110.0, 1.15 * E_m.max(axis=0))
        PET_m = np.broadcast_to(pet_cell[None, :], P_m.shape)
    phi = np.maximum(PET_m, 1e-6) / np.maximum(P_m, 1e-6)
    # Guard large phi to avoid overflow in phi**omega
    phi_c = np.minimum(phi, 1e3)
    dEdP = 1.0 - (1.0 + phi_c ** omega) ** (1.0 / omega - 1.0)
    return np.clip(dEdP, 0.0, 1.0)


def coarsen_matrix(R_m, P_m, E_m, area, lat, lon, block_deg):
    """Coarsen (12, N, N) R_m to block_deg x block_deg grid conserving total volume flux."""
    if block_deg is None:
        return R_m, P_m, E_m, area, lat, lon
    bx = np.floor((lon - lon.min()) / block_deg).astype(int)
    by = np.floor((lat - lat.min()) / block_deg).astype(int)
    keys = list(zip(by, bx))
    uniq = sorted(set(keys))
    gid = np.array([uniq.index(k) for k in keys])
    K = len(uniq)
    a_c = np.zeros(K)
    lat_c = np.zeros(K)
    lon_c = np.zeros(K)
    P_c = np.zeros((12, K))
    E_c = np.zeros((12, K))
    R_c = np.zeros((12, K, K))
    for k in range(K):
        idx = np.where(gid == k)[0]
        ak = area[idx]
        a_c[k] = ak.sum()
        lat_c[k] = (lat[idx] * ak).sum() / ak.sum()
        lon_c[k] = (lon[idx] * ak).sum() / ak.sum()
        P_c[:, k] = (P_m[:, idx] * ak[None, :]).sum(axis=1) / ak.sum()
        E_c[:, k] = (E_m[:, idx] * ak[None, :]).sum(axis=1) / ak.sum()
    for m in range(12):
        # Volume flux V_m[tgt, src] = R_m[tgt, src] * area[tgt] * E_m[src]
        V = R_m[m] * (area[:, None] * E_m[m, None, :])
        Vc = np.zeros((K, K))
        np.add.at(Vc, (gid[:, None], gid[None, :]), V)
        denom = a_c[:, None] * np.maximum(E_c[m, None, :], 1e-12)
        R_c[m] = Vc / denom
    return R_c, P_c, E_c, a_c, lat_c, lon_c


def main():
    d = np.load("submission/PC-005192/data/amazon_amoc_bundle.npz")
    lat = d["lat_w"]
    lon = d["lon_w"]
    area = np.cos(np.deg2rad(lat))
    w = area / area.sum()
    P_h = d["P_hydro"]
    E_h = d["E_hydro"]
    P_20 = d["P_2020"]
    E_20 = d["E_2020"]
    M_20 = d["M_2020"].astype(np.float64)
    R_20 = d["R_2020"].astype(np.float64)
    R_126 = d["R_126_90"].astype(np.float64)

    # Interpolate CESM1.0.5 onto 416 cells
    clat, clon = d["c_lat"], d["c_lon"]
    pts = np.column_stack([lat, lon])
    p0_c = RegularGridInterpolator((clat, clon), d["cesm_P_on"])(pts)
    p1_c = RegularGridInterpolator((clat, clon), d["cesm_P_off"])(pts)
    e0_c = RegularGridInterpolator((clat, clon), d["cesm_E_on"])(pts)
    e1_c = RegularGridInterpolator((clat, clon), d["cesm_E_off"])(pts)
    T0_c = RegularGridInterpolator((clat, clon), d["cesm_T_on"])(pts)
    T1_c = RegularGridInterpolator((clat, clon), d["cesm_T_off"])(pts)
    dp_c = p1_c - p0_c
    de_c = e1_c - e0_c
    dPsi_full = float(d["amoc_off"] - d["amoc_on"])  # -16.22 Sv

    # SE of CESM annual dP across 416 cells (from 50-yr sample std; spatial lower/upper bound)
    dp_std_on = RegularGridInterpolator((clat, clon), d["cesm_P_on_std"])(pts)
    dp_std_off = RegularGridInterpolator((clat, clon), d["cesm_P_off_std"])(pts)
    se_cell = np.sqrt(dp_std_on ** 2 / 50.0 + dp_std_off ** 2 / 50.0)

    # Verify spectral radius & mass retention
    rhos = [spectral_radius(R_20[m]) for m in range(12)]
    R_ann = M_20.sum(0) / np.maximum(E_20.sum(0)[None, :], 1e-9)
    rho_ann = spectral_radius(R_ann)

    # Check M_20 area conservation factor vs unit-area assumption
    colsum_raw = (M_20.sum(0) / np.maximum(E_20.sum(0)[None, :], 1e-9)).sum(axis=0)
    colsum_area = ((M_20.sum(0) * area[:, None]) / np.maximum((E_20.sum(0) * area)[None, :], 1e-9)).sum(axis=0)

    results = {
        "amoc_on_Sv": float(d["amoc_on"]),
        "amoc_off_Sv": float(d["amoc_off"]),
        "dPsi_full_Sv": dPsi_full,
        "wunderling_416": {
            "n_cells": int(len(lat)),
            "lat_range": [float(lat.min()), float(lat.max())],
            "lon_range": [float(lon.min()), float(lon.max())],
            "P_hydro_ann_mean": float(np.sum(w * P_h.sum(0))),
            "E_hydro_ann_mean": float(np.sum(w * E_h.sum(0))),
            "rho_monthly": rhos,
            "rho_annual": rho_ann,
            "colsum_raw_mean_max": [float(colsum_raw.mean()), float(colsum_raw.max())],
            "colsum_area_mean_max": [float(colsum_area.mean()), float(colsum_area.max())],
            "R20_vs_R126_corr": float(np.corrcoef(R_20.ravel(), R_126.ravel())[0, 1]),
        },
        "cesm_on_416": {
            "P0_mean": float(np.sum(w * p0_c)),
            "dP_mean": float(np.sum(w * dp_c)),
            "dP_rel_pct": float(100.0 * np.sum(w * dp_c) / np.sum(w * p0_c)),
            "dP_mean_cell_SE_avg": float(np.sum(w * se_cell)),
            "dE_mean": float(np.sum(w * de_c)),
            "dT_mean": float(np.sum(w * (T1_c - T0_c))),
            "area_drying_pct": float(100.0 * w[dp_c < 0].sum()),
            "area_wetting_pct": float(100.0 * w[dp_c > 0].sum()),
        },
    }

    # 1. Directional recycling budgets & analytical thresholds (Wunderling 416)
    dir_budgets = {}
    anal_thresh = {}
    for div in [-8.0, -5.0, 0.0]:
        key = f"div_{div:+.0f}"
        b = two_region_summary(M_20, E_20, P_20, area, lat, div)
        dir_budgets[key] = b
        anal_thresh[key] = {}
        for sname in ["ANN", "MJJAS", "DJF"]:
            anal_thresh[key][sname] = {
                "bN0.25_bS0.25": analytical_thresholds(b[sname], 0.25, 0.25),
                "bN0.50_bS0.50": analytical_thresholds(b[sname], 0.50, 0.50),
                "bN1.00_bS1.00": analytical_thresholds(b[sname], 1.00, 1.00),
                "bN0.20_bS0.80": analytical_thresholds(b[sname], 0.20, 0.80),
                "bN0.60_bS0.20": analytical_thresholds(b[sname], 0.60, 0.20),
            }
    results["directional_wunderling"] = dir_budgets
    results["analytical_thresholds_wunderling"] = anal_thresh

    # 2. CESM1.0.5 monthly forcing scenarios + Neumann linear response (416 cells)
    # Use proportional scaling onto P_hydro: dP_ext[m,i] = alpha * (dp_c[i]/p0_c[i]) * P_h[m,i]
    dp_rel = dp_c / np.maximum(p0_c, 1.0)
    dP_cesm_prop = dp_rel[None, :] * P_h  # (12, 416) full collapse

    # CESM1.0.5 Region 2 (index 1, Amazon [-8,2]N x [-70,-60]W) strictly positive
    # multiplicative monthly phase-shift anomaly preserving each cell's annual target P!
    r2_p_on = d["cesm_amz_mon_P_on"].mean(axis=1)   # (12,)
    r2_p_off = d["cesm_amz_mon_P_off"].mean(axis=1)
    r2_fac = r2_p_off / np.maximum(r2_p_on, 1.0)
    w_shift = np.clip((lat + 8.0) / 8.0, 0.0, 1.0)
    p_seas_raw = P_h * (r2_fac[:, None] ** w_shift[None, :])
    p_target_ann = np.maximum(P_h.sum(axis=0) + dP_cesm_prop.sum(axis=0), 0.0)
    p_seas = p_seas_raw * (p_target_ann[None, :] / np.maximum(p_seas_raw.sum(axis=0)[None, :], 1e-9))
    dP_cesm_seas = p_seas - P_h
    assert np.all(P_h + dP_cesm_seas >= -1e-12), "Multiplicative phase shift must be non-negative!"

    # Scenario S4: Hogner (2025) dry-season-anchored dipole (south of 5S, May-Sep = +4.8%/Sv)
    # Paired with CESM1.0.5 proportional northern drying (north of 5S) scaled to same dPsi!
    def make_hogner_dipole(dPsi_Sv, div_lat=-5.0, north_mode="cesm"):
        dP = np.zeros_like(P_h)
        S = lat < div_lat
        N = ~S
        # Hogner 2025: +4.8%/Sv of Southern AR dry-season (May-Sep, idx 4..8) P
        dP[4:9, S] = (0.048 * dPsi_Sv) * P_h[4:9, S]
        if north_mode == "cesm":
            frac = dPsi_Sv / abs(dPsi_full)
            dP[:, N] = frac * dP_cesm_prop[:, N]
        elif north_mode == "equal_vol":
            # Counterfactual: exact equal-and-opposite annual volume in N vs S
            vol_S = (dP[:, S].sum(0) * area[S]).sum()
            vol_N0 = (P_h[:, N].sum(0) * area[N]).sum()
            dP[:, N] = -(vol_S / vol_N0) * P_h[:, N]
        elif north_mode == "dry_season_only_equal":
            # Equal-and-opposite May-Sep volume in N vs S
            vol_S = (dP[4:9, S].sum(0) * area[S]).sum()
            vol_N0 = (P_h[4:9, N].sum(0) * area[N]).sum()
            dP[4:9, N] = -(vol_S / vol_N0) * P_h[4:9, N]
        return dP

    # Budyko cell-month beta_E (with analytical finite-difference unit check!)
    beta_budyko = budyko_beta(P_h, E_h, omega=2.6)
    _p_t, _pet_t, _w_t = np.array([[200.0, 30.0]]), np.array([[120.0, 120.0]]), 2.6
    _fd = ((_p_t + 1e-4 + _pet_t - ((_p_t + 1e-4) ** _w_t + _pet_t ** _w_t) ** (1.0 / _w_t)) -
           (_p_t + _pet_t - (_p_t ** _w_t + _pet_t ** _w_t) ** (1.0 / _w_t))) / 1e-4
    assert np.allclose(budyko_beta(_p_t, _pet_t, _pet_t, _w_t), _fd, atol=1e-6), "Budyko derivative mismatch!"
    assert beta_budyko[4:9, lat < -5].mean() > beta_budyko[[11, 0, 1]].mean(), "Dry season must be more water-limited than DJF!"
    print(f"Budyko beta_E (FD-checked): ANN mean={beta_budyko.mean():.3f}, MJJAS S={beta_budyko[4:9, lat<-5].mean():.3f}, MJJAS N={beta_budyko[4:9, lat>=-5].mean():.3f}, DJF={beta_budyko[[11,0,1]].mean():.3f}")

    scenarios = {
        "CESM_full_prop": dP_cesm_prop,
        "CESM_half_prop": 0.5 * dP_cesm_prop,
        "CESM_full_seas": dP_cesm_seas,
        "Hogner_8Sv_vs_CESM_N": make_hogner_dipole(8.0, -5.0, "cesm"),
        "Hogner_4Sv_vs_CESM_N": make_hogner_dipole(4.0, -5.0, "cesm"),
        "Hogner_8Sv_eqVol_ANN": make_hogner_dipole(8.0, -5.0, "equal_vol"),
        "Hogner_8Sv_eqVol_MJJAS": make_hogner_dipole(8.0, -5.0, "dry_season_only_equal"),
    }

    S5 = lat < -5.0
    N5 = ~S5
    mcwd_base_h = mcwd_calc(P_h, E_h, "hydro")
    mcwd_base_w = mcwd_calc(P_h, E_h, "wettest")
    mcwd_base_100 = mcwd_calc(P_h, np.full_like(E_h, 100.0), "hydro")

    scen_out = {}
    for sname, dP_ext in scenarios.items():
        scen_out[sname] = {}
        for bname, beta in [("off_0.0", 0.0), ("unif_0.2", 0.2), ("unif_0.5", 0.5),
                            ("unif_1.0", 1.0), ("budyko", beta_budyko)]:
            dP_tot = solve_recycling(R_20, dP_ext, beta)
            dP_rec = dP_tot - dP_ext
            # Isolate S->N and N->S first-order + full contributions
            dP_S_only = dP_ext.copy(); dP_S_only[:, N5] = 0.0
            dP_N_only = dP_ext.copy(); dP_N_only[:, S5] = 0.0
            rec_from_S = solve_recycling(R_20, dP_S_only, beta) - dP_S_only
            rec_from_N = solve_recycling(R_20, dP_N_only, beta) - dP_N_only

            wN = area[N5] / area[N5].sum()
            wS = area[S5] / area[S5].sum()
            dP_ann_tot = dP_tot.sum(0)
            dP_ann_ext = dP_ext.sum(0)
            # Note: compute E response for MCWD check (keep E=E_h fixed to isolate P water stress, plus report E_budyko)
            P_clipped = np.maximum(P_h + dP_tot, 0.0)
            clip_added = P_clipped - (P_h + dP_tot)
            n_neg_cm = int(((P_h + dP_tot) < 0.0).sum())
            mcwd_h = mcwd_calc(P_clipped, E_h, "hydro")
            mcwd_100 = mcwd_calc(P_clipped, np.full_like(E_h, 100.0), "hydro")
            # Offset ratio in N: how much of N's external drying is offset by S-exported moisture?
            ext_N_vol = float((dP_ann_ext[N5] * area[N5]).sum())
            SN_rec_vol = float((rec_from_S[:, N5].sum(0) * area[N5]).sum())
            NS_rec_vol = float((rec_from_N[:, S5].sum(0) * area[S5]).sum())
            ext_N_dry = float((dP_ext[4:9, N5].sum(0) * area[N5]).sum())
            SN_rec_dry = float((rec_from_S[4:9, N5].sum(0) * area[N5]).sum())
            scen_out[sname][bname] = {
                "basin_dP_ann": float(np.sum(w * dP_ann_tot)),
                "basin_dP_clipped_ann": float(np.sum(w * (P_clipped - P_h).sum(0))),
                "n_neg_cell_months": n_neg_cm,
                "clip_added_mm_yr": float(np.sum(w * clip_added.sum(0))),
                "basin_dP_ext_ann": float(np.sum(w * dP_ann_ext)),
                "basin_dP_rec_ann": float(np.sum(w * dP_rec.sum(0))),
                "N_dP_ann": float(np.sum(wN * dP_ann_tot[N5])),
                "S_dP_ann": float(np.sum(wS * dP_ann_tot[S5])),
                "N_dP_MJJAS": float(np.sum(wN * dP_tot[4:9, N5].sum(0))),
                "S_dP_MJJAS": float(np.sum(wS * dP_tot[4:9, S5].sum(0))),
                "SN_rec_N_mm_yr": float(SN_rec_vol / area[N5].sum()),
                "NS_rec_S_mm_yr": float(NS_rec_vol / area[S5].sum()),
                "SN_offset_of_N_ext_pct": float(-100.0 * SN_rec_vol / ext_N_vol) if ext_N_vol < 0 else None,
                "SN_offset_of_N_MJJAS_pct": float(-100.0 * SN_rec_dry / ext_N_dry) if ext_N_dry < 0 else None,
                "basin_dMCWD_hydro_mm": float(np.sum(w * (mcwd_h - mcwd_base_h))),
                "N_dMCWD_hydro_mm": float(np.sum(wN * (mcwd_h[N5] - mcwd_base_h[N5]))),
                "S_dMCWD_hydro_mm": float(np.sum(wS * (mcwd_h[S5] - mcwd_base_h[S5]))),
                "basin_dMCWD_E100_mm": float(np.sum(w * (mcwd_100 - mcwd_base_100))),
                "area_worse_MCWD_pct": float(100.0 * w[(mcwd_h - mcwd_base_h) > 5.0].sum()),
                "area_better_MCWD_pct": float(100.0 * w[(mcwd_h - mcwd_base_h) < -5.0].sum()),
            }
    results["scenarios_416"] = scen_out

    # 3. Neumann series convergence test (CESM_full_prop, beta=0.5 and beta=1.0)
    neumann_conv = {}
    for beta_val in [0.5, 1.0]:
        exact = solve_recycling(R_20, dP_cesm_prop, beta_val, n_terms=None)
        rows = []
        for k in [0, 1, 2, 4, 8, 16, 32]:
            approx = solve_recycling(R_20, dP_cesm_prop, beta_val, n_terms=k)
            rel = float(np.linalg.norm(approx - exact) / np.linalg.norm(exact))
            rows.append({"k": k, "rel_l2_err": rel, "basin_dP_ann": float(np.sum(w * approx.sum(0)))})
        neumann_conv[f"beta_{beta_val}"] = rows
    results["neumann_convergence"] = neumann_conv

    # 4. Limiting case checks
    dP_zero = solve_recycling(R_20, np.zeros_like(P_h), 0.5)
    dP_unif_ext = np.full_like(P_h, 10.0)
    dP_unif_off = solve_recycling(R_20, dP_unif_ext, 0.0)
    dP_unif_on = solve_recycling(R_20, dP_unif_ext, 0.5)
    results["limiting_cases"] = {
        "zero_amoc_max_abs_dP": float(np.max(np.abs(dP_zero))),
        "zero_beta_max_abs_diff": float(np.max(np.abs(dP_unif_off - dP_unif_ext))),
        "uniform_10mm_basin_mean_beta0.5": float(np.sum(w * dP_unif_on.sum(0))),
        "uniform_10mm_ext_ann": 120.0,
    }

    # 5. Spatial resolution convergence (coarsened Wunderling 416 -> 2deg -> 4deg)
    res_conv = []
    for blk in [None, 2.5, 5.0]:
        Rc, Pc, Ec, ac, latc, lonc = coarsen_matrix(R_20, P_h, E_h, area, lat, lon, blk)
        wc = ac / ac.sum()
        # Coarsen dP_cesm_prop consistently
        if blk is None:
            dPc = dP_cesm_prop
        else:
            bx = np.floor((lon - lon.min()) / blk).astype(int)
            by = np.floor((lat - lat.min()) / blk).astype(int)
            keys = list(zip(by, bx))
            uniq = sorted(set(keys))
            gid = np.array([uniq.index(k) for k in keys])
            dPc = np.zeros((12, len(uniq)))
            for k in range(len(uniq)):
                idx = np.where(gid == k)[0]
                dPc[:, k] = (dP_cesm_prop[:, idx] * area[None, idx]).sum(axis=1) / area[idx].sum()
        dPt = solve_recycling(Rc, dPc, 0.5)
        Sc = latc < -5.0; Nc = ~Sc
        Mc_sum = Rc * (ac[:, None] * Ec[:, None, :]) / ac[:, None]  # unused; compute directly
        dP_Sc = dPc.copy(); dP_Sc[:, Nc] = 0.0
        rec_S = solve_recycling(Rc, dP_Sc, 0.5) - dP_Sc
        extN = float((dPc[:, Nc].sum(0) * ac[Nc]).sum())
        snN = float((rec_S[:, Nc].sum(0) * ac[Nc]).sum())
        res_conv.append({
            "block_deg": "native(~1x1.25)" if blk is None else f"{blk}deg",
            "n_cells": int(len(latc)),
            "basin_dP_ann_beta0.5": float(np.sum(wc * dPt.sum(0))),
            "N_dP_ann_beta0.5": float((dPt[:, Nc].sum(0) * ac[Nc]).sum() / ac[Nc].sum()),
            "S_dP_ann_beta0.5": float((dPt[:, Sc].sum(0) * ac[Sc]).sum() / ac[Sc].sum()),
            "SN_offset_N_pct": float(-100.0 * snN / extN) if extN < 0 else None,
        })
    results["spatial_convergence_wunderling"] = res_conv

    # 6. Wind-shift diagnostic (CESM1.0.5 U850, V850 & ITCZ)
    itcz_lat = d["itcz_lat"]; itcz_lon = d["itcz_lon"]
    mlo = (itcz_lon >= -75.0) & (itcz_lon <= -50.0)
    it1 = d["itcz_on"][:, mlo].mean(axis=1)
    it2 = d["itcz_off"][:, mlo].mean(axis=1)
    itcz_c_on = float((itcz_lat * it1).sum() / it1.sum())
    itcz_c_off = float((itcz_lat * it2).sum() / it2.sum())
    u1_i = RegularGridInterpolator((clat, clon), d["cesm_U850_on"])(pts)
    u2_i = RegularGridInterpolator((clat, clon), d["cesm_U850_off"])(pts)
    v1_i = RegularGridInterpolator((clat, clon), d["cesm_V850_on"])(pts)
    v2_i = RegularGridInterpolator((clat, clon), d["cesm_V850_off"])(pts)
    # Estimate advection-angle change over valid (non-Andes) cells in N (-5..5N) and S (<-5S)
    def wind_stats(mask):
        vm = mask & np.isfinite(u1_i) & np.isfinite(u2_i) & np.isfinite(v1_i) & np.isfinite(v2_i)
        u0, u1 = float(u1_i[vm].mean()), float(u2_i[vm].mean())
        v0, v1 = float(v1_i[vm].mean()), float(v2_i[vm].mean())
        # Angle north of due-west: atan2(v, -u)
        ang0 = float(np.rad2deg(np.arctan2(v0, -u0)))
        ang1 = float(np.rad2deg(np.arctan2(v1, -u1)))
        return {"n_valid": int(vm.sum()), "U850_on": u0, "U850_off": u1, "V850_on": v0, "V850_off": v1,
                "angle_north_of_west_on_deg": ang0, "angle_north_of_west_off_deg": ang1, "dangle_deg": ang1 - ang0}
    results["wind_and_itcz_shift"] = {
        "itcz_centroid_on_deg": itcz_c_on,
        "itcz_centroid_off_deg": itcz_c_off,
        "itcz_shift_deg": itcz_c_off - itcz_c_on,
        "North_ge_m5": wind_stats(N5),
        "South_lt_m5": wind_stats(S5),
        "Eq_m5_to_p5": wind_stats(lat >= -5.0),
        "Basin_all": wind_stats(np.ones(len(lat), dtype=bool)),
    }

    # 7. Soil-moisture carry-over sensitivity check (full Neumann, aligned with Sec 3.3 table!):
    carry_out = []
    dP_raw0 = make_hogner_dipole(8.0, -5.0, "cesm")
    ext_N_ann = float((dP_raw0[:, N5].sum(0) * area[N5]).sum() / area[N5].sum())
    for tau_mo in [0.0, 1.0, 3.0]:
        if tau_mo == 0.0:
            dP_eff = dP_raw0.copy()
        else:
            wt = np.exp(-np.arange(12) / tau_mo); wt /= wt.sum()
            dP_eff = np.zeros_like(dP_raw0)
            for m in range(12):
                for lag in range(12):
                    dP_eff[m] += wt[lag] * dP_raw0[(m - lag) % 12]
        dP_S = dP_eff.copy(); dP_S[:, N5] = 0.0
        rec_S_full = solve_recycling(R_20, dP_S, 0.5) - dP_S
        rec_S_1st = np.array([R_20[m] @ (0.5 * dP_S[m]) for m in range(12)])
        sn_ann = float((rec_S_full[:, N5].sum(0) * area[N5]).sum() / area[N5].sum())
        sn_dry = float((rec_S_full[4:9, N5].sum(0) * area[N5]).sum() / area[N5].sum())
        sn_ann_1st = float((rec_S_1st[:, N5].sum(0) * area[N5]).sum() / area[N5].sum())
        carry_out.append({
            "tau_mo": tau_mo,
            "SN_rec_N_ann_mm_full_neumann": sn_ann,
            "SN_rec_N_MJJAS_mm_full_neumann": sn_dry,
            "offset_N_ann_pct_full_neumann": float(-100.0 * sn_ann / ext_N_ann),
            "offset_N_ann_pct_1st_order": float(-100.0 * sn_ann_1st / ext_N_ann),
        })
    results["soil_carryover_sensitivity_Hogner8Sv"] = carry_out

    # 7b. Budyko PET heuristic multiplier sensitivity (1.0x, 1.15x, 1.5x, 2.0x of max_m(E_m))
    bud_sens = []
    for mult in [1.0, 1.15, 1.5, 2.0]:
        pet_c = np.maximum(110.0, mult * E_h.max(axis=0))
        bb = budyko_beta(P_h, E_h, PET_m=np.broadcast_to(pet_c[None, :], P_h.shape), omega=2.6)
        dpt_s = solve_recycling(R_20, dP_cesm_seas, bb)
        dpt_eq = solve_recycling(R_20, scenarios["Hogner_8Sv_eqVol_ANN"], bb)
        Pc_s = np.maximum(P_h + dpt_s, 0.0)
        bud_sens.append({
            "pet_mult": mult,
            "beta_MJJAS_S": float(bb[4:9, S5].mean()),
            "beta_DJF_all": float(bb[[11, 0, 1]].mean()),
            "CESM_full_seas_basin_dP_ann": float(np.sum(w * dpt_s.sum(0))),
            "CESM_full_seas_basin_dP_clipped_ann": float(np.sum(w * (Pc_s - P_h).sum(0))),
            "CESM_full_seas_N_dMCWD": float(np.sum((area[N5] / area[N5].sum()) * (mcwd_calc(Pc_s, E_h, "hydro")[N5] - mcwd_base_h[N5]))),
            "Hogner_eqVol_ANN_basin_dP_ann": float(np.sum(w * dpt_eq.sum(0))),
        })
    results["budyko_pet_multiplier_sensitivity"] = bud_sens

    # 8. Cross-validation & NORTHERN EXTENSION (+5N..+9N) using UTrack ERA5 2008-2016!
    ut_path = "./.tmp/amazon-amoc/utrack_sa_1deg.npz"
    ut_saved = "submission/PC-005192/data/utrack_matched_416.npz"
    if os.path.exists(ut_path):
        ut = np.load(ut_path)
        R_ut = ut["R"].astype(np.float64)   # (12, 1295, 1295) fraction of src volume -> tgt
        ulat, ulon = ut["lat"], ut["lon"]
        uarea = np.cos(np.deg2rad(ulat))
        # (a) Match the 416 Wunderling cells by nearest neighbor and MASS-RECONCILE
        # (raw UTrack fp*E violates sum_j M_ij <= P_i in dry July/August; cap rows at 0.90*P_i and cols at E_j!)
        from scipy.spatial import cKDTree
        tree = cKDTree(np.column_stack([ulat, ulon]))
        _, nn = tree.query(np.column_stack([lat, lon]))
        R_ut_416_raw = np.zeros((12, len(lat), len(lat)))
        for m in range(12):
            fp_sub = R_ut[m][np.ix_(nn, nn)]
            R_ut_416_raw[m] = fp_sub * (area[None, :] / area[:, None])
        M_ut_416 = R_ut_416_raw * E_20[:, None, :]
        for m in range(12):
            rsum = M_ut_416[m].sum(axis=1)
            lim = 0.90 * np.maximum(P_20[m], 0.0)
            M_ut_416[m] *= np.where(rsum > lim, lim / np.maximum(rsum, 1e-12), 1.0)[:, None]
            csum = M_ut_416[m].sum(axis=0)
            M_ut_416[m] *= np.where(csum > E_20[m], E_20[m] / np.maximum(csum, 1e-12), 1.0)[None, :]
        R_ut_416 = M_ut_416 / np.maximum(E_20[:, None, :], 1e-9)
        dir_ut_416 = {}
        for div in [-8.0, -5.0, 0.0]:
            dir_ut_416[f"div_{div:+.0f}"] = two_region_summary(M_ut_416, E_20, P_20, area, lat, div)
        results["utrack_crossval_416"] = {
            "reconciled": "row-capped sum_j M_ij <= 0.90*P_20, col-capped sum_i M_ij <= E_20",
            "matrix_corr_ann": float(np.corrcoef(M_20.sum(0).ravel(), M_ut_416.sum(0).ravel())[0, 1]),
            "annual_flow_ratio_vs_W26": float(M_ut_416.sum() / M_20.sum()),
            "annual_mean_imp_over_P": float((M_ut_416.sum(0).sum(1) / P_20.sum(0)).mean()),
            "rho_monthly": [round(spectral_radius(R_ut_416[m]), 4) for m in range(12)],
            "directional": dir_ut_416,
            "CESM_full_prop_beta0.5_SN_offset_pct": None,
        }
        # Re-run CESM_full_prop with UTrack 416 matrix
        dPt_ut = solve_recycling(R_ut_416, dP_cesm_prop, 0.5)
        dPS_ut = dP_cesm_prop.copy(); dPS_ut[:, N5] = 0.0
        recS_ut = solve_recycling(R_ut_416, dPS_ut, 0.5) - dPS_ut
        extN_v = float((dP_cesm_prop[:, N5].sum(0) * area[N5]).sum())
        snN_v = float((recS_ut[:, N5].sum(0) * area[N5]).sum())
        results["utrack_crossval_416"]["CESM_full_prop_beta0.5_basin_dP_ann"] = float(np.sum(w * dPt_ut.sum(0)))
        results["utrack_crossval_416"]["CESM_full_prop_beta0.5_SN_offset_pct"] = float(-100.0 * snN_v / extN_v)
        results["utrack_crossval_416"]["CESM_full_prop_beta0.5_N_dP_ann"] = float((dPt_ut[:, N5].sum(0) * area[N5]).sum() / area[N5].sum())
        results["utrack_crossval_416"]["CESM_full_prop_beta0.5_S_dP_ann"] = float((dPt_ut[:, S5].sum(0) * area[S5]).sum() / area[S5].sum())

        # (b) Extended Greater Amazon + Guiana Shield domain [-20, +10] x [-78, -50], land cells approximated by CESM E_on > 300 & P_on > 500
        # Wait: use exact mask of tropical South America land (exclude Atlantic/Pacific using simple coastline + CESM ocean)
        pts_u = np.column_stack([ulat, ulon])
        p0_u = RegularGridInterpolator((clat, clon), d["cesm_P_on"], bounds_error=False, fill_value=np.nan)(pts_u)
        p1_u = RegularGridInterpolator((clat, clon), d["cesm_P_off"], bounds_error=False, fill_value=np.nan)(pts_u)
        e0_u = RegularGridInterpolator((clat, clon), d["cesm_E_on"], bounds_error=False, fill_value=np.nan)(pts_u)
        # Keep box [-20, +10] x [-78, -50] and mask rough NE Atlantic ocean (lat > 5 & lon > -54, lat > 7 & lon > -58, lat > 2 & lon > -50, lat < -16 & lon < -70 Pacific, lat > -5 & lon < -81)
        # Better: use shapely/matplotlib or simple polygon for South American northern/eastern coast from cartopy? No cartopy; use exact lon/lat box cuts AND report explicitly as rectangular Greater Amazon + Guiana Shield sensitivity!
        ext_mask = (ulat >= -20.0) & (ulat <= 9.0) & (ulon >= -77.0) & (ulon <= -50.0) & np.isfinite(p0_u)
        # Exclude NE Atlantic corner roughly north of Guiana/Brazil coast:
        ne_ocean = ((ulat > 1.0) & (ulon > -50.5)) | ((ulat > 3.5) & (ulon > -52.5)) | ((ulat > 5.5) & (ulon > -55.0)) | ((ulat > 7.0) & (ulon > -58.5)) | ((ulat > 8.5) & (ulon > -61.0))
        ext_mask = ext_mask & (~ne_ocean)
        ei = np.where(ext_mask)[0]
        elat, elon, earea = ulat[ei], ulon[ei], uarea[ei]
        ew = earea / earea.sum()
        dp_u = p1_u[ei] - p0_u[ei]
        p0_s = p0_u[ei]
        # Annual effective UTrack matrix on extended domain (weighted by uniform E or CESM E_on!)
        e_wt = np.maximum(e0_u[ei], 100.0)
        R_ext_m = np.zeros((12, len(ei), len(ei)))
        for m in range(12):
            R_ext_m[m] = R_ut[m][np.ix_(ei, ei)] * (earea[None, :] / earea[:, None])
        R_ext_ann_raw = R_ext_m.mean(axis=0)
        # Mass-reconcile annual extended-domain flows: sum_j M_ij <= 0.90*P0_i and sum_i M_ij <= E0_j
        M_ext_a = R_ext_ann_raw * e_wt[None, :]
        lim_ea = 0.90 * np.maximum(p0_s, 0.0)
        M_ext_a *= np.where(M_ext_a.sum(axis=1) > lim_ea, lim_ea / np.maximum(M_ext_a.sum(axis=1), 1e-12), 1.0)[:, None]
        M_ext_a *= np.where(M_ext_a.sum(axis=0) > e_wt, e_wt / np.maximum(M_ext_a.sum(axis=0), 1e-12), 1.0)[None, :]
        R_ext_ann = M_ext_a / np.maximum(e_wt[None, :], 1e-9)
        # Also test MJJAS (May-Sep) average R_ext
        R_ext_dry = R_ext_m[4:9].mean(axis=0)
        ext_res = {"n_cells": int(len(ei)), "lat_range": [float(elat.min()), float(elat.max())],
                   "lon_range": [float(elon.min()), float(elon.max())],
                   "CESM_P0_mean": float(np.sum(ew * p0_s)),
                   "CESM_dP_ext_mean": float(np.sum(ew * dp_u)),
                   "CESM_dP_ext_pct": float(100.0 * np.sum(ew * dp_u) / np.sum(ew * p0_s)),
                   "area_drying_pct": float(100.0 * ew[dp_u < 0].sum()),
                   "area_wetting_pct": float(100.0 * ew[dp_u > 0].sum())}
        # Solve (I - beta R_ext_ann)^{-1} dp_u
        for bval in [0.0, 0.2, 0.5, 1.0]:
            I_e = np.eye(len(ei))
            dpt = np.linalg.solve(I_e - bval * R_ext_ann, dp_u)
            Se = elat < -5.0; Ne = ~Se
            dpS = np.where(Se, dp_u, 0.0)
            recS = np.linalg.solve(I_e - bval * R_ext_ann, dpS) - dpS
            extN_e = float((dp_u[Ne] * earea[Ne]).sum())
            snN_e = float((recS[Ne] * earea[Ne]).sum())
            ext_res[f"beta_{bval}"] = {
                "basin_dP_ann": float(np.sum(ew * dpt)),
                "basin_dP_pct": float(100.0 * np.sum(ew * dpt) / np.sum(ew * p0_s)),
                "N_dP_ann": float((dpt[Ne] * earea[Ne]).sum() / earea[Ne].sum()),
                "S_dP_ann": float((dpt[Se] * earea[Se]).sum() / earea[Se].sum()),
                "SN_offset_of_N_ext_pct": float(-100.0 * snN_e / extN_e),
            }
        # Also directional S->N, N->S for div=-5S and div=0deg on extended domain (using CESM annual E_on weights)
        Se5 = elat < -5.0; Ne5 = ~Se5
        def ext_dir(Rm, maskN, maskS):
            aN, aS = earea[maskN], earea[maskS]
            VN_E = float((e_wt[maskN] * aN).sum()); VS_E = float((e_wt[maskS] * aS).sum())
            f_NN = float((Rm[np.ix_(maskN, maskN)] * aN[:, None] * e_wt[maskN][None, :]).sum())
            f_NS = float((Rm[np.ix_(maskS, maskN)] * aS[:, None] * e_wt[maskN][None, :]).sum())
            f_SN = float((Rm[np.ix_(maskN, maskS)] * aN[:, None] * e_wt[maskS][None, :]).sum())
            f_SS = float((Rm[np.ix_(maskS, maskS)] * aS[:, None] * e_wt[maskS][None, :]).sum())
            return {"r_NN": f_NN/VN_E, "r_NS": f_NS/VN_E, "r_SN": f_SN/VS_E, "r_SS": f_SS/VS_E,
                    "e_N": (f_NN+f_NS)/VN_E, "e_S": (f_SS+f_SN)/VS_E}
        ext_res["dir_div_m5_ANN"] = ext_dir(R_ext_ann, Ne5, Se5)
        ext_res["dir_div_m5_MJJAS"] = ext_dir(R_ext_dry, Ne5, Se5)
        ext_res["dir_div_m5_DJF"] = ext_dir(R_ext_m[[11, 0, 1]].mean(0), Ne5, Se5)
        # Northern-boundary latitude cutoff sweep (+5N to +9N)
        lat_sweep = []
        for mlat in [5.0, 6.0, 7.0, 8.0, 9.0]:
            idx = np.where(elat <= mlat)[0]
            a_ = earea[idx]; w_ = a_ / a_.sum()
            Rm_ = R_ext_ann[np.ix_(idx, idx)]
            dp_ = dp_u[idx]; p0_ = p0_s[idx]
            dpt02 = np.linalg.solve(np.eye(len(idx)) - 0.2 * Rm_, dp_)
            dpt05 = np.linalg.solve(np.eye(len(idx)) - 0.5 * Rm_, dp_)
            dpt10 = np.linalg.solve(np.eye(len(idx)) - 1.0 * Rm_, dp_)
            lat_sweep.append({
                "max_lat_N": mlat, "n_cells": int(len(idx)),
                "dP_ext_mm": float(np.sum(w_ * dp_)),
                "dP_ext_pct": float(100.0 * np.sum(w_ * dp_) / np.sum(w_ * p0_)),
                "dP_b0.2_mm": float(np.sum(w_ * dpt02)),
                "dP_b0.5_mm": float(np.sum(w_ * dpt05)),
                "dP_b1.0_mm": float(np.sum(w_ * dpt10)),
            })
        ext_res["northern_lat_cutoff_sweep"] = lat_sweep
        ext_res["colsum_mean_max"] = [float(((R_ext_ann * earea[:, None]).sum(0) / earea).mean()),
                                      float(((R_ext_ann * earea[:, None]).sum(0) / earea).max())]
        ext_res["spectral_radius_ann"] = spectral_radius(R_ext_ann)
        results["utrack_extended_greater_amazon"] = ext_res
        # Save compact sub-domain bundle for scripts 02/03!
        np.savez_compressed(
            "submission/PC-005192/data/utrack_matched_416.npz",
            R_ut_416=R_ut_416.astype(np.float32),
            ext_lat=elat, ext_lon=elon, ext_area=earea,
            ext_P0_cesm=p0_s, ext_P1_cesm=p1_u[ei], ext_E0_cesm=e0_u[ei],
            ext_R_m=R_ext_m.astype(np.float32),
        )
        print("Saved UTrack cross-val & extended domain bundle!")

    elif os.path.exists(ut_saved):
        uts = np.load(ut_saved)
        R_ut_416 = uts["R_ut_416"].astype(np.float64)
        M_ut_416 = R_ut_416 * E_20[:, None, :]
        elat = uts["ext_lat"]; elon = uts["ext_lon"]; earea = uts["ext_area"]
        p0_s = uts["ext_P0_cesm"]; p1_s = uts["ext_P1_cesm"]; e0_s = uts["ext_E0_cesm"]
        R_ext_m = uts["ext_R_m"].astype(np.float64)
        dir_ut_416 = {f"div_{div:+.0f}": two_region_summary(M_ut_416, E_20, P_20, area, lat, div) for div in [-8.0, -5.0, 0.0]}
        results["utrack_crossval_416"] = {
            "reconciled": "row-capped sum_j M_ij <= 0.90*P_20, col-capped sum_i M_ij <= E_20",
            "matrix_corr_ann": float(np.corrcoef(M_20.sum(0).ravel(), M_ut_416.sum(0).ravel())[0, 1]),
            "annual_flow_ratio_vs_W26": float(M_ut_416.sum() / M_20.sum()),
            "annual_mean_imp_over_P": float((M_ut_416.sum(0).sum(1) / P_20.sum(0)).mean()),
            "rho_monthly": [round(spectral_radius(R_ut_416[m]), 4) for m in range(12)],
            "directional": dir_ut_416,
            "CESM_full_prop_beta0.5_SN_offset_pct": None,
        }
        dPt_ut = solve_recycling(R_ut_416, dP_cesm_prop, 0.5)
        dPS_ut = dP_cesm_prop.copy(); dPS_ut[:, N5] = 0.0
        recS_ut = solve_recycling(R_ut_416, dPS_ut, 0.5) - dPS_ut
        extN_v = float((dP_cesm_prop[:, N5].sum(0) * area[N5]).sum())
        snN_v = float((recS_ut[:, N5].sum(0) * area[N5]).sum())
        results["utrack_crossval_416"]["CESM_full_prop_beta0.5_basin_dP_ann"] = float(np.sum(w * dPt_ut.sum(0)))
        results["utrack_crossval_416"]["CESM_full_prop_beta0.5_SN_offset_pct"] = float(-100.0 * snN_v / extN_v)
        results["utrack_crossval_416"]["CESM_full_prop_beta0.5_N_dP_ann"] = float((dPt_ut[:, N5].sum(0) * area[N5]).sum() / area[N5].sum())
        results["utrack_crossval_416"]["CESM_full_prop_beta0.5_S_dP_ann"] = float((dPt_ut[:, S5].sum(0) * area[S5]).sum() / area[S5].sum())
        ew = earea / earea.sum(); dp_u = p1_s - p0_s; e_wt = np.maximum(e0_s, 100.0)
        M_ext_a = R_ext_m.mean(axis=0) * e_wt[None, :]
        lim_ea = 0.90 * np.maximum(p0_s, 0.0)
        M_ext_a *= np.where(M_ext_a.sum(axis=1) > lim_ea, lim_ea / np.maximum(M_ext_a.sum(axis=1), 1e-12), 1.0)[:, None]
        M_ext_a *= np.where(M_ext_a.sum(axis=0) > e_wt, e_wt / np.maximum(M_ext_a.sum(axis=0), 1e-12), 1.0)[None, :]
        R_ext_ann = M_ext_a / np.maximum(e_wt[None, :], 1e-9)
        ext_res = {"n_cells": int(len(elat)), "lat_range": [float(elat.min()), float(elat.max())],
                   "lon_range": [float(elon.min()), float(elon.max())],
                   "CESM_P0_mean": float(np.sum(ew * p0_s)), "CESM_dP_ext_mean": float(np.sum(ew * dp_u)),
                   "CESM_dP_ext_pct": float(100.0 * np.sum(ew * dp_u) / np.sum(ew * p0_s)),
                   "area_drying_pct": float(100.0 * ew[dp_u < 0].sum()), "area_wetting_pct": float(100.0 * ew[dp_u > 0].sum())}
        Se5 = elat < -5.0; Ne5 = ~Se5
        for bval in [0.0, 0.2, 0.5, 1.0]:
            I_e = np.eye(len(elat)); dpt = np.linalg.solve(I_e - bval * R_ext_ann, dp_u)
            dpS = np.where(Se5, dp_u, 0.0); recS = np.linalg.solve(I_e - bval * R_ext_ann, dpS) - dpS
            ext_res[f"beta_{bval}"] = {
                "basin_dP_ann": float(np.sum(ew * dpt)),
                "basin_dP_pct": float(100.0 * np.sum(ew * dpt) / np.sum(ew * p0_s)),
                "N_dP_ann": float((dpt[Ne5] * earea[Ne5]).sum() / earea[Ne5].sum()),
                "S_dP_ann": float((dpt[Se5] * earea[Se5]).sum() / earea[Se5].sum()),
                "SN_offset_of_N_ext_pct": float(-100.0 * (recS[Ne5] * earea[Ne5]).sum() / (dp_u[Ne5] * earea[Ne5]).sum()),
            }
        def _ext_dir(Rm, maskN, maskS):
            aN, aS = earea[maskN], earea[maskS]
            VN_E = float((e_wt[maskN] * aN).sum()); VS_E = float((e_wt[maskS] * aS).sum())
            f_NN = float((Rm[np.ix_(maskN, maskN)] * aN[:, None] * e_wt[maskN][None, :]).sum())
            f_NS = float((Rm[np.ix_(maskS, maskN)] * aS[:, None] * e_wt[maskN][None, :]).sum())
            f_SN = float((Rm[np.ix_(maskN, maskS)] * aN[:, None] * e_wt[maskS][None, :]).sum())
            f_SS = float((Rm[np.ix_(maskS, maskS)] * aS[:, None] * e_wt[maskS][None, :]).sum())
            return {"r_NN": f_NN/VN_E, "r_NS": f_NS/VN_E, "r_SN": f_SN/VS_E, "r_SS": f_SS/VS_E,
                    "e_N": (f_NN+f_NS)/VN_E, "e_S": (f_SS+f_SN)/VS_E}
        ext_res["dir_div_m5_ANN"] = _ext_dir(R_ext_ann, Ne5, Se5)
        ext_res["dir_div_m5_MJJAS"] = _ext_dir(R_ext_m[4:9].mean(axis=0), Ne5, Se5)
        ext_res["dir_div_m5_DJF"] = _ext_dir(R_ext_m[[11, 0, 1]].mean(0), Ne5, Se5)
        ext_res["northern_lat_cutoff_sweep"] = [
            {"max_lat_N": mlat, "n_cells": int(len(np.where(elat <= mlat)[0])),
             "dP_ext_mm": float(np.sum((earea[elat<=mlat]/earea[elat<=mlat].sum()) * dp_u[elat<=mlat])),
             "dP_ext_pct": float(100.0 * np.sum((earea[elat<=mlat]/earea[elat<=mlat].sum()) * dp_u[elat<=mlat]) / np.sum((earea[elat<=mlat]/earea[elat<=mlat].sum()) * p0_s[elat<=mlat])),
             "dP_b0.2_mm": float(np.sum((earea[elat<=mlat]/earea[elat<=mlat].sum()) * np.linalg.solve(np.eye((elat<=mlat).sum()) - 0.2 * R_ext_ann[np.ix_(elat<=mlat, elat<=mlat)], dp_u[elat<=mlat]))),
             "dP_b0.5_mm": float(np.sum((earea[elat<=mlat]/earea[elat<=mlat].sum()) * np.linalg.solve(np.eye((elat<=mlat).sum()) - 0.5 * R_ext_ann[np.ix_(elat<=mlat, elat<=mlat)], dp_u[elat<=mlat]))),
             "dP_b1.0_mm": float(np.sum((earea[elat<=mlat]/earea[elat<=mlat].sum()) * np.linalg.solve(np.eye((elat<=mlat).sum()) - 1.0 * R_ext_ann[np.ix_(elat<=mlat, elat<=mlat)], dp_u[elat<=mlat])))}
            for mlat in [5.0, 6.0, 7.0, 8.0, 9.0]
        ]
        ext_res["colsum_mean_max"] = [float(((R_ext_ann * earea[:, None]).sum(0) / earea).mean()),
                                      float(((R_ext_ann * earea[:, None]).sum(0) / earea).max())]
        ext_res["spectral_radius_ann"] = spectral_radius(R_ext_ann)
        results["utrack_extended_greater_amazon"] = ext_res
        print("Loaded pre-built UTrack bundle from", ut_saved)

    # Write JSON
    out_json = os.path.join(OUT_DIR, "part1_moisture_recycling.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Wrote {out_json}")

    # Print crisp headline summary
    print("\n=== HEADLINE SUMMARY (Part 1) ===")
    for div in ["div_-8", "div_-5", "div_+0"]:
        b = results["directional_wunderling"][div]
        for s in ["ANN", "MJJAS", "DJF"]:
            bs = b[s]
            t = results["analytical_thresholds_wunderling"][div][s]["bN0.50_bS0.50"]
            print(f"{div} {s:5s}: S->N={100*bs['r_SN']:5.2f}% N->S={100*bs['r_NS']:5.2f}% | e_N={bs['e_N']:.3f} e_S={bs['e_S']:.3f} | "
                  f"dVS/dVN(offset N)={t['dVS_over_dVN_to_offset_N']:5.1f} | dVS/dVN(basin=0)={t['dVS_over_dVN_for_zero_basin_dP']:.3f}")
    print("\n--- Scenarios (416 cells, div=-5S) ---")
    for sn, sd in results["scenarios_416"].items():
        for bn in ["off_0.0", "unif_0.2", "unif_0.5", "unif_1.0", "budyko"]:
            r = sd[bn]
            print(f"{sn:24s} {bn:8s}: basin={r['basin_dP_ann']:+6.1f} (ext={r['basin_dP_ext_ann']:+6.1f}) | "
                  f"N={r['N_dP_ann']:+6.1f} S={r['S_dP_ann']:+6.1f} | SN->N={r['SN_rec_N_mm_yr']:+5.1f} ({r['SN_offset_of_N_ext_pct']}%) | "
                  f"dMCWD_bas={r['basin_dMCWD_hydro_mm']:+5.1f} N={r['N_dMCWD_hydro_mm']:+5.1f} S={r['S_dMCWD_hydro_mm']:+5.1f}")
    if "utrack_extended_greater_amazon" in results:
        e = results["utrack_extended_greater_amazon"]
        print(f"\n--- Extended Greater Amazon (UTrack, n={e['n_cells']}, lat={e['lat_range']}) ---")
        print(f"CESM P0={e['CESM_P0_mean']:.0f}, dP_ext={e['CESM_dP_ext_mean']:+.1f} mm/yr ({e['CESM_dP_ext_pct']:+.2f}%)")
        for bval in [0.0, 0.2, 0.5, 1.0]:
            eb = e[f"beta_{bval}"]
            print(f"  beta={bval}: basin={eb['basin_dP_ann']:+.1f} ({eb['basin_dP_pct']:+.2f}%), N={eb['N_dP_ann']:+.1f}, S={eb['S_dP_ann']:+.1f}, SN_offset={eb['SN_offset_of_N_ext_pct']:.2f}%")


if __name__ == "__main__":
    main()
