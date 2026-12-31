#!/usr/bin/env python3
"""Part 1: Exact directional moisture-recycling budget, coupled-GCM (CESM1.0.5)
recycling decomposition WITHOUT double counting ET, non-double-counted
deconvolved ET-elasticity sensitivity, analytical two-region Neumann theory for
exogenous dipoles, Högner-anchored dry-season (May-Sep) vs annual S->N offsets
(both direct total-P and exogenous-forcing Neumann), wind-shift diagnostic, and
Wunderling (416-cell) vs UTrack (ERA5 2008-2016) cross-validation including a
CRU TS v4.08 bias-corrected Greater Amazon + Guiana Shield (+5N to +9N) sweep.
"""
import json
import os
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(OUT_DIR, exist_ok=True)
HYDRO = np.array([9, 10, 11, 0, 1, 2, 3, 4, 5, 6, 7, 8])  # Oct..Sep (Wunderling 2026)


def mcwd_calc(P_m, E_m, mode="hydro"):
    """Compute MCWD positive deficit D = -min(CWD) >= 0 for shape (12, N) monthly P, E."""
    diff = E_m - P_m
    n = P_m.shape[1]
    if mode == "hydro":
        d = diff[HYDRO]
        cwd = np.zeros(n)
        mx = np.zeros(n)
        for t in range(12):
            cwd = np.where(d[t] < 0.0, 0.0, cwd + d[t])
            mx = np.maximum(mx, cwd)
        return mx
    elif mode == "wettest":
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
    """Solve dP_tot = (I - R_m @ diag(beta_E))^{-1} @ dP_ext for EXOGENOUS forcing dP_ext.
    Must NOT be applied directly to already-coupled GCM precipitation anomalies without
    first deconvolving the GCM's own recycled rainfall (dP_ext = dP_GCM - R @ dE_GCM).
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
        Ms = M_m[midx].sum(axis=0)
        Es = E_m[midx].sum(axis=0)
        Ps = P_m[midx].sum(axis=0)
        aN, aS = area[N], area[S]
        VN_E = float((Es[N] * aN).sum())
        VS_E = float((Es[S] * aS).sum())
        VN_P = float((Ps[N] * aN).sum())
        VS_P = float((Ps[S] * aS).sum())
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
    """Exact 2-region criteria:
    (1) Exogenous forcing (I - Q)^{-1} d_ext: offset N requires dVS/|dVN| >= (1-qSS)/qSN;
    (2) Observed/coupled total dipole (single-step R dE): offset N requires dVS/|dVN| >= 1/qSN.
    """
    qNN, qNS = r["r_NN"] * beta_N, r["r_NS"] * beta_N
    qSN, qSS = r["r_SN"] * beta_S, r["r_SS"] * beta_S
    det = (1.0 - qNN) * (1.0 - qSS) - qNS * qSN
    ratio_offset_N_exog = (1.0 - qSS) / max(qSN, 1e-12) if qSN > 0 else float("inf")
    ratio_offset_N_direct = 1.0 / max(qSN, 1e-12) if qSN > 0 else float("inf")
    ratio_basin_zero = (1.0 - qSS + qNS) / max(1.0 - qNN + qSN, 1e-12)
    amp_N = (1.0 - qSS + qNS) / det
    amp_S = (1.0 - qNN + qSN) / det
    return {
        "det": float(det),
        "dVS_over_dVN_to_offset_N_exog": float(ratio_offset_N_exog),
        "dVS_over_dVN_to_offset_N_direct_totalP": float(ratio_offset_N_direct),
        "dVS_over_dVN_for_zero_basin_dP": float(ratio_basin_zero),
        "basin_amp_per_unit_N": float(amp_N),
        "basin_amp_per_unit_S": float(amp_S),
        "recycling_helps_basin": bool(amp_S > amp_N),
    }


def budyko_beta(P_m, E_m, PET_m=None, omega=2.6):
    """Exact derivative dE/dP of Fu (1981) Budyko curve at fixed PET."""
    if PET_m is None:
        pet_cell = np.maximum(110.0, 1.15 * E_m.max(axis=0))
        PET_m = np.broadcast_to(pet_cell[None, :], P_m.shape)
    phi = np.maximum(PET_m, 1e-6) / np.maximum(P_m, 1e-6)
    phi_c = np.minimum(phi, 1e3)
    dEdP = 1.0 - (1.0 + phi_c ** omega) ** (1.0 / omega - 1.0)
    return np.clip(dEdP, 0.0, 1.0)


def build_forcing_scenarios(d):
    """Shared forcing constructor across Parts 1, 2, and 3 for exact consistency.
    All CESM1.0.5 anomalies are ALREADY coupled land-atmosphere outputs (including
    CLM4's hydrological ET response dE_CESM) and must NOT be passed through a
    second hydrological (I - R beta)^{-1} step.
    """
    lat = d["lat_w"]
    lon = d["lon_w"]
    area = np.cos(np.deg2rad(lat))
    P_h = d["P_hydro"]
    dPsi_full = float(d["amoc_off"] - d["amoc_on"])
    pts = np.column_stack([lat, lon])

    clat, clon = d["c_lat"], d["c_lon"]
    p0_c = RegularGridInterpolator((clat, clon), d["cesm_P_on"])(pts)
    p1_c = RegularGridInterpolator((clat, clon), d["cesm_P_off"])(pts)
    e0_c = RegularGridInterpolator((clat, clon), d["cesm_E_on"])(pts)
    e1_c = RegularGridInterpolator((clat, clon), d["cesm_E_off"])(pts)
    dp_c = p1_c - p0_c
    de_c = e1_c - e0_c
    dp_rel = dp_c / np.maximum(p0_c, 1.0)
    dP_cesm_prop = dp_rel[None, :] * P_h
    p_target_ann = np.maximum(P_h.sum(axis=0) + dP_cesm_prop.sum(axis=0), 0.0)

    mlat, mlon = d["cesm_mon_lat"], d["cesm_mon_lon"]
    c_on_50 = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_on_50"][m])(pts) for m in range(12)])
    c_off_50 = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_off_50"][m])(pts) for m in range(12)])
    c_on_100 = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_on_100"][m])(pts) for m in range(12)])
    c_off_100 = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_off_100"][m])(pts) for m in range(12)])

    dP_monthly_add = c_off_50 - c_on_50
    dP_monthly_100yr = c_off_100 - c_on_100

    p_hyb_raw = np.where(c_on_50 >= 20.0, P_h * (c_off_50 / np.maximum(c_on_50, 1.0)),
                         np.maximum(P_h + (c_off_50 - c_on_50), 0.0))
    p_hyb = p_hyb_raw * (p_target_ann[None, :] / np.maximum(p_hyb_raw.sum(axis=0)[None, :], 1e-9))
    dP_monthly_hyb = p_hyb - P_h
    assert np.all(P_h + dP_monthly_hyb >= -1e-12), "Hybrid monthly forcing must be non-negative!"

    r2_on = d["cesm_amz_mon_P_on"].mean(axis=1)
    r2_off = d["cesm_amz_mon_P_off"].mean(axis=1)
    r2_fac = r2_off / np.maximum(r2_on, 1.0)
    in_r2 = ((lat >= -8.0) & (lat <= 2.0) & (lon >= -70.0) & (lon <= -60.0)).astype(np.float64)
    p_box_raw = P_h * (r2_fac[:, None] ** in_r2[None, :])
    dP_r2_box = p_box_raw * (p_target_ann[None, :] / np.maximum(p_box_raw.sum(axis=0)[None, :], 1e-9)) - P_h

    w_shift = np.clip((lat + 8.0) / 8.0, 0.0, 1.0)
    p_ext_raw = P_h * (r2_fac[:, None] ** w_shift[None, :])
    dP_r2_extrap = p_ext_raw * (p_target_ann[None, :] / np.maximum(p_ext_raw.sum(axis=0)[None, :], 1e-9)) - P_h

    def make_hogner(dPsi_Sv, div_lat=-5.0, north_mode="cesm"):
        dP = np.zeros_like(P_h)
        S = lat < div_lat
        N = ~S
        dP[4:9, S] = (0.048 * dPsi_Sv) * P_h[4:9, S]
        if north_mode == "cesm":
            dP[:, N] = (dPsi_Sv / abs(dPsi_full)) * dP_cesm_prop[:, N]
        elif north_mode == "equal_vol":
            vol_S = (dP[:, S].sum(0) * area[S]).sum()
            vol_N0 = (P_h[:, N].sum(0) * area[N]).sum()
            dP[:, N] = -(vol_S / vol_N0) * P_h[:, N]
        elif north_mode == "dry_season_only_equal":
            vol_S = (dP[4:9, S].sum(0) * area[S]).sum()
            vol_N0 = (P_h[4:9, N].sum(0) * area[N]).sum()
            dP[4:9, N] = -(vol_S / vol_N0) * P_h[4:9, N]
        return dP

    scenarios = {
        "CESM_full_prop": dP_cesm_prop,
        "CESM_half_prop": 0.5 * dP_cesm_prop,
        "CESM_quarter_prop": 0.25 * dP_cesm_prop,
        "CESM_full_monthly_add": dP_monthly_add,
        "CESM_half_monthly_add": 0.5 * dP_monthly_add,
        "CESM_full_monthly_hyb": dP_monthly_hyb,
        "CESM_full_monthly_100yr": dP_monthly_100yr,
        "CESM_R2_box_only": dP_r2_box,
        "CESM_R2_extrap_hyp": dP_r2_extrap,
        "Hogner_8Sv_vs_CESM_N": make_hogner(8.0, -5.0, "cesm"),
        "Hogner_4Sv_vs_CESM_N": make_hogner(4.0, -5.0, "cesm"),
        "Hogner_16Sv_vs_CESM_N": make_hogner(abs(dPsi_full), -5.0, "cesm"),
        "Hogner_8Sv_eqVol_ANN": make_hogner(8.0, -5.0, "equal_vol"),
        "Hogner_8Sv_eqVol_MJJAS": make_hogner(8.0, -5.0, "dry_season_only_equal"),
    }
    aux = {
        "p0_c": p0_c, "p1_c": p1_c, "dp_c": dp_c,
        "e0_c": e0_c, "e1_c": e1_c, "de_c": de_c,
        "c_on_50": c_on_50, "c_off_50": c_off_50,
        "c_on_100": c_on_100, "c_off_100": c_off_100,
        "in_r2": in_r2.astype(bool),
    }
    return scenarios, aux


def coarsen_matrix(R_m, P_m, E_m, area, lat, lon, block_deg):
    if block_deg is None:
        return R_m, P_m, E_m, area, lat, lon
    bx = np.floor((lon - lon.min()) / block_deg).astype(int)
    by = np.floor((lat - lat.min()) / block_deg).astype(int)
    keys = list(zip(by, bx))
    uniq = sorted(set(keys))
    gid = np.array([uniq.index(k) for k in keys])
    K = len(uniq)
    a_c = np.zeros(K); lat_c = np.zeros(K); lon_c = np.zeros(K)
    P_c = np.zeros((12, K)); E_c = np.zeros((12, K)); R_c = np.zeros((12, K, K))
    for k in range(K):
        idx = np.where(gid == k)[0]
        ak = area[idx]
        a_c[k] = ak.sum()
        lat_c[k] = (lat[idx] * ak).sum() / ak.sum()
        lon_c[k] = (lon[idx] * ak).sum() / ak.sum()
        P_c[:, k] = (P_m[:, idx] * ak[None, :]).sum(axis=1) / ak.sum()
        E_c[:, k] = (E_m[:, idx] * ak[None, :]).sum(axis=1) / ak.sum()
    for m in range(12):
        V = R_m[m] * (area[:, None] * E_m[m, None, :])
        Vc = np.zeros((K, K))
        np.add.at(Vc, (gid[:, None], gid[None, :]), V)
        denom = a_c[:, None] * np.maximum(E_c[m, None, :], 1e-12)
        R_c[m] = Vc / denom
    return R_c, P_c, E_c, a_c, lat_c, lon_c


def eval_coupled_climate(P_h, E_h, dP_coupled, area, lat, mcwd_base_h, mcwd_base_100):
    """Evaluate a coupled GCM rainfall anomaly directly (NO second hydrological recycling step)."""
    w = area / area.sum()
    S5 = lat < -5.0; N5 = ~S5
    wN = area[N5] / area[N5].sum(); wS = area[S5] / area[S5].sum()
    P_clip = np.maximum(P_h + dP_coupled, 0.0)
    mcwd_h = mcwd_calc(P_clip, E_h, "hydro")
    mcwd_100 = mcwd_calc(P_clip, np.full_like(E_h, 100.0), "periodic")
    djf = [11, 0, 1]
    return {
        "basin_dP_ann": float(np.sum(w * dP_coupled.sum(0))),
        "basin_dP_clipped_ann": float(np.sum(w * (P_clip - P_h).sum(0))),
        "n_neg_cell_months": int(((P_h + dP_coupled) < 0.0).sum()),
        "N_dP_ann": float(np.sum(wN * dP_coupled[:, N5].sum(0))),
        "S_dP_ann": float(np.sum(wS * dP_coupled[:, S5].sum(0))),
        "N_dP_MJJAS": float(np.sum(wN * dP_coupled[4:9, N5].sum(0))),
        "S_dP_MJJAS": float(np.sum(wS * dP_coupled[4:9, S5].sum(0))),
        "N_dP_DJF": float(np.sum(wN * dP_coupled[djf][:, N5].sum(0))),
        "S_dP_DJF": float(np.sum(wS * dP_coupled[djf][:, S5].sum(0))),
        "basin_dMCWD_hydro_mm": float(np.sum(w * (mcwd_h - mcwd_base_h))),
        "N_dMCWD_hydro_mm": float(np.sum(wN * (mcwd_h[N5] - mcwd_base_h[N5]))),
        "S_dMCWD_hydro_mm": float(np.sum(wS * (mcwd_h[S5] - mcwd_base_h[S5]))),
        "basin_dMCWD_E100_mm": float(np.sum(w * (mcwd_100 - mcwd_base_100))),
        "N_dMCWD_E100_mm": float(np.sum(wN * (mcwd_100[N5] - mcwd_base_100[N5]))),
        "S_dMCWD_E100_mm": float(np.sum(wS * (mcwd_100[S5] - mcwd_base_100[S5]))),
    }


def diagnose_cesm_embedded_recycling(R_ann, dp_ann, de_ann, area, lat):
    """Exact decomposition of coupled CESM1.0.5 output without double counting:
        dP_CESM = dP_ext_implied + R_ann @ dE_CESM
    and non-double-counted deconvolved sensitivity to alternative beta_E:
        dP_alt(beta) = (I - beta * R_ann)^{-1} @ dP_ext_implied.
    """
    w = area / area.sum()
    S5 = lat < -5.0; N5 = ~S5
    wN = area[N5] / area[N5].sum(); wS = area[S5] / area[S5].sum()
    dP_rec = R_ann @ de_ann
    dP_ext = dp_ann - dP_rec
    de_S = np.where(S5, de_ann, 0.0)
    de_N = np.where(N5, de_ann, 0.0)
    from_S = R_ann @ de_S
    from_N = R_ann @ de_N

    ext_N = float(np.sum(wN * dP_ext[N5]))
    tot_N = float(np.sum(wN * dp_ann[N5]))
    sn_N = float(np.sum(wN * from_S[N5]))
    ns_S = float(np.sum(wS * from_N[S5]))

    # Non-double-counted deconvolved sensitivity to alternative annual beta_E
    n = len(lat)
    I = np.eye(n)
    deconv = {}
    for bval in [0.0, 0.2, 0.25, 0.5, 1.0]:
        dpt = np.linalg.solve(I - bval * R_ann, dP_ext)
        dP_S_ext = np.where(S5, dP_ext, 0.0)
        recS = np.linalg.solve(I - bval * R_ann, dP_S_ext) - dP_S_ext
        deconv[f"beta_{bval}"] = {
            "basin_dP_ann": float(np.sum(w * dpt)),
            "N_dP_ann": float(np.sum(wN * dpt[N5])),
            "S_dP_ann": float(np.sum(wS * dpt[S5])),
            "implied_dE_N": float(bval * np.sum(wN * dpt[N5])),
            "implied_dE_S": float(bval * np.sum(wS * dpt[S5])),
            "SN_rec_N_mm_yr": float(np.sum(wN * recS[N5])),
            "SN_offset_of_N_ext_pct": float(-100.0 * np.sum(wN * recS[N5]) / ext_N) if ext_N < 0 else None,
        }

    return {
        "CESM_coupled_basin_dP": float(np.sum(w * dp_ann)),
        "CESM_coupled_N_dP": tot_N,
        "CESM_coupled_S_dP": float(np.sum(wS * dp_ann[S5])),
        "CESM_dE_basin": float(np.sum(w * de_ann)),
        "CESM_dE_N": float(np.sum(wN * de_ann[N5])),
        "CESM_dE_S": float(np.sum(wS * de_ann[S5])),
        "CESM_eff_beta_N": float(np.sum(wN * de_ann[N5]) / tot_N) if abs(tot_N) > 1e-9 else None,
        "CESM_eff_beta_S": float(np.sum(wS * de_ann[S5]) / np.sum(wS * dp_ann[S5])),
        "embedded_rec_basin_dP": float(np.sum(w * dP_rec)),
        "embedded_rec_N_dP": float(np.sum(wN * dP_rec[N5])),
        "embedded_rec_S_dP": float(np.sum(wS * dP_rec[S5])),
        "implied_ext_basin_dP": float(np.sum(w * dP_ext)),
        "implied_ext_N_dP": ext_N,
        "implied_ext_S_dP": float(np.sum(wS * dP_ext[S5])),
        "embedded_NN_rec_N_mm_yr": float(np.sum(wN * from_N[N5])),
        "embedded_SN_rec_N_mm_yr": sn_N,
        "embedded_NS_rec_S_mm_yr": ns_S,
        "embedded_SS_rec_S_mm_yr": float(np.sum(wS * from_S[S5])),
        "embedded_SN_offset_of_N_ext_pct": float(-100.0 * sn_N / ext_N) if ext_N < 0 else None,
        "embedded_SN_offset_of_N_total_pct": float(-100.0 * sn_N / tot_N) if tot_N < 0 else None,
        "deconvolved_alt_beta_sensitivity": deconv,
    }


def eval_exogenous_dipole(R_m, P_h, E_h, dP_ext, beta, area, lat, mcwd_base_h, mcwd_base_100):
    """Evaluate BOTH:
    (1) Exogenous-forcing Neumann solve (I - R_m diag(beta))^{-1} dP_ext (oceanic forcing
        prior to land-surface ET recycling), AND
    (2) Direct (non-double-counted) single-step S->N export R_m @ (beta * dP_S) when dP_S
        is interpreted as an already-observed/coupled total southern rainfall anomaly.
    """
    w = area / area.sum()
    S5 = lat < -5.0; N5 = ~S5
    wN = area[N5] / area[N5].sum(); wS = area[S5] / area[S5].sum()

    dP_tot = solve_recycling(R_m, dP_ext, beta)
    dP_rec = dP_tot - dP_ext
    dP_S_only = dP_ext.copy(); dP_S_only[:, N5] = 0.0
    dP_N_only = dP_ext.copy(); dP_N_only[:, S5] = 0.0
    rec_from_S_neumann = solve_recycling(R_m, dP_S_only, beta) - dP_S_only
    rec_from_N_neumann = solve_recycling(R_m, dP_N_only, beta) - dP_N_only

    # Direct single-step S->N export (no second matrix inversion on observed dP_S)
    rec_from_S_direct = np.zeros_like(dP_ext)
    for m in range(12):
        b = beta[m] if np.ndim(beta) == 2 else np.full(dP_ext.shape[1], float(beta))
        rec_from_S_direct[m] = R_m[m] @ (b * dP_S_only[m])

    P_clipped = np.maximum(P_h + dP_tot, 0.0)
    mcwd_h = mcwd_calc(P_clipped, E_h, "hydro")
    mcwd_100 = mcwd_calc(P_clipped, np.full_like(E_h, 100.0), "periodic")

    ext_N_vol = float((dP_ext[:, N5].sum(0) * area[N5]).sum())
    ext_N_dry = float((dP_ext[4:9, N5].sum(0) * area[N5]).sum())
    sn_neu_vol = float((rec_from_S_neumann[:, N5].sum(0) * area[N5]).sum())
    sn_neu_dry = float((rec_from_S_neumann[4:9, N5].sum(0) * area[N5]).sum())
    sn_dir_vol = float((rec_from_S_direct[:, N5].sum(0) * area[N5]).sum())
    sn_dir_dry = float((rec_from_S_direct[4:9, N5].sum(0) * area[N5]).sum())
    ns_neu_vol = float((rec_from_N_neumann[:, S5].sum(0) * area[S5]).sum())

    return {
        "basin_dP_ann_exog_neumann": float(np.sum(w * dP_tot.sum(0))),
        "basin_dP_ext_ann": float(np.sum(w * dP_ext.sum(0))),
        "basin_dP_rec_ann": float(np.sum(w * dP_rec.sum(0))),
        "N_dP_ann_exog_neumann": float(np.sum(wN * dP_tot[:, N5].sum(0))),
        "S_dP_ann_exog_neumann": float(np.sum(wS * dP_tot[:, S5].sum(0))),
        "SN_rec_N_ann_mm_exog": float(sn_neu_vol / area[N5].sum()),
        "SN_rec_N_MJJAS_mm_exog": float(sn_neu_dry / area[N5].sum()),
        "SN_rec_N_ann_mm_direct": float(sn_dir_vol / area[N5].sum()),
        "SN_rec_N_MJJAS_mm_direct": float(sn_dir_dry / area[N5].sum()),
        "NS_rec_S_mm_yr_exog": float(ns_neu_vol / area[S5].sum()),
        "SN_offset_N_ANN_pct_exog": float(-100.0 * sn_neu_vol / ext_N_vol) if ext_N_vol < 0 else None,
        "SN_offset_N_MJJAS_pct_exog": float(-100.0 * sn_neu_dry / ext_N_dry) if ext_N_dry < 0 else None,
        "SN_offset_N_ANN_pct_direct": float(-100.0 * sn_dir_vol / ext_N_vol) if ext_N_vol < 0 else None,
        "SN_offset_N_MJJAS_pct_direct": float(-100.0 * sn_dir_dry / ext_N_dry) if ext_N_dry < 0 else None,
        "basin_dMCWD_hydro_mm": float(np.sum(w * (mcwd_h - mcwd_base_h))),
        "N_dMCWD_hydro_mm": float(np.sum(wN * (mcwd_h[N5] - mcwd_base_h[N5]))),
        "S_dMCWD_hydro_mm": float(np.sum(wS * (mcwd_h[S5] - mcwd_base_h[S5]))),
        "basin_dMCWD_E100_mm": float(np.sum(w * (mcwd_100 - mcwd_base_100))),
    }


def main():
    d = np.load(os.path.join(DATA_DIR, "amazon_amoc_bundle.npz"))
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
    dPsi_full = float(d["amoc_off"] - d["amoc_on"])

    scenarios, aux = build_forcing_scenarios(d)
    p0_c, p1_c, dp_c = aux["p0_c"], aux["p1_c"], aux["dp_c"]
    e0_c, e1_c, de_c = aux["e0_c"], aux["e1_c"], aux["de_c"]
    c_on_50, c_off_50 = aux["c_on_50"], aux["c_off_50"]

    clat, clon = d["c_lat"], d["c_lon"]
    pts = np.column_stack([lat, lon])
    T0_c = RegularGridInterpolator((clat, clon), d["cesm_T_on"])(pts)
    T1_c = RegularGridInterpolator((clat, clon), d["cesm_T_off"])(pts)
    dp_std_on = RegularGridInterpolator((clat, clon), d["cesm_P_on_std"])(pts)
    dp_std_off = RegularGridInterpolator((clat, clon), d["cesm_P_off_std"])(pts)
    se_cell = np.sqrt(dp_std_on ** 2 / 50.0 + dp_std_off ** 2 / 50.0)

    rhos = [spectral_radius(R_20[m]) for m in range(12)]
    R_ann = M_20.sum(0) / np.maximum(E_20.sum(0)[None, :], 1e-9)
    rho_ann = spectral_radius(R_ann)
    colsum_raw = R_ann.sum(axis=0)
    colsum_area = ((M_20.sum(0) * area[:, None]) / np.maximum((E_20.sum(0) * area)[None, :], 1e-9)).sum(axis=0)

    # Subregional audit of spatially resolved monthly CESM1.0.5
    in_r2 = aux["in_r2"]
    gt_m8 = lat > -8.0
    subregions = {}
    for label, mask in [
        ("Region2_box_m8_p2_m70_m60", in_r2),
        ("Outside_box_lat_gt_m8", gt_m8 & (~in_r2)),
        ("NW_lat_gt_m8_lon_lt_m70", gt_m8 & (lon < -70.0)),
        ("East_lat_gt_m8_lon_gt_m60", gt_m8 & (lon > -60.0)),
        ("FarNorth_lat_gt_p2", lat > 2.0),
        ("South_lat_le_m8", lat <= -8.0),
    ]:
        if mask.sum() == 0:
            continue
        wm = area[mask] / area[mask].sum()
        pon = (c_on_50[:, mask] * wm[None, :]).sum(axis=1)
        poff = (c_off_50[:, mask] * wm[None, :]).sum(axis=1)
        subregions[label] = {
            "n_cells": int(mask.sum()),
            "ann_on_mm": float(pon.sum()),
            "ann_off_mm": float(poff.sum()),
            "ann_dP_mm": float((poff - pon).sum()),
            "DJF_ratio": float(poff[[11, 0, 1]].sum() / np.maximum(pon[[11, 0, 1]].sum(), 1e-6)),
            "MJJAS_ratio": float(poff[4:9].sum() / np.maximum(pon[4:9].sum(), 1e-6)),
            "JAS_ratio": float(poff[6:9].sum() / np.maximum(pon[6:9].sum(), 1e-6)),
        }
    mlat, mlon = d["cesm_mon_lat"], d["cesm_mon_lon"]
    gml = (mlat >= 5.0) & (mlat <= 9.0)
    gmo = (mlon >= -68.0) & (mlon <= -52.0)
    g_on = d["cesm_mon_P_on_50"][:, gml, :][:, :, gmo].mean(axis=(1, 2))
    g_off = d["cesm_mon_P_off_50"][:, gml, :][:, :, gmo].mean(axis=(1, 2))
    subregions["Guiana_Shield_p5_p9_m68_m52"] = {
        "n_cesm_cells": int(gml.sum() * gmo.sum()),
        "ann_on_mm": float(g_on.sum()),
        "ann_off_mm": float(g_off.sum()),
        "ann_dP_mm": float((g_off - g_on).sum()),
        "DJF_ratio": float(g_off[[11, 0, 1]].sum() / np.maximum(g_on[[11, 0, 1]].sum(), 1e-6)),
        "MJJAS_ratio": float(g_off[4:9].sum() / np.maximum(g_on[4:9].sum(), 1e-6)),
        "JAS_ratio": float(g_off[6:9].sum() / np.maximum(g_on[6:9].sum(), 1e-6)),
    }

    S5 = lat < -5.0; N5 = ~S5
    wN = area[N5] / area[N5].sum(); wS = area[S5] / area[S5].sum()
    mcwd_base_h = mcwd_calc(P_h, E_h, "hydro")
    mcwd_base_100 = mcwd_calc(P_h, np.full_like(E_h, 100.0), "periodic")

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
            "E0_mean": float(np.sum(w * e0_c)),
            "dE_mean": float(np.sum(w * de_c)),
            "dE_N_mean": float(np.sum(wN * de_c[N5])),
            "dE_S_mean": float(np.sum(wS * de_c[S5])),
            "dT_mean": float(np.sum(w * (T1_c - T0_c))),
            "area_drying_pct": float(100.0 * w[dp_c < 0].sum()),
            "area_wetting_pct": float(100.0 * w[dp_c > 0].sum()),
            "monthly_sum_vs_annual_dP_corr": float(np.corrcoef((c_off_50 - c_on_50).sum(0), dp_c)[0, 1]),
        },
        "cesm_subregion_seasonality": subregions,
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

    # 2. Budyko cell-month beta_E (heuristic 1.15*max_m E_m AND observed CRU TS v4.08 Penman-Monteith PET)
    beta_budyko = budyko_beta(P_h, E_h, omega=2.6)
    cru_pet_416 = None
    beta_budyko_cru = None
    if "cru_PET_clim" in d:
        cru_lat_p, cru_lon_p, cru_PET = d["cru_lat"].astype(np.float64), d["cru_lon"].astype(np.float64), d["cru_PET_clim"].astype(np.float64)
        cru_pet_416 = np.array([RegularGridInterpolator((cru_lat_p, cru_lon_p), cru_PET[m])(pts) for m in range(12)])
        beta_budyko_cru = budyko_beta(P_h, E_h, PET_m=cru_pet_416, omega=2.6)
    _p_t, _pet_t, _w_t = np.array([[200.0, 30.0]]), np.array([[120.0, 120.0]]), 2.6
    _fd = ((_p_t + 1e-4 + _pet_t - ((_p_t + 1e-4) ** _w_t + _pet_t ** _w_t) ** (1.0 / _w_t)) -
           (_p_t + _pet_t - (_p_t ** _w_t + _pet_t ** _w_t) ** (1.0 / _w_t))) / 1e-4
    assert np.allclose(budyko_beta(_p_t, _pet_t, _pet_t, _w_t), _fd, atol=1e-6)
    assert beta_budyko[4:9, lat < -5].mean() > beta_budyko[[11, 0, 1]].mean()

    # 3. Coupled CESM1.0.5 climate anomalies (NO double-counted recycling applied!)
    cesm_coupled = {}
    for sname in ["CESM_full_prop", "CESM_half_prop", "CESM_full_monthly_add",
                  "CESM_half_monthly_add", "CESM_full_monthly_hyb",
                  "CESM_full_monthly_100yr", "CESM_R2_box_only", "CESM_R2_extrap_hyp"]:
        cesm_coupled[sname] = eval_coupled_climate(P_h, E_h, scenarios[sname], area, lat, mcwd_base_h, mcwd_base_100)
    results["cesm_coupled_416_no_double_count"] = cesm_coupled

    # 4. Embedded recycling decomposition of coupled CESM1.0.5 (W26) + non-double-counted deconvolution
    de_rel_scaled = (de_c / np.maximum(e0_c, 1.0)) * E_h.sum(0)
    dp_rel_scaled = scenarios["CESM_full_prop"].sum(0)
    results["cesm_embedded_recycling_W26"] = {
        "direct_CESM_dP_dE": diagnose_cesm_embedded_recycling(R_ann, dp_c, de_c, area, lat),
        "scaled_to_W26_baseline": diagnose_cesm_embedded_recycling(R_ann, dp_rel_scaled, de_rel_scaled, area, lat),
    }

    # 5. Seasonal S->N bounds for CESM1.0.5 (since CESM publishes annual rather than monthly EVAP):
    # evaluates E_hydro-weighted, Budyko-weighted, 100%-MJJAS (max northward wind), and 100%-DJF partitions
    djf = [11, 0, 1]
    djf_ext_N = float(np.sum(wN * scenarios["CESM_full_monthly_add"][djf][:, N5].sum(0)))
    bb_part = beta_budyko_cru if beta_budyko_cru is not None else beta_budyko
    wt_defs = [
        ("E_hydro_prop", E_h / np.maximum(E_h.sum(0)[None, :], 1e-9)),
        ("Budyko_absdP", (bb_part * np.abs(scenarios["CESM_full_monthly_add"])) / np.maximum((bb_part * np.abs(scenarios["CESM_full_monthly_add"])).sum(0)[None, :], 1e-9)),
        ("All_S_in_MJJAS_upper_bound", np.where((np.arange(12)[:, None] >= 4) & (np.arange(12)[:, None] <= 8), 0.2, 0.0)),
        ("All_S_in_DJF_upper_bound", np.where((np.arange(12)[:, None] == 11) | (np.arange(12)[:, None] <= 1), 1.0 / 3.0, 0.0)),
    ]

    def seasonal_cesm_bounds(Rm, ext_N_ref):
        out_b = {}
        for wlbl, wt in wt_defs:
            dE_S = np.where(S5[None, :], de_c[None, :] * wt, 0.0)
            sn = np.array([Rm[m] @ dE_S[m] for m in range(12)])
            sn_ann = float(np.sum(wN * sn[:, N5].sum(0)))
            sn_djf = float(np.sum(wN * sn[djf][:, N5].sum(0)))
            sn_dry = float(np.sum(wN * sn[4:9, N5].sum(0)))
            out_b[wlbl] = {
                "SN_rec_N_ann_mm": sn_ann,
                "SN_rec_N_DJF_mm": sn_djf,
                "SN_rec_N_MJJAS_mm": sn_dry,
                "SN_offset_of_N_ext_ann_pct": float(-100.0 * sn_ann / ext_N_ref),
                "SN_offset_of_N_DJF_pct": float(-100.0 * sn_djf / djf_ext_N) if djf_ext_N < 0 else None,
            }
        return out_b

    ext_N_w26 = results["cesm_embedded_recycling_W26"]["direct_CESM_dP_dE"]["implied_ext_N_dP"]
    b_w26 = seasonal_cesm_bounds(R_20, ext_N_w26)
    results["cesm_embedded_seasonal_diagnostic_W26"] = {
        "N_dP_DJF_CESM_mm": djf_ext_N,
        "SN_rec_N_ann_mm": b_w26["E_hydro_prop"]["SN_rec_N_ann_mm"],
        "SN_rec_N_DJF_mm": b_w26["E_hydro_prop"]["SN_rec_N_DJF_mm"],
        "SN_offset_of_N_DJF_pct": b_w26["E_hydro_prop"]["SN_offset_of_N_DJF_pct"],
        "seasonal_partition_bounds": b_w26,
    }

    # 6. Högner-anchored dry-season dipoles (BOTH direct non-double-counted AND exogenous Neumann)
    hog_out = {}
    beta_list = [("off_0.0", 0.0), ("unif_0.2", 0.2), ("unif_0.5", 0.5),
                 ("unif_1.0", 1.0), ("budyko", beta_budyko)]
    if beta_budyko_cru is not None:
        beta_list.append(("budyko_cru_pet", beta_budyko_cru))
    for sname in ["Hogner_4Sv_vs_CESM_N", "Hogner_8Sv_vs_CESM_N", "Hogner_16Sv_vs_CESM_N",
                  "Hogner_8Sv_eqVol_ANN", "Hogner_8Sv_eqVol_MJJAS"]:
        dP_sc = scenarios[sname]
        hog_out[sname] = {}
        for bname, beta in beta_list:
            hog_out[sname][bname] = eval_exogenous_dipole(R_20, P_h, E_h, dP_sc, beta, area, lat, mcwd_base_h, mcwd_base_100)
    results["hogner_dipoles_416"] = hog_out
    if cru_pet_416 is not None:
        results["cru_pet_validation_416"] = {
            "CRU_PET_ann_mean_mm": float(np.sum(w * cru_pet_416.sum(0))),
            "heuristic_1.15maxE_ann_mean_mm": float(np.sum(w * np.maximum(110.0, 1.15 * E_h.max(axis=0)) * 12.0)),
            "CRU_PET_MJJAS_S_mm_mo": float(cru_pet_416[4:9, S5].mean()),
            "CRU_PET_DJF_mm_mo": float(cru_pet_416[[11, 0, 1]].mean()),
            "beta_budyko_CRU_MJJAS_S": float(beta_budyko_cru[4:9, S5].mean()),
            "beta_budyko_CRU_DJF": float(beta_budyko_cru[[11, 0, 1]].mean()),
            "beta_budyko_heur_MJJAS_S": float(beta_budyko[4:9, S5].mean()),
            "beta_budyko_heur_DJF": float(beta_budyko[[11, 0, 1]].mean()),
        }

    # 7. Neumann series convergence test (on exogenous dipole Hogner_8Sv_eqVol_ANN)
    dP_conv_test = scenarios["Hogner_8Sv_eqVol_ANN"]
    neumann_conv = {}
    for beta_val in [0.5, 1.0]:
        exact = solve_recycling(R_20, dP_conv_test, beta_val, n_terms=None)
        rows = []
        for k in [0, 1, 2, 4, 8, 16, 32]:
            approx = solve_recycling(R_20, dP_conv_test, beta_val, n_terms=k)
            rel = float(np.linalg.norm(approx - exact) / np.linalg.norm(exact))
            rows.append({"k": k, "rel_l2_err": rel, "basin_dP_ann": float(np.sum(w * approx.sum(0)))})
        neumann_conv[f"beta_{beta_val}"] = rows
    results["neumann_convergence"] = neumann_conv

    # 8. Limiting case checks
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

    # 9. Spatial resolution convergence (on Hogner_8Sv_vs_CESM_N exogenous dipole, beta=0.5)
    dP_sc_res = scenarios["Hogner_8Sv_vs_CESM_N"]
    res_conv = []
    for blk in [None, 2.5, 5.0]:
        Rc, Pc, Ec, ac, latc, lonc = coarsen_matrix(R_20, P_h, E_h, area, lat, lon, blk)
        wc = ac / ac.sum()
        if blk is None:
            dPc = dP_sc_res
        else:
            bx = np.floor((lon - lon.min()) / blk).astype(int)
            by = np.floor((lat - lat.min()) / blk).astype(int)
            keys = list(zip(by, bx))
            uniq = sorted(set(keys))
            gid = np.array([uniq.index(k) for k in keys])
            dPc = np.zeros((12, len(uniq)))
            for k in range(len(uniq)):
                idx = np.where(gid == k)[0]
                dPc[:, k] = (dP_sc_res[:, idx] * area[None, idx]).sum(axis=1) / area[idx].sum()
        dPt = solve_recycling(Rc, dPc, 0.5)
        Sc = latc < -5.0; Nc = ~Sc
        dP_Sc = dPc.copy(); dP_Sc[:, Nc] = 0.0
        rec_S = solve_recycling(Rc, dP_Sc, 0.5) - dP_Sc
        extN = float((dPc[:, Nc].sum(0) * ac[Nc]).sum())
        snN = float((rec_S[:, Nc].sum(0) * ac[Nc]).sum())
        extN_dry = float((dPc[4:9, Nc].sum(0) * ac[Nc]).sum())
        snN_dry = float((rec_S[4:9, Nc].sum(0) * ac[Nc]).sum())
        res_conv.append({
            "block_deg": "native(~1x1.25)" if blk is None else f"{blk}deg",
            "n_cells": int(len(latc)),
            "basin_dP_ann_beta0.5": float(np.sum(wc * dPt.sum(0))),
            "SN_offset_N_ANN_pct": float(-100.0 * snN / extN) if extN < 0 else None,
            "SN_offset_N_MJJAS_pct": float(-100.0 * snN_dry / extN_dry) if extN_dry < 0 else None,
        })
    results["spatial_convergence_wunderling"] = res_conv

    # 10. Wind-shift & ITCZ diagnostic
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

    def wind_stats(mask):
        vm = mask & np.isfinite(u1_i) & np.isfinite(u2_i) & np.isfinite(v1_i) & np.isfinite(v2_i)
        u0, u1 = float(u1_i[vm].mean()), float(u2_i[vm].mean())
        v0, v1 = float(v1_i[vm].mean()), float(v2_i[vm].mean())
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
        "Basin_all": wind_stats(np.ones(len(lat), dtype=bool)),
    }

    # 11. Soil-moisture carry-over sensitivity (Hogner_8Sv_vs_CESM_N, BOTH direct 1-step & exogenous Neumann)
    carry_out = []
    dP_raw0 = scenarios["Hogner_8Sv_vs_CESM_N"]
    ext_N_ann = float((dP_raw0[:, N5].sum(0) * area[N5]).sum() / area[N5].sum())
    ext_N_dry = float((dP_raw0[4:9, N5].sum(0) * area[N5]).sum() / area[N5].sum())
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
        sn_dry_1st = float((rec_S_1st[4:9, N5].sum(0) * area[N5]).sum() / area[N5].sum())
        carry_out.append({
            "tau_mo": tau_mo,
            "SN_rec_N_ann_mm_exog": sn_ann,
            "SN_rec_N_MJJAS_mm_exog": sn_dry,
            "offset_N_ann_pct_exog": float(-100.0 * sn_ann / ext_N_ann),
            "offset_N_MJJAS_pct_exog": float(-100.0 * sn_dry / ext_N_dry),
            "offset_N_ann_pct_direct": float(-100.0 * sn_ann_1st / ext_N_ann),
            "offset_N_MJJAS_pct_direct": float(-100.0 * sn_dry_1st / ext_N_dry),
        })
    results["soil_carryover_sensitivity_Hogner8Sv"] = carry_out

    # 12. Budyko PET heuristic multiplier sensitivity (on exogenous Hogner dipole — NO double counting!)
    bud_sens = []
    for mult in [1.0, 1.15, 1.5, 2.0]:
        pet_c = np.maximum(110.0, mult * E_h.max(axis=0))
        bb = budyko_beta(P_h, E_h, PET_m=np.broadcast_to(pet_c[None, :], P_h.shape), omega=2.6)
        r_eq = eval_exogenous_dipole(R_20, P_h, E_h, scenarios["Hogner_8Sv_eqVol_ANN"], bb, area, lat, mcwd_base_h, mcwd_base_100)
        r_h8 = eval_exogenous_dipole(R_20, P_h, E_h, scenarios["Hogner_8Sv_vs_CESM_N"], bb, area, lat, mcwd_base_h, mcwd_base_100)
        bud_sens.append({
            "pet_mult": mult,
            "beta_MJJAS_S": float(bb[4:9, S5].mean()),
            "beta_DJF_all": float(bb[[11, 0, 1]].mean()),
            "Hogner_eqVol_ANN_basin_dP_ann": r_eq["basin_dP_ann_exog_neumann"],
            "Hogner_8Sv_SN_offset_MJJAS_exog_pct": r_h8["SN_offset_N_MJJAS_pct_exog"],
            "Hogner_8Sv_SN_offset_MJJAS_direct_pct": r_h8["SN_offset_N_MJJAS_pct_direct"],
        })
    results["budyko_pet_multiplier_sensitivity"] = bud_sens

    # 13. UTrack ERA5 2008-2016 cross-validation & CRU-bias-corrected Greater Amazon + Guiana Shield (+5N..+9N)
    ut_saved = os.path.join(DATA_DIR, "utrack_matched_416.npz")
    if not os.path.exists(ut_saved):
        raise FileNotFoundError(f"Missing {ut_saved}. Run code/00b_build_utrack_data.py first.")
    uts = np.load(ut_saved)
    R_ut_416 = uts["R_ut_416"].astype(np.float64)
    M_ut_416 = R_ut_416 * E_20[:, None, :]
    R_ut_ann = M_ut_416.sum(0) / np.maximum(E_20.sum(0)[None, :], 1e-9)

    dir_ut_416 = {f"div_{div:+.0f}": two_region_summary(M_ut_416, E_20, P_20, area, lat, div) for div in [-8.0, -5.0, 0.0]}
    ut_hog = {}
    ut_betas = [("unif_0.2", 0.2), ("unif_0.5", 0.5), ("unif_1.0", 1.0), ("budyko", beta_budyko)]
    if beta_budyko_cru is not None:
        ut_betas.append(("budyko_cru_pet", beta_budyko_cru))
    for sn in ["Hogner_8Sv_vs_CESM_N", "Hogner_8Sv_eqVol_ANN", "Hogner_8Sv_eqVol_MJJAS"]:
        ut_hog[sn] = {}
        for bn, bval in ut_betas:
            ut_hog[sn][bn] = eval_exogenous_dipole(R_ut_416, P_h, E_h, scenarios[sn], bval, area, lat, mcwd_base_h, mcwd_base_100)

    emb_ut = diagnose_cesm_embedded_recycling(R_ut_ann, dp_c, de_c, area, lat)
    results["utrack_crossval_416"] = {
        "reconciled": "row-capped sum_j M_ij <= 0.90*P_20, col-capped sum_i M_ij <= E_20",
        "matrix_corr_ann": float(np.corrcoef(M_20.sum(0).ravel(), M_ut_416.sum(0).ravel())[0, 1]),
        "annual_flow_ratio_vs_W26": float(M_ut_416.sum() / M_20.sum()),
        "annual_mean_imp_over_P": float((M_ut_416.sum(0).sum(1) / P_20.sum(0)).mean()),
        "rho_monthly": [round(spectral_radius(R_ut_416[m]), 4) for m in range(12)],
        "directional": dir_ut_416,
        "cesm_embedded_recycling_UTrack": emb_ut,
        "cesm_embedded_seasonal_bounds_UTrack": seasonal_cesm_bounds(R_ut_416, emb_ut["implied_ext_N_dP"]),
        "hogner_dipoles": ut_hog,
    }

    # Extended Greater Amazon + Guiana Shield (-20S..+9N): CRU TS 4.08 bias-corrected, NO double counting!
    elat, elon, earea = uts["ext_lat"].astype(np.float64), uts["ext_lon"].astype(np.float64), uts["ext_area"].astype(np.float64)
    epts = np.column_stack([elat, elon])
    p0_s = uts["ext_P0_cesm"].astype(np.float64)
    p1_s = uts["ext_P1_cesm"].astype(np.float64)
    e0_s = uts["ext_E0_cesm"].astype(np.float64)
    e1_s = uts["ext_E1_cesm"].astype(np.float64) if "ext_E1_cesm" in uts else RegularGridInterpolator((clat, clon), d["cesm_E_off"], bounds_error=False, fill_value=np.nan)(epts)
    R_ext_m = uts["ext_R_m"].astype(np.float64)

    # Interpolate CRU TS 4.08 (1991-2020) monthly precipitation & MODIS VCF 0.5 deg onto extended cells
    cru_lat, cru_lon, cru_P = d["cru_lat"].astype(np.float64), d["cru_lon"].astype(np.float64), d["cru_P_clim"].astype(np.float64)
    mv_lat, mv_lon, mv_fc = d["modis_vcf_lat"].astype(np.float64), d["modis_vcf_lon"].astype(np.float64), d["modis_vcf_2023"].astype(np.float64)
    cru_ext_m = np.array([RegularGridInterpolator((cru_lat, cru_lon), cru_P[m], bounds_error=False, fill_value=np.nan)(epts) for m in range(12)])
    mod_ext = RegularGridInterpolator((mv_lat, mv_lon), mv_fc, bounds_error=False, fill_value=np.nan)(epts)
    valid_land = np.all(np.isfinite(cru_ext_m), axis=0) & np.isfinite(mod_ext)
    vidx = np.where(valid_land)[0]

    # Spatially resolved monthly CESM on extended valid land cells
    ep_on = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_on_50"][m])(epts[vidx]) for m in range(12)])
    ep_off = np.array([RegularGridInterpolator((mlat, mlon), d["cesm_mon_P_off_50"][m])(epts[vidx]) for m in range(12)])
    P_cru_v = cru_ext_m[:, vidx]
    dP_add_v = ep_off - ep_on
    dp_rel_v = (ep_off.sum(0) - ep_on.sum(0)) / np.maximum(ep_on.sum(0), 1.0)
    p_tgt_v = np.maximum(P_cru_v.sum(0) * (1.0 + dp_rel_v), 0.0)
    p_hr_v = np.where(ep_on >= 20.0, P_cru_v * (ep_off / np.maximum(ep_on, 1.0)), np.maximum(P_cru_v + dP_add_v, 0.0))
    dP_hyb_v = p_hr_v * (p_tgt_v[None, :] / np.maximum(p_hr_v.sum(0)[None, :], 1e-9)) - P_cru_v

    # Mass-reconciled annual UTrack matrix on valid land cells (using CRU P_0 and CESM E_0 capped at 0.9*P_0)
    lat_v, lon_v, a_v = elat[vidx], elon[vidx], earea[vidx]
    w_v = a_v / a_v.sum()
    e_wt_v = np.minimum(np.maximum(e0_s[vidx], 100.0), 0.95 * np.maximum(P_cru_v.sum(0), 100.0))
    M_ext_a = R_ext_m[:, vidx, :][:, :, vidx].mean(axis=0) * e_wt_v[None, :]
    lim_ea = 0.90 * np.maximum(P_cru_v.sum(0), 0.0)
    M_ext_a *= np.where(M_ext_a.sum(axis=1) > lim_ea, lim_ea / np.maximum(M_ext_a.sum(axis=1), 1e-12), 1.0)[:, None]
    M_ext_a *= np.where(M_ext_a.sum(axis=0) > e_wt_v, e_wt_v / np.maximum(M_ext_a.sum(axis=0), 1e-12), 1.0)[None, :]
    R_ext_ann_v = M_ext_a / np.maximum(e_wt_v[None, :], 1e-9)

    dp_cesm_v = p1_s[vidx] - p0_s[vidx]
    de_cesm_v = e1_s[vidx] - e0_s[vidx]

    def _ext_dir(Rm, maskN, maskS):
        aN, aS = a_v[maskN], a_v[maskS]
        VN_E = float((e_wt_v[maskN] * aN).sum()); VS_E = float((e_wt_v[maskS] * aS).sum())
        f_NN = float((Rm[np.ix_(maskN, maskN)] * aN[:, None] * e_wt_v[maskN][None, :]).sum())
        f_NS = float((Rm[np.ix_(maskS, maskN)] * aS[:, None] * e_wt_v[maskN][None, :]).sum())
        f_SN = float((Rm[np.ix_(maskN, maskS)] * aN[:, None] * e_wt_v[maskS][None, :]).sum())
        f_SS = float((Rm[np.ix_(maskS, maskS)] * aS[:, None] * e_wt_v[maskS][None, :]).sum())
        return {"r_NN": f_NN / VN_E, "r_NS": f_NS / VN_E, "r_SN": f_SN / VS_E, "r_SS": f_SS / VS_E,
                "e_N": (f_NN + f_NS) / VN_E, "e_S": (f_SS + f_SN) / VS_E}

    Se5 = lat_v < -5.0; Ne5 = ~Se5
    lat_sweep_land = []
    lat_sweep_forest = []
    mod_v = mod_ext[vidx]
    for mlat_c in [5.0, 6.0, 7.0, 8.0, 9.0]:
        for tag, mask_base, target_list in [
            ("land", lat_v <= mlat_c, lat_sweep_land),
            ("forest_MODIS_ge_0.45", (lat_v <= mlat_c) & (mod_v >= 0.45), lat_sweep_forest),
        ]:
            ii = np.where(mask_base)[0]
            a_ = a_v[ii]; w_ = a_ / a_.sum()
            p0_cru_ = P_cru_v[:, ii].sum(0)
            p0_raw_ = p0_s[vidx][ii]
            dp_add_ = dP_add_v[:, ii].sum(0)
            dp_hyb_ = dP_hyb_v[:, ii].sum(0)
            de_c_ = de_cesm_v[ii]
            Rm_ = R_ext_ann_v[np.ix_(ii, ii)]
            emb = diagnose_cesm_embedded_recycling(Rm_, dp_add_, de_c_, a_, lat_v[ii])
            target_list.append({
                "max_lat_N": mlat_c, "n_cells": int(len(ii)),
                "CRU_P0_mm": float(np.sum(w_ * p0_cru_)),
                "raw_CESM_P0_mm": float(np.sum(w_ * p0_raw_)),
                "CESM_coupled_dP_add_mm": float(np.sum(w_ * dp_add_)),
                "CESM_coupled_dP_add_pct_of_CRU": float(100.0 * np.sum(w_ * dp_add_) / np.sum(w_ * p0_cru_)),
                "CESM_coupled_dP_hyb_mm": float(np.sum(w_ * dp_hyb_)),
                "CESM_coupled_dP_hyb_pct_of_CRU": float(100.0 * np.sum(w_ * dp_hyb_) / np.sum(w_ * p0_cru_)),
                "CESM_dE_mm": float(np.sum(w_ * de_c_)),
                "embedded_SN_offset_of_N_ext_pct": emb["embedded_SN_offset_of_N_ext_pct"],
                "implied_ext_basin_dP_mm": emb["implied_ext_basin_dP"],
            })

    strip_n = (lat_v > 5.0) & (lat_v <= 9.0)
    wn_strip = a_v[strip_n] / a_v[strip_n].sum()
    results["utrack_extended_greater_amazon_CRU_BC"] = {
        "n_valid_land_cells": int(len(vidx)),
        "n_forested_cells_MODIS_ge_0.45": int((mod_v >= 0.45).sum()),
        "lat_range": [float(lat_v.min()), float(lat_v.max())],
        "lon_range": [float(lon_v.min()), float(lon_v.max())],
        "strip_p5_p9_bias_audit": {
            "n_land_cells": int(strip_n.sum()),
            "CRU_1991_2020_P0_mm": float(np.sum(wn_strip * P_cru_v[:, strip_n].sum(0))),
            "raw_CESM_P0_mm": float(np.sum(wn_strip * p0_s[vidx][strip_n])),
            "CESM_dP_add_mm": float(np.sum(wn_strip * dP_add_v[:, strip_n].sum(0))),
            "CESM_dP_hyb_mm": float(np.sum(wn_strip * dP_hyb_v[:, strip_n].sum(0))),
            "obs_MODIS_VCF_mean": float(np.sum(wn_strip * mod_v[strip_n])),
        },
        "dir_div_m5_ANN_land": _ext_dir(R_ext_ann_v, Ne5, Se5),
        "cesm_embedded_recycling_full_land": diagnose_cesm_embedded_recycling(R_ext_ann_v, dp_cesm_v, de_cesm_v, a_v, lat_v),
        "northern_lat_cutoff_sweep_land": lat_sweep_land,
        "northern_lat_cutoff_sweep_forest": lat_sweep_forest,
        "spectral_radius_ann": spectral_radius(R_ext_ann_v),
    }

    out_json = os.path.join(OUT_DIR, "part1_moisture_recycling.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Wrote {out_json}")

    print("\n=== HEADLINE SUMMARY (Part 1, NO ET DOUBLE COUNTING) ===")
    e_w26 = results["cesm_embedded_recycling_W26"]["direct_CESM_dP_dE"]
    e_ut = results["utrack_crossval_416"]["cesm_embedded_recycling_UTrack"]
    print(f"CESM1.0.5 coupled (416): basin dP={e_w26['CESM_coupled_basin_dP']:+.1f} (N={e_w26['CESM_coupled_N_dP']:+.1f}, S={e_w26['CESM_coupled_S_dP']:+.1f}), dE={e_w26['CESM_dE_basin']:+.1f} (N={e_w26['CESM_dE_N']:+.1f}, S={e_w26['CESM_dE_S']:+.1f})")
    print(f"  Embedded S->N offset of N ext drying: W26={e_w26['embedded_SN_offset_of_N_ext_pct']:.2f}% (+{e_w26['embedded_SN_rec_N_mm_yr']:.2f} mm/yr), UTrack={e_ut['embedded_SN_offset_of_N_ext_pct']:.2f}% (+{e_ut['embedded_SN_rec_N_mm_yr']:.2f} mm/yr)")
    for sn in ["CESM_full_prop", "CESM_full_monthly_add", "CESM_full_monthly_hyb", "CESM_R2_box_only"]:
        r = results["cesm_coupled_416_no_double_count"][sn]
        print(f"  {sn:22s}: bas={r['basin_dP_ann']:+6.1f} N={r['N_dP_ann']:+6.1f} S={r['S_dP_ann']:+6.1f} | dMCWD_h={r['basin_dMCWD_hydro_mm']:+5.1f} (N={r['N_dMCWD_hydro_mm']:+5.1f}, S={r['S_dMCWD_hydro_mm']:+5.1f})")
    for bn in ["unif_0.5", "unif_1.0", "budyko"]:
        rw = results["hogner_dipoles_416"]["Hogner_8Sv_vs_CESM_N"][bn]
        ru = results["utrack_crossval_416"]["hogner_dipoles"]["Hogner_8Sv_vs_CESM_N"][bn]
        print(f"  Hogner 8Sv {bn:8s}: W26 direct MJJAS={rw['SN_offset_N_MJJAS_pct_direct']:.2f}% (ANN {rw['SN_offset_N_ANN_pct_direct']:.2f}%) / exog MJJAS={rw['SN_offset_N_MJJAS_pct_exog']:.2f}% (ANN {rw['SN_offset_N_ANN_pct_exog']:.2f}%) | "
              f"UT direct MJJAS={ru['SN_offset_N_MJJAS_pct_direct']:.2f}% / exog MJJAS={ru['SN_offset_N_MJJAS_pct_exog']:.2f}%")


if __name__ == "__main__":
    main()
