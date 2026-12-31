"""
Part 2 of PC-000097: Direct Multi-Snapshot Cosmological Test of Kumar et al. (2025,
arXiv:2506.01459 Sec. 4 Caveat) Across All 14 Public FIRE-2 Hydro MW/M31 Hosts
and 7 Matched DM-Only Counterparts.

Quantifies on REAL cosmological simulations (t_lookback = 0 to 4.60 Gyr, 21 snapshots;
converged against 41 snapshots at Delta_t ~ 0.11 Gyr on 3 hosts):
  1. True cosmological plane-thickness c/a(t), r_perp(t), and orbital-pole dispersion
     Delta_sph,7(t) evolution across all 14 FIRE-2 hydro hosts (6 paired ELVIS + 8 isolated),
     contrasting LMC-analog hosts vs non-LMC hosts and Hydro vs matched DM-only (7 pairs).
  2. Direct decomposition of backward-integration error into:
       - M0: Exact true cosmological FIRE-2 trajectories (triaxial, growing, disk, perturbers)
       - M1: Static spherical NFW matched to z=0 host (M_vir, R_vir, r_s), ZERO obs error
             (isolates pure potential-model error omitted by Kumar+2025)
       - M2: Static axisymmetric disk+NFW matched to z=0 host, ZERO obs error
       - M3/M3b/M3c/M3d: Static spherical NFW + per-draw observational-error ladder
             (LVDB DR3+HST stat, 2x stat, +0.017 mas/yr sys floor, and Kumar+25 BI-02)
  3. Plane-epoch lifetime & per-draw error audit across all 10 independent thin-plane
     episodes (c/a <= 0.32, sep >= 0.8 Gyr) + convergence in (snapshot cadence, RK4 dt,
     MC error draws, and satellite selection star.mass vs M_peak vs N=15).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

import json
import time
import numpy as np
import pandas as pd

from plane_metrics import (
    K_PM, G_10, KMS_TO_KPC_GYR, icrs_to_gc_6d, plane_fit_toi, orbital_poles,
    pole_dispersion, integrate_static_orbits,
)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "data")
RES_DIR = os.path.join(os.path.dirname(SCRIPT_DIR), "results")
os.makedirs(RES_DIR, exist_ok=True)

ELVIS_HOSTS = {"Romeo", "Juliet", "Romulus", "Remus", "Thelma", "Louise"}
CLASSICAL_11 = [
    "carina_1", "draco_1", "fornax_1", "leo_1", "leo_2",
    "lmc", "sculptor_1", "sextans_1", "smc", "ursa_minor_1", "sagittarius_1",
]


def load_empirical_mw_classical11_errors():
    """Extract exact empirical LVDB v1.1.3 fractional distance & tangential-velocity errors for classical-11."""
    df = pd.read_csv(os.path.join(DATA_DIR, "dwarf_mw_lvdb_v1.1.3.csv"))
    c11 = df[df["key"].isin(CLASSICAL_11)].copy()
    d = c11["distance"].values
    sig_d = 0.5 * (c11["distance_ep"].fillna(0.05 * c11["distance"]).values + c11["distance_em"].fillna(0.05 * c11["distance"]).values)
    frac_d = sig_d / d
    sig_pm = 0.5 * (0.5 * (c11["pmra_ep"].values + c11["pmra_em"].values)
                    + 0.5 * (c11["pmdec_ep"].values + c11["pmdec_em"].values))
    # Tangential velocity error in km/s from PM error alone + distance error in km/s (approx)
    sig_vtan_pm = K_PM * d * sig_pm
    sig_vlos = c11["vlos_systemic_em"].fillna(1.5).values
    # Sort by Galactocentric distance so radially matched errors are applied to FIRE-2 satellites!
    order = np.argsort(d)
    return {
        "d_sorted_kpc": d[order],
        "frac_d_sorted": frac_d[order],
        "sig_vtan_pm_sorted": sig_vtan_pm[order],
        "sig_vlos_sorted": sig_vlos[order],
        "med_frac_d": float(np.median(frac_d)),
        "med_sig_vtan_pm_kms": float(np.median(sig_vtan_pm)),
        "max_sig_vtan_pm_kms": float(np.max(sig_vtan_pm)),
    }


def apply_mw_obs_errors(rng, pos0, vel0, err_prof, scale=1.0, pm_sys_mas=0.0, fixed_frac_d=None, v_sun_mag=0.0):
    """
    Perturb host-centric (pos0, vel0) of N satellites using realistic radially matched
    MW classical-11 Gaia DR3 + HST distance, PM, and LOS velocity errors (mock observer at 8.12 kpc),
    with optional Gaia systematic PM floor pm_sys_mas (mas/yr) added in quadrature, fixed_frac_d,
    and optional Solar circular reflex velocity v_sun_mag (km/s, e.g. 245.6 km/s).
    """
    N = len(pos0)
    r_mag = np.linalg.norm(pos0, axis=1)
    # Match each satellite's radius to the corresponding quantile of classical-11 errors
    r_ord = np.argsort(r_mag)
    idx_e = np.linspace(0, len(err_prof["frac_d_sorted"]) - 1, N).round().astype(int)
    fd = np.empty(N); svt = np.empty(N); svl = np.empty(N)
    if fixed_frac_d is not None:
        fd[:] = fixed_frac_d
    else:
        fd[r_ord] = err_prof["frac_d_sorted"][idx_e] * scale
    svt[r_ord] = err_prof["sig_vtan_pm_sorted"][idx_e] * scale
    svl[r_ord] = err_prof["sig_vlos_sorted"][idx_e] * scale

    # Observer at random Solar circle point (8.12 kpc in random midplane direction)
    phi_s = rng.uniform(0.0, 2.0 * np.pi)
    r_sun = np.array([8.122 * np.cos(phi_s), 8.122 * np.sin(phi_s), 0.0])
    v_sun = np.array([-v_sun_mag * np.sin(phi_s), v_sun_mag * np.cos(phi_s), 0.0])
    d_vec = pos0 - r_sun[None, :]
    d_mag = np.linalg.norm(d_vec, axis=1)
    if pm_sys_mas > 0.0:
        svt = np.hypot(svt, K_PM * d_mag * pm_sys_mas)
    u_r = d_vec / np.maximum(d_mag[:, None], 1e-6)
    # Build two orthonormal transverse sky vectors e1, e2 perp to u_r
    tmp = np.where(np.abs(u_r[:, 2:3]) < 0.9, np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0]))
    e1 = np.cross(u_r, tmp); e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(u_r, e1)

    # Fractional distance perturbation scales BOTH d_vec AND the heliocentric transverse velocity!
    eps_d = rng.normal(0.0, fd)
    d_obs = d_mag * (1.0 + eps_d)
    pos_obs = r_sun[None, :] + d_obs[:, None] * u_r

    # Decompose heliocentric velocity into LOS + sky-transverse, then add back v_sun
    v_hel = vel0 - v_sun[None, :]
    v_los = np.sum(v_hel * u_r, axis=1)
    v_t1 = np.sum(v_hel * e1, axis=1)
    v_t2 = np.sum(v_hel * e2, axis=1)
    # Distance error scales tangential velocity proportionally, plus independent PM & RV error!
    v_los_obs = v_los + rng.normal(0.0, svl)
    v_t1_obs = v_t1 * (1.0 + eps_d) + rng.normal(0.0, svt)
    v_t2_obs = v_t2 * (1.0 + eps_d) + rng.normal(0.0, svt)
    vel_obs = v_sun[None, :] + v_los_obs[:, None] * u_r + v_t1_obs[:, None] * e1 + v_t2_obs[:, None] * e2
    return pos_obs, vel_obs


def eval_plane_timeseries(pos_t, vel_t, k_tight=7, eval_poles_mask=None):
    """Evaluate c/a, r_perp, Delta_sph_all, Delta_sph_k at each snapshot k (handling any NaN)."""
    n_t = pos_t.shape[0]
    ca = np.full(n_t, np.nan); rp = np.full(n_t, np.nan)
    d_all = np.full(n_t, np.nan); d_k = np.full(n_t, np.nan)
    n_ok = np.zeros(n_t, dtype=int)
    for k in range(n_t):
        ok = np.all(np.isfinite(pos_t[k]), axis=1) & np.all(np.isfinite(vel_t[k]), axis=1)
        n_ok[k] = int(np.sum(ok))
        if n_ok[k] < 5:
            continue
        f = plane_fit_toi(pos_t[k, ok], center_mode="centroid", unweighted=True)
        ca[k] = f["c_over_a"]; rp[k] = f["r_perp_rms"]
        if eval_poles_mask is None or eval_poles_mask[k]:
            poles = orbital_poles(pos_t[k, ok], vel_t[k, ok])
            d_all[k], _, _ = pole_dispersion(poles, k=len(poles))
            d_k[k], _, _ = pole_dispersion(poles, k=min(k_tight, len(poles)))
    return ca, rp, d_all, d_k, n_ok


def analyze_single_host(z, hname, err_prof, n_sat=11, rank_by="star",
                        n_mc=100, dt_gyr=0.002, is_hydro=True, seed=42):
    """Run M0 (true cosmo), M1 (static NFW), M2 (static disk+NFW), M3 (static+MW err), M3_2x on one host."""
    t_lb = z[f"{hname}__t_lookback_gyr"].astype(np.float64)
    r_all = z[f"{hname}__sat_r_phys"].astype(np.float64)  # (n_snaps, ns_all, 3)
    v_all = z[f"{hname}__sat_v_phys"].astype(np.float64)
    mstar = z[f"{hname}__sat_mstar_z0"].astype(np.float64)
    mpeak = z[f"{hname}__sat_mpeak_z0"].astype(np.float64)
    host_mvir = z[f"{hname}__host_mvir"].astype(np.float64)
    host_rvir = z[f"{hname}__host_rvir"].astype(np.float64)
    host_rs = z[f"{hname}__host_rs"].astype(np.float64)
    host_ba = z[f"{hname}__host_ba"].astype(np.float64)
    host_ca = z[f"{hname}__host_ca"].astype(np.float64)

    # Filter satellites tracked cleanly across at least 75% of snapshots (avoid z=0 Rockstar transients)
    frac_tr = np.mean(np.all(np.isfinite(r_all), axis=2), axis=0)
    r0_mag = np.linalg.norm(r_all[0], axis=1)
    elig = np.where((r0_mag >= 15.0) & (r0_mag <= 300.0) & (frac_tr >= 0.75))[0]
    if is_hydro and rank_by == "star":
        has_s = elig[mstar[elig] > 0]
        if len(has_s) >= n_sat:
            sel = has_s[np.argsort(mstar[has_s])[::-1]][:n_sat]
        else:
            sel = elig[np.argsort(mpeak[elig])[::-1]][:n_sat]
    else:
        sel = elig[np.argsort(mpeak[elig])[::-1]][:n_sat]

    r_true = r_all[:, sel, :]
    v_true = v_all[:, sel, :]
    k_tight = min(7, len(sel)) if n_sat == 11 else max(5, int(round(0.64 * len(sel))))

    # Check if host has an LMC-mass satellite (M_peak >= 5e10 Msun or M_star >= 5e8 Msun within 300 kpc)
    max_sat_mpeak = float(np.max(mpeak[elig])) if len(elig) > 0 else 0.0
    max_sat_mstar = float(np.max(mstar[elig])) if (is_hydro and len(elig) > 0) else 0.0
    has_lmc = bool((max_sat_mpeak >= 4.0e10) or (max_sat_mstar >= 4.0e8))

    # Host z=0 NFW parameters
    Mvir0_10 = float(host_mvir[0]) / 1e10
    Rvir0 = float(host_rvir[0])
    rs0 = max(float(host_rs[0]), 5.0)
    c0 = Rvir0 / rs0
    fc0 = np.log(1.0 + c0) - c0 / (1.0 + c0)
    Ms0_10 = Mvir0_10 / fc0

    # M0: True cosmological evolution
    ca_0, rp_0, dall_0, dk_0, nok_0 = eval_plane_timeseries(r_true, v_true, k_tight=k_tight)

    # M1: Static spherical NFW (zero error)
    p0 = r_true[0].copy(); v0 = v_true[0].copy()
    r_m1, v_m1 = integrate_static_orbits(p0, v0, t_lb, dt_gyr, Ms0_10, rs0, 0.0, 1.0, 1.0, 0.0, 1.0)
    ca_1, rp_1, dall_1, dk_1, _ = eval_plane_timeseries(r_m1, v_m1, k_tight=k_tight)

    # M2: Static axisymmetric disk (5e10 Msun MN disk + 0.5e10 bulge) + adjusted NFW conserving M_vir(z=0)
    Md_10 = 5.0 if is_hydro else 0.0
    Mb_10 = 0.5 if is_hydro else 0.0
    Ms_ax_10 = max(Mvir0_10 - Md_10 - Mb_10, 10.0) / fc0
    r_m2, v_m2 = integrate_static_orbits(p0, v0, t_lb, dt_gyr, Ms_ax_10, rs0, Md_10, 3.0, 0.30, Mb_10, 0.7)
    ca_2, rp_2, dall_2, dk_2, _ = eval_plane_timeseries(r_m2, v_m2, k_tight=k_tight)

    # Direct orbital divergence |r_M1 - r_true| and orbital-pole drift |angle(L_M1, L_true)|
    dr_m1_true = np.full(len(t_lb), np.nan)
    dthL_m1_true = np.full(len(t_lb), np.nan)
    dr_m2_true = np.full(len(t_lb), np.nan)
    for k in range(len(t_lb)):
        ok = np.all(np.isfinite(r_true[k]), axis=1)
        if np.sum(ok) >= 5:
            dr_m1_true[k] = float(np.median(np.linalg.norm(r_m1[k, ok] - r_true[k, ok], axis=1)))
            dr_m2_true[k] = float(np.median(np.linalg.norm(r_m2[k, ok] - r_true[k, ok], axis=1)))
            L0 = orbital_poles(r_true[k, ok], v_true[k, ok])
            L1 = orbital_poles(r_m1[k, ok], v_m1[k, ok])
            dthL_m1_true[k] = float(np.median(np.rad2deg(np.arccos(np.clip(np.sum(L0 * L1, axis=1), -1.0, 1.0)))))

    # M3 (Static NFW + realistic MW Gaia DR3+HST errors) and M3_2x (2x errors)
    # Evaluate poles at key lookback indices (closest to 0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0 Gyr) for speed
    key_t = [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]
    key_idx = [int(np.argmin(np.abs(t_lb - tk))) for tk in key_t]
    pole_mask = np.zeros(len(t_lb), dtype=bool)
    pole_mask[key_idx] = True

    h_seed = sum((idx_c + 1) * ord(ch) for idx_c, ch in enumerate(hname)) % 10000
    rng = np.random.default_rng(seed + h_seed)
    mc_out = {}
    for m_lbl, sc in [("M3_static_MWerr1x", 1.0), ("M3b_static_MWerr2x", 2.0)]:
        ca_mc = np.empty((n_mc, len(t_lb)))
        rp_mc = np.empty((n_mc, len(t_lb)))
        dk_mc = np.full((n_mc, len(t_lb)), np.nan)
        for m in range(n_mc):
            pm, vm = apply_mw_obs_errors(rng, p0, v0, err_prof, scale=sc)
            rm, vmo = integrate_static_orbits(pm, vm, t_lb, dt_gyr, Ms0_10, rs0, 0.0, 1.0, 1.0, 0.0, 1.0)
            c_m, r_m, _, d_m, _ = eval_plane_timeseries(rm, vmo, k_tight=k_tight, eval_poles_mask=pole_mask)
            ca_mc[m] = c_m; rp_mc[m] = r_m; dk_mc[m] = d_m
        mc_out[m_lbl] = {
            "ca_med": [round(float(x), 4) for x in np.median(ca_mc, axis=0)],
            "rp_med": [round(float(x), 2) for x in np.median(rp_mc, axis=0)],
            "dk_med_key": [round(float(np.nanmedian(dk_mc[:, i])), 2) for i in key_idx],
            "ca_key": [round(float(np.median(ca_mc[:, i])), 4) for i in key_idx],
            "rp_key": [round(float(np.median(rp_mc[:, i])), 2) for i in key_idx],
            "ca_p16_key": [round(float(np.percentile(ca_mc[:, i], 16)), 4) for i in key_idx],
            "ca_p84_key": [round(float(np.percentile(ca_mc[:, i], 84)), 4) for i in key_idx],
            "per_draw_med_abs_dca_vs_M1_key": [round(float(np.median(np.abs(ca_mc[:, i] - ca_1[i]))), 4) for i in key_idx],
            "per_draw_med_abs_drp_vs_M1_key": [round(float(np.median(np.abs(rp_mc[:, i] - rp_1[i]))), 2) for i in key_idx],
            "per_draw_med_abs_dca_vs_M0_key": [round(float(np.median(np.abs(ca_mc[:, i] - ca_0[i]))), 4) for i in key_idx],
            "per_draw_med_abs_drp_vs_M0_key": [round(float(np.median(np.abs(rp_mc[:, i] - rp_0[i]))), 2) for i in key_idx],
        }

    # Lifetime helper (time until c/a exceeds max(0.35, 1.35*c/a(0)) or fixed 0.35)
    def first_gt(arr, thresh):
        w = np.where(np.isfinite(arr) & (arr > thresh))[0]
        return round(float(t_lb[w[0]]), 2) if len(w) > 0 else round(float(t_lb[-1]), 2)

    mass_growth = float(host_mvir[0] / max(host_mvir[-1], 1e8))
    return {
        "host": hname, "is_hydro": is_hydro, "paired_LG": hname in ELVIS_HOSTS,
        "has_LMC_analog": has_lmc,
        "Mvir_z0_1e12": round(Mvir0_10 / 100.0, 3),
        "Rvir_z0_kpc": round(Rvir0, 1),
        "c_nfw_z0": round(c0, 2),
        "host_ba_z0": round(float(host_ba[0]), 3),
        "host_ca_z0": round(float(host_ca[0]), 3),
        "mass_growth_0_to_4p6Gyr": round(mass_growth, 3),
        "max_sat_Mpeak_1e10": round(max_sat_mpeak / 1e10, 2),
        "max_sat_Mstar_1e8": round(max_sat_mstar / 1e8, 2),
        "n_sat": int(len(sel)),
        "t_key_gyr": [round(float(t_lb[i]), 2) for i in key_idx],
        "M0_true": {
            "ca_all": [round(float(x), 4) if np.isfinite(x) else None for x in ca_0],
            "rp_all": [round(float(x), 2) if np.isfinite(x) else None for x in rp_0],
            "dk_all": [round(float(x), 2) if np.isfinite(x) else None for x in dk_0],
            "ca_key": [round(float(ca_0[i]), 4) for i in key_idx],
            "rp_key": [round(float(rp_0[i]), 2) for i in key_idx],
            "dk_key": [round(float(dk_0[i]), 2) for i in key_idx],
            "min_ca_ever": round(float(np.nanmin(ca_0)), 4),
            "min_dk_ever": round(float(np.nanmin(dk_0)), 2),
            "frac_time_ca_le_0p30": round(float(np.nanmean(ca_0 <= 0.30)), 3),
            "frac_time_dk_le_35": round(float(np.nanmean(dk_0 <= 35.0)), 3),
        },
        "M1_static_sph": {
            "ca_key": [round(float(ca_1[i]), 4) for i in key_idx],
            "rp_key": [round(float(rp_1[i]), 2) for i in key_idx],
            "dk_key": [round(float(dk_1[i]), 2) for i in key_idx],
            "abs_dca_vs_true_key": [round(float(abs(ca_1[i] - ca_0[i])), 4) for i in key_idx],
            "abs_drp_vs_true_key": [round(float(abs(rp_1[i] - rp_0[i])), 2) for i in key_idx],
            "med_dr_vs_true_kpc_key": [round(float(dr_m1_true[i]), 1) for i in key_idx],
            "med_dthL_vs_true_deg_key": [round(float(dthL_m1_true[i]), 1) for i in key_idx],
        },
        "M2_static_disk": {
            "ca_key": [round(float(ca_2[i]), 4) for i in key_idx],
            "rp_key": [round(float(rp_2[i]), 2) for i in key_idx],
            "dk_key": [round(float(dk_2[i]), 2) for i in key_idx],
            "med_dr_vs_true_kpc_key": [round(float(dr_m2_true[i]), 1) for i in key_idx],
        },
        "M3_static_MWerr1x": mc_out["M3_static_MWerr1x"],
        "M3b_static_MWerr2x": mc_out["M3b_static_MWerr2x"],
    }


def scan_thin_plane_epochs_and_lifetimes(z, hosts, err_prof, n_mc=60, seed=123, v_sun_mag=0.0):
    """
    THE DIRECT KUMAR+2025 TEST ON REAL COSMOLOGICAL PLANES:
    Across all 14 FIRE-2 hydro hosts x snapshots with t_lb <= 2.3 Gyr (so >= 2.0 Gyr of true
    earlier cosmological history exists!), identify every thin-plane epoch (c/a <= 0.32).
    From each thin-plane epoch t_0, compare TRUE cosmological evolution over [t_0, t_0 + 2.0 Gyr]
    against (M1) static spherical NFW (zero error), (M2) static disk+bulge+NFW (zero error), and
    per-draw observational-error rungs (M3_DR3stat, M3_2xstat, M3c_DR3sys17, M3d_Kumar040_5pct).
    """
    rng = np.random.default_rng(seed)
    episodes = []
    rung_keys = ["M3_DR3stat", "M3_2xstat", "M3c_DR3sys17", "M3d_Kumar040_5pct"]
    pooled_raw = {
        rk: {"dca1": [], "dca2": [], "drp1": [], "drp2": [], "ddk2": [],
             "dca2_vs_M0": [], "drp2_vs_M0": [],
             "tau35": [], "shorter_M1": [], "shorter_M0": []}
        for rk in rung_keys
    }
    pot_raw = {"dca1": [], "dca2": [], "drp1": [], "drp2": [], "ddk2": [], "m2_dca2": [], "m2_drp2": [], "tau_M0": [], "tau_M1": []}
    for h in hosts:
        t_lb = z[f"{h}__t_lookback_gyr"].astype(np.float64)
        r_all = z[f"{h}__sat_r_phys"].astype(np.float64)
        v_all = z[f"{h}__sat_v_phys"].astype(np.float64)
        mstar = z[f"{h}__sat_mstar_z0"].astype(np.float64)
        mpeak = z[f"{h}__sat_mpeak_z0"].astype(np.float64)
        host_mvir = z[f"{h}__host_mvir"].astype(np.float64)
        host_rvir = z[f"{h}__host_rvir"].astype(np.float64)
        host_rs = z[f"{h}__host_rs"].astype(np.float64)

        frac_tr = np.mean(np.all(np.isfinite(r_all), axis=2), axis=0)
        r0_mag = np.linalg.norm(r_all[0], axis=1)
        elig = np.where((r0_mag >= 15.0) & (r0_mag <= 300.0) & (frac_tr >= 0.85))[0]
        has_s = elig[mstar[elig] > 0]
        sel = has_s[np.argsort(mstar[has_s])[::-1]][:11] if len(has_s) >= 11 else elig[:11]
        rt = r_all[:, sel, :]; vt = v_all[:, sel, :]

        # Pick local-minimum thin-plane snapshots with c/a <= 0.32 and t_lb <= 2.3 Gyr (separated by >= 0.8 Gyr)
        ca_series = np.array([plane_fit_toi(rt[k], "centroid")["c_over_a"] if np.all(np.isfinite(rt[k])) else 1.0
                              for k in range(len(t_lb))])
        chosen_ks = []
        for k in np.argsort(ca_series):
            if ca_series[k] > 0.32 or t_lb[k] > 2.3:
                continue
            if all(abs(t_lb[k] - t_lb[kc]) >= 0.8 for kc in chosen_ks):
                chosen_ks.append(int(k))

        for k0 in chosen_ks:
            # Evaluate backward window [t_lb[k0], t_lb[k0] + 2.0 Gyr]
            sub_ks = [k for k in range(k0, len(t_lb)) if (t_lb[k] - t_lb[k0]) <= 2.25]
            dt_rel = t_lb[sub_ks] - t_lb[k0]
            if dt_rel[-1] < 1.8:
                continue
            p_start = rt[k0].copy(); v_start = vt[k0].copy()
            M_10 = float(host_mvir[k0]) / 1e10
            R_v = float(host_rvir[k0]); rs_v = max(float(host_rs[k0]), 5.0)
            c_v = R_v / rs_v; fc_v = np.log(1.0 + c_v) - c_v / (1.0 + c_v)
            Ms_10 = M_10 / fc_v

            ca_true, rp_true, _, dk_true, _ = eval_plane_timeseries(rt[sub_ks], vt[sub_ks], k_tight=7)
            r_s1, v_s1 = integrate_static_orbits(p_start, v_start, dt_rel, 0.002, Ms_10, rs_v, 0.0, 1.0, 1.0, 0.0, 1.0)
            ca_s1, rp_s1, _, dk_s1, _ = eval_plane_timeseries(r_s1, v_s1, k_tight=7)
            # Also evaluate static axisymmetric disk+bulge+NFW (M2) to test whether static baryons fix the error
            Ms_ax_e = max(M_10 - 5.5, 10.0) / fc_v
            r_s2, v_s2 = integrate_static_orbits(p_start, v_start, dt_rel, 0.002, Ms_ax_e, rs_v, 5.0, 3.0, 0.30, 0.5, 0.7)
            ca_s2, rp_s2, _, _, _ = eval_plane_timeseries(r_s2, v_s2, k_tight=7, eval_poles_mask=np.zeros(len(dt_rel), dtype=bool))

            # MC across exact observational-error ladder (bridging LVDB DR3+HST -> Gaia DR3 sys -> Kumar+25 BI-02!):
            #   M3_stat:     exact LVDB v1.1.3 classical-11 statistical errors (med 3.1 km/s, 2.5% d)
            #   M3_2x:       2x statistical errors
            #   M3_sys17:    LVDB stat + 0.017 mas/yr Gaia DR3 systematic floor (Lindegren+21 / Battaglia+22)
            #   M3_Kumar040: Kumar+25 BI-02 smallest non-zero grid (0.040 mas/yr PM + 5% distance!)
            ca_m3 = np.empty((n_mc, len(dt_rel))); rp_m3 = np.empty((n_mc, len(dt_rel)))
            ca_m3_2x = np.empty((n_mc, len(dt_rel))); rp_m3_2x = np.empty((n_mc, len(dt_rel)))
            ca_sys17 = np.empty((n_mc, len(dt_rel))); rp_sys17 = np.empty((n_mc, len(dt_rel)))
            ca_k040 = np.empty((n_mc, len(dt_rel))); rp_k040 = np.empty((n_mc, len(dt_rel)))
            dk_m3_0 = np.empty(n_mc); dk_m3_2x_0 = np.empty(n_mc)
            dk_sys17_0 = np.empty(n_mc); dk_k040_0 = np.empty(n_mc)
            pmask_0 = np.zeros(len(dt_rel), dtype=bool); pmask_0[0] = True
            for m in range(n_mc):
                for sc_v, pms, ffd, acc_c, acc_r, acc_d in [
                    (1.0, 0.0,   None, ca_m3,    rp_m3,    dk_m3_0),
                    (2.0, 0.0,   None, ca_m3_2x, rp_m3_2x, dk_m3_2x_0),
                    (1.0, 0.017, None, ca_sys17, rp_sys17, dk_sys17_0),
                    (0.0, 0.040, 0.05, ca_k040,  rp_k040,  dk_k040_0),
                ]:
                    pmi, vmi = apply_mw_obs_errors(rng, p_start, v_start, err_prof, scale=sc_v, pm_sys_mas=pms, fixed_frac_d=ffd, v_sun_mag=v_sun_mag)
                    rmi, vmio = integrate_static_orbits(pmi, vmi, dt_rel, 0.002, Ms_10, rs_v, 0.0, 1.0, 1.0, 0.0, 1.0)
                    ci, ri, _, di, _ = eval_plane_timeseries(rmi, vmio, k_tight=7, eval_poles_mask=pmask_0)
                    acc_c[m] = ci; acc_r[m] = ri; acc_d[m] = di[0]

            def lifetime(arr, thresh=0.35):
                w = np.where(arr > thresh)[0]
                return float(dt_rel[w[0]]) if len(w) > 0 else float(dt_rel[-1])

            i1 = int(np.argmin(np.abs(dt_rel - 1.0)))
            i2 = int(np.argmin(np.abs(dt_rel - 2.0)))
            tau_m0 = lifetime(ca_true)
            tau_m1 = lifetime(ca_s1)
            pot_dca1_e = float(abs(ca_s1[i1] - ca_true[i1]))
            pot_dca2_e = float(abs(ca_s1[i2] - ca_true[i2]))
            pot_drp1_e = float(abs(rp_s1[i1] - rp_true[i1]))
            pot_drp2_e = float(abs(rp_s1[i2] - rp_true[i2]))
            pot_ddk2_e = float(abs(dk_s1[i2] - dk_true[i2]))
            pot_raw["dca1"].append(pot_dca1_e); pot_raw["dca2"].append(pot_dca2_e)
            pot_raw["drp1"].append(pot_drp1_e); pot_raw["drp2"].append(pot_drp2_e)
            pot_raw["ddk2"].append(pot_ddk2_e)
            pot_raw["m2_dca2"].append(float(abs(ca_s2[i2] - ca_true[i2])))
            pot_raw["m2_drp2"].append(float(abs(rp_s2[i2] - rp_true[i2])))
            pot_raw["tau_M0"].append(tau_m0); pot_raw["tau_M1"].append(tau_m1)

            per_draw_ep = {}
            for rk, ca_arr, rp_arr, dk_arr in [
                ("M3_DR3stat", ca_m3, rp_m3, dk_m3_0),
                ("M3_2xstat", ca_m3_2x, rp_m3_2x, dk_m3_2x_0),
                ("M3c_DR3sys17", ca_sys17, rp_sys17, dk_sys17_0),
                ("M3d_Kumar040_5pct", ca_k040, rp_k040, dk_k040_0),
            ]:
                dca1 = np.abs(ca_arr[:, i1] - ca_s1[i1])
                dca2 = np.abs(ca_arr[:, i2] - ca_s1[i2])
                drp1 = np.abs(rp_arr[:, i1] - rp_s1[i1])
                drp2 = np.abs(rp_arr[:, i2] - rp_s1[i2])
                ddk2 = np.abs(dk_arr - dk_s1[i2])
                dca2_m0 = np.abs(ca_arr[:, i2] - ca_true[i2])
                drp2_m0 = np.abs(rp_arr[:, i2] - rp_true[i2])
                taus = np.array([lifetime(ca_arr[m]) for m in range(n_mc)])
                pooled_raw[rk]["dca1"].extend(dca1); pooled_raw[rk]["dca2"].extend(dca2)
                pooled_raw[rk]["drp1"].extend(drp1); pooled_raw[rk]["drp2"].extend(drp2)
                pooled_raw[rk]["ddk2"].extend(ddk2)
                pooled_raw[rk]["dca2_vs_M0"].extend(dca2_m0); pooled_raw[rk]["drp2_vs_M0"].extend(drp2_m0)
                pooled_raw[rk]["tau35"].extend(taus)
                pooled_raw[rk]["shorter_M1"].extend(taus < tau_m1)
                pooled_raw[rk]["shorter_M0"].extend(taus < tau_m0)
                tq16, tq50, tq84 = np.percentile(taus, [16, 50, 84])
                per_draw_ep[rk] = {
                    "med_abs_dca_1Gyr_vs_M1": round(float(np.median(dca1)), 4),
                    "med_abs_dca_2Gyr_vs_M1": round(float(np.median(dca2)), 4),
                    "p68_abs_dca_2Gyr_vs_M1": round(float(np.percentile(dca2, 68.27)), 4),
                    "rms_abs_dca_2Gyr_vs_M1": round(float(np.sqrt(np.mean(dca2**2))), 4),
                    "med_abs_drp_1Gyr_vs_M1": round(float(np.median(drp1)), 2),
                    "med_abs_drp_2Gyr_vs_M1": round(float(np.median(drp2)), 2),
                    "p68_abs_drp_2Gyr_vs_M1": round(float(np.percentile(drp2, 68.27)), 2),
                    "rms_abs_drp_2Gyr_vs_M1": round(float(np.sqrt(np.mean(drp2**2))), 2),
                    "med_abs_ddk7_2Gyr_vs_M1": round(float(np.median(ddk2)), 2),
                    "med_abs_dca_2Gyr_vs_M0": round(float(np.median(dca2_m0)), 4),
                    "med_abs_drp_2Gyr_vs_M0": round(float(np.median(drp2_m0)), 2),
                    "tau35_p16_50_84": [round(float(tq16), 2), round(float(tq50), 2), round(float(tq84), 2)],
                    "frac_tau35_shorter_M1": round(float(np.mean(taus < tau_m1)), 3),
                    "frac_tau35_shorter_M0": round(float(np.mean(taus < tau_m0)), 3),
                }

            episodes.append({
                "host": h, "t0_lb_gyr": round(float(t_lb[k0]), 2),
                "ca_0": round(float(ca_true[0]), 3), "rp_0_kpc": round(float(rp_true[0]), 1),
                "dk7_0_deg": round(float(dk_true[0]), 1),
                # Order: [True(M0), Static(M1), M3_stat, M3_2x, M3_sys17, M3_Kumar040]
                "dk7_1Gyr_ladder": [round(float(dk_true[i1]), 1), round(float(dk_s1[i1]), 1),
                                    round(float(np.median(dk_m3_0)), 1), round(float(np.median(dk_m3_2x_0)), 1),
                                    round(float(np.median(dk_sys17_0)), 1), round(float(np.median(dk_k040_0)), 1)],
                "dk7_2Gyr_ladder": [round(float(dk_true[i2]), 1), round(float(dk_s1[i2]), 1),
                                    round(float(np.median(dk_m3_0)), 1), round(float(np.median(dk_m3_2x_0)), 1),
                                    round(float(np.median(dk_sys17_0)), 1), round(float(np.median(dk_k040_0)), 1)],
                "ca_1Gyr_ladder": [round(float(ca_true[i1]), 3), round(float(ca_s1[i1]), 3),
                                   round(float(np.median(ca_m3[:, i1])), 3), round(float(np.median(ca_m3_2x[:, i1])), 3),
                                   round(float(np.median(ca_sys17[:, i1])), 3), round(float(np.median(ca_k040[:, i1])), 3)],
                "ca_2Gyr_ladder": [round(float(ca_true[i2]), 3), round(float(ca_s1[i2]), 3),
                                   round(float(np.median(ca_m3[:, i2])), 3), round(float(np.median(ca_m3_2x[:, i2])), 3),
                                   round(float(np.median(ca_sys17[:, i2])), 3), round(float(np.median(ca_k040[:, i2])), 3)],
                "rp_1Gyr_ladder": [round(float(rp_true[i1]), 1), round(float(rp_s1[i1]), 1),
                                   round(float(np.median(rp_m3[:, i1])), 1), round(float(np.median(rp_m3_2x[:, i1])), 1),
                                   round(float(np.median(rp_sys17[:, i1])), 1), round(float(np.median(rp_k040[:, i1])), 1)],
                "rp_2Gyr_ladder": [round(float(rp_true[i2]), 1), round(float(rp_s1[i2]), 1),
                                   round(float(np.median(rp_m3[:, i2])), 1), round(float(np.median(rp_m3_2x[:, i2])), 1),
                                   round(float(np.median(rp_sys17[:, i2])), 1), round(float(np.median(rp_k040[:, i2])), 1)],
                "tau35_ladder": [round(tau_m0, 2), round(tau_m1, 2),
                                 round(lifetime(np.median(ca_m3, axis=0)), 2), round(lifetime(np.median(ca_m3_2x, axis=0)), 2),
                                 round(lifetime(np.median(ca_sys17, axis=0)), 2), round(lifetime(np.median(ca_k040, axis=0)), 2)],
                "pot_abs_err_1_2Gyr": {
                    "dca_1Gyr": round(pot_dca1_e, 4), "dca_2Gyr": round(pot_dca2_e, 4),
                    "drp_1Gyr": round(pot_drp1_e, 2), "drp_2Gyr": round(pot_drp2_e, 2),
                },
                "per_draw_errors": per_draw_ep,
            })
    return episodes, pot_raw, pooled_raw


def integrate_growing_nfw_orbits(pos0, vel0, t_eval_lb_gyr, t_grid_lb, mvir_t, rvir_t, rs_t, m_scale=1.0, dt_gyr=0.002):
    """
    Backward RK4 integration in a time-evolving spherical NFW halo interpolating
    (M_vir(t), R_vir(t), r_s(t)) linearly in lookback time, with optional total-mass scale m_scale.
    Matches integrate_static_orbits to <1e-12 when host parameters are held constant.
    """
    conv = KMS_TO_KPC_GYR
    n_eval = len(t_eval_lb_gyr)
    N = pos0.shape[0]
    pos_out = np.empty((n_eval, N, 3))
    vel_out = np.empty((n_eval, N, 3))
    pos_out[0] = pos0
    vel_out[0] = vel0
    p = pos0.astype(np.float64).copy()
    v = vel0.astype(np.float64).copy()
    r_sc = m_scale ** (1.0 / 3.0)

    def acc_t(x, t_lb_val):
        m10 = float(np.interp(t_lb_val, t_grid_lb, mvir_t)) * m_scale / 1e10
        rv = float(np.interp(t_lb_val, t_grid_lb, rvir_t)) * r_sc
        rs = max(float(np.interp(t_lb_val, t_grid_lb, rs_t)), 5.0)
        c = rv / rs
        fc = np.log(1.0 + c) - c / (1.0 + c)
        Ms = m10 / fc
        r2 = np.sum(x * x, axis=1)
        r = np.sqrt(r2 + 1e-12)
        u = r / rs
        m_enc = Ms * (np.log(1.0 + u) - u / (1.0 + u))
        return (-G_10 * m_enc / (r2 * r + 1e-12))[:, None] * x

    t_cur = 0.0
    for k in range(1, n_eval):
        t_target = float(t_eval_lb_gyr[k])
        rem = t_target - t_cur
        n_sub = max(1, int(np.ceil(rem / dt_gyr)))
        h = -rem / n_sub  # negative step: integrating backward in physical time (forward in lookback time!)
        dt_lb = rem / n_sub
        for _ in range(n_sub):
            a1 = acc_t(p, t_cur)
            k1x = conv * v; k1v = conv * a1
            a2 = acc_t(p + 0.5 * h * k1x, t_cur + 0.5 * dt_lb)
            k2x = conv * (v + 0.5 * h * k1v); k2v = conv * a2
            a3 = acc_t(p + 0.5 * h * k2x, t_cur + 0.5 * dt_lb)
            k3x = conv * (v + 0.5 * h * k2v); k3v = conv * a3
            a4 = acc_t(p + h * k3x, t_cur + dt_lb)
            k4x = conv * (v + h * k3v); k4v = conv * a4
            p += (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
            v += (h / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
            t_cur += dt_lb
        t_cur = t_target
        pos_out[k] = p
        vel_out[k] = v
    return pos_out, vel_out


def run_baryon_corrected_mass_audit(z_hy, z_dm, z_fn, hydro_hosts, err_prof, n_mc_ep=80, seed=123):
    """
    Isolate the FIRE-2 rockstar_dm dark-matter-only mass deficit (~15-20% omitted baryons):
      1. Direct M_vir,Hydro/M_vir,DMO ratio (7 matched pairs) & finite-diff a_true/a_NFW(M_vir,DM)
      2. 14-host comparison of M1_DM, M1_growing_DM, M1_tot_1p20M, M1_growing_1p20M, M2_baryon_add
      3. 7-pair Hydro vs DMO 2 Gyr orbit divergence dr_2Gyr before and after restoring baryons
      4. 10 thin-plane episodes per-draw error ladder inside M1_tot_1p20M & M2_baryon_add + m12c tau_0.35.
    """
    iso7 = ["m12b", "m12c", "m12f", "m12i", "m12m", "m12r", "m12w"]
    mvir_ratios = {}
    if z_dm is not None:
        for h in iso7:
            mvir_ratios[h] = round(float(z_hy[f"{h}__host_mvir"][0]) / float(z_dm[f"{h}_dmo__host_mvir"][0]), 3)
    accel_diag = {}
    if z_fn is not None and z_dm is not None:
        for tag, zobj, hlist, n_win in [
            ("hydro_41snap", z_fn, ["m12b", "m12f", "m12i"], 8),
            ("dmo_21snap", z_dm, ["m12b_dmo", "m12f_dmo", "m12i_dmo"], 4),
        ]:
            accel_diag[tag] = {}
            for h in hlist:
                t_lb = zobj[f"{h}__t_lookback_gyr"].astype(np.float64)
                r = zobj[f"{h}__sat_r_phys"].astype(np.float64)
                v = zobj[f"{h}__sat_v_phys"].astype(np.float64)
                m10 = float(zobj[f"{h}__host_mvir"][0]) / 1e10
                rv = float(zobj[f"{h}__host_rvir"][0])
                rs = max(float(zobj[f"{h}__host_rs"][0]), 5.0)
                c = rv / rs; fc = np.log(1.0 + c) - c / (1.0 + c); Ms = m10 / fc
                rats = []
                for k in range(n_win):
                    dt = t_lb[k + 1] - t_lb[k]
                    if dt <= 0:
                        continue
                    rm = 0.5 * (r[k] + r[k + 1])
                    rmag = np.linalg.norm(rm, axis=1)
                    a_num = (v[k] - v[k + 1]) / (dt * KMS_TO_KPC_GYR)
                    a_rad_true = -np.sum(a_num * rm, axis=1) / np.maximum(rmag, 1e-6)
                    u = rmag / rs
                    a_rad_nfw = G_10 * (Ms * (np.log(1.0 + u) - u / (1.0 + u))) / np.maximum(rmag**2, 1e-6)
                    ok = (rmag >= 40.0) & (rmag <= 250.0) & np.isfinite(a_rad_true) & (a_rad_nfw > 0)
                    rats.extend((a_rad_true[ok] / a_rad_nfw[ok]).tolist())
                accel_diag[tag][h] = {"med_a_true_over_a_NFW_DM": round(float(np.median(rats)), 3), "n_samples": int(len(rats))}

    # 14-host comparison across static/growing and DM-only/baryon-corrected potentials
    modes_14 = ["M1_DM", "M1_growing_DM", "M1_tot_1p20M", "M1_growing_1p20M", "M2_baryon_add"]
    all14_comp = {}
    hy7_dr_map = {m: {} for m in ["M1_DM", "M1_tot_1p20M", "M2_baryon_add"]}
    for mode in modes_14:
        res_t = {ti: {"dca": [], "drp": [], "rpr": [], "rr": [], "dr": []} for ti in [1.0, 2.0, 3.0]}
        for h in hydro_hosts:
            t_lb = z_hy[f"{h}__t_lookback_gyr"].astype(np.float64)
            r_all = z_hy[f"{h}__sat_r_phys"].astype(np.float64)
            v_all = z_hy[f"{h}__sat_v_phys"].astype(np.float64)
            mstar = z_hy[f"{h}__sat_mstar_z0"].astype(np.float64)
            mpeak = z_hy[f"{h}__sat_mpeak_z0"].astype(np.float64)
            hmvir = z_hy[f"{h}__host_mvir"].astype(np.float64)
            hrvir = z_hy[f"{h}__host_rvir"].astype(np.float64)
            hrs = z_hy[f"{h}__host_rs"].astype(np.float64)
            frac_tr = np.mean(np.all(np.isfinite(r_all), axis=2), axis=0)
            r0_mag = np.linalg.norm(r_all[0], axis=1)
            elig = np.where((r0_mag >= 15.0) & (r0_mag <= 300.0) & (frac_tr >= 0.75))[0]
            has_s = elig[mstar[elig] > 0]
            sel = has_s[np.argsort(mstar[has_s])[::-1]][:11] if len(has_s) >= 11 else elig[np.argsort(mpeak[elig])[::-1]][:11]
            rt = r_all[:, sel, :]; vt = v_all[:, sel, :]
            M0 = float(hmvir[0]) / 1e10; R0 = float(hrvir[0]); rs0 = max(float(hrs[0]), 5.0)
            c0 = R0 / rs0; fc0 = np.log(1.0 + c0) - c0 / (1.0 + c0)
            if mode == "M1_DM":
                rm, _ = integrate_static_orbits(rt[0], vt[0], t_lb, 0.002, M0 / fc0, rs0, 0.0, 1.0, 1.0, 0.0, 1.0)
            elif mode == "M1_growing_DM":
                rm, _ = integrate_growing_nfw_orbits(rt[0], vt[0], t_lb, t_lb, hmvir, hrvir, hrs, m_scale=1.0, dt_gyr=0.002)
            elif mode == "M1_tot_1p20M":
                c1 = (R0 * (1.20**(1.0 / 3.0))) / rs0; fc1 = np.log(1.0 + c1) - c1 / (1.0 + c1)
                rm, _ = integrate_static_orbits(rt[0], vt[0], t_lb, 0.002, (1.20 * M0) / fc1, rs0, 0.0, 1.0, 1.0, 0.0, 1.0)
            elif mode == "M1_growing_1p20M":
                rm, _ = integrate_growing_nfw_orbits(rt[0], vt[0], t_lb, t_lb, hmvir, hrvir, hrs, m_scale=1.20, dt_gyr=0.002)
            else:
                c1 = (R0 * (1.10**(1.0 / 3.0))) / rs0; fc1 = np.log(1.0 + c1) - c1 / (1.0 + c1)
                rm, _ = integrate_static_orbits(rt[0], vt[0], t_lb, 0.002, (1.10 * M0) / fc1, rs0, 5.5, 3.0, 0.30, 0.5, 0.7)
            for ti in [1.0, 2.0, 3.0]:
                ik = int(np.argmin(np.abs(t_lb - ti)))
                ok = np.all(np.isfinite(rt[ik]), axis=1)
                f0 = plane_fit_toi(rt[ik, ok], "centroid")
                fm = plane_fit_toi(rm[ik, ok], "centroid")
                dr_med = float(np.median(np.linalg.norm(rm[ik, ok] - rt[ik, ok], axis=1)))
                res_t[ti]["dca"].append(abs(fm["c_over_a"] - f0["c_over_a"]))
                res_t[ti]["drp"].append(abs(fm["r_perp_rms"] - f0["r_perp_rms"]))
                res_t[ti]["rpr"].append(fm["r_perp_rms"] / f0["r_perp_rms"])
                res_t[ti]["rr"].append(float(np.median(np.linalg.norm(rm[ik, ok], axis=1) / np.linalg.norm(rt[ik, ok], axis=1))))
                res_t[ti]["dr"].append(dr_med)
                if ti == 2.0 and mode in hy7_dr_map and h in iso7:
                    hy7_dr_map[mode][h] = round(dr_med, 1)
        all14_comp[mode] = {
            "med_abs_dca_2Gyr": round(float(np.median(res_t[2.0]["dca"])), 4),
            "med_abs_drp_2Gyr_kpc": round(float(np.median(res_t[2.0]["drp"])), 2),
            "med_rp_over_rp0_1_2_3Gyr": [round(float(np.median(res_t[ti]["rpr"])), 3) for ti in [1.0, 2.0, 3.0]],
            "med_r_over_r0_2Gyr": round(float(np.median(res_t[2.0]["rr"])), 3),
            "med_dr_1_2_3Gyr_kpc": [round(float(np.median(res_t[ti]["dr"])), 1) for ti in [1.0, 2.0, 3.0]],
        }

    # Matched DMO 7-host radial bias & 2 Gyr orbit divergence comparison
    dmo7_summary = {}
    hy_vs_dmo_dr2 = {}
    if z_dm is not None:
        rprs_d, rrs_d, drs_d = {1.0: [], 2.0: [], 3.0: []}, {1.0: [], 2.0: [], 3.0: []}, {1.0: [], 2.0: [], 3.0: []}
        dmo_dr2_map = {}
        for h in iso7:
            hd = f"{h}_dmo"
            t_lb = z_dm[f"{hd}__t_lookback_gyr"].astype(np.float64)
            r_all = z_dm[f"{hd}__sat_r_phys"].astype(np.float64)
            v_all = z_dm[f"{hd}__sat_v_phys"].astype(np.float64)
            mpeak = z_dm[f"{hd}__sat_mpeak_z0"].astype(np.float64)
            hmvir = z_dm[f"{hd}__host_mvir"].astype(np.float64)
            hrvir = z_dm[f"{hd}__host_rvir"].astype(np.float64)
            hrs = z_dm[f"{hd}__host_rs"].astype(np.float64)
            frac_tr = np.mean(np.all(np.isfinite(r_all), axis=2), axis=0)
            r0_mag = np.linalg.norm(r_all[0], axis=1)
            elig = np.where((r0_mag >= 15.0) & (r0_mag <= 300.0) & (frac_tr >= 0.75))[0]
            sel = elig[np.argsort(mpeak[elig])[::-1]][:11]
            rt = r_all[:, sel, :]; vt = v_all[:, sel, :]
            M0 = float(hmvir[0]) / 1e10; R0 = float(hrvir[0]); rs0 = max(float(hrs[0]), 5.0)
            c0 = R0 / rs0; fc0 = np.log(1.0 + c0) - c0 / (1.0 + c0)
            rm, _ = integrate_static_orbits(rt[0], vt[0], t_lb, 0.002, M0 / fc0, rs0, 0.0, 1.0, 1.0, 0.0, 1.0)
            for ti in [1.0, 2.0, 3.0]:
                ik = int(np.argmin(np.abs(t_lb - ti)))
                ok = np.all(np.isfinite(rt[ik]), axis=1)
                f0 = plane_fit_toi(rt[ik, ok], "centroid"); fm = plane_fit_toi(rm[ik, ok], "centroid")
                dr_m = float(np.median(np.linalg.norm(rm[ik, ok] - rt[ik, ok], axis=1)))
                rprs_d[ti].append(fm["r_perp_rms"] / f0["r_perp_rms"])
                rrs_d[ti].append(float(np.median(np.linalg.norm(rm[ik, ok], axis=1) / np.linalg.norm(rt[ik, ok], axis=1))))
                drs_d[ti].append(dr_m)
                if ti == 2.0:
                    dmo_dr2_map[h] = round(dr_m, 1)
        dmo7_summary = {
            "med_rp_over_rp0_1_2_3Gyr": [round(float(np.median(rprs_d[ti])), 3) for ti in [1.0, 2.0, 3.0]],
            "med_r_over_r0_2Gyr": round(float(np.median(rrs_d[2.0])), 3),
            "med_dr_1_2_3Gyr_kpc": [round(float(np.median(drs_d[ti])), 1) for ti in [1.0, 2.0, 3.0]],
        }
        hy_vs_dmo_dr2 = {
            "per_host": [
                {
                    "host": h, "Mvir_hy_over_dmo": mvir_ratios[h],
                    "hy_M1_DM_dr2_kpc": hy7_dr_map["M1_DM"][h],
                    "hy_M1_tot_1p20M_dr2_kpc": hy7_dr_map["M1_tot_1p20M"][h],
                    "hy_M2_baryon_add_dr2_kpc": hy7_dr_map["M2_baryon_add"][h],
                    "dmo_M1_dr2_kpc": dmo_dr2_map[h],
                }
                for h in iso7
            ],
            "med_7pair_dr2_kpc": {
                "hy_M1_DM": round(float(np.median([hy7_dr_map["M1_DM"][h] for h in iso7])), 1),
                "hy_M1_tot_1p20M": round(float(np.median([hy7_dr_map["M1_tot_1p20M"][h] for h in iso7])), 1),
                "hy_M2_baryon_add": round(float(np.median([hy7_dr_map["M2_baryon_add"][h] for h in iso7])), 1),
                "dmo_M1": round(float(np.median([dmo_dr2_map[h] for h in iso7])), 1),
            },
            "n_hydro_smaller_than_dmo_of7": {
                "hy_M1_DM": int(sum(hy7_dr_map["M1_DM"][h] < dmo_dr2_map[h] for h in iso7)),
                "hy_M1_tot_1p20M": int(sum(hy7_dr_map["M1_tot_1p20M"][h] < dmo_dr2_map[h] for h in iso7)),
                "hy_M2_baryon_add": int(sum(hy7_dr_map["M2_baryon_add"][h] < dmo_dr2_map[h] for h in iso7)),
            },
        }

    # 10 thin-plane episodes: per-draw observational error ladder inside M1_tot_1p20M and M2_baryon_add
    rung_specs = [
        ("M3_DR3stat", 1.0, 0.0, None),
        ("M3_2xstat", 2.0, 0.0, None),
        ("M3c_DR3sys17", 1.0, 0.017, None),
        ("M3d_Kumar040_5pct", 0.0, 0.040, 0.05),
    ]
    ep_baryon = {}
    m12c_taus = {}
    for pot_lbl, m_sc, md_val, mb_val in [
        ("M1_tot_1p20M", 1.20, 0.0, 0.0),
        ("M2_baryon_add", 1.10, 5.5, 0.5),
    ]:
        rng = np.random.default_rng(seed)
        pot_dca2_l, pot_drp2_l, pot_rpr2_l = [], [], []
        ep_obs_dca2 = {rk: [] for rk, _, _, _ in rung_specs}
        ep_obs_drp2 = {rk: [] for rk, _, _, _ in rung_specs}
        pool_obs_dca2 = {rk: [] for rk, _, _, _ in rung_specs}
        pool_obs_drp2 = {rk: [] for rk, _, _, _ in rung_specs}
        for h in hydro_hosts:
            t_lb = z_hy[f"{h}__t_lookback_gyr"].astype(np.float64)
            r_all = z_hy[f"{h}__sat_r_phys"].astype(np.float64)
            v_all = z_hy[f"{h}__sat_v_phys"].astype(np.float64)
            mstar = z_hy[f"{h}__sat_mstar_z0"].astype(np.float64)
            hmvir = z_hy[f"{h}__host_mvir"].astype(np.float64)
            hrvir = z_hy[f"{h}__host_rvir"].astype(np.float64)
            hrs = z_hy[f"{h}__host_rs"].astype(np.float64)
            frac_tr = np.mean(np.all(np.isfinite(r_all), axis=2), axis=0)
            r0_mag = np.linalg.norm(r_all[0], axis=1)
            elig = np.where((r0_mag >= 15.0) & (r0_mag <= 300.0) & (frac_tr >= 0.85))[0]
            has_s = elig[mstar[elig] > 0]
            sel = has_s[np.argsort(mstar[has_s])[::-1]][:11] if len(has_s) >= 11 else elig[:11]
            rt = r_all[:, sel, :]; vt = v_all[:, sel, :]
            ca_series = np.array([plane_fit_toi(rt[k], "centroid")["c_over_a"] if np.all(np.isfinite(rt[k])) else 1.0
                                  for k in range(len(t_lb))])
            chosen_ks = []
            for k in np.argsort(ca_series):
                if ca_series[k] > 0.32 or t_lb[k] > 2.3:
                    continue
                if all(abs(t_lb[k] - t_lb[kc]) >= 0.8 for kc in chosen_ks):
                    chosen_ks.append(int(k))
            for k0 in chosen_ks:
                sub_ks = [k for k in range(k0, len(t_lb)) if (t_lb[k] - t_lb[k0]) <= 2.25]
                dt_rel = t_lb[sub_ks] - t_lb[k0]
                if dt_rel[-1] < 1.8:
                    continue
                i2 = int(np.argmin(np.abs(dt_rel - 2.0)))
                p_start = rt[k0].copy(); v_start = vt[k0].copy()
                M_10 = float(hmvir[k0]) / 1e10
                R_v = float(hrvir[k0]) * (m_sc**(1.0 / 3.0))
                rs_v = max(float(hrs[k0]), 5.0)
                c_v = R_v / rs_v; fc_v = np.log(1.0 + c_v) - c_v / (1.0 + c_v)
                Ms_10 = (m_sc * M_10) / fc_v
                ca_true, rp_true, _, _, _ = eval_plane_timeseries(rt[sub_ks], vt[sub_ks], k_tight=7, eval_poles_mask=np.zeros(len(dt_rel), dtype=bool))
                r_p, v_p = integrate_static_orbits(p_start, v_start, dt_rel, 0.002, Ms_10, rs_v, md_val, 3.0, 0.30, mb_val, 0.7)
                ca_p, rp_p, _, _, _ = eval_plane_timeseries(r_p, v_p, k_tight=7, eval_poles_mask=np.zeros(len(dt_rel), dtype=bool))
                pot_dca2_l.append(float(abs(ca_p[i2] - ca_true[i2])))
                pot_drp2_l.append(float(abs(rp_p[i2] - rp_true[i2])))
                pot_rpr2_l.append(float(rp_p[i2] / rp_true[i2]))
                if h == "m12c" and k0 == 0:
                    w = np.where(ca_p > 0.35)[0]
                    m12c_taus[pot_lbl] = round(float(dt_rel[w[0]]) if len(w) > 0 else float(dt_rel[-1]), 2)
                    if pot_lbl == "M1_tot_1p20M":
                        rg, _ = integrate_growing_nfw_orbits(p_start, v_start, dt_rel, dt_rel, hmvir[sub_ks], hrvir[sub_ks], hrs[sub_ks], m_scale=1.20, dt_gyr=0.002)
                        cag = np.array([plane_fit_toi(rg[kk], "centroid")["c_over_a"] for kk in range(len(dt_rel))])
                        wg = np.where(cag > 0.35)[0]
                        m12c_taus["M1_growing_1p20M"] = round(float(dt_rel[wg[0]]) if len(wg) > 0 else float(dt_rel[-1]), 2)
                for rk, sc_v, pms, ffd in rung_specs:
                    dc_e = np.empty(n_mc_ep); dr_e = np.empty(n_mc_ep)
                    for m in range(n_mc_ep):
                        pmi, vmi = apply_mw_obs_errors(rng, p_start, v_start, err_prof, scale=sc_v, pm_sys_mas=pms, fixed_frac_d=ffd)
                        rmi, _ = integrate_static_orbits(pmi, vmi, dt_rel, 0.002, Ms_10, rs_v, md_val, 3.0, 0.30, mb_val, 0.7)
                        fm2 = plane_fit_toi(rmi[i2], "centroid")
                        dc_e[m] = abs(fm2["c_over_a"] - ca_p[i2])
                        dr_e[m] = abs(fm2["r_perp_rms"] - rp_p[i2])
                    ep_obs_dca2[rk].append(float(np.median(dc_e)))
                    ep_obs_drp2[rk].append(float(np.median(dr_e)))
                    pool_obs_dca2[rk].extend(dc_e.tolist())
                    pool_obs_drp2[rk].extend(dr_e.tolist())
        p_dca = float(np.median(pot_dca2_l))
        p_drp = float(np.median(pot_drp2_l))
        ep_baryon[pot_lbl] = {
            "n_episodes": len(pot_dca2_l),
            "med_rp_over_rp0_2Gyr": round(float(np.median(pot_rpr2_l)), 3),
            "pot_med_abs_dca_2Gyr": round(p_dca, 4),
            "pot_med_abs_drp_2Gyr_kpc": round(p_drp, 2),
            "per_draw_med_of_10ep_abs_dca_2Gyr": {rk: round(float(np.median(ep_obs_dca2[rk])), 4) for rk, _, _, _ in rung_specs},
            "per_draw_pooled800_abs_dca_2Gyr": {rk: round(float(np.median(pool_obs_dca2[rk])), 4) for rk, _, _, _ in rung_specs},
            "per_draw_med_of_10ep_abs_drp_2Gyr_kpc": {rk: round(float(np.median(ep_obs_drp2[rk])), 2) for rk, _, _, _ in rung_specs},
            "per_draw_pooled800_abs_drp_2Gyr_kpc": {rk: round(float(np.median(pool_obs_drp2[rk])), 2) for rk, _, _, _ in rung_specs},
            "pot_over_obs_ratio_med10ep_dca_2Gyr": {rk: round(p_dca / float(np.median(ep_obs_dca2[rk])), 2) for rk, _, _, _ in rung_specs},
            "pot_over_obs_ratio_med10ep_drp_2Gyr": {rk: round(p_drp / float(np.median(ep_obs_drp2[rk])), 2) for rk, _, _, _ in rung_specs},
            "pot_over_obs_ratio_pooled800_dca_2Gyr": {rk: round(p_dca / float(np.median(pool_obs_dca2[rk])), 2) for rk, _, _, _ in rung_specs},
            "pot_over_obs_ratio_pooled800_drp_2Gyr": {rk: round(p_drp / float(np.median(pool_obs_drp2[rk])), 2) for rk, _, _, _ in rung_specs},
        }

    return {
        "mvir_hydro_over_dmo_7pairs": mvir_ratios,
        "med_mvir_hydro_over_dmo_7pairs": round(float(np.median(list(mvir_ratios.values()))), 3) if mvir_ratios else None,
        "accel_ratio_true_over_NFW_DM_40_250kpc": accel_diag,
        "all14_hydro_potential_comparison": all14_comp,
        "dmo_7hosts_M1_comparison": dmo7_summary,
        "hydro_vs_dmo_7pair_dr_2Gyr": hy_vs_dmo_dr2,
        "thin_plane_10ep_baryon_corrected": ep_baryon,
        "m12c_t0_tau35_gyr": m12c_taus,
    }


def run_part2():
    t0 = time.time()
    print("=== PART 2: FIRE-2 14-HOST HYDRO + 7-HOST DMO COSMOLOGICAL PLANE LIFETIME & ERROR AUDIT ===")
    err_prof = load_empirical_mw_classical11_errors()
    print(f"Empirical MW classical-11 errors: med frac_d={err_prof['med_frac_d']:.3f}, "
          f"med sig_vtan_PM={err_prof['med_sig_vtan_pm_kms']:.1f} km/s (max {err_prof['max_sig_vtan_pm_kms']:.1f})")

    z_hy = np.load(os.path.join(DATA_DIR, "fire2_hydro_14hosts.npz"), allow_pickle=True)
    hydro_hosts = list(z_hy["__hosts__"])
    hydro_rows = []
    for h in hydro_hosts:
        row = analyze_single_host(z_hy, h, err_prof, n_sat=11, rank_by="star", n_mc=100, dt_gyr=0.002, is_hydro=True)
        hydro_rows.append(row)
        print(f"  {h:8s} (LG={int(row['paired_LG'])},LMC={int(row['has_LMC_analog'])}) | "
              f"c/a(0)={row['M0_true']['ca_key'][0]:.3f} dk7(0)={row['M0_true']['dk_key'][0]:4.1f} | "
              f"dr_M1(1,2,3Gyr)={row['M1_static_sph']['med_dr_vs_true_kpc_key'][2]},{row['M1_static_sph']['med_dr_vs_true_kpc_key'][4]},{row['M1_static_sph']['med_dr_vs_true_kpc_key'][5]} kpc | "
              f"dthL(1,2,3Gyr)={row['M1_static_sph']['med_dthL_vs_true_deg_key'][2]},{row['M1_static_sph']['med_dthL_vs_true_deg_key'][4]},{row['M1_static_sph']['med_dthL_vs_true_deg_key'][5]} deg | "
              f"rp(2Gyr) T/M1/M2/M3={row['M0_true']['rp_key'][4]:.1f}/{row['M1_static_sph']['rp_key'][4]:.1f}/{row['M2_static_disk']['rp_key'][4]:.1f}/{row['M3_static_MWerr1x']['rp_key'][4]:.1f}")

    # Aggregate 14-host summary across key lookback times [0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0] Gyr
    def agg_rows(rows):
        out = {}
        t_keys = rows[0]["t_key_gyr"]
        out["n_hosts"] = len(rows)
        out["t_key_gyr"] = t_keys
        for mkey, subkey, lbl in [
            ("M0_true", "ca_key", "med_ca_M0_true"),
            ("M1_static_sph", "ca_key", "med_ca_M1_static"),
            ("M2_static_disk", "ca_key", "med_ca_M2_disk"),
            ("M3_static_MWerr1x", "ca_key", "med_ca_M3_err1x"),
            ("M3b_static_MWerr2x", "ca_key", "med_ca_M3b_err2x"),
            ("M0_true", "rp_key", "med_rp_M0_true"),
            ("M1_static_sph", "rp_key", "med_rp_M1_static"),
            ("M2_static_disk", "rp_key", "med_rp_M2_disk"),
            ("M3_static_MWerr1x", "rp_key", "med_rp_M3_err1x"),
            ("M3b_static_MWerr2x", "rp_key", "med_rp_M3b_err2x"),
            ("M0_true", "dk_key", "med_dk7_M0_true"),
            ("M1_static_sph", "dk_key", "med_dk7_M1_static"),
            ("M2_static_disk", "dk_key", "med_dk7_M2_disk"),
            ("M3_static_MWerr1x", "dk_med_key", "med_dk7_M3_err1x"),
            ("M1_static_sph", "med_dr_vs_true_kpc_key", "med_dr_M1_vs_true_kpc"),
            ("M2_static_disk", "med_dr_vs_true_kpc_key", "med_dr_M2_vs_true_kpc"),
            ("M1_static_sph", "med_dthL_vs_true_deg_key", "med_dthL_M1_vs_true_deg"),
            ("M1_static_sph", "abs_dca_vs_true_key", "med_abs_dca_M1_vs_M0"),
            ("M1_static_sph", "abs_drp_vs_true_key", "med_abs_drp_M1_vs_M0"),
            ("M3_static_MWerr1x", "per_draw_med_abs_dca_vs_M1_key", "med_per_draw_abs_dca_M3_vs_M1"),
            ("M3_static_MWerr1x", "per_draw_med_abs_drp_vs_M1_key", "med_per_draw_abs_drp_M3_vs_M1"),
            ("M3b_static_MWerr2x", "per_draw_med_abs_dca_vs_M1_key", "med_per_draw_abs_dca_M3b_vs_M1"),
            ("M3b_static_MWerr2x", "per_draw_med_abs_drp_vs_M1_key", "med_per_draw_abs_drp_M3b_vs_M1"),
        ]:
            arr = np.array([r[mkey][subkey] for r in rows])
            out[lbl] = [round(float(x), 3) for x in np.median(arr, axis=0)]
        # Ratios at 1, 2, 3 Gyr (indices 2, 4, 5)
        rp0 = np.array([r["M0_true"]["rp_key"] for r in rows])
        rp1 = np.array([r["M1_static_sph"]["rp_key"] for r in rows])
        rp3 = np.array([r["M3_static_MWerr1x"]["rp_key"] for r in rows])
        rp3b = np.array([r["M3b_static_MWerr2x"]["rp_key"] for r in rows])
        out["med_ratio_rp_M1_over_true_1_2_3Gyr"] = [round(float(np.median(rp1[:, i] / rp0[:, i])), 3) for i in [2, 4, 5]]
        out["med_ratio_rp_M3_over_M1_1_2_3Gyr"] = [round(float(np.median(rp3[:, i] / rp1[:, i])), 3) for i in [2, 4, 5]]
        out["med_ratio_rp_M3_over_true_1_2_3Gyr"] = [round(float(np.median(rp3[:, i] / rp0[:, i])), 3) for i in [2, 4, 5]]
        out["med_ratio_rp_M3b_over_M1_1_2_3Gyr"] = [round(float(np.median(rp3b[:, i] / rp1[:, i])), 3) for i in [2, 4, 5]]
        return out

    agg_all14 = agg_rows(hydro_rows)
    agg_lmc = agg_rows([r for r in hydro_rows if r["has_LMC_analog"]])
    agg_nolmc = agg_rows([r for r in hydro_rows if not r["has_LMC_analog"]])
    agg_elvis = agg_rows([r for r in hydro_rows if r["paired_LG"]])
    agg_iso = agg_rows([r for r in hydro_rows if not r["paired_LG"]])

    print("\n--- 14-HOST AGGREGATE SUMMARY (t = 0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0 Gyr) ---")
    print("  med dr(M1 vs true) [kpc]:", agg_all14["med_dr_M1_vs_true_kpc"])
    print("  med dthL(M1 vs true) [deg]:", agg_all14["med_dthL_M1_vs_true_deg"])
    print("  med rp (True / M1 / M2 / M3_1x / M3_2x) at 2 Gyr:",
          agg_all14["med_rp_M0_true"][4], agg_all14["med_rp_M1_static"][4],
          agg_all14["med_rp_M2_disk"][4], agg_all14["med_rp_M3_err1x"][4], agg_all14["med_rp_M3b_err2x"][4])
    print("  med dk7 (True / M1 / M2 / M3_1x) at 0, 1, 2, 3 Gyr:",
          [agg_all14["med_dk7_M0_true"][i] for i in [0,2,4,5]],
          [agg_all14["med_dk7_M1_static"][i] for i in [0,2,4,5]],
          [agg_all14["med_dk7_M3_err1x"][i] for i in [0,2,4,5]])

    # Thin-plane episode lifetime audit (Kumar+2025 direct test!)
    print("\n=== THIN-PLANE EPISODE LIFETIME AUDIT (c/a <= 0.32 across 14 hosts x 21 snaps) ===")
    episodes, pot_raw, pooled_raw = scan_thin_plane_epochs_and_lifetimes(z_hy, hydro_hosts, err_prof, n_mc=80)
    print(f"Found {len(episodes)} independent thin-plane episodes (t0 <= 2.3 Gyr, sep >= 0.8 Gyr):")
    for ep in episodes:
        print(f"  {ep['host']:8s} t0={ep['t0_lb_gyr']:4.2f} | c/a0={ep['ca_0']:.3f} rp0={ep['rp_0_kpc']:4.1f} dk7={ep['dk7_0_deg']:4.1f} | "
              f"c/a(1Gyr)={ep['ca_1Gyr_ladder']} | rp(2Gyr)={ep['rp_2Gyr_ladder']} | tau(.35)={ep['tau35_ladder']}")
    ep_summary = {}
    if episodes:
        arr_ca1 = np.array([e["ca_1Gyr_ladder"] for e in episodes])
        arr_ca2 = np.array([e["ca_2Gyr_ladder"] for e in episodes])
        arr_rp1 = np.array([e["rp_1Gyr_ladder"] for e in episodes])
        arr_rp2 = np.array([e["rp_2Gyr_ladder"] for e in episodes])
        arr_dk1 = np.array([e["dk7_1Gyr_ladder"] for e in episodes])
        arr_dk2 = np.array([e["dk7_2Gyr_ladder"] for e in episodes])
        arr_tau = np.array([e["tau35_ladder"] for e in episodes])
        rung_keys = ["M3_DR3stat", "M3_2xstat", "M3c_DR3sys17", "M3d_Kumar040_5pct"]

        pot_dca1_med = float(np.median(pot_raw["dca1"]))
        pot_dca2_med = float(np.median(pot_raw["dca2"]))
        pot_drp1_med = float(np.median(pot_raw["drp1"]))
        pot_drp2_med = float(np.median(pot_raw["drp2"]))

        pd_ep_dca1 = [round(pot_dca1_med, 4)] + [round(float(np.median([e["per_draw_errors"][rk]["med_abs_dca_1Gyr_vs_M1"] for e in episodes])), 4) for rk in rung_keys]
        pd_ep_dca2 = [round(pot_dca2_med, 4)] + [round(float(np.median([e["per_draw_errors"][rk]["med_abs_dca_2Gyr_vs_M1"] for e in episodes])), 4) for rk in rung_keys]
        pd_ep_drp1 = [round(pot_drp1_med, 2)] + [round(float(np.median([e["per_draw_errors"][rk]["med_abs_drp_1Gyr_vs_M1"] for e in episodes])), 2) for rk in rung_keys]
        pd_ep_drp2 = [round(pot_drp2_med, 2)] + [round(float(np.median([e["per_draw_errors"][rk]["med_abs_drp_2Gyr_vs_M1"] for e in episodes])), 2) for rk in rung_keys]

        pd_pl_dca1 = [round(pot_dca1_med, 4)] + [round(float(np.median(pooled_raw[rk]["dca1"])), 4) for rk in rung_keys]
        pd_pl_dca2 = [round(pot_dca2_med, 4)] + [round(float(np.median(pooled_raw[rk]["dca2"])), 4) for rk in rung_keys]
        pd_pl_drp1 = [round(pot_drp1_med, 2)] + [round(float(np.median(pooled_raw[rk]["drp1"])), 2) for rk in rung_keys]
        pd_pl_drp2 = [round(pot_drp2_med, 2)] + [round(float(np.median(pooled_raw[rk]["drp2"])), 2) for rk in rung_keys]

        ep_summary = {
            "ladder_columns": ["M0_true", "M1_static", "M3_DR3stat", "M3_2xstat", "M3c_DR3sys17", "M3d_Kumar040_5pct"],
            "error_columns": ["M1_vs_M0_pot", "M3_DR3stat_vs_M1", "M3_2xstat_vs_M1", "M3c_DR3sys17_vs_M1", "M3d_Kumar040_vs_M1"],
            "n_episodes": len(episodes),
            "n_mc_per_episode": 80,
            "med_ca0": round(float(np.median([e["ca_0"] for e in episodes])), 3),
            "med_dk7_0": round(float(np.median([e["dk7_0_deg"] for e in episodes])), 1),
            "med_ca_1Gyr_ladder": [round(float(x), 3) for x in np.median(arr_ca1, axis=0)],
            "med_ca_2Gyr_ladder": [round(float(x), 3) for x in np.median(arr_ca2, axis=0)],
            "med_rp_1Gyr_ladder": [round(float(x), 1) for x in np.median(arr_rp1, axis=0)],
            "med_rp_2Gyr_ladder": [round(float(x), 1) for x in np.median(arr_rp2, axis=0)],
            "med_dk7_1Gyr_ladder": [round(float(x), 1) for x in np.median(arr_dk1, axis=0)],
            "med_dk7_2Gyr_ladder": [round(float(x), 1) for x in np.median(arr_dk2, axis=0)],
            # PRIMARY single-realization (per-draw) error metrics (comparable to single-orbit |M1 - M0|):
            "per_draw_med_of_10ep_abs_dca_1Gyr": pd_ep_dca1,
            "per_draw_med_of_10ep_abs_dca_2Gyr": pd_ep_dca2,
            "per_draw_med_of_10ep_abs_drp_1Gyr": pd_ep_drp1,
            "per_draw_med_of_10ep_abs_drp_2Gyr": pd_ep_drp2,
            "per_draw_pooled800_abs_dca_1Gyr": pd_pl_dca1,
            "per_draw_pooled800_abs_dca_2Gyr": pd_pl_dca2,
            "per_draw_pooled800_abs_drp_1Gyr": pd_pl_drp1,
            "per_draw_pooled800_abs_drp_2Gyr": pd_pl_drp2,
            "per_draw_pot_over_obs_ratio_med_of_10ep_dca_2Gyr": [round(pot_dca2_med / x, 2) for x in pd_ep_dca2[1:]],
            "per_draw_pot_over_obs_ratio_med_of_10ep_drp_2Gyr": [round(pot_drp2_med / x, 2) for x in pd_ep_drp2[1:]],
            "per_draw_pot_over_obs_ratio_pooled800_dca_2Gyr": [round(pot_dca2_med / x, 2) for x in pd_pl_dca2[1:]],
            "per_draw_pot_over_obs_ratio_pooled800_drp_2Gyr": [round(pot_drp2_med / x, 2) for x in pd_pl_drp2[1:]],
            "per_draw_p68_med_of_10ep_abs_dca_2Gyr": [round(float(np.percentile(pot_raw["dca2"], 68.27)), 4)] + [
                round(float(np.median([e["per_draw_errors"][rk]["p68_abs_dca_2Gyr_vs_M1"] for e in episodes])), 4) for rk in rung_keys
            ],
            "per_draw_rms_med_of_10ep_abs_dca_2Gyr": [round(float(np.sqrt(np.mean(np.array(pot_raw["dca2"])**2))), 4)] + [
                round(float(np.median([e["per_draw_errors"][rk]["rms_abs_dca_2Gyr_vs_M1"] for e in episodes])), 4) for rk in rung_keys
            ],
            "per_draw_p68_med_of_10ep_abs_drp_2Gyr": [round(float(np.percentile(pot_raw["drp2"], 68.27)), 2)] + [
                round(float(np.median([e["per_draw_errors"][rk]["p68_abs_drp_2Gyr_vs_M1"] for e in episodes])), 2) for rk in rung_keys
            ],
            "per_draw_rms_med_of_10ep_abs_drp_2Gyr": [round(float(np.sqrt(np.mean(np.array(pot_raw["drp2"])**2))), 2)] + [
                round(float(np.median([e["per_draw_errors"][rk]["rms_abs_drp_2Gyr_vs_M1"] for e in episodes])), 2) for rk in rung_keys
            ],
            "per_draw_med_of_10ep_abs_ddk7_2Gyr_deg": [round(float(np.median(pot_raw["ddk2"])), 2)] + [
                round(float(np.median([e["per_draw_errors"][rk]["med_abs_ddk7_2Gyr_vs_M1"] for e in episodes])), 2) for rk in rung_keys
            ],
            "M2_static_disk_vs_M0_2Gyr": {
                "med_abs_dca": round(float(np.median(pot_raw["m2_dca2"])), 4),
                "rms_abs_dca": round(float(np.sqrt(np.mean(np.array(pot_raw["m2_dca2"])**2))), 4),
                "med_abs_drp_kpc": round(float(np.median(pot_raw["m2_drp2"])), 2),
                "rms_abs_drp_kpc": round(float(np.sqrt(np.mean(np.array(pot_raw["m2_drp2"])**2))), 2),
            },
            "per_draw_total_med_of_10ep_abs_dca_2Gyr_vs_M0": [round(pot_dca2_med, 4)] + [
                round(float(np.median([e["per_draw_errors"][rk]["med_abs_dca_2Gyr_vs_M0"] for e in episodes])), 4) for rk in rung_keys
            ],
            "per_draw_total_med_of_10ep_abs_drp_2Gyr_vs_M0": [round(pot_drp2_med, 2)] + [
                round(float(np.median([e["per_draw_errors"][rk]["med_abs_drp_2Gyr_vs_M0"] for e in episodes])), 2) for rk in rung_keys
            ],
            "per_draw_tau35_med_of_10ep_ladder": [round(float(np.median(pot_raw["tau_M0"])), 2), round(float(np.median(pot_raw["tau_M1"])), 2)] + [
                round(float(np.median([e["per_draw_errors"][rk]["tau35_p16_50_84"][1] for e in episodes])), 2) for rk in rung_keys
            ],
            "per_draw_frac_shorter_M1_pooled800": {rk: round(float(np.mean(pooled_raw[rk]["shorter_M1"])), 3) for rk in rung_keys},
            "per_draw_frac_shorter_M0_pooled800": {rk: round(float(np.mean(pooled_raw[rk]["shorter_M0"])), 3) for rk in rung_keys},
            # SECONDARY ensemble-median shift (systematic bias of 80-draw median vs static, NOT per-realization error):
            "ensemble_median_shift_abs_dca_1Gyr": [
                round(float(np.median(np.abs(arr_ca1[:, 1] - arr_ca1[:, 0]))), 3),
                round(float(np.median(np.abs(arr_ca1[:, 2] - arr_ca1[:, 1]))), 3),
                round(float(np.median(np.abs(arr_ca1[:, 3] - arr_ca1[:, 1]))), 3),
                round(float(np.median(np.abs(arr_ca1[:, 4] - arr_ca1[:, 1]))), 3),
                round(float(np.median(np.abs(arr_ca1[:, 5] - arr_ca1[:, 1]))), 3),
            ],
            "ensemble_median_shift_abs_dca_2Gyr": [
                round(float(np.median(np.abs(arr_ca2[:, 1] - arr_ca2[:, 0]))), 3),
                round(float(np.median(np.abs(arr_ca2[:, 2] - arr_ca2[:, 1]))), 3),
                round(float(np.median(np.abs(arr_ca2[:, 3] - arr_ca2[:, 1]))), 3),
                round(float(np.median(np.abs(arr_ca2[:, 4] - arr_ca2[:, 1]))), 3),
                round(float(np.median(np.abs(arr_ca2[:, 5] - arr_ca2[:, 1]))), 3),
            ],
            "ensemble_median_shift_abs_drp_2Gyr": [
                round(float(np.median(np.abs(arr_rp2[:, 1] - arr_rp2[:, 0]))), 1),
                round(float(np.median(np.abs(arr_rp2[:, 2] - arr_rp2[:, 1]))), 1),
                round(float(np.median(np.abs(arr_rp2[:, 3] - arr_rp2[:, 1]))), 1),
                round(float(np.median(np.abs(arr_rp2[:, 4] - arr_rp2[:, 1]))), 1),
                round(float(np.median(np.abs(arr_rp2[:, 5] - arr_rp2[:, 1]))), 1),
            ],
            "med_tau35_ensemble_median_ladder": [round(float(x), 2) for x in np.median(arr_tau, axis=0)],
            "frac_M1_shorter_than_M0": round(float(np.mean(arr_tau[:, 1] < arr_tau[:, 0])), 3),
        }
        print("  Episode summary:", json.dumps(ep_summary, indent=2))

    # Full 14-host baryonic selection comparison: star.mass vs M_peak on the EXACT same 14 hydro halos!
    hy_all14_mpk = [analyze_single_host(z_hy, h, err_prof, n_sat=11, rank_by="mpeak", n_mc=30, dt_gyr=0.002, is_hydro=True)
                    for h in hydro_hosts]
    sel14_comp = {
        "med_ca0_star_vs_mpeak": [round(float(np.median([r["M0_true"]["ca_key"][0] for r in hydro_rows])), 4),
                                  round(float(np.median([r["M0_true"]["ca_key"][0] for r in hy_all14_mpk])), 4)],
        "med_dk7_0_star_vs_mpeak": [round(float(np.median([r["M0_true"]["dk_key"][0] for r in hydro_rows])), 2),
                                    round(float(np.median([r["M0_true"]["dk_key"][0] for r in hy_all14_mpk])), 2)],
        "n_star_tighter_ca0_of14": int(sum(hydro_rows[i]["M0_true"]["ca_key"][0] < hy_all14_mpk[i]["M0_true"]["ca_key"][0] for i in range(len(hydro_hosts)))),
        "n_star_tighter_dk7_of14": int(sum(hydro_rows[i]["M0_true"]["dk_key"][0] < hy_all14_mpk[i]["M0_true"]["dk_key"][0] for i in range(len(hydro_hosts)))),
    }
    print(f"\n  14-host selection (star.mass vs M_peak): med c/a={sel14_comp['med_ca0_star_vs_mpeak']} "
          f"({sel14_comp['n_star_tighter_ca0_of14']}/14 tighter), med dk7={sel14_comp['med_dk7_0_star_vs_mpeak']} "
          f"({sel14_comp['n_star_tighter_dk7_of14']}/14 tighter)")

    # Matched Hydro vs DM-Only comparison (7 isolated res7100 hosts with full 21-snap DMO catalogs)
    print("\n=== MATCHED HYDRO vs DM-ONLY COMPARISON (7 Isolated res7100 Hosts) ===")
    dmo_path = os.path.join(DATA_DIR, "fire2_dmo_7hosts.npz")
    dmo_comp = {}
    if os.path.exists(dmo_path):
        z_dm = np.load(dmo_path, allow_pickle=True)
        dmo_hosts = list(z_dm["__hosts__"])
        dmo_rows = [analyze_single_host(z_dm, h, err_prof, n_sat=11, rank_by="mpeak", n_mc=60, dt_gyr=0.002, is_hydro=False)
                    for h in dmo_hosts]
        iso_names = ["m12b", "m12c", "m12f", "m12i", "m12m", "m12r", "m12w"]
        hy_iso_star = [r for r in hydro_rows if r["host"] in iso_names]
        hy_iso_mpk = [analyze_single_host(z_hy, h, err_prof, n_sat=11, rank_by="mpeak", n_mc=60, dt_gyr=0.002, is_hydro=True)
                      for h in iso_names]
        dmo_comp = {
            "hydro_7iso_star_ranked": agg_rows(hy_iso_star),
            "hydro_7iso_mpeak_ranked": agg_rows(hy_iso_mpk),
            "dmo_7iso_mpeak_ranked": agg_rows(dmo_rows),
            "per_host_z0": [
                {
                    "host": h,
                    "hy_star_ca0": hy_iso_star[i]["M0_true"]["ca_key"][0],
                    "hy_mpk_ca0": hy_iso_mpk[i]["M0_true"]["ca_key"][0],
                    "dmo_mpk_ca0": dmo_rows[i]["M0_true"]["ca_key"][0],
                    "hy_star_dk7": hy_iso_star[i]["M0_true"]["dk_key"][0],
                    "hy_mpk_dk7": hy_iso_mpk[i]["M0_true"]["dk_key"][0],
                    "dmo_mpk_dk7": dmo_rows[i]["M0_true"]["dk_key"][0],
                    "hy_dr_2Gyr": hy_iso_star[i]["M1_static_sph"]["med_dr_vs_true_kpc_key"][4],
                    "dmo_dr_2Gyr": dmo_rows[i]["M1_static_sph"]["med_dr_vs_true_kpc_key"][4],
                }
                for i, h in enumerate(iso_names)
            ],
        }
        print(f"  7-iso z=0 med c/a: Hydro(star)={dmo_comp['hydro_7iso_star_ranked']['med_ca_M0_true'][0]}, "
              f"Hydro(Mpeak)={dmo_comp['hydro_7iso_mpeak_ranked']['med_ca_M0_true'][0]}, "
              f"DMO(Mpeak)={dmo_comp['dmo_7iso_mpeak_ranked']['med_ca_M0_true'][0]}")
        print(f"  7-iso z=0 med dk7: Hydro(star)={dmo_comp['hydro_7iso_star_ranked']['med_dk7_M0_true'][0]}, "
              f"Hydro(Mpeak)={dmo_comp['hydro_7iso_mpeak_ranked']['med_dk7_M0_true'][0]}, "
              f"DMO(Mpeak)={dmo_comp['dmo_7iso_mpeak_ranked']['med_dk7_M0_true'][0]}")

    # Convergence Table: (a) Snapshot cadence 21 -> 41 snaps on m12i/m12f/m12b,
    #                    (b) RK4 dt 4 -> 2 -> 0.5 Myr, (c) MC draws 50 -> 100 -> 250, (d) N_sat 11 vs 15
    print("\n=== CONVERGENCE CHECKS (Cadence, RK4 dt, MC draws, N_sat) ===")
    conv = {"cadence": [], "dt_rk4": [], "n_mc": [], "n_mc_episodes_per_draw": [], "solar_reflex_v245p6_episodes": {}, "n_sat": []}
    fine_path = os.path.join(DATA_DIR, "fire2_fine_3hosts.npz")
    if os.path.exists(fine_path):
        z_fn = np.load(fine_path, allow_pickle=True)
        for h in ["m12i", "m12f", "m12b"]:
            # Evaluate on EXACTLY matched common tracked top-11 satellites at identical lookback ~2.0 Gyr
            r21_a = z_hy[f"{h}__sat_r_phys"].astype(np.float64); v21_a = z_hy[f"{h}__sat_v_phys"].astype(np.float64)
            r41_a = z_fn[f"{h}__sat_r_phys"].astype(np.float64); v41_a = z_fn[f"{h}__sat_v_phys"].astype(np.float64)
            t21 = z_hy[f"{h}__t_lookback_gyr"]; t41 = z_fn[f"{h}__t_lookback_gyr"]
            i21 = int(np.argmin(np.abs(t21 - 2.0))); i41 = int(np.argmin(np.abs(t41 - 2.0)))
            # Common top satellites tracked cleanly in BOTH 21-snap and 41-snap extractions
            n_c = min(r21_a.shape[1], r41_a.shape[1])
            ok_c = np.all(np.isfinite(r21_a[i21, :n_c]), axis=1) & np.all(np.isfinite(r41_a[i41, :n_c]), axis=1)
            r0_c = np.linalg.norm(r21_a[0, :n_c], axis=1)
            sel_c = np.where(ok_c & (r0_c >= 15.0) & (r0_c <= 300.0))[0][:11]
            c21 = plane_fit_toi(r21_a[i21, sel_c], "centroid")["c_over_a"]
            c41 = plane_fit_toi(r41_a[i41, sel_c], "centroid")["c_over_a"]
            d21, _, _ = pole_dispersion(orbital_poles(r21_a[i21, sel_c], v21_a[i21, sel_c]), k=min(7, len(sel_c)))
            d41, _, _ = pole_dispersion(orbital_poles(r41_a[i41, sel_c], v41_a[i41, sel_c]), k=min(7, len(sel_c)))
            r21 = [r for r in hydro_rows if r["host"] == h][0]
            r41 = analyze_single_host(z_fn, h, err_prof, n_sat=11, rank_by="star", n_mc=60, dt_gyr=0.002, is_hydro=True)
            conv["cadence"].append({
                "host": h, "n_common_matched": int(len(sel_c)),
                "dr_2Gyr_21vs41": [r21["M1_static_sph"]["med_dr_vs_true_kpc_key"][4], r41["M1_static_sph"]["med_dr_vs_true_kpc_key"][4]],
                "ca_2Gyr_matched_21vs41": [round(float(c21), 4), round(float(c41), 4)],
                "dk7_2Gyr_matched_21vs41": [round(float(d21), 2), round(float(d41), 2)],
                "min_ca_ever_21vs41": [r21["M0_true"]["min_ca_ever"], r41["M0_true"]["min_ca_ever"]],
            })
    for dt_g in [0.004, 0.002, 0.0005]:
        r_dt = analyze_single_host(z_hy, "m12i", err_prof, n_sat=11, rank_by="star", n_mc=20, dt_gyr=dt_g, is_hydro=True)
        conv["dt_rk4"].append({
            "dt_Myr": dt_g * 1000.0,
            "m12i_M1_ca_2Gyr": r_dt["M1_static_sph"]["ca_key"][4],
            "m12i_M1_rp_2Gyr": r_dt["M1_static_sph"]["rp_key"][4],
            "m12i_M1_dr_2Gyr": r_dt["M1_static_sph"]["med_dr_vs_true_kpc_key"][4],
        })
    for nmc in [50, 100, 250]:
        r_mc = analyze_single_host(z_hy, "m12f", err_prof, n_sat=11, rank_by="star", n_mc=nmc, dt_gyr=0.002, is_hydro=True)
        conv["n_mc"].append({
            "n_mc": nmc,
            "m12f_M3_ca_2Gyr": r_mc["M3_static_MWerr1x"]["ca_key"][4],
            "m12f_M3_rp_2Gyr": r_mc["M3_static_MWerr1x"]["rp_key"][4],
            "m12f_M3_dk7_2Gyr": r_mc["M3_static_MWerr1x"]["dk_med_key"][4],
        })
    for nmc_ep in [80, 200]:
        ep_c, pot_c, pool_c = scan_thin_plane_epochs_and_lifetimes(z_hy, hydro_hosts, err_prof, n_mc=nmc_ep, seed=123)
        rk_l = ["M3_DR3stat", "M3_2xstat", "M3c_DR3sys17", "M3d_Kumar040_5pct"]
        conv["n_mc_episodes_per_draw"].append({
            "n_mc_per_episode": nmc_ep,
            "med_of_10ep_abs_dca_2Gyr": [round(float(np.median([e["per_draw_errors"][rk]["med_abs_dca_2Gyr_vs_M1"] for e in ep_c])), 4) for rk in rk_l],
            "med_of_10ep_abs_drp_2Gyr": [round(float(np.median([e["per_draw_errors"][rk]["med_abs_drp_2Gyr_vs_M1"] for e in ep_c])), 2) for rk in rk_l],
            "pooled_abs_dca_2Gyr": [round(float(np.median(pool_c[rk]["dca2"])), 4) for rk in rk_l],
            "pooled_abs_drp_2Gyr": [round(float(np.median(pool_c[rk]["drp2"])), 2) for rk in rk_l],
        })
    # Solar reflex velocity robustness test (V_SUN = 245.6 km/s coupled into fractional distance errors)
    ep_vs, pot_vs, pool_vs = scan_thin_plane_epochs_and_lifetimes(z_hy, hydro_hosts, err_prof, n_mc=80, seed=123, v_sun_mag=245.6)
    rk_l = ["M3_DR3stat", "M3_2xstat", "M3c_DR3sys17", "M3d_Kumar040_5pct"]
    p_dca2_vs = float(np.median(pot_vs["dca2"])); p_drp2_vs = float(np.median(pot_vs["drp2"]))
    conv["solar_reflex_v245p6_episodes"] = {
        "v_sun_kms": 245.6,
        "med_of_10ep_abs_dca_2Gyr": [round(p_dca2_vs, 4)] + [round(float(np.median([e["per_draw_errors"][rk]["med_abs_dca_2Gyr_vs_M1"] for e in ep_vs])), 4) for rk in rk_l],
        "med_of_10ep_abs_drp_2Gyr": [round(p_drp2_vs, 2)] + [round(float(np.median([e["per_draw_errors"][rk]["med_abs_drp_2Gyr_vs_M1"] for e in ep_vs])), 2) for rk in rk_l],
        "pot_over_obs_ratio_dca_2Gyr": [round(p_dca2_vs / float(np.median([e["per_draw_errors"][rk]["med_abs_dca_2Gyr_vs_M1"] for e in ep_vs])), 2) for rk in rk_l],
        "pot_over_obs_ratio_drp_2Gyr": [round(p_drp2_vs / float(np.median([e["per_draw_errors"][rk]["med_abs_drp_2Gyr_vs_M1"] for e in ep_vs])), 2) for rk in rk_l],
    }
    for nsat in [11, 15]:
        rows_ns = [analyze_single_host(z_hy, h, err_prof, n_sat=nsat, rank_by="star", n_mc=40, dt_gyr=0.002, is_hydro=True)
                   for h in ["m12b", "m12f", "m12m", "Romeo", "Juliet"]]
        agg_ns = agg_rows(rows_ns)
        conv["n_sat"].append({
            "n_sat": nsat,
            "med_dr_M1_2Gyr": agg_ns["med_dr_M1_vs_true_kpc"][4],
            "med_dthL_M1_2Gyr": agg_ns["med_dthL_M1_vs_true_deg"][4],
            "med_ratio_rp_M1_over_true_2Gyr": agg_ns["med_ratio_rp_M1_over_true_1_2_3Gyr"][1],
            "med_ratio_rp_M3_over_M1_2Gyr": agg_ns["med_ratio_rp_M3_over_M1_1_2_3Gyr"][1],
        })
    print("  Convergence summary:", json.dumps(conv, indent=2))

    # Baryon-corrected total-mass & growing-NFW audit (isolating FIRE-2 rockstar_dm DM-only M_vir deficit)
    print("\n=== BARYON-CORRECTED TOTAL-MASS & GROWING-NFW AUDIT ===")
    z_dm_opt = np.load(dmo_path, allow_pickle=True) if os.path.exists(dmo_path) else None
    z_fn_opt = np.load(fine_path, allow_pickle=True) if os.path.exists(fine_path) else None
    baryon_audit = run_baryon_corrected_mass_audit(z_hy, z_dm_opt, z_fn_opt, hydro_hosts, err_prof, n_mc_ep=80, seed=123)
    print("  Baryon-corrected mass audit:", json.dumps(baryon_audit, indent=2))

    out = {
        "empirical_mw_errors": {k: (v.tolist() if isinstance(v, np.ndarray) else round(v, 4)) for k, v in err_prof.items()},
        "hydro_14hosts": hydro_rows,
        "aggregate_all14": agg_all14,
        "aggregate_LMC_hosts": agg_lmc,
        "aggregate_noLMC_hosts": agg_nolmc,
        "aggregate_ELVIS_paired6": agg_elvis,
        "aggregate_isolated8": agg_iso,
        "thin_plane_episodes": episodes,
        "thin_plane_episodes_summary": ep_summary,
        "baryon_corrected_mass_audit": baryon_audit,
        "hydro_14hosts_selection_star_vs_mpeak": sel14_comp,
        "hydro_vs_dmo_7iso": dmo_comp,
        "convergence": conv,
        "runtime_s": round(time.time() - t0, 2),
    }
    out_path = os.path.join(RES_DIR, "part2_fire2_lifetimes.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nPart 2 saved -> {out_path} ({out['runtime_s']}s)")


if __name__ == "__main__":
    run_part2()
