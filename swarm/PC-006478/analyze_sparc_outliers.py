"""
Comprehensive forward-modeling, population mock-observation, and Bayesian
rotation-curve analysis of SPARC slowly-rising, high-eta_bar dwarf galaxies
for PC-006478.

Components:
  1. Exact reproduction of Santos-Santos et al. (2020) Table A1 on SPARC
     (146 SS20-cut galaxies, 94 dwarfs with V_max < 150 km/s) and census of
     the 19 low-eta_DM (<0.38, eta_rot<0.65) outlier dwarfs stratified by Q.
  2. Exact algebraic error-coupling law and first-principles LCDM physical
     envelopes (NFW, DC14, coreNFW + exact SN energetics).
  3. 5-stage correlated Monte Carlo backward uncertainty propagation across
     all 94 SPARC dwarfs (M1 obs errors, M1b blue-dwarf SPS, M1c radially
     correlated GP errors, M2 thick/flared HI + unmeasured-HI proxy, M3 AD
     pressure support, M4 bisymmetric m=2 non-circular streaming).
  4. Population-level forward mock-observation experiment (N_rep=500 mock
     catalogs of 94 dwarfs, with noiseless baselines, per-scenario M_200
     calibration, and SS20 selection re-cut sensitivity) testing whether
     cusps + systematics vs feedback cores + modest systematics explain the
     observed outlier counts.
  5. Full rotation-curve Bayesian MCMC (deterministically seeded vectorized
     emcee with DE+Stretch moves, real autocorrelation times, and split-Rhat)
     with cosmological LCDM priors (Dutton & Maccio 2014 c_200 + Moster et al.
     2013 SHMR) and exact fixed-data V_los likelihood (model-side AD) for all
     19 outlier dwarfs under coreNFW (free r_c, n -> exact SN efficiency
     eps_SN), DC14, and coreNFW (r_c=1.75 R_e) + non-circular bias dV_nc,
     plus dedicated D631-7 unmeasured-HI-proxy audit.
  6. Explicit convergence & sensitivity tables running one step beyond every
     relied-upon numerical setting (N_MC, N_rep, quadrature N_r/N_zeros,
     MCMC steps, sigma_SHMR, sigma_HI, vertical profile, corr_len).

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 analyze_sparc_outliers.py --n-mc 20000 --n-pop-rep 500 --mcmc-steps 6000
"""
from __future__ import annotations
import argparse
import json
import os
import time
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator, CubicSpline
from scipy.optimize import minimize, brentq
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr, chi2 as chi2_dist
import emcee

from halo_physics import (
    G_KPC,
    RHO_CRIT,
    E_SN_PER_MSUN_REFF,
    E_SN_PER_MSUN_TOTAL,
    r200_from_m200,
    c200_dutton_maccio,
    mstar_moster2013,
    nfw_vcirc,
    corenfw_vcirc,
    dc14_vcirc,
    dc14_vcirc_batch,
    dc14_vcirc_walkers,
    core_formation_energy,
    freeman_v2_dimless,
    build_thick_disk_interpolator,
    compute_lcdm_eta_dm_envelopes,
    thick_disk_v2_dimless,
)


# ---------------------------------------------------------------------------
# 1. SPARC data loader & helpers
# ---------------------------------------------------------------------------
def load_sparc(data_dir: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    meta_rows = []
    with open(os.path.join(data_dir, "SPARC_Lelli2016c.mrt")) as f:
        lines = f.readlines()
    start = next(i for i, l in enumerate(lines) if l.strip().startswith("CamB"))
    for line in lines[start:]:
        if not line.strip():
            continue
        p = line.split()
        meta_rows.append(
            {
                "Galaxy": p[0],
                "T": int(p[1]),
                "D": float(p[2]),
                "e_D": float(p[3]),
                "f_D": int(p[4]),
                "Inc": float(p[5]),
                "e_Inc": float(p[6]),
                "L36": float(p[7]),
                "e_L36": float(p[8]),
                "Reff": float(p[9]),
                "SBeff": float(p[10]),
                "Rdisk": float(p[11]),
                "SBdisk": float(p[12]),
                "MHI": float(p[13]),
                "RHI": float(p[14]),
                "Vflat": float(p[15]),
                "e_Vflat": float(p[16]),
                "Q": int(p[17]),
                "Ref": " ".join(p[18:]),
            }
        )
    meta = pd.DataFrame(meta_rows)

    rc_rows = []
    with open(os.path.join(data_dir, "MassModels_Lelli2016c.mrt")) as f:
        lines = f.readlines()
    start = next(i for i, l in enumerate(lines) if l.strip().startswith("CamB"))
    for line in lines[start:]:
        if not line.strip():
            continue
        p = line.split()
        rc_rows.append(
            {
                "Galaxy": p[0],
                "D": float(p[1]),
                "R": float(p[2]),
                "Vobs": float(p[3]),
                "e_Vobs": float(p[4]),
                "Vgas": float(p[5]),
                "Vdisk": float(p[6]),
                "Vbul": float(p[7]),
                "SBdisk": float(p[8]),
                "SBbul": float(p[9]),
            }
        )
    rc = pd.DataFrame(rc_rows)
    return meta, rc


def signed_sq(v: np.ndarray) -> np.ndarray:
    return np.sign(v) * (v ** 2)


def compute_split_rhat(c3d: np.ndarray) -> float:
    """Proper Gelman-Rubin split-Rhat across 2 * n_walkers half-chains of length m."""
    n_steps, _, ndim = c3d.shape
    m = n_steps // 2
    rhats = []
    for d in range(ndim):
        chains = np.concatenate([c3d[:m, :, d].T, c3d[m : 2 * m, :, d].T], axis=0)  # (2*W, m)
        W = float(np.mean(np.var(chains, axis=1, ddof=1)))
        B_over_m = float(np.var(np.mean(chains, axis=1), ddof=1))
        var_hat = ((m - 1.0) / m) * W + B_over_m
        rhats.append(float(np.sqrt(var_hat / max(W, 1e-12))))
    return float(np.max(rhats))


def compute_eta_metrics(
    R: np.ndarray,
    Vobs: np.ndarray,
    Vgas: np.ndarray,
    Vdisk: np.ndarray,
    Vbul: np.ndarray,
    Yd: float = 0.5,
    Yb: float = 0.7,
    interp_mode: str = "linear",
) -> dict:
    Vb2 = signed_sq(Vgas) + Yd * signed_sq(Vdisk) + Yb * signed_sq(Vbul)
    Vbar = np.sign(Vb2) * np.sqrt(np.abs(Vb2))
    Vmax = float(np.max(Vobs))
    if Vmax <= 0.0:
        return {"Vmax": 0.0, "rfid": 0.0, "Vfid": 0.0, "Vbfid": 0.0, "eta_rot": np.nan, "eta_bar": np.nan, "eta_dm": np.nan}
    rfid = 2.0 * (Vmax / 70.0)
    R0 = np.concatenate([[0.0], R])
    V0 = np.concatenate([[0.0], Vobs])
    Vb0 = np.concatenate([[0.0], Vbar])

    if interp_mode == "linear":
        Vfid = float(np.interp(rfid, R0, V0))
        Vbfid = float(np.interp(rfid, R0, Vb0))
    elif interp_mode == "pchip":
        Vfid = float(PchipInterpolator(R0, V0)(rfid))
        Vbfid = float(PchipInterpolator(R0, Vb0)(rfid))
    elif interp_mode == "cubic":
        Vfid = float(CubicSpline(R0, V0, bc_type="natural")(rfid))
        Vbfid = float(CubicSpline(R0, Vb0, bc_type="natural")(rfid))
    else:
        raise ValueError(interp_mode)

    Vfid = max(Vfid, 1e-6)
    eta_rot = Vfid / Vmax
    eta_bar = float(np.sign(Vbfid) * (Vbfid / Vfid) ** 2)
    eta_dm = float(eta_rot * np.sqrt(max(0.0, 1.0 - max(0.0, eta_bar))))
    return {
        "Vmax": Vmax,
        "rfid": rfid,
        "Vfid": Vfid,
        "Vbfid": Vbfid,
        "eta_rot": eta_rot,
        "eta_bar": eta_bar,
        "eta_dm": eta_dm,
    }


AD_ALREADY_APPLIED_REFS = ("Bm03", "BC04", "Co00", "Le12", "Le14")
UNMEASURED_HI_PROXY_GALAXIES = {"D512-2", "D564-8", "D631-7"}


def estimate_gas_scale_length(R: np.ndarray, Vgas: np.ndarray, Rdisk: float, RHI: float) -> float:
    if RHI > 0.0:
        return max(RHI / 3.2, 0.5 * Rdisk)
    if np.max(Vgas) > 0.0:
        r_pk = float(R[np.argmax(Vgas)])
        return max(r_pk / 2.15, 1.5 * Rdisk)
    return 2.0 * Rdisk


def has_ad_in_sparc(ref: str) -> bool:
    return any(tag in ref for tag in AD_ALREADY_APPLIED_REFS)


def freeman_proxy_rescale(R: np.ndarray, Rdisk: float, rg_over_rd: float) -> np.ndarray:
    """Exact Freeman V_gas^2 rescaling factor when true HI exponential scale length
    is R_g = rg_over_rd * R_d instead of SPARC's unmeasured proxy R_g = 2 * R_d,
    at fixed total HI mass M_HI = 2 pi Sigma_0 R_g^2.
    """
    rg_ratio = rg_over_rd / 2.0
    y_base = np.maximum(R / (2.0 * Rdisk), 1e-3)
    v2_base = freeman_v2_dimless(y_base)
    v2_new = freeman_v2_dimless(y_base / rg_ratio) / rg_ratio
    return np.clip(v2_new / np.maximum(v2_base, 1e-12), 0.1, 2.0)


# ---------------------------------------------------------------------------
# 2. Vectorized correlated Monte Carlo backward propagation (Layers M1..M4)
# ---------------------------------------------------------------------------
def run_mc_for_galaxy(
    m_row: pd.Series,
    grp: pd.DataFrame,
    thick_interp,
    n_mc: int = 20000,
    rng: np.random.Generator | None = None,
    mode: str = "M1",
    corr_len_kpc: float = 0.0,
    yd_med: float = 0.5,
    yd_dex: float = 0.11,
    q_thick_range: tuple[float, float] = (0.15, 0.40),
    sigma_hi_mean: float = 8.0,
    sigma_hi_std: float = 2.0,
    a_nc_kms: float = 10.0,
    apply_hi_proxy_unc: bool = False,
    fixed_rg_over_rd: float | None = None,
) -> dict:
    if rng is None:
        rng = np.random.default_rng(42)

    R0_arr = grp["R"].values.astype(float)
    V0_arr = grp["Vobs"].values.astype(float)
    eV_arr = grp["e_Vobs"].values.astype(float)
    Vg0_arr = grp["Vgas"].values.astype(float)
    Vd0_arr = grp["Vdisk"].values.astype(float)
    Vb0_arr = grp["Vbul"].values.astype(float)
    n_r = len(R0_arr)

    D0, eD = float(m_row["D"]), float(m_row["e_D"])
    inc0, einc = float(m_row["Inc"]), float(m_row["e_Inc"])
    Rdisk = float(m_row["Rdisk"])
    RHI = float(m_row["RHI"])
    rg0 = estimate_gas_scale_length(R0_arr, Vg0_arr, Rdisk, RHI)
    gal_name = str(m_row["Galaxy"])
    ad_applied = has_ad_in_sparc(str(m_row["Ref"]))

    D_samp = np.clip(rng.normal(D0, eD, size=n_mc), 0.25 * D0, 3.0 * D0)
    lam_D = D_samp / D0

    inc_samp = np.clip(rng.normal(inc0, einc, size=n_mc), 15.0, 89.5)
    sin_fac = np.sin(np.deg2rad(inc0)) / np.sin(np.deg2rad(inc_samp))

    Yd_samp = yd_med * (10.0 ** rng.normal(0.0, yd_dex, size=n_mc))
    Yb_samp = 1.4 * Yd_samp

    if corr_len_kpc > 0.0 and n_r > 1:
        dist_mat = np.abs(R0_arr[:, None] - R0_arr[None, :])
        cov = (eV_arr[:, None] * eV_arr[None, :]) * np.exp(-dist_mat / corr_len_kpc) + np.eye(n_r) * 1e-8
        L = np.linalg.cholesky(cov)
        dV = rng.standard_normal((n_mc, n_r)) @ L.T
    else:
        dV = rng.normal(0.0, 1.0, size=(n_mc, n_r)) * eV_arr[None, :]

    V_mat = np.maximum(0.5, (V0_arr[None, :] + dV) * sin_fac[:, None])
    vg2_base = signed_sq(Vg0_arr).copy()
    if fixed_rg_over_rd is not None:
        pfac = freeman_proxy_rescale(R0_arr, Rdisk, fixed_rg_over_rd)
        vg2_base = np.where(vg2_base > 0.0, vg2_base * pfac, vg2_base)
        rg0 = fixed_rg_over_rd * Rdisk
    Vg2_mat = vg2_base[None, :] * lam_D[:, None]

    if mode in ("M2", "M2_HIproxy", "M3", "M3_HIproxy", "M4", "M4_HIproxy"):
        q_samp = rng.uniform(q_thick_range[0], q_thick_range[1], size=n_mc)
        y_clip = np.clip(R0_arr / max(rg0, 0.1), 0.05, 15.0)
        pts_y = np.broadcast_to(y_clip[None, :], (n_mc, n_r))
        pts_q = np.broadcast_to(q_samp[:, None], (n_mc, n_r))
        soft = np.clip(thick_interp(np.stack([pts_y, pts_q], axis=-1)), 0.3, 1.0)
        Vg2_mat = np.where(Vg2_mat > 0.0, Vg2_mat * soft, Vg2_mat)

        if fixed_rg_over_rd is None and (apply_hi_proxy_unc or "HIproxy" in mode) and (gal_name in UNMEASURED_HI_PROXY_GALAXIES):
            rg_ratio = rng.uniform(2.0, 3.5, size=n_mc) / 2.0
            y_base = np.maximum(R0_arr / (2.0 * Rdisk), 1e-3)
            v2_base = freeman_v2_dimless(y_base)[None, :]
            v2_new = freeman_v2_dimless(y_base[None, :] / rg_ratio[:, None]) / rg_ratio[:, None]
            proxy_fac = np.clip(v2_new / np.maximum(v2_base, 1e-12), 0.1, 2.0)
            Vg2_mat = np.where(Vg2_mat > 0.0, Vg2_mat * proxy_fac, Vg2_mat)

    if mode in ("M3", "M3_HIproxy", "M4", "M4_HIproxy"):
        y_ad = R0_arr / max(rg0, 0.1)
        if not ad_applied:
            if sigma_hi_std > 0.0:
                sig_hi = np.clip(rng.normal(sigma_hi_mean, sigma_hi_std, size=n_mc), 3.0, 15.0)
            else:
                sig_hi = np.full(n_mc, sigma_hi_mean)
            V_mat = np.sqrt(V_mat ** 2 + (sig_hi[:, None] ** 2) * y_ad[None, :])
        else:
            dsig = rng.normal(0.0, 2.5, size=n_mc)
            v_ad2 = np.sign(dsig)[:, None] * (dsig[:, None] ** 2) * y_ad[None, :]
            V_mat = np.sqrt(np.maximum(1.0, V_mat ** 2 + v_ad2))

    if mode in ("M4", "M4_HIproxy"):
        phi_b = rng.uniform(0.0, np.pi, size=n_mc)
        rfid_nom = 2.0 * (float(np.max(V0_arr)) / 70.0)
        w_r = np.exp(-0.5 * (R0_arr / max(2.0 * rfid_nom, 1.0)) ** 2)
        V_mat = np.maximum(1.0, V_mat - a_nc_kms * np.cos(2.0 * phi_b)[:, None] * w_r[None, :])

    Vb2_mat = (
        Vg2_mat
        + (Yd_samp * lam_D)[:, None] * signed_sq(Vd0_arr)[None, :]
        + (Yb_samp * lam_D)[:, None] * signed_sq(Vb0_arr)[None, :]
    )
    Vbar_mat = np.sign(Vb2_mat) * np.sqrt(np.abs(Vb2_mat))

    Vmax_s = np.max(V_mat, axis=1)
    rfid_s = 2.0 * (Vmax_s / 70.0)
    r_eff_s = rfid_s / lam_D

    R_ext = np.concatenate([[0.0], R0_arr])
    V_ext = np.concatenate([np.zeros((n_mc, 1)), V_mat], axis=1)
    Vb_ext = np.concatenate([np.zeros((n_mc, 1)), Vbar_mat], axis=1)

    idx = np.clip(np.searchsorted(R_ext, r_eff_s, side="right") - 1, 0, n_r - 1)
    t = np.clip((r_eff_s - R_ext[idx]) / np.maximum(R_ext[idx + 1] - R_ext[idx], 1e-12), 0.0, 1.0)
    rows_idx = np.arange(n_mc)

    Vfid_s = V_ext[rows_idx, idx] * (1.0 - t) + V_ext[rows_idx, idx + 1] * t
    Vbfid_s = Vb_ext[rows_idx, idx] * (1.0 - t) + Vb_ext[rows_idx, idx + 1] * t

    eta_rot_s = Vfid_s / np.maximum(Vmax_s, 1e-6)
    eta_bar_s = np.sign(Vbfid_s) * (Vbfid_s / np.maximum(Vfid_s, 1e-6)) ** 2
    eta_dm_s = eta_rot_s * np.sqrt(np.maximum(0.0, 1.0 - np.maximum(0.0, eta_bar_s)))

    q_er = np.percentile(eta_rot_s, [16, 50, 84])
    q_eb = np.percentile(eta_bar_s, [16, 50, 84])
    q_edm = np.percentile(eta_dm_s, [16, 50, 84, 95, 97.5])

    return {
        "eta_rot_med": float(q_er[1]),
        "eta_rot_16": float(q_er[0]),
        "eta_rot_84": float(q_er[2]),
        "eta_bar_med": float(q_eb[1]),
        "eta_bar_16": float(q_eb[0]),
        "eta_bar_84": float(q_eb[2]),
        "eta_dm_med": float(q_edm[1]),
        "eta_dm_16": float(q_edm[0]),
        "eta_dm_84": float(q_edm[2]),
        "eta_dm_95": float(q_edm[3]),
        "eta_dm_975": float(q_edm[4]),
        "p_in_035": float(np.mean(eta_dm_s >= 0.35)),
        "p_in_038": float(np.mean(eta_dm_s >= 0.38)),
        "p_in_042": float(np.mean(eta_dm_s >= 0.42)),
        "p_etabar_le_1": float(np.mean(eta_bar_s <= 1.0)),
    }


# ---------------------------------------------------------------------------
# 3. Population-Level Forward Mock-Observation Experiment (all 94 SPARC dwarfs)
# ---------------------------------------------------------------------------
def calibrate_halo_m200_for_vmax(
    R: np.ndarray,
    Vbar2_true: np.ndarray,
    Vmax_target: float,
    Reff: float,
    L36: float,
    profile: str = "coreNFW",
    n_core: float = 0.5,
    yd_true: float = 0.5,
) -> float:
    """Find median-concentration halo mass M_200 such that max_r V_tot(r) matches Vmax_target."""
    def f(logM):
        m200 = 10.0 ** logM
        c200 = c200_dutton_maccio(m200)
        if profile == "NFW":
            vdm = nfw_vcirc(R, m200, c200)
        elif profile == "coreNFW":
            vdm = corenfw_vcirc(R, m200, c200, 1.75 * Reff, n_core)
        elif profile == "DC14":
            logX = np.log10(max(yd_true * L36 / m200, 1e-5))
            vdm = dc14_vcirc(R, m200, c200, logX)
        else:
            raise ValueError(profile)
        vtot = np.sqrt(np.maximum(1.0, vdm ** 2 + Vbar2_true))
        return float(np.max(vtot)) - Vmax_target

    try:
        return 10.0 ** brentq(f, 8.2, 12.6, xtol=1e-3)
    except ValueError:
        return 10.0 ** np.clip(9.5 + 3.0 * np.log10(max(Vmax_target, 15.0) / 30.0), 8.5, 12.2)


def exact_ks_batch(samples_2d: np.ndarray, pool_sorted: np.ndarray) -> np.ndarray:
    """Exact vectorized 2-sample KS statistic of each row of samples_2d (R, m)
    against sorted pooled reference array pool_sorted (M,), handling ties exactly
    (matches scipy.stats.ks_2samp to < 1e-14).
    """
    x = np.sort(samples_2d, axis=1)
    R, m = x.shape
    M = len(pool_sorted)
    fy_right = np.searchsorted(pool_sorted, x, side="right") / M
    fy_left = np.searchsorted(pool_sorted, x, side="left") / M
    k = np.arange(m, dtype=float)[None, :]
    is_last = np.ones((R, m), dtype=bool)
    is_last[:, :-1] = x[:, :-1] != x[:, 1:]
    is_first = np.ones((R, m), dtype=bool)
    is_first[:, 1:] = x[:, 1:] != x[:, :-1]
    d1 = np.where(is_last, np.abs((k + 1.0) / m - fy_right), 0.0)
    d2 = np.where(is_first, np.abs(k / m - fy_left), 0.0)
    return np.maximum(np.max(d1, axis=1), np.max(d2, axis=1))


def run_population_forward_mocks(
    dwarfs: pd.DataFrame,
    rc_groups: dict,
    thick_interp,
    n_rep: int = 500,
    seed: int = 4242,
    verbose: bool = True,
    sbeff_map: dict | None = None,
) -> dict:
    """Generate N_rep synthetic SPARC-matched dwarf catalogs (94 galaxies each)
    from true equilibrium LCDM halos (NFW, coreNFW r_c=1.75 R_e, DC14),
    with exact per-scenario M_200 calibration, noiseless baselines,
    SS20 re-cut sensitivity tracking, Q-stratified counts (Q=1 vs Q>=2),
    and exploratory Q-stratified / V_max-scaled diagnostic checks.
    """
    scenarios = [
        ("NFW_sym_only",          dict(prof="NFW",     nlo=0.0, nhi=0.0, thick=False, ad_omit=False, yd_true=0.50, anc=0.0,  diseq=0.0)),
        ("coreNFW_mix_sym_only",  dict(prof="coreNFW", nlo=0.0, nhi=1.0, thick=False, ad_omit=False, yd_true=0.50, anc=0.0,  diseq=0.0)),
        ("coreNFW175_sym_only",   dict(prof="coreNFW", nlo=0.5, nhi=1.0, thick=False, ad_omit=False, yd_true=0.50, anc=0.0,  diseq=0.0)),
        ("DC14_sym_only",         dict(prof="DC14",    nlo=0.0, nhi=0.0, thick=False, ad_omit=False, yd_true=0.50, anc=0.0,  diseq=0.0)),
        ("coreNFW_mix_thickAD",   dict(prof="coreNFW", nlo=0.0, nhi=1.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=0.0,  diseq=0.0)),
        ("coreNFW_mix_thAD_nc5",  dict(prof="coreNFW", nlo=0.0, nhi=1.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=5.0,  diseq=0.0)),
        ("coreNFW_mix_thAD_nc10", dict(prof="coreNFW", nlo=0.0, nhi=1.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=10.0, diseq=0.0)),
        ("coreNFW_mix_thAD_blue", dict(prof="coreNFW", nlo=0.0, nhi=1.0, thick=True,  ad_omit=True,  yd_true=0.35, anc=5.0,  diseq=0.0)),
        ("coreNFW175_thickAD",    dict(prof="coreNFW", nlo=0.5, nhi=1.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=0.0,  diseq=0.0)),
        ("coreNFW175_thAD_nc10",  dict(prof="coreNFW", nlo=0.5, nhi=1.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=10.0, diseq=0.0)),
        ("coreNFW175_thAD_dis10", dict(prof="coreNFW", nlo=0.5, nhi=1.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=7.0,  diseq=0.10)),
        ("NFW_thAD_nc10",         dict(prof="NFW",     nlo=0.0, nhi=0.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=10.0, diseq=0.0)),
        ("NFW_thAD_nc15",         dict(prof="NFW",     nlo=0.0, nhi=0.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=15.0, diseq=0.0)),
        ("NFW_thAD_dis10_nc7",    dict(prof="NFW",     nlo=0.0, nhi=0.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=7.0,  diseq=0.10)),
        ("NFW_thAD_dis15_nc10",   dict(prof="NFW",     nlo=0.0, nhi=0.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=10.0, diseq=0.15)),
        ("DC14_thAD_nc10",        dict(prof="DC14",    nlo=0.0, nhi=0.0, thick=True,  ad_omit=True,  yd_true=0.50, anc=10.0, diseq=0.0)),
    ]

    # Exploratory Q-stratified & V_max-scaled diagnostic scenarios (appended after
    # the 16 uniform-Q scenarios so RNG streams for scenarios 0..15 stay identical)
    q_strat_scenarios = [
        (
            "Qstrat_mix_q1nc0_q23nc10",
            dict(prof="coreNFW", nlo=0.0, nhi=1.0, thick=True, ad_omit=True, yd_true=0.50,
                 anc=0.0, diseq=0.0, anc_q23=10.0, diseq_q23=0.0),
        ),
        (
            "Qstrat_mix_q1sym_q23nc10",
            dict(prof="coreNFW", nlo=0.0, nhi=1.0, thick=False, ad_omit=False, yd_true=0.50,
                 anc=0.0, diseq=0.0, thick_q23=True, ad_omit_q23=True, anc_q23=10.0, diseq_q23=0.0),
        ),
        (
            "Qstrat_mix_q1nc0_q23f15",
            dict(prof="coreNFW", nlo=0.0, nhi=1.0, thick=True, ad_omit=True, yd_true=0.50,
                 anc=0.0, diseq=0.0, anc_q23=0.0, fnc_q23=0.15, diseq_q23=0.0),
        ),
        (
            "Qstrat_mix_q1nc0_q23f15d10",
            dict(prof="coreNFW", nlo=0.0, nhi=1.0, thick=True, ad_omit=True, yd_true=0.50,
                 anc=0.0, diseq=0.0, anc_q23=0.0, fnc_q23=0.15, diseq_q23=0.10),
        ),
    ]

    # Unique calibration keys (prof, n_mean, thick, yd_true) + noiseless keys
    cal_keys = set()
    for _, cfg in scenarios + q_strat_scenarios:
        n_mean = 0.5 * (cfg["nlo"] + cfg["nhi"])
        cal_keys.add((cfg["prof"], round(n_mean, 4), bool(cfg["thick"]), round(cfg["yd_true"], 4)))
        if "thick_q23" in cfg:
            cal_keys.add((cfg["prof"], round(n_mean, 4), bool(cfg["thick_q23"]), round(cfg["yd_true"], 4)))
    for nl_key in [
        ("NFW", 0.0, False, 0.5),
        ("DC14", 0.0, False, 0.5),
        ("coreNFW", 1.0, False, 0.5),
        ("coreNFW", 0.5, False, 0.5),
    ]:
        cal_keys.add(nl_key)

    precal = {}
    for _, row in dwarfs.iterrows():
        g = row["Galaxy"]
        grp = rc_groups[g]
        R = grp["R"].values.astype(float)
        Vg, Vd, Vb = grp["Vgas"].values, grp["Vdisk"].values, grp["Vbul"].values
        rg0 = float(row["R_g_est"])
        y_c = np.clip(R / max(rg0, 0.1), 0.05, 15.0)
        soft_med = np.clip(thick_interp(np.column_stack([y_c, np.full_like(y_c, 0.25)])), 0.3, 1.0)
        vg2_thin = signed_sq(Vg)
        vg2_thick = np.where(vg2_thin > 0.0, vg2_thin * soft_med, vg2_thin)
        vd2, vb2 = signed_sq(Vd), signed_sq(Vb)
        L36 = float(row["L36"]) * 1e9
        Reff = float(row["Reff"])
        Vmax = float(row["Vmax"])

        m200_map = {}
        for ck in cal_keys:
            prof, n_m, th_fl, yd_t = ck
            vg2_use = vg2_thick if th_fl else vg2_thin
            vb2_use = vg2_use + yd_t * vd2 + (1.4 * yd_t) * vb2
            m200_map[ck] = calibrate_halo_m200_for_vmax(R, vb2_use, Vmax, Reff, L36, prof, n_core=n_m, yd_true=yd_t)

        precal[g] = {
            "R": R,
            "Vg": Vg.astype(float),
            "Vd": Vd.astype(float),
            "Vb": Vb.astype(float),
            "eV": grp["e_Vobs"].values.astype(float),
            "vg2_thin": vg2_thin,
            "vd2": vd2,
            "vb2": vb2,
            "y_c": y_c,
            "y_ad": R / max(rg0, 0.1),
            "D0": float(row["D"]),
            "eD": float(row["e_D"]),
            "inc0": float(row["Inc"]),
            "einc": float(row["e_Inc"]),
            "Reff": Reff,
            "L36": L36,
            "Vmax": Vmax,
            "Q": int(row["Q"]),
            "ad_in_sparc": bool(row["ad_in_sparc"]),
            "m200_map": m200_map,
        }

    # Exact noiseless median-c200 SPARC-baryon baselines
    gal_list = list(dwarfs["Galaxy"].values)
    noiseless_out = {}
    for nl_name, ck in [
        ("NFW_noiseless", ("NFW", 0.0, False, 0.5)),
        ("DC14_noiseless", ("DC14", 0.0, False, 0.5)),
        ("coreNFW_n1_noiseless", ("coreNFW", 1.0, False, 0.5)),
        ("coreNFW_n05_noiseless", ("coreNFW", 0.5, False, 0.5)),
    ]:
        prof, n_m, _, yd_t = ck
        c_all = c_q1 = c_q12 = c_box = c_reg2 = c_reg2_q1 = c_gt1 = 0
        box_er_list = []
        for g in gal_list:
            pc = precal[g]
            R0 = pc["R"]
            m200 = pc["m200_map"][ck]
            c200 = c200_dutton_maccio(m200)
            if prof == "NFW":
                vdm = nfw_vcirc(R0, m200, c200)
            elif prof == "coreNFW":
                vdm = corenfw_vcirc(R0, m200, c200, 1.75 * pc["Reff"], n_m)
            else:
                logX = np.log10(max(yd_t * pc["L36"] / m200, 1e-5))
                vdm = dc14_vcirc(R0, m200, c200, logX)
            vb2_thin = pc["vg2_thin"] + 0.5 * pc["vd2"] + 0.7 * pc["vb2"]
            vtot = np.sqrt(np.maximum(1.0, vdm ** 2 + vb2_thin))
            met = compute_eta_metrics(R0, vtot, pc["Vg"], pc["Vd"], pc["Vb"], 0.5, 0.7, "linear")
            er, eb, edm = met["eta_rot"], met["eta_bar"], met["eta_dm"]
            is_out = (edm < 0.38) and (er < 0.65)
            is_box = (er < 0.55) and (eb > 0.40)
            is_r2 = (er < 0.45) and (eb > 0.40)
            if is_out:
                c_all += 1
                if pc["Q"] == 1:
                    c_q1 += 1
                if pc["Q"] <= 2:
                    c_q12 += 1
            if is_box:
                c_box += 1
                box_er_list.append(er)
            if is_r2:
                c_reg2 += 1
                if pc["Q"] == 1:
                    c_reg2_q1 += 1
            if eb > 1.0:
                c_gt1 += 1
        noiseless_out[nl_name] = {
            "all94_etadm038": c_all,
            "Q1_etadm038": c_q1,
            "Q23_etadm038": c_all - c_q1,
            "Q12_etadm038": c_q12,
            "all94_box_r055_b040": c_box,
            "all94_reg2_r045_b040": c_reg2,
            "Q1_reg2_r045_b040": c_reg2_q1,
            "all94_etabar_gt1": c_gt1,
            "min_eta_rot_in_box": float(min(box_er_list)) if box_er_list else None,
        }
        if verbose:
            print(
                f"  [Noiseless {nl_name:20s}] All94={c_all:2d} | Q1={c_q1:2d} | Q>=2={c_all-c_q1:2d} | "
                f"Box={c_box:2d} | Reg2={c_reg2:2d} | eb>1={c_gt1} | "
                f"min_er_box={noiseless_out[nl_name]['min_eta_rot_in_box']}"
            )

    # Observed counts for exact comparison
    obs_all = int(((dwarfs["eta_dm"] < 0.38) & (dwarfs["eta_rot"] < 0.65)).sum())
    obs_q1 = int(((dwarfs["eta_dm"] < 0.38) & (dwarfs["eta_rot"] < 0.65) & (dwarfs["Q"] == 1)).sum())
    obs_q23 = obs_all - obs_q1
    obs_q12 = int(((dwarfs["eta_dm"] < 0.38) & (dwarfs["eta_rot"] < 0.65) & (dwarfs["Q"] <= 2)).sum())
    obs_box = int(((dwarfs["eta_rot"] < 0.55) & (dwarfs["eta_bar"] > 0.40)).sum())
    obs_reg2 = int(((dwarfs["eta_rot"] < 0.45) & (dwarfs["eta_bar"] > 0.40)).sum())
    obs_reg2_q1 = int(((dwarfs["eta_rot"] < 0.45) & (dwarfs["eta_bar"] > 0.40) & (dwarfs["Q"] == 1)).sum())
    obs_gt1 = int((dwarfs["eta_bar"] > 1.0).sum())
    obs_gt1_q1 = int(((dwarfs["eta_bar"] > 1.0) & (dwarfs["Q"] == 1)).sum())

    n_q1_tot = int((dwarfs["Q"] == 1).sum())
    n_q23_tot = int((dwarfs["Q"] >= 2).sum())
    q_odds, q_fisher_p = fisher_exact([[obs_q1, n_q1_tot - obs_q1], [obs_q23, n_q23_tot - obs_q23]])

    # Observed bulk eta_DM distributions and confounder-controlled Q=1 vs Q>=2 audit
    q_arr = dwarfs["Q"].values.astype(int)
    obs_edm_all = dwarfs["eta_dm"].values.astype(float)
    obs_edm_q1 = obs_edm_all[q_arr == 1]
    obs_edm_q23 = obs_edm_all[q_arr >= 2]
    _, mw_q1_q23_p = mannwhitneyu(obs_edm_q1, obs_edm_q23, alternative="two-sided")

    confounder_audit = {
        "eta_dm_med_all": float(np.median(obs_edm_all)),
        "eta_dm_iqr_all": [float(np.percentile(obs_edm_all, 25)), float(np.percentile(obs_edm_all, 75))],
        "eta_dm_med_Q1": float(np.median(obs_edm_q1)),
        "eta_dm_iqr_Q1": [float(np.percentile(obs_edm_q1, 25)), float(np.percentile(obs_edm_q1, 75))],
        "eta_dm_med_Q23": float(np.median(obs_edm_q23)),
        "eta_dm_iqr_Q23": [float(np.percentile(obs_edm_q23, 25)), float(np.percentile(obs_edm_q23, 75))],
        "mannwhitney_q1_vs_q23_p": float(mw_q1_q23_p),
    }
    if sbeff_map is not None:
        sbeff_arr = np.array([float(sbeff_map[g]) for g in gal_list])
        rho_all, p_all_sb = spearmanr(sbeff_arr, obs_edm_all)
        rho_q1, p_q1_sb = spearmanr(sbeff_arr[q_arr == 1], obs_edm_q1)
        y_out = ((dwarfs["eta_dm"] < 0.38) & (dwarfs["eta_rot"] < 0.65)).astype(float).values
        log_vm = np.log10(dwarfs["Vmax"].values.astype(float))
        log_sb = np.log10(np.maximum(sbeff_arr, 1e-3))
        log_re = np.log10(np.maximum(dwarfs["Reff"].values.astype(float), 1e-3))
        is_q23_f = (q_arr >= 2).astype(float)
        X_full = np.column_stack([np.ones(len(gal_list)), is_q23_f, log_vm, log_sb, log_re])
        X_red = np.column_stack([np.ones(len(gal_list)), log_vm, log_sb, log_re])

        def _fit_logit(X_mat):
            res_l = minimize(lambda b: float(np.sum(np.logaddexp(0.0, X_mat @ b) - y_out * (X_mat @ b))),
                             np.zeros(X_mat.shape[1]), method="BFGS")
            return res_l.x, float(res_l.fun)

        b_full, nll_full = _fit_logit(X_full)
        _, nll_red = _fit_logit(X_red)
        lr_stat = float(2.0 * (nll_red - nll_full))
        lr_p = float(1.0 - chi2_dist.cdf(lr_stat, df=1))
        confounder_audit.update({
            "spearman_SBeff_etadm_all": {"rho": float(rho_all), "p": float(p_all_sb)},
            "spearman_SBeff_etadm_Q1": {"rho": float(rho_q1), "p": float(p_q1_sb)},
            "logistic_q23_controlling_Vmax_SBeff_Reff": {
                "beta_q23": float(b_full[1]),
                "odds_ratio": float(np.exp(b_full[1])),
                "lr_stat": lr_stat,
                "lr_p": lr_p,
            },
        })

    results = {
        "n_rep": n_rep,
        "observed": {
            "all94_etadm038": obs_all, "Q1_etadm038": obs_q1, "Q23_etadm038": obs_q23, "Q12_etadm038": obs_q12,
            "all94_box_r055_b040": obs_box, "all94_reg2_r045_b040": obs_reg2,
            "Q1_reg2_r045_b040": obs_reg2_q1, "all94_etabar_gt1": obs_gt1, "Q1_etabar_gt1": obs_gt1_q1,
            "Q1_total": n_q1_tot, "Q23_total": n_q23_tot,
            "fisher_q1_vs_q23_odds": float(q_odds), "fisher_q1_vs_q23_p": float(q_fisher_p),
            "bulk_and_confounder_audit": confounder_audit,
        },
        "noiseless": noiseless_out,
        "scenarios": {},
        "q_stratified_diagnostics": {},
    }

    def run_one_scenario(s_idx: int, s_name: str, cfg: dict) -> dict:
        rng = np.random.default_rng(seed + s_idx * 131)
        cnt_all = np.zeros(n_rep, dtype=int)
        cnt_q1 = np.zeros(n_rep, dtype=int)
        cnt_q23 = np.zeros(n_rep, dtype=int)
        cnt_q12 = np.zeros(n_rep, dtype=int)
        cnt_box = np.zeros(n_rep, dtype=int)
        cnt_reg2 = np.zeros(n_rep, dtype=int)
        cnt_reg2_q1 = np.zeros(n_rep, dtype=int)
        cnt_gt1 = np.zeros(n_rep, dtype=int)
        cnt_gt1_q1 = np.zeros(n_rep, dtype=int)
        edm_mat = np.empty((n_rep, len(gal_list)), dtype=float)

        # SS20 selection re-cut counters (inc_obs > 30, R_last_obs >= 2 r_fid_obs, Vmax_obs < 150)
        rc_pass = np.zeros(n_rep, dtype=int)
        rc_all = np.zeros(n_rep, dtype=int)
        rc_q1 = np.zeros(n_rep, dtype=int)
        rc_q23 = np.zeros(n_rep, dtype=int)
        rc_box = np.zeros(n_rep, dtype=int)
        rc_reg2 = np.zeros(n_rep, dtype=int)

        n_mean = round(0.5 * (cfg["nlo"] + cfg["nhi"]), 4)

        for gi, g in enumerate(gal_list):
            pc = precal[g]
            R0 = pc["R"]
            n_r = len(R0)
            eV = pc["eV"]
            is_q23 = pc["Q"] >= 2
            thick_g = bool(cfg.get("thick_q23", cfg["thick"]) if is_q23 else cfg["thick"])
            ad_omit_g = bool(cfg.get("ad_omit_q23", cfg["ad_omit"]) if is_q23 else cfg["ad_omit"])
            anc_g = float(cfg.get("anc_q23", cfg["anc"]) if is_q23 else cfg["anc"])
            fnc_g = float(cfg.get("fnc_q23", cfg.get("fnc", 0.0)) if is_q23 else cfg.get("fnc", 0.0))
            diseq_g = float(cfg.get("diseq_q23", cfg["diseq"]) if is_q23 else cfg["diseq"])
            amp_nc_g = anc_g + fnc_g * pc["Vmax"]

            ck = (cfg["prof"], n_mean, thick_g, round(cfg["yd_true"], 4))
            m200 = pc["m200_map"][ck]

            c_med = c200_dutton_maccio(m200)
            c_draws = c_med * (10.0 ** rng.normal(0.0, 0.11, size=n_rep))
            n_draws = rng.uniform(cfg["nlo"], cfg["nhi"], size=n_rep) if cfg["nhi"] > cfg["nlo"] else np.full(n_rep, cfg["nlo"])

            if cfg["prof"] in ("NFW", "coreNFW"):
                r200 = r200_from_m200(m200)
                rs = r200 / c_draws[:, None]
                x = R0[None, :] / rs
                gc = np.log(1.0 + c_draws[:, None]) - c_draws[:, None] / (1.0 + c_draws[:, None])
                gx = np.log(1.0 + x) - x / (1.0 + x)
                m_enc = m200 * gx / gc
                if cfg["prof"] == "coreNFW":
                    rc = 1.75 * pc["Reff"]
                    f_tanh = np.tanh(R0[None, :] / rc)
                    m_enc = m_enc * (f_tanh ** n_draws[:, None])
                Vdm_mat = np.sqrt(np.maximum(0.0, G_KPC * m_enc / np.maximum(R0[None, :], 1e-12)))
            else:
                logX = np.log10(max(cfg["yd_true"] * pc["L36"] / m200, 1e-5))
                Vdm_mat = dc14_vcirc_batch(R0, m200, c_draws, logX)

            yd_true_s = cfg["yd_true"] * (10.0 ** rng.normal(0.0, 0.11, size=n_rep))
            if thick_g:
                q_s = rng.uniform(0.15, 0.40, size=n_rep)
                pts_y = np.broadcast_to(pc["y_c"][None, :], (n_rep, n_r))
                pts_q = np.broadcast_to(q_s[:, None], (n_rep, n_r))
                soft = np.clip(thick_interp(np.stack([pts_y, pts_q], axis=-1)), 0.3, 1.0)
                vg2_true = np.where(pc["vg2_thin"][None, :] > 0.0, pc["vg2_thin"][None, :] * soft, pc["vg2_thin"][None, :])
            else:
                vg2_true = np.broadcast_to(pc["vg2_thin"][None, :], (n_rep, n_r))

            vb2_true = vg2_true + yd_true_s[:, None] * pc["vd2"][None, :] + (1.4 * yd_true_s)[:, None] * pc["vb2"][None, :]
            Vcirc_true = np.sqrt(np.maximum(1.0, Vdm_mat ** 2 + vb2_true))

            Vrot_mat = Vcirc_true.copy()
            if ad_omit_g and (not pc["ad_in_sparc"]):
                sig_hi = np.clip(rng.normal(8.0, 2.0, size=n_rep), 4.0, 14.0)
                Vrot_mat = np.sqrt(np.maximum(1.0, Vrot_mat ** 2 - (sig_hi[:, None] ** 2) * pc["y_ad"][None, :]))

            rfid_nom = 2.0 * (float(np.max(Vcirc_true[0])) / 70.0)
            w_r = np.exp(-0.5 * (R0 / max(2.0 * rfid_nom, 1.0)) ** 2)
            if amp_nc_g > 0.0:
                phi_b = rng.uniform(0.0, np.pi, size=n_rep)
                Vrot_mat = np.maximum(1.0, Vrot_mat + amp_nc_g * np.cos(2.0 * phi_b)[:, None] * w_r[None, :])
            if diseq_g > 0.0:
                Vrot_mat = np.maximum(1.0, Vrot_mat * (1.0 - diseq_g * w_r[None, :]))

            lam_D_obs = np.clip(rng.normal(pc["D0"], pc["eD"], size=n_rep), 0.25 * pc["D0"], 3.0 * pc["D0"]) / pc["D0"]
            inc_obs = np.clip(rng.normal(pc["inc0"], pc["einc"], size=n_rep), 15.0, 89.5)
            sin_fac_obs = np.sin(np.deg2rad(pc["inc0"])) / np.sin(np.deg2rad(inc_obs))
            noise_V = rng.normal(0.0, 1.0, size=(n_rep, n_r)) * eV[None, :]
            Vobs_mat = np.maximum(0.5, Vrot_mat * sin_fac_obs[:, None] + noise_V)

            vb2_obs = lam_D_obs[:, None] * (pc["vg2_thin"][None, :] + 0.5 * pc["vd2"][None, :] + 0.7 * pc["vb2"][None, :])
            Vbar_obs = np.sign(vb2_obs) * np.sqrt(np.abs(vb2_obs))

            Vmax_o = np.max(Vobs_mat, axis=1)
            rfid_o = 2.0 * (Vmax_o / 70.0)
            r_eff = rfid_o / lam_D_obs

            R_ext = np.concatenate([[0.0], R0])
            V_ext = np.concatenate([np.zeros((n_rep, 1)), Vobs_mat], axis=1)
            Vb_ext = np.concatenate([np.zeros((n_rep, 1)), Vbar_obs], axis=1)
            idx = np.clip(np.searchsorted(R_ext, r_eff, side="right") - 1, 0, n_r - 1)
            t = np.clip((r_eff - R_ext[idx]) / np.maximum(R_ext[idx + 1] - R_ext[idx], 1e-12), 0.0, 1.0)
            rr = np.arange(n_rep)
            Vfid_o = V_ext[rr, idx] * (1.0 - t) + V_ext[rr, idx + 1] * t
            Vbfid_o = Vb_ext[rr, idx] * (1.0 - t) + Vb_ext[rr, idx + 1] * t

            er_o = Vfid_o / np.maximum(Vmax_o, 1e-6)
            eb_o = np.sign(Vbfid_o) * (Vbfid_o / np.maximum(Vfid_o, 1e-6)) ** 2
            edm_o = er_o * np.sqrt(np.maximum(0.0, 1.0 - np.maximum(0.0, eb_o)))
            edm_mat[:, gi] = edm_o

            is_out = (edm_o < 0.38) & (er_o < 0.65)
            is_box = (er_o < 0.55) & (eb_o > 0.40)
            is_reg2 = (er_o < 0.45) & (eb_o > 0.40)
            cnt_all += is_out.astype(int)
            if pc["Q"] == 1:
                cnt_q1 += is_out.astype(int)
                cnt_reg2_q1 += is_reg2.astype(int)
                cnt_gt1_q1 += (eb_o > 1.0).astype(int)
            else:
                cnt_q23 += is_out.astype(int)
            if pc["Q"] <= 2:
                cnt_q12 += is_out.astype(int)
            cnt_box += is_box.astype(int)
            cnt_reg2 += is_reg2.astype(int)
            cnt_gt1 += (eb_o > 1.0).astype(int)

            # SS20 selection re-cut
            pass_ss20 = (inc_obs > 30.0) & (R0[-1] >= 2.0 * r_eff) & (Vmax_o < 150.0)
            rc_pass += pass_ss20.astype(int)
            rc_all += (pass_ss20 & is_out).astype(int)
            if pc["Q"] == 1:
                rc_q1 += (pass_ss20 & is_out).astype(int)
            else:
                rc_q23 += (pass_ss20 & is_out).astype(int)
            rc_box += (pass_ss20 & is_box).astype(int)
            rc_reg2 += (pass_ss20 & is_reg2).astype(int)

        def summ(arr, obs_val):
            return {
                "mean": float(np.mean(arr)),
                "std": float(np.std(arr)),
                "p16": float(np.percentile(arr, 16)),
                "med": float(np.median(arr)),
                "p84": float(np.percentile(arr, 84)),
                "p95": float(np.percentile(arr, 95)),
                "p_ge_obs": float(np.mean(arr >= obs_val)),
                "p_le_obs": float(np.mean(arr <= obs_val)),
            }

        def bulk_summ(mat_sub: np.ndarray, obs_sub: np.ndarray) -> dict:
            meds = np.median(mat_sub, axis=1)
            pool_s = np.sort(mat_sub.ravel())
            d_obs = float(exact_ks_batch(obs_sub[None, :], pool_s)[0])
            d_mock = exact_ks_batch(mat_sub, pool_s)
            pct_grid = np.linspace(0.0, 100.0, 101)
            return {
                "med_mean": float(np.mean(meds)),
                "med_std": float(np.std(meds)),
                "ks_stat": d_obs,
                "ks_p_mc": float(np.mean(d_mock >= d_obs)),
                "cdf_quantiles_0_100": [round(float(v), 4) for v in np.percentile(pool_s, pct_grid)],
            }

        sc = {
            "all94_etadm038": summ(cnt_all, obs_all),
            "Q1_etadm038": summ(cnt_q1, obs_q1),
            "Q23_etadm038": summ(cnt_q23, obs_q23),
            "Q12_etadm038": summ(cnt_q12, obs_q12),
            "all94_box_r055_b040": summ(cnt_box, obs_box),
            "all94_reg2_r045_b040": summ(cnt_reg2, obs_reg2),
            "Q1_reg2_r045_b040": summ(cnt_reg2_q1, obs_reg2_q1),
            "all94_etabar_gt1": summ(cnt_gt1, obs_gt1),
            "Q1_etabar_gt1": summ(cnt_gt1_q1, obs_gt1_q1),
            "bulk_eta_dm": {
                "all94": bulk_summ(edm_mat, obs_edm_all),
                "Q1": bulk_summ(edm_mat[:, q_arr == 1], obs_edm_q1),
                "Q23": bulk_summ(edm_mat[:, q_arr >= 2], obs_edm_q23),
            },
            "ss20_recut": {
                "n_pass_mean": float(np.mean(rc_pass)),
                "all_etadm038": summ(rc_all, obs_all),
                "Q1_etadm038": summ(rc_q1, obs_q1),
                "Q23_etadm038": summ(rc_q23, obs_q23),
                "box_r055_b040": summ(rc_box, obs_box),
                "reg2_r045_b040": summ(rc_reg2, obs_reg2),
            },
        }
        if verbose:
            ba, b1, b23 = sc["bulk_eta_dm"]["all94"], sc["bulk_eta_dm"]["Q1"], sc["bulk_eta_dm"]["Q23"]
            print(
                f"  [PopMock {s_name:27s}] All={sc['all94_etadm038']['mean']:4.1f}±{sc['all94_etadm038']['std']:3.1f} "
                f"(p>={obs_all}:{sc['all94_etadm038']['p_ge_obs']:.3f}; rc:{sc['ss20_recut']['all_etadm038']['mean']:4.1f}) | "
                f"Q1={sc['Q1_etadm038']['mean']:4.1f}±{sc['Q1_etadm038']['std']:3.1f} (p<={obs_q1}:{sc['Q1_etadm038']['p_le_obs']:.3f}) | "
                f"Q>=2={sc['Q23_etadm038']['mean']:4.1f}±{sc['Q23_etadm038']['std']:3.1f} (p>={obs_q23}:{sc['Q23_etadm038']['p_ge_obs']:.3f}) | "
                f"Box={sc['all94_box_r055_b040']['mean']:4.1f} | "
                f"Reg2={sc['all94_reg2_r045_b040']['mean']:4.1f} (p:{sc['all94_reg2_r045_b040']['p_ge_obs']:.3f}) | "
                f"eb>1={sc['all94_etabar_gt1']['mean']:3.1f}±{sc['all94_etabar_gt1']['std']:3.1f} | "
                f"med(A/1/23)={ba['med_mean']:.3f}({ba['ks_p_mc']:.3f})/{b1['med_mean']:.3f}({b1['ks_p_mc']:.3f})/{b23['med_mean']:.3f}({b23['ks_p_mc']:.3f})"
            )
        return sc

    for s_idx, (s_name, cfg) in enumerate(scenarios):
        results["scenarios"][s_name] = run_one_scenario(s_idx, s_name, cfg)

    n_base = len(scenarios)
    for d_idx, (s_name, cfg) in enumerate(q_strat_scenarios):
        results["q_stratified_diagnostics"][s_name] = run_one_scenario(n_base + d_idx, s_name, cfg)

    return results


# ---------------------------------------------------------------------------
# 4. Full Rotation-Curve Bayesian MCMC with LCDM c(M) + SHMR priors
#    (Deterministically seeded, vectorized DE+Stretch emcee, exact V_los
#     fixed-data likelihood with model-side isotropic AD)
# ---------------------------------------------------------------------------
def fit_galaxy_mcmc_corenfw(
    m_row: pd.Series,
    grp: pd.DataFrame,
    n_walkers: int = 32,
    n_burn: int = 2000,
    n_steps: int = 6000,
    seed: int = 123,
    fixed_rc_eta: float | None = None,
    include_nc: bool = False,
    thick_interp=None,
    apply_ad_if_missing: bool = False,
    sigma_shmr: float | None = 0.25,
    rg_over_rd_override: float | None = None,
) -> dict:
    """Cosmological coreNFW MCMC with Dutton & Maccio (2014) c_200(M_200) prior,
    Moster et al. (2013) SHMR prior (sigma_shmr dex; None = flat M200), and
    exact fixed-data V_los likelihood with model-side isotropic asymmetric drift.
    """
    R0 = grp["R"].values.astype(float)
    V0 = grp["Vobs"].values.astype(float)
    eV0 = np.maximum(grp["e_Vobs"].values.astype(float), 0.5)
    Vg0 = grp["Vgas"].values.astype(float)
    Vd0 = grp["Vdisk"].values.astype(float)
    Vb0 = grp["Vbul"].values.astype(float)

    D0, eD = float(m_row["D"]), float(m_row["e_D"])
    inc0, einc = float(m_row["Inc"]), float(m_row["e_Inc"])
    L36 = float(m_row["L36"]) * 1e9
    Reff0 = float(m_row["Reff"])
    Rdisk0 = float(m_row["Rdisk"])
    RHI0 = float(m_row["RHI"])
    rg0 = estimate_gas_scale_length(R0, Vg0, Rdisk0, RHI0)
    Vmax0 = float(np.max(V0))
    rfid0 = 2.0 * (Vmax0 / 70.0)
    ad_applied = has_ad_in_sparc(str(m_row["Ref"]))

    Vg2_base = signed_sq(Vg0).copy()
    if rg_over_rd_override is not None:
        pfac = freeman_proxy_rescale(R0, Rdisk0, rg_over_rd_override)
        Vg2_base = np.where(Vg2_base > 0.0, Vg2_base * pfac, Vg2_base)
        rg0 = rg_over_rd_override * Rdisk0

    if thick_interp is not None:
        y_c = np.clip(R0 / max(rg0, 0.1), 0.05, 15.0)
        soft = np.clip(thick_interp(np.column_stack([y_c, np.full_like(y_c, 0.25)])), 0.3, 1.0)
        Vg2_base = np.where(Vg2_base > 0.0, Vg2_base * soft, Vg2_base)

    Vd2_base = signed_sq(Vd0)
    Vb2_base = signed_sq(Vb0)

    # Isotropic asymmetric drift V_AD^2 = sigma_HI^2 * (R / R_g) (distance-invariant; NEVER scaled by sin(i))
    use_ad = bool(apply_ad_if_missing and (not ad_applied))
    v_ad2 = (8.0 ** 2) * (R0 / max(rg0, 0.1)) if use_ad else np.zeros_like(R0)

    w_nc = np.exp(-0.5 * (R0 / max(2.0 * rfid0, 1.0)) ** 2)
    w_nc_rfid = float(np.exp(-0.5 * (rfid0 / max(2.0 * rfid0, 1.0)) ** 2))

    idx_n = 5
    idx_eta = None
    idx_nc = None
    if fixed_rc_eta is None:
        idx_eta = 6
        ndim = 7
    else:
        ndim = 6
    if include_nc:
        idx_nc = ndim
        ndim += 1

    sin_i0 = np.sin(np.deg2rad(inc0))
    e_lamD = eD / D0
    lamD_lo = max(0.25, 1.0 - 4.0 * e_lamD)
    lamD_hi = 1.0 + 4.0 * e_lamD
    inc_lo = max(15.0, inc0 - 4.0 * einc)
    inc_hi = min(89.8, inc0 + 4.0 * einc)
    log_yd0 = np.log10(0.5)

    def log_prob_vec(theta: np.ndarray):
        single = theta.ndim == 1
        th = np.atleast_2d(theta)
        W = th.shape[0]
        lm, lc, ly, ld, ic = th[:, 0], th[:, 1], th[:, 2], th[:, 3], th[:, 4]
        nc = th[:, idx_n]
        ok = (
            (lm >= 8.5) & (lm <= 12.5)
            & (lc >= 0.2) & (lc <= 1.8)
            & (ly >= -1.0) & (ly <= 0.1)
            & (ld >= lamD_lo) & (ld <= lamD_hi)
            & (ic >= inc_lo) & (ic <= inc_hi)
            & (nc >= 0.0) & (nc <= 1.0)
        )
        if idx_eta is not None:
            le = th[:, idx_eta]
            ok = ok & (le >= -0.7) & (le <= 1.0)
        if idx_nc is not None:
            dv = th[:, idx_nc]
            ok = ok & (dv >= -30.0) & (dv <= 45.0)

        out = np.full(W, -np.inf)
        if not np.any(ok):
            return float(out[0]) if single else out

        lm_k, lc_k, ly_k, ld_k, ic_k, nc_k = lm[ok], lc[ok], ly[ok], ld[ok], ic[ok], nc[ok]
        m200 = 10.0 ** lm_k
        c200 = 10.0 ** lc_k
        Yd = 10.0 ** ly_k

        lp = -0.5 * ((lc_k - np.log10(c200_dutton_maccio(m200))) / 0.11) ** 2
        lp += -0.5 * ((ly_k - log_yd0) / 0.11) ** 2
        lp += -0.5 * ((ld_k - 1.0) / e_lamD) ** 2
        lp += -0.5 * ((ic_k - inc0) / einc) ** 2

        if sigma_shmr is not None:
            m_star = Yd * L36 * (ld_k ** 2)
            logMstar_pred = np.log10(mstar_moster2013(m200))
            lp += -0.5 * ((np.log10(np.maximum(m_star, 1e4)) - logMstar_pred) / sigma_shmr) ** 2

        if idx_nc is not None:
            dv_k = th[ok, idx_nc]
            lp += -0.5 * (dv_k / 25.0) ** 2
        else:
            dv_k = np.zeros_like(lm_k)

        eta_rc_k = (10.0 ** th[ok, idx_eta]) if idx_eta is not None else np.full_like(lm_k, fixed_rc_eta)

        # Vectorized coreNFW across active walkers (K, N_r)
        r200 = (3.0 * m200 / (4.0 * np.pi * 200.0 * RHO_CRIT)) ** (1.0 / 3.0)
        rs = (r200 / c200)[:, None]
        R = ld_k[:, None] * R0[None, :]
        x = R / rs
        gc = (np.log(1.0 + c200) - c200 / (1.0 + c200))[:, None]
        gx = np.log(1.0 + x) - x / (1.0 + x)
        rc = (eta_rc_k * Reff0 * ld_k)[:, None]
        m_enc = m200[:, None] * (gx / gc) * (np.tanh(R / rc) ** nc_k[:, None])
        v_dm2 = np.maximum(0.0, G_KPC * m_enc / np.maximum(R, 1e-12))
        v_bar2 = ld_k[:, None] * (Vg2_base[None, :] + Yd[:, None] * Vd2_base[None, :] + 1.4 * Yd[:, None] * Vb2_base[None, :])
        v_tot2 = v_dm2 + v_bar2
        bad_v = np.any(v_tot2 <= 0.0, axis=1)

        # Model-side isotropic AD + non-circular bias in exact fixed-data V_los space
        if use_ad:
            v_rot_eq = np.sqrt(np.maximum(1e-6, v_tot2 - v_ad2[None, :]))
        else:
            v_rot_eq = np.sqrt(np.maximum(1e-12, v_tot2))
        v_rot_mod = v_rot_eq - dv_k[:, None] * w_nc[None, :]
        sin_ratio = (np.sin(np.deg2rad(ic_k)) / sin_i0)[:, None]
        chi2 = np.sum(((V0[None, :] - v_rot_mod * sin_ratio) / eV0[None, :]) ** 2, axis=1)
        out[ok] = np.where(bad_v, -np.inf, lp - 0.5 * chi2)
        return float(out[0]) if single else out

    # Initialize near SHMR-consistent halo mass
    m_star_nom = 0.5 * L36
    try:
        logM_init = brentq(lambda lm: np.log10(mstar_moster2013(10.0 ** lm)) - np.log10(max(m_star_nom, 1e5)), 8.6, 12.4)
    except ValueError:
        logM_init = np.clip(9.5 + 3.0 * np.log10(max(Vmax0, 15.0) / 30.0), 9.0, 11.8)
    logc_init = float(np.log10(c200_dutton_maccio(10.0 ** logM_init)))
    p0_center = [logM_init, logc_init, np.log10(0.45), 1.0, min(inc0, 88.5), 0.8]
    if idx_eta is not None:
        p0_center.append(np.log10(2.0))
    if idx_nc is not None:
        p0_center.append(5.0)
    p0_center = np.array(p0_center, dtype=float)

    res_opt = minimize(lambda x: -log_prob_vec(x), p0_center, method="Nelder-Mead", options={"maxiter": 1000})
    if np.isfinite(log_prob_vec(res_opt.x)):
        p0_center = res_opt.x

    rng = np.random.default_rng(seed)
    scales = np.array(
        [0.05, 0.04, 0.04, min(0.03, 0.3 * e_lamD), min(1.0, 0.3 * einc), 0.08]
        + ([0.08] if idx_eta is not None else [])
        + ([1.5] if idx_nc is not None else [])
    )
    pos = np.empty((n_walkers, ndim))
    for w in range(n_walkers):
        for _ in range(200):
            cand = p0_center + rng.normal(0.0, scales)
            if np.isfinite(log_prob_vec(cand)):
                pos[w] = cand
                break
        else:
            pos[w] = p0_center

    moves = [
        (emcee.moves.DEMove(gamma0=1.5 / np.sqrt(2.0 * ndim)), 0.6),
        (emcee.moves.StretchMove(a=1.6), 0.4),
    ]
    sampler = emcee.EnsembleSampler(n_walkers, ndim, log_prob_vec, moves=moves, vectorize=True)
    sampler._random = np.random.RandomState(seed + 10000)
    state = sampler.run_mcmc(pos, n_burn, progress=False)
    sampler.reset()
    sampler.run_mcmc(state, n_steps, progress=False)

    chain = sampler.get_chain(flat=True)
    lps = sampler.get_log_prob(flat=True)
    best = chain[int(np.argmax(lps))]

    c3d = sampler.get_chain()
    max_rhat = compute_split_rhat(c3d)
    taus = sampler.get_autocorr_time(quiet=True)
    max_tau = float(np.max(taus))
    min_n_over_tau = float(n_steps / max(max_tau, 1e-6))

    thin_idx = np.linspace(0, len(chain) - 1, min(1000, len(chain)), dtype=int)
    eps_sn_reff_list, eps_sn_tot_list, chi2_red_list = [], [], []
    dlogc_sig_list, eta_rc_list, n_list, dv_nc_rfid_list = [], [], [], []
    dof = max(1, len(R0) - 3)

    for th in chain[thin_idx]:
        logM, logc, logYd, lamD, inc = th[:5]
        n_c = th[idx_n]
        eta_rc = 10.0 ** th[idx_eta] if idx_eta is not None else fixed_rc_eta
        dv_nc = th[idx_nc] if idx_nc is not None else 0.0

        m200, c200, Yd = 10.0 ** logM, 10.0 ** logc, 10.0 ** logYd
        R = R0 * lamD
        rc = eta_rc * Reff0 * lamD
        v_dm = corenfw_vcirc(R, m200, c200, rc, n_c)
        v_bar2 = lamD * (Vg2_base + Yd * Vd2_base + 1.4 * Yd * Vb2_base)
        v_tot2 = np.maximum(1e-12, v_dm ** 2 + v_bar2)
        v_rot_eq = np.sqrt(np.maximum(1e-6, v_tot2 - v_ad2)) if use_ad else np.sqrt(v_tot2)
        v_rot_mod = v_rot_eq - dv_nc * w_nc
        sin_ratio = np.sin(np.deg2rad(inc)) / sin_i0
        chi2 = float(np.sum(((V0 - v_rot_mod * sin_ratio) / eV0) ** 2))
        chi2_red_list.append(chi2 / dof)

        m_star = Yd * L36 * (lamD ** 2)
        m_bar_enc = np.maximum(0.0, v_bar2) * R / G_KPC
        e_core, _, _ = core_formation_energy(m200, c200, rc, n_c, R, m_bar_enc, n_grid=250)
        eps_sn_reff_list.append(e_core / max(m_star * E_SN_PER_MSUN_REFF, 1e40))
        eps_sn_tot_list.append(e_core / max(m_star * E_SN_PER_MSUN_TOTAL, 1e40))
        dlogc_sig_list.append((logc - np.log10(c200_dutton_maccio(m200))) / 0.11)
        eta_rc_list.append(eta_rc)
        n_list.append(n_c)
        dv_nc_rfid_list.append(dv_nc * w_nc_rfid)

    def pct(arr):
        q = np.percentile(arr, [16, 50, 84])
        return {"p16": float(q[0]), "med": float(q[1]), "p84": float(q[2])}

    # Best-fit chi2_red (exact fixed-data V_los likelihood)
    logM, logc, logYd, lamD, inc = best[:5]
    n_c = best[idx_n]
    eta_rc_b = 10.0 ** best[idx_eta] if idx_eta is not None else fixed_rc_eta
    dv_nc_b = best[idx_nc] if idx_nc is not None else 0.0
    v_dm_b = corenfw_vcirc(R0 * lamD, 10.0 ** logM, 10.0 ** logc, eta_rc_b * Reff0 * lamD, n_c)
    v_bar2_b = lamD * (Vg2_base + (10.0 ** logYd) * Vd2_base + 1.4 * (10.0 ** logYd) * Vb2_base)
    v_tot2_b = np.maximum(1e-12, v_dm_b ** 2 + v_bar2_b)
    v_rot_eq_b = np.sqrt(np.maximum(1e-6, v_tot2_b - v_ad2)) if use_ad else np.sqrt(v_tot2_b)
    v_rot_b = v_rot_eq_b - dv_nc_b * w_nc
    sin_ratio_b = np.sin(np.deg2rad(inc)) / sin_i0
    chi2_best = float(np.sum(((V0 - v_rot_b * sin_ratio_b) / eV0) ** 2))

    return {
        "Galaxy": str(m_row["Galaxy"]),
        "n_pts": len(R0),
        "dof": dof,
        "chi2_red_best": chi2_best / dof,
        "chi2_red_post": pct(chi2_red_list),
        "logM200": pct(chain[:, 0]),
        "dlogc_sigma": pct(dlogc_sig_list),
        "Yd": pct(10.0 ** chain[:, 2]),
        "lamD": pct(chain[:, 3]),
        "inc": pct(chain[:, 4]),
        "eta_rc": pct(eta_rc_list),
        "n_core": pct(n_list),
        "eps_SN_Reff_pct": pct(np.array(eps_sn_reff_list) * 100.0),
        "eps_SN_tot_pct": pct(np.array(eps_sn_tot_list) * 100.0),
        "dv_nc_rfid_kms": pct(dv_nc_rfid_list),
        "max_tau": max_tau,
        "min_n_over_tau": min_n_over_tau,
        "max_rhat": max_rhat,
        "mean_acc_frac": float(np.mean(sampler.acceptance_fraction)),
    }


def fit_galaxy_mcmc_dc14(
    m_row: pd.Series,
    grp: pd.DataFrame,
    n_walkers: int = 24,
    n_burn: int = 1000,
    n_steps: int = 3000,
    seed: int = 321,
    sigma_shmr: float | None = 0.25,
) -> dict:
    R0 = grp["R"].values.astype(float)
    V0 = grp["Vobs"].values.astype(float)
    eV0 = np.maximum(grp["e_Vobs"].values.astype(float), 0.5)
    Vg0 = grp["Vgas"].values.astype(float)
    Vd0 = grp["Vdisk"].values.astype(float)
    Vb0 = grp["Vbul"].values.astype(float)

    D0, eD = float(m_row["D"]), float(m_row["e_D"])
    inc0, einc = float(m_row["Inc"]), float(m_row["e_Inc"])
    L36 = float(m_row["L36"]) * 1e9
    sin_i0 = np.sin(np.deg2rad(inc0))
    e_lamD = eD / D0
    lamD_lo = max(0.25, 1.0 - 4.0 * e_lamD)
    lamD_hi = 1.0 + 4.0 * e_lamD
    inc_lo = max(15.0, inc0 - 4.0 * einc)
    inc_hi = min(89.8, inc0 + 4.0 * einc)
    log_yd0 = np.log10(0.5)

    Vg2_base = signed_sq(Vg0)
    Vd2_base = signed_sq(Vd0)
    Vb2_base = signed_sq(Vb0)

    def log_prob_vec(theta: np.ndarray):
        single = theta.ndim == 1
        th = np.atleast_2d(theta)
        W = th.shape[0]
        lm, lc, ly, ld, ic = th[:, 0], th[:, 1], th[:, 2], th[:, 3], th[:, 4]
        ok = (
            (lm >= 8.5) & (lm <= 12.5)
            & (lc >= 0.2) & (lc <= 1.8)
            & (ly >= -1.0) & (ly <= 0.1)
            & (ld >= lamD_lo) & (ld <= lamD_hi)
            & (ic >= inc_lo) & (ic <= inc_hi)
        )
        out = np.full(W, -np.inf)
        if not np.any(ok):
            return float(out[0]) if single else out

        lm_k, lc_k, ly_k, ld_k, ic_k = lm[ok], lc[ok], ly[ok], ld[ok], ic[ok]
        m200, c200, Yd = 10.0 ** lm_k, 10.0 ** lc_k, 10.0 ** ly_k
        m_star = Yd * L36 * (ld_k ** 2)
        log_X = np.log10(np.maximum(m_star / m200, 1e-6))

        lp = -0.5 * ((lc_k - np.log10(c200_dutton_maccio(m200))) / 0.11) ** 2
        lp += -0.5 * ((ly_k - log_yd0) / 0.11) ** 2
        lp += -0.5 * ((ld_k - 1.0) / e_lamD) ** 2
        lp += -0.5 * ((ic_k - inc0) / einc) ** 2
        if sigma_shmr is not None:
            logMstar_pred = np.log10(mstar_moster2013(m200))
            lp += -0.5 * ((np.log10(np.maximum(m_star, 1e4)) - logMstar_pred) / sigma_shmr) ** 2

        R_mat = ld_k[:, None] * R0[None, :]
        v_dm = dc14_vcirc_walkers(R_mat, m200, c200, log_X)
        v_bar2 = ld_k[:, None] * (Vg2_base[None, :] + Yd[:, None] * Vd2_base[None, :] + 1.4 * Yd[:, None] * Vb2_base[None, :])
        v_tot2 = v_dm ** 2 + v_bar2
        bad_v = np.any(v_tot2 <= 0.0, axis=1)
        v_pred = np.sqrt(np.maximum(1e-12, v_tot2))
        sin_ratio = (np.sin(np.deg2rad(ic_k)) / sin_i0)[:, None]
        chi2 = np.sum(((V0[None, :] - v_pred * sin_ratio) / eV0[None, :]) ** 2, axis=1)
        out[ok] = np.where(bad_v, -np.inf, lp - 0.5 * chi2)
        return float(out[0]) if single else out

    try:
        logM_init = brentq(lambda lm: np.log10(mstar_moster2013(10.0 ** lm)) - np.log10(max(0.5 * L36, 1e5)), 8.6, 12.4)
    except ValueError:
        logM_init = 10.5
    p0_c = np.array([logM_init, float(np.log10(c200_dutton_maccio(10.0 ** logM_init))), np.log10(0.45), 1.0, min(inc0, 88.5)])
    res_opt = minimize(lambda x: -log_prob_vec(x), p0_c, method="Nelder-Mead", options={"maxiter": 800})
    if np.isfinite(log_prob_vec(res_opt.x)):
        p0_c = res_opt.x

    rng = np.random.default_rng(seed)
    scales = np.array([0.05, 0.04, 0.04, min(0.03, 0.3 * e_lamD), min(1.0, 0.3 * einc)])
    pos = np.empty((n_walkers, 5))
    for w in range(n_walkers):
        for _ in range(200):
            cand = p0_c + rng.normal(0.0, scales)
            if np.isfinite(log_prob_vec(cand)):
                pos[w] = cand
                break
        else:
            pos[w] = p0_c

    moves = [
        (emcee.moves.DEMove(gamma0=1.5 / np.sqrt(10.0)), 0.6),
        (emcee.moves.StretchMove(a=1.6), 0.4),
    ]
    sampler = emcee.EnsembleSampler(n_walkers, 5, log_prob_vec, moves=moves, vectorize=True)
    sampler._random = np.random.RandomState(seed + 10000)
    state = sampler.run_mcmc(pos, n_burn, progress=False)
    sampler.reset()
    sampler.run_mcmc(state, n_steps, progress=False)

    chain = sampler.get_chain(flat=True)
    lps = sampler.get_log_prob(flat=True)
    best = chain[int(np.argmax(lps))]

    c3d = sampler.get_chain()
    max_rhat = compute_split_rhat(c3d)
    taus = sampler.get_autocorr_time(quiet=True)
    max_tau = float(np.max(taus))
    min_n_over_tau = float(n_steps / max(max_tau, 1e-6))

    dof = max(1, len(R0) - 2)
    logM, logc, logYd, lamD, inc = best
    m200, Yd = 10.0 ** logM, 10.0 ** logYd
    log_X = np.log10(max((Yd * L36 * lamD ** 2) / m200, 1e-6))
    v_dm_b = dc14_vcirc(R0 * lamD, m200, 10.0 ** logc, log_X)
    v_bar2_b = lamD * (Vg2_base + Yd * Vd2_base + 1.4 * Yd * Vb2_base)
    v_pred_b = np.sqrt(np.maximum(1e-12, v_dm_b ** 2 + v_bar2_b))
    sin_ratio_b = np.sin(np.deg2rad(inc)) / sin_i0
    chi2_best = float(np.sum(((V0 - v_pred_b * sin_ratio_b) / eV0) ** 2))

    dlogc_sig = (chain[:, 1] - np.log10(c200_dutton_maccio(10.0 ** chain[:, 0]))) / 0.11
    log_X_s = np.log10(np.maximum((10.0 ** chain[:, 2]) * L36 * (chain[:, 3] ** 2) / (10.0 ** chain[:, 0]), 1e-6))
    return {
        "Galaxy": str(m_row["Galaxy"]),
        "n_pts": len(R0),
        "dof": dof,
        "chi2_red_best": chi2_best / dof,
        "logM200_med": float(np.median(chain[:, 0])),
        "dlogc_sigma_med": float(np.median(dlogc_sig)),
        "dlogc_sigma_p16": float(np.percentile(dlogc_sig, 16)),
        "dlogc_sigma_p84": float(np.percentile(dlogc_sig, 84)),
        "log_Mstar_M200_med": float(np.median(log_X_s)),
        "lamD_med": float(np.median(chain[:, 3])),
        "inc_med": float(np.median(chain[:, 4])),
        "max_tau": max_tau,
        "min_n_over_tau": min_n_over_tau,
        "max_rhat": max_rhat,
        "mean_acc_frac": float(np.mean(sampler.acceptance_fraction)),
    }


# ---------------------------------------------------------------------------
# 5. Main pipeline
# ---------------------------------------------------------------------------
def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    parser = argparse.ArgumentParser(description="PC-006478 SPARC dwarf outlier forward-modeling pipeline")
    parser.add_argument("--data-dir", default=os.path.join(script_dir, "data"))
    parser.add_argument("--out-dir", default=os.path.join(script_dir, "results"))
    parser.add_argument("--n-mc", type=int, default=20000)
    parser.add_argument("--n-pop-rep", type=int, default=500)
    parser.add_argument("--mcmc-steps", type=int, default=6000)
    parser.add_argument("--skip-convergence", action="store_true")
    args = parser.parse_args()

    t0 = time.time()
    os.makedirs(args.out_dir, exist_ok=True)

    meta, rc = load_sparc(args.data_dir)
    rc_groups = {g: grp.sort_values("R").reset_index(drop=True) for g, grp in rc.groupby("Galaxy")}

    thick_exp = build_thick_disk_interpolator("exp", n_zeros=40)
    thick_sech2 = build_thick_disk_interpolator("sech2", n_zeros=40)

    # 1. Baseline SS20 metrics for all 175 galaxies + exact Table A1 verification
    base_rows = []
    for _, m in meta.iterrows():
        g = m["Galaxy"]
        grp = rc_groups[g]
        R, V, Vg, Vd, Vb = [grp[c].values for c in ("R", "Vobs", "Vgas", "Vdisk", "Vbul")]
        met = compute_eta_metrics(R, V, Vg, Vd, Vb, 0.5, 0.7, "linear")
        met_pchip = compute_eta_metrics(R, V, Vg, Vd, Vb, 0.5, 0.7, "pchip")
        met_cubic = compute_eta_metrics(R, V, Vg, Vd, Vb, 0.5, 0.7, "cubic")
        ss_cut = (m["Inc"] > 30.0) and (R[-1] >= 2.0 * met["rfid"])
        Vgfid = float(np.interp(met["rfid"], np.r_[0.0, R], np.r_[0.0, Vg]))
        Vdfid = float(np.interp(met["rfid"], np.r_[0.0, R], np.r_[0.0, np.sqrt(0.5) * Vd]))
        denom = signed_sq(Vgfid) + signed_sq(Vdfid)
        fgas_fid = float(signed_sq(Vgfid) / denom) if denom > 0 else 0.0
        rg_est = estimate_gas_scale_length(R, Vg, float(m["Rdisk"]), float(m["RHI"]))
        base_rows.append(
            {
                "Galaxy": g, "Q": int(m["Q"]), "T": int(m["T"]),
                "D": float(m["D"]), "e_D": float(m["e_D"]), "f_D": int(m["f_D"]),
                "Inc": float(m["Inc"]), "e_Inc": float(m["e_Inc"]),
                "L36": float(m["L36"]), "Reff": float(m["Reff"]), "Rdisk": float(m["Rdisk"]),
                "MHI": float(m["MHI"]), "RHI": float(m["RHI"]), "R_g_est": rg_est,
                "Vflat": float(m["Vflat"]), "n_pts": len(R),
                "n_in_rfid": int(np.sum(R <= met["rfid"])),
                "R_min": float(R[0]), "R_last": float(R[-1]),
                "ss20_cut": bool(ss_cut), "dwarf": bool(met["Vmax"] < 150.0),
                "ad_in_sparc": has_ad_in_sparc(str(m["Ref"])),
                "hi_proxy_2Rd": g in UNMEASURED_HI_PROXY_GALAXIES,
                "f_gas_fid": fgas_fid, "Ref": str(m["Ref"]),
                **met,
                "eta_dm_pchip": met_pchip["eta_dm"],
                "eta_dm_cubic": met_cubic["eta_dm"],
            }
        )
    base_df = pd.DataFrame(base_rows)

    ss20_benchmarks = {
        "CamB": (20.10, 6.85, 10.08), "D631-7": (58.50, 29.50, 23.54),
        "DDO161": (67.50, 32.14, 25.01), "IC2574": (67.50, 19.54, 12.57),
        "UGC05750": (78.90, 24.89, 15.88), "UGC06818": (74.40, 31.86, 28.59),
        "UGC07089": (79.10, 40.58, 29.31), "UGC07125": (65.60, 31.20, 24.34),
        "UGC07577": (17.80, 6.69, 5.52), "NGC0055": (87.40, 43.53, 33.96),
    }
    max_ss20_diff = max(
        max(
            abs(base_df.loc[base_df["Galaxy"] == g, "Vmax"].iloc[0] - vm),
            abs(base_df.loc[base_df["Galaxy"] == g, "Vfid"].iloc[0] - vf),
            abs(base_df.loc[base_df["Galaxy"] == g, "Vbfid"].iloc[0] - vbf),
        )
        for g, (vm, vf, vbf) in ss20_benchmarks.items()
    )
    print(f"[Check] Max diff vs Santos-Santos+20 Table A1 (10 benchmarks): {max_ss20_diff:.4f} km/s")
    assert max_ss20_diff < 0.05

    dwarfs = base_df[base_df["ss20_cut"] & base_df["dwarf"]].sort_values("eta_dm").reset_index(drop=True)
    outliers = dwarfs[(dwarfs["eta_dm"] < 0.38) & (dwarfs["eta_rot"] < 0.65)].copy().reset_index(drop=True)
    outlier_idx_map = {row["Galaxy"]: int(i) for i, row in outliers.iterrows()}
    print(f"[Sample] SS20 SPARC total={base_df['ss20_cut'].sum()}, dwarfs={len(dwarfs)}, "
          f"outliers(eta_DM<0.38, eta_rot<0.65)={len(outliers)} "
          f"(Q1={(outliers['Q']==1).sum()}, Q2={(outliers['Q']==2).sum()}, Q3={(outliers['Q']==3).sum()})")

    # 2. LCDM exact envelopes
    envelopes = compute_lcdm_eta_dm_envelopes()

    # 3. Backward correlated MC ablation across all 94 SPARC dwarfs
    modes = [
        ("M1_obs", dict(mode="M1", yd_med=0.5, yd_dex=0.11, corr_len_kpc=0.0)),
        ("M1b_blueSPS", dict(mode="M1", yd_med=0.35, yd_dex=0.15, corr_len_kpc=0.0)),
        ("M1c_corr2kpc", dict(mode="M1", yd_med=0.5, yd_dex=0.11, corr_len_kpc=2.0)),
        ("M2_thickHI", dict(mode="M2", yd_med=0.5, yd_dex=0.11, q_thick_range=(0.15, 0.40))),
        ("M2_thick_HIproxy", dict(mode="M2_HIproxy", yd_med=0.5, yd_dex=0.11, q_thick_range=(0.15, 0.40), apply_hi_proxy_unc=True)),
        ("M3_thick_AD", dict(mode="M3", yd_med=0.5, yd_dex=0.11, q_thick_range=(0.15, 0.40), sigma_hi_mean=8.0, sigma_hi_std=2.0)),
        ("M3_full_blue_HIproxy", dict(mode="M3_HIproxy", yd_med=0.35, yd_dex=0.15, q_thick_range=(0.15, 0.40), sigma_hi_mean=8.0, sigma_hi_std=2.0, apply_hi_proxy_unc=True)),
        ("M4_nc5", dict(mode="M4", yd_med=0.5, yd_dex=0.11, q_thick_range=(0.15, 0.40), sigma_hi_mean=8.0, sigma_hi_std=2.0, a_nc_kms=5.0)),
        ("M4_nc10", dict(mode="M4", yd_med=0.5, yd_dex=0.11, q_thick_range=(0.15, 0.40), sigma_hi_mean=8.0, sigma_hi_std=2.0, a_nc_kms=10.0)),
        ("M4_nc15", dict(mode="M4", yd_med=0.5, yd_dex=0.11, q_thick_range=(0.15, 0.40), sigma_hi_mean=8.0, sigma_hi_std=2.0, a_nc_kms=15.0)),
    ]

    mc_summary = {}
    outlier_mc_rows = []
    for m_idx, (m_name, m_kw) in enumerate(modes):
        rng = np.random.default_rng(1000 + m_idx * 97)
        per_gal = []
        for _, row in dwarfs.iterrows():
            g = row["Galaxy"]
            res = run_mc_for_galaxy(row, rc_groups[g], thick_exp, n_mc=args.n_mc, rng=rng, **m_kw)
            res["Galaxy"] = g
            res["Q"] = int(row["Q"])
            res["is_base_outlier"] = bool((row["eta_dm"] < 0.38) and (row["eta_rot"] < 0.65))
            per_gal.append(res)
            if res["is_base_outlier"]:
                outlier_mc_rows.append({"model": m_name, **res})
        pdf = pd.DataFrame(per_gal)
        sub_all = pdf[pdf["eta_rot_med"] < 0.65]
        sub_q1 = sub_all[sub_all["Q"] == 1]
        sub_q12 = sub_all[sub_all["Q"] <= 2]
        mc_summary[m_name] = {
            "n_med_below_038_all": int((sub_all["eta_dm_med"] < 0.38).sum()),
            "n_med_below_038_Q1": int((sub_q1["eta_dm_med"] < 0.38).sum()),
            "n_1sig_below_038_all": int((sub_all["p_in_038"] < 0.1587).sum()),
            "n_1sig_below_038_Q12": int((sub_q12["p_in_038"] < 0.1587).sum()),
            "n_1sig_below_038_Q1": int((sub_q1["p_in_038"] < 0.1587).sum()),
            "n_2sig_below_038_all": int((sub_all["p_in_038"] < 0.0228).sum()),
            "n_2sig_below_038_Q12": int((sub_q12["p_in_038"] < 0.0228).sum()),
            "n_2sig_below_038_Q1": int((sub_q1["p_in_038"] < 0.0228).sum()),
            "n_2sig_below_035_Q12": int((sub_q12["p_in_035"] < 0.0228).sum()),
            "n_2sig_below_035_Q1": int((sub_q1["p_in_035"] < 0.0228).sum()),
            "n_2sig_below_042_Q12": int((sub_q12["p_in_042"] < 0.0228).sum()),
            "n_2sig_below_042_Q1": int((sub_q1["p_in_042"] < 0.0228).sum()),
            "surviving_2sig_038_Q12": sub_q12[sub_q12["p_in_038"] < 0.0228]["Galaxy"].tolist(),
            "surviving_1sig_038_Q1": sub_q1[sub_q1["p_in_038"] < 0.1587]["Galaxy"].tolist(),
        }
        print(f"[MC {m_name:22s}] med<0.38(all/Q1)={mc_summary[m_name]['n_med_below_038_all']}/{mc_summary[m_name]['n_med_below_038_Q1']} | "
              f">1sig(Q12/Q1)={mc_summary[m_name]['n_1sig_below_038_Q12']}/{mc_summary[m_name]['n_1sig_below_038_Q1']} | "
              f">2sig(Q12/Q1)={mc_summary[m_name]['n_2sig_below_038_Q12']}/{mc_summary[m_name]['n_2sig_below_038_Q1']} | "
              f"Q12>2sig={mc_summary[m_name]['surviving_2sig_038_Q12']}")

    # 4. Population-level forward mock-observation experiment
    print(f"\n[PopMock] Running forward mock catalogs (N_rep={args.n_pop_rep} x 94 SPARC dwarfs)...")
    sbeff_map = dict(zip(meta["Galaxy"], meta["SBeff"]))
    pop_mocks = run_population_forward_mocks(dwarfs, rc_groups, thick_exp, n_rep=args.n_pop_rep, seed=4242, verbose=True, sbeff_map=sbeff_map)

    # 5. Full Rotation-Curve Bayesian MCMC with cosmological c(M) + Moster+13 SHMR (sigma=0.25 dex)
    n_burn_main = max(1200, args.mcmc_steps // 3)
    dc14_steps = max(3000, args.mcmc_steps // 2)
    print(f"\n[MCMC] Running deterministic vectorized DE+Stretch MCMC (steps={args.mcmc_steps}, burn={n_burn_main}; DC14={dc14_steps}) on {len(outliers)} outliers...")
    mcmc_corenfw_free = []
    mcmc_corenfw_std_nc = []
    mcmc_corenfw_std_nc_phys = []
    mcmc_dc14 = []
    mcmc_corenfw_by_gal = {}
    mcmc_nc_by_gal = {}
    for i, row in outliers.iterrows():
        g = row["Galaxy"]
        grp = rc_groups[g]
        rf = fit_galaxy_mcmc_corenfw(
            row, grp, n_walkers=32, n_burn=n_burn_main, n_steps=args.mcmc_steps, seed=200 + i,
            fixed_rc_eta=None, include_nc=False, sigma_shmr=0.25,
        )
        rnc = fit_galaxy_mcmc_corenfw(
            row, grp, n_walkers=32, n_burn=n_burn_main, n_steps=args.mcmc_steps, seed=300 + i,
            fixed_rc_eta=1.75, include_nc=True, sigma_shmr=0.25,
        )
        rncp = fit_galaxy_mcmc_corenfw(
            row, grp, n_walkers=32, n_burn=n_burn_main, n_steps=args.mcmc_steps, seed=400 + i,
            fixed_rc_eta=1.75, include_nc=True, thick_interp=thick_exp, apply_ad_if_missing=True, sigma_shmr=0.25,
        )
        rdc = fit_galaxy_mcmc_dc14(
            row, grp, n_walkers=24, n_burn=1000, n_steps=dc14_steps, seed=500 + i, sigma_shmr=0.25,
        )
        mcmc_corenfw_free.append(rf)
        mcmc_corenfw_std_nc.append(rnc)
        mcmc_corenfw_std_nc_phys.append(rncp)
        mcmc_dc14.append(rdc)
        mcmc_corenfw_by_gal[g] = rf
        mcmc_nc_by_gal[g] = rnc
        print(
            f"  {g:10s} (Q={row['Q']}, N={row['n_pts']:2d}, edm={row['eta_dm']:.3f}): "
            f"cNFW[logM={rf['logM200']['med']:.2f}, rc/Re={rf['eta_rc']['med']:4.2f}, n={rf['n_core']['med']:.2f}, "
            f"dc={rf['dlogc_sigma']['med']:+4.1f}s, eps={rf['eps_SN_Reff_pct']['med']:5.2f}%, x2r={rf['chi2_red_best']:4.2f}, "
            f"tau={rf['max_tau']:4.0f} ({rf['min_n_over_tau']:4.0f}x), Rh={rf['max_rhat']:.3f}] | "
            f"DC14[x2r={rdc['chi2_red_best']:4.2f}, dc={rdc['dlogc_sigma_med']:+4.1f}s, tau={rdc['max_tau']:3.0f}] | "
            f"NC1.75[dV={rnc['dv_nc_rfid_kms']['med']:+5.1f} ({rnc['chi2_red_best']:4.2f}) / phys:{rncp['dv_nc_rfid_kms']['med']:+5.1f} ({rncp['chi2_red_best']:4.2f})]"
        )

    # 6. Dedicated D631-7 unmeasured-HI proxy + thick HI + AD full-RC audit
    #    Reuses EXACT nominal D631-7 MCMC runs from Section 5 so Tables 4, 5, 6 match identically!
    print("\n[D631-7 Audit] Testing unmeasured HI R_g/R_d proxy + thick HI + AD under cosmological coreNFW...")
    d631_row = dwarfs[dwarfs["Galaxy"] == "D631-7"].iloc[0]
    d631_grp = rc_groups["D631-7"]
    d631_audit = []
    d631_cases = [
        ("SPARC_nominal_Rg2.0", 2.0, None, False, True),
        ("ThickHI_AD_Rg2.0",    2.0, thick_exp, True, False),
        ("ThickHI_AD_Rg2.5",    2.5, thick_exp, True, False),
        ("ThickHI_AD_Rg3.0",    3.0, thick_exp, True, False),
        ("ThickHI_AD_Rg3.5",    3.5, thick_exp, True, False),
    ]
    for c_idx, (label, rg_ov, th_obj, ad_fl, reuse_nom) in enumerate(d631_cases):
        if reuse_nom:
            rf_d = mcmc_corenfw_by_gal["D631-7"]
            rnc_d = mcmc_nc_by_gal["D631-7"]
        else:
            rf_d = fit_galaxy_mcmc_corenfw(
                d631_row, d631_grp, n_walkers=32, n_burn=n_burn_main, n_steps=args.mcmc_steps,
                seed=200 + outlier_idx_map["D631-7"],
                fixed_rc_eta=None, include_nc=False, thick_interp=th_obj, apply_ad_if_missing=ad_fl,
                sigma_shmr=0.25, rg_over_rd_override=rg_ov,
            )
            rnc_d = fit_galaxy_mcmc_corenfw(
                d631_row, d631_grp, n_walkers=32, n_burn=n_burn_main, n_steps=args.mcmc_steps,
                seed=300 + outlier_idx_map["D631-7"],
                fixed_rc_eta=1.75, include_nc=True, thick_interp=th_obj, apply_ad_if_missing=ad_fl,
                sigma_shmr=0.25, rg_over_rd_override=rg_ov,
            )

        # Matched backward MC P(eta_DM >= 0.38) at exact fixed case (both Yd=0.50 and Yd=0.35)
        mc_mode = "M3" if ad_fl else "M1"
        q_rng = (0.25, 0.25) if th_obj is not None else (0.0, 0.0)
        mc_y50 = run_mc_for_galaxy(
            d631_row, d631_grp, thick_exp, n_mc=args.n_mc, rng=np.random.default_rng(650 + c_idx),
            mode=mc_mode, yd_med=0.50, yd_dex=0.11, q_thick_range=q_rng,
            sigma_hi_mean=8.0, sigma_hi_std=0.0 if ad_fl else 0.0, fixed_rg_over_rd=rg_ov,
        )
        mc_y35 = run_mc_for_galaxy(
            d631_row, d631_grp, thick_exp, n_mc=args.n_mc, rng=np.random.default_rng(660 + c_idx),
            mode=mc_mode, yd_med=0.35, yd_dex=0.15, q_thick_range=q_rng,
            sigma_hi_mean=8.0, sigma_hi_std=0.0 if ad_fl else 0.0, fixed_rg_over_rd=rg_ov,
        )
        rec = {
            "case": label, "Rg_over_Rd": rg_ov, "thick_HI": th_obj is not None, "AD_8kms": ad_fl,
            "cNFW_chi2r": rf_d["chi2_red_best"], "cNFW_rc_Re": rf_d["eta_rc"]["med"],
            "cNFW_n": rf_d["n_core"]["med"], "cNFW_dlogc_sig": rf_d["dlogc_sigma"]["med"],
            "cNFW_epsSN_pct": rf_d["eps_SN_Reff_pct"]["med"],
            "cNFW_epsSN_tot_pct": rf_d["eps_SN_tot_pct"]["med"],
            "cNFW_max_tau": rf_d["max_tau"], "cNFW_max_rhat": rf_d["max_rhat"],
            "NC175_dV_kms": rnc_d["dv_nc_rfid_kms"]["med"], "NC175_dV_p16": rnc_d["dv_nc_rfid_kms"]["p16"],
            "NC175_dV_p84": rnc_d["dv_nc_rfid_kms"]["p84"], "NC175_chi2r": rnc_d["chi2_red_best"],
            "mc_eta_dm_med_Yd050": mc_y50["eta_dm_med"], "mc_p_ge_038_Yd050": mc_y50["p_in_038"],
            "mc_eta_dm_med_Yd035": mc_y35["eta_dm_med"], "mc_p_ge_038_Yd035": mc_y35["p_in_038"],
        }
        d631_audit.append(rec)
        print(
            f"  {label:22s}: cNFW[rc/Re={rec['cNFW_rc_Re']:.2f}, epsSN={rec['cNFW_epsSN_pct']:.2f}%, x2r={rec['cNFW_chi2r']:.2f}] | "
            f"NC1.75[dV={rec['NC175_dV_kms']:+.2f} ({rec['NC175_dV_p16']:+.2f},{rec['NC175_dV_p84']:+.2f}), x2r={rec['NC175_chi2r']:.2f}] | "
            f"P(>=0.38)[Yd0.5={rec['mc_p_ge_038_Yd050']:.2f}, Yd0.35={rec['mc_p_ge_038_Yd035']:.2f}]"
        )

    # Programmatic headline statistics (eliminates manual transcription mismatch!)
    q_map = dict(zip(outliers["Galaxy"], outliers["Q"]))
    npts_map = dict(zip(outliers["Galaxy"], outliers["n_pts"]))
    dv_raw_q12 = [r["dv_nc_rfid_kms"]["med"] for r in mcmc_corenfw_std_nc if q_map[r["Galaxy"]] <= 2]
    dv_phys_q12 = [r["dv_nc_rfid_kms"]["med"] for r in mcmc_corenfw_std_nc_phys if q_map[r["Galaxy"]] <= 2]
    headline_stats = {
        "dof_definitions": {
            "coreNFW_free": "max(1, N_pts - 3)",
            "DC14": "max(1, N_pts - 2)",
            "coreNFW_175_NC": "max(1, N_pts - 3)",
        },
        "small_npts_outliers_le6": [
            {"Galaxy": r["Galaxy"], "Q": int(r["Q"]), "n_pts": int(r["n_pts"])}
            for _, r in outliers[outliers["n_pts"] <= 6].iterrows()
        ],
        "coreNFW_free": {
            "n_chi2r_le_140_all19": int(sum(r["chi2_red_best"] <= 1.40 for r in mcmc_corenfw_free)),
            "n_chi2r_le_140_Q1": int(sum(r["chi2_red_best"] <= 1.40 for r in mcmc_corenfw_free if q_map[r["Galaxy"]] == 1)),
            "n_abs_dlogc_le_11sig_all19": int(sum(abs(r["dlogc_sigma"]["med"]) <= 1.1 for r in mcmc_corenfw_free)),
            "n_eps_Reff_le_6pct_all19": int(sum(r["eps_SN_Reff_pct"]["med"] <= 6.0 for r in mcmc_corenfw_free)),
            "max_eps_Reff_pct_all19": float(max(r["eps_SN_Reff_pct"]["med"] for r in mcmc_corenfw_free)),
            "max_tau_all19": float(max(r["max_tau"] for r in mcmc_corenfw_free)),
            "min_n_over_tau_all19": float(min(r["min_n_over_tau"] for r in mcmc_corenfw_free)),
            "max_rhat_all19": float(max(r["max_rhat"] for r in mcmc_corenfw_free)),
        },
        "DC14": {
            "n_chi2r_le_140_all19": int(sum(r["chi2_red_best"] <= 1.40 for r in mcmc_dc14)),
            "n_chi2r_le_140_Q1": int(sum(r["chi2_red_best"] <= 1.40 for r in mcmc_dc14 if q_map[r["Galaxy"]] == 1)),
            "n_chi2r_le_145_all19": int(sum(r["chi2_red_best"] <= 1.45 for r in mcmc_dc14)),
            "n_abs_dlogc_le_11sig_all19": int(sum(abs(r["dlogc_sigma_med"]) <= 1.1 for r in mcmc_dc14)),
            "max_tau_all19": float(max(r["max_tau"] for r in mcmc_dc14)),
            "min_n_over_tau_all19": float(min(r["min_n_over_tau"] for r in mcmc_dc14)),
            "max_rhat_all19": float(max(r["max_rhat"] for r in mcmc_dc14)),
        },
        "NC175_Q12": {
            "n_galaxies": len(dv_raw_q12),
            "raw_min_kms": float(min(dv_raw_q12)),
            "raw_max_kms": float(max(dv_raw_q12)),
            "raw_med_kms": float(np.median(dv_raw_q12)),
            "thAD_min_kms": float(min(dv_phys_q12)),
            "thAD_max_kms": float(max(dv_phys_q12)),
            "thAD_med_kms": float(np.median(dv_phys_q12)),
        },
    }
    print("\n[Headline Stats]", json.dumps(headline_stats, indent=2))

    # 7. Convergence & Sensitivity Suite (running ONE step BEYOND every relied-upon setting!)
    conv = {}
    if not args.skip_convergence:
        print("\n[Convergence & Sensitivity Tests]")
        # 7a. MC sample size convergence: 2000, 10000, 20000, 50000
        conv_mc = []
        for nmc_test in [2000, 10000, 20000, 50000]:
            rng = np.random.default_rng(777)
            entry = {"n_mc": nmc_test}
            for g in ["D631-7", "DDO161", "NGC0055", "UGC07125", "UGC05005", "IC2574"]:
                row = dwarfs[dwarfs["Galaxy"] == g].iloc[0]
                r = run_mc_for_galaxy(row, rc_groups[g], thick_exp, n_mc=nmc_test, rng=rng, mode="M3")
                entry[f"{g}_med"] = r["eta_dm_med"]
                entry[f"{g}_p038"] = r["p_in_038"]
            conv_mc.append(entry)
        conv["mc_sample_size"] = conv_mc

        # 7b. PopMock N_rep convergence: 100, 500 (reused), 1000 — tracking the RELIED-UPON scenarios!
        conv_pop = []
        for nr_test in [100, args.n_pop_rep, 1000]:
            pm_t = pop_mocks if nr_test == args.n_pop_rep else run_population_forward_mocks(
                dwarfs, rc_groups, thick_exp, n_rep=nr_test, seed=4242, verbose=False
            )
            conv_pop.append(
                {
                    "n_rep": nr_test,
                    "NFW_sym_only_mean": pm_t["scenarios"]["NFW_sym_only"]["all94_etadm038"]["mean"],
                    "NFW_thAD_nc10_mean": pm_t["scenarios"]["NFW_thAD_nc10"]["all94_etadm038"]["mean"],
                    "coreNFW175_sym_only_mean": pm_t["scenarios"]["coreNFW175_sym_only"]["all94_etadm038"]["mean"],
                    "coreNFW175_sym_only_reg2": pm_t["scenarios"]["coreNFW175_sym_only"]["all94_reg2_r045_b040"]["mean"],
                    "coreNFW175_sym_only_q1": pm_t["scenarios"]["coreNFW175_sym_only"]["Q1_etadm038"]["mean"],
                    "DC14_sym_only_mean": pm_t["scenarios"]["DC14_sym_only"]["all94_etadm038"]["mean"],
                    "DC14_sym_only_reg2": pm_t["scenarios"]["DC14_sym_only"]["all94_reg2_r045_b040"]["mean"],
                    "coreNFW_mix_thAD_nc10_mean": pm_t["scenarios"]["coreNFW_mix_thAD_nc10"]["all94_etadm038"]["mean"],
                    "coreNFW_mix_thAD_nc10_pge19": pm_t["scenarios"]["coreNFW_mix_thAD_nc10"]["all94_etadm038"]["p_ge_obs"],
                    "coreNFW_mix_thAD_nc10_reg2": pm_t["scenarios"]["coreNFW_mix_thAD_nc10"]["all94_reg2_r045_b040"]["mean"],
                    "coreNFW_mix_thAD_blue_mean": pm_t["scenarios"]["coreNFW_mix_thAD_blue"]["all94_etadm038"]["mean"],
                    "coreNFW_mix_thAD_blue_pge19": pm_t["scenarios"]["coreNFW_mix_thAD_blue"]["all94_etadm038"]["p_ge_obs"],
                    "coreNFW_mix_thAD_blue_reg2": pm_t["scenarios"]["coreNFW_mix_thAD_blue"]["all94_reg2_r045_b040"]["mean"],
                    "Qstrat_mix_q1nc0_q23nc10_mean": pm_t["q_stratified_diagnostics"]["Qstrat_mix_q1nc0_q23nc10"]["all94_etadm038"]["mean"],
                    "Qstrat_mix_q1nc0_q23nc10_q1": pm_t["q_stratified_diagnostics"]["Qstrat_mix_q1nc0_q23nc10"]["Q1_etadm038"]["mean"],
                }
            )
        conv["pop_mock_nrep"] = conv_pop
        print("  PopMock N_rep convergence:", [(e["n_rep"], round(e["coreNFW_mix_thAD_nc10_mean"], 2), round(e["coreNFW_mix_thAD_blue_mean"], 2)) for e in conv_pop])

        # 7c. Quadrature convergence (E_core N_r=200,600,1500; thick disk N_zeros=20,40,80; DC14 split vs quad)
        from scipy.integrate import quad as _sc_quad
        from halo_physics import dc14_shape_params, _dc14_integral
        max_dc14_rel = 0.0
        for X_t in [-4.1, -3.2, -2.35, -1.8, -1.3]:
            al, be, ga = dc14_shape_params(X_t)
            eo = (be - ga) / al
            ys = np.geomspace(1e-3, 200.0, 15)
            I_gl = _dc14_integral(ys, al, be, ga)
            for yv, ig in zip(ys, I_gl):
                iq, _ = _sc_quad(lambda t: (t ** (2.0 - ga)) * ((1.0 + t ** al) ** (-eo)), 0.0, yv, epsabs=0.0, epsrel=1e-13, limit=200)
                max_dc14_rel = max(max_dc14_rel, abs(ig - iq) / iq)

        conv["quadrature"] = {
            "E_core_N200": core_formation_energy(5e10, 10.0, 3.0, 1.0, n_grid=200)[0],
            "E_core_N600": core_formation_energy(5e10, 10.0, 3.0, 1.0, n_grid=600)[0],
            "E_core_N1500": core_formation_energy(5e10, 10.0, 3.0, 1.0, n_grid=1500)[0],
            "thick_exp_y1_q03_N20": thick_disk_v2_dimless(1.0, 0.3, "exp", 20) / float(freeman_v2_dimless(1.0)),
            "thick_exp_y1_q03_N40": thick_disk_v2_dimless(1.0, 0.3, "exp", 40) / float(freeman_v2_dimless(1.0)),
            "thick_exp_y1_q03_N80": thick_disk_v2_dimless(1.0, 0.3, "exp", 80) / float(freeman_v2_dimless(1.0)),
            "thick_sech2_y1_q03_N40": thick_disk_v2_dimless(1.0, 0.3, "sech2", 40) / float(freeman_v2_dimless(1.0)),
            "dc14_split_max_rel_err_vs_quad": float(max_dc14_rel),
        }

        # 7d. MCMC convergence (n_steps = mcmc_steps//2, mcmc_steps [reused], 2*mcmc_steps)
        #     using the EXACT same per-galaxy seed as Section 5!
        conv_mcmc = []
        step_grid = [args.mcmc_steps // 2, args.mcmc_steps, args.mcmc_steps * 2]
        for g in ["D631-7", "NGC0055", "DDO161"]:
            row = dwarfs[dwarfs["Galaxy"] == g].iloc[0]
            g_seed = 200 + outlier_idx_map[g]
            for nst in step_grid:
                if nst == args.mcmc_steps:
                    rf = mcmc_corenfw_by_gal[g]
                else:
                    rf = fit_galaxy_mcmc_corenfw(
                        row, rc_groups[g], n_walkers=32, n_burn=max(1200, nst // 3),
                        n_steps=nst, seed=g_seed, sigma_shmr=0.25,
                    )
                conv_mcmc.append(
                    {
                        "Galaxy": g, "n_steps": nst, "logM200_med": rf["logM200"]["med"],
                        "eta_rc_med": rf["eta_rc"]["med"], "eps_SN_med": rf["eps_SN_Reff_pct"]["med"],
                        "dlogc_sig_med": rf["dlogc_sigma"]["med"], "chi2_red_best": rf["chi2_red_best"],
                        "max_tau": rf["max_tau"], "min_n_over_tau": rf["min_n_over_tau"],
                        "max_rhat": rf["max_rhat"],
                    }
                )
        conv["mcmc_steps"] = conv_mcmc
        for g in ["D631-7", "NGC0055", "DDO161"]:
            print(
                f"  MCMC convergence ({g:7s}):",
                [(e["n_steps"], round(e["logM200_med"], 3), round(e["eta_rc_med"], 3), round(e["eps_SN_med"], 2), round(e["max_tau"], 1), round(e["min_n_over_tau"], 1), round(e["max_rhat"], 3))
                 for e in conv_mcmc if e["Galaxy"] == g],
            )

        # 7e. SHMR prior sensitivity on D631-7, DDO161, NGC0055, UGC06818 (sigma_SHMR = 0.15, 0.25 [reused], 0.40, flat)
        shmr_sens = []
        for g in ["D631-7", "DDO161", "NGC0055", "UGC06818"]:
            row = dwarfs[dwarfs["Galaxy"] == g].iloc[0]
            g_seed = 200 + outlier_idx_map[g]
            for s_sh in [0.15, 0.25, 0.40, None]:
                if s_sh == 0.25:
                    rf = mcmc_corenfw_by_gal[g]
                else:
                    rf = fit_galaxy_mcmc_corenfw(
                        row, rc_groups[g], n_walkers=32, n_burn=n_burn_main,
                        n_steps=args.mcmc_steps, seed=g_seed, sigma_shmr=s_sh,
                    )
                shmr_sens.append(
                    {
                        "Galaxy": g, "sigma_shmr": "flat" if s_sh is None else s_sh,
                        "logM200_med": rf["logM200"]["med"], "eta_rc_med": rf["eta_rc"]["med"],
                        "dlogc_sig_med": rf["dlogc_sigma"]["med"], "eps_SN_med": rf["eps_SN_Reff_pct"]["med"],
                        "chi2_red_best": rf["chi2_red_best"], "max_tau": rf["max_tau"],
                    }
                )
        conv["shmr_sensitivity"] = shmr_sens

        # 7f. Interpolation scheme & systematic sweeps
        interp_max_diff_pchip = float(np.max(np.abs(outliers["eta_dm"] - outliers["eta_dm_pchip"])))
        interp_max_diff_cubic = float(np.max(np.abs(outliers["eta_dm"] - outliers["eta_dm_cubic"])))
        conv["interpolation_max_diff_outliers"] = {"pchip": interp_max_diff_pchip, "cubic": interp_max_diff_cubic}

        sens_rows = []
        for sig_val in [0.0, 6.0, 8.0, 10.0, 12.0]:
            rng = np.random.default_rng(801)
            n_2sig_q12, n_2sig_q1 = 0, 0
            for _, row in outliers.iterrows():
                r = run_mc_for_galaxy(
                    row, rc_groups[row["Galaxy"]], thick_exp, n_mc=10000, rng=rng,
                    mode="M3" if sig_val > 0 else "M2",
                    sigma_hi_mean=sig_val, sigma_hi_std=0.01 if sig_val > 0 else 0.0,
                )
                if r["p_in_038"] < 0.0228 and row["Q"] <= 2:
                    n_2sig_q12 += 1
                    if row["Q"] == 1:
                        n_2sig_q1 += 1
            sens_rows.append({"sweep": "sigma_HI_kms", "value": sig_val, "n_2sig_Q12": n_2sig_q12, "n_2sig_Q1": n_2sig_q1})

        for vprof, interp_obj in [("exp_q020", thick_exp), ("exp_q035", thick_exp), ("sech2_q020", thick_sech2), ("sech2_q035", thick_sech2)]:
            qval = 0.20 if "020" in vprof else 0.35
            rng = np.random.default_rng(802)
            n_2sig_q12, n_2sig_q1 = 0, 0
            for _, row in outliers.iterrows():
                r = run_mc_for_galaxy(row, rc_groups[row["Galaxy"]], interp_obj, n_mc=10000, rng=rng, mode="M2", q_thick_range=(qval, qval))
                if r["p_in_038"] < 0.0228 and row["Q"] <= 2:
                    n_2sig_q12 += 1
                    if row["Q"] == 1:
                        n_2sig_q1 += 1
            sens_rows.append({"sweep": "vertical_profile", "value": vprof, "n_2sig_Q12": n_2sig_q12, "n_2sig_Q1": n_2sig_q1})

        for lcorr in [0.0, 2.0, 5.0]:
            rng = np.random.default_rng(803)
            n_2sig_q12, n_2sig_q1 = 0, 0
            for _, row in outliers.iterrows():
                r = run_mc_for_galaxy(row, rc_groups[row["Galaxy"]], thick_exp, n_mc=10000, rng=rng, mode="M1", corr_len_kpc=lcorr)
                if r["p_in_038"] < 0.0228 and row["Q"] <= 2:
                    n_2sig_q12 += 1
                    if row["Q"] == 1:
                        n_2sig_q1 += 1
            sens_rows.append({"sweep": "corr_len_kpc", "value": lcorr, "n_2sig_Q12": n_2sig_q12, "n_2sig_Q1": n_2sig_q1})
        conv["sensitivity"] = sens_rows

    # Save outputs
    base_df.to_csv(os.path.join(args.out_dir, "sparc_baseline_all175.csv"), index=False)
    outliers.to_csv(os.path.join(args.out_dir, "sparc_outliers_19.csv"), index=False)
    pd.DataFrame(outlier_mc_rows).to_csv(os.path.join(args.out_dir, "outliers_mc_ablation.csv"), index=False)

    full_output = {
        "runtime_sec": round(time.time() - t0, 2),
        "ss20_benchmark_max_diff_kms": max_ss20_diff,
        "sample_counts": {
            "sparc_total": int(len(base_df)),
            "ss20_cut_total": int(base_df["ss20_cut"].sum()),
            "ss20_dwarfs_vmax_lt_150": int(len(dwarfs)),
            "ss20_dwarfs_by_Q": {str(k): int(v) for k, v in dwarfs["Q"].value_counts().sort_index().items()},
            "outliers_etadm_lt_038_etarot_lt_065": int(len(outliers)),
            "outliers_by_Q": {str(k): int(v) for k, v in outliers["Q"].value_counts().sort_index().items()},
        },
        "headline_stats": headline_stats,
        "lcdm_envelopes": envelopes,
        "mc_summary": mc_summary,
        "population_forward_mocks": pop_mocks,
        "mcmc_corenfw_shmr": mcmc_corenfw_free,
        "mcmc_corenfw_std175_nc": mcmc_corenfw_std_nc,
        "mcmc_corenfw_std175_nc_thick_ad": mcmc_corenfw_std_nc_phys,
        "mcmc_dc14_shmr": mcmc_dc14,
        "d631_7_proxy_audit": d631_audit,
        "convergence_and_sensitivity": conv,
    }
    with open(os.path.join(args.out_dir, "summary_PC006478.json"), "w") as f:
        json.dump(full_output, f, indent=2)

    print(f"\n[Done] Saved all PC-006478 results to {args.out_dir} in {time.time() - t0:.1f}s.")


if __name__ == "__main__":
    main()
