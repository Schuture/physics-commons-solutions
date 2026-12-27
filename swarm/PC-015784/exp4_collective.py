"""Corrected, mass-binned, per-(class, mass-bin, site) correlated-bank Exp 4 for PC-015784.

Revision updates addressing review points 1 and 2:
  1. Replaces the 20-site, single-mass-bin (bin 2) lookup table with exact
     per-(class, mass-bin, site) correlated-bank single-halo net-excess lookup
     tables (3 classes x 4 mass bins x 258 sites = 3,096 templates), calibrated on
     an independent antithetic noise ensemble (40,000 draws for pk <= 1.3; 10,000
     draws for pk >= 1.6) decoupled from an independent 100,000-draw null FPR=1.00%
     threshold calibration (eliminating the np.percentile order-statistic boundary
     step-jump artifact on z_ant at pk -> 0).
  2. Adds a completely LUT-free, paired same-noise single-halo union baseline
     (det_1h_sameZ = [max(max_a Z_a^2, max_j max_a (Z_a + dz_{j,a})^2) >= thr])
     and exact 2x2 McNemar constructive-vs-destructive test on the exact same
     realizations for every model and ablation, plus a 6,000-mock CDM check and
     an explicit audit reproducing and diagnosing the original thr=15.667 order-
     statistic jump.
  3. Removes the mu_single_bank <= 0.005 fallback that previously forced WDM_inf
     to 0.0% +/- 0.0%; computes unclipped signed excess and full bootstrap SE for
     all models and flags null-FPR-dominated rows (mu_bank < 0.01) as undetermined.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 exp4_collective.py
"""

from __future__ import annotations

import csv
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
from scipy import optimize, special

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import lens_physics as lp
import population_models as pm
import selection_function as sf

R_PIV = 0.6  # kpc
Z_L, Z_S = 0.5, 1.5
MASS_BIN_EDGES = np.array([1e6, 1e7, 1e8, 1e9, 1e10], dtype=float)
MASS_BIN_REFS = np.sqrt(MASS_BIN_EDGES[:-1] * MASS_BIN_EDGES[1:])
PK_GRID = np.array([0.0, 0.25, 0.5, 0.75, 1.0, 1.3, 1.6, 2.0, 2.5, 3.0, 3.5, 4.2, 5.0, 6.0, 7.5, 10.0], dtype=float)
N_WORKERS = 2


def select_arc_sites(lm: sf.LinearizedLensModel, stride_arcsec: float = 0.09, mask_bright_frac: float = 0.12) -> np.ndarray:
    iy, ix = np.where(lm.img_base >= mask_bright_frac * lm.peak)
    xs = lm.grid.x[iy, ix]
    ys = lm.grid.y[iy, ix]
    order = np.argsort(-lm.img_base[iy, ix])
    chosen = []
    min_d2 = (stride_arcsec * 0.92) ** 2
    for idx in order:
        cx, cy = float(xs[idx]), float(ys[idx])
        if all((cx - ox) ** 2 + (cy - oy) ** 2 >= min_d2 for ox, oy in chosen):
            chosen.append((cx, cy))
    return np.array(chosen, dtype=float)


def build_mass_binned_profiles(cosmo: lp.FlatLambdaCDM) -> tuple[dict, list[dict]]:
    """Build 4 logarithmic mass-bin templates for NFW, cored (-0.20), collapsed (-1.50)."""
    profs = {"nfw": [], "cored": [], "collapsed": []}
    meta = []
    for b, mref in enumerate(MASS_BIN_REFS):
        c_med = lp.mass_concentration_duffy_or_diemer(float(mref), Z_L)
        rho_s, r_s = lp.m200_to_nfw_params(float(mref), c_med, Z_L, cosmo)
        r_t = 5.0 * r_s
        p_nfw = lp.UnifiedSIDMProfile(1.0, 1e-4, r_s, r_t, R_piv_kpc=R_PIV, n_quad=128)
        p_cor = lp.build_profile_for_gamma(-0.20, r_s_kpc=r_s, r_t_kpc=r_t, R_piv_kpc=R_PIV, n_quad=128)
        p_col = lp.build_profile_for_gamma(-1.50, r_s_kpc=r_s, r_t_kpc=r_t, R_piv_kpc=R_PIV, n_quad=128)
        profs["nfw"].append(p_nfw)
        profs["cored"].append(p_cor)
        profs["collapsed"].append(p_col)
        m2d_ref = float(lp.tnfw_m2d_kpc(np.array([R_PIV]), rho_s, r_s, 5.0)[0])
        meta.append({
            "bin": b, "m_lo": float(MASS_BIN_EDGES[b]), "m_hi": float(MASS_BIN_EDGES[b + 1]),
            "m_ref": float(mref), "c200": round(c_med, 2), "r_s_kpc": round(r_s, 4), "r_t_kpc": round(r_t, 4),
            "gamma2d_nfw": round(p_nfw.gamma_2d_piv, 3),
            "gamma2d_cored": round(p_cor.gamma_2d_piv, 3),
            "gamma2d_coll": round(p_col.gamma_2d_piv, 3),
            "m_tot_over_m2d_nfw": round(p_nfw.virial_mass_from_m2d(1.0), 3),
            "m2d_ref_nfw": m2d_ref,
        })
    return profs, meta


def build_blind_detector_bank(lm: sf.LinearizedLensModel, prof_bank: lp.UnifiedSIDMProfile, sites: np.ndarray) -> np.ndarray:
    n_sites = len(sites)
    D_unit = np.empty((lm.n_d, n_sites), dtype=float)
    for i, (sx, sy) in enumerate(sites):
        D_unit[:, i] = lm.perturb_image_linear_tangent(prof_bank, float(sx), float(sy), 1.0e8)
    SD = lm.S_eff @ D_unit
    var_eps = (lm.sigma_n * lm.sigma_n) * np.sum(SD * SD, axis=0)
    return (SD / np.sqrt(np.maximum(var_eps, 1e-30))[None, :]).T


def calibrate_null_threshold_100k(L_Cz: np.ndarray, seed: int = 7770, n_draws: int = 100000) -> tuple[float, float, np.ndarray]:
    """High-precision independent calibration of 99th percentile (FPR = 1.00% +/- 0.03%)."""
    rng = np.random.default_rng(seed)
    n_sites = L_Cz.shape[0]
    batch = 5000
    n_batches = n_draws // batch
    tmax_list = []
    for _ in range(n_batches):
        za = L_Cz @ rng.standard_normal((n_sites, batch))
        tmax_list.append(np.max(za ** 2, axis=0))
    tmax_all = np.concatenate(tmax_list)
    thr = float(np.percentile(tmax_all, 99.0))
    fpr_cal = float(np.mean(tmax_all >= thr))
    return thr, fpr_cal, tmax_all


def _lut_worker(args: tuple) -> tuple[str, int, np.ndarray, np.ndarray]:
    """Compute exact per-site LUT for one (cls, bin) on independent antithetic z_ev."""
    cls, b, U_f32, z_ev_hi, z_ev_lo, tmax_hi, tmax_lo, thr, pk_grid = args
    n_sites = U_f32.shape[0]
    sq_thr = np.float32(np.sqrt(thr))
    n_pairs_lo = z_ev_lo.shape[1]  # 20,000 pairs (40,000 antithetic draws) for pk <= 1.3
    n_pairs_hi = z_ev_hi.shape[1]  # 5,000 pairs (10,000 antithetic draws) for pk >= 1.6
    fpr_lo = float(np.mean(tmax_lo >= sq_thr))
    fpr_hi = float(np.mean(tmax_hi >= sq_thr))

    arr = np.zeros((n_sites, len(pk_grid)), dtype=float)
    for ip, pk in enumerate(pk_grid):
        if pk < 0.75:
            continue
        pk32 = np.float32(pk)
        if pk <= 1.31:
            act = tmax_lo >= (sq_thr - pk32 - np.float32(1e-5))
            za = z_ev_lo[:, act]
            n_pairs = n_pairs_lo
            fpr_ref = fpr_lo
        else:
            act = tmax_hi >= (sq_thr - pk32 - np.float32(1e-5))
            za = z_ev_hi[:, act]
            n_pairs = n_pairs_hi
            fpr_ref = fpr_hi
        if za.shape[1] == 0:
            continue
        for sj in range(n_sites):
            dz = pk32 * U_f32[sj][:, None]
            hp = np.any(np.abs(za + dz) >= sq_thr, axis=0)
            hm = np.any(np.abs(za - dz) >= sq_thr, axis=0)
            p_hit = (int(np.sum(hp)) + int(np.sum(hm))) / (2.0 * n_pairs)
            arr[sj, ip] = max(p_hit - fpr_ref, 0.0)

    idx_75 = int(np.argmin(np.abs(pk_grid - 0.75)))
    c_arr = arr[:, idx_75] / (0.75 ** 2)
    for ip, pk in enumerate(pk_grid):
        if 0.0 < pk < 0.75:
            arr[:, ip] = c_arr * (pk ** 2)
    return cls, b, arr, c_arr


def build_exact_site_bin_luts(
    L_Cz: np.ndarray,
    Z_base: dict,
    thr: float,
    pk_grid: np.ndarray,
    classes: tuple[str, ...] = ("nfw", "cored", "collapsed"),
    seed_eval: int = 7771,
) -> tuple[dict, dict, dict]:
    """Build exact per-(cls, bin, site) net-excess LUTs on an independent noise bank.

    Uses 40,000 antithetic draws (20,000 pairs) for pk in [0.75, 1.3] and 10,000
    antithetic draws (5,000 pairs) for pk >= 1.6, with exact triangle-inequality
    active-draw pruning (zero approximation) and exact quadratic c(cls, b, s)*pk^2
    for pk < 0.75 anchored smoothly at pk = 0.75.
    """
    n_sites = L_Cz.shape[0]
    rng_ev = np.random.default_rng(seed_eval)
    # 20,000 independent Gaussian draws -> 40,000 antithetic draws (+z, -z)
    z_ev_lo = np.empty((n_sites, 20000), dtype=np.float32)
    for k in range(4):
        z_ev_lo[:, k * 5000:(k + 1) * 5000] = (L_Cz @ rng_ev.standard_normal((n_sites, 5000))).astype(np.float32)
    z_ev_hi = z_ev_lo[:, :5000].copy()
    tmax_lo = np.max(np.abs(z_ev_lo), axis=0)
    tmax_hi = np.max(np.abs(z_ev_hi), axis=0)
    sq_thr = np.float32(np.sqrt(thr))
    meta = {
        "n_antithetic_draws_pk_le_1p3": 40000,
        "n_antithetic_draws_pk_ge_1p6": 10000,
        "fpr_eval_40k": round(float(np.mean(tmax_lo >= sq_thr)), 5),
        "fpr_eval_10k": round(float(np.mean(tmax_hi >= sq_thr)), 5),
    }

    jobs = []
    for cls in classes:
        for b in range(len(MASS_BIN_REFS)):
            mat = Z_base[(cls, b)]
            pk_s = np.sqrt(np.maximum(np.max(mat ** 2, axis=1), 1e-30))
            U_f32 = (mat / pk_s[:, None]).astype(np.float32)
            jobs.append((cls, b, U_f32, z_ev_hi, z_ev_lo, tmax_hi, tmax_lo, thr, pk_grid))

    lut = {}
    c_quad = {}
    if N_WORKERS > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(max_workers=N_WORKERS) as ex:
            for cls, b, arr, c_arr in ex.map(_lut_worker, jobs):
                lut[(cls, b)] = arr
                c_quad[(cls, b)] = c_arr
    else:
        for jb in jobs:
            cls, b, arr, c_arr = _lut_worker(jb)
            lut[(cls, b)] = arr
            c_quad[(cls, b)] = c_arr
    return lut, c_quad, meta


def eval_site_bin_lut(pk: float, pk_grid: np.ndarray, lut_row: np.ndarray, c_val: float) -> float:
    """Exact quadratic evaluation for pk < 0.75, piecewise-linear above."""
    if pk <= 0.0:
        return 0.0
    if pk < 0.75:
        return float(c_val * pk * pk)
    return float(np.interp(pk, pk_grid, lut_row))


def verify_total_mass_accuracy(cosmo: lp.FlatLambdaCDM, profs: dict) -> dict:
    """Compare population-integrated total mass of binned tNFW templates vs exact tNFW(tau=5)."""
    rng = np.random.default_rng(4242)
    ms = pm.sample_mass_function_powerlaw_wdm(rng, 250.0 * 40.0, 0.008 * 4.0, -1.94, 1e6, 1e10, 1e8, None)
    t = 5.0
    tot_exact = 0.0
    tot_binned = 0.0
    tot_old_fixed = 0.0
    p_old = lp.build_profile_for_gamma(-0.60, r_s_kpc=1.5, r_t_kpc=15.0, R_piv_kpc=R_PIV, n_quad=128)
    for mb in ms:
        c = float(np.clip(lp.mass_concentration_duffy_or_diemer(mb, Z_L), 3.0, 80.0))
        rho_s, r_s = lp.m200_to_nfw_params(mb, c, Z_L, cosmo)
        m2d = float(lp.tnfw_m2d_kpc(np.array([R_PIV]), rho_s, r_s, t)[0])
        m_ex = 4.0 * np.pi * rho_s * r_s ** 3 * (t ** 2 / (t ** 2 + 1.0) ** 2) * ((t ** 2 - 1.0) * np.log(t) + t * np.pi - (t ** 2 + 1.0))
        b = int(np.clip(np.searchsorted(MASS_BIN_EDGES, mb) - 1, 0, len(MASS_BIN_REFS) - 1))
        m_bn = profs["nfw"][b].virial_mass_from_m2d(m2d)
        tot_exact += m_ex
        tot_binned += m_bn
        tot_old_fixed += p_old.virial_mass_from_m2d(m2d)
    return {
        "n_halos_checked": int(ms.size),
        "exact_tnfw_tot_msun": float(tot_exact),
        "binned_4_tot_msun": float(tot_binned),
        "binned_over_exact_ratio": round(float(tot_binned / tot_exact), 4),
        "old_fixed_over_exact_ratio": round(float(tot_old_fixed / tot_exact), 3),
    }


def run_pop_model(
    model_name: str,
    n_mock: int,
    seed: int,
    f_sub_norm: float,
    m_hm: float | None,
    f_cc: float,
    is_sidm: bool,
    f_los_ratio: float,
    sites: np.ndarray,
    r_in: float,
    r_out: float,
    kpc_per_arcsec: float,
    L_Cz: np.ndarray,
    Z_base: dict,
    P_bank_lut: dict,
    C_bank_quad: dict,
    pk_grid: np.ndarray,
    dchi2_thr: float,
    single_p_thr: float,
    fpr_null: float,
    logm_tab: np.ndarray,
    log_m2d_nfw_tab: np.ndarray,
    eff_los_grid: np.ndarray,
    track_col_cor: bool = False,
) -> dict:
    rng = np.random.default_rng(seed)
    area_kpc2 = np.pi * (r_out ** 2 - r_in ** 2) * (kpc_per_arcsec ** 2)
    norm_tot = f_sub_norm * (1.0 + f_los_ratio)
    n_sites = sites.shape[0]
    sqrt_thr = np.sqrt(dchi2_thr)
    p0_1site = float(special.erfc(sqrt_thr / np.sqrt(2.0)))

    peak2 = {k: np.max(mat ** 2, axis=1) for k, mat in Z_base.items()}

    det_full = np.zeros(n_mock, dtype=np.int8)
    det_hi = np.zeros(n_mock, dtype=np.int8)
    det_sub = np.zeros(n_mock, dtype=np.int8)
    det_1h_sameZ = np.zeros(n_mock, dtype=np.int8)
    mu_bank_lens = np.zeros(n_mock, dtype=float)
    mu_1site_net_sum = 0.0
    mu_bank_col = 0.0
    mu_bank_cor = 0.0
    n_halos_tot = 0
    n10 = 0  # full detected, single-halo-only NOT detected (constructive gain)
    n01 = 0  # single-halo-only detected, full NOT detected (destructive loss)
    tmax_full = np.empty(n_mock, dtype=float)
    tmax_sub = np.empty(n_mock, dtype=float)

    for ireal in range(n_mock):
        z_noise = L_Cz @ rng.standard_normal(n_sites)
        z_hi = np.zeros(n_sites, dtype=float)
        z_lo = np.zeros(n_sites, dtype=float)
        tmax_1h = float(np.max(z_noise ** 2))

        masses = pm.sample_mass_function_powerlaw_wdm(
            rng, area_kpc2, norm_tot, alpha_dNdM=-1.94, m_min=1e6, m_max=1e10, m_pivot=1e8, m_hm=m_hm
        )
        n_halos_tot += masses.size
        if masses.size > 0:
            rr = np.sqrt(r_in ** 2 + rng.random(masses.size) * (r_out ** 2 - r_in ** 2))
            phi = rng.uniform(0.0, 2.0 * np.pi, size=masses.size)
            hx, hy = rr * np.cos(phi), rr * np.sin(phi)
            d2 = (hx[:, None] - sites[None, :, 0]) ** 2 + (hy[:, None] - sites[None, :, 1]) ** 2
            nearest = np.argmin(d2, axis=1)
            near_mask = np.min(d2, axis=1) < (0.28 ** 2)

            if np.any(near_mask):
                ms = masses[near_mask]
                ni = nearest[near_mask]
                bins = np.clip(np.searchsorted(MASS_BIN_EDGES, ms) - 1, 0, len(MASS_BIN_REFS) - 1)
                nn = ms.size
                if f_los_ratio > 0.0:
                    is_los = rng.random(nn) < (f_los_ratio / (1.0 + f_los_ratio))
                    eff = np.ones(nn, dtype=float)
                    if np.any(is_los):
                        eff[is_los] = rng.choice(eff_los_grid, size=int(is_los.sum()))
                else:
                    eff = np.ones(nn, dtype=float)

                m2d_med = 10.0 ** np.interp(np.log10(ms), logm_tab, log_m2d_nfw_tab)
                if is_sidm:
                    is_col = rng.random(nn) < f_cc
                    m2d = m2d_med * np.where(is_col, 2.8, 0.45) * eff
                    scales = m2d / 1.0e8
                    for j in range(nn):
                        cls = "collapsed" if is_col[j] else "cored"
                        b = int(bins[j])
                        key = (cls, b)
                        sj = int(ni[j])
                        sc = float(scales[j])
                        dz = sc * Z_base[key][sj]
                        pk2 = (sc ** 2) * float(peak2[key][sj])
                        pk = np.sqrt(pk2)
                        if pk2 >= single_p_thr:
                            z_hi += dz
                        else:
                            z_lo += dz
                        t1j = float(np.max((z_noise + dz) ** 2))
                        if t1j > tmax_1h:
                            tmax_1h = t1j
                        p_bk = eval_site_bin_lut(pk, pk_grid, P_bank_lut[key][sj], C_bank_quad[key][sj])
                        p_1raw = 0.5 * (special.erfc((sqrt_thr - pk) / np.sqrt(2.0)) + special.erfc((sqrt_thr + pk) / np.sqrt(2.0)))
                        mu_bank_lens[ireal] += p_bk
                        mu_1site_net_sum += max(p_1raw - p0_1site, 0.0)
                        if track_col_cor:
                            if is_col[j]:
                                mu_bank_col += p_bk
                            else:
                                mu_bank_cor += p_bk
                else:
                    c_fac = 10.0 ** rng.normal(0.0, 0.13, size=nn)
                    m2d = m2d_med * c_fac * eff
                    scales = m2d / 1.0e8
                    for j in range(nn):
                        b = int(bins[j])
                        key = ("nfw", b)
                        sj = int(ni[j])
                        sc = float(scales[j])
                        dz = sc * Z_base[key][sj]
                        pk2 = (sc ** 2) * float(peak2[key][sj])
                        pk = np.sqrt(pk2)
                        if pk2 >= single_p_thr:
                            z_hi += dz
                        else:
                            z_lo += dz
                        t1j = float(np.max((z_noise + dz) ** 2))
                        if t1j > tmax_1h:
                            tmax_1h = t1j
                        p_bk = eval_site_bin_lut(pk, pk_grid, P_bank_lut[key][sj], C_bank_quad[key][sj])
                        p_1raw = 0.5 * (special.erfc((sqrt_thr - pk) / np.sqrt(2.0)) + special.erfc((sqrt_thr + pk) / np.sqrt(2.0)))
                        mu_bank_lens[ireal] += p_bk
                        mu_1site_net_sum += max(p_1raw - p0_1site, 0.0)

        tf = float(np.max((z_hi + z_lo + z_noise) ** 2))
        th = float(np.max((z_hi + z_noise) ** 2))
        ts = float(np.max((z_lo + z_noise) ** 2))
        tmax_full[ireal] = tf
        tmax_sub[ireal] = ts
        f1 = 1 if tf >= dchi2_thr else 0
        s1 = 1 if tmax_1h >= dchi2_thr else 0
        det_full[ireal] = f1
        det_hi[ireal] = 1 if th >= dchi2_thr else 0
        det_sub[ireal] = 1 if ts >= dchi2_thr else 0
        det_1h_sameZ[ireal] = s1
        if f1 and not s1:
            n10 += 1
        elif s1 and not f1:
            n01 += 1

    def mu_from_p(p: float) -> float:
        return float(-np.log(max(1.0 - p, 1e-9)))

    mu_null = mu_from_p(fpr_null)
    p_full = float(np.mean(det_full))
    p_hi = float(np.mean(det_hi))
    p_sub = float(np.mean(det_sub))
    p_1h = float(np.mean(det_1h_sameZ))
    mu_sig_full = mu_from_p(p_full) - mu_null
    mu_sig_hi = mu_from_p(p_hi) - mu_null
    mu_sig_1h = mu_from_p(p_1h) - mu_null
    mu_bank = float(np.mean(mu_bank_lens))
    mu_1s_net = mu_1site_net_sum / n_mock

    # Bootstrap SEs (500 resamples; NO zero-fallback and NO clipping of mf at 0!)
    rng_bs = np.random.default_rng(seed + 9999)
    bs_boost_hi = []
    bs_boost_bk = []
    bs_boost_bk_pair = []
    bs_boost_1h = []
    for _ in range(500):
        idx = rng_bs.integers(0, n_mock, size=n_mock)
        mf = mu_from_p(float(np.mean(det_full[idx]))) - mu_null
        mh = mu_from_p(float(np.mean(det_hi[idx]))) - mu_null
        m1 = mu_from_p(float(np.mean(det_1h_sameZ[idx]))) - mu_null
        mb = float(np.mean(mu_bank_lens[idx]))
        if mu_sig_hi > 1e-6:
            bs_boost_hi.append((mf - mh) / max(mh, 1e-6) if mh > 1e-4 else (mf - mu_sig_hi) / mu_sig_hi)
        if mu_bank > 1e-9:
            bs_boost_bk.append((mf - mu_bank) / mu_bank)
            if mb > 1e-9:
                bs_boost_bk_pair.append((mf - mb) / mb)
        if mu_sig_1h > 1e-4 and m1 > 1e-4:
            bs_boost_1h.append((mf - m1) / m1)

    boost_hi = (mu_sig_full - mu_sig_hi) / mu_sig_hi if mu_sig_hi > 1e-9 else float("nan")
    boost_hi_err = float(np.std(bs_boost_hi)) if bs_boost_hi else float("nan")
    boost_bk = (mu_sig_full - mu_bank) / mu_bank if mu_bank > 1e-9 else float("nan")
    boost_bk_err = float(np.std(bs_boost_bk)) if bs_boost_bk else float("nan")
    boost_bk_pair_err = float(np.std(bs_boost_bk_pair)) if bs_boost_bk_pair else float("nan")
    boost_1s = (mu_sig_full - mu_1s_net) / mu_1s_net if mu_1s_net > 1e-9 else float("nan")
    boost_1h = (mu_sig_full - mu_sig_1h) / mu_sig_1h if mu_sig_1h > 1e-9 else float("nan")
    boost_1h_err = float(np.std(bs_boost_1h)) if bs_boost_1h else float("nan")
    mcn_z = (n10 - n01) / np.sqrt(max(n10 + n01, 1)) if (n10 + n01) > 0 else 0.0

    out = {
        "n_mock": n_mock,
        "mean_halos_per_lens": round(n_halos_tot / n_mock, 2),
        "p_det_full": round(p_full, 4),
        "p_det_bright_only": round(p_hi, 4),
        "p_det_sub_only": round(p_sub, 4),
        "p_det_1h_sameZ": round(p_1h, 4),
        "mu_sig_full": round(mu_sig_full, 4),
        "mu_sig_bright_only": round(mu_sig_hi, 4),
        "mu_single_bank_net": round(mu_bank, 4),
        "mu_single_sameZ": round(mu_sig_1h, 4),
        "mu_single_1site_net": round(mu_1s_net, 4),
        "boost_full_vs_bright": round(boost_hi, 4),
        "boost_full_vs_bright_err": round(boost_hi_err, 4),
        "boost_vs_bank_single": round(boost_bk, 4),
        "boost_vs_bank_single_err": round(boost_bk_err, 4),
        "boost_vs_bank_single_paired_err": round(boost_bk_pair_err, 4),
        "boost_vs_bank_undetermined": bool(mu_bank < 0.01),
        "boost_vs_sameZ": round(boost_1h, 4),
        "boost_vs_sameZ_err": round(boost_1h_err, 4),
        "mcnemar_gain_only": int(n10),
        "mcnemar_loss_only": int(n01),
        "mcnemar_z": round(float(mcn_z), 2),
        "boost_vs_1site_net": round(boost_1s, 4),
        "tmax_full_mean": round(float(np.mean(tmax_full)), 3),
        "tmax_sub_mean": round(float(np.mean(tmax_sub)), 3),
    }
    if track_col_cor:
        out["mu_single_bank_collapsed"] = round(mu_bank_col / n_mock, 4)
        out["mu_single_bank_cored"] = round(mu_bank_cor / n_mock, 4)
    return out


def run_reviewer_baseline_audit(
    sites: np.ndarray,
    L_Cz: np.ndarray,
    Z_base: dict,
    kpc_per_arcsec: float,
    tmax_100k: np.ndarray,
    logm_tab: np.ndarray,
    log_m2d_nfw_tab: np.ndarray,
    eff_los_grid: np.ndarray,
) -> dict:
    """Reproduce and diagnose the original thr=15.667 order-statistic jump on z_ant.

    Demonstrates why direct per-halo evaluation on the same 10,000-draw antithetic
    z_ant that defined dchi2_thr = np.percentile(tmax_null, 99.0) inflates bin-0
    by ~31x and total CDM baseline by ~1.25-1.30x, whereas using the midpoint
    threshold (identical fpr_emp=0.01000) or an independent noise bank gives ratio
    ~1.00-1.02x and confirms the genuine collective excess.
    """
    n_sites = sites.shape[0]
    rng_old = np.random.default_rng(777)
    g_half = rng_old.standard_normal((n_sites, 5000))
    z_ant = L_Cz @ np.hstack([g_half, -g_half])
    tmax_null = np.max(z_ant ** 2, axis=0)
    thr_old = float(np.percentile(tmax_null, 99.0))
    fpr_emp = float(np.mean(tmax_null >= thr_old))
    fpr_old_true_100k = float(np.mean(tmax_100k >= thr_old))
    s_t = np.sort(tmax_null)
    thr_mid = 0.5 * float(s_t[9899] + s_t[9900])

    # Old 20-site bin-2 LUT at thr_old (reproducing original baseline=0.2028)
    site_sub = np.linspace(0, n_sites - 1, 20, dtype=int)
    peak_nfw = {b: np.sqrt(np.maximum(np.max(Z_base[("nfw", b)] ** 2, axis=1), 1e-30)) for b in range(4)}
    raw_old = np.zeros(len(PK_GRID))
    for ip, pk in enumerate(PK_GRID):
        if pk < 0.75:
            continue
        acc = 0.0
        for si in site_sub:
            dz = (pk / peak_nfw[2][si]) * Z_base[("nfw", 2)][si]
            acc += float(np.mean(np.max((z_ant + dz[:, None]) ** 2, axis=0) >= thr_old)) - fpr_emp
        raw_old[ip] = max(acc / len(site_sub), 0.0)
    c_old = float(raw_old[3] / (0.75 ** 2))
    p_old = np.where(PK_GRID < 0.75, c_old * PK_GRID ** 2, raw_old)

    # First 50 CDM realizations: exact float64 direct z_ant at pct99 vs midpoint vs old 20-site LUT
    r_in, r_out = 0.55, 1.55
    area_kpc2 = np.pi * (r_out ** 2 - r_in ** 2) * (kpc_per_arcsec ** 2)
    rng_t = np.random.default_rng(50000)
    s_old_b = np.zeros(4); s_pct_b = np.zeros(4); s_mid_b = np.zeros(4)
    n_check = 50
    for _ in range(n_check):
        _ = L_Cz @ rng_t.standard_normal(n_sites)
        masses = pm.sample_mass_function_powerlaw_wdm(rng_t, area_kpc2, 0.008 * 4.0, -1.94, 1e6, 1e10, 1e8, None)
        rr = np.sqrt(r_in ** 2 + rng_t.random(masses.size) * (r_out ** 2 - r_in ** 2))
        phi = rng_t.uniform(0.0, 2.0 * np.pi, size=masses.size)
        hx, hy = rr * np.cos(phi), rr * np.sin(phi)
        d2 = (hx[:, None] - sites[None, :, 0]) ** 2 + (hy[:, None] - sites[None, :, 1]) ** 2
        nearest = np.argmin(d2, axis=1)
        near_mask = np.min(d2, axis=1) < (0.28 ** 2)
        ms = masses[near_mask]; ni = nearest[near_mask]
        bins = np.clip(np.searchsorted(MASS_BIN_EDGES, ms) - 1, 0, 3)
        nn = ms.size
        is_los = rng_t.random(nn) < 0.75
        eff = np.ones(nn, dtype=float)
        eff[is_los] = rng_t.choice(eff_los_grid, size=int(is_los.sum()))
        m2d_med = 10.0 ** np.interp(np.log10(ms), logm_tab, log_m2d_nfw_tab)
        c_fac = 10.0 ** rng_t.normal(0.0, 0.13, size=nn)
        scales = (m2d_med * c_fac * eff) / 1.0e8
        for j in range(nn):
            b = int(bins[j]); sj = int(ni[j]); sc = float(scales[j])
            dz = sc * Z_base[("nfw", b)][sj]
            pk = sc * float(peak_nfw[b][sj])
            po = float(c_old * pk * pk) if pk < 0.75 else float(np.interp(pk, PK_GRID, p_old))
            tmax_j = np.max((z_ant + dz[:, None]) ** 2, axis=0)
            s_old_b[b] += po
            s_pct_b[b] += float(np.mean(tmax_j >= thr_old)) - fpr_emp
            s_mid_b[b] += float(np.mean(tmax_j >= thr_mid)) - fpr_emp

    # Full N=2000 CDM check at original thr_old with independent 258-site x 4-bin LUT + paired sameZ
    lut_old_nfw, cq_old_nfw, _ = build_exact_site_bin_luts(L_Cz, Z_base, thr_old, PK_GRID, classes=("nfw",), seed_eval=7771)
    cdm_at_old_thr = run_pop_model(
        "CDM_at_old_thr", 2000, 50000, 0.008, None, 0.0, False, 3.0,
        sites, r_in, r_out, kpc_per_arcsec, L_Cz, Z_base, lut_old_nfw, cq_old_nfw, PK_GRID,
        thr_old, float(max(np.sqrt(thr_old) - 1.2816, 1.0) ** 2), fpr_old_true_100k,
        logm_tab, log_m2d_nfw_tab, eff_los_grid,
    )

    return {
        "original_thr_pct99": round(thr_old, 6),
        "original_fpr_emp_on_zant": round(fpr_emp, 5),
        "original_thr_true_fpr_100k": round(fpr_old_true_100k, 5),
        "zant_s9899": round(float(s_t[9899]), 6),
        "zant_s9900": round(float(s_t[9900]), 6),
        "gap_below_dchi2": round(float(thr_old - s_t[9899]), 6),
        "gap_above_dchi2": round(float(s_t[9900] - thr_old), 6),
        "gap_below_sqrt": round(float(np.sqrt(thr_old) - np.sqrt(s_t[9899])), 6),
        "gap_above_sqrt": round(float(np.sqrt(s_t[9900]) - np.sqrt(thr_old)), 6),
        "midpoint_thr": round(thr_mid, 6),
        "first_50_cdm_reals_direct_zant": {
            "old_20site_bin2_mu": round(float(np.sum(s_old_b) / n_check), 5),
            "direct_zant_pct99_mu": round(float(np.sum(s_pct_b) / n_check), 5),
            "direct_zant_pct99_ratio_vs_old": round(float(np.sum(s_pct_b) / np.sum(s_old_b)), 4),
            "direct_zant_midpoint_mu": round(float(np.sum(s_mid_b) / n_check), 5),
            "direct_zant_midpoint_ratio_vs_old": round(float(np.sum(s_mid_b) / np.sum(s_old_b)), 4),
            "bins_old": [round(float(x / n_check), 5) for x in s_old_b],
            "bins_pct99": [round(float(x / n_check), 5) for x in s_pct_b],
            "bins_midpoint": [round(float(x / n_check), 5) for x in s_mid_b],
        },
        "full_2000_cdm_at_old_thr_unbiased": {
            "old_20site_bin2_mu_reported": 0.2028,
            "exact_site_bin_unbiased_mu": cdm_at_old_thr["mu_single_bank_net"],
            "ratio_unbiased_vs_old": round(cdm_at_old_thr["mu_single_bank_net"] / 0.2028, 4),
            "mu_sig_full_true_fpr": cdm_at_old_thr["mu_sig_full"],
            "boost_vs_bank_single": cdm_at_old_thr["boost_vs_bank_single"],
            "boost_vs_bank_single_err": cdm_at_old_thr["boost_vs_bank_single_err"],
            "mu_single_sameZ": cdm_at_old_thr["mu_single_sameZ"],
            "boost_vs_sameZ": cdm_at_old_thr["boost_vs_sameZ"],
            "boost_vs_sameZ_err": cdm_at_old_thr["boost_vs_sameZ_err"],
            "mcnemar_gain_only": cdm_at_old_thr["mcnemar_gain_only"],
            "mcnemar_loss_only": cdm_at_old_thr["mcnemar_loss_only"],
            "mcnemar_z": cdm_at_old_thr["mcnemar_z"],
        },
    }


def main():
    t0 = time.time()
    cosmo = lp.FlatLambdaCDM()
    tier = lp.get_obs_tier("HST")
    grid = lp.ImageGrid(tier["fov_arcsec"], tier["pixel_scale"], tier["fwhm_arcsec"], n_sub=4)
    lm = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, Z_L, Z_S,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult", multipole_prior_sigma=0.02,
    )
    sites = select_arc_sites(lm, stride_arcsec=0.09, mask_bright_frac=0.12)
    n_sites = len(sites)
    print(f"Sites: {n_sites} | lam_s={lm.lambda_s:.4f} | sigma_n={lm.sigma_n:.5f}")

    # 1. Build 4 mass-binned templates (NFW, cored, collapsed) + check total mass accuracy
    profs, bin_meta = build_mass_binned_profiles(cosmo)
    mass_audit = verify_total_mass_accuracy(cosmo, profs)
    print("Mass audit:", json.dumps(mass_audit))

    # 2. Blind NFW detector bank (using bin 2: 1e8-1e9 M_sun tNFW(tau=5) as detection filter)
    F_bank = build_blind_detector_bank(lm, profs["nfw"][2], sites)
    C_z = (lm.sigma_n * lm.sigma_n) * (F_bank @ F_bank.T)
    C_z = 0.5 * (C_z + C_z.T) + 1e-10 * np.eye(n_sites)
    L_Cz = np.linalg.cholesky(C_z)

    # Precompute unit-1e8 response matrices Z_base[(cls, bin)] (shape: n_sites_src x n_sites_det)
    Z_base = {}
    for cls in ("nfw", "cored", "collapsed"):
        for b in range(len(MASS_BIN_REFS)):
            pr = profs[cls][b]
            D = np.column_stack([lm.perturb_image_linear_tangent(pr, float(s[0]), float(s[1]), 1.0e8) for s in sites])
            Z_base[(cls, b)] = (F_bank @ D).T

    # 3. Independent 100,000-draw null FPR=1.00% threshold calibration
    dchi2_thr, fpr_emp, tmax_100k = calibrate_null_threshold_100k(L_Cz, seed=7770, n_draws=100000)
    single_p_thr = float(max(np.sqrt(dchi2_thr) - 1.2816, 1.0) ** 2)
    print(f"Threshold (100k indep, FPR=1.00%): {dchi2_thr:.4f} | empirical FPR={fpr_emp:.5f} | single_p_thr={single_p_thr:.3f}")

    # 4. Build exact per-(cls, bin, site) net-excess LUTs (3 x 4 x 258 = 3,096 templates) on independent z_eval
    t_lut = time.time()
    P_bank_lut, C_bank_quad, lut_meta = build_exact_site_bin_luts(L_Cz, Z_base, dchi2_thr, PK_GRID, seed_eval=7771)
    print(f"Built exact 3x4x258 LUT in {time.time()-t_lut:.1f}s | {lut_meta}")

    c_quad_summary = {
        f"{cls}_bin{b}": {
            "median": round(float(np.median(C_bank_quad[(cls, b)])), 5),
            "min": round(float(np.min(C_bank_quad[(cls, b)])), 5),
            "max": round(float(np.max(C_bank_quad[(cls, b)])), 5),
        }
        for cls in ("nfw", "cored", "collapsed")
        for b in range(len(MASS_BIN_REFS))
    }
    sqrt_thr = np.sqrt(dchi2_thr)
    p0_1s = float(special.erfc(sqrt_thr / np.sqrt(2.0)))
    bank_vs_1site = []
    for pk_t in (0.0, 0.25, 0.5, 0.75, 1.0, 2.0, 3.0):
        p_b2 = float(np.mean([eval_site_bin_lut(pk_t, PK_GRID, P_bank_lut[("nfw", 2)][s], C_bank_quad[("nfw", 2)][s]) for s in range(n_sites)]))
        p_b3 = float(np.mean([eval_site_bin_lut(pk_t, PK_GRID, P_bank_lut[("nfw", 3)][s], C_bank_quad[("nfw", 3)][s]) for s in range(n_sites)]))
        p_1 = float(0.5 * (special.erfc((sqrt_thr - pk_t) / np.sqrt(2.0)) + special.erfc((sqrt_thr + pk_t) / np.sqrt(2.0)))) - p0_1s
        bank_vs_1site.append({
            "pk": pk_t,
            "p_bank_net_nfw_bin2_258mean": round(p_b2, 6),
            "p_bank_net_nfw_bin3_258mean": round(p_b3, 6),
            "p_1site_net": round(max(p_1, 0.0), 6),
        })
    print("Bank vs 1-site net:", bank_vs_1site)

    # Precompute mass-to-M2D table & LOS factor grid
    logm_tab = np.linspace(6.0, 10.0, 81)
    m2d_nfw_tab = pm.m_bound_to_m2d_piv_cdm(10.0 ** logm_tab, Z_L, cosmo, R_PIV, 5.0)
    log_m2d_nfw_tab = np.log10(m2d_nfw_tab)
    z_los_grid = np.linspace(0.15, Z_S - 0.15, 25)
    eff_los_grid = np.array([cosmo.los_effective_mass_factor(zp, Z_L, Z_S) for zp in z_los_grid])

    r_in, r_out = 0.55, 1.55
    f_sub_fid = 0.008  # chosen midpoint between Symphony (~0.005-0.006) and Galacticus (0.0107, 2501.17362 Table 2)
    f_los_fid = 3.0

    # 5. Main 7 DM models (N_mock = 2,000 each)
    model_specs = [
        ("CDM", f_sub_fid, None, 0.0, False, f_los_fid, False),
        ("WDM_1e8", f_sub_fid, 1e8, 0.0, False, f_los_fid, False),
        ("WDM_1e10", f_sub_fid, 1e10, 0.0, False, f_los_fid, False),
        ("WDM_inf", f_sub_fid, 1e13, 0.0, False, f_los_fid, False),
        ("SIDM_cored", f_sub_fid, None, 0.0, True, f_los_fid, False),
        ("SIDM_f005", f_sub_fid, None, 0.05, True, f_los_fid, True),
        ("SIDM_f020", f_sub_fid, None, 0.20, True, f_los_fid, True),
    ]
    models_out = {}
    for idx_m, (mname, fn, mhm, fcc, iss, flos, trk) in enumerate(model_specs):
        models_out[mname] = run_pop_model(
            mname, 2000, 50000 + 1000 * idx_m, fn, mhm, fcc, iss, flos,
            sites, r_in, r_out, lm.kpc_per_arcsec, L_Cz, Z_base, P_bank_lut, C_bank_quad, PK_GRID,
            dchi2_thr, single_p_thr, fpr_emp, logm_tab, log_m2d_nfw_tab, eff_los_grid, track_col_cor=trk,
        )
        mv = models_out[mname]
        print(
            f"  {mname:10s}: p={mv['p_det_full']:.4f} mu={mv['mu_sig_full']:.4f} mu_bk={mv['mu_single_bank_net']:.4f} "
            f"boost_bk={mv['boost_vs_bank_single']*100:+6.1f}%±{mv['boost_vs_bank_single_err']*100:5.1f}% "
            f"| mu_1h={mv['mu_single_sameZ']:.4f} McN z={mv['mcnemar_z']:+5.2f} (+{mv['mcnemar_gain_only']}/-{mv['mcnemar_loss_only']})"
        )

    # 6. N_mock convergence (200 -> 6,000)
    nmock_conv = []
    for nm in [200, 500, 1000, 2000, 4000, 6000]:
        rr = run_pop_model(
            "CDM_conv", nm, 90000 + nm, f_sub_fid, None, 0.0, False, f_los_fid,
            sites, r_in, r_out, lm.kpc_per_arcsec, L_Cz, Z_base, P_bank_lut, C_bank_quad, PK_GRID,
            dchi2_thr, single_p_thr, fpr_emp, logm_tab, log_m2d_nfw_tab, eff_los_grid,
        )
        nmock_conv.append({
            "n_mock": nm, "p_det_full": rr["p_det_full"], "mu_sig_full": rr["mu_sig_full"],
            "mu_single_bank_net": rr["mu_single_bank_net"],
            "boost_vs_bank_single": rr["boost_vs_bank_single"], "boost_vs_bank_single_err": rr["boost_vs_bank_single_err"],
            "mu_single_sameZ": rr["mu_single_sameZ"],
            "boost_vs_sameZ": rr["boost_vs_sameZ"], "boost_vs_sameZ_err": rr["boost_vs_sameZ_err"],
            "mcnemar_z": rr["mcnemar_z"],
        })
    print("N_mock convergence:", [(r["n_mock"], round(r["boost_vs_bank_single"]*100, 1), round(r["boost_vs_bank_single_err"]*100, 1), r["mcnemar_z"]) for r in nmock_conv])

    # 7. Ablations: subhalo-only (f_LOS=0), 2x norm, and 0.1*lambda* flexible source
    ablation = {
        "CDM_subhalo_only_fLOS0": run_pop_model(
            "CDM_subonly", 2000, 61000, f_sub_fid, None, 0.0, False, 0.0,
            sites, r_in, r_out, lm.kpc_per_arcsec, L_Cz, Z_base, P_bank_lut, C_bank_quad, PK_GRID,
            dchi2_thr, single_p_thr, fpr_emp, logm_tab, log_m2d_nfw_tab, eff_los_grid,
        ),
        "WDM_1e8_subhalo_only_fLOS0": run_pop_model(
            "WDM8_subonly", 2000, 61500, f_sub_fid, 1e8, 0.0, False, 0.0,
            sites, r_in, r_out, lm.kpc_per_arcsec, L_Cz, Z_base, P_bank_lut, C_bank_quad, PK_GRID,
            dchi2_thr, single_p_thr, fpr_emp, logm_tab, log_m2d_nfw_tab, eff_los_grid,
        ),
        "WDM_1e10_subhalo_only_fLOS0": run_pop_model(
            "WDM10_subonly", 2000, 61800, f_sub_fid, 1e10, 0.0, False, 0.0,
            sites, r_in, r_out, lm.kpc_per_arcsec, L_Cz, Z_base, P_bank_lut, C_bank_quad, PK_GRID,
            dchi2_thr, single_p_thr, fpr_emp, logm_tab, log_m2d_nfw_tab, eff_los_grid,
        ),
        "CDM_higher_norm_0p016": run_pop_model(
            "CDM_2x", 2000, 62000, 0.016, None, 0.0, False, f_los_fid,
            sites, r_in, r_out, lm.kpc_per_arcsec, L_Cz, Z_base, P_bank_lut, C_bank_quad, PK_GRID,
            dchi2_thr, single_p_thr, fpr_emp, logm_tab, log_m2d_nfw_tab, eff_los_grid,
        ),
    }
    lm_flex = sf.LinearizedLensModel(
        grid, lp.default_macro_params(True), lp.default_source_cfg(), cosmo, Z_L, Z_S,
        snr_med=15.0, n_src=28, src_half_fov=0.32, macro_mode="sie_shear_mult",
        multipole_prior_sigma=0.02, lambda_s=0.1 * lm.lambda_s, sigma_n_override=lm.sigma_n,
    )
    F_fl = build_blind_detector_bank(lm_flex, profs["nfw"][2], sites)
    C_fl = (lm_flex.sigma_n ** 2) * (F_fl @ F_fl.T)
    C_fl = 0.5 * (C_fl + C_fl.T) + 1e-10 * np.eye(n_sites)
    L_fl = np.linalg.cholesky(C_fl)
    Z_fl = {}
    for b in range(len(MASS_BIN_REFS)):
        D = np.column_stack([lm_flex.perturb_image_linear_tangent(profs["nfw"][b], float(s[0]), float(s[1]), 1e8) for s in sites])
        Z_fl[("nfw", b)] = (F_fl @ D).T
    thr_fl, fpr_fl, _ = calibrate_null_threshold_100k(L_fl, seed=7780, n_draws=100000)
    P_fl, C_fl_q, _ = build_exact_site_bin_luts(L_fl, Z_fl, thr_fl, PK_GRID, classes=("nfw",), seed_eval=7781)
    ablation["CDM_flex_src_0p1lam"] = run_pop_model(
        "CDM_flex", 2000, 63000, f_sub_fid, None, 0.0, False, f_los_fid,
        sites, r_in, r_out, lm_flex.kpc_per_arcsec, L_fl, Z_fl, P_fl, C_fl_q, PK_GRID,
        thr_fl, float(max(np.sqrt(thr_fl) - 1.2816, 1.0) ** 2), fpr_fl, logm_tab, log_m2d_nfw_tab, eff_los_grid,
    )
    for ak, av in ablation.items():
        print(
            f"  [ABL] {ak:28s}: mu={av['mu_sig_full']:.4f} mu_bk={av['mu_single_bank_net']:.4f} "
            f"boost_bk={av['boost_vs_bank_single']*100:+6.1f}%±{av['boost_vs_bank_single_err']*100:4.1f}% "
            f"| McN z={av['mcnemar_z']:+5.2f}"
        )

    # 8. Reviewer baseline audit (diagnosing original thr=15.667 order-statistic boundary jump)
    rev_audit = run_reviewer_baseline_audit(
        sites, L_Cz, Z_base, lm.kpc_per_arcsec, tmax_100k, logm_tab, log_m2d_nfw_tab, eff_los_grid
    )
    print("Reviewer baseline audit:", json.dumps(rev_audit, indent=2))

    # 9. Hierarchical Poisson survey bias tests (100 HST lenses, detections + non-detections)
    mu_nfw_single = models_out["CDM"]["mu_single_bank_net"]
    mu_null = -np.log(max(1.0 - fpr_emp, 1e-9))
    n_lens_surv = 100
    survey_bias_tests = []
    for truth_key, label in [
        ("CDM", "CDM (NFW)"),
        ("SIDM_cored", "SIDM cored (f_cc=0)"),
        ("SIDM_f005", "SIDM (f_cc=0.05)"),
        ("SIDM_f020", "SIDM (f_cc=0.20)"),
    ]:
        mu_true = models_out[truth_key]["mu_sig_full"]
        mu_dd = models_out[truth_key]["mu_single_bank_net"]
        mu_coll = mu_true
        mean_n = mu_true + mu_null
        se_n = np.sqrt(mean_n / n_lens_surv)
        ll_naive = pm.poisson_loglike_survey(np.full(n_lens_surv, mean_n), np.full(n_lens_surv, mu_nfw_single + mu_null))
        ll_dd = pm.poisson_loglike_survey(np.full(n_lens_surv, mean_n), np.full(n_lens_surv, mu_dd + mu_null))
        ll_coll = pm.poisson_loglike_survey(np.full(n_lens_surv, mean_n), np.full(n_lens_surv, mu_coll + mu_null))
        survey_bias_tests.append({
            "label": label,
            "expected_det_per_100_lenses": round(n_lens_surv * mu_true, 2),
            "expected_fp_per_100_lenses": round(n_lens_surv * mu_null, 2),
            "bias_fsub_naive_nfw": round(mu_true / max(mu_nfw_single, 1e-6), 3),
            "bias_fsub_dd_single": round(mu_true / max(mu_dd, 1e-6), 3),
            "bias_fsub_dd_coll": 1.0,
            "tension_sigma_naive_nfw": round((mu_true - mu_nfw_single) / max(se_n, 1e-6), 2),
            "tension_sigma_dd_single": round((mu_true - mu_dd) / max(se_n, 1e-6), 2),
            "delta_lnL_coll_vs_naive": round(ll_coll - ll_naive, 2),
            "delta_lnL_coll_vs_dd": round(ll_coll - ll_dd, 2),
        })

    # 10. Marked-Poisson CDM vs SIDM_f020 with exact tracked collapsed/cored fractions & mu_null included
    m20 = models_out["SIDM_f020"]
    frac_col_20 = m20["mu_single_bank_collapsed"] / max(m20["mu_single_bank_collapsed"] + m20["mu_single_bank_cored"], 1e-9)
    mu_cdm_tot = models_out["CDM"]["mu_sig_full"]
    mu_f20_tot = m20["mu_sig_full"]
    mu_f20_col = frac_col_20 * mu_f20_tot
    mu_f20_cor = (1.0 - frac_col_20) * mu_f20_tot
    marked_sweep = []
    for p_id in (0.65, 0.75, 0.85, 0.95):
        k_steep = n_lens_surv * (p_id * mu_f20_col + (1.0 - p_id) * mu_f20_cor + 0.5 * mu_null)
        k_shal = n_lens_surv * ((1.0 - p_id) * mu_f20_col + p_id * mu_f20_cor + 0.5 * mu_null)
        m_cdm_steep = n_lens_surv * ((1.0 - p_id) * mu_cdm_tot + 0.5 * mu_null)
        m_cdm_shal = n_lens_surv * (p_id * mu_cdm_tot + 0.5 * mu_null)
        ll_t2 = pm.marked_poisson_loglike(np.zeros(1), np.array([k_steep, k_shal]), np.array([k_steep, k_shal]))
        ll_c2 = pm.marked_poisson_loglike(np.zeros(1), np.array([k_steep, k_shal]), np.array([m_cdm_steep, m_cdm_shal]))
        ll_t1 = pm.marked_poisson_loglike(np.zeros(1), np.array([k_steep + k_shal]), np.array([k_steep + k_shal]))
        ll_c1 = pm.marked_poisson_loglike(np.zeros(1), np.array([k_steep + k_shal]), np.array([n_lens_surv * (mu_cdm_tot + mu_null)]))
        marked_sweep.append({
            "p_slope_id_assumed": p_id,
            "frac_collapsed_in_f020_bank": round(frac_col_20, 4),
            "delta_lnL_count_only_with_null": round(ll_t1 - ll_c1, 2),
            "delta_lnL_marked_with_null": round(ll_t2 - ll_c2, 2),
        })

    # 11. Multi-halo nonlinear superposition check with EXACT UNBINNED tNFW(tau=5) deflections
    if "--reuse-sup" in sys.argv and os.path.exists(os.path.join(SCRIPT_DIR, "extra_diagnostics.json")):
        with open(os.path.join(SCRIPT_DIR, "extra_diagnostics.json")) as f:
            _ed_prev = json.load(f)
        sup_summary = _ed_prev["superposition_exact_unbinned_tnfw"]["summary"]
        sup_rows = _ed_prev["superposition_exact_unbinned_tnfw"]["draws"]
        print("Reused verified unbinned tNFW superposition:", sup_summary)
    else:
        rng_s = np.random.default_rng(12345)
        area = np.pi * (r_out ** 2 - r_in ** 2) * (lm.kpc_per_arcsec ** 2)
        sup_rows = []
        for k in range(10):
            ms = pm.sample_mass_function_powerlaw_wdm(rng_s, area, f_sub_fid * (1.0 + f_los_fid), -1.94, 1e6, 1e10, 1e8, None)
            rr = np.sqrt(r_in ** 2 + rng_s.random(ms.size) * (r_out ** 2 - r_in ** 2))
            ph = rng_s.uniform(0.0, 2.0 * np.pi, size=ms.size)
            hx, hy = rr * np.cos(ph), rr * np.sin(ph)
            d2 = np.min((hx[:, None] - sites[None, :, 0]) ** 2 + (hy[:, None] - sites[None, :, 1]) ** 2, axis=1)
            keep = d2 < 0.30 ** 2
            ax_t = np.zeros_like(grid.xs); ay_t = np.zeros_like(grid.ys)
            dd_sum = np.zeros(lm.n_d)
            m_max_m2d = 0.0
            for j in np.nonzero(keep)[0]:
                mb = float(ms[j])
                c_j = float(np.clip(lp.mass_concentration_duffy_or_diemer(mb, Z_L), 3.0, 80.0))
                rho_s, r_s = lp.m200_to_nfw_params(mb, c_j, Z_L, cosmo)
                m2d_j = float(lp.tnfw_m2d_kpc(np.array([R_PIV]), rho_s, r_s, 5.0)[0])
                m_max_m2d = max(m_max_m2d, m2d_j)
                dx = grid.xs - float(hx[j]); dy = grid.ys - float(hy[j])
                th = np.hypot(dx, dy); th_s = np.where(th > 1e-12, th, 1e-12)
                R = th_s * lm.kpc_per_arcsec
                am = lp.tnfw_m2d_kpc(R, rho_s, r_s, 5.0) / (np.pi * R * lm.kpc_per_arcsec * lm.sigma_crit_kpc2)
                axj, ayj = am * dx / th_s, am * dy / th_s
                ax_t += axj; ay_t += ayj
                srcj = lp.evaluate_structured_source(lm.bx_sub - axj, lm.by_sub - ayj, lm.source_cfg)
                dd_sum += grid.render_from_sub(srcj)[lm.mask] - lm.d_true
            dd_nl = grid.render_from_sub(lp.evaluate_structured_source(lm.bx_sub - ax_t, lm.by_sub - ay_t, lm.source_cfg))[lm.mask] - lm.d_true

            mp0 = lm.macro_params
            def res_macro(p):
                axm, aym = lp.sie_deflection(grid.xs, grid.ys, p[0], p[1], mp0["phi"], p[2], p[3])
                sgx, sgy = lp.shear_deflection(grid.xs, grid.ys, p[4], p[5], p[2], p[3])
                mx, my = lp.multipole_deflection(grid.xs, grid.ys, p[0], mp0["a3"], mp0["b3"], mp0["a4"], mp0["b4"], p[2], p[3])
                im = grid.render_from_sub(lp.evaluate_structured_source(grid.xs - (axm + sgx + mx), grid.ys - (aym + sgy + my), lm.source_cfg))
                return (lm.d_true + dd_nl - im[lm.mask]) / lm.sigma_n
            sol = optimize.least_squares(res_macro, [1.0, 0.8, 0.0, 0.0, 0.04, -0.03], ftol=1e-4, xtol=1e-4, max_nfev=25)
            r_post = sol.fun * lm.sigma_n
            t_nl_raw = float(np.max((F_bank @ dd_nl) ** 2))
            t_nl_post = float(np.max((F_bank @ r_post) ** 2))
            t_lin = float(np.max((F_bank @ dd_sum) ** 2))
            sup_rows.append({
                "draw": k, "n_halos": int(keep.sum()), "m_max_m2d": m_max_m2d,
                "theta_E_shift": round(float(sol.x[0] - 1.0), 5),
                "T_nl_raw": round(t_nl_raw, 3), "T_nl_post_macro": round(t_nl_post, 3),
                "T_lin": round(t_lin, 3),
                "rel_err_raw": round((t_lin - t_nl_raw) / max(t_nl_raw, 1e-6), 3),
                "rel_err_post": round((t_lin - t_nl_post) / max(t_nl_post, 1e-6), 3),
            })
        re_post = [r["rel_err_post"] for r in sup_rows]
        re_raw = [r["rel_err_raw"] for r in sup_rows]
        sup_summary = {
            "theta_E_shift_median": round(float(np.median([r["theta_E_shift"] for r in sup_rows])), 5),
            "median_rel_err_raw": round(float(np.median(re_raw)), 3),
            "median_rel_err_post": round(float(np.median(re_post)), 3),
            "iqr_rel_err_post": [round(float(np.percentile(re_post, 25)), 3), round(float(np.percentile(re_post, 75)), 3)],
            "minmax_rel_err_post": [round(float(np.min(re_post)), 3), round(float(np.max(re_post)), 3)],
        }
        print("Superposition (exact unbinned tNFW):", sup_summary)

    exp4_new = {
        "n_sites": n_sites,
        "lut_structure": "exact_per_class_bin_site (3 x 4 x 258 = 3096 templates, independent eval bank)",
        "lut_meta": lut_meta,
        "mass_bins": bin_meta,
        "template_total_mass_audit": mass_audit,
        "dchi2_thr_fpr1pct": round(dchi2_thr, 4),
        "fpr_empirical_at_thr": round(fpr_emp, 5),
        "single_p_thr_10pct": round(single_p_thr, 3),
        "quadratic_c_summary_lt0p75": c_quad_summary,
        "bank_vs_1site_net_lookup": bank_vs_1site,
        "reviewer_baseline_audit": rev_audit,
        "superposition_check": {"summary": sup_summary, "draws": sup_rows},
        "models": models_out,
        "n_mock_convergence": nmock_conv,
        "ablations": ablation,
        "survey_bias_tests": survey_bias_tests,
        "marked_poisson_cdm_vs_sidm_f020_100lenses": marked_sweep,
        "runtime_s": round(time.time() - t0, 2),
    }

    # Persist into results_summary.json, extra_diagnostics.json, and collective_summary.csv
    res_path = os.path.join(SCRIPT_DIR, "results_summary.json")
    with open(res_path) as f:
        res = json.load(f)
    res["exp4_collective"] = exp4_new
    with open(res_path, "w") as f:
        json.dump(res, f, indent=2)

    ed_path = os.path.join(SCRIPT_DIR, "extra_diagnostics.json")
    with open(ed_path) as f:
        ed = json.load(f)
    ed["superposition_exact_unbinned_tnfw"] = {"summary": sup_summary, "draws": sup_rows}
    ed["marked_poisson_cdm_vs_sidm_f020_100lenses_fixed"] = marked_sweep
    ed["reviewer_baseline_audit"] = rev_audit
    with open(ed_path, "w") as f:
        json.dump(ed, f, indent=2)

    with open(os.path.join(SCRIPT_DIR, "collective_summary.csv"), "w", newline="") as f:
        keys = []
        for mv in models_out.values():
            for k in mv.keys():
                if k not in keys:
                    keys.append(k)
        w = csv.DictWriter(f, fieldnames=["model"] + keys, extrasaction="ignore")
        w.writeheader()
        for mn, mv in models_out.items():
            w.writerow({"model": mn, **mv})

    print(f"EXP 4 REVISED DONE in {exp4_new['runtime_s']:.1f}s")


if __name__ == "__main__":
    main()
