#!/usr/bin/env python3
"""
Sightline-resolved Einstein-radius addendum for PC-004941.

Replaces the binary midpoint x=0.5 compact-vs-wide switch in solve_pc004941.py and
branch_b_and_checks.py with the exact sightline-integrated compact fraction f_comp(x)
and masked wide-cluster N_eff_W along the MW+LMC, MW+SMC, MW+M31, and cosmological
(D_S = 2 Gpc) sightlines:

    f_PBH * [ f_sm / f_sm_surv + f_cl * S_tot * ( f_comp / f_C(M_lens)
              + N_eff_W(M_lens, R_cl) / (N_exp_tot * f_sm_surv) ) ] <= 1

Also checks optical-depth weighting vs event-rate weighting, grid convergence,
paired Branch B under sightline resolution (including continuous evaporation),
exact GW-capture timescale (Peters 1964 / Mouri & Taniguchi 2002 Eq. 5), and
collective CMB Bondi radius R_Bondi / R_cl at z=600.

Runs on 1 CPU core (<500 MB RAM).
"""
import csv
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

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
    OMEGA_EROS2_DEG2,
    OMEGA_HSC_DEG2,
    OMEGA_OGLE_20YR_DEG2,
    OMEGA_OGLE_HC_LMC_DEG2,
    OMEGA_OGLE_HC_SMC_DEG2,
    RHO_C0_PC3,
    R_S_PER_MSUN_PC,
    T0_YR,
    YR_PER_PC_KMS,
    ConstraintCurves,
    DisruptionEngine,
    ModelConfig,
    N_S_OGLE_HC_LMC,
    DT_OGLE_HC_LMC,
    N_S_OGLE_HC_SMC,
    DT_OGLE_HC_SMC,
    WideClusterLensing,
    W_mu_firas,
    W_y_firas,
    beta_target,
    circle_overlap_frac,
    einstein_radius_pc,
    k_from_m_pbh_mpc,
)


# -----------------------------------------------------------------------------
# Sightline-Resolved Survey Components & Masked Wide N_eff
# -----------------------------------------------------------------------------
def it_min_re1(items):
    return min(float(np.min(it["RE_1msun_pc"][it["pos"]])) for it in items if len(it["pos"]) > 0)


class SightlineLensing:
    """Computes exact sightline-integrated compact fraction and masked wide N_eff."""

    def __init__(self, wide: WideClusterLensing, weight_mode: str = "rate"):
        assert weight_mode in ("rate", "tau")
        self.wide = wide
        self.weight_mode = weight_mode
        self._neff_cache: Dict[Tuple, float] = {}

        w_L = N_S_OGLE_HC_LMC * DT_OGLE_HC_LMC
        w_S = N_S_OGLE_HC_SMC * DT_OGLE_HC_SMC
        self.surveys = {
            "ohc": [
                (wide.DL_lmc, wide.r_mw_l_b, 49.59, OMEGA_OGLE_HC_LMC_DEG2, w_L, 215.2 / math.sqrt(2)),
                (wide.DL_lmc, wide.r_lmc_b,  49.59, OMEGA_OGLE_HC_LMC_DEG2, w_L, 60.0),
                (wide.DL_smc, wide.r_mw_s_b, 62.00, OMEGA_OGLE_HC_SMC_DEG2, w_S, 215.2 / math.sqrt(2)),
            ],
            "o20": [
                (wide.DL_lmc, wide.r_mw_l_b, 49.59, OMEGA_OGLE_20YR_DEG2, 1.0, 215.2 / math.sqrt(2)),
                (wide.DL_lmc, wide.r_lmc_b,  49.59, OMEGA_OGLE_20YR_DEG2, 1.0, 60.0),
            ],
            "ero": [
                (wide.DL_lmc, wide.r_mw_l_b, 49.59, OMEGA_EROS2_DEG2, 1.0, 215.2 / math.sqrt(2)),
                (wide.DL_lmc, wide.r_lmc_b,  49.59, OMEGA_EROS2_DEG2, 1.0, 60.0),
            ],
            "hsc": [
                (wide.DL_m31, wide.r_mw_m31, M31_D_KPC, OMEGA_HSC_DEG2, 1.0, 220.0 / math.sqrt(2)),
                (wide.DL_m31, wide.r_m31_h,  M31_D_KPC, OMEGA_HSC_DEG2, 1.0, 180.0 / math.sqrt(2)),
            ],
        }
        # Precompute node weights, normalized rate/tau weights, unit R_E(x) [pc at 1 M_sun], and apertures
        self.meta = {}
        for name, comps in self.surveys.items():
            items = []
            tot_rate_norm = 0.0
            tot_w = 0.0
            for DL, rho, D_src, om_deg2, w_c, sig_v in comps:
                x = np.clip(DL / D_src, 0.0, 1.0)
                dDL = np.gradient(DL)
                RE_u_kpc = np.sqrt(x * (1.0 - x) * D_src)
                RE_1msun_pc = einstein_radius_pc(1.0, D_src) * 2.0 * np.sqrt(x * (1.0 - x))
                rate_w = w_c * rho * RE_u_kpc * sig_v * dDL
                tau_w = w_c * rho * x * (1.0 - x) * D_src * dDL
                tot_rate_norm += w_c * float(np.trapezoid(rho * RE_u_kpc * sig_v, DL))
                tot_w += float(np.sum(rate_w if weight_mode == "rate" else tau_w))
                theta_f = math.sqrt(om_deg2 * (math.pi / 180.0)**2 / math.pi)
                Rf_pc = DL * 1e3 * theta_f
                dDL_pc = np.gradient(DL * 1e3)
                items.append({
                    "DL": DL, "rho": rho, "D_src": D_src, "w_c": w_c, "sig_v": sig_v,
                    "RE_u_kpc": RE_u_kpc, "RE_1msun_pc": RE_1msun_pc,
                    "rate_w": rate_w, "tau_w": tau_w, "Rf_pc": Rf_pc, "dDL_pc": dDL_pc,
                    "pos": np.where(rho > 0)[0],
                })
            for it in items:
                it["w_norm"] = (it["rate_w"] if weight_mode == "rate" else it["tau_w"]) / tot_w
                it["rate_w_norm"] = it["rate_w"] / float(sum(np.sum(z["rate_w"]) for z in items))
                it["tau_w_norm"] = it["tau_w"] / float(sum(np.sum(z["tau_w"]) for z in items))
            self.meta[name] = (items, tot_rate_norm)

        # Cosmological sightline (D_S = 2 Gpc, uniform comoving x in (0,1), tau weight x(1-x))
        x_cos = np.linspace(0.0025, 0.9975, 200)
        w_cos = x_cos * (1.0 - x_cos)
        self.cos_w = w_cos / np.sum(w_cos)
        self.cos_re1 = einstein_radius_pc(1.0, 2.0e6) * 2.0 * np.sqrt(x_cos * (1.0 - x_cos))

    def compact_fracs(self, name: str, M_eff: np.ndarray, R_cl: np.ndarray,
                      re_factor: float = 1.0) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Returns (f_comp_used, f_comp_rate, f_comp_tau) for vectorized (M_eff, R_cl)."""
        items, _ = self.meta[name]
        ratio_thr = R_cl / (np.sqrt(np.maximum(M_eff, 1e-30)) * re_factor)
        fc_rate = np.zeros(len(M_eff), dtype=float)
        fc_tau = np.zeros(len(M_eff), dtype=float)
        for it in items:
            pos = it["pos"]
            re1 = it["RE_1msun_pc"][pos]  # (P,)
            comp = ratio_thr[:, None] < re1[None, :]
            fc_rate += comp @ it["rate_w_norm"][pos]
            fc_tau += comp @ it["tau_w_norm"][pos]
        fc_used = fc_rate if self.weight_mode == "rate" else fc_tau
        return fc_used, fc_rate, fc_tau

    def compact_frac_cosmo(self, M_eff: np.ndarray, R_cl: np.ndarray,
                           re_factor: float = 1.0) -> np.ndarray:
        ratio_thr = R_cl / (np.sqrt(np.maximum(M_eff, 1e-30)) * re_factor)
        comp = ratio_thr[:, None] < self.cos_re1[None, :]
        return comp @ self.cos_w

    def wide_neff_ratio_masked(self, name: str, M_lens: np.ndarray, R_cl: np.ndarray,
                               M_eff_re: np.ndarray, f_sm_95: float,
                               re_factor: float = 1.0, wide_only_override: bool = False) -> np.ndarray:
        """
        Exact N_eff_W / N_exp_tot evaluated ONLY over sightline nodes k where
        R_cl >= R_E(M_eff_re, x_k) * re_factor.
        Alpha normalization stays over ALL sightline nodes so N_eff_W/N_exp_tot -> 1 - f_comp_rate
        in the small-M_cl wide limit!
        """
        n_pts = len(M_lens)
        out = np.zeros(n_pts, dtype=float)
        if not np.isfinite(f_sm_95) or f_sm_95 <= 0:
            return out
        N_exp_tot = 3.0 / f_sm_95
        nexp_key = round(math.log10(max(N_exp_tot, 1e-12)), 6)
        ratio_thr = np.zeros(n_pts) if wide_only_override else R_cl / (np.sqrt(np.maximum(M_eff_re, 1e-30)) * re_factor)

        items, tot_rate_norm = self.meta[name]
        min_re1 = it_min_re1(items)

        # Precompute exact discrete mask keys and filter candidates BEFORE wide N_eff!
        todo = []
        mask_map = {}
        for i in range(n_pts):
            if wide_only_override:
                mk_tuple = ("ALL",)
                wide_w_sum = 1.0
            else:
                thr = float(ratio_thr[i])
                # Skip completely compact points immediately (zero wide nodes!)
                if thr < min_re1:
                    out[i] = 0.0
                    continue
                bits = []
                wsum = 0.0
                for it in items:
                    pos = it["pos"]
                    m_b = thr >= it["RE_1msun_pc"][pos]
                    if np.any(m_b):
                        bits.append(m_b.tobytes())
                        wsum += float(np.sum(it["rate_w_norm"][pos[m_b]]))
                    else:
                        bits.append(b"")
                if wsum <= 0.0:
                    out[i] = 0.0
                    continue
                mk_tuple = tuple(bits)
                wide_w_sum = wsum
            rk = -99.0 if R_cl[i] < 0.1 else round(math.log10(max(float(R_cl[i]), 1e-30)), 3)
            key = (self.weight_mode, name, nexp_key, round(math.log10(max(float(M_lens[i]), 1e-30)), 3), rk, mk_tuple)
            if key in self._neff_cache:
                out[i] = self._neff_cache[key]
            else:
                if mk_tuple not in mask_map:
                    mask_map[mk_tuple] = (wide_w_sum, None if wide_only_override else [thr >= it["RE_1msun_pc"][it["pos"]] for it in items])
                todo.append((i, key))
        if not todo:
            return out

        alpha = N_exp_tot / tot_rate_norm

        # Precompute y_pm and max y_pm for big-cluster threshold
        y_list = []
        y_max_global = 0.0
        for it in items:
            Af = np.pi * it["Rf_pc"]**2
            y_pm = (alpha * it["w_c"] * it["RE_u_kpc"] * it["sig_v"] / 1e3) / Af
            y_list.append(y_pm)
            if len(it["pos"]) > 0:
                y_max_global = max(y_max_global, float(np.max(y_pm[it["pos"]])))

        # Group by (rk, mk_tuple) so Rc_eff and exact wide mask are identical within each group!
        groups: Dict[Tuple[float, Tuple], List[int]] = {}
        for idx_pos, (i, key) in enumerate(todo):
            groups.setdefault((key[4], key[5]), []).append(idx_pos)

        todo_res = np.zeros(len(todo), dtype=float)
        for (rk, mk_tuple), idx_list in groups.items():
            idxs = np.array([todo[p][0] for p in idx_list], dtype=int)
            Mc = M_lens[idxs]
            Rc = 0.0 if rk == -99.0 else float(R_cl[idxs[0]])
            wide_w_sum, bool_masks = mask_map[mk_tuple]
            small_mask = (Mc * y_max_global) < 2e-3
            res_g = np.zeros(len(Mc), dtype=float)
            if np.any(small_mask):
                res_g[small_mask] = wide_w_sum
            big_idx = np.where(~small_mask)[0]
            if len(big_idx) > 0:
                Mc_b = Mc[big_idx]
                acc = np.zeros(len(Mc_b), dtype=float)
                for c_idx, (it, y_pm) in enumerate(zip(items, y_list)):
                    pos = it["pos"]
                    wk = pos if wide_only_override else pos[bool_masks[c_idx]]
                    for k in wk:
                        r1 = it["Rf_pc"][k]
                        yp = y_pm[k]
                        if yp <= 0:
                            continue
                        lam_base = Mc_b * yp
                        rho_k = it["rho"][k] * it["dDL_pc"][k]
                        if Rc < r1:
                            r_in = r1 - Rc
                            p_in = (1.0 - np.exp(-lam_base[:, None] * self.wide.v_ratio[None, :])) @ self.wide.w_v
                            area_int = np.pi * r_in**2 * p_in
                            if Rc > 0.0:
                                be = np.linspace(r1 - Rc, r1 + Rc, 10)
                                dbe = be[1] - be[0]
                                bm = 0.5 * (be[:-1] + be[1:])
                                eta = circle_overlap_frac(r1, Rc, bm)
                                p_ed = (1.0 - np.exp(-lam_base[:, None, None] * eta[None, :, None] * self.wide.v_ratio[None, None, :])) @ self.wide.w_v
                                area_int = area_int + np.sum(2.0 * np.pi * bm[None, :] * p_ed * dbe, axis=1)
                        else:
                            be = np.linspace(0.0, r1 + Rc, 12)
                            dbe = be[1] - be[0]
                            bm = 0.5 * (be[:-1] + be[1:])
                            eta = circle_overlap_frac(r1, Rc, bm)
                            p_ed = (1.0 - np.exp(-lam_base[:, None, None] * eta[None, :, None] * self.wide.v_ratio[None, None, :])) @ self.wide.w_v
                            area_int = np.sum(2.0 * np.pi * bm[None, :] * p_ed * dbe, axis=1)
                        acc += (rho_k / Mc_b) * area_int
                res_g[big_idx] = np.clip(acc / N_exp_tot, 0.0, wide_w_sum)
            for loc_i, p in enumerate(idx_list):
                todo_res[p] = res_g[loc_i]

        for p, (i, key) in enumerate(todo):
            out[i] = float(todo_res[p])
            self._neff_cache[key] = float(todo_res[p])
        return out

    def effective_cluster_rate_factor(self, name: str, M_lens: np.ndarray, R_cl: np.ndarray,
                                      M_eff_re: np.ndarray, f_sm_95: float,
                                      f_compact_arr: np.ndarray, re_factor: float = 1.0,
                                      wide_only_override: bool = False) -> Tuple[np.ndarray, np.ndarray]:
        """
        Returns (rate_per_f_cl_surv, f_comp_used) such that survey bound is:
            f_PBH * (f_sm_frac / f_sm_95 + f_cl_frac * rate_per_f_cl_surv) <= 1.
        """
        if wide_only_override:
            fc_u = np.zeros(len(M_lens), dtype=float)
            neff_w = self.wide_neff_ratio_masked(name, M_lens, R_cl, M_eff_re, f_sm_95, re_factor, True)
            rate_w = neff_w / f_sm_95 if np.isfinite(f_sm_95) else np.zeros(len(M_lens))
            return rate_w, fc_u
        fc_u, _, _ = self.compact_fracs(name, M_eff_re, R_cl, re_factor)
        rate_c = np.where(np.isfinite(f_compact_arr), fc_u / np.maximum(f_compact_arr, 1e-30), 0.0)
        neff_w = self.wide_neff_ratio_masked(name, M_lens, R_cl, M_eff_re, f_sm_95, re_factor, False)
        rate_w = neff_w / f_sm_95 if np.isfinite(f_sm_95) else np.zeros(len(M_lens))
        return rate_c + rate_w, fc_u


# -----------------------------------------------------------------------------
# Sightline-Resolved Branch A Optimizer
# -----------------------------------------------------------------------------
def build_grid_with_ridges(M_pbh: float, cfg: ModelConfig, dyn: DisruptionEngine,
                           dlogM: float = 0.10, dlogR: float = 0.15) -> Tuple[np.ndarray, np.ndarray]:
    logM_lo = math.log10(max(3.0 * M_pbh, 1e-10))
    logM_hi = math.log10(cfg.lya_fM_max / max(1e-4, 1e-10))
    logM_hi = min(max(logM_hi, logM_lo + 0.5), 11.0)
    M_g = 10.0**np.arange(logM_lo, logM_hi + 0.5 * dlogM, dlogM)
    # Add exact Ly-alpha intersection M_cl points and key cluster masses
    extra_M = [cfg.lya_fM_max / f for f in (0.421, 0.263, 0.262, 0.10, 0.05, 0.02, 0.01) if 3.0 * M_pbh <= cfg.lya_fM_max / f <= 1e11]
    M_g = np.unique(np.concatenate([M_g, np.array(extra_M)]))

    R_g = 10.0**np.arange(-6.0, 2.5 + 0.5 * dlogR, dlogR)
    MM, RR = np.meshgrid(M_g, R_g, indexing="ij")
    M_list = [MM.ravel()]
    R_list = [RR.ravel()]

    # Exact analytical sightline-transition ridges across LMC & M31 Einstein radii
    for D_src in (LMC_D_KPC, M31_D_KPC):
        re_mid = einstein_radius_pc(M_g, D_src) * cfg.re_factor
        for frac in (0.05, 0.10, 0.20, 0.35, 0.50, 0.70, 0.85, 0.999, 1.001):
            M_list.append(M_g)
            R_list.append(re_mid * frac)
    # Exact evaporation boundary ridge R_ev(M_cl) (where t_ev = t_0) via log-bisection
    def ev_ridge(M_arr):
        lo = np.full(len(M_arr), -6.5)
        hi = np.full(len(M_arr), 2.5)
        for _ in range(28):
            mid = 0.5 * (lo + hi)
            tev = dyn.evaporation_time_yr(M_arr, 10.0**mid, M_pbh)
            lo = np.where(tev < T0_YR, mid, lo)
            hi = np.where(tev >= T0_YR, mid, hi)
        return 10.0**hi

    r_ev = ev_ridge(M_g)
    for mult in (1.001, 1.05, 1.2):
        M_list.append(M_g)
        R_list.append(r_ev * mult)

    M_all = np.concatenate(M_list)
    R_all = np.concatenate(R_list)
    # Filter physical bounds: outside 3 R_S of cluster and <= 300 pc
    ok = (R_all > 3.0 * R_S_PER_MSUN_PC * M_all) & (R_all <= 300.0)
    if cfg.rd_collapse_only:
        C_rd = 200.0
        r_max_rd = 0.05 * (M_all / C_rd)**(1.0 / 3.0)
        ok &= R_all <= r_max_rd * 1.0001
    return M_all[ok], R_all[ok]


def optimize_branch_a_sr(M_pbh: float, cfg: ModelConfig, curves: ConstraintCurves,
                         dyn: DisruptionEngine, sl: SightlineLensing,
                         dlogM: float = 0.10, dlogR: float = 0.15,
                         strict_wide_all: bool = False) -> Dict:
    f_sm_hsc = float(curves.f_hsc(M_pbh))
    f_sm_ohc = float(curves.f_ogle_hc(M_pbh))
    f_sm_o20 = float(curves.f_ogle20(M_pbh, cfg.ogle20_mode))
    f_sm_ero = float(curves.f_eros(M_pbh))
    f_sm_best = float(min(1.0, f_sm_hsc, f_sm_ohc, f_sm_o20, f_sm_ero))

    M_v, R_v = build_grid_with_ridges(M_pbh, cfg, dyn, dlogM, dlogR)
    if strict_wide_all:
        keep_w = R_v >= einstein_radius_pc(M_v, M31_D_KPC) * cfg.re_factor
        M_v, R_v = M_v[keep_w], R_v[keep_w]
    if len(M_v) == 0:
        return {"M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best, "W_max": 1.0,
                "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0, "S_tot_opt": 0.0,
                "f_comp_lmc": 0.0, "f_comp_m31": 0.0, "t_ev_over_t0": None, "binding": "no_grid"}

    S_ev_v = dyn.survival_evap(M_v, R_v, M_pbh)
    keep = S_ev_v > 1e-4
    M_v, R_v = M_v[keep], R_v[keep]
    if len(M_v) == 0:
        return {"M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best, "W_max": 1.0,
                "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0, "S_tot_opt": 0.0,
                "f_comp_lmc": 0.0, "f_comp_m31": 0.0, "t_ev_over_t0": None, "binding": "evaporation"}

    S_stat_los = dyn.mean_survival_lmc_static_parts(M_v, R_v, M_pbh)
    S_stat_avg = S_stat_los @ dyn.w_lmc
    keep = S_stat_avg > 1e-3
    M_v, R_v, S_stat_los, S_stat_avg = M_v[keep], R_v[keep], S_stat_los[keep], S_stat_avg[keep]
    if len(M_v) == 0:
        return {"M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best, "W_max": 1.0,
                "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0, "S_tot_opt": 0.0,
                "f_comp_lmc": 0.0, "f_comp_m31": 0.0, "t_ev_over_t0": None, "binding": "tidal_or_evap"}

    M_lens = M_v * S_stat_avg
    M_eff_re = M_lens if cfg.use_surv_mass_for_re else M_v

    # Fast exact optimistic pre-filter (assumes wide rate = 0!) before computing wide N_eff!
    fc_cos = np.zeros(len(M_v)) if strict_wide_all else sl.compact_frac_cosmo(M_eff_re, R_v, cfg.re_factor)
    rate_cos = np.zeros(len(M_v))
    if cfg.include_sne:
        rate_cos = np.maximum(rate_cos, fc_cos / np.maximum(curves.f_sne(M_lens), 1e-30))
    if cfg.include_vlbi:
        fv = curves.f_vlbi_milli(M_lens)
        rate_cos = np.maximum(rate_cos, np.where(np.isfinite(fv), fc_cos / np.maximum(fv, 1e-30), 0.0))

    f_ext = np.ones(len(M_v))
    if cfg.include_external_astro:
        ufd_m = R_v < 13.0
        wb_m = R_v < 10.0
        f_ext[ufd_m] = np.minimum(f_ext[ufd_m], curves.f_ufd(M_lens[ufd_m]))
        f_ext[wb_m] = np.minimum(f_ext[wb_m], curves.f_wb(M_lens[wb_m]))

    sr_ohc = (1.0 / f_sm_ohc) if np.isfinite(f_sm_ohc) else 0.0
    sr_o20 = (1.0 / f_sm_o20) if np.isfinite(f_sm_o20) else 0.0
    sr_ero = (1.0 / f_sm_ero) if np.isfinite(f_sm_ero) else 0.0
    sr_hsc = (1.0 / f_sm_hsc) if np.isfinite(f_sm_hsc) else 0.0

    # Optimistic upper bound on f_PBH (exact: drop wide rate, keep only compact, Ly-a, cosmo, ext, survival)
    fc_ohc = np.zeros(len(M_v)) if strict_wide_all else sl.compact_fracs("ohc", M_eff_re, R_v, cfg.re_factor)[0]
    fc_o20 = np.zeros(len(M_v)) if strict_wide_all else sl.compact_fracs("o20", M_eff_re, R_v, cfg.re_factor)[0]
    fc_hsc = np.zeros(len(M_v)) if strict_wide_all else sl.compact_fracs("hsc", M_eff_re, R_v, cfg.re_factor)[0]
    f_c_ohc = curves.f_ogle_hc(M_lens)
    f_c_o20 = curves.f_ogle20(M_lens, cfg.ogle20_mode)
    f_c_ero = curves.f_eros(M_lens)
    f_c_hsc = curves.f_hsc(M_lens)
    def opt_lim(f_c_arr, fc_u):
        lim = np.where((fc_u > 0) & np.isfinite(f_c_arr), f_c_arr / np.maximum(fc_u, 1e-30), np.inf)
        return (lim + f_sm_best) if cfg.allow_partial_fcl else lim
    f_lya_opt = (cfg.lya_fM_max / np.maximum(M_v, 1e-30)) + (f_sm_best if cfg.allow_partial_fcl else 0.0)
    f_cos_opt = np.where(rate_cos > 0, 1.0 / np.maximum(rate_cos, 1e-30), np.inf) + (f_sm_best if cfg.allow_partial_fcl else 0.0)
    f_ext_opt = np.where(f_ext < 1.0, f_ext, np.inf) + (f_sm_best if cfg.allow_partial_fcl else 0.0)
    f_surv_opt = f_sm_best / np.maximum(1.0 - S_stat_avg, 1e-12)
    pot = np.minimum.reduce([
        np.ones(len(M_v)), f_lya_opt, f_cos_opt, f_ext_opt, f_surv_opt,
        opt_lim(f_c_ohc, fc_ohc), opt_lim(f_c_o20, fc_o20), opt_lim(f_c_ero, fc_o20), opt_lim(f_c_hsc, fc_hsc),
    ])
    cand = pot > f_sm_best * 1.001
    if not np.any(cand):
        return {"M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best, "W_max": 1.0,
                "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0, "S_tot_opt": 0.0,
                "f_comp_lmc": 0.0, "f_comp_m31": 0.0, "f_comp_cos": 0.0,
                "t_ev_over_t0": None, "binding": "smooth_limit"}
    M_v, R_v, S_stat_los, S_stat_avg, M_lens, M_eff_re, fc_cos, rate_cos, f_ext = [
        x[cand] for x in (M_v, R_v, S_stat_los, S_stat_avg, M_lens, M_eff_re, fc_cos, rate_cos, f_ext)
    ]
    f_c_ohc, f_c_o20, f_c_ero, f_c_hsc = f_c_ohc[cand], f_c_o20[cand], f_c_ero[cand], f_c_hsc[cand]

    # Now compute exact sightline-integrated effective survey rate factors ONLY on candidates!
    rate_ohc, fc_ohc = sl.effective_cluster_rate_factor(
        "ohc", M_lens, R_v, M_eff_re, f_sm_ohc, f_c_ohc, cfg.re_factor, strict_wide_all)
    rate_o20, fc_o20 = sl.effective_cluster_rate_factor(
        "o20", M_lens, R_v, M_eff_re, f_sm_o20, f_c_o20, cfg.re_factor, strict_wide_all)
    rate_ero, fc_ero = sl.effective_cluster_rate_factor(
        "ero", M_lens, R_v, M_eff_re, f_sm_ero, f_c_ero, cfg.re_factor, strict_wide_all)
    rate_hsc, fc_hsc = sl.effective_cluster_rate_factor(
        "hsc", M_lens, R_v, M_eff_re, f_sm_hsc, f_c_hsc, cfg.re_factor, strict_wide_all)

    def eval_fmax_at_S(i: int, S_tot: float, f_cl: float) -> Tuple[float, str]:
        fsm = 1.0 - f_cl * S_tot
        fcl = f_cl * S_tot
        lims = [("DM_unity", 1.0)]
        lims.append(("Lya", cfg.lya_fM_max / max((1.0 - f_cl) * M_pbh + f_cl * M_v[i], 1e-30)))
        if fcl > 0:
            if rate_cos[i] > 0:
                lims.append(("cosmo_lens", 1.0 / (fcl * rate_cos[i])))
            if f_ext[i] < 1.0:
                lims.append(("ext_astro", f_ext[i] / fcl))
        for nm, sr, cr in (
            ("OGLE_HC", sr_ohc, rate_ohc[i]),
            ("OGLE_20yr", sr_o20, rate_o20[i]),
            ("EROS2", sr_ero, rate_ero[i]),
            ("HSC", sr_hsc, rate_hsc[i]),
        ):
            r = fsm * sr + fcl * cr
            if r > 0:
                lims.append((nm, 1.0 / r))
        name_min, val_min = min(lims, key=lambda kv: kv[1])
        return float(val_min), name_min

    best_f = f_sm_best
    best_rec = {
        "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best, "W_max": 1.0,
        "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0, "S_tot_opt": 0.0,
        "f_comp_lmc": 0.0, "f_comp_m31": 0.0, "f_comp_cos": 0.0,
        "t_ev_over_t0": None, "binding": "smooth_limit",
    }
    fcl_vals = [1.0, 0.99, 0.95, 0.9, 0.7, 0.5, 0.2] if cfg.allow_partial_fcl else [1.0]
    for i in range(len(M_v)):
        for f_cl in fcl_vals:
            f_up, _ = eval_fmax_at_S(i, float(S_stat_avg[i]), f_cl)
            if f_up <= best_f:
                continue
            def S_at_f(f_try: float) -> float:
                sc = dyn.survival_coll_los(M_v[i:i+1], R_v[i:i+1], f_try * f_cl)[0]
                return float((S_stat_los[i] * sc) @ dyn.w_lmc)
            f_hi = f_up
            S_hi = S_at_f(f_hi)
            fmax_hi, b_hi = eval_fmax_at_S(i, S_hi, f_cl)
            if fmax_hi >= f_hi - 1e-9:
                f_sol, S_sol, b_sol = f_hi, S_hi, b_hi
            else:
                lo, hi = 0.0, f_hi
                S_sol, b_sol = S_hi, b_hi
                for _ in range(24):
                    mid = 0.5 * (lo + hi)
                    Sm = S_at_f(mid)
                    fm, bm = eval_fmax_at_S(i, Sm, f_cl)
                    if fm >= mid:
                        lo = mid
                        S_sol, b_sol = Sm, bm
                    else:
                        hi = mid
                f_sol = lo
            if f_sol > best_f:
                best_f = f_sol
                tev_rat = float(dyn.evaporation_time_yr(np.array([M_v[i]]), np.array([R_v[i]]), M_pbh)[0] / T0_YR)
                best_rec = {
                    "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": float(f_sol),
                    "W_max": float(f_sol / f_sm_best), "M_cl_opt": float(M_v[i]),
                    "R_cl_opt_pc": float(R_v[i]), "f_cl_opt": float(f_cl),
                    "S_tot_opt": float(S_sol), "f_comp_lmc": float(fc_o20[i]),
                    "f_comp_m31": float(fc_hsc[i]), "f_comp_cos": float(fc_cos[i]),
                    "t_ev_over_t0": tev_rat, "binding": b_sol,
                }
    return best_rec


# -----------------------------------------------------------------------------
# Sightline-Resolved Exact Paired Branch B
# -----------------------------------------------------------------------------
def eval_branch_b_sr(M_pbh: float, curves: ConstraintCurves, dyn: DisruptionEngine,
                     sl: SightlineLensing, mu_max: float = 4.7e-5, y_max: float = 1.5e-5,
                     mode: str = "nonpert_tail", fNL_cap: float = np.inf,
                     evap_mode: str = "step", lya_fM_max: float = 860.0) -> Dict:
    f_sm_hsc = float(curves.f_hsc(M_pbh))
    f_sm_ohc = float(curves.f_ogle_hc(M_pbh))
    f_sm_o20 = float(curves.f_ogle20(M_pbh, "relC"))
    f_sm_ero = float(curves.f_eros(M_pbh))
    f_sm_best = float(min(1.0, f_sm_hsc, f_sm_ohc, f_sm_o20, f_sm_ero))
    sr_ohc = (1.0 / f_sm_ohc) if np.isfinite(f_sm_ohc) else 0.0
    sr_o20 = (1.0 / f_sm_o20) if np.isfinite(f_sm_o20) else 0.0
    sr_ero = (1.0 / f_sm_ero) if np.isfinite(f_sm_ero) else 0.0
    sr_hsc = (1.0 / f_sm_hsc) if np.isfinite(f_sm_hsc) else 0.0

    k_pbh = k_from_m_pbh_mpc(M_pbh)
    k_lo_grid = np.geomspace(1.0, min(0.5 * k_pbh, 3.0e6), 120)
    w_mu_arr = W_mu_firas(k_lo_grid)
    w_y_arr = W_y_firas(k_lo_grid)
    Al_max = np.minimum(
        np.where(w_mu_arr > 0, mu_max / np.maximum(w_mu_arr, 1e-300), np.inf),
        np.where(w_y_arr > 0, y_max / np.maximum(w_y_arr, 1e-300), np.inf),
    )
    As_min = 1e-3
    fNL_max_pert = np.sqrt(1.0 / (0.36 * As_min))
    fNL_max_arr = np.minimum(
        np.sqrt(1.0 / (0.36 * np.maximum(Al_max, 1e-300))),
        np.minimum(fNL_max_pert, fNL_cap),
    )
    if mode == "twoscale_linear":
        nu_grid = np.array([0.0])
        p_patch_grid = np.array([1.0])
    else:
        nu_grid = np.linspace(0.5, 4.5, 17)
        p_patch_grid = 0.5 * erfc(nu_grid / math.sqrt(2.0))
    K_mesh, N_mesh = np.meshgrid(k_lo_grid, nu_grid, indexing="ij")
    Al_mesh = Al_max[:, None] * np.ones_like(N_mesh)
    fNL_mesh = fNL_max_arr[:, None] * np.ones_like(N_mesh)
    p_patch_mesh = np.ones_like(K_mesh) * p_patch_grid[None, :]
    r_kpc_mesh = 1.0e3 / K_mesh

    # Fast 2-stage search: 30-point coarse scan + 12-point local refinement around top feasible f
    f_grid_coarse = np.geomspace(f_sm_best, 1.0, 32)
    C_rd = 200.0
    rec_best = {"M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best,
                "W_max": 1.0, "M_cl_opt": None, "R_cl_opt_pc": None, "f_comp_lmc": 0.0,
                "f_comp_m31": 0.0, "k_min_opt": None, "xi_opt": None, "S_tot_opt": 0.0,
                "evap_mode": evap_mode}

    def check_f(f_try: float) -> Optional[Dict]:
        if f_try <= f_sm_best * 1.001:
            return None
        bt = max(beta_target(M_pbh, f_try), 1e-300)
        nu_s = math.sqrt(max(2.0 * math.log(1.0 / bt), 1.0))
        M_bg = (4.0 * math.pi / 3.0) * r_kpc_mesh**3 * 30.0 * f_try
        if mode == "twoscale_linear":
            xi_eff = np.minimum(1.0, 4.0 * nu_s**4 * fNL_mesh**2 * Al_mesh)
        else:
            boost = 1.0 + 1.2 * fNL_mesh * N_mesh * np.sqrt(Al_mesh)
            log_enh = np.minimum(0.5 * nu_s**2 * (1.0 - 1.0 / boost**2), 50.0)
            enh = np.minimum(np.exp(log_enh), 1.0 / np.maximum(p_patch_mesh, 1e-300))
            xi_eff = np.maximum(enh - 1.0, 0.0)
        M_cl = M_bg * (1.0 + xi_eff)
        ok = (M_cl >= 3.0 * M_pbh) & (f_try * M_cl <= lya_fM_max)
        if not np.any(ok):
            return None
        mc_a, xi_a, km_a, nl_a, fnl_a, al_a = [x[ok].ravel() for x in (M_cl, xi_eff, K_mesh, N_mesh, fNL_mesh, Al_mesh)]
        dm_a = f_try * np.maximum(xi_a, 1e-6)
        rc_rd = 0.05 * np.maximum(dm_a, 1e-30)**(-4.0 / 3.0) * (mc_a / C_rd)**(1.0 / 3.0)
        z1_a = 3400.0 * dm_a / 1.686
        rho_v = 178.0 * 3.913e-8 * np.maximum(z1_a, 1e-30)**3
        rc_md = np.where(z1_a > 1.0, (3.0 * mc_a / (4.0 * math.pi * rho_v))**(1.0 / 3.0), np.inf)
        rc_a = np.where(dm_a > 1.0, rc_rd, rc_md)
        ok2 = np.isfinite(rc_a) & (rc_a > 3.0 * R_S_PER_MSUN_PC * mc_a) & (rc_a <= 300.0)
        if not np.any(ok2):
            return None
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a = [x[ok2] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a)]
        S_ev = dyn.survival_evap(mc_a, rc_a, M_pbh)
        ok3 = S_ev > 1e-4
        if not np.any(ok3):
            return None
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a = [x[ok3] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a)]
        S_tot = dyn.mean_survival_lmc(mc_a, rc_a, M_pbh, f_try)
        ok4 = ((1.0 - S_tot) * f_try) <= f_sm_best
        if not np.any(ok4):
            return None
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot = [x[ok4] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot)]
        fsm = 1.0 - S_tot
        fcl = S_tot
        Ml = mc_a * S_tot

        fc_cos = sl.compact_frac_cosmo(mc_a, rc_a)
        rate_cos = fc_cos / np.maximum(curves.f_sne(Ml), 1e-30)
        fv = curves.f_vlbi_milli(Ml)
        rate_cos = np.maximum(rate_cos, np.where(np.isfinite(fv), fc_cos / np.maximum(fv, 1e-30), 0.0))
        ok_cos = (f_try * fcl * rate_cos) <= 1.0
        if not np.any(ok_cos):
            return None
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, fsm, fcl, Ml = [
            x[ok_cos] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, fsm, fcl, Ml)
        ]

        _, fcr_lmc, _ = sl.compact_fracs("o20", mc_a, rc_a)
        _, fcr_hsc, _ = sl.compact_fracs("hsc", mc_a, rc_a)
        _, fcr_ohc, _ = sl.compact_fracs("ohc", mc_a, rc_a)
        def pre_ok(sr, fcr, fc_arr):
            rc_part = np.where(np.isfinite(fc_arr), fcr / np.maximum(fc_arr, 1e-30), 0.0)
            return f_try * (fsm * sr + fcl * rc_part) <= 1.0
        ok_pre = (pre_ok(sr_ohc, fcr_ohc, curves.f_ogle_hc(Ml))
                  & pre_ok(sr_o20, fcr_lmc, curves.f_ogle20(Ml, "relC"))
                  & pre_ok(sr_ero, fcr_lmc, curves.f_eros(Ml))
                  & pre_ok(sr_hsc, fcr_hsc, curves.f_hsc(Ml)))
        if not np.any(ok_pre):
            return None
        idx = np.where(ok_pre)[0]
        # Subsample duplicates in (logM, logR, log_fcr) to avoid calling wide_neff on 1000 identical points!
        seen = set()
        keep_idx = []
        for ii in idx:
            key_d = (round(math.log10(max(Ml[ii], 1e-30)), 2),
                     -99 if rc_a[ii] < 0.1 else round(math.log10(rc_a[ii]), 2),
                     round(fcr_lmc[ii], 2), round(fcr_hsc[ii], 2), round(fcr_ohc[ii], 2))
            if key_d not in seen:
                seen.add(key_d)
                keep_idx.append(ii)
        idx = np.array(keep_idx, dtype=int)
        mc_p, xi_p, rc_p, km_p, nl_p, fnl_p, al_p, S_p, fsm_p, fcl_p, Ml_p = [
            x[idx] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, fsm, fcl, Ml)
        ]
        # Evaluate wide_neff sequentially by survey so each survey filters out failing candidates!
        active = np.ones(len(idx), dtype=bool)
        r_ohc, fc_o_u = sl.effective_cluster_rate_factor("ohc", Ml_p, rc_p, mc_p, f_sm_ohc, curves.f_ogle_hc(Ml_p))
        active &= (f_try * (fsm_p * sr_ohc + fcl_p * r_ohc) <= 1.0)
        if not np.any(active):
            return None
        r_hsc = np.zeros(len(idx)); fc_h_u = np.zeros(len(idx))
        ia = np.where(active)[0]
        r_h, fh = sl.effective_cluster_rate_factor("hsc", Ml_p[ia], rc_p[ia], mc_p[ia], f_sm_hsc, curves.f_hsc(Ml_p[ia]))
        r_hsc[ia], fc_h_u[ia] = r_h, fh
        active[ia] &= (f_try * (fsm_p[ia] * sr_hsc + fcl_p[ia] * r_h) <= 1.0)
        if not np.any(active):
            return None
        fc_20_u = np.zeros(len(idx))
        ia = np.where(active)[0]
        r_20, f20 = sl.effective_cluster_rate_factor("o20", Ml_p[ia], rc_p[ia], mc_p[ia], f_sm_o20, curves.f_ogle20(Ml_p[ia], "relC"))
        fc_20_u[ia] = f20
        active[ia] &= (f_try * (fsm_p[ia] * sr_o20 + fcl_p[ia] * r_20) <= 1.0)
        if not np.any(active):
            return None
        ia = np.where(active)[0]
        r_ero, _ = sl.effective_cluster_rate_factor("ero", Ml_p[ia], rc_p[ia], mc_p[ia], f_sm_ero, curves.f_eros(Ml_p[ia]))
        active[ia] &= (f_try * (fsm_p[ia] * sr_ero + fcl_p[ia] * r_ero) <= 1.0)
        if not np.any(active):
            return None
        i = int(np.where(active)[0][0])
        return {
            "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": float(f_try),
            "W_max": float(f_try / f_sm_best), "M_cl_opt": float(mc_p[i]),
            "R_cl_opt_pc": float(rc_p[i]), "f_comp_lmc": float(fc_20_u[i]),
            "f_comp_m31": float(fc_h_u[i]), "k_min_opt": float(km_p[i]),
            "xi_opt": float(xi_p[i]), "nu_l_opt": float(nl_p[i]),
            "fNL_opt": float(fnl_p[i]), "Al_opt": float(al_p[i]),
            "S_tot_opt": float(S_p[i]), "evap_mode": evap_mode,
        }

    # Coarse scan descending; once a feasible f_k is found, refine [f_k, f_{k+1}] by 10-step bisection!
    hit_idx = None
    for idx_f in range(len(f_grid_coarse) - 1, -1, -1):
        r = check_f(float(f_grid_coarse[idx_f]))
        if r is not None:
            rec_best = r
            hit_idx = idx_f
            break
    if hit_idx is not None and hit_idx < len(f_grid_coarse) - 1:
        lo = float(f_grid_coarse[hit_idx])
        hi = float(f_grid_coarse[hit_idx + 1])
        for _ in range(9):
            mid = math.sqrt(lo * hi)
            r = check_f(mid)
            if r is not None:
                lo = mid
                rec_best = r
            else:
                hi = mid
    return rec_best


def gw_and_bondi(M_cl: float, R_cl_pc: float, M_pbh: float) -> dict:
    """Exact Peters (1964) / Mouri & Taniguchi (2002) GW-capture + z=600 CMB Bondi radius."""
    N_cl = M_cl / M_pbh
    v_c = math.sqrt(G_PC * M_cl / R_cl_pc)
    beta = v_c / C_KMS
    R_S = R_S_PER_MSUN_PC * M_pbh
    coeff = 2.0 * math.pi * (85.0 * math.pi / (24.0 * math.sqrt(2.0)))**(2.0 / 7.0)
    sig_cap = coeff * R_S**2 * beta**(-18.0 / 7.0)
    n_pbh = N_cl / ((4.0 * math.pi / 3.0) * R_cl_pc**3)
    t_gw_yr = 1.0 / max(n_pbh * sig_cap * v_c / YR_PER_PC_KMS, 1e-300)
    # Collective Bondi radius at z~600 (c_s ~ 4.4 km/s): R_B = G M_cl / c_s^2
    R_bondi_pc = G_PC * M_cl / (4.4**2)
    return {
        "M_cl": M_cl, "R_cl_pc": R_cl_pc, "M_pbh": M_pbh,
        "v_c_over_c": beta, "R_cl_over_RS_cluster": R_cl_pc / (R_S_PER_MSUN_PC * M_cl),
        "t_gw_over_t0": t_gw_yr / T0_YR,
        "R_Bondi_z600_pc": R_bondi_pc, "R_Bondi_over_R_cl": R_bondi_pc / R_cl_pc,
    }


def main():
    t0 = time.time()
    sec56_only = "--sec56" in sys.argv
    curves = ConstraintCurves(DATA_DIR)
    wide = WideClusterLensing(curves)
    sl_rate = SightlineLensing(wide, weight_mode="rate")
    sl_tau = SightlineLensing(wide, weight_mode="tau")

    dyn_step = DisruptionEngine(curves, ModelConfig(evap_mode="step"))
    dyn_lin = DisruptionEngine(curves, ModelConfig(evap_mode="spitzer_linear"))
    dyn_exp = DisruptionEngine(curves, ModelConfig(evap_mode="exp"))
    dyn_cc = DisruptionEngine(curves, ModelConfig(evap_mode="core_collapse"))

    masses_A = [1e-10, 3.162278e-10, 1e-9, 3.162278e-9, 1e-8, 1e-7, 2e-6, 1e-5, 1e-4, 1e-3, 5e-3, 1e-2, 0.25, 1.0, 30.0, 100.0]
    masses_B = [1e-10, 1e-9, 1e-8, 2e-6, 1e-4, 5e-3, 1.0]

    variants_A = [
        ("A_fid_step",     ModelConfig(evap_mode="step"), dyn_step, False),
        ("A_evap_linear",  ModelConfig(evap_mode="spitzer_linear"), dyn_lin, False),
        ("A_evap_exp",     ModelConfig(evap_mode="exp"), dyn_exp, False),
        ("A_core_collapse",ModelConfig(evap_mode="core_collapse"), dyn_cc, False),
        ("A_murgia60",     ModelConfig(lya_fM_max=60.0), dyn_step, False),
        ("A_ext_astro",    ModelConfig(include_external_astro=True), dyn_step, False),
        ("A_RD_collapse",  ModelConfig(rd_collapse_only=True), dyn_step, False),
        ("A_wide_ALL",     ModelConfig(), dyn_step, True),
    ]
    res_A: Dict[str, Dict[str, Dict]] = {}
    res_tau = {"A_fid_step_tau": {}, "A_evap_linear_tau": {}}
    wlmc_check = {}
    conv = {}
    if not sec56_only:
        print("=== 1. Sightline-resolved Branch A (event-rate weighted) ===")
        for vname, cfg, dyn, swa in variants_A:
            res_A[vname] = {}
            line = []
            for m in masses_A:
                r = optimize_branch_a_sr(m, cfg, curves, dyn, sl_rate, dlogM=0.10, dlogR=0.15, strict_wide_all=swa)
                res_A[vname][f"{m:.2e}"] = r
                line.append(f"{m:.0e}:{r['W_max']:.2f}")
            print(f"  {vname:16s} " + " ".join(line), flush=True)

        print("\n=== 2. Tau-weighted vs rate-weighted check (A_fid_step & A_evap_linear) ===")
        for m in masses_B:
            r1 = optimize_branch_a_sr(m, ModelConfig(evap_mode="step"), curves, dyn_step, sl_tau, dlogM=0.10, dlogR=0.15)
            r2 = optimize_branch_a_sr(m, ModelConfig(evap_mode="spitzer_linear"), curves, dyn_lin, sl_tau, dlogM=0.10, dlogR=0.15)
            res_tau["A_fid_step_tau"][f"{m:.2e}"] = r1
            res_tau["A_evap_linear_tau"][f"{m:.2e}"] = r2
            print(f"  M={m:.0e}: step rate={res_A['A_fid_step'][f'{m:.2e}']['W_max']:.2f} vs tau={r1['W_max']:.2f} | "
                  f"lin rate={res_A['A_evap_linear'][f'{m:.2e}']['W_max']:.2f} vs tau={r2['W_max']:.2f}", flush=True)

        print("\n=== 3. Sightline-resolved exact wide_LMC_compact_M31 check at 1e-10, 1e-9 ===")
        for m_cl, r_pc in [(1965.5, 8.510e-3), (1965.5, 2.158e-3), (1965.5, 4.25e-4),
                           (3275.3, 2.785e-3), (3275.3, 1.393e-3), (22443.0, 7.137e-3), (22443.0, 3.645e-3),
                           (0.0973, 5.988e-5)]:
            _, fr_l, ft_l = sl_rate.compact_fracs("o20", np.array([m_cl]), np.array([r_pc]))
            _, fr_m, ft_m = sl_rate.compact_fracs("hsc", np.array([m_cl]), np.array([r_pc]))
            wlmc_check[f"M{m_cl}_R{r_pc}"] = {
                "f_comp_lmc_rate": float(fr_l[0]), "f_comp_lmc_tau": float(ft_l[0]),
                "f_comp_m31_rate": float(fr_m[0]), "f_comp_m31_tau": float(ft_m[0]),
            }
            print(f"  M={m_cl:8.4g} R={r_pc:.3e} pc -> LMC(r/t)={fr_l[0]:.3f}/{ft_l[0]:.3f}, M31(r/t)={fr_m[0]:.3f}/{ft_m[0]:.3f}", flush=True)

        print("\n=== 4. Grid convergence check (A_fid_step, sightline-resolved) ===")
        for m in (1e-10, 1e-9, 2e-6, 1e-4):
            levels = []
            for dm, dr in ((0.20, 0.30), (0.10, 0.15), (0.05, 0.075)):
                r = optimize_branch_a_sr(m, ModelConfig(evap_mode="step"), curves, dyn_step, sl_rate, dlogM=dm, dlogR=dr)
                levels.append({"dlogM": dm, "dlogR": dr, "W_max": r["W_max"], "M_cl": r["M_cl_opt"], "R_cl_pc": r["R_cl_opt_pc"]})
            rel = abs(levels[-1]["W_max"] - levels[-2]["W_max"]) / levels[-2]["W_max"]
            conv[f"{m:.2e}"] = {"levels": levels, "rel_change_finest": rel}
            print(f"  M={m:.0e}: {[round(l['W_max'], 3) for l in levels]} (finest diff {rel*100:.3f}%)", flush=True)
    else:
        # Just compute full optimum details for headline masses (fast ~15s)
        print("=== Headline Branch A optimum details (sec56 mode) ===")
        for vname, cfg, dyn, swa in [("A_fid_step", ModelConfig(evap_mode="step"), dyn_step, False),
                                     ("A_evap_linear", ModelConfig(evap_mode="spitzer_linear"), dyn_lin, False)]:
            res_A[vname] = {}
            for m in masses_B:
                r = optimize_branch_a_sr(m, cfg, curves, dyn, sl_rate, dlogM=0.10, dlogR=0.15, strict_wide_all=swa)
                res_A[vname][f"{m:.2e}"] = r
                print(f"  {vname:14s} M={m:.0e} W={r['W_max']:.2f} Mcl={r['M_cl_opt']} Rcl={r['R_cl_opt_pc']} "
                      f"fcL={r['f_comp_lmc']:.3f} fcM={r['f_comp_m31']:.3f} fcl={r['f_cl_opt']} tev/t0={r['t_ev_over_t0']} bind={r['binding']}", flush=True)

    print("\n=== 5. Sightline-resolved exact paired Branch B ===")
    b_cfgs = [
        ("B_twoscale_linear_FIRAS", dict(mu_max=4.7e-5, mode="twoscale_linear", fNL_cap=np.inf, evap_mode="step")),
        ("B_nonpert_FIRAS_4p7e5",   dict(mu_max=4.7e-5, mode="nonpert_tail", fNL_cap=np.inf, evap_mode="step")),
        ("B_nonpert_FIRAS_evap_lin",dict(mu_max=4.7e-5, mode="nonpert_tail", fNL_cap=np.inf, evap_mode="linear")),
        ("B_nonpert_isocurv_fNL1",  dict(mu_max=4.7e-5, mode="nonpert_tail", fNL_cap=1.0, evap_mode="step")),
        ("B_nonpert_PIXIE_3e8",     dict(mu_max=3.0e-8, mode="nonpert_tail", fNL_cap=np.inf, evap_mode="step")),
        ("B_nonpert_Voyage_1p9e9",  dict(mu_max=1.9e-9, mode="nonpert_tail", fNL_cap=np.inf, evap_mode="step")),
    ]
    res_B: Dict[str, Dict[str, Dict]] = {}
    for bname, kw in b_cfgs:
        res_B[bname] = {}
        dyn_b = dyn_lin if kw["evap_mode"] == "linear" else dyn_step
        line = []
        for m in masses_B:
            r = eval_branch_b_sr(m, curves, dyn_b, sl_rate, **kw)
            res_B[bname][f"{m:.2e}"] = r
            line.append(f"{m:.0e}:{r['W_max']:.2f}")
        print(f"  {bname:25s} " + " ".join(line), flush=True)

    print("\n=== 6. Exact Peters (1964) GW-capture & z=600 CMB Bondi diagnostics ===")
    diag = []
    for label, vsrc, m in [
        ("A_fid_step", res_A["A_fid_step"], 1e-10),
        ("A_fid_step", res_A["A_fid_step"], 1e-9),
        ("A_fid_step", res_A["A_fid_step"], 1e-8),
        ("A_fid_step", res_A["A_fid_step"], 2e-6),
        ("A_fid_step", res_A["A_fid_step"], 1e-4),
        ("A_fid_step", res_A["A_fid_step"], 5e-3),
        ("A_evap_linear", res_A["A_evap_linear"], 2e-6),
        ("A_evap_linear", res_A["A_evap_linear"], 1e-4),
    ]:
        rec = vsrc[f"{m:.2e}"]
        if rec["M_cl_opt"] is not None:
            d = gw_and_bondi(rec["M_cl_opt"], rec["R_cl_opt_pc"], m)
            d["variant"] = label
            diag.append(d)
            print(f"  {label:14s} M={m:.0e} Mcl={d['M_cl']:.3e} Rcl={d['R_cl_pc']:.3e} pc | "
                  f"t_gw/t0={d['t_gw_over_t0']:.2e} | R_B/R_cl={d['R_Bondi_over_R_cl']:.1f}", flush=True)

    # Save JSON + compact CSV
    out = {
        "runtime_sec": time.time() - t0,
        "masses_A": masses_A,
        "masses_B": masses_B,
        "branch_A_rate_weighted": res_A,
        "branch_A_tau_weighted": res_tau,
        "sightline_geometry_audit": wlmc_check,
        "convergence_rate_weighted": conv,
        "branch_B_exact_paired_sr": res_B,
        "gw_and_bondi_diagnostics": diag,
    }
    out_path = HERE / ("sightline_resolved_sec56.json" if sec56_only else "sightline_resolved.json")
    out_path.write_text(json.dumps(out, indent=2))

    # Write flat CSV table only when full run finishes
    if not sec56_only:
        with open(HERE / "sightline_resolved.csv", "w", newline="") as f:
            w = csv.writer(f)
            cols = ["M_pbh_Msun", "f_smooth_best"] + [v[0] for v in variants_A] + [b[0] for b in b_cfgs]
            w.writerow(cols)
            for m in masses_A:
                mk = f"{m:.2e}"
                row = [f"{m:.6e}", f"{res_A['A_fid_step'][mk]['f_smooth_best']:.6e}"]
                for vname, _, _, _ in variants_A:
                    row.append(f"{res_A[vname][mk]['W_max']:.4f}")
                for bname, _ in b_cfgs:
                    row.append(f"{res_B[bname][mk]['W_max']:.4f}" if mk in res_B[bname] else "")
                w.writerow(row)

    print(f"\nDone in {time.time() - t0:.1f}s -> {out_path.name}")


if __name__ == "__main__":
    main()
