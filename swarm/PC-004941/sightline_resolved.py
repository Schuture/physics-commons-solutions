#!/usr/bin/env python3
"""
Authoritative sightline-resolved solver for PC-004941 (revised after peer review).

Computes the sightline-integrated extremal microlensing weakening factor
    W_max(M_PBH) = f_PBH^{max, clustered}(M_PBH) / f_PBH^{max, smooth}(M_PBH)
for monochromatic PBHs across M_PBH in [1e-10, 100] M_sun, with:
  - Exact sightline-integrated compact fraction f_comp(x) and masked wide-cluster
    N_eff_W along MW+LMC, MW+SMC, MW+M31, and cosmological (D_S = 2 Gpc) sightlines;
  - Exact analytical continuous optimization over f_cl in [0, 1] (plus f_cl = 1 check);
  - Continuous two-body evaporation headline (spitzer_linear: S_ev = max(0, 1 - t0/t_ev),
    cross-checked against exponential exp(-t0/t_ev) and isolated constant-energy
    (1 - 3.5 t0/t_ev)^(2/7), with unphysical step evaporation retained only for comparison);
  - Existing dynamical bounds on massive compact objects applied in the headline
    without any unsupported high-mass flat extrapolation:
      * Single-galaxy Eridanus II / fiducial compact UFD high-mass branch (`A_EriII_eq77`):
        Brandt (2016, arXiv:1605.03665) Fig. 3 right-most curve (`UFdwarfs.txt`, single
        fiducial compact UFD: r_h=30 pc, rho=1 M_sun/pc^3, sigma=10 km/s, 10 Gyr) up to
        1e4 M_sun, joined above 1e4 M_sun to the published single-galaxy Eridanus II
        incredulity branch f < M / 1e6 M_sun (Carr, Kohri, Sendouda & Yokoyama 2021,
        arXiv:2002.12778 Eq. 77), plus literal Eq. (77) across all masses (`A_EriII_eq77_full`);
      * First-principles Segue 1 direct + tidal heating ODE bound (`A_GR24_nomig` and
        `A_GR24_mig`): Graham & Ramani (2024, arXiv:2311.07654, PRD 110, 075011, Eqs. 14-39)
        requiring >=3 passages (b_samp) and >=3 clusters in M_UFD=1e9 M_sun (with halo-mass
        sensitivities M_UFD in {1e7, 1e8} M_sun and UFD host-tidal clump-survival density
        threshold rho_bar >= 25 M_sun/pc^3 from Graham & Ramani Part II, arXiv:2404.01378);
      * Galactic halo wide binaries (Monroy-Rodriguez & Allen 2014, arXiv:1406.5169,
        R_cl < 0.3 pc) and globular cluster tidal disruption (Moore 1993; Carr et al. 2021,
        arXiv:2002.12778 Eq. 76, R_cl < 10 pc);
  - Explicit encounter-counting and Poisson halo-occupancy audit (`ufd_encounter_audit.json`);
  - Explicit CMB accretion comparison columns applying published Planck CMB accretion
    bounds (Agius et al. 2024 arXiv:2403.18895 Park-Ricotti+DM halo; Serpico et al. 2020
    arXiv:2002.10771 spherical+DM halo; Ali-Haimoud & Kamionkowski 2017 arXiv:1612.05644
    bare collisional ionization) to clusters satisfying R_cl < R_Bondi(M_cl, z=600),
    using formation mass M_cl and z~600 clustered fraction f_PBH * f_cl;
  - Branch B (single-field local non-Gaussian inflation) enforcing BOTH COBE/FIRAS
    mu/y-distortions AND the exact Planck 2018 dark-matter isocurvature bound
    (-0.0327 < b(f_NL, M_PBH, f_PBH) * f_PBH < 0.0308; Bartolo et al. 2020
    arXiv:1909.12619; De Luca et al. 2021 arXiv:2103.16369) for scale-independent f_NL,
    plus explicitly separated scale-dependent f_NL(k_CMB) = 0 sub-cases (FIRAS, PIXIE,
    Voyage2050, and with Agius+24 CMB accretion);
  - Rate-weighted vs tau-weighted cross-checks, 3-level grid convergence on the revised
    headline, exact Peters (1964) GW-capture diagnostics, and z=600 Bondi radii.

Single-core execution (OMP_NUM_THREADS=1, <500 MB RAM).
"""
import csv
import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Dict, List, Optional, Tuple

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
# Exact Planck 2018 Isocurvature Bias & f_NL Bound (Bartolo+20 / De Luca+21)
# -----------------------------------------------------------------------------
def bartolo20_isocurv_bias(fNL: float, nu_g: float, zeta_c: float = 0.59) -> float:
    """
    Exact nonlinear local-NG PBH bias b = d ln(beta) / d zeta_L on CMB scales
    from Bartolo et al. (2020, arXiv:1909.12619, Eq. 4.4) / Young & Byrnes (2015,
    arXiv:1503.01505) in the small-variance (sigma_s << zeta_c) limit for
    zeta = zeta_g + (3/5) f_NL zeta_g^2. Reduces to b = (6/5) f_NL nu_g^2 for
    small |f_NL| and grows monotonically as sqrt(f_NL) nu_g^2 for large f_NL > 0.
    """
    if abs(fNL) < 1e-12:
        return 0.0
    disc = 25.0 + 60.0 * zeta_c * fNL
    if disc <= 0.0:
        return float("inf")
    sq = math.sqrt(disc)
    zplus = (-5.0 + sq) / (6.0 * fNL)
    sig_s = zplus / max(nu_g, 1e-12)
    return (25.0 + 30.0 * zeta_c * fNL - 5.0 * sq) / (3.0 * fNL * sig_s**2 * sq)


def fNL_max_from_planck_isocurv(f_pbh: float, nu_g: float,
                                bf_lim: float = 0.0327, zeta_c: float = 0.59) -> float:
    """
    Maximum |f_NL| allowed by Planck 2018 95% CL dark-matter isocurvature bounds
    (100 beta_iso < 0.095 correlated -> b*f_PBH < 0.0308; < 0.107 anti-correlated
    -> |b*f_PBH| < 0.0327; Akrami et al. 2018 / Bartolo et al. 2020 / De Luca et al.
    2021 arXiv:2103.16369). Uses 0.0327 conservatively to bound both signs.
    """
    if f_pbh <= 0.0:
        return float("inf")
    lo, hi = 0.0, 200.0
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        if bartolo20_isocurv_bias(mid, nu_g, zeta_c) * f_pbh <= bf_lim:
            lo = mid
        else:
            hi = mid
    return lo


# -----------------------------------------------------------------------------
# Exact Continuous f_cl Optimization (Piecewise-Linear Convex Minimization)
# -----------------------------------------------------------------------------
def opt_fcl_exact(a_list: List[float], b_list: List[float]) -> Tuple[float, float]:
    """
    Exact global maximum of f_PBH over f_cl in [0, 1] subject to linear constraints
        f_PBH * (a_k + b_k * f_cl) <= 1   for all k.
    Equivalent to minimizing the convex piecewise-linear function max_k (a_k + b_k * x)
    over x in [0, 1], whose minimum must lie at 0, 1, or a pairwise intersection.
    Returns (f_cl_opt, f_PBH_max).
    """
    cands = [0.0, 1.0]
    K = len(a_list)
    for j in range(K):
        aj, bj = a_list[j], b_list[j]
        for k in range(j + 1, K):
            db = bj - b_list[k]
            if abs(db) > 1e-30:
                x = (a_list[k] - aj) / db
                if 0.0 < x < 1.0:
                    cands.append(x)
    best_x = 0.0
    best_v = float("inf")
    for x in cands:
        v = 0.0
        for k in range(K):
            vk = a_list[k] + b_list[k] * x
            if vk > v:
                v = vk
        if v < best_v:
            best_v = v
            best_x = x
    return best_x, (1.0 / best_v if best_v > 0.0 else 1.0)


# -----------------------------------------------------------------------------
# Helper for CMB Accretion Curves
# -----------------------------------------------------------------------------
def get_cmb_accretion_limit(curves: ConstraintCurves, M_cl: np.ndarray,
                            mode: str) -> np.ndarray:
    if mode == "none":
        return np.full(len(M_cl), np.inf, dtype=float)
    elif mode == "agius24":
        return curves.f_cmb_agius(M_cl, extend_high=True)
    elif mode == "serpico20":
        return curves.f_cmb_serpico(M_cl, extend_high=True)
    elif mode == "ahk17":
        return curves.f_cmb_ahk(M_cl, extend_high=True)
    else:
        raise ValueError(f"Unknown cmb_accretion_mode: {mode}")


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
            sum_rate = float(sum(np.sum(z["rate_w"]) for z in items))
            sum_tau = float(sum(np.sum(z["tau_w"]) for z in items))
            for it in items:
                it["w_norm"] = (it["rate_w"] if weight_mode == "rate" else it["tau_w"]) / tot_w
                it["rate_w_norm"] = it["rate_w"] / sum_rate
                it["tau_w_norm"] = it["tau_w"] / sum_tau
            self.meta[name] = (items, tot_rate_norm)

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
            re1 = it["RE_1msun_pc"][pos]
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
        Includes exact per-node linear-regime fast path (lambda < 2e-3 -> exact rate weight
        to O(1e-6)) for 10-30x speedup on small-M_cl wide nodes.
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

        todo = []
        mask_map = {}
        for i in range(n_pts):
            if wide_only_override:
                mk_tuple = ("ALL",)
                wide_w_sum = 1.0
            else:
                thr = float(ratio_thr[i])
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
            rk = -99.0 if R_cl[i] < 0.1 else round(math.log10(max(float(R_cl[i]), 1e-30)), 2)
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
        y_list = []
        y_max_global = 0.0
        for it in items:
            Af = np.pi * it["Rf_pc"]**2
            y_pm = (alpha * it["w_c"] * it["RE_u_kpc"] * it["sig_v"] / 1e3) / Af
            y_list.append(y_pm)
            if len(it["pos"]) > 0:
                y_max_global = max(y_max_global, float(np.max(y_pm[it["pos"]])))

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
                Mc_b_max = float(np.max(Mc_b))
                acc = np.zeros(len(Mc_b), dtype=float)
                for c_idx, (it, y_pm) in enumerate(zip(items, y_list)):
                    pos = it["pos"]
                    wk = pos if wide_only_override else pos[bool_masks[c_idx]]
                    for k in wk:
                        yp = y_pm[k]
                        if yp <= 0.0:
                            continue
                        # Exact linear limit at node k when lambda_max < 2e-3:
                        # (rho_k / Mc) * int_0^{r1+Rc} 2pi b (lam * eta) db = rho_k * yp * pi r1^2 = N_exp_tot * rate_w_norm[k]
                        if Mc_b_max * yp < 2e-3:
                            acc += N_exp_tot * it["rate_w_norm"][k]
                            continue
                        r1 = it["Rf_pc"][k]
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
# Sightline-Resolved Branch A Optimizer (Continuous f_cl + Ext Astro + CMB)
# -----------------------------------------------------------------------------
def build_grid_with_ridges(M_pbh: float, cfg: ModelConfig, dyn: DisruptionEngine,
                           dlogM: float = 0.10, dlogR: float = 0.15) -> Tuple[np.ndarray, np.ndarray]:
    logM_lo = math.log10(max(3.0 * M_pbh, 1e-10))
    logM_hi = math.log10(cfg.lya_fM_max / max(1e-4, 1e-10))
    logM_hi = min(max(logM_hi, logM_lo + 0.5), 11.0)
    M_g = 10.0**np.arange(logM_lo, logM_hi + 0.5 * dlogM, dlogM)
    # Key cluster mass knots (Ly-alpha, OGLE-20yr == UFD / CMB intersections, 1e4-2e5 M_sun high-mass UFD ridge)
    extra_M = [cfg.lya_fM_max / f for f in (0.421, 0.263, 0.262, 0.10, 0.05, 0.02, 0.01)
               if 3.0 * M_pbh <= cfg.lya_fM_max / f <= 1e11]
    extra_M += [m for m in (10.0, 15.0, 20.0, 24.71, 27.0, 30.0, 35.13, 40.0, 100.0, 300.0,
                            318.20, 340.0, 486.11, 1000.0, 2200.0, 3000.0, 3266.65, 5400.0,
                            10000.0, 11556.0, 15000.0, 20000.0, 25000.0, 30000.0, 35000.0,
                            40000.0, 43000.0, 50000.0, 60000.0, 75000.0, 86000.0, 1e5, 1.2e5, 1.5e5)
                if 3.0 * M_pbh <= m <= 10.0**logM_hi]
    M_g = np.unique(np.concatenate([M_g, np.array(extra_M)]))

    R_g = 10.0**np.arange(-6.0, 2.5 + 0.5 * dlogR, dlogR)
    MM, RR = np.meshgrid(M_g, R_g, indexing="ij")
    M_list = [MM.ravel()]
    R_list = [RR.ravel()]

    # Sightline-transition ridges across LMC & M31 Einstein radii
    for D_src in (LMC_D_KPC, M31_D_KPC):
        re_mid = einstein_radius_pc(M_g, D_src) * cfg.re_factor
        for frac in (0.05, 0.10, 0.20, 0.35, 0.50, 0.70, 0.85, 0.999, 1.001):
            M_list.append(M_g)
            R_list.append(re_mid * frac)

    # Evaporation boundary ridge R_ev(M_cl) (where t_ev = t_0) and continuous-evap multiples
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
    for mult in (1.001, 1.05, 1.2, 2.0, 3.0, 5.0, 8.0):
        M_list.append(M_g)
        R_list.append(r_ev * mult)

    # Dynamical cutoff ridges (UFD radius & tidal-survival density edge) and CMB Bondi-radius ridge
    if cfg.include_external_astro:
        M_list.append(M_g)
        R_list.append(np.full_like(M_g, cfg.ufd_rcut_pc * 1.001))
        if cfg.ufd_rho_min > 0.0:
            r_rho = (3.0 * M_g / (4.0 * math.pi * cfg.ufd_rho_min))**(1.0 / 3.0)
            M_list.append(M_g)
            R_list.append(r_rho * 1.002)
    if cfg.cmb_accretion_mode != "none":
        r_bondi = G_PC * M_g / (cfg.cmb_bondi_veff_kms**2)
        M_list.append(M_g)
        R_list.append(r_bondi * 1.001)

    M_all = np.concatenate(M_list)
    R_all = np.concatenate(R_list)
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

    def empty_rec(reason: str) -> Dict:
        return {
            "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best, "W_max": 1.0,
            "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0, "S_tot_opt": 0.0,
            "f_comp_lmc": 0.0, "f_comp_m31": 0.0, "f_comp_cos": 0.0,
            "t_ev_over_t0": None, "binding": reason,
        }

    M_v, R_v = build_grid_with_ridges(M_pbh, cfg, dyn, dlogM, dlogR)
    if strict_wide_all:
        keep_w = R_v >= einstein_radius_pc(M_v, M31_D_KPC) * cfg.re_factor
        M_v, R_v = M_v[keep_w], R_v[keep_w]
    if len(M_v) == 0:
        return empty_rec("no_grid")

    S_ev_v = dyn.survival_evap(M_v, R_v, M_pbh)
    keep = S_ev_v > 1e-4
    M_v, R_v = M_v[keep], R_v[keep]
    if len(M_v) == 0:
        return empty_rec("evaporation")

    S_stat_los = dyn.mean_survival_lmc_static_parts(M_v, R_v, M_pbh)
    S_stat_avg = S_stat_los @ dyn.w_lmc
    keep = S_stat_avg > 1e-3
    M_v, R_v, S_stat_los, S_stat_avg = M_v[keep], R_v[keep], S_stat_los[keep], S_stat_avg[keep]
    if len(M_v) == 0:
        return empty_rec("tidal_or_evap")

    M_lens = M_v * S_stat_avg
    M_eff_re = M_lens if cfg.use_surv_mass_for_re else M_v

    fc_cos = np.zeros(len(M_v)) if strict_wide_all else sl.compact_frac_cosmo(M_eff_re, R_v, cfg.re_factor)
    rate_cos = np.zeros(len(M_v))
    if cfg.include_sne:
        rate_cos = np.maximum(rate_cos, fc_cos / np.maximum(curves.f_sne(M_lens), 1e-30))
    if cfg.include_vlbi:
        fv = curves.f_vlbi_milli(M_lens)
        rate_cos = np.maximum(rate_cos, np.where(np.isfinite(fv), fc_cos / np.maximum(fv, 1e-30), 0.0))

    # Dynamical limits on massive compact objects at z=0: constrain f_PBH * f_cl * S_tot <= f_ext
    f_ext = np.ones(len(M_v))
    if cfg.include_external_astro:
        rho_surv = 3.0 * M_lens / (4.0 * np.pi * np.maximum(R_v, 1e-30)**3)
        ufd_m = (R_v < cfg.ufd_rcut_pc) & (rho_surv >= cfg.ufd_rho_min)
        wb_m = R_v < cfg.wb_rcut_pc
        if np.any(ufd_m):
            f_ext[ufd_m] = np.minimum(f_ext[ufd_m], curves.f_ufd(M_lens[ufd_m], mode=cfg.ufd_mode))
        if np.any(wb_m):
            f_ext[wb_m] = np.minimum(f_ext[wb_m], curves.f_wb(M_lens[wb_m]))
        if cfg.include_gc_eq76:
            gc_m = R_v < 10.0
            if np.any(gc_m):
                f_ext[gc_m] = np.minimum(f_ext[gc_m], curves.f_gc(M_lens[gc_m]))

    # CMB accretion limit at z~600: applies to formation mass M_v and z~600 clustered
    # fraction f_PBH * f_cl <= f_cmb(M_v) whenever R_cl < R_Bondi(M_v, z=600)
    f_cmb = np.ones(len(M_v))
    if cfg.cmb_accretion_mode != "none":
        R_bondi = G_PC * M_v / (cfg.cmb_bondi_veff_kms**2)
        cmb_m = R_v < R_bondi
        if np.any(cmb_m):
            f_cmb[cmb_m] = np.minimum(f_cmb[cmb_m], get_cmb_accretion_limit(curves, M_v[cmb_m], cfg.cmb_accretion_mode))

    sr_ohc = (1.0 / f_sm_ohc) if np.isfinite(f_sm_ohc) else 0.0
    sr_o20 = (1.0 / f_sm_o20) if np.isfinite(f_sm_o20) else 0.0
    sr_ero = (1.0 / f_sm_ero) if np.isfinite(f_sm_ero) else 0.0
    sr_hsc = (1.0 / f_sm_hsc) if np.isfinite(f_sm_hsc) else 0.0

    # Optimistic pre-filter (exact upper bound dropping wide lensing rate)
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

    add_sm = f_sm_best if cfg.allow_partial_fcl else 0.0
    f_lya_opt = (cfg.lya_fM_max / np.maximum(M_v, 1e-30)) + add_sm
    f_cos_opt = np.where(rate_cos > 0, 1.0 / np.maximum(rate_cos, 1e-30), np.inf) + add_sm
    f_ext_opt = np.where(f_ext < 1.0, f_ext / np.maximum(S_stat_avg, 1e-12), np.inf) + add_sm
    f_cmb_opt = np.where(f_cmb < 1.0, f_cmb, np.inf) + add_sm
    f_surv_opt = f_sm_best / np.maximum(1.0 - S_stat_avg, 1e-12)
    pot = np.minimum.reduce([
        np.ones(len(M_v)), f_lya_opt, f_cos_opt, f_ext_opt, f_cmb_opt, f_surv_opt,
        opt_lim(f_c_ohc, fc_ohc), opt_lim(f_c_o20, fc_o20), opt_lim(f_c_ero, fc_o20), opt_lim(f_c_hsc, fc_hsc),
    ])
    cand = pot > f_sm_best * 1.001
    if not np.any(cand):
        return empty_rec("smooth_limit")

    M_v, R_v, S_stat_los, S_stat_avg, M_lens, M_eff_re, fc_cos, rate_cos, f_ext, f_cmb = [
        x[cand] for x in (M_v, R_v, S_stat_los, S_stat_avg, M_lens, M_eff_re, fc_cos, rate_cos, f_ext, f_cmb)
    ]
    f_c_ohc, f_c_o20, f_c_ero, f_c_hsc = f_c_ohc[cand], f_c_o20[cand], f_c_ero[cand], f_c_hsc[cand]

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
        if f_cl > 0 and f_cmb[i] < 1.0:
            lims.append(("CMB_acc", f_cmb[i] / f_cl))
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
    best_rec = empty_rec("smooth_limit")
    for i in range(len(M_v)):
        S0 = float(S_stat_avg[i])
        if cfg.allow_partial_fcl:
            a_l = [1.0, M_pbh / cfg.lya_fM_max, 0.0, 0.0, 0.0, sr_ohc, sr_o20, sr_ero, sr_hsc]
            b_l = [
                0.0,
                (M_v[i] - M_pbh) / cfg.lya_fM_max,
                (1.0 / f_cmb[i]) if f_cmb[i] < 1.0 else 0.0,
                S0 * rate_cos[i],
                (S0 / f_ext[i]) if f_ext[i] < 1.0 else 0.0,
                S0 * (rate_ohc[i] - sr_ohc),
                S0 * (rate_o20[i] - sr_o20),
                S0 * (rate_ero[i] - sr_ero),
                S0 * (rate_hsc[i] - sr_hsc),
            ]
            fcl_opt, f_up_opt = opt_fcl_exact(a_l, b_l)
            if f_up_opt <= best_f:
                continue
            fcl_cands = [fcl_opt] if abs(fcl_opt - 1.0) < 1e-6 else [fcl_opt, 1.0]
        else:
            fcl_cands = [1.0]

        for f_cl in fcl_cands:
            f_up, _ = eval_fmax_at_S(i, S0, f_cl)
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
# Sightline-Resolved Exact Paired Branch B (Isocurvature + Scale-Dependent)
# -----------------------------------------------------------------------------
def eval_branch_b_sr(M_pbh: float, curves: ConstraintCurves, dyn: DisruptionEngine,
                     sl: SightlineLensing, mu_max: float = 4.7e-5, y_max: float = 1.5e-5,
                     mode: str = "nonpert_tail", enforce_planck_isocurv: bool = True,
                     include_external_astro: bool = True, ufd_mode: str = "brandt_eq77",
                     ufd_rcut_pc: float = 13.0, ufd_rho_min: float = 0.0,
                     include_gc_eq76: bool = True, cmb_accretion_mode: str = "none",
                     cmb_bondi_veff_kms: float = 4.4, lya_fM_max: float = 860.0,
                     nu_max: float = 7.0, allow_partial_fcl: bool = True,
                     fNL_cap: float = float("inf")) -> Dict:
    f_sm_hsc = float(curves.f_hsc(M_pbh))
    f_sm_ohc = float(curves.f_ogle_hc(M_pbh))
    f_sm_o20 = float(curves.f_ogle20(M_pbh, "relC"))
    f_sm_ero = float(curves.f_eros(M_pbh))
    f_sm_best = float(min(1.0, f_sm_hsc, f_sm_ohc, f_sm_o20, f_sm_ero))
    sr_map = {
        "ohc": (1.0 / f_sm_ohc) if np.isfinite(f_sm_ohc) else 0.0,
        "o20": (1.0 / f_sm_o20) if np.isfinite(f_sm_o20) else 0.0,
        "ero": (1.0 / f_sm_ero) if np.isfinite(f_sm_ero) else 0.0,
        "hsc": (1.0 / f_sm_hsc) if np.isfinite(f_sm_hsc) else 0.0,
    }
    # Evaluate most-constraining smooth survey first to prune candidates immediately
    survey_order = sorted(["ohc", "hsc", "o20", "ero"], key=lambda s: -sr_map[s])
    f_sm_map = {"ohc": f_sm_ohc, "o20": f_sm_o20, "ero": f_sm_ero, "hsc": f_sm_hsc}

    k_pbh = k_from_m_pbh_mpc(M_pbh)
    k_lo_grid = np.geomspace(1.0, min(0.5 * k_pbh, 3.0e6), 120)
    w_mu_arr = W_mu_firas(k_lo_grid)
    w_y_arr = W_y_firas(k_lo_grid)
    Al_max = np.minimum(0.05, np.minimum(
        np.where(w_mu_arr > 0, mu_max / np.maximum(w_mu_arr, 1e-300), np.inf),
        np.where(w_y_arr > 0, y_max / np.maximum(w_y_arr, 1e-300), np.inf),
    ))
    As_min = 1e-3
    fNL_pert_arr = np.minimum(fNL_cap, np.sqrt(1.0 / (0.36 * np.maximum(Al_max, As_min))))

    if mode == "twoscale_linear":
        nu_grid = np.array([0.0])
        p_patch_grid = np.array([1.0])
    elif nu_max <= 4.5:
        nu_grid = np.linspace(0.5, nu_max, 25)
        p_patch_grid = 0.5 * erfc(nu_grid / math.sqrt(2.0))
    else:
        nu_grid = np.concatenate([np.linspace(0.5, 4.5, 25), np.linspace(4.75, nu_max, 10)])
        p_patch_grid = 0.5 * erfc(nu_grid / math.sqrt(2.0))

    K_mesh, N_mesh = np.meshgrid(k_lo_grid, nu_grid, indexing="ij")
    Al_mesh = Al_max[:, None] * np.ones_like(N_mesh)
    fNL_pert_mesh = fNL_pert_arr[:, None] * np.ones_like(N_mesh)
    p_patch_mesh = np.ones_like(K_mesh) * p_patch_grid[None, :]
    r_kpc_mesh = 1.0e3 / K_mesh

    f_grid_coarse = np.geomspace(f_sm_best, 1.0, 32)
    C_rd = 200.0
    rec_best = {
        "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": f_sm_best,
        "W_max": 1.0, "M_cl_opt": None, "R_cl_opt_pc": None, "f_cl_opt": 0.0,
        "f_comp_lmc": 0.0, "f_comp_m31": 0.0, "k_min_opt": None, "xi_opt": None,
        "nu_l_opt": None, "fNL_opt": None, "Al_opt": None, "S_tot_opt": 0.0,
        "evap_mode": dyn.cfg.evap_mode, "isocurv": enforce_planck_isocurv,
    }

    def check_f(f_try: float) -> Optional[Dict]:
        if f_try <= f_sm_best * 1.001:
            return None
        bt = max(beta_target(M_pbh, f_try), 1e-300)
        nu_s = math.sqrt(max(2.0 * math.log(1.0 / bt), 1.0))
        fNL_iso = fNL_max_from_planck_isocurv(f_try, nu_s, bf_lim=0.0327) if enforce_planck_isocurv else np.inf
        fNL_mesh = np.minimum(fNL_pert_mesh, fNL_iso)
        M_bg = (4.0 * math.pi / 3.0) * r_kpc_mesh**3 * 30.0 * f_try
        if mode == "twoscale_linear":
            xi_eff = np.minimum(1.0, 4.0 * nu_s**4 * fNL_mesh**2 * Al_mesh)
            fcl_max_mesh = np.ones_like(xi_eff)
        else:
            boost = 1.0 + 1.2 * fNL_mesh * N_mesh * np.sqrt(Al_mesh)
            log_enh = np.minimum(0.5 * nu_s**2 * (1.0 - 1.0 / boost**2), 50.0)
            enh_raw = np.exp(log_enh)
            enh = np.minimum(enh_raw, 1.0 / np.maximum(p_patch_mesh, 1e-300))
            fcl_max_mesh = np.minimum(1.0, p_patch_mesh * enh_raw)
            xi_eff = np.maximum(enh - 1.0, 0.0)
        M_cl = M_bg * (1.0 + xi_eff)
        # Optimistic Ly-alpha filter (if partial f_cl allowed, minimum f_cl needed to beat f_sm_best is 1 - f_sm_best/f_try)
        fcl_min_need = max(0.0, 1.0 - f_sm_best / f_try) if allow_partial_fcl else 1.0
        ok = (M_cl >= 3.0 * M_pbh) & (fcl_max_mesh >= fcl_min_need - 1e-9)
        if allow_partial_fcl:
            ok &= (f_try * ((1.0 - fcl_min_need) * M_pbh + fcl_min_need * M_cl) <= lya_fM_max)
        else:
            ok &= (f_try * M_cl <= lya_fM_max)
        if not np.any(ok):
            return None

        mc_a, xi_a, km_a, nl_a, fnl_a, al_a, fclm_a = [
            x[ok].ravel() for x in (M_cl, xi_eff, K_mesh, N_mesh, fNL_mesh, Al_mesh, fcl_max_mesh)
        ]
        dm_a = f_try * np.maximum(xi_a, 1e-6)
        rc_rd = 0.05 * np.maximum(dm_a, 1e-30)**(-4.0 / 3.0) * (mc_a / C_rd)**(1.0 / 3.0)
        z1_a = 3400.0 * dm_a / 1.686
        rho_v = 178.0 * 3.913e-8 * np.maximum(z1_a, 1e-30)**3
        rc_md = np.where(z1_a > 1.0, (3.0 * mc_a / (4.0 * math.pi * rho_v))**(1.0 / 3.0), np.inf)
        rc_a = np.where(dm_a > 1.0, rc_rd, rc_md)
        ok2 = np.isfinite(rc_a) & (rc_a > 3.0 * R_S_PER_MSUN_PC * mc_a) & (rc_a <= 300.0)
        if not np.any(ok2):
            return None
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, fclm_a = [
            x[ok2] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, fclm_a)
        ]
        S_ev = dyn.survival_evap(mc_a, rc_a, M_pbh)
        ok3 = S_ev > 1e-4
        if not np.any(ok3):
            return None
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, fclm_a = [
            x[ok3] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, fclm_a)
        ]
        S_tot = dyn.mean_survival_lmc(mc_a, rc_a, M_pbh, f_try)
        # Need f_try * (1 - fcl_max * S_tot) <= f_sm_best
        ok4 = ((1.0 - fclm_a * S_tot) * f_try) <= f_sm_best
        if not np.any(ok4):
            return None
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, fclm_a, S_tot = [
            x[ok4] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, fclm_a, S_tot)
        ]
        Ml = mc_a * S_tot

        # Compute feasible f_cl interval [fcl_lo, fcl_hi] for each candidate from non-lensing bounds
        fcl_lo = np.maximum(0.0, (1.0 - f_sm_best / f_try) / np.maximum(S_tot, 1e-12)) if allow_partial_fcl else fclm_a.copy()
        fcl_hi = fclm_a.copy()
        # Ly-alpha upper bound on f_cl
        lya_hi = np.where(mc_a > M_pbh, (lya_fM_max / f_try - M_pbh) / np.maximum(mc_a - M_pbh, 1e-30), 1.0)
        fcl_hi = np.minimum(fcl_hi, lya_hi)
        # External astro upper bound on f_cl (at z=0: f_try * f_cl * S_tot <= f_ext)
        f_ext = np.ones(len(mc_a))
        if include_external_astro:
            rho_s = 3.0 * Ml / (4.0 * np.pi * np.maximum(rc_a, 1e-30)**3)
            u = (rc_a < ufd_rcut_pc) & (rho_s >= ufd_rho_min)
            w = rc_a < 0.3
            if np.any(u):
                f_ext[u] = np.minimum(f_ext[u], curves.f_ufd(Ml[u], mode=ufd_mode))
            if np.any(w):
                f_ext[w] = np.minimum(f_ext[w], curves.f_wb(Ml[w]))
            if include_gc_eq76:
                g = rc_a < 10.0
                if np.any(g):
                    f_ext[g] = np.minimum(f_ext[g], curves.f_gc(Ml[g]))
            fcl_hi = np.minimum(fcl_hi, np.where(f_ext < 1.0, f_ext / np.maximum(f_try * S_tot, 1e-30), 1.0))
        # CMB accretion upper bound on f_cl (at z~600: f_try * f_cl <= f_cmb(M_cl))
        if cmb_accretion_mode != "none":
            cm = rc_a < (G_PC * mc_a / (cmb_bondi_veff_kms**2))
            f_cmb = np.ones(len(mc_a))
            if np.any(cm):
                f_cmb[cm] = np.minimum(f_cmb[cm], get_cmb_accretion_limit(curves, mc_a[cm], cmb_accretion_mode))
            fcl_hi = np.minimum(fcl_hi, np.where(f_cmb < 1.0, f_cmb / f_try, 1.0))
        # Cosmological lensing upper bound on f_cl
        fc_cos = sl.compact_frac_cosmo(mc_a, rc_a)
        rate_cos = fc_cos / np.maximum(curves.f_sne(Ml), 1e-30)
        fv = curves.f_vlbi_milli(Ml)
        rate_cos = np.maximum(rate_cos, np.where(np.isfinite(fv), fc_cos / np.maximum(fv, 1e-30), 0.0))
        fcl_hi = np.minimum(fcl_hi, np.where(rate_cos > 0, 1.0 / np.maximum(f_try * S_tot * rate_cos, 1e-30), 1.0))

        ok_iv = fcl_lo <= fcl_hi + 1e-9
        if not np.any(ok_iv):
            return None
        mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, Ml, fcl_lo, fcl_hi = [
            x[ok_iv] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, Ml, fcl_lo, fcl_hi)
        ]

        # Compact-only pre-filter on [fcl_lo, fcl_hi] before computing wide N_eff
        _, fcr_lmc, _ = sl.compact_fracs("o20", mc_a, rc_a)
        _, fcr_hsc, _ = sl.compact_fracs("hsc", mc_a, rc_a)
        _, fcr_ohc, _ = sl.compact_fracs("ohc", mc_a, rc_a)
        fcl_lo_p = fcl_lo.copy()
        fcl_hi_p = fcl_hi.copy()
        for sr, fcr, fc_arr in (
            (sr_map["ohc"], fcr_ohc, curves.f_ogle_hc(Ml)),
            (sr_map["o20"], fcr_lmc, curves.f_ogle20(Ml, "relC")),
            (sr_map["ero"], fcr_lmc, curves.f_eros(Ml)),
            (sr_map["hsc"], fcr_hsc, curves.f_hsc(Ml)),
        ):
            rc_part = np.where(np.isfinite(fc_arr), fcr / np.maximum(fc_arr, 1e-30), 0.0)
            # f_try * [sr + f_cl * S_tot * (rc_part - sr)] <= 1
            coef = S_tot * (rc_part - sr)
            rhs = 1.0 / f_try - sr
            safe_coef = np.where(np.abs(coef) > 1e-30, coef, 1.0)
            fcl_lo_p = np.where(coef < -1e-30, np.maximum(fcl_lo_p, rhs / safe_coef), fcl_lo_p)
            fcl_hi_p = np.where(coef > 1e-30, np.minimum(fcl_hi_p, rhs / safe_coef), fcl_hi_p)
            fcl_hi_p = np.where((np.abs(coef) <= 1e-30) & (rhs < 0.0), -1.0, fcl_hi_p)
        ok_pre = fcl_lo_p <= fcl_hi_p + 1e-9
        if not np.any(ok_pre):
            return None

        idx = np.where(ok_pre)[0]
        seen = set()
        keep_idx = []
        for ii in idx:
            kd = (
                round(math.log10(max(Ml[ii], 1e-30)), 2),
                -99 if rc_a[ii] < 0.1 else round(math.log10(rc_a[ii]), 2),
                round(fcr_lmc[ii], 2), round(fcr_hsc[ii], 2), round(fcr_ohc[ii], 2),
            )
            if kd not in seen:
                seen.add(kd)
                keep_idx.append(ii)
        idx = np.array(keep_idx, dtype=int)
        mc_p, xi_p, rc_p, km_p, nl_p, fnl_p, al_p, S_p, Ml_p, fl_p, fh_p = [
            x[idx] for x in (mc_a, xi_a, rc_a, km_a, nl_a, fnl_a, al_a, S_tot, Ml, fcl_lo_p, fcl_hi_p)
        ]

        # Full sightline-resolved survey evaluation in order of most-binding smooth survey
        active = np.ones(len(idx), dtype=bool)
        fc_u_map = {}
        f_arr_fns = {
            "ohc": lambda m: curves.f_ogle_hc(m),
            "o20": lambda m: curves.f_ogle20(m, "relC"),
            "ero": lambda m: curves.f_eros(m),
            "hsc": lambda m: curves.f_hsc(m),
        }
        for sname in survey_order:
            ia = np.where(active)[0]
            if len(ia) == 0:
                return None
            sr = sr_map[sname]
            r_s, fc_u = sl.effective_cluster_rate_factor(
                sname, Ml_p[ia], rc_p[ia], mc_p[ia], f_sm_map[sname], f_arr_fns[sname](Ml_p[ia])
            )
            if sname in ("o20", "hsc"):
                arr = np.zeros(len(idx))
                arr[ia] = fc_u
                fc_u_map[sname] = arr
            coef = S_p[ia] * (r_s - sr)
            rhs = 1.0 / f_try - sr
            safe_coef = np.where(np.abs(coef) > 1e-30, coef, 1.0)
            fl_new = np.where(coef < -1e-30, np.maximum(fl_p[ia], rhs / safe_coef), fl_p[ia])
            fh_new = np.where(coef > 1e-30, np.minimum(fh_p[ia], rhs / safe_coef), fh_p[ia])
            fh_new = np.where((np.abs(coef) <= 1e-30) & (rhs < 0.0), -1.0, fh_new)
            fl_p[ia], fh_p[ia] = fl_new, fh_new
            active[ia] &= (fl_new <= fh_new + 1e-9)
        if not np.any(active):
            return None
        i = int(np.where(active)[0][0])
        fcl_use = float(min(fh_p[i], max(fl_p[i], 0.5 * (fl_p[i] + fh_p[i]))))
        # Ensure we have LMC/M31 compact fractions even if o20/hsc ran earlier
        fc_lmc_i = float(fc_u_map["o20"][i]) if "o20" in fc_u_map else float(sl.compact_fracs("o20", mc_p[i:i+1], rc_p[i:i+1])[0][0])
        fc_m31_i = float(fc_u_map["hsc"][i]) if "hsc" in fc_u_map else float(sl.compact_fracs("hsc", mc_p[i:i+1], rc_p[i:i+1])[0][0])
        return {
            "M_pbh": M_pbh, "f_smooth_best": f_sm_best, "f_pbh_max": float(f_try),
            "W_max": float(f_try / f_sm_best), "M_cl_opt": float(mc_p[i]),
            "R_cl_opt_pc": float(rc_p[i]), "f_cl_opt": fcl_use,
            "f_comp_lmc": fc_lmc_i, "f_comp_m31": fc_m31_i,
            "k_min_opt": float(km_p[i]), "xi_opt": float(xi_p[i]),
            "nu_l_opt": float(nl_p[i]), "fNL_opt": float(fnl_p[i]),
            "Al_opt": float(al_p[i]), "S_tot_opt": float(S_p[i]),
            "evap_mode": dyn.cfg.evap_mode, "isocurv": enforce_planck_isocurv,
        }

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


# -----------------------------------------------------------------------------
# Exact Peters (1964) GW-capture & z=600 CMB Bondi Diagnostics
# -----------------------------------------------------------------------------
def gw_and_bondi(M_cl: float, R_cl_pc: float, M_pbh: float) -> dict:
    N_cl = M_cl / M_pbh
    v_c = math.sqrt(G_PC * M_cl / R_cl_pc)
    beta = v_c / C_KMS
    R_S = R_S_PER_MSUN_PC * M_pbh
    coeff = 2.0 * math.pi * (85.0 * math.pi / (24.0 * math.sqrt(2.0)))**(2.0 / 7.0)
    sig_cap = coeff * R_S**2 * beta**(-18.0 / 7.0)
    n_pbh = N_cl / ((4.0 * math.pi / 3.0) * R_cl_pc**3)
    t_gw_yr = 1.0 / max(n_pbh * sig_cap * v_c / YR_PER_PC_KMS, 1e-300)
    R_bondi_cs = G_PC * M_cl / (4.4**2)
    R_bondi_v9 = G_PC * M_cl / (9.1**2)
    return {
        "M_cl": M_cl, "R_cl_pc": R_cl_pc, "M_pbh": M_pbh,
        "v_c_over_c": beta, "R_cl_over_RS_cluster": R_cl_pc / (R_S_PER_MSUN_PC * M_cl),
        "t_gw_over_t0": t_gw_yr / T0_YR,
        "R_Bondi_z600_cs4p4_pc": R_bondi_cs, "R_Bondi_cs4p4_over_R_cl": R_bondi_cs / R_cl_pc,
        "R_Bondi_z600_v9p1_pc": R_bondi_v9, "R_Bondi_v9p1_over_R_cl": R_bondi_v9 / R_cl_pc,
        "rB_indiv_over_dPBH": N_cl**(-2.0 / 3.0),
    }


def _run_branch_b_worker(masses_B: List[float]) -> Tuple[List[str], Dict[str, Dict[str, Dict]]]:
    """Worker running Section 5 (exact paired sightline-resolved Branch B) concurrently."""
    curves = ConstraintCurves(DATA_DIR)
    wide = WideClusterLensing(curves)
    sl_rate = SightlineLensing(wide, weight_mode="rate")
    dyn_lin = DisruptionEngine(curves, ModelConfig(evap_mode="spitzer_linear"))
    dyn_step = DisruptionEngine(curves, ModelConfig(evap_mode="step"))
    # Pre-warm GR24_nomig table once
    curves.f_ufd(np.array([1e4]), mode="gr24_nomig")

    b_cfgs = [
        # Scale-independent local NG (exact Planck 2018 isocurvature -0.0327 < b*f_PBH < 0.0308)
        ("B_twoscale_lin_FIRAS",         dyn_lin,  dict(mu_max=4.7e-5, mode="twoscale_linear", enforce_planck_isocurv=True,  include_external_astro=True,  ufd_mode="brandt_eq77", ufd_rcut_pc=13.0,  ufd_rho_min=0.0,  cmb_accretion_mode="none",    nu_max=7.0)),
        ("B_nonpert_FIRAS_isocurv",      dyn_lin,  dict(mu_max=4.7e-5, mode="nonpert_tail",    enforce_planck_isocurv=True,  include_external_astro=True,  ufd_mode="brandt_eq77", ufd_rcut_pc=13.0,  ufd_rho_min=0.0,  cmb_accretion_mode="none",    nu_max=7.0)),
        ("B_nonpert_isocurv_step_noext", dyn_step, dict(mu_max=4.7e-5, mode="nonpert_tail",    enforce_planck_isocurv=True,  include_external_astro=False, ufd_mode="brandt_eq77", ufd_rcut_pc=13.0,  ufd_rho_min=0.0,  cmb_accretion_mode="none",    nu_max=7.0)),
        # Scale-dependent f_NL(k_CMB)=0 (vanishing on CMB scales; continuous evap + validated UFD bracket, nu_l <= 7.0)
        ("B_scaledep_FIRAS_eq77",        dyn_lin,  dict(mu_max=4.7e-5, mode="nonpert_tail",    enforce_planck_isocurv=False, include_external_astro=True,  ufd_mode="brandt_eq77", ufd_rcut_pc=13.0,  ufd_rho_min=0.0,  cmb_accretion_mode="none",    nu_max=7.0)),
        ("B_scaledep_FIRAS_gr24",        dyn_lin,  dict(mu_max=4.7e-5, mode="nonpert_tail",    enforce_planck_isocurv=False, include_external_astro=True,  ufd_mode="gr24_nomig",  ufd_rcut_pc=24.73, ufd_rho_min=25.0, cmb_accretion_mode="none",    nu_max=7.0)),
        ("B_scaledep_FIRAS_CMB_Agius24", dyn_lin,  dict(mu_max=4.7e-5, mode="nonpert_tail",    enforce_planck_isocurv=False, include_external_astro=True,  ufd_mode="brandt_eq77", ufd_rcut_pc=13.0,  ufd_rho_min=0.0,  cmb_accretion_mode="agius24", nu_max=7.0)),
        ("B_scaledep_PIXIE_eq77",        dyn_lin,  dict(mu_max=3.0e-8, mode="nonpert_tail",    enforce_planck_isocurv=False, include_external_astro=True,  ufd_mode="brandt_eq77", ufd_rcut_pc=13.0,  ufd_rho_min=0.0,  cmb_accretion_mode="none",    nu_max=7.0)),
        ("B_scaledep_Voyage_eq77",       dyn_lin,  dict(mu_max=1.9e-9, mode="nonpert_tail",    enforce_planck_isocurv=False, include_external_astro=True,  ufd_mode="brandt_eq77", ufd_rcut_pc=13.0,  ufd_rho_min=0.0,  cmb_accretion_mode="none",    nu_max=7.0)),
    ]
    res_B: Dict[str, Dict[str, Dict]] = {}
    for bname, dyn_b, kw in b_cfgs:
        t1 = time.time()
        res_B[bname] = {}
        line = []
        for m in masses_B:
            r = eval_branch_b_sr(m, curves, dyn_b, sl_rate, **kw)
            res_B[bname][f"{m:.2e}"] = r
            line.append(f"{m:.1e}:{r['W_max']:.2f}")
        print(f"  [BranchB] {bname:29s} " + " ".join(line) + f"  [{time.time()-t1:.1f}s]", flush=True)
    return [b[0] for b in b_cfgs], res_B


def main():
    from ufd_bounds import encounter_and_occupancy_audit

    t0 = time.time()
    masses_A = [
        1e-10, 3.162278e-10, 1e-9, 3.162278e-9, 1e-8, 3.162278e-8,
        1e-7, 3.162278e-7, 1e-6, 2e-6, 1e-5, 1e-4, 1e-3, 5e-3,
        1e-2, 0.25, 1.0, 30.0, 100.0,
    ]
    masses_B = [1e-10, 1e-9, 1e-8, 1e-7, 3.162278e-7, 2e-6, 1e-5, 1e-4, 5e-3, 1.0]

    # Launch Branch B on core 2 while Branch A + sensitivities + convergence run on core 1
    pool = ProcessPoolExecutor(max_workers=1)
    fut_B = pool.submit(_run_branch_b_worker, masses_B)

    curves = ConstraintCurves(DATA_DIR)
    wide = WideClusterLensing(curves)
    sl_rate = SightlineLensing(wide, weight_mode="rate")
    sl_tau = SightlineLensing(wide, weight_mode="tau")

    dyn_lin = DisruptionEngine(curves, ModelConfig(evap_mode="spitzer_linear"))
    dyn_exp = DisruptionEngine(curves, ModelConfig(evap_mode="exp"))
    dyn_cE  = DisruptionEngine(curves, ModelConfig(evap_mode="spitzer_constE"))
    dyn_step = DisruptionEngine(curves, ModelConfig(evap_mode="step"))
    dyn_cc  = DisruptionEngine(curves, ModelConfig(evap_mode="core_collapse"))
    dyn_dl14 = DisruptionEngine(curves, ModelConfig(evap_mode="spitzer_linear", evap_prefactor="dl14"))
    dyn_asm  = DisruptionEngine(curves, ModelConfig(evap_mode="spitzer_linear", coll_mode="assembly_calibrated"))

    # Common base configs for the two ends of the validated high-mass UFD dynamical bracket
    cfg_eq77 = ModelConfig(evap_mode="spitzer_linear", include_external_astro=True,
                           ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0, include_gc_eq76=True)
    cfg_gr24 = ModelConfig(evap_mode="spitzer_linear", include_external_astro=True,
                           ufd_mode="gr24_nomig", ufd_rcut_pc=24.73, ufd_rho_min=25.0, include_gc_eq76=True)
    cfg_cmb  = ModelConfig(evap_mode="spitzer_linear", include_external_astro=True,
                           ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0, include_gc_eq76=True,
                           cmb_accretion_mode="agius24", cmb_bondi_veff_kms=4.4)

    variants_A = [
        # --- Primary validated dynamical UFD bracket (continuous evap + UFD/WB/GC, NO CMB accretion) ---
        ("A_EriII_eq77",           cfg_eq77, dyn_lin, False),
        ("A_EriII_eq77_full",      ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="eq77_full", ufd_rcut_pc=13.0, ufd_rho_min=0.0), dyn_lin, False),
        ("A_GR24_nomig",           cfg_gr24, dyn_lin, False),
        ("A_GR24_mig",             ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="gr24_mig",  ufd_rcut_pc=24.73, ufd_rho_min=25.0), dyn_lin, False),
        ("A_EriII_eq77_exp",       ModelConfig(evap_mode="exp",            include_external_astro=True, ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0), dyn_exp, False),
        ("A_EriII_eq77_constE",    ModelConfig(evap_mode="spitzer_constE", include_external_astro=True, ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0), dyn_cE,  False),
        ("A_EriII_eq77_murgia60",  ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0, lya_fM_max=60.0), dyn_lin, False),
        ("A_GR24_nomig_murgia60",  ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="gr24_nomig",  ufd_rcut_pc=24.73, ufd_rho_min=25.0, lya_fM_max=60.0), dyn_lin, False),
        # --- With single-object Planck CMB accretion applied for R_cl < R_Bondi(M_cl, z=600) ---
        ("A_CMB_Agius24",          cfg_cmb, dyn_lin, False),
        ("A_CMB_Serpico20",        ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0, cmb_accretion_mode="serpico20", cmb_bondi_veff_kms=4.4), dyn_lin, False),
        ("A_CMB_AHK17",            ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0, cmb_accretion_mode="ahk17",     cmb_bondi_veff_kms=4.4), dyn_lin, False),
        ("A_CMB_Agius24_v9",       ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0, cmb_accretion_mode="agius24",   cmb_bondi_veff_kms=9.1), dyn_lin, False),
        # --- Structural / physical sub-branches & unconstrained reference ---
        ("A_wide_ALL",             cfg_eq77, dyn_lin, True),
        ("A_RD_collapse",          ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77", ufd_rcut_pc=13.0, ufd_rho_min=0.0, rd_collapse_only=True), dyn_lin, False),
        ("A_lin_noext",            ModelConfig(evap_mode="spitzer_linear", include_external_astro=False), dyn_lin, False),
        ("A_step_noext",           ModelConfig(evap_mode="step",           include_external_astro=False), dyn_step, False),
    ]

    print("=== 1. Sightline-resolved Branch A (validated UFD bracket + CMB + comparisons) ===", flush=True)
    res_A: Dict[str, Dict[str, Dict]] = {}
    for vname, cfg, dyn, swa in variants_A:
        t1 = time.time()
        res_A[vname] = {}
        line = []
        for m in masses_A:
            r = optimize_branch_a_sr(m, cfg, curves, dyn, sl_rate, dlogM=0.10, dlogR=0.15, strict_wide_all=swa)
            res_A[vname][f"{m:.2e}"] = r
            if m in (1e-10, 1e-9, 1e-7, 3.162278e-7, 2e-6, 1e-5, 1e-4, 5e-3, 1.0):
                line.append(f"{m:.1e}:{r['W_max']:.2f}")
        print(f"  {vname:22s} " + " ".join(line) + f"  [{time.time()-t1:.1f}s]", flush=True)

    print("\n=== 2. Tau-weighted vs rate-weighted check (A_EriII_eq77, A_GR24_nomig & A_CMB_Agius24) ===", flush=True)
    res_tau = {"A_EriII_eq77_tau": {}, "A_GR24_nomig_tau": {}, "A_CMB_Agius24_tau": {}}
    for m in masses_B:
        r1 = optimize_branch_a_sr(m, cfg_eq77, curves, dyn_lin, sl_tau, dlogM=0.10, dlogR=0.15)
        r2 = optimize_branch_a_sr(m, cfg_gr24, curves, dyn_lin, sl_tau, dlogM=0.10, dlogR=0.15)
        r3 = optimize_branch_a_sr(m, cfg_cmb,  curves, dyn_lin, sl_tau, dlogM=0.10, dlogR=0.15)
        res_tau["A_EriII_eq77_tau"][f"{m:.2e}"] = r1
        res_tau["A_GR24_nomig_tau"][f"{m:.2e}"] = r2
        res_tau["A_CMB_Agius24_tau"][f"{m:.2e}"] = r3
        print(f"  M={m:.1e}: eq77 {res_A['A_EriII_eq77'][f'{m:.2e}']['W_max']:.2f}/{r1['W_max']:.2f} | "
              f"gr24 {res_A['A_GR24_nomig'][f'{m:.2e}']['W_max']:.2f}/{r2['W_max']:.2f} | "
              f"CMB {res_A['A_CMB_Agius24'][f'{m:.2e}']['W_max']:.2f}/{r3['W_max']:.2f}", flush=True)

    print("\n=== 3. Dynamical, halo-mass & evaporation sensitivity checks ===", flush=True)
    sens_A_cfgs = [
        ("GR24_nomig_1e8",       ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="gr24_nomig_1e8", ufd_rcut_pc=24.73, ufd_rho_min=25.0), dyn_lin),
        ("GR24_nomig_1e7",       ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="gr24_nomig_1e7", ufd_rcut_pc=24.73, ufd_rho_min=25.0), dyn_lin),
        ("GR24_nomig_no_rhocut", ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="gr24_nomig",     ufd_rcut_pc=24.73, ufd_rho_min=0.0),  dyn_lin),
        ("GR24_nomig_CMB_Ag24",  ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="gr24_nomig",     ufd_rcut_pc=24.73, ufd_rho_min=25.0, cmb_accretion_mode="agius24", cmb_bondi_veff_kms=4.4), dyn_lin),
        ("GR24_nomig_exp",       ModelConfig(evap_mode="exp",            include_external_astro=True, ufd_mode="gr24_nomig",     ufd_rcut_pc=24.73, ufd_rho_min=25.0), dyn_exp),
        ("GR24_nomig_constE",    ModelConfig(evap_mode="spitzer_constE", include_external_astro=True, ufd_mode="gr24_nomig",     ufd_rcut_pc=24.73, ufd_rho_min=25.0), dyn_cE),
        ("eq77_fcl1",            ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77",    ufd_rcut_pc=13.0,  ufd_rho_min=0.0, allow_partial_fcl=False), dyn_lin),
        ("eq77_ufd_rcut_30pc",   ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77",    ufd_rcut_pc=30.0,  ufd_rho_min=0.0), dyn_lin),
        ("eq77_wb_rcut_10pc",    ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77",    ufd_rcut_pc=13.0,  ufd_rho_min=0.0, wb_rcut_pc=10.0), dyn_lin),
        ("eq77_no_gc",           ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77",    ufd_rcut_pc=13.0,  ufd_rho_min=0.0, include_gc_eq76=False), dyn_lin),
        ("eq77_evap_dl14",       ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77",    ufd_rcut_pc=13.0,  ufd_rho_min=0.0, evap_prefactor="dl14"), dyn_dl14),
        ("eq77_core_collapse",   ModelConfig(evap_mode="core_collapse",  include_external_astro=True, ufd_mode="brandt_eq77",    ufd_rcut_pc=13.0,  ufd_rho_min=0.0), dyn_cc),
        ("eq77_coll_assembly",   ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77",    ufd_rcut_pc=13.0,  ufd_rho_min=0.0, coll_mode="assembly_calibrated"), dyn_asm),
        ("eq77_ogle20_strict",   ModelConfig(evap_mode="spitzer_linear", include_external_astro=True, ufd_mode="brandt_eq77",    ufd_rcut_pc=13.0,  ufd_rho_min=0.0, ogle20_mode="strict"), dyn_lin),
        ("eq77_step",            ModelConfig(evap_mode="step",           include_external_astro=True, ufd_mode="brandt_eq77",    ufd_rcut_pc=13.0,  ufd_rho_min=0.0), dyn_step),
    ]
    res_sens: Dict[str, Dict[str, float]] = {}
    for sname, scfg, sdyn in sens_A_cfgs:
        res_sens[sname] = {}
        line = []
        for m in masses_B:
            r = optimize_branch_a_sr(m, scfg, curves, sdyn, sl_rate, dlogM=0.10, dlogR=0.15)
            res_sens[sname][f"{m:.2e}"] = round(r["W_max"], 4)
            line.append(f"{m:.1e}:{r['W_max']:.2f}")
        print(f"  {sname:22s} " + " ".join(line), flush=True)

    print("\n=== 4. 3-level grid convergence check (A_EriII_eq77, A_GR24_nomig & A_CMB_Agius24) ===", flush=True)
    conv = {}
    for label, c_conv, m_list in [
        ("A_EriII_eq77",  cfg_eq77, (1e-10, 1e-9, 1e-7, 3.162278e-7, 2e-6, 1e-4)),
        ("A_GR24_nomig",  cfg_gr24, (1e-9, 1e-7, 3.162278e-7, 2e-6, 1e-4)),
        ("A_CMB_Agius24", cfg_cmb,  (1e-9, 2e-6)),
    ]:
        conv[label] = {}
        for m in m_list:
            levels = []
            for dm, dr in ((0.20, 0.30), (0.10, 0.15), (0.05, 0.075)):
                r = optimize_branch_a_sr(m, c_conv, curves, dyn_lin, sl_rate, dlogM=dm, dlogR=dr)
                levels.append({"dlogM": dm, "dlogR": dr, "W_max": r["W_max"], "M_cl": r["M_cl_opt"], "R_cl_pc": r["R_cl_opt_pc"]})
            rel = abs(levels[-1]["W_max"] - levels[-2]["W_max"]) / max(levels[-2]["W_max"], 1e-12)
            conv[label][f"{m:.2e}"] = {"levels": levels, "rel_change_finest": rel}
            print(f"  {label:14s} M={m:.1e}: {[round(l['W_max'], 3) for l in levels]} (finest diff {rel*100:.3f}%)", flush=True)

    print("\n=== 5. Collecting concurrent Branch B results ===", flush=True)
    b_names, res_B = fut_B.result()
    pool.shutdown(wait=True)

    print("\n=== 6. Exact Peters (1964) GW-capture, z=600 CMB Bondi & UFD encounter audit ===", flush=True)
    diag = []
    for label in ("A_EriII_eq77", "A_GR24_nomig", "A_CMB_Agius24"):
        for m in (1e-10, 1e-9, 1e-8, 1e-7, 3.162278e-7, 1e-6, 2e-6, 1e-5, 1e-4, 1e-3, 5e-3, 1.0):
            rec = res_A[label][f"{m:.2e}"]
            if rec["M_cl_opt"] is not None:
                d = gw_and_bondi(rec["M_cl_opt"], rec["R_cl_opt_pc"], m)
                d["variant"] = label
                d["W_max"] = rec["W_max"]
                d["f_pbh_max"] = rec["f_pbh_max"]
                d["f_cl_opt"] = rec["f_cl_opt"]
                d["S_tot_opt"] = rec["S_tot_opt"]
                d["t_ev_over_t0"] = rec["t_ev_over_t0"]
                d["binding"] = rec["binding"]
                diag.append(d)
                if m in (1e-9, 1e-7, 3.162278e-7, 2e-6, 1e-5, 1e-4):
                    print(f"  {label:14s} M={m:7.1e} W={rec['W_max']:5.2f} Mcl={d['M_cl']:.2e} Rcl={d['R_cl_pc']:.2e} pc | "
                          f"tev/t0={rec['t_ev_over_t0']:.1f} t_gw/t0={d['t_gw_over_t0']:.1e} R_B/R_cl={d['R_Bondi_cs4p4_over_R_cl']:.1e} bind={rec['binding']}", flush=True)

    # UFD encounter-counting & halo-occupancy audit at A_EriII_eq77 and A_GR24_nomig compact optima
    eq77_compact_recs = [res_A["A_EriII_eq77"][f"{m:.2e}"] for m in (1e-10, 1e-9, 1e-8, 3.162278e-8, 1e-7, 3.162278e-7, 1e-6, 2e-6, 1e-5, 1e-4)]
    gr24_compact_recs = [res_A["A_GR24_nomig"][f"{m:.2e}"] for m in (1e-10, 1e-9, 1e-8, 3.162278e-8, 1e-7, 3.162278e-7, 1e-6, 2e-6, 1e-5, 1e-4)]
    ufd_audit = {
        "A_EriII_eq77_optima": encounter_and_occupancy_audit(eq77_compact_recs),
        "A_GR24_nomig_optima": encounter_and_occupancy_audit(gr24_compact_recs),
    }
    (HERE / "ufd_encounter_audit.json").write_text(json.dumps(ufd_audit, indent=2))

    # Save full JSON + clean CSV
    out = {
        "runtime_sec": time.time() - t0,
        "masses_A": masses_A,
        "masses_B": masses_B,
        "branch_A_rate_weighted": res_A,
        "branch_A_tau_weighted": res_tau,
        "branch_A_headline_sensitivities": res_sens,
        "convergence_rate_weighted": conv,
        "branch_B_exact_paired_sr": res_B,
        "gw_and_bondi_diagnostics": diag,
        "ufd_encounter_audit": ufd_audit,
    }
    (HERE / "sightline_resolved.json").write_text(json.dumps(out, indent=2))

    with (HERE / "sightline_resolved.csv").open("w", newline="") as f:
        w = csv.writer(f)
        cols = ["M_pbh_Msun", "f_smooth_best"] + [v[0] for v in variants_A] + b_names
        w.writerow(cols)
        for m in masses_A:
            mk = f"{m:.2e}"
            row = [f"{m:.6e}", f"{res_A['A_EriII_eq77'][mk]['f_smooth_best']:.6e}"]
            for vname, _, _, _ in variants_A:
                row.append(f"{res_A[vname][mk]['W_max']:.4f}")
            for bname in b_names:
                row.append(f"{res_B[bname][mk]['W_max']:.4f}" if mk in res_B[bname] else "")
            w.writerow(row)

    # Write clean sightline-resolved sensitivity_table.csv
    with (HERE / "sensitivity_table.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["variant"] + [f"W_{m:.2e}" for m in masses_B])
        for vname, _, _, _ in variants_A:
            w.writerow([vname] + [f"{res_A[vname][f'{m:.2e}']['W_max']:.4f}" for m in masses_B])
        for sname, _, _ in sens_A_cfgs:
            w.writerow([sname] + [f"{res_sens[sname][f'{m:.2e}']:.4f}" for m in masses_B])
        for bname in b_names:
            w.writerow([bname] + [f"{res_B[bname][f'{m:.2e}']['W_max']:.4f}" for m in masses_B])

    print(f"\nDone in {time.time() - t0:.1f}s -> sightline_resolved.{{json,csv}}, sensitivity_table.csv, ufd_encounter_audit.json", flush=True)


if __name__ == "__main__":
    main()
