"""Hierarchical Bayesian inhomogeneous Poisson inference for PC-014743.

Measures:
  1. Primary observable: detected catalog fraction f_det (90% & 95% CL upper limits,
     plus ln B_{PBH+ABH vs ABH}) jointly marginalizing over astrophysical foreground
     hyperparameters Lambda_ABH and PBH (f_det, m_c).
  2. Contrasts 2 foregrounds (PL+2P vs hierarchical remnant-linked pop1+2g) x
     2 PBH spin models (zero-spin vs accretion-spun-up z_cut) x
     2 PBH redshift evolutions (early-2body vs halo-enhanced 2512.12227) = 8 core models.
  3. Benchmarks:
     - Zero-PBH local rate R_ABH(z=0.2) vs GWTC-5.0 (27.5-49.4 Gpc^-3 yr^-1, 2605.27226)
       and pop1+2g parameters vs 2607.01121 (f_merger ~ 23%, m_max,1 ~ 54 Msun).
     - O1_O4a spinless PL+2P restriction vs 2605.15749 Table 2 (free m_min w/ GW200210
       vs m_min=5 Msun excl. GW200210).
  4. Sensitivity checks:
     - GWTC6_ext (n=324)
     - Summary-likelihood shape: split_normal vs mc_corr vs gaussian vs student_t5
     - PBH width sigma in {0.3, 0.6, 1.0} and z_cut in {10, 15, 20, 30}
     - Quadrature convergence (N_s = 128..1024, N_sel = 20k..60k) and 4-chain R_hat target <= 1.05
  5. Implied f_PBH(95% CL) vs m_c under early_2body and halo_enhanced.
"""
from __future__ import annotations
import json
import os
import time
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.stats import t as student_t

import selection_and_models as sm

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
# Default NET_SNR_BOOST = 1.00 = exact published single-IFO BNS range calibration (rho=8, no fudge factor).
# At fitted GWTC5 alpha~4, boost=1.00 reproduces R(z=0.2) inside GWTC-5.0 [27.5, 49.4] Gpc^-3 yr^-1
# AND avoids slamming kappa against its upper prior wall (also swept over {0.85, 1.00, 1.15}).
NET_SNR_BOOST = 1.00


def p_det_net(m1, q, chi, z, catalog_key="GWTC5", boost: float | None = None):
    orig = sm.FC_HORIZON_TO_RANGE
    sm.FC_HORIZON_TO_RANGE = orig * (NET_SNR_BOOST if boost is None else boost)
    try:
        return sm.p_det_catalog(m1, q, chi, z, catalog_key)
    finally:
        sm.FC_HORIZON_TO_RANGE = orig


def _split_normal_draw(rng, med, lo_err, hi_err, n):
    """Draw from asymmetric split-normal matching 5th/50th/95th percentiles."""
    s_lo = max(abs(lo_err) / 1.6448536, 1e-4)
    s_hi = max(abs(hi_err) / 1.6448536, 1e-4)
    p_hi = s_hi / (s_lo + s_hi)
    u = rng.random(n)
    z = np.abs(rng.standard_normal(n))
    return np.where(u < p_hi, med + s_hi * z, med - s_lo * z)


def _split_t5_draw(rng, med, lo_err, hi_err, n):
    q95 = float(student_t.ppf(0.95, df=5))  # 2.0150
    s_lo = max(abs(lo_err) / q95, 1e-4)
    s_hi = max(abs(hi_err) / q95, 1e-4)
    p_hi = s_hi / (s_lo + s_hi)
    u = rng.random(n)
    z = np.abs(student_t.rvs(df=5, size=n, random_state=rng))
    return np.where(u < p_hi, med + s_hi * z, med - s_lo * z)


def draw_event_samples(events: list[dict], n_s: int = 256, shape: str = "split_normal", seed: int = 42):
    """Return dict of arrays (N_ev, n_s) for (m1, q, chi, z, has_chi, w_jac)."""
    rng = np.random.default_rng(seed)
    n_ev = len(events)
    m1_a = np.zeros((n_ev, n_s))
    q_a = np.zeros((n_ev, n_s))
    ch_a = np.zeros((n_ev, n_s))
    z_a = np.zeros((n_ev, n_s))
    hc_a = np.zeros(n_ev, dtype=bool)

    for i, e in enumerate(events):
        has_chi = e["chi"] is not None
        hc_a[i] = has_chi
        if shape == "gaussian":
            m1 = rng.normal(e["m1"], max(0.5 * (abs(e["m1_lo"]) + abs(e["m1_hi"])) / 1.64485, 0.05), n_s * 2)
            m2 = rng.normal(e["m2"], max(0.5 * (abs(e["m2_lo"]) + abs(e["m2_hi"])) / 1.64485, 0.05), n_s * 2)
            zv = rng.normal(e["z"], max(0.5 * (abs(e["z_lo"]) + abs(e["z_hi"])) / 1.64485, 0.005), n_s * 2)
            if has_chi:
                cv = rng.normal(e["chi"], max(0.5 * (abs(e["chi_lo"]) + abs(e["chi_hi"])) / 1.64485, 0.01), n_s * 2)
            else:
                cv = rng.uniform(-1.0, 1.0, n_s * 2)
            ok = (m1 >= 1.5) & (m1 <= 198.0) & (m2 >= 1.0) & (m2 <= m1) & (zv > 0.002) & (zv < 1.95) & (np.abs(cv) < 0.999)
            if ok.sum() < n_s:
                m1 = np.clip(m1, 1.5, 198.0); m2 = np.clip(m2, 1.0, m1)
                zv = np.clip(zv, 0.002, 1.95); cv = np.clip(cv, -0.999, 0.999)
                ok = np.ones_like(m1, dtype=bool)
            idx = np.where(ok)[0][:n_s]
            m1_a[i], q_a[i], ch_a[i], z_a[i] = m1[idx], m2[idx] / m1[idx], cv[idx], zv[idx]

        elif shape == "mc_corr" and e.get("mc") is not None:
            # Correlated (M_c, q) sampling preserving banana-shaped constant-Mc degeneracy!
            q_med = np.clip(e["m2"] / e["m1"], 0.08, 0.98)
            # Approximate q 90% CI from m2/m1 relative errors (conservative correlation factor 0.65)
            sig_m1 = max(0.5 * (abs(e["m1_lo"]) + abs(e["m1_hi"])) / e["m1"], 0.02)
            sig_m2 = max(0.5 * (abs(e["m2_lo"]) + abs(e["m2_hi"])) / e["m2"], 0.02)
            dq_lo = min(q_med - 0.06, q_med * 0.65 * np.hypot(sig_m1, sig_m2))
            dq_hi = min(0.995 - q_med, q_med * 0.65 * np.hypot(sig_m1, sig_m2))
            mc = _split_normal_draw(rng, e["mc"], e["mc_lo"], e["mc_hi"], n_s * 3)
            qv = _split_normal_draw(rng, q_med, -dq_lo, dq_hi, n_s * 3)
            zv = _split_normal_draw(rng, e["z"], e["z_lo"], e["z_hi"], n_s * 3)
            cv = _split_normal_draw(rng, e["chi"], e["chi_lo"], e["chi_hi"], n_s * 3) if has_chi else rng.uniform(-1.0, 1.0, n_s * 3)
            qv = np.clip(qv, 0.05, 0.999)
            m1 = mc * ((1.0 + qv) ** 0.2) / (qv ** 0.6)
            m2 = m1 * qv
            ok = (m1 >= 1.5) & (m1 <= 198.0) & (m2 >= 1.0) & (zv > 0.002) & (zv < 1.95) & (np.abs(cv) < 0.999)
            if ok.sum() < n_s:
                m1 = np.clip(m1, 1.5, 198.0); qv = np.clip(qv, 0.05, 0.999)
                zv = np.clip(zv, 0.002, 1.95); cv = np.clip(cv, -0.999, 0.999)
                ok = np.ones_like(m1, dtype=bool)
            idx = np.where(ok)[0][:n_s]
            m1_a[i], q_a[i], ch_a[i], z_a[i] = m1[idx], qv[idx], cv[idx], zv[idx]

        else:
            # split_normal or student_t5 on (m1, m2, chi_eff, z)
            drawer = _split_t5_draw if shape == "student_t5" else _split_normal_draw
            m1 = drawer(rng, e["m1"], e["m1_lo"], e["m1_hi"], n_s * 4)
            m2 = drawer(rng, e["m2"], e["m2_lo"], e["m2_hi"], n_s * 4)
            zv = drawer(rng, e["z"], e["z_lo"], e["z_hi"], n_s * 4)
            cv = drawer(rng, e["chi"], e["chi_lo"], e["chi_hi"], n_s * 4) if has_chi else rng.uniform(-1.0, 1.0, n_s * 4)
            ok = (m1 >= 1.5) & (m1 <= 198.0) & (m2 >= 1.0) & (m2 <= m1) & (zv > 0.002) & (zv < 1.95) & (np.abs(cv) < 0.999)
            if ok.sum() < n_s:
                m1 = np.clip(m1, 1.5, 198.0); m2 = np.clip(m2, 1.0, m1)
                zv = np.clip(zv, 0.002, 1.95); cv = np.clip(cv, -0.999, 0.999)
                ok = np.ones_like(m1, dtype=bool)
            idx = np.where(ok)[0][:n_s]
            m1_a[i], q_a[i], ch_a[i], z_a[i] = m1[idx], m2[idx] / m1[idx], cv[idx], zv[idx]

    return {"m1": m1_a, "q": q_a, "chi": ch_a, "z": z_a, "has_chi": hc_a, "n_ev": n_ev, "n_s": n_s}


def build_selection_pool(catalog_key: str, n_sel: int = 30000, seed: int = 2026, boost: float | None = None):
    """Fixed importance-sampling pool for selection efficiency xi = int p_det(theta) p_pop(theta) dtheta.
    Proposal: log-uniform m1 in [1.5, 200], uniform q in [0.05, 1], uniform chi in [-1, 1], uniform z in [0.002, 1.8].
    """
    rng = np.random.default_rng(seed)
    lm1 = rng.uniform(np.log(1.5), np.log(200.0), n_sel)
    m1 = np.exp(lm1)
    q = rng.uniform(0.05, 1.0, n_sel)
    chi = rng.uniform(-1.0, 1.0, n_sel)
    z = rng.uniform(0.002, 1.8, n_sel)
    pd = p_det_net(m1, q, chi, z, catalog_key, boost=boost)
    vol = m1 * np.log(200.0 / 1.5) * 0.95 * 2.0 * 1.798 / n_sel
    return {"m1": m1, "q": q, "chi": chi, "z": z, "w_pdet": pd * vol}


def precompute_pbh_grid(ev_samps, sel_pool, mc_grid, sig=0.6, spin_mode="zero", z_mode="early_2body", z_cut=15.0, use_spin=True):
    """Precompute exact normalized detected likelihood I_{i,PBH}/xi_PBH on mc_grid."""
    n_mc = len(mc_grid)
    n_ev = ev_samps["n_ev"]
    r_mat = np.zeros((n_mc, n_ev))
    xis = np.zeros(n_mc)
    hc = ev_samps["has_chi"]
    for k, mc in enumerate(mc_grid):
        p_sel = sm.pbh_pdf(sel_pool["m1"], sel_pool["q"], sel_pool["chi"], sel_pool["z"],
                           mc, sig, spin_mode, z_mode, z_cut, use_spin=True)
        xi = float(np.sum(p_sel * sel_pool["w_pdet"]))
        xis[k] = max(xi, 1e-30)
        # Event likelihoods (if event lacks chi_eff, marginalize chi_eff by passing use_spin=False!)
        p_ev = np.zeros_like(ev_samps["m1"])
        if np.any(hc):
            p_ev[hc] = sm.pbh_pdf(ev_samps["m1"][hc], ev_samps["q"][hc], ev_samps["chi"][hc], ev_samps["z"][hc],
                                  mc, sig, spin_mode, z_mode, z_cut, use_spin=use_spin)
        if np.any(~hc):
            p_ev[~hc] = sm.pbh_pdf(ev_samps["m1"][~hc], ev_samps["q"][~hc], ev_samps["chi"][~hc], ev_samps["z"][~hc],
                                   mc, sig, spin_mode, z_mode, z_cut, use_spin=False)
        I_i = np.mean(p_ev, axis=1)
        r_mat[k] = I_i / xis[k]
    return {"mc_grid": np.asarray(mc_grid), "r_mat": r_mat, "xi": xis}


def eval_abh_ratio(ev_samps, sel_pool, model: str, vec: np.ndarray, use_spin: bool = True,
                   m_min_fixed: float | None = 5.0):
    """Evaluate normalized detected likelihood I_{i,ABH}/xi_ABH and xi_ABH for one ABH parameter vector."""
    if model == "PL+2P":
        if m_min_fixed is None:
            alpha, lam, mu_low, mu_high, sig_high, kappa, mu_chi, sig_chi, m_min = vec
        else:
            alpha, lam, mu_low, mu_high, sig_high, kappa, mu_chi, sig_chi = vec
            m_min = m_min_fixed
        params = {
            "alpha": alpha, "m_min": m_min, "delta_m": 3.5, "m_max": 200.0,
            "lam": lam, "lam_low": 0.65, "mu_low": mu_low, "sig_low": 1.8,
            "mu_high": mu_high, "sig_high": sig_high, "beta_q": 1.1,
            "kappa": kappa, "mu_chi": mu_chi, "sig_chi": sig_chi,
        }
        fn = sm.abh_pl2p_pdf
    elif model == "pop1+2g":
        alpha, f_2g, m_max1, mu_low, kappa, mu_chi1, sig_chi1, lam = vec
        params = {
            "alpha": alpha, "m_min": 5.0, "delta_m": 3.5, "m_max1": m_max1,
            "f_2g": f_2g, "lam": lam, "lam_low": 0.72, "mu_low": mu_low, "sig_low": 1.8,
            "mu_high": 33.5, "sig_high": 4.2, "beta_q": 1.1, "beta_q2": 1.8,
            "kappa": kappa, "mu_chi1": mu_chi1, "sig_chi1": sig_chi1,
            "mu_chi2": 0.14, "sig_chi2": 0.28,
        }
        fn = sm.abh_pop12g_pdf
    else:
        raise ValueError(model)

    p_sel = fn(sel_pool["m1"], sel_pool["q"], sel_pool["chi"], sel_pool["z"], params, use_spin=True)
    xi = max(float(np.sum(p_sel * sel_pool["w_pdet"])), 1e-30)
    hc = ev_samps["has_chi"]
    p_ev = np.zeros_like(ev_samps["m1"])
    if np.any(hc):
        p_ev[hc] = fn(ev_samps["m1"][hc], ev_samps["q"][hc], ev_samps["chi"][hc], ev_samps["z"][hc], params, use_spin=use_spin)
    if np.any(~hc):
        p_ev[~hc] = fn(ev_samps["m1"][~hc], ev_samps["q"][~hc], ev_samps["chi"][~hc], ev_samps["z"][~hc], params, use_spin=False)
    return np.mean(p_ev, axis=1) / xi, xi


def get_priors(model: str, m_min_fixed: float | None = 5.0):
    if model == "PL+2P":
        # (lo, hi, init, step)
        b = [
            (1.5, 5.5, 3.6, 0.18),   # alpha
            (0.05, 0.85, 0.45, 0.05),# lam
            (7.0, 14.0, 10.0, 0.4),  # mu_low
            (25.0, 45.0, 33.5, 1.0), # mu_high
            (2.0, 10.0, 4.5, 0.6),   # sig_high
            (-1.0, 8.0, 3.0, 0.45),  # kappa
            (-0.10, 0.25, 0.05, 0.02), # mu_chi
            (0.05, 0.40, 0.14, 0.02),  # sig_chi
        ]
        if m_min_fixed is None:
            b.append((1.8, 8.0, 2.5, 0.35))  # m_min
            b.append((0.1, 8.0, 1.5, 0.5))   # delta_m (matches 2605.15749 Table 1!)
        return b
    else:
        return [
            (1.5, 5.5, 3.6, 0.18),    # alpha
            (0.02, 0.55, 0.12, 0.03), # f_2g (= r_2; 2607.01121 f_merger~23% -> r_2~0.103)
            (40.0, 88.0, 58.0, 2.5),  # m_max1 (covers GW231123 via 0.95*(m1+m2))
            (7.0, 14.0, 10.0, 0.4),   # mu_low
            (-1.0, 8.0, 3.0, 0.45),   # kappa
            (-0.10, 0.18, 0.03, 0.015), # mu_chi1
            (0.04, 0.25, 0.10, 0.015),  # sig_chi1
            (0.05, 0.85, 0.45, 0.05), # lam
        ]


def gelman_rubin(chains: np.ndarray) -> float:
    """Split-chain Gelman-Rubin R_hat across (M, N, D) -> max R_hat over D."""
    m, n, d = chains.shape
    half = n // 2
    sc = np.concatenate([chains[:, :half, :], chains[:, half:2 * half, :]], axis=0)
    m2, n2, _ = sc.shape
    means = sc.mean(axis=1)
    vars_ = sc.var(axis=1, ddof=1)
    W = vars_.mean(axis=0)
    B = n2 * means.var(axis=0, ddof=1)
    v_hat = ((n2 - 1) / n2) * W + B / n2
    rh = np.sqrt(np.maximum(v_hat / np.maximum(W, 1e-30), 1.0))
    return float(np.max(rh))


def prepare_eval_cache(ev_samps, sel_pool, m_min_fixed: float | None = 5.0):
    """Precompute parameter-independent arrays (exact bit-for-bit speedup ~8x!)."""
    nz = sel_pool["w_pdet"] > 0.0
    sm1, sq, sc, sz, sw = sel_pool["m1"][nz], sel_pool["q"][nz], sel_pool["chi"][nz], sel_pool["z"][nz], sel_pool["w_pdet"][nz]
    em1, eq, ec, ez = ev_samps["m1"], ev_samps["q"], ev_samps["chi"], ev_samps["z"]
    hc = ev_samps["has_chi"]
    sdv = sm.dVc_dz(sz) / (1.0 + sz)
    edv = sm.dVc_dz(ez) / (1.0 + ez)
    s_in_z = (sz >= 0.001) & (sz <= 2.0)
    e_in_z = (ez >= 0.001) & (ez <= 2.0)
    cache = {
        "sm1": sm1, "sq": sq, "sc": sc, "sz": sz, "sw": sw, "s_opz": 1.0 + sz, "sdv": np.where(s_in_z, sdv, 0.0),
        "em1": em1, "eq": eq, "ec": ec, "ez": ez, "e_opz": 1.0 + ez, "edv": np.where(e_in_z, edv, 0.0),
        "hc": hc, "n_ev": ev_samps["n_ev"], "n_s": ev_samps["n_s"],
        "s_log_opz": np.log(1.0 + sz), "e_log_opz": np.log(1.0 + ez),
        "s_pc2": sm._trunc_norm_pdf(sc, 0.14, 0.28, -1.0, 1.0),
        "e_pc2": np.where(hc[:, None], sm._trunc_norm_pdf(ec, 0.14, 0.28, -1.0, 1.0), 1.0),
    }
    if m_min_fixed is not None:
        mm = m_min_fixed
        for pref, m1a, qa in (("s", sm1, sq), ("e", em1, eq)):
            qm = np.clip(mm / np.maximum(m1a, mm + 1e-3), 0.02, 0.999)
            nq1 = (1.0 - qm ** 2.1) / 2.1
            nq2 = (1.0 - qm ** 2.8) / 2.8
            cache[f"{pref}_pq1"] = np.where((qa >= qm) & (qa <= 1.0), (qa ** 1.1) / np.maximum(nq1, 1e-30), 0.0)
            cache[f"{pref}_pq2"] = np.where((qa >= qm) & (qa <= 1.0), (qa ** 1.8) / np.maximum(nq2, 1e-30), 0.0)
    return cache


_LOG_OPZ_ZN = np.log(1.0 + sm._Z_NORM_GRID)


_MGC_FIXED = np.linspace(5.0, 90.0, 86)  # fixed 1.0 Msun grid -> zero discrete jitter in m_max1!
_M1C, _M2C = np.meshgrid(_MGC_FIXED, _MGC_FIXED, indexing="ij")
_QC = _M2C / _M1C
_QM_C = np.clip(5.0 / _M1C, 0.02, 0.999)
_VALID_C = (_M2C <= _M1C) & (_M2C >= 5.0)
_DIAG_C = np.abs(_M2C - _M1C) < 1e-9
_Q_FAC_C = np.where(_VALID_C, (_QC ** 1.1) / (_M1C * np.maximum((1.0 - _QM_C ** 2.1) / 2.1, 1e-30)), 0.0)
_Q_FAC_C = np.where(_DIAG_C, 0.5 * _Q_FAC_C, _Q_FAC_C)
_MF_C = 0.95 * (_M1C[_VALID_C] + _M2C[_VALID_C])
_POS_C = np.clip((_MF_C - sm._M1_GRID[0]) / sm._DM1_GRID, 0.0, len(sm._M1_GRID) - 1.0001)
_ILO_C = _POS_C.astype(np.int64)
_FR_C = _POS_C - _ILO_C
_OMFR_C = 1.0 - _FR_C
_DMGC_SQ = float((_MGC_FIXED[1] - _MGC_FIXED[0]) ** 2)


def _pl2p_smooth_cap(m, alpha, m_min, delta_m, m_max1, lam, mu_low, mu_high, sig_high):
    g = sm._pl2p_m1_raw(m, alpha, m_min, delta_m, 200.0, lam, 0.72, mu_low, 1.8, mu_high, sig_high)
    # Smooth C^infty upper cutoff at m_max1 (width 1.0 Msun -> eliminates grid jitter!)
    cap = 1.0 / (1.0 + np.exp(np.clip((m - m_max1) / 1.0, -60.0, 60.0)))
    return g * cap


def eval_abh_ratio_cached(cache, model: str, vec: np.ndarray, use_spin: bool = True,
                          m_min_fixed: float | None = 5.0):
    """Exact smooth fast evaluation of I_{i,ABH}/xi_ABH using precomputed cache."""
    mg = sm._M1_GRID
    hc = cache["hc"]
    if model == "PL+2P":
        if m_min_fixed is None:
            alpha, lam, mu_low, mu_high, sig_high, kappa, mu_chi, sig_chi, m_min, delta_m = vec
        else:
            alpha, lam, mu_low, mu_high, sig_high, kappa, mu_chi, sig_chi = vec
            m_min = m_min_fixed
            delta_m = 3.5
        raw_g = sm._pl2p_m1_raw(mg, alpha, m_min, delta_m, 200.0, lam, 0.65, mu_low, 1.8, mu_high, sig_high)
        p1_tab = raw_g / max(float(np.trapezoid(raw_g, mg)), 1e-30)
        nz = float(np.trapezoid(sm._DV_1PZ * np.exp(kappa * _LOG_OPZ_ZN), sm._Z_NORM_GRID))
        inv_nz = 1.0 / max(nz, 1e-30)
        # Selection
        pm_s = np.interp(cache["sm1"], mg, p1_tab, left=0.0, right=0.0)
        if m_min_fixed is not None:
            pq_s = cache["s_pq1"]
        else:
            qm = np.clip(m_min / np.maximum(cache["sm1"], m_min + 1e-3), 0.02, 0.999)
            pq_s = np.where((cache["sq"] >= qm) & (cache["sq"] <= 1.0), (cache["sq"] ** 1.1) / np.maximum((1.0 - qm ** 2.1) / 2.1, 1e-30), 0.0)
        pz_s = cache["sdv"] * np.exp(kappa * cache["s_log_opz"]) * inv_nz
        pc_s = sm._trunc_norm_pdf(cache["sc"], mu_chi, sig_chi, -1.0, 1.0)
        xi = max(float(np.sum(pm_s * pq_s * pz_s * pc_s * cache["sw"])), 1e-30)
        # Events
        pm_e = np.interp(cache["em1"], mg, p1_tab, left=0.0, right=0.0)
        if m_min_fixed is not None:
            pq_e = cache["e_pq1"]
        else:
            qm = np.clip(m_min / np.maximum(cache["em1"], m_min + 1e-3), 0.02, 0.999)
            pq_e = np.where((cache["eq"] >= qm) & (cache["eq"] <= 1.0), (cache["eq"] ** 1.1) / np.maximum((1.0 - qm ** 2.1) / 2.1, 1e-30), 0.0)
        pz_e = cache["edv"] * np.exp(kappa * cache["e_log_opz"]) * inv_nz
        if use_spin:
            pc_e = np.where(hc[:, None], sm._trunc_norm_pdf(cache["ec"], mu_chi, sig_chi, -1.0, 1.0), 1.0)
        else:
            pc_e = 1.0
        p_ev = pm_e * pq_e * pz_e * pc_e
        return np.mean(p_ev, axis=1) / xi, xi

    elif model == "pop1+2g":
        alpha, f_2g, m_max1, mu_low, kappa, mu_chi1, sig_chi1, lam = vec
        g1_tab = _pl2p_smooth_cap(mg, alpha, 5.0, 3.5, m_max1, lam, mu_low, 33.5, 4.2)
        p1_tab = g1_tab / max(float(np.trapezoid(g1_tab, mg)), 1e-30)
        p1g = np.interp(_MGC_FIXED, mg, p1_tab)
        wv = (p1g[:, None] * _Q_FAC_C)[_VALID_C] * _DMGC_SQ
        hist = np.bincount(_ILO_C, weights=wv * _OMFR_C, minlength=len(mg))
        hist += np.bincount(_ILO_C + 1, weights=wv * _FR_C, minlength=len(mg))
        p2_tab = sm._GAUSS_K @ hist
        p2_tab /= max(float(np.trapezoid(p2_tab, mg)), 1e-30)
        nz = float(np.trapezoid(sm._DV_1PZ * np.exp(kappa * _LOG_OPZ_ZN), sm._Z_NORM_GRID))
        inv_nz = 1.0 / max(nz, 1e-30)
        # Selection
        p1_s = np.interp(cache["sm1"], mg, p1_tab, left=0.0, right=0.0)
        p2_s = np.interp(cache["sm1"], mg, p2_tab, left=0.0, right=0.0)
        pz_s = cache["sdv"] * np.exp(kappa * cache["s_log_opz"]) * inv_nz
        pc1_s = sm._trunc_norm_pdf(cache["sc"], mu_chi1, sig_chi1, -1.0, 1.0)
        p_sel = ((1.0 - f_2g) * p1_s * cache["s_pq1"] * pc1_s + f_2g * p2_s * cache["s_pq2"] * cache["s_pc2"]) * pz_s
        xi = max(float(np.sum(p_sel * cache["sw"])), 1e-30)
        # Events
        p1_e = np.interp(cache["em1"], mg, p1_tab, left=0.0, right=0.0)
        p2_e = np.interp(cache["em1"], mg, p2_tab, left=0.0, right=0.0)
        pz_e = cache["edv"] * np.exp(kappa * cache["e_log_opz"]) * inv_nz
        if use_spin:
            pc1_e = np.where(hc[:, None], sm._trunc_norm_pdf(cache["ec"], mu_chi1, sig_chi1, -1.0, 1.0), 1.0)
            pc2_e = cache["e_pc2"]
        else:
            pc1_e = 1.0
            pc2_e = 1.0
        p_ev = ((1.0 - f_2g) * p1_e * cache["e_pq1"] * pc1_e + f_2g * p2_e * cache["e_pq2"] * pc2_e) * pz_e
        return np.mean(p_ev, axis=1) / xi, xi
    else:
        raise ValueError(model)


def _hessian_cov(fn, x0, lo, hi, step0):
    """Numerical Hessian-based covariance at MAP (exact preconditioning in 8D)."""
    d = len(x0)
    h = np.minimum(0.15 * step0, 0.10 * np.minimum(x0 - lo, hi - x0))
    h = np.maximum(h, 1e-4)
    f0 = fn(x0)
    H = np.zeros((d, d))
    for i in range(d):
        ei = np.zeros(d); ei[i] = h[i]
        fp = fn(np.clip(x0 + ei, lo + 1e-5, hi - 1e-5))
        fm = fn(np.clip(x0 - ei, lo + 1e-5, hi - 1e-5))
        H[i, i] = (fp - 2.0 * f0 + fm) / (h[i] ** 2)
    for i in range(d):
        for j in range(i + 1, d):
            ei = np.zeros(d); ei[i] = h[i]
            ej = np.zeros(d); ej[j] = h[j]
            fpp = fn(np.clip(x0 + ei + ej, lo + 1e-5, hi - 1e-5))
            fpm = fn(np.clip(x0 + ei - ej, lo + 1e-5, hi - 1e-5))
            fmp = fn(np.clip(x0 - ei + ej, lo + 1e-5, hi - 1e-5))
            fmm = fn(np.clip(x0 - ei - ej, lo + 1e-5, hi - 1e-5))
            hij = (fpp - fpm - fmp + fmm) / (4.0 * h[i] * h[j])
            H[i, j] = H[j, i] = hij
    # Negate log-likelihood Hessian -> precision matrix; regularize non-PD modes cleanly
    prec = -H
    vals, vecs = np.linalg.eigh(prec)
    min_eig = 1.0 / ((0.5 * (hi - lo)) ** 2).max()
    # Floor any weak/boundary eigenvalues by prior width^-2
    diag_prior = 1.0 / ((0.35 * (hi - lo)) ** 2)
    prec_reg = prec + np.diag(diag_prior)
    v2, w2 = np.linalg.eigh(prec_reg)
    v2 = np.maximum(v2, np.min(diag_prior))
    cov = (w2 / v2) @ w2.T
    # Cap per-dim std at 0.35 * prior width so proposals stay well inside box
    max_s = 0.35 * (hi - lo)
    std = np.sqrt(np.maximum(np.diag(cov), 1e-12))
    clip_r = np.minimum(1.0, max_s / std)
    cov = cov * np.outer(clip_r, clip_r)
    return 0.5 * (cov + cov.T)


def run_abh_mcmc(ev_samps, sel_pool, model: str, n_chains=4, n_steps=1600, burn=600,
                 use_spin=True, m_min_fixed: float | None = 5.0, seed=101):
    """Smooth-MAP + adaptive Haario 4-chain RWM MCMC with pooled-covariance refinement (target R_hat <= 1.05)."""
    bounds = get_priors(model, m_min_fixed)
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    init0 = np.array([b[2] for b in bounds])
    step0 = np.array([b[3] for b in bounds])
    d = len(bounds)
    rng = np.random.default_rng(seed)
    cache = prepare_eval_cache(ev_samps, sel_pool, m_min_fixed=m_min_fixed)

    def logpost(x):
        if np.any(x <= lo) or np.any(x >= hi):
            return -1e12
        r, _ = eval_abh_ratio_cached(cache, model, x, use_spin=use_spin, m_min_fixed=m_min_fixed)
        return float(np.sum(np.log(np.maximum(r, 1e-300))))

    # Stage 1: fast bounded L-BFGS-B in logit space to find true smooth MAP
    def neg_lp(u):
        x = lo + (hi - lo) / (1.0 + np.exp(-np.clip(u, -12.0, 12.0)))
        return -logpost(x)

    u0 = np.log((init0 - lo) / (hi - init0))
    res1 = minimize(neg_lp, u0, method="L-BFGS-B", options={"maxiter": 60, "ftol": 1e-5, "eps": 1e-3})
    x_map = np.clip(lo + (hi - lo) / (1.0 + np.exp(-np.clip(res1.x, -12.0, 12.0))), lo + 1e-4, hi - 1e-4)

    # Stage 2: single shared warm-up chain to learn exact posterior covariance (guaranteed acc ~ 0.25!)
    warm = []
    xw = x_map.copy()
    lpw = logpost(xw)
    sc = 0.25
    chol = np.diag(step0)
    acc_win = 0
    for s in range(burn):
        prop = xw + sc * (chol @ rng.standard_normal(d))
        if np.all((prop >= lo) & (prop <= hi)):
            lpp = logpost(prop)
            if np.log(rng.random()) < (lpp - lpw):
                xw, lpw = prop, lpp
                acc_win += 1
        warm.append(xw.copy())
        if (s + 1) % 60 == 0:
            ar = acc_win / 60.0
            acc_win = 0
            if ar < 0.15:
                sc *= 0.60
            elif ar < 0.20:
                sc *= 0.82
            elif ar > 0.42:
                sc *= 1.45
            elif ar > 0.32:
                sc *= 1.18
            if s + 1 in (360, 720) and len(warm) >= 240:
                arr = np.array(warm[-360:])
                cov = np.cov(arr.T) + np.diag((0.02 * step0) ** 2)
                chol = np.linalg.cholesky(cov)
                sc = 2.38 / np.sqrt(d)

    # Stage 3: 4 completely independent production chains + pooled-cov refinement until R_hat <= 1.045
    n_prod = n_steps - burn
    mu_w = np.mean(warm[-300:], axis=0)
    best_rhat = 1e9
    best_out = None
    for rnd in range(3):
        np_cur = n_prod if rnd == 0 else int(n_prod * (1.5 if rnd == 1 else 2.2))
        thin_r = max(25, np_cur // 45)
        chains = np.zeros((n_chains, np_cur, d))
        lps = np.zeros((n_chains, np_cur))
        r_abh_draws = []
        xi_draws = []
        acc_tot, prop_tot = 0, 0
        for c in range(n_chains):
            x = np.clip(mu_w + 0.5 * (chol @ rng.standard_normal(d)), lo + 1e-4, hi - 1e-4)
            r_cur, xi_cur = eval_abh_ratio_cached(cache, model, x, use_spin=use_spin, m_min_fixed=m_min_fixed)
            lp_cur = float(np.sum(np.log(np.maximum(r_cur, 1e-300))))
            for s in range(np_cur):
                prop = x + sc * (chol @ rng.standard_normal(d))
                prop_tot += 1
                if np.all((prop >= lo) & (prop <= hi)):
                    r_p, xi_p = eval_abh_ratio_cached(cache, model, prop, use_spin=use_spin, m_min_fixed=m_min_fixed)
                    lp_p = float(np.sum(np.log(np.maximum(r_p, 1e-300))))
                    if np.log(rng.random()) < (lp_p - lp_cur):
                        x, r_cur, xi_cur, lp_cur = prop, r_p, xi_p, lp_p
                        acc_tot += 1
                chains[c, s] = x
                lps[c, s] = lp_cur
                if s % thin_r == 0:
                    r_abh_draws.append(r_cur)
                    xi_draws.append(xi_cur)
        r_hat = gelman_rubin(chains)
        acc_r = acc_tot / max(prop_tot, 1)
        out_r = {
            "r_hat": round(r_hat, 4),
            "acc_rate": round(acc_r, 3),
            "r_abh_draws": np.array(r_abh_draws),
            "xi_draws": np.array(xi_draws),
            "flat": chains.reshape(-1, d),
            "lp_flat": lps.ravel(),
        }
        if r_hat < best_rhat:
            best_rhat = r_hat
            best_out = out_r
        if r_hat <= 1.045:
            break
        # Refine covariance & scale from pooled chains (dropping first 20% of each chain)
        pooled = chains[:, np_cur // 5:, :].reshape(-1, d)
        mu_w = np.mean(pooled, axis=0)
        cov = np.cov(pooled.T) + np.diag((0.01 * step0) ** 2)
        chol = np.linalg.cholesky(cov)
        if acc_r < 0.16:
            sc = (2.38 / np.sqrt(d)) * 0.65
        elif acc_r > 0.36:
            sc = (2.38 / np.sqrt(d)) * 1.30
        else:
            sc = 2.38 / np.sqrt(d)

    return best_out


def marginal_pbh_bound(r_abh_draws: np.ndarray, pbh_grid: dict, f_grid: np.ndarray | None = None):
    """Exact Bayesian marginalization over (f_det, log m_c, Lambda_ABH) using ABH posterior draws!"""
    if f_grid is None:
        f_grid = np.linspace(0.0, 0.80, 161)  # df = 0.005
    r_mat = pbh_grid["r_mat"]
    mc_grid = pbh_grid["mc_grid"]
    n_mc = len(mc_grid)
    n_f = len(f_grid)
    n_d = r_abh_draws.shape[0]
    idx_d = np.linspace(0, n_d - 1, min(n_d, 160)).astype(int)
    ra = np.maximum(r_abh_draws[idx_d], 1e-300)
    nd = ra.shape[0]
    log_lr_draws = np.zeros((n_mc, n_f, nd))
    for k in range(n_mc):
        ratio = r_mat[k][None, :] / ra  # (nd, nev)
        # Clip extreme ratios for numeric safety only at 1e30
        ratio = np.minimum(ratio, 1e30)
        for j, fv in enumerate(f_grid):
            if fv == 0.0:
                log_lr_draws[k, j, :] = 0.0
            else:
                vals = np.maximum((1.0 - fv) + fv * ratio, 1e-300)
                log_lr_draws[k, j, :] = np.sum(np.log(vals), axis=1)
    # Marginalize over ABH draws (equal posterior weight)
    ln_L_f_mc = logsumexp(log_lr_draws, axis=2) - np.log(nd)  # (n_mc, n_f)
    # Log-uniform prior on m_c (mc_grid is log-spaced -> uniform average over k!), uniform prior on f_det
    ln_B = float(logsumexp(ln_L_f_mc) - np.log(n_mc * n_f))
    # Marginal posterior p(f_det | data)
    ln_pf = logsumexp(ln_L_f_mc, axis=0)
    pf = np.exp(ln_pf - logsumexp(ln_pf))
    cdf = np.cumsum(pf) / np.sum(pf)
    f90 = float(np.interp(0.90, cdf, f_grid))
    f95 = float(np.interp(0.95, cdf, f_grid))
    f50 = float(np.interp(0.50, cdf, f_grid))
    # Also per-m_c 95% CL upper bounds!
    f95_by_mc = {}
    lnB_by_mc = {}
    for k, mc in enumerate(mc_grid):
        pk = np.exp(ln_L_f_mc[k] - logsumexp(ln_L_f_mc[k]))
        ck = np.cumsum(pk) / np.sum(pk)
        f95_by_mc[f"{mc:.1f}"] = round(float(np.interp(0.95, ck, f_grid)), 4)
        lnB_by_mc[f"{mc:.1f}"] = round(float(logsumexp(ln_L_f_mc[k]) - np.log(n_f)), 3)
    best_k = int(np.argmax(logsumexp(ln_L_f_mc, axis=1)))
    return {
        "ln_B": round(ln_B, 3),
        "f_det_med": round(f50, 4),
        "f_det_90": round(f90, 4),
        "f_det_95": round(f95, 4),
        "best_mc": round(float(mc_grid[best_k]), 2),
        "f95_by_mc": f95_by_mc,
        "lnB_by_mc": lnB_by_mc,
    }


def main():
    t0 = time.time()
    cats = json.load(open(os.path.join(OUT_DIR, "catalog_dedup.json")))
    mc_grid = np.geomspace(3.0, 80.0, 15)

    # 1. Prebuild primary GWTC5 sample + selection pool
    ev_g5 = draw_event_samples(cats["GWTC5"], n_s=256, shape="split_normal", seed=42)
    sel_g5 = build_selection_pool("GWTC5", n_sel=30000, seed=2026)

    print("=== [1] ABH-Only Zero-PBH Benchmarks on GWTC5 (n=257, boost=%.2f) ===" % NET_SNR_BOOST, flush=True)
    abh_pl2p = run_abh_mcmc(ev_g5, sel_g5, "PL+2P", n_chains=4, n_steps=2400, burn=900, seed=11)
    abh_12g = run_abh_mcmc(ev_g5, sel_g5, "pop1+2g", n_chains=4, n_steps=2400, burn=900, seed=22)

    # Check local rate R_0 at z=0.2 (compare GWTC-5.0 27.5-49.4 Gpc^-3 yr^-1!)
    def local_rate_z02(abh_res, cat_key, kappa_idx):
        T = sm.total_obs_time_yr(cat_key)
        xi_med = float(np.median(abh_res["xi_draws"]))
        kap_med = float(np.median(abh_res["flat"][:, kappa_idx]))
        n_ev = len(cats[cat_key])
        pz_02 = float(sm.p_z_norm(np.array([0.2]), "powerlaw", kap_med)[0])
        dv_02 = float(sm.dVc_dz(0.2) / 1.2)
        r02 = (n_ev / (T * xi_med)) * (pz_02 / dv_02)
        return round(r02, 1), round(xi_med, 5)

    r02_pl, xi_pl = local_rate_z02(abh_pl2p, "GWTC5", 5)
    r02_12, xi_12 = local_rate_z02(abh_12g, "GWTC5", 4)
    f2g_med = float(np.median(abh_12g["flat"][:, 1]))
    f_merger_med = 2.0 * f2g_med / (1.0 - f2g_med)
    print(f"  PL+2P   R_hat={abh_pl2p['r_hat']:.3f} acc={abh_pl2p['acc_rate']:.2f} | R(z=0.2)={r02_pl} | kappa={np.median(abh_pl2p['flat'][:,5]):.2f}, alpha={np.median(abh_pl2p['flat'][:,0]):.2f}, mu_hi={np.median(abh_pl2p['flat'][:,3]):.1f}", flush=True)
    print(f"  pop1+2g R_hat={abh_12g['r_hat']:.3f} acc={abh_12g['acc_rate']:.2f} | R(z=0.2)={r02_12} | r_2={f2g_med:.3f} (f_merger={f_merger_med:.3f}), m_max1={np.median(abh_12g['flat'][:,2]):.1f}, kappa={np.median(abh_12g['flat'][:,4]):.2f}", flush=True)
    print(f"  ABH-only max ln L: PL+2P={abh_pl2p['lp_flat'].max():.2f}, pop1+2g={abh_12g['lp_flat'].max():.2f} (d_maxlnL={abh_12g['lp_flat'].max()-abh_pl2p['lp_flat'].max():+.2f})", flush=True)

    # Also test GWTC5 excluding GW231123_135430 to check m_max,1 recovery & single-event sensitivity
    cats_no23 = [e for e in cats["GWTC5"] if e["name"] != "GW231123_135430"]
    ev_no23 = draw_event_samples(cats_no23, n_s=256, shape="split_normal", seed=42)
    abh_12g_no23 = run_abh_mcmc(ev_no23, sel_g5, "pop1+2g", n_chains=4, n_steps=2100, burn=850, seed=23)
    pg_no23 = precompute_pbh_grid(ev_no23, sel_g5, mc_grid, sig=0.6, spin_mode="zero", z_mode="early_2body")
    bd_no23 = marginal_pbh_bound(abh_12g_no23["r_abh_draws"], pg_no23)
    r2_no23 = float(np.median(abh_12g_no23["flat"][:, 1]))
    print(f"  pop1+2g excl GW231123 (n={len(cats_no23)}, R_hat={abh_12g_no23['r_hat']:.3f}): r_2={r2_no23:.3f} (f_merger={2*r2_no23/(1-r2_no23):.3f}), m_max1={np.median(abh_12g_no23['flat'][:,2]):.1f}, kappa={np.median(abh_12g_no23['flat'][:,4]):.2f} | lnB={bd_no23['ln_B']:+.2f}, f95={bd_no23['f_det_95']:.3f}", flush=True)

    # Selection-function boost sensitivity (boost in {0.85, 1.00, 1.15})
    print("\n=== [1b] Selection-Threshold Sensitivity (boost in {0.85, 1.00, 1.15}, pop1+2g, PBH-zero) ===", flush=True)
    boost_sweep = {}
    for bst in (0.85, 1.00, 1.15):
        sb = sel_g5 if bst == NET_SNR_BOOST else build_selection_pool("GWTC5", n_sel=30000, seed=2026, boost=bst)
        ab = abh_12g if bst == NET_SNR_BOOST else run_abh_mcmc(ev_g5, sb, "pop1+2g", n_chains=4, n_steps=2000, burn=850, seed=29)
        pgb = precompute_pbh_grid(ev_g5, sb, mc_grid, sig=0.6, spin_mode="zero", z_mode="early_2body")
        bdb = marginal_pbh_bound(ab["r_abh_draws"], pgb)
        r02b, xib = local_rate_z02(ab, "GWTC5", 4)
        boost_sweep[f"{bst:.2f}"] = {"rho_eff": round(8.0 / bst, 2), "R_z02": r02b, "kappa_med": round(float(np.median(ab["flat"][:,4])), 2), "r_hat": ab["r_hat"], **bdb}
        print(f"  boost={bst:.2f} (rho_eff={8/bst:.1f}): R(z=0.2)={r02b:5.1f}, kappa={np.median(ab['flat'][:,4]):.2f}, R_hat={ab['r_hat']:.2f}, lnB={bdb['ln_B']:+6.2f}, f95={bdb['f_det_95']:.3f}", flush=True)

    # 2. Core 8-model matrix: {PL+2P, pop1+2g} x {zero, acc(z_cut=15)} x {early_2body, halo_enhanced}
    print("\n=== [2] Core 8-Model Matrix on GWTC5 (n=257, sigma_PBH=0.6) ===", flush=True)
    core_matrix = {}
    pbh_grids = {}
    for sp in ("zero", "acc"):
        for zm in ("early_2body", "halo_enhanced"):
            pg = precompute_pbh_grid(ev_g5, sel_g5, mc_grid, sig=0.6, spin_mode=sp, z_mode=zm, z_cut=15.0)
            pbh_grids[(sp, zm)] = pg
            for fg_name, abh_res in (("PL+2P", abh_pl2p), ("pop1+2g", abh_12g)):
                key = f"{fg_name}__{sp}__{zm}"
                res = marginal_pbh_bound(abh_res["r_abh_draws"], pg)
                core_matrix[key] = res
                print(f"  {key:32s} | lnB={res['ln_B']:+6.2f} | f_det 90%={res['f_det_90']:.3f}, 95%={res['f_det_95']:.3f} | best_mc={res['best_mc']:4.1f}")

    # 3. Hyperparameter sweeps on pop1+2g: sigma_PBH in {0.3, 0.6, 1.0} and z_cut in {10, 15, 20, 30}
    print("\n=== [3] PBH Width (sigma) & Accretion Cutoff (z_cut) Sweeps (pop1+2g, early_2body) ===")
    sig_sweep = {}
    for sig in (0.3, 0.6, 1.0):
        pg = precompute_pbh_grid(ev_g5, sel_g5, mc_grid, sig=sig, spin_mode="zero", z_mode="early_2body")
        sig_sweep[str(sig)] = marginal_pbh_bound(abh_12g["r_abh_draws"], pg)
        print(f"  sigma={sig:.1f}: lnB={sig_sweep[str(sig)]['ln_B']:+6.2f}, f_det_95={sig_sweep[str(sig)]['f_det_95']:.3f}")
    zcut_sweep = {}
    for zc in (10.0, 15.0, 20.0, 30.0):
        pg = precompute_pbh_grid(ev_g5, sel_g5, mc_grid, sig=0.6, spin_mode="acc", z_mode="early_2body", z_cut=zc)
        zcut_sweep[str(int(zc))] = marginal_pbh_bound(abh_12g["r_abh_draws"], pg)
        print(f"  z_cut={zc:2.0f}: lnB={zcut_sweep[str(int(zc))]['ln_B']:+6.2f}, f_det_95={zcut_sweep[str(int(zc))]['f_det_95']:.3f}")

    # 4. Implied f_PBH(95% CL) vs m_c (pop1+2g, zero-spin, early_2body vs halo_enhanced)
    print("\n=== [4] Implied f_PBH (95% CL) vs m_c (GWTC5, pop1+2g, zero-spin, sigma=0.6) ===")
    T_g5 = sm.total_obs_time_yr("GWTC5")
    fpbh_curves = {}
    for zm in ("early_2body", "halo_enhanced"):
        pg = pbh_grids[("zero", zm)]
        bd = core_matrix[f"pop1+2g__zero__{zm}"]
        rows = []
        for k, mc in enumerate(mc_grid):
            f95 = bd["f95_by_mc"][f"{mc:.1f}"]
            # R0_PBH = f95 * N_obs / (T_obs * xi_PBH) * p_z(0) / (dV_c/dz(0) -> lim z->0!)
            # Compute p_z(z=0.01) / (dVc/dz(0.01)/1.01) for clean local z~0 normalization!
            pz0 = float(sm.p_z_norm(np.array([0.01]), zm)[0])
            dv0 = float(sm.dVc_dz(0.01) / 1.01)
            r0_95 = (f95 * 257.0 / (T_g5 * float(pg["xi"][k]))) * (pz0 / dv0)
            fp95 = sm.invert_fPBH_from_R0(r0_95, float(mc), 0.6, z_mode=zm)
            rows.append({"mc": round(float(mc), 2), "f_det_95": f95, "R0_95_Gpc3yr": round(r0_95, 2), "f_PBH_95": round(fp95, 5)})
        fpbh_curves[zm] = rows
        print(f"  [{zm}] sample: " + ", ".join(f"mc={r['mc']:.0f}->f_PBH<{r['f_PBH_95']:.4f}" for r in rows[::3]))

    # 5. Summary-likelihood shape sensitivity (split_normal vs mc_corr vs gaussian vs student_t5)
    print("\n=== [5] Summary-Likelihood Shape Sensitivity (GWTC5, pop1+2g, PBH-zero, early_2body) ===", flush=True)
    shape_sens = {}
    for sh in ("split_normal", "mc_corr", "gaussian", "student_t5"):
        evs = draw_event_samples(cats["GWTC5"], n_s=256, shape=sh, seed=42)
        ar = abh_12g if sh == "split_normal" else run_abh_mcmc(evs, sel_g5, "pop1+2g", n_chains=4, n_steps=2000, burn=850, seed=33)
        pg = precompute_pbh_grid(evs, sel_g5, mc_grid, sig=0.6, spin_mode="zero", z_mode="early_2body")
        bd = marginal_pbh_bound(ar["r_abh_draws"], pg)
        shape_sens[sh] = {"r_hat": ar["r_hat"], **bd}
        print(f"  {sh:14s} (R_hat={ar['r_hat']:.3f}): lnB={bd['ln_B']:+6.2f}, f_det_90={bd['f_det_90']:.3f}, f_det_95={bd['f_det_95']:.3f}", flush=True)

    # 6. GWTC6_ext sensitivity check (n=324)
    print("\n=== [6] GWTC6_ext Sensitivity Check (n=324, pop1+2g, PBH-zero, early_2body) ===", flush=True)
    ev_g6 = draw_event_samples(cats["GWTC6_ext"], n_s=256, shape="split_normal", seed=42)
    sel_g6 = build_selection_pool("GWTC6_ext", n_sel=30000, seed=2026)
    abh6_12g = run_abh_mcmc(ev_g6, sel_g6, "pop1+2g", n_chains=4, n_steps=2100, burn=850, seed=44)
    pg6 = precompute_pbh_grid(ev_g6, sel_g6, mc_grid, sig=0.6, spin_mode="zero", z_mode="early_2body")
    g6_res = marginal_pbh_bound(abh6_12g["r_abh_draws"], pg6)
    print(f"  GWTC6_ext pop1+2g (R_hat={abh6_12g['r_hat']:.3f}): lnB={g6_res['ln_B']:+6.2f}, f_det_90={g6_res['f_det_90']:.3f}, f_det_95={g6_res['f_det_95']:.3f}", flush=True)

    # 7. O1_O4a spinless PL+2P benchmark vs 2605.15749 Table 2 (GW200210_092254 sensitivity!)
    print("\n=== [7] O1_O4a Spinless PL+2P Benchmark vs 2605.15749 Table 2 ===", flush=True)
    sel_o4 = build_selection_pool("O1_O4a", n_sel=30000, seed=2026)
    o4_bench = {}
    for label, ck, mmin_fix in [
        ("all_m2ge2_w200210_free_mmin", "O1_O4a_m2_w200210", None),
        ("excl_200210_mmin5", "O1_O4a", 5.0),
    ]:
        evo = draw_event_samples(cats[ck], n_s=256, shape="split_normal", seed=42)
        aro = run_abh_mcmc(evo, sel_o4, "PL+2P", n_chains=4, n_steps=2100, burn=850, use_spin=False, m_min_fixed=mmin_fix, seed=55)
        pgo = precompute_pbh_grid(evo, sel_o4, mc_grid, sig=0.6, spin_mode="zero", z_mode="early_2body", use_spin=False)
        bdo = marginal_pbh_bound(aro["r_abh_draws"], pgo)
        o4_bench[label] = {"n_ev": len(cats[ck]), "r_hat": aro["r_hat"], **bdo}
        print(f"  {label:28s} (n={len(cats[ck])}, R_hat={aro['r_hat']:.3f}): lnB={bdo['ln_B']:+6.2f}, f_det_95={bdo['f_det_95']:.3f}, best_mc={bdo['best_mc']:.1f}", flush=True)

    # 8. Isolated Quadrature Convergence Check (hold ABH posterior median FIXED, sweep N_s & N_sel!)
    # AND full MCMC convergence check at N_s=512, N_sel=45k (excluding GW231123 to test tail sensitivity!)
    print("\n=== [8] Quadrature Convergence (fixed ABH median, plus GWTC5 vs excl_GW231123 tail check) ===", flush=True)
    vec_med = np.median(abh_12g["flat"], axis=0)
    q_conv = []
    for ns, nsel in ((128, 20000), (256, 30000), (512, 45000), (1024, 60000)):
        evc = draw_event_samples(cats["GWTC5"], n_s=ns, shape="split_normal", seed=42)
        sec = build_selection_pool("GWTC5", n_sel=nsel, seed=2026)
        cac = prepare_eval_cache(evc, sec, 5.0)
        rc, _ = eval_abh_ratio_cached(cac, "pop1+2g", vec_med)
        pgc = precompute_pbh_grid(evc, sec, mc_grid, sig=0.6, spin_mode="zero", z_mode="early_2body")
        bdc = marginal_pbh_bound(rc[None, :], pgc)
        # Also excl GW231123 (index lookup)
        keep = np.array([e["name"] != "GW231123_135430" for e in cats["GWTC5"]])
        pg_no = {"mc_grid": pgc["mc_grid"], "r_mat": pgc["r_mat"][:, keep], "xi": pgc["xi"]}
        bd_no = marginal_pbh_bound(rc[None, keep], pg_no)
        q_conv.append({"n_s": ns, "n_sel": nsel, "ln_B": bdc["ln_B"], "f_det_95": bdc["f_det_95"],
                       "ln_B_no231123": bd_no["ln_B"], "f_det_95_no231123": bd_no["f_det_95"]})
        print(f"  N_s={ns:4d}, N_sel={nsel:5d}: all lnB={bdc['ln_B']:+6.2f} f95={bdc['f_det_95']:.4f} | no231123 lnB={bd_no['ln_B']:+6.2f} f95={bd_no['f_det_95']:.4f}", flush=True)

    out = {
        "runtime_s": round(time.time() - t0, 1),
        "net_snr_boost": NET_SNR_BOOST,
        "boost_sweep": boost_sweep,
        "benchmarks": {
            "GWTC5_PL2P": {"r_hat": abh_pl2p["r_hat"], "R_z02": r02_pl, "xi": xi_pl,
                           "alpha": round(float(np.median(abh_pl2p["flat"][:,0])), 3),
                           "lam": round(float(np.median(abh_pl2p["flat"][:,1])), 3),
                           "mu_low": round(float(np.median(abh_pl2p["flat"][:,2])), 2),
                           "mu_high": round(float(np.median(abh_pl2p["flat"][:,3])), 2),
                           "kappa": round(float(np.median(abh_pl2p["flat"][:,5])), 2),
                           "mu_chi": round(float(np.median(abh_pl2p["flat"][:,6])), 3),
                           "sig_chi": round(float(np.median(abh_pl2p["flat"][:,7])), 3),
                           "max_lnL": round(float(abh_pl2p["lp_flat"].max()), 2)},
            "GWTC5_pop12g": {"r_hat": abh_12g["r_hat"], "R_z02": r02_12, "xi": xi_12,
                             "alpha": round(float(np.median(abh_12g["flat"][:,0])), 3),
                             "f_2g": round(f2g_med, 3),
                             "f_merger_equiv": round(f_merger_med, 3),
                             "f_2g_ci90": [round(float(np.percentile(abh_12g["flat"][:,1], 5)), 3),
                                           round(float(np.percentile(abh_12g["flat"][:,1], 95)), 3)],
                             "m_max1": round(float(np.median(abh_12g["flat"][:,2])), 1),
                             "m_max1_ci90": [round(float(np.percentile(abh_12g["flat"][:,2], 5)), 1),
                                             round(float(np.percentile(abh_12g["flat"][:,2], 95)), 1)],
                             "kappa": round(float(np.median(abh_12g["flat"][:,4])), 2),
                             "mu_chi1": round(float(np.median(abh_12g["flat"][:,5])), 3),
                             "sig_chi1": round(float(np.median(abh_12g["flat"][:,6])), 3),
                             "max_lnL": round(float(abh_12g["lp_flat"].max()), 2)},
            "GWTC5_pop12g_excl_GW231123": {"n_ev": len(cats_no23), "r_hat": abh_12g_no23["r_hat"],
                                           "f_2g": round(r2_no23, 3),
                                           "f_merger_equiv": round(2.0 * r2_no23 / (1.0 - r2_no23), 3),
                                           "m_max1": round(float(np.median(abh_12g_no23["flat"][:,2])), 1),
                                           "m_max1_ci90": [round(float(np.percentile(abh_12g_no23["flat"][:,2], 5)), 1),
                                                           round(float(np.percentile(abh_12g_no23["flat"][:,2], 95)), 1)],
                                           "kappa": round(float(np.median(abh_12g_no23["flat"][:,4])), 2),
                                           **bd_no23},
            "O1_O4a_2605_15749": o4_bench,
        },
        "core_matrix": core_matrix,
        "sigma_sweep": sig_sweep,
        "zcut_sweep": zcut_sweep,
        "fpbh_curves": fpbh_curves,
        "shape_sensitivity": shape_sens,
        "GWTC6_ext": g6_res,
        "quad_convergence": q_conv,
    }
    with open(os.path.join(OUT_DIR, "inference_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time() - t0:.1f} s -> work/PC-014743/inference_results.json")


if __name__ == "__main__":
    main()
