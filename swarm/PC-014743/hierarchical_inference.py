"""Hierarchical Bayesian inhomogeneous Poisson inference for PC-014743.

Divides every single-event posterior sample by the standard LVK parameter-estimation
prior pi_PE(m_1, q, chi_eff, z) before Monte Carlo averaging:
  pi_PE(m_1, q, chi_eff, z) propto m_1 (1+z)^2 [dV_c/dz / (1+z)] pi_iso(chi_eff | q, a_max=0.99)
reflecting uniform detector-frame component masses, uniform-in-comoving-volume and
source-frame-time redshift prior (GWTC-2.1/3 mixed_cosmo & GWTC-4/5/6 UniformSourceFrame,
2605.27226 Sec. II.3), and isotropic uniform-magnitude spins (Callister 2021, 2104.09508).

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
     - Assumed PE prior sensitivity: cosmo (default), dL2 (nocosmo), src_mass_cosmo,
       cosmo_flatchi, and none (uncorrected baseline)
     - Summary-likelihood shape: split_normal vs mc_corr vs gaussian vs student_t5
     - Selection threshold boost in {0.85, 1.00, 1.15}
     - Excluding GW231123_135430 and extending to GWTC6_ext (n=324)
     - PBH width sigma in {0.3, 0.6, 1.0} and z_cut in {10, 15, 20, 30}
     - Quadrature convergence (N_s = 128..1024, N_sel = 20k..60k) and 4-chain R_hat <= 1.05
  5. Implied f_PBH(95% CL) vs m_c under early_2body and halo_enhanced.
"""
from __future__ import annotations
from concurrent.futures import ProcessPoolExecutor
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
NET_SNR_BOOST = 1.00
DEFAULT_PE_PRIOR_MODE = "cosmo"
DEFAULT_A_MAX = 0.99
DEFAULT_N_S = 384
DEFAULT_N_SEL = 45000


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


def draw_event_samples(events: list[dict], n_s: int = DEFAULT_N_S, shape: str = "split_normal",
                       seed: int = 42, a_max: float = DEFAULT_A_MAX):
    """Return dict of arrays (N_ev, n_s) for (m1, q, chi, z, has_chi).
    Filters draws strictly inside physical PE prior support (|chi_eff| < a_max - 1e-3).
    """
    rng = np.random.default_rng(seed)
    n_ev = len(events)
    m1_a = np.zeros((n_ev, n_s))
    q_a = np.zeros((n_ev, n_s))
    ch_a = np.zeros((n_ev, n_s))
    z_a = np.zeros((n_ev, n_s))
    hc_a = np.zeros(n_ev, dtype=bool)
    chi_lim = float(a_max) - 1e-3

    for i, e in enumerate(events):
        has_chi = e["chi"] is not None
        hc_a[i] = has_chi
        if shape == "gaussian":
            m1 = rng.normal(e["m1"], max(0.5 * (abs(e["m1_lo"]) + abs(e["m1_hi"])) / 1.64485, 0.05), n_s * 3)
            m2 = rng.normal(e["m2"], max(0.5 * (abs(e["m2_lo"]) + abs(e["m2_hi"])) / 1.64485, 0.05), n_s * 3)
            zv = rng.normal(e["z"], max(0.5 * (abs(e["z_lo"]) + abs(e["z_hi"])) / 1.64485, 0.005), n_s * 3)
            if has_chi:
                cv = rng.normal(e["chi"], max(0.5 * (abs(e["chi_lo"]) + abs(e["chi_hi"])) / 1.64485, 0.01), n_s * 3)
            else:
                cv = rng.uniform(-chi_lim, chi_lim, n_s * 3)
            ok = (m1 >= 1.5) & (m1 <= 198.0) & (m2 >= 1.0) & (m2 <= m1) & (zv > 0.002) & (zv < 1.95) & (np.abs(cv) < chi_lim)
            if ok.sum() < n_s:
                m1 = np.clip(m1, 1.5, 198.0); m2 = np.clip(m2, 1.0, m1)
                zv = np.clip(zv, 0.002, 1.95); cv = np.clip(cv, -chi_lim, chi_lim)
                ok = np.ones_like(m1, dtype=bool)
            idx = np.where(ok)[0][:n_s]
            m1_a[i], q_a[i], ch_a[i], z_a[i] = m1[idx], m2[idx] / m1[idx], cv[idx], zv[idx]

        elif shape == "mc_corr" and e.get("mc") is not None:
            # Correlated (M_c, q) sampling preserving banana-shaped constant-Mc degeneracy
            q_med = np.clip(e["m2"] / e["m1"], 0.08, 0.98)
            sig_m1 = max(0.5 * (abs(e["m1_lo"]) + abs(e["m1_hi"])) / e["m1"], 0.02)
            sig_m2 = max(0.5 * (abs(e["m2_lo"]) + abs(e["m2_hi"])) / e["m2"], 0.02)
            dq_lo = min(q_med - 0.06, q_med * 0.65 * np.hypot(sig_m1, sig_m2))
            dq_hi = min(0.995 - q_med, q_med * 0.65 * np.hypot(sig_m1, sig_m2))
            mc = _split_normal_draw(rng, e["mc"], e["mc_lo"], e["mc_hi"], n_s * 3)
            qv = _split_normal_draw(rng, q_med, -dq_lo, dq_hi, n_s * 3)
            zv = _split_normal_draw(rng, e["z"], e["z_lo"], e["z_hi"], n_s * 3)
            cv = _split_normal_draw(rng, e["chi"], e["chi_lo"], e["chi_hi"], n_s * 3) if has_chi else rng.uniform(-chi_lim, chi_lim, n_s * 3)
            qv = np.clip(qv, 0.05, 0.999)
            m1 = mc * ((1.0 + qv) ** 0.2) / (qv ** 0.6)
            m2 = m1 * qv
            ok = (m1 >= 1.5) & (m1 <= 198.0) & (m2 >= 1.0) & (zv > 0.002) & (zv < 1.95) & (np.abs(cv) < chi_lim)
            if ok.sum() < n_s:
                m1 = np.clip(m1, 1.5, 198.0); qv = np.clip(qv, 0.05, 0.999)
                zv = np.clip(zv, 0.002, 1.95); cv = np.clip(cv, -chi_lim, chi_lim)
                ok = np.ones_like(m1, dtype=bool)
            idx = np.where(ok)[0][:n_s]
            m1_a[i], q_a[i], ch_a[i], z_a[i] = m1[idx], qv[idx], cv[idx], zv[idx]

        else:
            # split_normal or student_t5 on (m1, m2, chi_eff, z)
            drawer = _split_t5_draw if shape == "student_t5" else _split_normal_draw
            m1 = drawer(rng, e["m1"], e["m1_lo"], e["m1_hi"], n_s * 5)
            m2 = drawer(rng, e["m2"], e["m2_lo"], e["m2_hi"], n_s * 5)
            zv = drawer(rng, e["z"], e["z_lo"], e["z_hi"], n_s * 5)
            cv = drawer(rng, e["chi"], e["chi_lo"], e["chi_hi"], n_s * 5) if has_chi else rng.uniform(-chi_lim, chi_lim, n_s * 5)
            ok = (m1 >= 1.5) & (m1 <= 198.0) & (m2 >= 1.0) & (m2 <= m1) & (zv > 0.002) & (zv < 1.95) & (np.abs(cv) < chi_lim)
            if ok.sum() < n_s:
                m1 = np.clip(m1, 1.5, 198.0); m2 = np.clip(m2, 1.0, m1)
                zv = np.clip(zv, 0.002, 1.95); cv = np.clip(cv, -chi_lim, chi_lim)
                ok = np.ones_like(m1, dtype=bool)
            idx = np.where(ok)[0][:n_s]
            m1_a[i], q_a[i], ch_a[i], z_a[i] = m1[idx], m2[idx] / m1[idx], cv[idx], zv[idx]

    return {"m1": m1_a, "q": q_a, "chi": ch_a, "z": z_a, "has_chi": hc_a, "n_ev": n_ev, "n_s": n_s}


def build_selection_pool(catalog_key: str, n_sel: int = DEFAULT_N_SEL, seed: int = 2026,
                         boost: float | None = None):
    """Fixed importance-sampling pool for selection efficiency xi = int p_det(theta) p_pop(theta) dtheta.
    Uses a 50/50 mixture proposal in chi_eff (U(-1,1) + TruncNorm(0, 0.12)) and z (U(0.002,1.8) +
    U(0.002,0.65)) so ESS > 1,200 (> 4 N_obs, Farr 2019) for both narrow zero-spin and broad models.
    """
    rng = np.random.default_rng(seed)
    lm1 = rng.uniform(np.log(1.5), np.log(200.0), n_sel)
    m1 = np.exp(lm1)
    q = rng.uniform(0.05, 1.0, n_sel)
    u_c = rng.random(n_sel)
    chi = np.where(u_c < 0.5, rng.uniform(-1.0, 1.0, n_sel),
                   np.clip(rng.normal(0.0, 0.12, n_sel), -0.9999, 0.9999))
    q_chi = 0.5 * 0.5 + 0.5 * sm._trunc_norm_pdf(chi, 0.0, 0.12, -1.0, 1.0)
    u_z = rng.random(n_sel)
    z = np.where(u_z < 0.5, rng.uniform(0.002, 1.8, n_sel), rng.uniform(0.002, 0.65, n_sel))
    q_z = 0.5 / (1.8 - 0.002) + np.where(z <= 0.65, 0.5 / (0.65 - 0.002), 0.0)
    q_m1 = 1.0 / (m1 * np.log(200.0 / 1.5))
    q_q = 1.0 / 0.95
    pd = p_det_net(m1, q, chi, z, catalog_key, boost=boost)
    vol = 1.0 / (n_sel * q_m1 * q_q * q_chi * q_z)
    return {"m1": m1, "q": q, "chi": chi, "z": z, "w_pdet": pd * vol}


def event_inv_pe_prior(ev_samps: dict, pe_prior_mode: str = DEFAULT_PE_PRIOR_MODE,
                       a_max: float = DEFAULT_A_MAX, use_spin: bool = True) -> np.ndarray:
    """Compute 1 / pi_PE(m1, q, chi_eff, z) for each event posterior sample."""
    pi = sm.pe_prior_pdf(
        ev_samps["m1"], ev_samps["q"], ev_samps["chi"], ev_samps["z"],
        has_chi=ev_samps["has_chi"], mode=pe_prior_mode, a_max=a_max, use_spin=use_spin,
    )
    return 1.0 / np.maximum(pi, 1e-300)


def precompute_pbh_grid(ev_samps, sel_pool, mc_grid, sig=0.6, spin_mode="zero",
                        z_mode="early_2body", z_cut=15.0, use_spin=True,
                        pe_prior_mode: str = DEFAULT_PE_PRIOR_MODE, a_max: float = DEFAULT_A_MAX):
    """Precompute exact PE-prior-reweighted detected likelihood I_{i,PBH}/xi_PBH on mc_grid."""
    n_mc = len(mc_grid)
    n_ev = ev_samps["n_ev"]
    r_mat = np.zeros((n_mc, n_ev))
    xis = np.zeros(n_mc)
    hc = ev_samps["has_chi"]
    inv_pi = event_inv_pe_prior(ev_samps, pe_prior_mode=pe_prior_mode, a_max=a_max, use_spin=use_spin)
    for k, mc in enumerate(mc_grid):
        p_sel = sm.pbh_pdf(sel_pool["m1"], sel_pool["q"], sel_pool["chi"], sel_pool["z"],
                           mc, sig, spin_mode, z_mode, z_cut, use_spin=True)
        xi = float(np.sum(p_sel * sel_pool["w_pdet"]))
        xis[k] = max(xi, 1e-30)
        p_ev = np.zeros_like(ev_samps["m1"])
        if np.any(hc):
            p_ev[hc] = sm.pbh_pdf(ev_samps["m1"][hc], ev_samps["q"][hc], ev_samps["chi"][hc], ev_samps["z"][hc],
                                  mc, sig, spin_mode, z_mode, z_cut, use_spin=use_spin)
        if np.any(~hc):
            p_ev[~hc] = sm.pbh_pdf(ev_samps["m1"][~hc], ev_samps["q"][~hc], ev_samps["chi"][~hc], ev_samps["z"][~hc],
                                   mc, sig, spin_mode, z_mode, z_cut, use_spin=False)
        I_i = np.mean(p_ev * inv_pi, axis=1)
        r_mat[k] = I_i / xis[k]
    return {"mc_grid": np.asarray(mc_grid), "r_mat": r_mat, "xi": xis}


def eval_abh_ratio(ev_samps, sel_pool, model: str, vec: np.ndarray, use_spin: bool = True,
                   m_min_fixed: float | None = 5.0, pe_prior_mode: str = DEFAULT_PE_PRIOR_MODE,
                   a_max: float = DEFAULT_A_MAX):
    """Reference uncached evaluation of PE-prior-reweighted I_{i,ABH}/xi_ABH and xi_ABH."""
    if model == "PL+2P":
        if m_min_fixed is None:
            alpha, lam, mu_low, mu_high, sig_high, kappa, mu_chi, sig_chi, m_min, delta_m = vec
        else:
            alpha, lam, mu_low, mu_high, sig_high, kappa, mu_chi, sig_chi = vec
            m_min, delta_m = m_min_fixed, 3.5
        params = {
            "alpha": alpha, "m_min": m_min, "delta_m": delta_m, "m_max": 200.0,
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
    inv_pi = event_inv_pe_prior(ev_samps, pe_prior_mode=pe_prior_mode, a_max=a_max, use_spin=use_spin)
    p_ev = np.zeros_like(ev_samps["m1"])
    if np.any(hc):
        p_ev[hc] = fn(ev_samps["m1"][hc], ev_samps["q"][hc], ev_samps["chi"][hc], ev_samps["z"][hc], params, use_spin=use_spin)
    if np.any(~hc):
        p_ev[~hc] = fn(ev_samps["m1"][~hc], ev_samps["q"][~hc], ev_samps["chi"][~hc], ev_samps["z"][~hc], params, use_spin=False)
    return np.mean(p_ev * inv_pi, axis=1) / xi, xi


def get_priors(model: str, m_min_fixed: float | None = 5.0):
    if model == "PL+2P":
        b = [
            (1.5, 5.5, 3.6, 0.18),      # alpha
            (0.05, 0.85, 0.45, 0.05),   # lam
            (7.0, 14.0, 10.0, 0.4),     # mu_low
            (25.0, 45.0, 33.5, 1.0),    # mu_high
            (2.0, 10.0, 4.5, 0.6),      # sig_high
            (-1.0, 8.0, 3.0, 0.45),     # kappa
            (-0.10, 0.25, 0.05, 0.02),  # mu_chi
            (0.05, 0.40, 0.14, 0.02),   # sig_chi
        ]
        if m_min_fixed is None:
            b.append((1.8, 8.0, 2.5, 0.35))  # m_min
            b.append((0.1, 8.0, 1.5, 0.5))   # delta_m (matches 2605.15749 Table 1)
        return b
    else:
        return [
            (1.5, 5.5, 3.6, 0.18),      # alpha
            (0.02, 0.55, 0.12, 0.03),   # f_2g (= r_2; 2607.01121 f_merger~23% -> r_2~0.103)
            (40.0, 88.0, 58.0, 2.5),    # m_max1 (covers GW231123 via 0.95*(m1+m2))
            (7.0, 14.0, 10.0, 0.4),     # mu_low
            (-1.0, 8.0, 3.0, 0.45),     # kappa
            (-0.10, 0.18, 0.03, 0.015), # mu_chi1
            (0.04, 0.25, 0.10, 0.015),  # sig_chi1
            (0.05, 0.85, 0.45, 0.05),   # lam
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


def prepare_eval_cache(ev_samps, sel_pool, m_min_fixed: float | None = 5.0,
                       pe_prior_mode: str = DEFAULT_PE_PRIOR_MODE, a_max: float = DEFAULT_A_MAX):
    """Precompute parameter-independent arrays including 1 / pi_PE(m1, q, chi_eff, z)."""
    nz = sel_pool["w_pdet"] > 0.0
    sm1, sq, sc, sz, sw = sel_pool["m1"][nz], sel_pool["q"][nz], sel_pool["chi"][nz], sel_pool["z"][nz], sel_pool["w_pdet"][nz]
    em1, eq, ec, ez = ev_samps["m1"], ev_samps["q"], ev_samps["chi"], ev_samps["z"]
    hc = ev_samps["has_chi"]
    sdv = sm.dVc_dz(sz) / (1.0 + sz)
    edv = sm.dVc_dz(ez) / (1.0 + ez)
    s_in_z = (sz >= 0.001) & (sz <= 2.0)
    e_in_z = (ez >= 0.001) & (ez <= 2.0)
    inv_pi_spin = event_inv_pe_prior(ev_samps, pe_prior_mode=pe_prior_mode, a_max=a_max, use_spin=True)
    inv_pi_nospin = event_inv_pe_prior(ev_samps, pe_prior_mode=pe_prior_mode, a_max=a_max, use_spin=False)
    cache = {
        "sm1": sm1, "sq": sq, "sc": sc, "sz": sz, "sw": sw, "s_opz": 1.0 + sz, "sdv": np.where(s_in_z, sdv, 0.0),
        "em1": em1, "eq": eq, "ec": ec, "ez": ez, "e_opz": 1.0 + ez, "edv": np.where(e_in_z, edv, 0.0),
        "hc": hc, "n_ev": ev_samps["n_ev"], "n_s": ev_samps["n_s"],
        "s_log_opz": np.log(1.0 + sz), "e_log_opz": np.log(1.0 + ez),
        "s_pc2": sm._trunc_norm_pdf(sc, 0.14, 0.28, -1.0, 1.0),
        "e_pc2": np.where(hc[:, None], sm._trunc_norm_pdf(ec, 0.14, 0.28, -1.0, 1.0), 1.0),
        "e_inv_pi_spin": inv_pi_spin,
        "e_inv_pi_nospin": inv_pi_nospin,
        "pe_prior_mode": pe_prior_mode,
        "a_max": a_max,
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

_MGC_FIXED = np.linspace(5.0, 90.0, 86)  # fixed 1.0 Msun grid -> zero discrete jitter in m_max1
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
    cap = 1.0 / (1.0 + np.exp(np.clip((m - m_max1) / 1.0, -60.0, 60.0)))
    return g * cap


def eval_abh_ratio_cached(cache, model: str, vec: np.ndarray, use_spin: bool = True,
                          m_min_fixed: float | None = 5.0):
    """Exact smooth fast evaluation of PE-prior-reweighted I_{i,ABH}/xi_ABH using precomputed cache."""
    mg = sm._M1_GRID
    hc = cache["hc"]
    inv_pi = cache["e_inv_pi_spin"] if use_spin else cache["e_inv_pi_nospin"]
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
        # Events (divide by pi_PE!)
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
        p_ev = pm_e * pq_e * pz_e * pc_e * inv_pi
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
        # Events (divide by pi_PE!)
        p1_e = np.interp(cache["em1"], mg, p1_tab, left=0.0, right=0.0)
        p2_e = np.interp(cache["em1"], mg, p2_tab, left=0.0, right=0.0)
        pz_e = cache["edv"] * np.exp(kappa * cache["e_log_opz"]) * inv_nz
        if use_spin:
            pc1_e = np.where(hc[:, None], sm._trunc_norm_pdf(cache["ec"], mu_chi1, sig_chi1, -1.0, 1.0), 1.0)
            pc2_e = cache["e_pc2"]
        else:
            pc1_e = 1.0
            pc2_e = 1.0
        p_ev = ((1.0 - f_2g) * p1_e * cache["e_pq1"] * pc1_e + f_2g * p2_e * cache["e_pq2"] * pc2_e) * pz_e * inv_pi
        return np.mean(p_ev, axis=1) / xi, xi
    else:
        raise ValueError(model)


def run_abh_mcmc(ev_samps, sel_pool, model: str, n_chains=4, n_steps=2000, burn=850,
                 use_spin=True, m_min_fixed: float | None = 5.0, seed=101,
                 pe_prior_mode: str = DEFAULT_PE_PRIOR_MODE, a_max: float = DEFAULT_A_MAX,
                 max_rounds: int = 4):
    """Smooth-MAP + adaptive Haario 4-chain RWM MCMC with pooled-covariance refinement (target R_hat <= 1.045)."""
    bounds = get_priors(model, m_min_fixed)
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    init0 = np.array([b[2] for b in bounds])
    step0 = np.array([b[3] for b in bounds])
    d = len(bounds)
    rng = np.random.default_rng(seed)
    cache = prepare_eval_cache(ev_samps, sel_pool, m_min_fixed=m_min_fixed,
                               pe_prior_mode=pe_prior_mode, a_max=a_max)

    def logpost(x):
        if np.any(x <= lo) or np.any(x >= hi):
            return -1e12
        r, _ = eval_abh_ratio_cached(cache, model, x, use_spin=use_spin, m_min_fixed=m_min_fixed)
        return float(np.sum(np.log(np.maximum(r, 1e-300))))

    # Stage 1: fast bounded L-BFGS-B in logit space to find smooth MAP
    def neg_lp(u):
        x = lo + (hi - lo) / (1.0 + np.exp(-np.clip(u, -12.0, 12.0)))
        return -logpost(x)

    u0 = np.log((init0 - lo) / (hi - init0))
    res1 = minimize(neg_lp, u0, method="L-BFGS-B", options={"maxiter": 70, "ftol": 1e-5, "eps": 1e-3})
    x_map = np.clip(lo + (hi - lo) / (1.0 + np.exp(-np.clip(res1.x, -12.0, 12.0))), lo + 1e-4, hi - 1e-4)

    # Stage 2: single shared warm-up chain to learn posterior covariance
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
    mults = (1.0, 1.5, 2.2, 3.0)
    for rnd in range(max_rounds):
        np_cur = int(n_prod * mults[min(rnd, len(mults) - 1)])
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
    """Exact Bayesian marginalization over (f_det, log m_c, Lambda_ABH) using ABH posterior draws."""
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
        ratio = np.minimum(r_mat[k][None, :] / ra, 1e30)
        for j, fv in enumerate(f_grid):
            if fv == 0.0:
                log_lr_draws[k, j, :] = 0.0
            else:
                vals = np.maximum((1.0 - fv) + fv * ratio, 1e-300)
                log_lr_draws[k, j, :] = np.sum(np.log(vals), axis=1)
    ln_L_f_mc = logsumexp(log_lr_draws, axis=2) - np.log(nd)
    ln_B = float(logsumexp(ln_L_f_mc) - np.log(n_mc * n_f))
    ln_pf = logsumexp(ln_L_f_mc, axis=0)
    pf = np.exp(ln_pf - logsumexp(ln_pf))
    cdf = np.cumsum(pf) / np.sum(pf)
    f90 = float(np.interp(0.90, cdf, f_grid))
    f95 = float(np.interp(0.95, cdf, f_grid))
    f50 = float(np.interp(0.50, cdf, f_grid))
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


def _mcmc_worker(task: dict):
    """Top-level picklable worker for 2-core parallel MCMC execution."""
    cats = json.load(open(os.path.join(OUT_DIR, "catalog_dedup.json")))
    events = cats[task["cat_key"]]
    if task.get("exclude_name"):
        events = [e for e in events if e["name"] != task["exclude_name"]]
    evs = draw_event_samples(
        events,
        n_s=task.get("n_s", DEFAULT_N_S),
        shape=task.get("shape", "split_normal"),
        seed=task.get("ev_seed", 42),
        a_max=task.get("a_max", DEFAULT_A_MAX),
    )
    sel = build_selection_pool(
        task["sel_key"],
        n_sel=task.get("n_sel", DEFAULT_N_SEL),
        seed=task.get("sel_seed", 2026),
        boost=task.get("boost", None),
    )
    ar = run_abh_mcmc(
        evs, sel, task["model"],
        n_chains=4,
        n_steps=task.get("n_steps", 2000),
        burn=task.get("burn", 850),
        use_spin=task.get("use_spin", True),
        m_min_fixed=task.get("m_min_fixed", 5.0),
        seed=task["seed"],
        pe_prior_mode=task.get("pe_prior_mode", DEFAULT_PE_PRIOR_MODE),
        a_max=task.get("a_max", DEFAULT_A_MAX),
        max_rounds=task.get("max_rounds", 4),
    )
    out = {"id": task["id"], "n_ev": len(events), "ar": ar}
    if task.get("compute_pbh", False):
        mc_grid = np.geomspace(3.0, 80.0, 15)
        pg = precompute_pbh_grid(
            evs, sel, mc_grid,
            sig=task.get("pbh_sig", 0.6),
            spin_mode=task.get("pbh_spin", "zero"),
            z_mode=task.get("pbh_z", "early_2body"),
            use_spin=task.get("use_spin", True),
            pe_prior_mode=task.get("pe_prior_mode", DEFAULT_PE_PRIOR_MODE),
            a_max=task.get("a_max", DEFAULT_A_MAX),
        )
        out["bd"] = marginal_pbh_bound(ar["r_abh_draws"], pg)
    print(f"  [done] {task['id']:32s} R_hat={ar['r_hat']:.4f} acc={ar['acc_rate']:.2f}", flush=True)
    return out


def main():
    t0 = time.time()
    cats = json.load(open(os.path.join(OUT_DIR, "catalog_dedup.json")))
    mc_grid = np.geomspace(3.0, 80.0, 15)

    print(f"=== Running PE-prior-corrected hierarchical inference (mode={DEFAULT_PE_PRIOR_MODE}, a_max={DEFAULT_A_MAX}, N_s={DEFAULT_N_S}, N_sel={DEFAULT_N_SEL}, 2 cores) ===", flush=True)

    # All independent MCMC jobs dispatched cleanly across 2 CPU cores
    tasks = [
        # Core GWTC5 foregrounds
        {"id": "GWTC5_PL2P", "cat_key": "GWTC5", "sel_key": "GWTC5", "model": "PL+2P", "n_steps": 2400, "burn": 900, "seed": 11},
        {"id": "GWTC5_pop12g", "cat_key": "GWTC5", "sel_key": "GWTC5", "model": "pop1+2g", "n_steps": 2400, "burn": 900, "seed": 22},
        # Outlier & selection boost
        {"id": "excl_GW231123", "cat_key": "GWTC5", "sel_key": "GWTC5", "exclude_name": "GW231123_135430", "model": "pop1+2g", "n_steps": 2100, "burn": 850, "seed": 23, "compute_pbh": True},
        {"id": "boost_0.85", "cat_key": "GWTC5", "sel_key": "GWTC5", "boost": 0.85, "model": "pop1+2g", "n_steps": 2000, "burn": 850, "seed": 29, "compute_pbh": True},
        {"id": "boost_1.15", "cat_key": "GWTC5", "sel_key": "GWTC5", "boost": 1.15, "model": "pop1+2g", "n_steps": 2000, "burn": 850, "seed": 31, "compute_pbh": True},
        # Summary-likelihood shapes
        {"id": "shape_mc_corr", "cat_key": "GWTC5", "sel_key": "GWTC5", "shape": "mc_corr", "model": "pop1+2g", "n_steps": 2000, "burn": 850, "seed": 33, "compute_pbh": True},
        {"id": "shape_gaussian", "cat_key": "GWTC5", "sel_key": "GWTC5", "shape": "gaussian", "model": "pop1+2g", "n_steps": 2200, "burn": 900, "seed": 34, "compute_pbh": True},
        {"id": "shape_student_t5", "cat_key": "GWTC5", "sel_key": "GWTC5", "shape": "student_t5", "model": "pop1+2g", "n_steps": 2000, "burn": 850, "seed": 35, "compute_pbh": True},
        # Catalog extension
        {"id": "GWTC6_ext", "cat_key": "GWTC6_ext", "sel_key": "GWTC6_ext", "model": "pop1+2g", "n_steps": 2100, "burn": 850, "seed": 44, "compute_pbh": True},
        # O1_O4a spinless PL+2P benchmarks vs 2605.15749 Table 2
        {"id": "O4_all_free_mmin", "cat_key": "O1_O4a_m2_w200210", "sel_key": "O1_O4a", "model": "PL+2P", "use_spin": False, "m_min_fixed": None, "n_steps": 2400, "burn": 950, "seed": 55, "compute_pbh": True},
        {"id": "O4_excl_mmin5", "cat_key": "O1_O4a", "sel_key": "O1_O4a", "model": "PL+2P", "use_spin": False, "m_min_fixed": 5.0, "n_steps": 2400, "burn": 950, "seed": 56, "compute_pbh": True},
        # PE-prior sensitivity checks (GWTC5 pop1+2g, PBH-zero, early_2body)
        {"id": "prior_dL2", "cat_key": "GWTC5", "sel_key": "GWTC5", "model": "pop1+2g", "pe_prior_mode": "dL2", "n_steps": 2000, "burn": 850, "seed": 61, "compute_pbh": True},
        {"id": "prior_src_mass_cosmo", "cat_key": "GWTC5", "sel_key": "GWTC5", "model": "pop1+2g", "pe_prior_mode": "src_mass_cosmo", "n_steps": 2000, "burn": 850, "seed": 62, "compute_pbh": True},
        {"id": "prior_cosmo_flatchi", "cat_key": "GWTC5", "sel_key": "GWTC5", "model": "pop1+2g", "pe_prior_mode": "cosmo_flatchi", "n_steps": 2000, "burn": 850, "seed": 63, "compute_pbh": True},
        {"id": "prior_none", "cat_key": "GWTC5", "sel_key": "GWTC5", "model": "pop1+2g", "pe_prior_mode": "none", "n_steps": 2000, "burn": 850, "seed": 64, "compute_pbh": True},
    ]

    res_map = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for res in ex.map(_mcmc_worker, tasks):
            res_map[res["id"]] = res

    abh_pl2p = res_map["GWTC5_PL2P"]["ar"]
    abh_12g = res_map["GWTC5_pop12g"]["ar"]

    ev_g5 = draw_event_samples(cats["GWTC5"], n_s=DEFAULT_N_S, shape="split_normal", seed=42)
    sel_g5 = build_selection_pool("GWTC5", n_sel=DEFAULT_N_SEL, seed=2026)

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
    print(f"\n=== [1] ABH-Only Zero-PBH Benchmarks (GWTC5, n=257, PE prior={DEFAULT_PE_PRIOR_MODE}) ===")
    print(f"  PL+2P   R_hat={abh_pl2p['r_hat']:.3f} | R(z=0.2)={r02_pl} | kappa={np.median(abh_pl2p['flat'][:,5]):.2f}, alpha={np.median(abh_pl2p['flat'][:,0]):.2f}, mu_chi={np.median(abh_pl2p['flat'][:,6]):.3f}, sig_chi={np.median(abh_pl2p['flat'][:,7]):.3f}, maxlnL={abh_pl2p['lp_flat'].max():.2f}")
    print(f"  pop1+2g R_hat={abh_12g['r_hat']:.3f} | R(z=0.2)={r02_12} | r_2={f2g_med:.3f} (f_merger={f_merger_med:.3f}), m_max1={np.median(abh_12g['flat'][:,2]):.1f}, kappa={np.median(abh_12g['flat'][:,4]):.2f}, sig_chi1={np.median(abh_12g['flat'][:,6]):.3f}, maxlnL={abh_12g['lp_flat'].max():.2f}")

    # Core 8-model matrix
    print("\n=== [2] Core 8-Model Matrix on GWTC5 (n=257, sigma_PBH=0.6) ===")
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
                print(f"  {key:32s} | lnB={res['ln_B']:+6.2f} | f90={res['f_det_90']:.3f}, f95={res['f_det_95']:.3f} | best_mc={res['best_mc']:4.1f}")

    # Hyperparameter sweeps on pop1+2g (plus PL+2P sigma/z_cut cross-checks for positive-lnB diagnosis)
    print("\n=== [3] PBH Width (sigma) & Accretion Cutoff (z_cut) Sweeps (pop1+2g & PL+2P, early_2body) ===")
    sig_sweep = {}
    sig_sweep_pl2p = {}
    for sig in (0.3, 0.6, 1.0):
        pg = precompute_pbh_grid(ev_g5, sel_g5, mc_grid, sig=sig, spin_mode="zero", z_mode="early_2body")
        sig_sweep[str(sig)] = marginal_pbh_bound(abh_12g["r_abh_draws"], pg)
        sig_sweep_pl2p[str(sig)] = marginal_pbh_bound(abh_pl2p["r_abh_draws"], pg)
        print(f"  sigma={sig:.1f}: pop1+2g lnB={sig_sweep[str(sig)]['ln_B']:+6.2f} f95={sig_sweep[str(sig)]['f_det_95']:.3f} | PL+2P lnB={sig_sweep_pl2p[str(sig)]['ln_B']:+6.2f} f95={sig_sweep_pl2p[str(sig)]['f_det_95']:.3f}")
    zcut_sweep = {}
    zcut_sweep_pl2p = {}
    for zc in (10.0, 15.0, 20.0, 30.0):
        pg = precompute_pbh_grid(ev_g5, sel_g5, mc_grid, sig=0.6, spin_mode="acc", z_mode="early_2body", z_cut=zc)
        zcut_sweep[str(int(zc))] = marginal_pbh_bound(abh_12g["r_abh_draws"], pg)
        zcut_sweep_pl2p[str(int(zc))] = marginal_pbh_bound(abh_pl2p["r_abh_draws"], pg)
        print(f"  z_cut={zc:2.0f}: pop1+2g lnB={zcut_sweep[str(int(zc))]['ln_B']:+6.2f} f95={zcut_sweep[str(int(zc))]['f_det_95']:.3f} | PL+2P lnB={zcut_sweep_pl2p[str(int(zc))]['ln_B']:+6.2f} f95={zcut_sweep_pl2p[str(int(zc))]['f_det_95']:.3f}")

    # Implied f_PBH(95% CL) vs m_c
    print("\n=== [4] Implied f_PBH (95% CL) vs m_c (GWTC5, pop1+2g, zero-spin, sigma=0.6) ===")
    T_g5 = sm.total_obs_time_yr("GWTC5")
    fpbh_curves = {}
    for zm in ("early_2body", "halo_enhanced"):
        pg = pbh_grids[("zero", zm)]
        bd = core_matrix[f"pop1+2g__zero__{zm}"]
        rows = []
        for k, mc in enumerate(mc_grid):
            f95 = bd["f95_by_mc"][f"{mc:.1f}"]
            pz0 = float(sm.p_z_norm(np.array([0.01]), zm)[0])
            dv0 = float(sm.dVc_dz(0.01) / 1.01)
            r0_95 = (f95 * 257.0 / (T_g5 * float(pg["xi"][k]))) * (pz0 / dv0)
            fp95 = sm.invert_fPBH_from_R0(r0_95, float(mc), 0.6, z_mode=zm)
            rows.append({"mc": round(float(mc), 2), "f_det_95": f95, "R0_95_Gpc3yr": round(r0_95, 2), "f_PBH_95": round(fp95, 5)})
        fpbh_curves[zm] = rows
        print(f"  [{zm}] sample: " + ", ".join(f"mc={r['mc']:.0f}->f_PBH<{r['f_PBH_95']:.5f}" for r in rows[::3]))

    # Assemble sensitivity dictionaries from parallel worker outputs
    boost_sweep = {}
    for bst, tid in ((0.85, "boost_0.85"), (1.00, "GWTC5_pop12g"), (1.15, "boost_1.15")):
        ab = res_map[tid]["ar"]
        bdb = core_matrix["pop1+2g__zero__early_2body"] if bst == 1.00 else res_map[tid]["bd"]
        r02b, _ = local_rate_z02(ab, "GWTC5", 4)
        boost_sweep[f"{bst:.2f}"] = {
            "rho_eff": round(8.0 / bst, 2), "R_z02": r02b,
            "kappa_med": round(float(np.median(ab["flat"][:, 4])), 2),
            "r_hat": ab["r_hat"], **bdb,
        }

    shape_sens = {
        "split_normal": {"r_hat": abh_12g["r_hat"], **core_matrix["pop1+2g__zero__early_2body"]},
        "mc_corr": {"r_hat": res_map["shape_mc_corr"]["ar"]["r_hat"], **res_map["shape_mc_corr"]["bd"]},
        "gaussian": {"r_hat": res_map["shape_gaussian"]["ar"]["r_hat"], **res_map["shape_gaussian"]["bd"]},
        "student_t5": {"r_hat": res_map["shape_student_t5"]["ar"]["r_hat"], **res_map["shape_student_t5"]["bd"]},
    }

    pe_prior_sens = {}
    for mode, tid in (
        ("cosmo", "GWTC5_pop12g"),
        ("dL2", "prior_dL2"),
        ("src_mass_cosmo", "prior_src_mass_cosmo"),
        ("cosmo_flatchi", "prior_cosmo_flatchi"),
        ("none", "prior_none"),
    ):
        ab = res_map[tid]["ar"]
        bd = core_matrix["pop1+2g__zero__early_2body"] if mode == "cosmo" else res_map[tid]["bd"]
        r02m, _ = local_rate_z02(ab, "GWTC5", 4)
        r2m = float(np.median(ab["flat"][:, 1]))
        pe_prior_sens[mode] = {
            "r_hat": ab["r_hat"], "R_z02": r02m,
            "kappa_med": round(float(np.median(ab["flat"][:, 4])), 2),
            "f_2g_med": round(r2m, 3),
            "f_merger_equiv": round(2.0 * r2m / (1.0 - r2m), 3),
            **bd,
        }

    print("\n=== [5] PE-Prior Sensitivity (GWTC5, pop1+2g, PBH-zero, early_2body) ===")
    for k, v in pe_prior_sens.items():
        print(f"  {k:16s} R_hat={v['r_hat']:.3f} R02={v['R_z02']:5.1f} kap={v['kappa_med']:+5.2f} r2={v['f_2g_med']:.3f} | lnB={v['ln_B']:+6.2f} f95={v['f_det_95']:.3f}")

    g6_res = {"r_hat": res_map["GWTC6_ext"]["ar"]["r_hat"], **res_map["GWTC6_ext"]["bd"]}
    print(f"\n=== [6] GWTC6_ext (n=324, R_hat={g6_res['r_hat']:.3f}): lnB={g6_res['ln_B']:+.2f}, f90={g6_res['f_det_90']:.3f}, f95={g6_res['f_det_95']:.3f} ===")

    o4_bench = {
        "all_m2ge2_w200210_free_mmin": {"n_ev": res_map["O4_all_free_mmin"]["n_ev"], "r_hat": res_map["O4_all_free_mmin"]["ar"]["r_hat"], **res_map["O4_all_free_mmin"]["bd"]},
        "excl_200210_mmin5": {"n_ev": res_map["O4_excl_mmin5"]["n_ev"], "r_hat": res_map["O4_excl_mmin5"]["ar"]["r_hat"], **res_map["O4_excl_mmin5"]["bd"]},
    }
    print("\n=== [7] O1_O4a Spinless PL+2P Benchmark vs 2605.15749 Table 2 ===")
    for k, v in o4_bench.items():
        print(f"  {k:28s} (n={v['n_ev']}, R_hat={v['r_hat']:.3f}): lnB={v['ln_B']:+6.2f}, f95={v['f_det_95']:.3f}, best_mc={v['best_mc']:.1f}")

    # [8] Isolated Quadrature Convergence (hold ABH median fixed, sweep N_s & N_sel) + per-event N_eff diagnostics
    print("\n=== [8] Quadrature Convergence (fixed pop1+2g median, PE-prior corrected) ===", flush=True)
    vec_med = np.median(abh_12g["flat"], axis=0)
    q_conv = []
    for ns, nsel in ((128, 20000), (256, 30000), (512, 45000), (1024, 60000)):
        evc = draw_event_samples(cats["GWTC5"], n_s=ns, shape="split_normal", seed=42)
        sec = build_selection_pool("GWTC5", n_sel=nsel, seed=2026)
        cac = prepare_eval_cache(evc, sec, 5.0)
        rc, _ = eval_abh_ratio_cached(cac, "pop1+2g", vec_med)
        pgc = precompute_pbh_grid(evc, sec, mc_grid, sig=0.6, spin_mode="zero", z_mode="early_2body")
        bdc = marginal_pbh_bound(rc[None, :], pgc)
        keep = np.array([e["name"] != "GW231123_135430" for e in cats["GWTC5"]])
        pg_no = {"mc_grid": pgc["mc_grid"], "r_mat": pgc["r_mat"][:, keep], "xi": pgc["xi"]}
        bd_no = marginal_pbh_bound(rc[None, keep], pg_no)
        q_conv.append({
            "n_s": ns, "n_sel": nsel, "ln_B": bdc["ln_B"], "f_det_95": bdc["f_det_95"],
            "ln_B_no231123": bd_no["ln_B"], "f_det_95_no231123": bd_no["f_det_95"],
        })
        print(f"  N_s={ns:4d}, N_sel={nsel:5d}: all lnB={bdc['ln_B']:+6.2f} f95={bdc['f_det_95']:.4f} | no231123 lnB={bd_no['ln_B']:+6.2f} f95={bd_no['f_det_95']:.4f}")

    ar_no23 = res_map["excl_GW231123"]["ar"]
    bd_no23 = res_map["excl_GW231123"]["bd"]
    r2_no23 = float(np.median(ar_no23["flat"][:, 1]))

    out = {
        "runtime_s": round(time.time() - t0, 1),
        "net_snr_boost": NET_SNR_BOOST,
        "pe_prior_mode": DEFAULT_PE_PRIOR_MODE,
        "a_max": DEFAULT_A_MAX,
        "n_s": DEFAULT_N_S,
        "n_sel": DEFAULT_N_SEL,
        "boost_sweep": boost_sweep,
        "benchmarks": {
            "GWTC5_PL2P": {
                "r_hat": abh_pl2p["r_hat"], "R_z02": r02_pl, "xi": xi_pl,
                "alpha": round(float(np.median(abh_pl2p["flat"][:, 0])), 3),
                "lam": round(float(np.median(abh_pl2p["flat"][:, 1])), 3),
                "mu_low": round(float(np.median(abh_pl2p["flat"][:, 2])), 2),
                "mu_high": round(float(np.median(abh_pl2p["flat"][:, 3])), 2),
                "sig_high": round(float(np.median(abh_pl2p["flat"][:, 4])), 2),
                "kappa": round(float(np.median(abh_pl2p["flat"][:, 5])), 2),
                "kappa_ci90": [round(float(np.percentile(abh_pl2p["flat"][:, 5], 5)), 2),
                               round(float(np.percentile(abh_pl2p["flat"][:, 5], 95)), 2)],
                "mu_chi": round(float(np.median(abh_pl2p["flat"][:, 6])), 3),
                "sig_chi": round(float(np.median(abh_pl2p["flat"][:, 7])), 3),
                "max_lnL": round(float(abh_pl2p["lp_flat"].max()), 2),
            },
            "GWTC5_pop12g": {
                "r_hat": abh_12g["r_hat"], "R_z02": r02_12, "xi": xi_12,
                "alpha": round(float(np.median(abh_12g["flat"][:, 0])), 3),
                "f_2g": round(f2g_med, 3),
                "f_merger_equiv": round(f_merger_med, 3),
                "f_2g_ci90": [round(float(np.percentile(abh_12g["flat"][:, 1], 5)), 3),
                              round(float(np.percentile(abh_12g["flat"][:, 1], 95)), 3)],
                "m_max1": round(float(np.median(abh_12g["flat"][:, 2])), 1),
                "m_max1_ci90": [round(float(np.percentile(abh_12g["flat"][:, 2], 5)), 1),
                                round(float(np.percentile(abh_12g["flat"][:, 2], 95)), 1)],
                "mu_low": round(float(np.median(abh_12g["flat"][:, 3])), 2),
                "kappa": round(float(np.median(abh_12g["flat"][:, 4])), 2),
                "kappa_ci90": [round(float(np.percentile(abh_12g["flat"][:, 4], 5)), 2),
                               round(float(np.percentile(abh_12g["flat"][:, 4], 95)), 2)],
                "mu_chi1": round(float(np.median(abh_12g["flat"][:, 5])), 3),
                "sig_chi1": round(float(np.median(abh_12g["flat"][:, 6])), 3),
                "lam": round(float(np.median(abh_12g["flat"][:, 7])), 3),
                "max_lnL": round(float(abh_12g["lp_flat"].max()), 2),
            },
            "GWTC5_pop12g_excl_GW231123": {
                "n_ev": res_map["excl_GW231123"]["n_ev"], "r_hat": ar_no23["r_hat"],
                "f_2g": round(r2_no23, 3),
                "f_merger_equiv": round(2.0 * r2_no23 / (1.0 - r2_no23), 3),
                "m_max1": round(float(np.median(ar_no23["flat"][:, 2])), 1),
                "m_max1_ci90": [round(float(np.percentile(ar_no23["flat"][:, 2], 5)), 1),
                                round(float(np.percentile(ar_no23["flat"][:, 2], 95)), 1)],
                "kappa": round(float(np.median(ar_no23["flat"][:, 4])), 2),
                **bd_no23,
            },
            "O1_O4a_2605_15749": o4_bench,
        },
        "core_matrix": core_matrix,
        "sigma_sweep": sig_sweep,
        "sigma_sweep_pl2p": sig_sweep_pl2p,
        "zcut_sweep": zcut_sweep,
        "zcut_sweep_pl2p": zcut_sweep_pl2p,
        "fpbh_curves": fpbh_curves,
        "shape_sensitivity": shape_sens,
        "pe_prior_sensitivity": pe_prior_sens,
        "GWTC6_ext": g6_res,
        "quad_convergence": q_conv,
    }
    with open(os.path.join(OUT_DIR, "inference_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {time.time() - t0:.1f} s -> inference_results.json", flush=True)


if __name__ == "__main__":
    main()
