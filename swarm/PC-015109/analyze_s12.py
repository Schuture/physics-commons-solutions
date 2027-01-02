#!/usr/bin/env python3
"""Main analysis driver for PC-015109:
Large-angle E-mode and temperature-polarization correlations on the observed CMB sky.

Performs:
1. Diagnostics on all available Planck PR3 component-separated maps (SMICA, Commander,
   NILC, SEVEM; HM1xHM2, plus OE1xOE2 for SMICA) and template-cleaned PR4/NPIPE HFI 100x143
   (dust-cleaned with PR4 353 GHz, synchrotron-cleaned with PR4 30 GHz) plus PR4 Lollipop EE.
2. Noise characterization: compares pixel variance (II_COV, QQ_COV, UU_COV), HM/OE/rh half-difference
   noise spectra (white vs colored anisotropic 1/f+systematics!), and optional FFP10 end-to-end
   noise+systematics simulations.
3. Exact xQML cross-spectrum estimation (TT, EE, BB, TE, TB, EB) at Nside=16 (with MASTER pseudo-Cl
   cross-checks at Nside=16, 32, 64 and pixel-space C^{XY}(theta) cross-check vs Planck 2018 VII).
4. Exact constrained vs unconstrained Gaussian LambdaCDM (+ split noise!) Monte Carlo ensembles:
   - Unconstrained LambdaCDM + noise
   - Constrained (Method A): full-sky/inpainted-mask harmonic a_{lm}^{T,obs} conditioning
   - Constrained (Method B): exact masked-sky pixel-space Hoffman-Ribak GCR (accounting for T mask & noise!)
   - Cosmic-variance-limited (noiseless) benchmark (unconstrained & constrained)
5. Sensitivity & robustness sweeps:
   - Foreground separation: SMICA, Commander, NILC, SEVEM (PR3) + PR4 100x143 + PR4 Lollipop
   - Sky coverage: hm_common, common, common_pol_gal20, common_pol_gal30, lollipop_pr4
   - Noise model: white pixel-variance vs colored anisotropic calibrated to HM-diff/OE-diff (+ FFP10 if available)
   - Cosmological tau sensitivity: R3.01 (tau=0.0544) vs Lollipop fiducial (~0.058) vs scaled tau in [0.045, 0.062]
   - Pre-specified angular window checks: (60, 180), LiteBIRD 2508.16451 Table 1 windows (62, 105) TE & (68, 126) TQ
   - Joint statistics: (S_{1/2}^{TT}, S_{1/2}^{EE}) and (S_{1/2}^{TT}, S_{1/2}^{TE}) normalized distance
6. Convergence tables (+ one step beyond):
   - l_max: 10, 15, 20, 32, 40, 48 (scalar EE, TE, TQ) and 5, 8, 10, 12, 15 (local EE)
   - Nside: 8, 16 (xQML) and 16, 32, 64 (MASTER)
   - MC count: 1000, 5000, 20000, 50000, 100000 (with binomial SE)
   - Window / smoothing: cosine window f(l) vs Gaussian FWHM=640', 440', 320', 160'
"""
import gc
import json
import math
import os
import sys
import time
import numpy as np
import healpy as hp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cmb_core as cc
import gcr_and_tests as gt
import foreground_clean as fc

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
MAPS_DIR = os.path.join(DATA_DIR, "maps")
OUT_JSON = os.path.join(DATA_DIR, "results_summary.json")
OUT_NPZ = os.path.join(DATA_DIR, "results_arrays.npz")


def load_alm_truncated(npz_path, lmax, w_t=None, w_p=None):
    """Load deconvolved T,E,B alm from saved npz, truncate to lmax, apply windows, zero l=0,1."""
    d = np.load(npz_path)
    lm_in = int(d["lmax"])

    def trunc(a):
        out = np.zeros(hp.Alm.getsize(lmax), dtype=np.complex128)
        for m in range(lmax + 1):
            io = hp.Alm.getidx(lmax, np.arange(m, lmax + 1), m)
            ii = hp.Alm.getidx(lm_in, np.arange(m, lmax + 1), m)
            out[io] = a[ii]
        out[hp.Alm.getidx(lmax, 0, 0)] = 0.0
        out[hp.Alm.getidx(lmax, 1, 0)] = 0.0
        if lmax >= 1:
            out[hp.Alm.getidx(lmax, 1, 1)] = 0.0
        return out

    at = trunc(d["alm_t_dec"])
    ae = trunc(d["alm_e_dec"])
    ab = trunc(d["alm_b_dec"])
    if w_t is not None:
        at = hp.almxfl(at, w_t)
    if w_p is not None:
        ae = hp.almxfl(ae, w_p)
        ab = hp.almxfl(ab, w_p)
    return at, ae, ab


def maps_from_alm(at, ae, ab, nside, lmax):
    return hp.alm2map([at, ae, ab], nside=nside, lmax=lmax, pol=True)


def estimate_noise_cl_from_halfdiff(d_alm_t, d_alm_e, d_alm_b, mask_t, mask_p, nside, lmax):
    """Estimate noise C_l of a SINGLE half-split (HM1 or HM2) from half-difference delta = (HM1-HM2)/2.
    Note: Var(HM1) = Var(HM2) = 4 * Var((HM1-HM2)/2) = Var(HM1 - HM2) / 2!
    Wait: for cross-spectrum of HM1 and HM2, each split has variance 2 * Var(full) = 4 * Var((HM1-HM2)/2).
    So N_l^{split} = 2 * C_l(HM1 - HM2) / 4 = 0.5 * C_l(HM1 - HM2) = 2 * C_l((HM1-HM2)/2).
    Use MASTER (or simple fsky-corrected pseudo-Cl) on masked sky!
    """
    t, q, u = maps_from_alm(d_alm_t, d_alm_e, d_alm_b, nside, lmax)
    ht, he, hb = hp.map2alm([t * mask_t, q * mask_p, u * mask_p], lmax=lmax, iter=1, pol=True)
    fsky_t = float(mask_t.mean())
    fsky_p = float(mask_p.mean())
    # Since (HM1 - HM2)/2 has variance sigma_full^2 = 0.5 * sigma_split^2:
    # Multiply pseudo-Cl of delta by 2.0 / fsky to get N_l^{split} (each HM split)!
    n_tt = 2.0 * hp.alm2cl(ht) / fsky_t
    n_ee = 2.0 * hp.alm2cl(he) / fsky_p
    n_bb = 2.0 * hp.alm2cl(hb) / fsky_p
    # Smooth slightly with 3-pt moving average for l>=4 to avoid noisy zeros while keeping l=2,3 exact
    def smooth_nl(arr):
        out = arr.copy()
        for l in range(4, len(arr) - 1):
            out[l] = 0.25 * arr[l - 1] + 0.5 * arr[l] + 0.25 * arr[l + 1]
        return np.maximum(out, 0.0)
    return {"TT": np.maximum(n_tt, 0.0), "EE": smooth_nl(n_ee), "BB": smooth_nl(n_bb),
            "EE_raw": np.maximum(n_ee, 0.0), "BB_raw": np.maximum(n_bb, 0.0),
            "TE": 2.0 * hp.alm2cl(ht, he) / math.sqrt(fsky_t * fsky_p),
            "var_t_pix": 2.0 * float(np.var(t[mask_t > 0])),
            "var_q_pix": 2.0 * float(np.var(q[mask_p > 0])),
            "var_u_pix": 2.0 * float(np.var(u[mask_p > 0])),
            "t_map": t, "q_map": q, "u_map": u}


def build_anisotropic_weight_map(d_t, d_q, d_u, nside, smooth_deg=15.0):
    """Build a smooth positive relative-variance weight map w(p) (mean=1 on whole sky)
    from a half-difference noise map to capture Planck's ecliptic-pole scan depth modulation!
    """
    fwhm = np.deg2rad(smooth_deg)
    vt = np.maximum(hp.smoothing(d_t ** 2, fwhm=fwhm), 1e-12)
    vp = np.maximum(hp.smoothing(0.5 * (d_q ** 2 + d_u ** 2), fwhm=fwhm), 1e-12)
    vt /= vt.mean()
    vp /= vp.mean()
    return vt, vp


def tau_scaled_theory(cl_base, tau_new, tau_base=0.0544, lmax=64):
    """Approximate low-ell reionization-bump scaling relative to Planck 2018 baseline tau=0.0544.
    For ell <= 15, reionization dominates EE (~tau^2) and contributes significantly to TE (~tau).
    We calibrate the split between reionization and recombination smoothly from l=2..25:
    at l=2..8, EE is >98% reionization; by l=16..20 recombination takes over.
    To be strictly grounded, we also compare directly against Lollipop PR4 fiducial (tau~0.058).
    """
    # Empirical smooth transition weight matching Planck reionization bump (labeled explicitly as approximate!)
    out = {k: cl_base[k].copy() for k in cl_base}
    r = tau_new / tau_base
    for l in range(2, min(lmax + 1, len(cl_base["EE"]))):
        # Smooth reion fraction weight in EE and TE (vanishes cleanly by l=20)
        w_ee = 1.0 / (1.0 + math.exp((l - 12.0) / 2.0))
        w_te = 1.0 / (1.0 + math.exp((l - 10.0) / 2.0))
        out["EE"][l] = cl_base["EE"][l] * (w_ee * (r ** 2) + (1.0 - w_ee))
        out["TE"][l] = cl_base["TE"][l] * (w_te * r + (1.0 - w_te))
    return out


def compute_all_stats_from_cl(cl_tt, cl_ee, cl_te, mats):
    """Evaluate dict of S_{1/2} stats from spectra dict or batch arrays."""
    res = {}
    for key, (sp, M, lmin, lmax) in mats.items():
        arr = {"TT": cl_tt, "EE": cl_ee, "TE": cl_te}[sp]
        res[key] = cc.eval_s12(arr, M, lmin, lmax)
    return res


def summarize_dist(obs, sim_arr):
    """Return obs, log10(obs), sim median/p16/p84/p2.5/p97.5, and PTE = P(sim > obs) in %."""
    n = len(sim_arr)
    pte = 100.0 * float(np.mean(sim_arr > obs))
    se_pte = 100.0 * math.sqrt(max(pte / 100.0 * (1.0 - pte / 100.0), 1.0 / n) / n)
    p16, p50, p84 = np.percentile(sim_arr, [15.865, 50.0, 84.135])
    p025, p975 = np.percentile(sim_arr, [2.5, 97.5])
    # log10 stats (guard strictly positive)
    lsim = np.log10(np.maximum(sim_arr, 1e-30))
    lp16, lp50, lp84 = np.percentile(lsim, [15.865, 50.0, 84.135])
    return {
        "obs": float(obs),
        "log10_obs": float(math.log10(max(obs, 1e-30))),
        "sim_med": float(p50),
        "sim_p16": float(p16),
        "sim_p84": float(p84),
        "sim_p025": float(p025),
        "sim_p975": float(p975),
        "sim_mean": float(np.mean(sim_arr)),
        "log10_med": float(lp50),
        "log10_p16": float(lp16),
        "log10_p84": float(lp84),
        "pte_gt_pct": pte,
        "pte_se_pct": se_pte,
        "p_lt_pct": 100.0 - pte,
        "n_sim": n,
    }


def draw_noise_realizations_colored(nsim, n_l_dict, wt_pix, wp_pix, YT, YQE, YUE, YQB, YUB,
                                    mode_offsets, lmax, w_t, w_p, rng, noise_model="colored_aniso"):
    """Draw nsim noise map vectors on masked [T, Q, U] pixels.
    noise_model:
      'none': zero noise (cosmic-variance-limited)
      'white_aniso': uncorrelated pixel noise with variance var_t_pix*wt_pix / var_p_pix*wp_pix
      'colored_aniso': harmonic-space colored noise matching split N_l^{TT,EE,BB} modulated by
                       sqrt(wt_pix) / sqrt(wp_pix) (captures BOTH large-scale 1/f spectral tilt AND
                       ecliptic-pole scan-depth anisotropy!)
    """
    n_t = YT.shape[0]
    n_p = YQE.shape[0]
    if noise_model == "none":
        return np.zeros((nsim, n_t + 2 * n_p), dtype=np.float64)
    if noise_model == "white_aniso":
        nt = rng.standard_normal((nsim, n_t)) * np.sqrt(n_l_dict["var_t_pix"] * wt_pix)[None, :]
        nq = rng.standard_normal((nsim, n_p)) * np.sqrt(n_l_dict["var_q_pix"] * wp_pix)[None, :]
        nu = rng.standard_normal((nsim, n_p)) * np.sqrt(n_l_dict["var_u_pix"] * wp_pix)[None, :]
        return np.hstack([nt, nq, nu])
    # colored_aniso: draw sN_T, sN_E, sN_B with variance N_l (windowed by w_t, w_p already inside basis Y!)
    # Note: n_l_dict['TT','EE','BB'] were estimated from the *windowed* half-diff map,
    # so we divide N_l by w^2 inside the basis (where w>0.01) or generate directly on unweighted basis!
    m = YT.shape[1]
    sd_t = np.zeros(m); sd_e = np.zeros(m); sd_b = np.zeros(m)
    for l in range(2, lmax + 1):
        a, b = mode_offsets[l]
        wt_l = max(abs(w_t[l]), 1e-4)
        wp_l = max(abs(w_p[l]), 1e-4)
        sd_t[a:b] = math.sqrt(max(n_l_dict["TT"][l], 0.0)) / wt_l
        sd_e[a:b] = math.sqrt(max(n_l_dict["EE"][l], 0.0)) / wp_l
        sd_b[a:b] = math.sqrt(max(n_l_dict["BB"][l], 0.0)) / wp_l
    zT = rng.standard_normal((nsim, m)) * sd_t
    zE = rng.standard_normal((nsim, m)) * sd_e
    zB = rng.standard_normal((nsim, m)) * sd_b
    nt = (zT @ YT.T) * np.sqrt(wt_pix)[None, :]
    nq = (zE @ YQE.T + zB @ YQB.T) * np.sqrt(wp_pix)[None, :]
    nu = (zE @ YUE.T + zB @ YUB.T) * np.sqrt(wp_pix)[None, :]
    return np.hstack([nt, nq, nu])


def run_xq_mc_suite(xq, basis, gcr, cl_sig, n_l_dict, wt_pix, wp_pix, w_t, w_p,
                    t_obs_pix, sT_fullsky_obs, nsim, mats, noise_model="colored_aniso",
                    cond_mode="unconstrained", seed=42, batch_size=1000, ffp10_pairs=None,
                    n_l_dict_b=None, wt_pix_b=None, wp_pix_b=None, cache=None,
                    basis_a=None, basis_b=None, e_scale_a=None, e_scale_b=None,
                    post_deconv_ee=None, post_deconv_te=None):
    """Run batched exact xQML simulations for a given (signal, noise_model, cond_mode).
    cond_mode in {'unconstrained', 'cond_fullsky_alm', 'cond_gcr_masked'}.
    Pass a shared dict `cache={}` across ensembles sharing the same (xq, noise_model)
    to avoid recomputing S_a/S_b/LN_a/LN_b.
    Optional basis_a, basis_b provide distinct signal bases (e.g., carrying per-frequency
    NPIPE E-mode transfer functions), while `basis` is always used as the unattenuated
    output-map basis for generating measured split-difference noise.
    Optional e_scale_a, e_scale_b (shape n_modes) multiply sE mode-by-mode before projecting
    onto S_a/S_b (supporting isotropic or anisotropic f^E_{lm} transfer functions on a shared
    estimator). Optional post_deconv_ee, post_deconv_te divide estimated spectra before S_{1/2}.
    """
    t0_wall = time.time()
    rng = np.random.default_rng(seed)
    lmax = basis["lmax"]
    mo = basis["mode_offsets"]
    m = basis["n_modes"]
    YT, YQE, YUE, YQB, YUB = basis["YT"], basis["YQE"], basis["YUE"], basis["YQB"], basis["YUB"]

    d_tt = np.zeros(m); d_te = np.zeros(m); d_ee = np.zeros(m); d_bb = np.zeros(m)
    for l in range(2, lmax + 1):
        a, b = mo[l]
        d_tt[a:b] = cl_sig["TT"][l]
        d_te[a:b] = cl_sig["TE"][l]
        d_ee[a:b] = cl_sig["EE"][l]
        d_bb[a:b] = cl_sig["BB"][l]
    sq_tt = np.sqrt(d_tt)
    rho = np.where(d_tt > 0, d_te / np.sqrt(d_tt), 0.0)
    sq_ec = np.sqrt(np.maximum(d_ee - rho ** 2, 0.0))
    sq_bb = np.sqrt(d_bb)

    def make_y_full(bas):
        n_t_loc = bas["YT"].shape[0]
        n_p_loc = bas["YQE"].shape[0]
        YT_f = np.zeros((n_t_loc + 2 * n_p_loc, m), dtype=np.float64)
        YE_f = np.zeros((n_t_loc + 2 * n_p_loc, m), dtype=np.float64)
        YB_f = np.zeros((n_t_loc + 2 * n_p_loc, m), dtype=np.float64)
        YT_f[:n_t_loc, :] = bas["YT"]
        YE_f[n_t_loc:n_t_loc + n_p_loc, :] = bas["YQE"]
        YE_f[n_t_loc + n_p_loc:, :] = bas["YUE"]
        YB_f[n_t_loc:n_t_loc + n_p_loc, :] = bas["YQB"]
        YB_f[n_t_loc + n_p_loc:, :] = bas["YUB"]
        return {"T": YT_f, "E": YE_f, "B": YB_f}

    keys_est = ["T", "E"] + (["B"] if any("B" in s for s in xq.spectra) else [])
    if cache is not None and "S_a" in cache:
        S_a, S_b = cache["S_a"], cache["S_b"]
    else:
        Y_full_noise = make_y_full(basis)
        Y_full_a = Y_full_noise if basis_a is None else make_y_full(basis_a)
        Y_full_b = Y_full_a if basis_b is None else make_y_full(basis_b)
        S_a = {(i, k): Y_full_a[i].T @ xq.invA[k] for i in ("T", "E", "B") for k in keys_est}
        if xq.sym_noise and basis_b is None:
            S_b = S_a
        else:
            S_b = {(i, k): Y_full_b[i].T @ xq.invB[k] for i in ("T", "E", "B") for k in keys_est}
        if cache is not None:
            cache["S_a"], cache["S_b"], cache["Y_full"] = S_a, S_b, Y_full_noise

    nl_b = n_l_dict if n_l_dict_b is None else n_l_dict_b
    wt_b = wt_pix if wt_pix_b is None else wt_pix_b
    wp_b = wp_pix if wp_pix_b is None else wp_pix_b
    m_est = xq.m_est
    nc_key = f"LN_{noise_model}"
    if cache is not None and nc_key in cache:
        LN_a, LN_b = cache[nc_key]
    elif ffp10_pairs is None and noise_model == "colored_aniso":
        Y_full = cache["Y_full"] if (cache is not None and "Y_full" in cache) else make_y_full(basis)

        def build_ca_chol(nl_d, wtp, wpp, inv_d):
            sw = np.concatenate([np.sqrt(wtp), np.sqrt(wpp), np.sqrt(wpp)])
            sd_t = np.zeros(m); sd_e = np.zeros(m); sd_b = np.zeros(m)
            for l in range(2, lmax + 1):
                a, b = mo[l]
                sd_t[a:b] = math.sqrt(max(nl_d["TT"][l], 0.0)) / max(abs(w_t[l]), 1e-4)
                sd_e[a:b] = math.sqrt(max(nl_d["EE"][l], 0.0)) / max(abs(w_p[l]), 1e-4)
                sd_b[a:b] = math.sqrt(max(nl_d["BB"][l], 0.0)) / max(abs(w_p[l]), 1e-4)
            sd_map = {"T": sd_t, "E": sd_e, "B": sd_b}
            blocks = [np.vstack([sd_map[i][:, None] * (Y_full[i].T @ (sw[:, None] * inv_d[k])) for i in ("T", "E", "B")]) for k in keys_est]
            G = np.hstack(blocks)
            CovN = G.T @ G
            CovN[np.diag_indices_from(CovN)] += 1e-24 * max(float(np.max(np.diag(CovN))), 1.0)
            ev, evec = np.linalg.eigh(CovN)
            return evec * np.sqrt(np.maximum(ev, 0.0))[None, :]

        LN_a = build_ca_chol(n_l_dict, wt_pix, wp_pix, xq.invA)
        LN_b = LN_a if (xq.sym_noise and n_l_dict_b is None) else build_ca_chol(nl_b, wt_b, wp_b, xq.invB)
        if cache is not None:
            cache[nc_key] = (LN_a, LN_b)
    elif ffp10_pairs is None and noise_model == "white_aniso":
        def build_wn_chol(nl_d, wtp, wpp, inv_d):
            v_pix = np.concatenate([nl_d["var_t_pix"] * wtp, nl_d["var_q_pix"] * wpp, nl_d["var_u_pix"] * wpp])
            G = np.hstack([np.sqrt(v_pix)[:, None] * inv_d[k] for k in keys_est])
            CovN = G.T @ G
            ev, evec = np.linalg.eigh(CovN)
            return evec * np.sqrt(np.maximum(ev, 0.0))[None, :]
        LN_a = build_wn_chol(n_l_dict, wt_pix, wp_pix, xq.invA)
        LN_b = LN_a if (xq.sym_noise and n_l_dict_b is None) else build_wn_chol(nl_b, wt_b, wp_b, xq.invB)
        if cache is not None:
            cache[nc_key] = (LN_a, LN_b)
    else:
        LN_a = LN_b = None

    out_stats = {k: np.empty(nsim, dtype=np.float64) for k in mats}
    lmax_e = xq.lmax_est
    sum_cl = {sp: np.zeros(lmax_e + 1) for sp in ("TT", "EE", "TE", "BB")}
    sum_cl2 = {sp: np.zeros(lmax_e + 1) for sp in ("TT", "EE", "TE", "BB")}

    if cond_mode == "cond_fullsky_alm":
        mean_E_alm = sT_fullsky_obs * np.where(d_tt > 0, d_te / d_tt, 0.0)
        ua_fixed = {k: sT_fullsky_obs @ S_a[("T", k)] + mean_E_alm @ S_a[("E", k)] for k in keys_est}
        ub_fixed = ua_fixed if xq.sym_noise else {k: sT_fullsky_obs @ S_b[("T", k)] + mean_E_alm @ S_b[("E", k)] for k in keys_est}

    # For cond_gcr_masked: precompute exact GCR posterior mean + posterior covariance in projected space?
    # Notice: (sT, sE, sB) = (mu_T, mu_E, 0) + (delta_T, delta_E, delta_B) where delta is Gaussian with zero mean!
    # Using Hoffman-Ribak directly for sT, sE, sB gives ~0.1s per 1000? Wait: YT @ sT^T is still cheap
    # when batch=500, and for cond_gcr_masked + unconstrained, drawing (sT, sE, sB) and projecting via S_a
    # is super fast (~2-3s per 10,000 sims!)!
    # Even better: when ffp10_pairs is None and noise_model != 'none', draw noise in 1 matmul with LN_a/LN_b!
    K_e = len(keys_est)
    i0 = 0
    while i0 < nsim:
        bs = min(batch_size, nsim - i0)
        if cond_mode == "unconstrained":
            z1 = rng.standard_normal((bs, m))
            z2 = rng.standard_normal((bs, m))
            z3 = rng.standard_normal((bs, m))
            sT = z1 * sq_tt
            sE = z1 * rho + z2 * sq_ec
            sB = z3 * sq_bb
            sE_a = sE if e_scale_a is None else (sE * e_scale_a[None, :])
            sE_b = sE if e_scale_b is None else (sE * e_scale_b[None, :])
            ua_s = {k: sT @ S_a[("T", k)] + sE_a @ S_a[("E", k)] + sB @ S_a[("B", k)] for k in keys_est}
            ub_s = ua_s if (xq.sym_noise and basis_b is None and e_scale_a is None and e_scale_b is None) else \
                   {k: sT @ S_b[("T", k)] + sE_b @ S_b[("E", k)] + sB @ S_b[("B", k)] for k in keys_est}
        elif cond_mode == "cond_fullsky_alm":
            z2 = rng.standard_normal((bs, m)) * sq_ec
            z3 = rng.standard_normal((bs, m)) * sq_bb
            ua_s = {k: ua_fixed[k][None, :] + z2 @ S_a[("E", k)] + z3 @ S_a[("B", k)] for k in keys_est}
            ub_s = ua_s if (xq.sym_noise and basis_b is None) else \
                   {k: ub_fixed[k][None, :] + z2 @ S_b[("E", k)] + z3 @ S_b[("B", k)] for k in keys_est}
        elif cond_mode == "cond_gcr_masked":
            dr = gcr.sample(t_obs_pix, bs, rng)
            sT, sE, sB = dr["T"], dr["E"], dr["B"]
            sE_a = sE if e_scale_a is None else (sE * e_scale_a[None, :])
            sE_b = sE if e_scale_b is None else (sE * e_scale_b[None, :])
            ua_s = {k: sT @ S_a[("T", k)] + sE_a @ S_a[("E", k)] + sB @ S_a[("B", k)] for k in keys_est}
            ub_s = ua_s if (xq.sym_noise and basis_b is None and e_scale_a is None and e_scale_b is None) else \
                   {k: sT @ S_b[("T", k)] + sE_b @ S_b[("E", k)] + sB @ S_b[("B", k)] for k in keys_est}
        else:
            raise ValueError(cond_mode)

        if ffp10_pairs is not None:
            nf = len(ffp10_pairs)
            na = np.array([ffp10_pairs[j][0] for j in rng.integers(0, nf, size=bs)])
            nb = np.array([ffp10_pairs[j][1] for j in rng.integers(0, nf, size=bs)])
            ua = {k: ua_s[k] + na @ xq.invA[k] for k in keys_est}
            ub = {k: ub_s[k] + nb @ xq.invB[k] for k in keys_est}
        elif LN_a is not None:
            ga = rng.standard_normal((bs, K_e * m_est)) @ LN_a.T
            gb = rng.standard_normal((bs, K_e * m_est)) @ LN_b.T
            ua = {k: ua_s[k] + ga[:, j * m_est:(j + 1) * m_est] for j, k in enumerate(keys_est)}
            ub = {k: ub_s[k] + gb[:, j * m_est:(j + 1) * m_est] for j, k in enumerate(keys_est)}
        else:
            ua, ub = ua_s, ub_s

        est = xq.estimate_from_projected(ua, ub)
        if post_deconv_ee is not None:
            est["EE"] = est["EE"] / post_deconv_ee[None, :]
        if post_deconv_te is not None:
            est["TE"] = est["TE"] / post_deconv_te[None, :]
        for sp in ("TT", "EE", "TE", "BB"):
            if sp in est:
                sum_cl[sp] += est[sp].sum(axis=0)
                sum_cl2[sp] += (est[sp] ** 2).sum(axis=0)
        st = compute_all_stats_from_cl(est["TT"], est["EE"], est["TE"], mats)
        for k in mats:
            out_stats[k][i0:i0 + bs] = st[k]
        i0 += bs

    cl_diag = {}
    for sp in ("TT", "EE", "TE", "BB"):
        mu = sum_cl[sp] / nsim
        sd = np.sqrt(np.maximum(sum_cl2[sp] / nsim - mu ** 2, 0.0))
        cl_diag[sp] = {"mean": mu.tolist(), "std": sd.tolist()}
    return out_stats, cl_diag


def main():
    t_start = time.time()
    nside = 16
    lmax_basis = 48  # Cosine filter f(l) goes cleanly to 0 at l=48!
    lmax_est = 32    # Default S_{1/2} upper limit for scalar EE and TE
    nsim_main = int(os.environ.get("NSIM_MAIN", "50000"))
    nsim_sens = int(os.environ.get("NSIM_SENS", "20000"))

    print(f"=== PC-015109 Main Analysis (NSIM_MAIN={nsim_main}, NSIM_SENS={nsim_sens}) ===", flush=True)

    # Load theory spectra (Planck 2018 R3.01, tau=0.0544) and Lollipop fiducial (~0.058)
    cl_th = cc.load_planck_theory(lmax=96)
    cl_th["BB"] = np.maximum(cl_th["BB"], 0.0)
    # Exact block-diagonal fiducial spectrum (TE_fid = 0) inside xQML weighting matrix C^{-1}:
    # prevents unmodeled large-scale polarization systematics (e.g. PR3 l=2 residual dipole leakage)
    # from leaking into T / TT / TE through S_TP while keeping ALL four spectra (TT,EE,BB,TE)
    # strictly unbiased! Full Planck 2018 LambdaCDM cl_th (WITH nonzero C_l^TE!) is STILL used
    # in the forward signal simulation and exact Hoffman-Ribak GCR conditioning!
    cl_fid_est = {"TT": cl_th["TT"].copy(), "TE": np.zeros_like(cl_th["TE"]),
                  "EE": cl_th["EE"].copy(), "BB": cl_th["BB"].copy()}

    def add_md_marg(N_diag_vec, pix_idx, ns_in, amp=1e5):
        """Return 2D noise covariance with exact monopole+dipole marginalization on T pixels."""
        vecs = np.column_stack(hp.pix2vec(ns_in, pix_idx))
        M01 = np.column_stack([np.ones(len(pix_idx)), vecs])
        N2 = np.diag(N_diag_vec).copy()
        nt_loc = len(pix_idx)
        N2[:nt_loc, :nt_loc] += amp * (M01 @ M01.T)
        return N2

    # Lollipop fiducial EE (for tau comparison)
    lol_fid = np.loadtxt(os.path.join(DATA_DIR, "fiducial_lolEB_planck2018_tensor_lensedCls.dat"))
    cl_lol_fid_ee = np.zeros(97)
    for r in lol_fid:
        l = int(r[0])
        if 2 <= l <= 96:
            cl_lol_fid_ee[l] = r[1]

    # S_{1/2} matrices
    mats = {
        "TT_30":         ("TT", cc.s12_matrix(2, 30, "TT"), 2, 30),
        "EE_scal_32":    ("EE", cc.s12_matrix(2, 32, "EE_scalar"), 2, 32),
        "EE_scal_3_32":  ("EE", cc.s12_matrix(3, 32, "EE_scalar"), 3, 32),
        "EE_scal_20":    ("EE", cc.s12_matrix(2, 20, "EE_scalar"), 2, 20),
        "EE_scal_15":    ("EE", cc.s12_matrix(2, 15, "EE_scalar"), 2, 15),
        "EE_scal_10":    ("EE", cc.s12_matrix(2, 10, "EE_scalar"), 2, 10),
        "EE_loc_3_10":   ("EE", cc.s12_matrix(3, 10, "EE_local"), 3, 10),
        "EE_loc_2_10":   ("EE", cc.s12_matrix(2, 10, "EE_local"), 2, 10),
        "EE_loc_3_8":    ("EE", cc.s12_matrix(3, 8, "EE_local"), 3, 8),
        "EE_loc_3_12":   ("EE", cc.s12_matrix(3, 12, "EE_local"), 3, 12),
        "EE_loc_3_15":   ("EE", cc.s12_matrix(3, 15, "EE_local"), 3, 15),
        "TE_32":         ("TE", cc.s12_matrix(2, 32, "TE"), 2, 32),
        "TE_20":         ("TE", cc.s12_matrix(2, 20, "TE"), 2, 20),
        "TE_15":         ("TE", cc.s12_matrix(2, 15, "TE"), 2, 15),
        "TE_10":         ("TE", cc.s12_matrix(2, 10, "TE"), 2, 10),
        "TE_62_105":     ("TE", cc.s12_matrix(2, 32, "TE", x1=math.cos(math.radians(105)), x2=math.cos(math.radians(62))), 2, 32),
        "TQ_32":         ("TE", cc.s12_matrix(2, 32, "TQ"), 2, 32),
        "TQ_68_126":     ("TE", cc.s12_matrix(2, 32, "TQ", x1=math.cos(math.radians(126)), x2=math.cos(math.radians(68))), 2, 32),
    }

    # Check which map products are present
    avail = sorted(f[:-4] for f in os.listdir(MAPS_DIR) if f.endswith(".npz"))
    print("Available maps:", avail, flush=True)

    # Window functions (Shi et al. 2206.05920 Eq. 9 cosine window for polarization/xQML)
    w_cos = cc.cosine_window(lmax_basis)
    # Use Gaussian 640' for T? Wait: Shi et al. 2206.05920 used Gaussian 640' for TT, cosine for EE!
    # For consistent TE xQML with zero window mismatch, use cosine window for BOTH T and P!
    # (And check Gaussian 640' and 440' as window-sensitivity tests!)
    w_t = w_cos.copy()
    w_p = w_cos.copy()

    # Load masks at Nside=16
    masks16 = np.load(os.path.join(DATA_DIR, "masks_ns16.npz"))
    mt_hm = masks16["hm_common_int"]
    mp_hm = masks16["hm_common_pol"]

    # Helper to load a PR3 HM pair
    def load_pair(name_a, name_b, wt=w_t, wp=w_p, nside_o=nside, lmax_o=lmax_basis):
        ata, aea, aba = load_alm_truncated(os.path.join(MAPS_DIR, f"{name_a}.npz"), lmax_o, wt, wp)
        atb, aeb, abb = load_alm_truncated(os.path.join(MAPS_DIR, f"{name_b}.npz"), lmax_o, wt, wp)
        return (ata, aea, aba), (atb, aeb, abb)

    # Results container
    only_pr4 = os.environ.get("ONLY_PR4", "0") == "1"
    if only_pr4:
        with open(OUT_JSON) as f:
            results = json.load(f)
        print("ONLY_PR4=1: loaded existing results_summary.json; updating PR4 100x143 pipelines only.", flush=True)
    else:
        results = {"meta": {"nside": nside, "lmax_basis": lmax_basis, "lmax_est": lmax_est,
                            "nsim_main": nsim_main, "nsim_sens": nsim_sens, "avail_maps": avail},
                   "pipelines": {}, "pr4_tf_sensitivity": {}, "masks_sweep": {}, "noise_sweep": {},
                   "tau_sweep": {}, "window_sweep": {}, "convergence": {}, "lollipop_pr4": {}, "official_r3": {}}

    # ------------------------------------------------------------------
    # PART 1: Build PR3 SMICA HM baseline (exact xQML, hm_common masks)
    # ------------------------------------------------------------------
    pix_t = np.where(mt_hm > 0)[0]
    pix_p = np.where(mp_hm > 0)[0]
    basis = cc.build_real_harmonic_basis(nside, lmax_basis, pix_t, pix_p, w_t=w_t, w_p=w_p)
    print(f"Built Nside=16 basis (lmax={lmax_basis}): n_t={len(pix_t)}, n_p={len(pix_p)}, n_modes={basis['n_modes']}", flush=True)

    # Load PR3 pipelines (HM1xHM2, plus OE1xOE2 where available)
    pipe_specs = []
    for comp in ("smica", "comm", "nilc", "sevem"):
        if f"pr3_{comp}_hm1" in avail and f"pr3_{comp}_hm2" in avail:
            pipe_specs.append((f"pr3_{comp}_hm", f"pr3_{comp}_hm1", f"pr3_{comp}_hm2", mt_hm, mp_hm, f"pr3_{comp}_full"))
        if f"pr3_{comp}_oe1" in avail and f"pr3_{comp}_oe2" in avail:
            pipe_specs.append((f"pr3_{comp}_oe", f"pr3_{comp}_oe1", f"pr3_{comp}_oe2", masks16["common_int"], masks16["common_pol"], f"pr3_{comp}_full"))

    # Also construct PR4 NPIPE 100x143 template-cleaned (dust=353, sync=030) if present!
    pr4_ready = all(k in avail for k in (
        "pr4_hfi100_rh1", "pr4_hfi100_rh2", "pr4_hfi143_rh1", "pr4_hfi143_rh2",
        "pr4_hfi353_rh1", "pr4_hfi353_rh2", "pr4_lfi030_rh1", "pr4_lfi030_rh2"))
    pr4_clean_info = {}
    if pr4_ready:
        print("Building template-cleaned PR4 NPIPE 100 and 143 GHz maps...", flush=True)
        # Load ringhalf maps and form full = 0.5*(rh1 + rh2) and diff = 0.5*(rh1 - rh2)
        def load_rh_pair(tag):
            a = load_alm_truncated(os.path.join(MAPS_DIR, f"{tag}_rh1.npz"), lmax_basis, w_t, w_p)
            b = load_alm_truncated(os.path.join(MAPS_DIR, f"{tag}_rh2.npz"), lmax_basis, w_t, w_p)
            return a, b
        a100_1, a100_2 = load_rh_pair("pr4_hfi100")
        a143_1, a143_2 = load_rh_pair("pr4_hfi143")
        a353_1, a353_2 = load_rh_pair("pr4_hfi353")
        a030_1, a030_2 = load_rh_pair("pr4_lfi030")
        # Full maps in pixel space
        t100, q100, u100 = maps_from_alm(*[(a100_1[i]+a100_2[i])*0.5 for i in range(3)], nside, lmax_basis)
        t143, q143, u143 = maps_from_alm(*[(a143_1[i]+a143_2[i])*0.5 for i in range(3)], nside, lmax_basis)
        t353, q353, u353 = maps_from_alm(*[(a353_1[i]+a353_2[i])*0.5 for i in range(3)], nside, lmax_basis)
        t030, q030, u030 = maps_from_alm(*[(a030_1[i]+a030_2[i])*0.5 for i in range(3)], nside, lmax_basis)
        # Half-diff maps (for noise estimation of 100 and 143!)
        dt100, dq100, du100 = maps_from_alm(*[(a100_1[i]-a100_2[i])*0.5 for i in range(3)], nside, lmax_basis)
        dt143, dq143, du143 = maps_from_alm(*[(a143_1[i]-a143_2[i])*0.5 for i in range(3)], nside, lmax_basis)
        dt353, dq353, du353 = maps_from_alm(*[(a353_1[i]-a353_2[i])*0.5 for i in range(3)], nside, lmax_basis)
        dt030, dq030, du030 = maps_from_alm(*[(a030_1[i]-a030_2[i])*0.5 for i in range(3)], nside, lmax_basis)
        # Fit dust (353) and synchrotron (030) templates on Lollipop PR4 mask AND common_pol mask!
        m_fit = masks16["common_pol"]
        # Use cross-split fit on rh1/rh2 or full map; note at 100/143 template noise is small vs dust/sync!
        for nu, (qn, un, dqn, dun) in [("100", (q100, u100, dq100, du100)), ("143", (q143, u143, dq143, du143))]:
            al, be, ae_, be_, rb, ra = fc.fit_qu_templates(qn, un, q353, u353, q030, u030, m_fit, use_sync=True)
            # Also fit on Lollipop mask as check
            al_l, be_l, _, _, rb_l, ra_l = fc.fit_qu_templates(qn, un, q353, u353, q030, u030, masks16["lollipop_pr4"], use_sync=True)
            # Check on rh1 using rh2 templates (zero template noise bias!)
            q1n, u1n = maps_from_alm(*a100_1, nside, lmax_basis)[1:] if nu=="100" else maps_from_alm(*a143_1, nside, lmax_basis)[1:]
            q3_2, u3_2 = maps_from_alm(*a353_2, nside, lmax_basis)[1:]
            q0_2, u0_2 = maps_from_alm(*a030_2, nside, lmax_basis)[1:]
            al_x, be_x, _, _, _, _ = fc.fit_qu_templates(q1n, u1n, q3_2, u3_2, q0_2, u0_2, m_fit, use_sync=True)
            pr4_clean_info[nu] = {
                "alpha_common": al, "beta_common": be, "alpha_err": ae_, "beta_err": be_,
                "rms_before_uK": rb, "rms_after_uK": ra,
                "alpha_lollipop": al_l, "beta_lollipop": be_l, "rms_before_lol": rb_l, "rms_after_lol": ra_l,
                "alpha_cross_rh": al_x, "beta_cross_rh": be_x,
            }
            print(f"  PR4 {nu} GHz template fit (common_pol): alpha_dust={al:.5f}±{ae_:.5f}, beta_sync={be:.5f}±{be_:.5f}, RMS {rb:.3f}->{ra:.3f} uK", flush=True)
            print(f"  PR4 {nu} GHz template fit (lollipop):   alpha_dust={al_l:.5f}, beta_sync={be_l:.5f}, RMS {rb_l:.3f}->{ra_l:.3f} uK", flush=True)
        results["pr4_template_fit"] = pr4_clean_info

    # Check if SMICA full is available to extract exact II_COV/QQ_COV/UU_COV pixel variances
    # AND reference observed T map for conditioning!
    def build_obs_vec(t, q, u, pt, pp):
        return np.concatenate([t[pt], q[pp], u[pp]])

    saved_arrays = {}

    # ------------------------------------------------------------------
    # Loop over PR3 pipelines (SMICA HM primary, plus Comm, NILC, SEVEM, SMICA OE)
    # ------------------------------------------------------------------
    smica_ref = None
    for (pname, na_name, nb_name, mt_p, mp_p, full_name) in ([] if only_pr4 else pipe_specs):
        print(f"\n--- Pipeline: {pname} ({na_name} x {nb_name}) ---", flush=True)
        pt = np.where(mt_p > 0)[0]
        pp = np.where(mp_p > 0)[0]
        bas = basis if (np.array_equal(mt_p, mt_hm) and np.array_equal(mp_p, mp_hm)) else \
              cc.build_real_harmonic_basis(nside, lmax_basis, pt, pp, w_t=w_t, w_p=w_p)
        (ata, aea, aba), (atb, aeb, abb) = load_pair(na_name, nb_name)
        ta, qa, ua = maps_from_alm(ata, aea, aba, nside, lmax_basis)
        tb, qb, ub = maps_from_alm(atb, aeb, abb, nside, lmax_basis)

        # Half-difference noise characterization
        d_at = 0.5 * (ata - atb); d_ae = 0.5 * (aea - aeb); d_ab = 0.5 * (aba - abb)
        nl = estimate_noise_cl_from_halfdiff(d_at, d_ae, d_ab, mt_p, mp_p, nside, lmax_basis)
        wt_pix_full, wp_pix_full = build_anisotropic_weight_map(nl["t_map"], nl["q_map"], nl["u_map"], nside, smooth_deg=20.0)
        # Re-normalize weights on unmasked pixels to mean 1
        wt_p = wt_pix_full[pt] / np.mean(wt_pix_full[pt])
        wp_p = wp_pix_full[pp] / np.mean(wp_pix_full[pp])

        # Also compare vs II_COV/QQ_COV/UU_COV if full map exists
        cov_diag_note = {}
        full_path = os.path.join(MAPS_DIR, f"{full_name}.npz")
        if os.path.exists(full_path):
            fd = np.load(full_path)
            if "QQ_COV_ns16" in fd:
                # For HM split, variance ~ 2 * full variance
                cov_q = 2.0 * float(np.nanmedian(fd["QQ_COV_ns16"][pp]))
                cov_u = 2.0 * float(np.nanmedian(fd["UU_COV_ns16"][pp]))
                cov_i = 2.0 * float(np.nanmedian(fd["II_COV_ns16"][pt]))
                cov_diag_note = {"cov_2x_full_I": cov_i, "cov_2x_full_Q": cov_q, "cov_2x_full_U": cov_u}

        # Build exact monopole/dipole-marginalized, block-diagonal (TE_fid=0) xQML!
        N_diag_xq = np.concatenate([
            np.maximum(nl["var_t_pix"] * wt_p, 1e-4),
            np.maximum(nl["var_q_pix"] * wp_p, 1e-6),
            np.maximum(nl["var_u_pix"] * wp_p, 1e-6),
        ])
        N_md_xq = add_md_marg(N_diag_xq, pt, nside)
        xq = cc.XQML(bas, cl_fid_est, N_md_xq, lmax_est=lmax_est, spectra=("TT", "EE", "BB", "TE"))

        xa = build_obs_vec(ta, qa, ua, pt, pp)
        xb = build_obs_vec(tb, qb, ub, pt, pp)
        cl_obs = xq.estimate(xa, xb)
        # Also record joint (TE_fid!=0) xQML diagnostic comparison on data (pitfall demonstration!)
        xq_joint = cc.XQML(bas, cl_th, N_md_xq, lmax_est=lmax_est, spectra=("TT", "EE", "BB", "TE"))
        cl_obs_joint = xq_joint.estimate(xa, xb)
        st_joint = compute_all_stats_from_cl(cl_obs_joint["TT"], cl_obs_joint["EE"], cl_obs_joint["TE"], mats)
        del xq_joint
        stats_obs = compute_all_stats_from_cl(cl_obs["TT"], cl_obs["EE"], cl_obs["TE"], mats)
        print(f"  Observed (block TE_fid=0 + MD marg): S12_TT(30)={stats_obs['TT_30']:.1f} (joint:{st_joint['TT_30']:.1f})  "
              f"EE_scal(2..32)={stats_obs['EE_scal_32']:.3e}  EE_scal(3..32)={stats_obs['EE_scal_3_32']:.3e}  "
              f"EE_loc(3..10)={stats_obs['EE_loc_3_10']:.2f}  TE(32)={stats_obs['TE_32']:.4f} (joint:{st_joint['TE_32']:.4f})  "
              f"TQ(32)={stats_obs['TQ_32']:.4e}", flush=True)
        print(f"  Noise RMS(split): T={math.sqrt(nl['var_t_pix']):.2f} uK, Q={math.sqrt(nl['var_q_pix']):.3f} uK, "
              f"U={math.sqrt(nl['var_u_pix']):.3f} uK  {cov_diag_note}", flush=True)
        print(f"  Noise C_l^EE(split, l=2..10): {[float(f'{x:.2e}') for x in nl['EE'][2:11]]}", flush=True)
        print(f"  Data  C_l^EE(l=2..10):        {[float(f'{x:.2e}') for x in cl_obs['EE'][2:11]]}", flush=True)
        print(f"  Data  C_l^TE(l=2..10):        {[float(f'{x:+.2e}') for x in cl_obs['TE'][2:11]]}", flush=True)

        # Observed full-sky T alm for Method A (average of HM1, HM2, or full map if available)
        if os.path.exists(full_path):
            at_f, ae_f, ab_f = load_alm_truncated(full_path, lmax_basis, w_t, w_p)
            t_full_obs, _, _ = maps_from_alm(at_f, ae_f, ab_f, nside, lmax_basis)
            inv_wt = np.where(w_t >= 1e-4, 1.0 / np.maximum(w_t, 1e-4), 0.0)
            at_cond = hp.almxfl(at_f, inv_wt)
            t_obs_pix = t_full_obs[pt]
            n_tt_obs_var = 0.5 * nl["var_t_pix"] * wt_p
        else:
            at_avg = 0.5 * (ata + atb)
            t_avg = 0.5 * (ta + tb)
            inv_wt = np.where(w_t >= 1e-4, 1.0 / np.maximum(w_t, 1e-4), 0.0)
            at_cond = hp.almxfl(at_avg, inv_wt)
            t_obs_pix = t_avg[pt]
            n_tt_obs_var = 0.5 * nl["var_t_pix"] * wt_p
        sT_fullsky_obs = cc.alm_to_real_vec(at_cond, lmax_basis)

        # Exact masked-sky Hoffman-Ribak GCR WITH exact monopole/dipole marginalization!
        vecs_g = np.column_stack(hp.pix2vec(nside, pt))
        M01_g = np.column_stack([np.ones(len(pt)), vecs_g])
        N_tt_gcr = np.diag(np.maximum(n_tt_obs_var, 1e-4)) + 1e5 * (M01_g @ M01_g.T)
        gcr = gt.HarmonicGCR(bas, cl_th, N_tt_gcr)

        ns = nsim_main if pname == "pr3_smica_hm" else nsim_sens
        # Run 3 ensembles sharing cached S_a/S_b/LN_a/LN_b!
        pipe_cache = {}
        mc_unc, diag_unc = run_xq_mc_suite(xq, bas, gcr, cl_th, nl, wt_p, wp_p, w_t, w_p,
                                           t_obs_pix, sT_fullsky_obs, ns, mats,
                                           noise_model="colored_aniso", cond_mode="unconstrained", seed=1001, cache=pipe_cache)
        mc_gcr, diag_gcr = run_xq_mc_suite(xq, bas, gcr, cl_th, nl, wt_p, wp_p, w_t, w_p,
                                           t_obs_pix, sT_fullsky_obs, ns, mats,
                                           noise_model="colored_aniso", cond_mode="cond_gcr_masked", seed=2002, cache=pipe_cache)
        mc_alm, diag_alm = run_xq_mc_suite(xq, bas, gcr, cl_th, nl, wt_p, wp_p, w_t, w_p,
                                           t_obs_pix, sT_fullsky_obs, ns, mats,
                                           noise_model="colored_aniso", cond_mode="cond_fullsky_alm", seed=3003, cache=pipe_cache)

        p_res = {
            "fsky_t": float(mt_p.mean()),
            "fsky_p": float(mp_p.mean()),
            "noise_rms_split": {"T": math.sqrt(nl["var_t_pix"]), "Q": math.sqrt(nl["var_q_pix"]), "U": math.sqrt(nl["var_u_pix"])},
            "noise_cov_check": cov_diag_note,
            "noise_cl_split": {k: nl[k][:lmax_est + 1].tolist() for k in ("TT", "EE", "BB", "EE_raw", "BB_raw")},
            "cl_obs": {sp: cl_obs[sp].tolist() for sp in ("TT", "EE", "BB", "TE")},
            "joint_xqml_pitfall_obs": {k: float(st_joint[k]) for k in ("TT_30", "EE_scal_32", "EE_scal_3_32", "EE_loc_3_10", "TE_32", "TQ_32")},
            "cl_unc_mean": {sp: diag_unc[sp]["mean"] for sp in ("TT", "EE", "TE", "BB")},
            "cl_unc_std":  {sp: diag_unc[sp]["std"]  for sp in ("TT", "EE", "TE", "BB")},
            "cl_gcr_mean": {sp: diag_gcr[sp]["mean"] for sp in ("TT", "EE", "TE", "BB")},
            "cl_gcr_std":  {sp: diag_gcr[sp]["std"]  for sp in ("TT", "EE", "TE", "BB")},
            "unconstrained":    {k: summarize_dist(stats_obs[k], mc_unc[k]) for k in mats},
            "cond_gcr_masked":  {k: summarize_dist(stats_obs[k], mc_gcr[k]) for k in mats},
            "cond_fullsky_alm": {k: summarize_dist(stats_obs[k], mc_alm[k]) for k in mats},
        }
        # Joint normalized Euclidean distance (Chiocchetta et al. Eq. 27)
        for ens_name, mc_d in [("unconstrained", mc_unc), ("cond_gcr_masked", mc_gcr)]:
            for sk in ("EE_scal_32", "EE_loc_3_10", "TE_32", "TQ_32"):
                mt_m = np.mean(mc_d["TT_30"])
                ms_m = np.mean(mc_d[sk])
                j_sim = np.sqrt((mc_d["TT_30"] / mt_m) ** 2 + (mc_d[sk] / ms_m) ** 2)
                j_obs = math.sqrt((stats_obs["TT_30"] / mt_m) ** 2 + (stats_obs[sk] / ms_m) ** 2)
                p_res[f"joint_TT_{sk}_{ens_name}"] = summarize_dist(j_obs, j_sim)

        # Correlation coefficients rho(S12_TT, S12_XY) in unconstrained ensemble
        p_res["rho_TT_with_unc"] = {
            k: float(np.corrcoef(np.log10(np.maximum(mc_unc["TT_30"], 1e-30)),
                                 np.log10(np.maximum(mc_unc[k], 1e-30)))[0, 1])
            for k in ("EE_scal_32", "EE_loc_3_10", "TE_32", "TQ_32", "TE_62_105")
        }

        results["pipelines"][pname] = p_res
        for sk in ("TT_30", "EE_scal_32", "EE_scal_3_32", "EE_loc_3_10", "TE_32", "TE_62_105", "TQ_32"):
            u = p_res["unconstrained"][sk]["pte_gt_pct"]
            g = p_res["cond_gcr_masked"][sk]["pte_gt_pct"]
            a = p_res["cond_fullsky_alm"][sk]["pte_gt_pct"]
            print(f"  PTE(>obs) {sk:12s}: unc={u:5.2f}%  gcr={g:5.2f}%  alm={a:5.2f}%", flush=True)

        if pname == "pr3_smica_hm":
            smica_ref = (bas, xq, gcr, nl, wt_p, wp_p, t_obs_pix, sT_fullsky_obs, xa, xb, cl_obs, stats_obs, mc_unc, mc_gcr, pipe_cache)
            for k in ("TT_30", "EE_scal_32", "EE_scal_3_32", "EE_loc_3_10", "TE_32", "TE_62_105", "TQ_32"):
                saved_arrays[f"smica_unc_{k}"] = mc_unc[k]
                saved_arrays[f"smica_gcr_{k}"] = mc_gcr[k]
                saved_arrays[f"smica_alm_{k}"] = mc_alm[k]
        else:
            del xq, gcr, pipe_cache, mc_unc, mc_gcr, mc_alm
        del N_md_xq
        gc.collect()

    # ------------------------------------------------------------------
    # PART 2: PR4 NPIPE HFI 100x143 (template-cleaned with 353 + 030,
    #         calibrated for low-ell NPIPE polarization signal loss!)
    # ------------------------------------------------------------------
    if pr4_ready:
        print("\n--- Pipeline: PR4 NPIPE HFI 100x143 (353+030 cleaned + NPIPE E-mode TF calibrated) ---", flush=True)
        # Load official NPIPE R4.00 60%-sky E-mode transfer functions (arXiv:2007.04997 Sec. 4.3 & App. G)
        tf100_path = os.path.join(DATA_DIR, "Bl_TEB_npipe6v20_100GHzx100GHz_only_E_tf_60fsky.fits")
        tf143_path = os.path.join(DATA_DIR, "Bl_TEB_npipe6v20_143GHzx143GHz_only_E_tf_60fsky.fits")
        k100_60 = fc.load_npipe_e_tf(tf100_path, lmax_basis)
        k143_60 = fc.load_npipe_e_tf(tf143_path, lmax_basis)
        tf_meta_path = os.path.join(DATA_DIR, "npipe_tf_metadata.json")
        tf_meta = json.load(open(tf_meta_path)) if os.path.exists(tf_meta_path) else None
        results.setdefault("pr4_tf_sensitivity", {})

        m_lol = masks16["lollipop_pr4"]
        m_lol_t = masks16["lollipop_pr4_x_common_int"]
        # Run on BOTH common (fsky_p=0.636) and lollipop_pr4 (fsky_p=0.414)
        for mtag, mt_use, mp_use, fit_key in [
            ("pr4_100x143_common", masks16["common_int"], masks16["common_pol"], "common"),
            ("pr4_100x143_lollipop", m_lol_t, m_lol, "lollipop"),
        ]:
            al100 = pr4_clean_info["100"][f"alpha_{fit_key}"]
            be100 = pr4_clean_info["100"][f"beta_{fit_key}"]
            al143 = pr4_clean_info["143"][f"alpha_{fit_key}"]
            be143 = pr4_clean_info["143"][f"beta_{fit_key}"]
            # Exact effective CMB E-mode transfer function of cleaned maps:
            # m_nu^{clean} = (m_nu - alpha m_353 - beta m_030)/(1 - alpha - beta) with k_353 = k_030 = 1
            k100_eff = fc.effective_cleaned_e_tf(k100_60, al100, be100)
            k143_eff = fc.effective_cleaned_e_tf(k143_60, al143, be143)
            print(f"  {mtag}: k100_eff[2..6]={np.round(k100_eff[2:7], 4)}, k143_eff[2..6]={np.round(k143_eff[2:7], 4)}", flush=True)

            # Cross-clean with 353_rh1/030_rh1 for 100 and 353_rh2/030_rh2 for 143 to null template noise bias
            q3_1, u3_1 = maps_from_alm(*a353_1, nside, lmax_basis)[1:]
            q3_2, u3_2 = maps_from_alm(*a353_2, nside, lmax_basis)[1:]
            q0_1, u0_1 = maps_from_alm(*a030_1, nside, lmax_basis)[1:]
            q0_2, u0_2 = maps_from_alm(*a030_2, nside, lmax_basis)[1:]
            qc100_x, uc100_x = fc.clean_pr4_qu(q100, u100, q3_1, u3_1, q0_1, u0_1, al100, be100)
            qc143_x, uc143_x = fc.clean_pr4_qu(q143, u143, q3_2, u3_2, q0_2, u0_2, al143, be143)
            s2 = math.sqrt(2.0)
            dqc100, duc100 = fc.clean_pr4_qu(dq100, du100, s2 * dq353, s2 * du353, s2 * dq030, s2 * du030, al100, be100)
            dqc143, duc143 = fc.clean_pr4_qu(dq143, du143, s2 * dq353, s2 * du353, s2 * dq030, s2 * du030, al143, be143)
            pt = np.where(mt_use > 0)[0]
            pp = np.where(mp_use > 0)[0]
            bas4 = cc.build_real_harmonic_basis(nside, lmax_basis, pt, pp, w_t=w_t, w_p=w_p)
            bas4_a = cc.scale_basis_e(bas4, k100_eff)
            bas4_b = cc.scale_basis_e(bas4, k143_eff)

            def nl_full_from_diff(dt, dq, du):
                ht, he, hb = hp.map2alm([dt * mt_use, dq * mp_use, du * mp_use], lmax=lmax_basis, iter=1, pol=True)
                ft, fp = float(mt_use.mean()), float(mp_use.mean())
                def sm(a):
                    o = a.copy()
                    for l in range(4, len(a) - 1): o[l] = 0.25*a[l-1]+0.5*a[l]+0.25*a[l+1]
                    return np.maximum(o, 0.0)
                return {"TT": np.maximum(hp.alm2cl(ht)/ft, 0.0), "EE": sm(hp.alm2cl(he)/fp), "BB": sm(hp.alm2cl(hb)/fp),
                        "var_t_pix": float(np.var(dt[pt])), "var_q_pix": float(np.var(dq[pp])), "var_u_pix": float(np.var(du[pp]))}
            nl100 = nl_full_from_diff(dt100, dqc100, duc100)
            nl143 = nl_full_from_diff(dt143, dqc143, duc143)
            wt100, wp100 = build_anisotropic_weight_map(dt100, dqc100, duc100, nside, 20.0)
            wt143, wp143 = build_anisotropic_weight_map(dt143, dqc143, duc143, nside, 20.0)
            wt100_p = wt100[pt] / wt100[pt].mean(); wp100_p = wp100[pp] / wp100[pp].mean()
            wt143_p = wt143[pt] / wt143[pt].mean(); wp143_p = wp143[pp] / wp143[pp].mean()
            Na_d = add_md_marg(np.concatenate([np.maximum(nl100["var_t_pix"]*wt100_p, 1e-4),
                                               np.maximum(nl100["var_q_pix"]*wp100_p, 1e-6),
                                               np.maximum(nl100["var_u_pix"]*wp100_p, 1e-6)]), pt, nside)
            Nb_d = add_md_marg(np.concatenate([np.maximum(nl143["var_t_pix"]*wt143_p, 1e-4),
                                               np.maximum(nl143["var_q_pix"]*wp143_p, 1e-6),
                                               np.maximum(nl143["var_u_pix"]*wp143_p, 1e-6)]), pt, nside)
            # Primary PR4 estimator: exact dual-basis response-calibrated xQML (unbiased for sky C_l^{TT,EE,BB,TE})
            xq4 = cc.XQML(bas4_a, cl_fid_est, Na_d, N_b=Nb_d, lmax_est=lmax_est,
                          spectra=("TT", "EE", "BB", "TE"), basis_b=bas4_b)

            xa4 = build_obs_vec(t100, qc100_x, uc100_x, pt, pp)
            xb4 = build_obs_vec(t143, qc143_x, uc143_x, pt, pp)
            cl_obs4 = xq4.estimate(xa4, xb4)
            sm_full_p = os.path.join(MAPS_DIR, "pr3_smica_full.npz")
            if os.path.exists(sm_full_p):
                at_sf, ae_sf, ab_sf = load_alm_truncated(sm_full_p, lmax_basis, w_t, w_p)
                t_sf, _, _ = maps_from_alm(at_sf, ae_sf, ab_sf, nside, lmax_basis)
                xa4_st = build_obs_vec(t_sf, qc100_x, uc100_x, pt, pp)
                xb4_st = build_obs_vec(t_sf, qc143_x, uc143_x, pt, pp)
                cl_obs4_st = xq4.estimate(xa4_st, xb4_st)
                inv_wt = np.where(w_t >= 1e-4, 1.0 / np.maximum(w_t, 1e-4), 0.0)
                at_c = hp.almxfl(at_sf, inv_wt)
                t_obs_p4 = t_sf[pt]
            else:
                at_avg = 0.5 * (load_alm_truncated(os.path.join(MAPS_DIR, "pr3_smica_hm1.npz"), lmax_basis, w_t, w_p)[0] +
                                load_alm_truncated(os.path.join(MAPS_DIR, "pr3_smica_hm2.npz"), lmax_basis, w_t, w_p)[0])
                t_sf = hp.alm2map(at_avg, nside, lmax_basis)
                xa4_st = build_obs_vec(t_sf, qc100_x, uc100_x, pt, pp)
                xb4_st = build_obs_vec(t_sf, qc143_x, uc143_x, pt, pp)
                cl_obs4_st = xq4.estimate(xa4_st, xb4_st)
                inv_wt = np.where(w_t >= 1e-4, 1.0 / np.maximum(w_t, 1e-4), 0.0)
                at_c = hp.almxfl(at_avg, inv_wt)
                t_obs_p4 = t_sf[pt]
            sT_4 = cc.alm_to_real_vec(at_c, lmax_basis)
            vecs_4 = np.column_stack(hp.pix2vec(nside, pt)); M01_4 = np.column_stack([np.ones(len(pt)), vecs_4])
            (at_s1, ae_s1, ab_s1), (at_s2, ae_s2, ab_s2) = load_pair("pr3_smica_hm1", "pr3_smica_hm2")
            dt_sm, dq_sm, du_sm = maps_from_alm(0.5*(at_s1-at_s2), 0.5*(ae_s1-ae_s2), 0.5*(ab_s1-ab_s2), nside, lmax_basis)
            var_t_sm = float(np.var(dt_sm[pt]))
            wt_sm_full, _ = build_anisotropic_weight_map(dt_sm, dq_sm, du_sm, nside, 20.0)
            wt_sm_p = wt_sm_full[pt] / np.mean(wt_sm_full[pt])
            print(f"  {mtag}: measured SMICA full T noise var = {var_t_sm:.4f} uK^2 (for GCR4)", flush=True)
            gcr4 = gt.HarmonicGCR(bas4, cl_th, np.diag(np.maximum(var_t_sm * wt_sm_p, 1e-4)) + 1e5 * (M01_4 @ M01_4.T))

            nl100_mc = dict(nl100); nl100_mc["TT"] = np.zeros_like(nl100["TT"]); nl100_mc["var_t_pix"] = var_t_sm
            nl143_mc = dict(nl143); nl143_mc["TT"] = np.zeros_like(nl143["TT"]); nl143_mc["var_t_pix"] = var_t_sm
            pr4_cache = {}
            mc_u4, diag_u4 = run_xq_mc_suite(
                xq4, bas4, gcr4, cl_th, nl100_mc, wt100_p, wp100_p, w_t, w_p,
                t_obs_p4, sT_4, nsim_sens, mats, "colored_aniso", "unconstrained",
                seed=4004, n_l_dict_b=nl143_mc, wt_pix_b=wt143_p, wp_pix_b=wp143_p,
                cache=pr4_cache, basis_a=bas4_a, basis_b=bas4_b)
            mc_g4, diag_g4 = run_xq_mc_suite(
                xq4, bas4, gcr4, cl_th, nl100_mc, wt100_p, wp100_p, w_t, w_p,
                t_obs_p4, sT_4, nsim_sens, mats, "colored_aniso", "cond_gcr_masked",
                seed=4005, n_l_dict_b=nl143_mc, wt_pix_b=wt143_p, wp_pix_b=wp143_p,
                cache=pr4_cache, basis_a=bas4_a, basis_b=bas4_b)
            obs_s4 = compute_all_stats_from_cl(cl_obs4_st["TT"], cl_obs4_st["EE"], cl_obs4_st["TE"], mats)
            obs_s4_native = compute_all_stats_from_cl(cl_obs4["TT"], cl_obs4["EE"], cl_obs4["TE"], mats)
            # Cross-pipeline T check: Commander_T and NILC_T crossed with PR4 100x143 cleaned Q,U!
            cross_T_obs = {}
            for tc_nm in ("comm", "nilc"):
                tp = os.path.join(MAPS_DIR, f"pr3_{tc_nm}_full.npz")
                if os.path.exists(tp):
                    at_x, _, _ = load_alm_truncated(tp, lmax_basis, w_t, w_p)
                    t_x = hp.alm2map(at_x, nside, lmax_basis)
                    cl_x = xq4.estimate(build_obs_vec(t_x, qc100_x, uc100_x, pt, pp),
                                        build_obs_vec(t_x, qc143_x, uc143_x, pt, pp))
                    sx = compute_all_stats_from_cl(cl_x["TT"], cl_x["EE"], cl_x["TE"], mats)
                    cross_T_obs[tc_nm] = {k: float(sx[k]) for k in ("TT_30", "TE_32", "TE_62_105", "TQ_32")}
            results["pipelines"][mtag] = {
                "fsky_t": float(mt_use.mean()), "fsky_p": float(mp_use.mean()),
                "tf_method": "dual_basis_xqml_60fsky_cleaned",
                "k_tf_raw_100": k100_60[:lmax_est + 1].tolist(),
                "k_tf_raw_143": k143_60[:lmax_est + 1].tolist(),
                "k_tf_eff_100": k100_eff[:lmax_est + 1].tolist(),
                "k_tf_eff_143": k143_eff[:lmax_est + 1].tolist(),
                "noise_cl_100": {k: nl100[k][:lmax_est+1].tolist() for k in ("TT","EE","BB")},
                "noise_cl_143": {k: nl143[k][:lmax_est+1].tolist() for k in ("TT","EE","BB")},
                "cl_obs_smicaT": {sp: cl_obs4_st[sp].tolist() for sp in ("TT","EE","BB","TE")},
                "cl_obs_native": {sp: cl_obs4[sp].tolist() for sp in ("TT","EE","BB","TE")},
                "cl_unc_mean": {sp: diag_u4[sp]["mean"] for sp in ("TT","EE","TE","BB")},
                "cl_unc_std":  {sp: diag_u4[sp]["std"]  for sp in ("TT","EE","TE","BB")},
                "cl_gcr_mean": {sp: diag_g4[sp]["mean"] for sp in ("TT","EE","TE","BB")},
                "cl_gcr_std":  {sp: diag_g4[sp]["std"]  for sp in ("TT","EE","TE","BB")},
                "cross_T_check": cross_T_obs,
                "unconstrained": {k: summarize_dist(obs_s4[k], mc_u4[k]) for k in mats},
                "cond_gcr_masked": {k: summarize_dist(obs_s4[k], mc_g4[k]) for k in mats},
                "obs_native_TE_32": float(obs_s4_native["TE_32"]),
            }
            print(f"  {mtag}: fsky_p={mp_use.mean():.3f} (TF-calibrated dual-basis xQML)", flush=True)
            print(f"    Data C_l^EE (l=2..10): {[float(f'{x:.2e}') for x in cl_obs4_st['EE'][2:11]]}", flush=True)
            print(f"    MC std C_EE (l=2..10): {[float(f'{x:.2e}') for x in diag_g4['EE']['std'][2:11]]}", flush=True)
            print(f"    Data C_l^TE (l=2..10): {[float(f'{x:+.2e}') for x in cl_obs4_st['TE'][2:11]]}", flush=True)
            for sk in ("TT_30", "EE_scal_32", "EE_scal_3_32", "EE_loc_3_10", "TE_32", "TE_62_105", "TQ_32"):
                p = results["pipelines"][mtag]
                print(f"    PTE(>obs) {sk:12s}: unc={p['unconstrained'][sk]['pte_gt_pct']:5.2f}%  gcr={p['cond_gcr_masked'][sk]['pte_gt_pct']:5.2f}%", flush=True)

            # ---- NPIPE transfer-function sensitivity suite on this mask ----
            tf_sens = {}
            tf_stat_keys = ("EE_scal_32", "EE_scal_3_32", "EE_loc_3_10", "TE_32", "TE_62_105", "TQ_32")
            tf_mats = {k: mats[k] for k in tf_stat_keys}
            tf_sens["dual_xqml_60fsky_cleaned"] = {
                "unconstrained": {k: results["pipelines"][mtag]["unconstrained"][k] for k in tf_stat_keys},
                "cond_gcr_masked": {k: results["pipelines"][mtag]["cond_gcr_masked"][k] for k in tf_stat_keys},
            }
            del xq4, pr4_cache, mc_u4, mc_g4, bas4_a, bas4_b
            gc.collect()

            # Mask-matched 40%-sky dual-basis xQML sensitivity for lollipop (fsky_p=0.414)
            if tf_meta is not None and fit_key == "lollipop":
                r40 = np.asarray(tf_meta["fig11_ratio_40_to_60"][:lmax_basis + 1], dtype=np.float64)
                k100_40 = fc.effective_cleaned_e_tf(k100_60 * r40, al100, be100)
                k143_40 = fc.effective_cleaned_e_tf(k143_60 * r40, al143, be143)
                b4a_40 = cc.scale_basis_e(bas4, k100_40)
                b4b_40 = cc.scale_basis_e(bas4, k143_40)
                xq4_40 = cc.XQML(b4a_40, cl_fid_est, Na_d, N_b=Nb_d, lmax_est=lmax_est,
                                 spectra=("TT", "EE", "BB", "TE"), basis_b=b4b_40)
                cl4_40 = xq4_40.estimate(xa4_st, xb4_st)
                obs4_40 = compute_all_stats_from_cl(cl4_40["TT"], cl4_40["EE"], cl4_40["TE"], tf_mats)
                c40 = {}
                mu40, _ = run_xq_mc_suite(xq4_40, bas4, gcr4, cl_th, nl100_mc, wt100_p, wp100_p, w_t, w_p,
                                          t_obs_p4, sT_4, nsim_sens, tf_mats, "colored_aniso", "unconstrained",
                                          seed=4104, n_l_dict_b=nl143_mc, wt_pix_b=wt143_p, wp_pix_b=wp143_p,
                                          cache=c40, basis_a=b4a_40, basis_b=b4b_40)
                mg40, _ = run_xq_mc_suite(xq4_40, bas4, gcr4, cl_th, nl100_mc, wt100_p, wp100_p, w_t, w_p,
                                          t_obs_p4, sT_4, nsim_sens, tf_mats, "colored_aniso", "cond_gcr_masked",
                                          seed=4105, n_l_dict_b=nl143_mc, wt_pix_b=wt143_p, wp_pix_b=wp143_p,
                                          cache=c40, basis_a=b4a_40, basis_b=b4b_40)
                tf_sens["dual_xqml_40fsky_cleaned"] = {
                    "cl_obs_EE_2_10": cl4_40["EE"][2:11].tolist(),
                    "cl_obs_TE_2_10": cl4_40["TE"][2:11].tolist(),
                    "unconstrained": {k: summarize_dist(obs4_40[k], mu40[k]) for k in tf_stat_keys},
                    "cond_gcr_masked": {k: summarize_dist(obs4_40[k], mg40[k]) for k in tf_stat_keys},
                }
                print(f"    [TF-sens] dual_xqml_40fsky_cleaned GCR:",
                      {k: round(tf_sens["dual_xqml_40fsky_cleaned"]["cond_gcr_masked"][k]["pte_gt_pct"], 2) for k in tf_stat_keys}, flush=True)
                del xq4_40, c40, mu40, mg40, b4a_40, b4b_40
                gc.collect()

            # Shared uncalibrated xQML for fast post-deconv, forward-filtered raw Cl, anisotropic f_{lm}, +/-1sig, l<=10, and no-TF baseline
            xq4_raw = cc.XQML(bas4, cl_fid_est, Na_d, N_b=Nb_d, lmax_est=lmax_est, spectra=("TT", "EE", "BB", "TE"))
            cl_obs_raw = xq4_raw.estimate(xa4_st, xb4_st)
            raw_cache = {}
            mo4 = bas4["mode_offsets"]; m4 = bas4["n_modes"]

            def ell_to_mvec(k_arr):
                v = np.ones(m4, dtype=np.float64)
                for l in range(2, lmax_basis + 1):
                    a0, b0 = mo4[l]
                    v[a0:b0] = k_arr[l]
                return v

            def run_raw_tf_variant(vname, va_m, vb_m, dec_ee=None, dec_te=None, seed_off=0):
                mu_v, _ = run_xq_mc_suite(xq4_raw, bas4, gcr4, cl_th, nl100_mc, wt100_p, wp100_p, w_t, w_p,
                                          t_obs_p4, sT_4, nsim_sens, tf_mats, "colored_aniso", "unconstrained",
                                          seed=4200 + seed_off, n_l_dict_b=nl143_mc, wt_pix_b=wt143_p, wp_pix_b=wp143_p,
                                          cache=raw_cache, e_scale_a=va_m, e_scale_b=vb_m,
                                          post_deconv_ee=dec_ee, post_deconv_te=dec_te)
                mg_v, _ = run_xq_mc_suite(xq4_raw, bas4, gcr4, cl_th, nl100_mc, wt100_p, wp100_p, w_t, w_p,
                                          t_obs_p4, sT_4, nsim_sens, tf_mats, "colored_aniso", "cond_gcr_masked",
                                          seed=4300 + seed_off, n_l_dict_b=nl143_mc, wt_pix_b=wt143_p, wp_pix_b=wp143_p,
                                          cache=raw_cache, e_scale_a=va_m, e_scale_b=vb_m,
                                          post_deconv_ee=dec_ee, post_deconv_te=dec_te)
                cee_o = cl_obs_raw["EE"] if dec_ee is None else (cl_obs_raw["EE"] / dec_ee)
                cte_o = cl_obs_raw["TE"] if dec_te is None else (cl_obs_raw["TE"] / dec_te)
                obs_v = compute_all_stats_from_cl(cl_obs_raw["TT"], cee_o, cte_o, tf_mats)
                tf_sens[vname] = {
                    "unconstrained": {k: summarize_dist(obs_v[k], mu_v[k]) for k in tf_stat_keys},
                    "cond_gcr_masked": {k: summarize_dist(obs_v[k], mg_v[k]) for k in tf_stat_keys},
                }
                print(f"    [TF-sens] {vname:30s} GCR:",
                      {k: round(tf_sens[vname]["cond_gcr_masked"][k]["pte_gt_pct"], 2) for k in tf_stat_keys}, flush=True)

            def make_deconv_vecs(ka_e, kb_e):
                fee = np.ones(lmax_est + 1); fee[2:] = ka_e[2:lmax_est + 1] * kb_e[2:lmax_est + 1]
                fte = np.ones(lmax_est + 1); fte[2:] = 0.5 * (ka_e[2:lmax_est + 1] + kb_e[2:lmax_est + 1])
                return fee, fte

            fee_eff, fte_eff = make_deconv_vecs(k100_eff, k143_eff)
            va_eff, vb_eff = ell_to_mvec(k100_eff), ell_to_mvec(k143_eff)
            run_raw_tf_variant("post_deconv_60fsky_cleaned", va_eff, vb_eff, fee_eff, fte_eff, seed_off=1)
            run_raw_tf_variant("fwd_filt_raw_cl_60fsky_cleaned", va_eff, vb_eff, None, None, seed_off=2)

            fee_rawk, fte_rawk = make_deconv_vecs(k100_60, k143_60)
            run_raw_tf_variant("post_deconv_raw_k_no_353_030", ell_to_mvec(k100_60), ell_to_mvec(k143_60), fee_rawk, fte_rawk, seed_off=3)

            k100_l10 = k100_eff.copy(); k100_l10[11:] = 1.0
            k143_l10 = k143_eff.copy(); k143_l10[11:] = 1.0
            fee_l10, fte_l10 = make_deconv_vecs(k100_l10, k143_l10)
            run_raw_tf_variant("post_deconv_lmax10", ell_to_mvec(k100_l10), ell_to_mvec(k143_l10), fee_l10, fte_l10, seed_off=4)

            if tf_meta is not None:
                s100 = np.asarray(tf_meta["table_g1_sigma_100"][:lmax_basis + 1], dtype=np.float64)
                s143 = np.asarray(tf_meta["table_g1_sigma_143"][:lmax_basis + 1], dtype=np.float64)
                k100_hi = fc.effective_cleaned_e_tf(k100_60 + s100, al100, be100)
                k143_hi = fc.effective_cleaned_e_tf(k143_60 + s143, al143, be143)
                k100_lo = fc.effective_cleaned_e_tf(k100_60 - s100, al100, be100)
                k143_lo = fc.effective_cleaned_e_tf(k143_60 - s143, al143, be143)
                fee_hi, fte_hi = make_deconv_vecs(k100_hi, k143_hi)
                fee_lo, fte_lo = make_deconv_vecs(k100_lo, k143_lo)
                run_raw_tf_variant("post_deconv_plus1sig", ell_to_mvec(k100_hi), ell_to_mvec(k143_hi), fee_hi, fte_hi, seed_off=5)
                run_raw_tf_variant("post_deconv_minus1sig", ell_to_mvec(k100_lo), ell_to_mvec(k143_lo), fee_lo, fte_lo, seed_off=6)

                if fit_key == "lollipop":
                    r40 = np.asarray(tf_meta["fig11_ratio_40_to_60"][:lmax_basis + 1], dtype=np.float64)
                    k100_40 = fc.effective_cleaned_e_tf(k100_60 * r40, al100, be100)
                    k143_40 = fc.effective_cleaned_e_tf(k143_60 * r40, al143, be143)
                    fee_40, fte_40 = make_deconv_vecs(k100_40, k143_40)
                    run_raw_tf_variant("post_deconv_40fsky_cleaned", ell_to_mvec(k100_40), ell_to_mvec(k143_40), fee_40, fte_40, seed_off=7)
                    run_raw_tf_variant("fwd_filt_raw_cl_40fsky_cleaned", ell_to_mvec(k100_40), ell_to_mvec(k143_40), None, None, seed_off=8)

                # Anisotropic f^E_{lm} (l=2..10 from Fig. 15, 60fsky cleaned for l>=11)
                va_an = va_eff.copy(); vb_an = vb_eff.copy()
                a100_d = tf_meta["fig15_aniso_Re_fE_lm_100GHz"]
                a143_d = tf_meta["fig15_aniso_Re_fE_lm_143GHz"]
                for l in range(2, 11):
                    a0, _ = mo4[l]
                    va_an[a0] = (a100_d[str(l)][0] - al100 - be100) / (1.0 - al100 - be100)
                    vb_an[a0] = (a143_d[str(l)][0] - al143 - be143) / (1.0 - al143 - be143)
                    for mm in range(1, l + 1):
                        f1 = (a100_d[str(l)][mm] - al100 - be100) / (1.0 - al100 - be100)
                        f2 = (a143_d[str(l)][mm] - al143 - be143) / (1.0 - al143 - be143)
                        va_an[a0 + 2 * mm - 1] = f1; va_an[a0 + 2 * mm] = f1
                        vb_an[a0 + 2 * mm - 1] = f2; vb_an[a0 + 2 * mm] = f2
                # Calibrate mask-specific isotropic effective T_EE and T_TE of anisotropic f^E_{lm} via noiseless paired sims
                _, d_an_nl = run_xq_mc_suite(xq4_raw, bas4, gcr4, cl_th, nl100_mc, wt100_p, wp100_p, w_t, w_p,
                                             t_obs_p4, sT_4, 3000, tf_mats, "none", "unconstrained",
                                             seed=4400, n_l_dict_b=nl143_mc, wt_pix_b=wt143_p, wp_pix_b=wp143_p,
                                             cache=raw_cache, e_scale_a=va_an, e_scale_b=vb_an)
                _, d_un_nl = run_xq_mc_suite(xq4_raw, bas4, gcr4, cl_th, nl100_mc, wt100_p, wp100_p, w_t, w_p,
                                             t_obs_p4, sT_4, 3000, tf_mats, "none", "unconstrained",
                                             seed=4400, n_l_dict_b=nl143_mc, wt_pix_b=wt143_p, wp_pix_b=wp143_p,
                                             cache=raw_cache)
                tee_an = np.ones(lmax_est + 1); tte_an = np.ones(lmax_est + 1)
                tee_an[2:] = np.asarray(d_an_nl["EE"]["mean"])[2:] / np.asarray(d_un_nl["EE"]["mean"])[2:]
                tte_an[2:] = np.asarray(d_an_nl["TE"]["mean"])[2:] / np.asarray(d_un_nl["TE"]["mean"])[2:]
                run_raw_tf_variant("aniso_flm_deconv", va_an, vb_an, tee_an, tte_an, seed_off=9)
                run_raw_tf_variant("aniso_flm_fwd_filt", va_an, vb_an, None, None, seed_off=10)
                tf_sens["aniso_flm_eff_T_EE_2_10"] = tee_an[2:11].tolist()
                tf_sens["aniso_flm_eff_T_TE_2_10"] = tte_an[2:11].tolist()

            # Uncalibrated baseline (k_l = 1) retained for direct before/after comparison
            run_raw_tf_variant("uncalibrated_no_tf", None, None, None, None, seed_off=11)
            results["pr4_tf_sensitivity"][mtag] = tf_sens

            del bas4, xq4_raw, gcr4, raw_cache, Na_d, Nb_d
            gc.collect()

    # ------------------------------------------------------------------
    # PART 3: SMICA sensitivity sweeps (masks, noise models, CV ideal, tau)
    # ------------------------------------------------------------------
    if smica_ref is not None:
        bas, xq, gcr, nl, wt_p, wp_p, t_obs_pix, sT_fullsky_obs, xa, xb, cl_obs, stats_obs, mc_unc, mc_gcr, smica_cache = smica_ref

        print("\n--- Noise model sweep on PR3 SMICA HM (colored_aniso vs white_aniso vs CV ideal) ---", flush=True)
        for nm in ("none", "white_aniso"):
            mu, _ = run_xq_mc_suite(xq, bas, gcr, cl_th, nl, wt_p, wp_p, w_t, w_p,
                                    t_obs_pix, sT_fullsky_obs, nsim_sens, mats, noise_model=nm, cond_mode="unconstrained", seed=5001, cache=smica_cache)
            mg, _ = run_xq_mc_suite(xq, bas, gcr, cl_th, nl, wt_p, wp_p, w_t, w_p,
                                    t_obs_pix, sT_fullsky_obs, nsim_sens, mats, noise_model=nm, cond_mode="cond_gcr_masked", seed=5002, cache=smica_cache)
            results["noise_sweep"][nm] = {
                "unconstrained":   {k: summarize_dist(stats_obs[k], mu[k]) for k in mats},
                "cond_gcr_masked": {k: summarize_dist(stats_obs[k], mg[k]) for k in mats},
            }
            print(f"  noise={nm}: unc/gcr PTEs:",
                  {sk: (round(results["noise_sweep"][nm]["unconstrained"][sk]["pte_gt_pct"], 2),
                        round(results["noise_sweep"][nm]["cond_gcr_masked"][sk]["pte_gt_pct"], 2))
                   for sk in ("TT_30", "EE_scal_32", "EE_loc_3_10", "TE_32", "TE_62_105", "TQ_32")}, flush=True)

        # Save CV ideal arrays for fluke-hypothesis power comparison (matching Banday et al. 2508.16451!)
        print("\n--- LiteBIRD/CV-limited fluke-hypothesis separation (noiseless, Nside=16) ---", flush=True)
        # Use common_int / common_pol (no hm missing pixels) for clean CV comparison
        m_cv_t = masks16["common_int"]; m_cv_p = masks16["common_pol"]
        pt_cv, pp_cv = np.where(m_cv_t > 0)[0], np.where(m_cv_p > 0)[0]
        bas_cv = cc.build_real_harmonic_basis(nside, lmax_basis, pt_cv, pp_cv, w_t=w_t, w_p=w_p)
        N_cv = add_md_marg(np.concatenate([np.full(len(pt_cv), 1e-2), np.full(2*len(pp_cv), 1e-5)]), pt_cv, nside)
        xq_cv = cc.XQML(bas_cv, cl_fid_est, N_cv, lmax_est=lmax_est, spectra=("TT","EE","BB","TE"))
        vecs_cv = np.column_stack(hp.pix2vec(nside, pt_cv)); M01_cv = np.column_stack([np.ones(len(pt_cv)), vecs_cv])
        gcr_cv = gt.HarmonicGCR(bas_cv, cl_th, np.diag(np.full(len(pt_cv), 1e-2)) + 1e5 * (M01_cv @ M01_cv.T))
        at_sm1, _, _ = load_alm_truncated(os.path.join(MAPS_DIR, "pr3_smica_hm1.npz"), lmax_basis, w_t, w_p)
        at_sm2, _, _ = load_alm_truncated(os.path.join(MAPS_DIR, "pr3_smica_hm2.npz"), lmax_basis, w_t, w_p)
        t_sm_cv = hp.alm2map(0.5*(at_sm1+at_sm2), nside, lmax_basis)[pt_cv]
        cv_cache = {}
        mu_cv, _ = run_xq_mc_suite(xq_cv, bas_cv, gcr_cv, cl_th, nl, np.ones(len(pt_cv)), np.ones(len(pp_cv)), w_t, w_p,
                                   t_sm_cv, sT_fullsky_obs, nsim_sens, mats, noise_model="none", cond_mode="unconstrained", seed=6001, cache=cv_cache)
        mg_cv, _ = run_xq_mc_suite(xq_cv, bas_cv, gcr_cv, cl_th, nl, np.ones(len(pt_cv)), np.ones(len(pp_cv)), w_t, w_p,
                                   t_sm_cv, sT_fullsky_obs, nsim_sens, mats, noise_model="none", cond_mode="cond_gcr_masked", seed=6002, cache=cv_cache)
        results["cv_ideal_common"] = {}
        for sk in ("TT_30", "EE_scal_32", "EE_loc_3_10", "TE_32", "TE_62_105", "TQ_32", "TQ_68_126"):
            q99_c = float(np.percentile(mg_cv[sk], 99.0))
            fluke_rej_99 = 100.0 * float(np.mean(mu_cv[sk] > q99_c))
            # Also for Planck SMICA noisy!
            q99_p = float(np.percentile(mc_gcr[sk], 99.0))
            fluke_rej_planck = 100.0 * float(np.mean(mc_unc[sk] > q99_p))
            results["cv_ideal_common"][sk] = {
                "unc_log10_med": float(np.median(np.log10(np.maximum(mu_cv[sk], 1e-30)))),
                "cond_log10_med": float(np.median(np.log10(np.maximum(mg_cv[sk], 1e-30)))),
                "cv_99pct_reject_fluke_pct": fluke_rej_99,
                "planck_99pct_reject_fluke_pct": fluke_rej_planck,
            }
            print(f"  {sk:12s}: CV unc_log10_med={results['cv_ideal_common'][sk]['unc_log10_med']:+.3f} "
                  f"cond={results['cv_ideal_common'][sk]['cond_log10_med']:+.3f}  "
                  f"99%-fluke-rej: CV={fluke_rej_99:5.1f}%  Planck_SMICA={fluke_rej_planck:5.1f}%", flush=True)
        del bas_cv, N_cv, xq_cv, gcr_cv, cv_cache, mu_cv, mg_cv
        gc.collect()

        print("\n--- Sky-coverage sweep on PR3 SMICA HM ---", flush=True)
        (ata, aea, aba), (atb, aeb, abb) = load_pair("pr3_smica_hm1", "pr3_smica_hm2")
        ta, qa, ua = maps_from_alm(ata, aea, aba, nside, lmax_basis)
        tb, qb, ub = maps_from_alm(atb, aeb, abb, nside, lmax_basis)
        for mname in ("hm_common", "common_gal20", "common_gal30", "lollipop_pr4"):
            if mname == "hm_common":
                continue  # already baseline
            elif mname == "common_gal20":
                mt_m = (masks16["hm_common_int"] & masks16["gal20"]).astype(np.uint8)
                mp_m = (masks16["hm_common_pol"] & masks16["gal20"]).astype(np.uint8)
            elif mname == "common_gal30":
                mt_m = (masks16["hm_common_int"] & masks16["gal30"]).astype(np.uint8)
                mp_m = (masks16["hm_common_pol"] & masks16["gal30"]).astype(np.uint8)
            elif mname == "lollipop_pr4":
                mt_m = (masks16["hm_common_int"] & masks16["lollipop_pr4"]).astype(np.uint8)
                mp_m = (masks16["hm_common_pol"] & masks16["lollipop_pr4"]).astype(np.uint8)
            pt_m, pp_m = np.where(mt_m > 0)[0], np.where(mp_m > 0)[0]
            bas_m = cc.build_real_harmonic_basis(nside, lmax_basis, pt_m, pp_m, w_t=w_t, w_p=w_p)
            nl_m = estimate_noise_cl_from_halfdiff(0.5*(ata-atb), 0.5*(aea-aeb), 0.5*(aba-abb), mt_m, mp_m, nside, lmax_basis)
            wt_m, wp_m = build_anisotropic_weight_map(nl_m["t_map"], nl_m["q_map"], nl_m["u_map"], nside, 20.0)
            wt_mp = wt_m[pt_m]/wt_m[pt_m].mean(); wp_mp = wp_m[pp_m]/wp_m[pp_m].mean()
            Nm = add_md_marg(np.concatenate([np.maximum(nl_m["var_t_pix"]*wt_mp, 1e-4),
                                             np.maximum(nl_m["var_q_pix"]*wp_mp, 1e-6),
                                             np.maximum(nl_m["var_u_pix"]*wp_mp, 1e-6)]), pt_m, nside)
            xq_m = cc.XQML(bas_m, cl_fid_est, Nm, lmax_est=lmax_est, spectra=("TT","EE","BB","TE"))
            cl_om = xq_m.estimate(build_obs_vec(ta, qa, ua, pt_m, pp_m), build_obs_vec(tb, qb, ub, pt_m, pp_m))
            st_om = compute_all_stats_from_cl(cl_om["TT"], cl_om["EE"], cl_om["TE"], mats)
            t_op = 0.5*(ta+tb)[pt_m]
            vecs_m = np.column_stack(hp.pix2vec(nside, pt_m)); M01_m = np.column_stack([np.ones(len(pt_m)), vecs_m])
            gcr_m = gt.HarmonicGCR(bas_m, cl_th, np.diag(np.maximum(0.5*nl_m["var_t_pix"]*wt_mp, 1e-4)) + 1e5 * (M01_m @ M01_m.T))
            mc_cache = {}
            mu_m, _ = run_xq_mc_suite(xq_m, bas_m, gcr_m, cl_th, nl_m, wt_mp, wp_mp, w_t, w_p,
                                      t_op, sT_fullsky_obs, nsim_sens, mats, "colored_aniso", "unconstrained", seed=7001, cache=mc_cache)
            mg_m, _ = run_xq_mc_suite(xq_m, bas_m, gcr_m, cl_th, nl_m, wt_mp, wp_mp, w_t, w_p,
                                      t_op, sT_fullsky_obs, nsim_sens, mats, "colored_aniso", "cond_gcr_masked", seed=7002, cache=mc_cache)
            results["masks_sweep"][mname] = {
                "fsky_t": float(mt_m.mean()), "fsky_p": float(mp_m.mean()),
                "unconstrained":   {k: summarize_dist(st_om[k], mu_m[k]) for k in mats},
                "cond_gcr_masked": {k: summarize_dist(st_om[k], mg_m[k]) for k in mats},
            }
            print(f"  mask={mname} (fsky_p={mp_m.mean():.3f}):",
                  {sk: (round(results["masks_sweep"][mname]["unconstrained"][sk]["pte_gt_pct"], 2),
                        round(results["masks_sweep"][mname]["cond_gcr_masked"][sk]["pte_gt_pct"], 2))
                   for sk in ("EE_scal_32", "EE_loc_3_10", "TE_32", "TQ_32")}, flush=True)
            del bas_m, Nm, xq_m, gcr_m, mc_cache, mu_m, mg_m
            gc.collect()

        print("\n--- Optical depth tau sensitivity sweep on PR3 SMICA HM ---", flush=True)
        for tau_v in (0.045, 0.050, 0.0544, 0.058, 0.062):
            cl_t = tau_scaled_theory(cl_th, tau_v, 0.0544, lmax=lmax_basis)
            vecs_t = np.column_stack(hp.pix2vec(nside, pix_t)); M01_t = np.column_stack([np.ones(len(pix_t)), vecs_t])
            gcr_t = gt.HarmonicGCR(bas, cl_t, np.diag(np.maximum(0.5 * nl["var_t_pix"] * wt_p, 1e-4)) + 1e5 * (M01_t @ M01_t.T))
            mu_t, _ = run_xq_mc_suite(xq, bas, gcr_t, cl_t, nl, wt_p, wp_p, w_t, w_p,
                                      t_obs_pix, sT_fullsky_obs, 6000, mats, "colored_aniso", "unconstrained", seed=8001, cache=smica_cache)
            mg_t, _ = run_xq_mc_suite(xq, bas, gcr_t, cl_t, nl, wt_p, wp_p, w_t, w_p,
                                      t_obs_pix, sT_fullsky_obs, 6000, mats, "colored_aniso", "cond_gcr_masked", seed=8002, cache=smica_cache)
            results["tau_sweep"][f"{tau_v:.4f}"] = {
                "unconstrained":   {k: summarize_dist(stats_obs[k], mu_t[k]) for k in ("EE_scal_32", "EE_loc_3_10", "TE_32", "TQ_32")},
                "cond_gcr_masked": {k: summarize_dist(stats_obs[k], mg_t[k]) for k in ("EE_scal_32", "EE_loc_3_10", "TE_32", "TQ_32")},
            }
            print(f"  tau={tau_v:.4f}:",
                  {sk: (round(results["tau_sweep"][f"{tau_v:.4f}"]["unconstrained"][sk]["pte_gt_pct"], 2),
                        round(results["tau_sweep"][f"{tau_v:.4f}"]["cond_gcr_masked"][sk]["pte_gt_pct"], 2))
                   for sk in ("EE_scal_32", "EE_loc_3_10", "TE_32", "TQ_32")}, flush=True)

        # ------------------------------------------------------------------
        # PART 4: Convergence tables (+ one step beyond!)
        # ------------------------------------------------------------------
        print("\n--- Convergence 1: MC count convergence (PR3 SMICA HM baseline) ---", flush=True)
        mc_conv = {}
        for nmc in (1000, 5000, 20000, nsim_main):
            if nmc > nsim_main:
                continue
            mc_conv[str(nmc)] = {
                "unconstrained":   {k: summarize_dist(stats_obs[k], mc_unc[k][:nmc]) for k in ("TT_30", "EE_scal_32", "EE_scal_3_32", "EE_loc_3_10", "TE_32", "TQ_32")},
                "cond_gcr_masked": {k: summarize_dist(stats_obs[k], mc_gcr[k][:nmc]) for k in ("TT_30", "EE_scal_32", "EE_scal_3_32", "EE_loc_3_10", "TE_32", "TQ_32")},
            }
        results["convergence"]["mc_count"] = mc_conv
        del smica_ref, bas, xq, gcr, smica_cache, mc_unc, mc_gcr
        gc.collect()

        print("\n--- Convergence 2: Nside=8 vs 16 (xQML) and Nside=16 vs 32 vs 64 (MASTER) ---", flush=True)
        # 2a. Nside=8 xQML (lmax_est=20)
        m8 = np.load(os.path.join(DATA_DIR, "masks_ns8.npz"))
        mt8, mp8 = m8["hm_common_int"], m8["hm_common_pol"]
        pt8, pp8 = np.where(mt8 > 0)[0], np.where(mp8 > 0)[0]
        w8 = cc.cosine_window(23)
        bas8 = cc.build_real_harmonic_basis(8, 23, pt8, pp8, w_t=w8, w_p=w8)
        (a8t1, a8e1, a8b1), (a8t2, a8e2, a8b2) = load_pair("pr3_smica_hm1", "pr3_smica_hm2", w8, w8, 8, 23)
        t8a, q8a, u8a = maps_from_alm(a8t1, a8e1, a8b1, 8, 23)
        t8b, q8b, u8b = maps_from_alm(a8t2, a8e2, a8b2, 8, 23)
        nl8 = estimate_noise_cl_from_halfdiff(0.5*(a8t1-a8t2), 0.5*(a8e1-a8e2), 0.5*(a8b1-a8b2), mt8, mp8, 8, 23)
        N8 = add_md_marg(np.concatenate([np.full(len(pt8), max(nl8["var_t_pix"],1e-4)),
                                         np.full(len(pp8), max(nl8["var_q_pix"],1e-6)),
                                         np.full(len(pp8), max(nl8["var_u_pix"],1e-6))]), pt8, 8)
        xq8 = cc.XQML(bas8, {k: cl_fid_est[k][:24] for k in cl_fid_est}, N8, lmax_est=20, spectra=("TT","EE","BB","TE"))
        cl8_obs = xq8.estimate(build_obs_vec(t8a, q8a, u8a, pt8, pp8), build_obs_vec(t8b, q8b, u8b, pt8, pp8))
        mats20 = {k: v for k, v in mats.items() if v[3] <= 20}
        st8 = compute_all_stats_from_cl(cl8_obs["TT"], cl8_obs["EE"], cl8_obs["TE"], mats20)
        results["convergence"]["xqml_ns8"] = {
            "fsky_p": float(mp8.mean()),
            "obs": {k: float(st8[k]) for k in st8},
            "cl_obs_EE_2_10": cl8_obs["EE"][2:11].tolist(),
            "cl_obs_TE_2_10": cl8_obs["TE"][2:11].tolist(),
        }
        print(f"  xQML Nside=8 (fsky_p={mp8.mean():.3f}): EE_scal_20={st8['EE_scal_20']:.3e}, EE_loc_3_10={st8['EE_loc_3_10']:.2f}, TE_20={st8['TE_20']:.4f}", flush=True)

        # 2b. MASTER pseudo-Cl at Nside=16, 32, 64 up to lmax=48 (one step beyond lmax=32!)
        master_res = {}
        for ns_m, fwhm_m, lm_m in [(16, 640.0, 32), (32, 320.0, 48), (64, 160.0, 48)]:
            mk = np.load(os.path.join(DATA_DIR, f"masks_ns{ns_m}.npz"))
            mtm, mpm = mk["hm_common_int"].astype(np.float64), mk["hm_common_pol"].astype(np.float64)
            # Use Gaussian beam for each Nside (matches 2206.05920 / 2508.16451) + cosine check at ns=16
            bl_m = hp.gauss_beam(np.deg2rad(fwhm_m / 60.0), lmax=lm_m)
            pw_t, pw_p = hp.pixwin(ns_m, lmax=lm_m, pol=True)
            # Evaluate MASTER at unweighted alm_dec? No, smooth maps with bl_m, divide out (bl_m*pw)^2 after decoupling!
            MM = cc.build_master_matrices(mtm, mpm, lmax_out=lm_m, lmax_mask=min(2*lm_m, 3*ns_m-1))
            # Regularize / invert on l=2..lm_m
            Minv_tt = np.linalg.inv(MM["M_tt"][2:lm_m+1, 2:lm_m+1])
            Minv_te = np.linalg.inv(MM["M_te"][2:lm_m+1, 2:lm_m+1])
            M_p = np.block([[MM["M_eep"][2:lm_m+1, 2:lm_m+1], MM["M_eem"][2:lm_m+1, 2:lm_m+1]],
                            [MM["M_eem"][2:lm_m+1, 2:lm_m+1], MM["M_eep"][2:lm_m+1, 2:lm_m+1]]])
            Minv_p = np.linalg.inv(M_p)
            (at1, ae1, ab1), (at2, ae2, ab2) = load_pair("pr3_smica_hm1", "pr3_smica_hm2", bl_m*pw_t, bl_m*pw_p, ns_m, lm_m)
            tm1, qm1, um1 = maps_from_alm(at1, ae1, ab1, ns_m, lm_m)
            tm2, qm2, um2 = maps_from_alm(at2, ae2, ab2, ns_m, lm_m)
            ht1, he1, hb1 = hp.map2alm([tm1*mtm, qm1*mpm, um1*mpm], lmax=lm_m, iter=1, pol=True)
            ht2, he2, hb2 = hp.map2alm([tm2*mtm, qm2*mpm, um2*mpm], lmax=lm_m, iter=1, pol=True)
            ctt = np.zeros(lm_m+1); cee = np.zeros(lm_m+1); cte = np.zeros(lm_m+1); cbb = np.zeros(lm_m+1)
            wt_sq = (bl_m[2:]*pw_t[2:])**2; wp_sq = (bl_m[2:]*pw_p[2:])**2; wtp = (bl_m[2:]*pw_t[2:])*(bl_m[2:]*pw_p[2:])
            ctt[2:] = (Minv_tt @ hp.alm2cl(ht1, ht2)[2:]) / np.maximum(wt_sq, 1e-12)
            cte[2:] = (Minv_te @ (0.5*(hp.alm2cl(ht1, he2)+hp.alm2cl(ht2, he1)))[2:]) / np.maximum(wtp, 1e-12)
            eb_v = np.concatenate([hp.alm2cl(he1, he2)[2:], hp.alm2cl(hb1, hb2)[2:]])
            eb_d = Minv_p @ eb_v
            n_l = lm_m - 1
            cee[2:] = eb_d[:n_l] / np.maximum(wp_sq, 1e-12)
            cbb[2:] = eb_d[n_l:] / np.maximum(wp_sq, 1e-12)
            # Compute S12 vs lmax = 10, 15, 20, 32, 40, 48
            lmax_table = {}
            for lm_c in (10, 15, 20, 32, 40, 48):
                if lm_c > lm_m:
                    continue
                lmax_table[str(lm_c)] = {
                    "EE_scal": cc.eval_s12(cee, cc.s12_matrix(2, lm_c, "EE_scalar"), 2, lm_c),
                    "TE": cc.eval_s12(cte, cc.s12_matrix(2, lm_c, "TE"), 2, lm_c),
                    "TT": cc.eval_s12(ctt, cc.s12_matrix(2, min(lm_c, lm_m), "TT"), 2, min(lm_c, lm_m)),
                }
            master_res[f"ns{ns_m}"] = {"fsky_t": float(mtm.mean()), "fsky_p": float(mpm.mean()),
                                       "fwhm_arcmin": fwhm_m, "lmax_table": lmax_table,
                                       "cl_ee": cee.tolist(), "cl_te": cte.tolist(), "cl_tt": ctt.tolist(), "cl_bb": cbb.tolist()}
            top_l = str(lm_m)
            print(f"  MASTER Nside={ns_m} (fwhm={fwhm_m}'): EE_scal(32)={lmax_table['32']['EE_scal']:.3e}, "
                  f"EE_scal({top_l})={lmax_table[top_l]['EE_scal']:.3e}, TE(32)={lmax_table['32']['TE']:.4f}, TE({top_l})={lmax_table[top_l]['TE']:.4f}", flush=True)
        results["convergence"]["master_nside"] = master_res

        # 2c. Window/smoothing convergence at Nside=16 (cosine vs Gauss 640' vs Gauss 440')
        print("\n--- Convergence 3: Window/smoothing sweep at Nside=16 (SMICA HM) ---", flush=True)
        for wname, warr in [
            ("cosine_f", cc.cosine_window(lmax_basis)),
            ("gauss_640", hp.gauss_beam(np.deg2rad(640.0/60.0), lmax=lmax_basis) * hp.pixwin(16, lmax=lmax_basis)),
            ("gauss_440", hp.gauss_beam(np.deg2rad(440.0/60.0), lmax=lmax_basis) * hp.pixwin(16, lmax=lmax_basis)),
        ]:
            bas_w = cc.build_real_harmonic_basis(16, lmax_basis, pix_t, pix_p, w_t=warr, w_p=warr)
            (aw1t, aw1e, aw1b), (aw2t, aw2e, aw2b) = load_pair("pr3_smica_hm1", "pr3_smica_hm2", warr, warr, 16, lmax_basis)
            tw1, qw1, uw1 = maps_from_alm(aw1t, aw1e, aw1b, 16, lmax_basis)
            tw2, qw2, uw2 = maps_from_alm(aw2t, aw2e, aw2b, 16, lmax_basis)
            nl_w = estimate_noise_cl_from_halfdiff(0.5*(aw1t-aw2t), 0.5*(aw1e-aw2e), 0.5*(aw1b-aw2b), mt_hm, mp_hm, 16, lmax_basis)
            Nw = add_md_marg(np.concatenate([np.full(len(pix_t), max(nl_w["var_t_pix"],1e-4)),
                                             np.full(len(pix_p), max(nl_w["var_q_pix"],1e-6)),
                                             np.full(len(pix_p), max(nl_w["var_u_pix"],1e-6))]), pix_t, 16)
            xq_w = cc.XQML(bas_w, cl_fid_est, Nw, lmax_est=lmax_est, spectra=("TT","EE","BB","TE"))
            cl_w = xq_w.estimate(build_obs_vec(tw1, qw1, uw1, pix_t, pix_p), build_obs_vec(tw2, qw2, uw2, pix_t, pix_p))
            sw = compute_all_stats_from_cl(cl_w["TT"], cl_w["EE"], cl_w["TE"], mats)
            results["window_sweep"][wname] = {k: float(sw[k]) for k in ("TT_30", "EE_scal_32", "EE_loc_3_10", "TE_32", "TQ_32")}
            print(f"  win={wname:10s}: TT={sw['TT_30']:.1f}  EE_scal={sw['EE_scal_32']:.3e}  EE_loc={sw['EE_loc_3_10']:.2f}  TE={sw['TE_32']:.4f}", flush=True)
            del bas_w, Nw, xq_w
            gc.collect()

        # 2d. Pixel-space C^{XY}(theta) sanity check vs Planck 2018 VII Table 11 (Nside=16 and 32)
        if os.path.exists(os.path.join(MAPS_DIR, "pr3_smica_full.npz")):
            print("\n--- Sanity check: Pixel-space C^{XY}(theta) on SMICA full (Nside=16, common masks) ---", flush=True)
            at_f, ae_f, ab_f = load_alm_truncated(os.path.join(MAPS_DIR, "pr3_smica_full.npz"), lmax_basis,
                                                  hp.gauss_beam(np.deg2rad(640.0/60.0), lmax=lmax_basis)*hp.pixwin(16, lmax=lmax_basis),
                                                  hp.gauss_beam(np.deg2rad(640.0/60.0), lmax=lmax_basis)*hp.pixwin(16, lmax=lmax_basis))
            tf, qf, uf = maps_from_alm(at_f, ae_f, ab_f, 16, lmax_basis)
            cen, cxy = gt.pixel_space_c_theta(tf, qf, uf, masks16["common_int"], masks16["common_pol"], 16, nbins=180)
            results["pixel_space_smica_ns16"] = {
                k: gt.s12_from_ctheta(cen, cxy[k]) for k in ("TT", "QQ", "UU", "TQ", "TU")
            }
            print("  Pixel-space S_{1/2} (uK^4):", results["pixel_space_smica_ns16"], flush=True)

    if only_pr4:
        with open(OUT_JSON, "w") as f:
            json.dump(results, f, indent=2)
        print(f"\n=== ONLY_PR4 DONE in {time.time() - t_start:.1f}s -> {OUT_JSON} ===", flush=True)
        return

    # ------------------------------------------------------------------
    # PART 5: Official PR4 Lollipop EE + PR3 R3.01 full spectra checks
    # ------------------------------------------------------------------
    print("\n--- Official PR4 Lollipop EE & PR3 R3.01 spectra checks ---", flush=True)
    lol = np.loadtxt(os.path.join(DATA_DIR, "cl_lolEB_NPIPE.dat"))
    fid = np.loadtxt(os.path.join(DATA_DIR, "fiducial_lolEB_planck2018_tensor_lensedCls.dat"))
    cov_lol = np.load(os.path.join(DATA_DIR, "clcov_lolEB_NPIPE_lmax64.npz"))["cov"][:63, :63]
    cl_lol_ee = np.zeros(65); cl_lol_ee[2:] = lol[:63, 1]
    cl_fid_ee = np.zeros(65); cl_fid_ee[2:] = fid[:63, 1]
    # Note: exact chi2-skewed non-Gaussianity matters at low-l! Use Gaussian cov draw AND report caveat,
    # PLUS compare against exact full-sky+noise Wishart/alm simulation matching cov_lol diagonals!
    rng_l = np.random.default_rng(9001)
    sims_lol_g = rng_l.multivariate_normal(cl_fid_ee[2:], cov_lol, size=100000)
    sims_lol_pad = np.zeros((100000, 65)); sims_lol_pad[:, 2:] = sims_lol_g
    # Also exact gamma/chi2 simulation using effective dof nu_l = 2 * C_fid^2 / Var_CV + noise!
    # Wait: even better, compute noise variance N_var_l = max(cov_diag - 2/(2l+1)/0.414 * cl_fid^2, 0),
    # and simulate true low-l chi2 signal + Gaussian noise!
    fsky_lol = 0.4144
    n_modes_l = np.maximum(np.round((2 * np.arange(2, 65) + 1) * fsky_lol), 1).astype(int)
    cv_var = (2.0 / n_modes_l) * (cl_fid_ee[2:] ** 2)
    noise_var = np.maximum(np.diag(cov_lol) - cv_var, 0.0)
    sims_lol_chi2 = np.zeros((100000, 65))
    for i, l in enumerate(range(2, 65)):
        sig_l = rng_l.chisquare(n_modes_l[i], size=100000) * (cl_fid_ee[l] / n_modes_l[i])
        noi_l = rng_l.standard_normal(100000) * math.sqrt(noise_var[i])
        sims_lol_chi2[:, l] = sig_l + noi_l
    for name, lm_lo, lm_hi, kind in [
        ("EE_scal_32", 2, 32, "EE_scalar"),
        ("EE_scal_20", 2, 20, "EE_scalar"),
        ("EE_scal_10", 2, 10, "EE_scalar"),
        ("EE_scal_3_32", 3, 32, "EE_scalar"),
        ("EE_scal_3_20", 3, 20, "EE_scalar"),
        ("EE_loc_3_10", 3, 10, "EE_local"),
        ("EE_loc_2_10", 2, 10, "EE_local"),
    ]:
        M = cc.s12_matrix(lm_lo, lm_hi, kind)
        obs_l = cc.eval_s12(cl_lol_ee, M, lm_lo, lm_hi)
        sg = cc.eval_s12(sims_lol_pad, M, lm_lo, lm_hi)
        sc = cc.eval_s12(sims_lol_chi2, M, lm_lo, lm_hi)
        results["lollipop_pr4"][name] = {
            "gauss_cov_approx": summarize_dist(obs_l, sg),
            "chi2_plus_noise_approx": summarize_dist(obs_l, sc),
        }
        print(f"  PR4 Lollipop {name:12s}: obs={obs_l:.3e}  PTE_gauss={results['lollipop_pr4'][name]['gauss_cov_approx']['pte_gt_pct']:5.2f}%  "
              f"PTE_chi2={results['lollipop_pr4'][name]['chi2_plus_noise_approx']['pte_gt_pct']:5.2f}%", flush=True)
    # Also report exact theory S_{1/2} values for reference
    results["theory_r301"] = {
        k: cc.eval_s12(cl_th[sp], M, lmin, lmax) for k, (sp, M, lmin, lmax) in mats.items()
    }
    results["theory_r301"]["EE_scal_48"] = cc.eval_s12(cl_th["EE"], cc.s12_matrix(2, 48, "EE_scalar"), 2, 48)
    results["theory_r301"]["TE_48"] = cc.eval_s12(cl_th["TE"], cc.s12_matrix(2, 48, "TE"), 2, 48)
    results["theory_r301"]["TT_48"] = cc.eval_s12(cl_th["TT"], cc.s12_matrix(2, 48, "TT"), 2, 48)

    # Save official R3.01 S12 point values
    cl_r3 = {}
    for k in ("TT", "TE", "EE"):
        d = np.loadtxt(os.path.join(DATA_DIR, f"COM_PowerSpect_CMB-{k}-full_R3.01.txt"))
        arr = np.zeros(65)
        for r in d:
            l = int(r[0])
            if 2 <= l <= 64: arr[l] = r[1] * 2*np.pi/(l*(l+1))
        cl_r3[k] = arr
    results["official_r3"] = {
        k: cc.eval_s12(cl_r3[sp], M, lmin, lmax) for k, (sp, M, lmin, lmax) in mats.items()
    }

    with open(OUT_JSON, "w") as f:
        json.dump(results, f, indent=2)
    np.savez_compressed(OUT_NPZ, **saved_arrays)
    print(f"\n=== ALL DONE in {time.time() - t_start:.1f}s -> {OUT_JSON} ===", flush=True)


if __name__ == "__main__":
    main()
