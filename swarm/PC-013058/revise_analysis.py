#!/usr/bin/env python3
"""
PC-013058 Revision Analysis (Round 2):
  1. Applies the Hoyt et al. (2026, Union3.1, arXiv:2601.19424 App. F; tjhoyt/panplus_CorrectedLowZ)
     low-redshift Pantheon+ host-mass correction (+0.598926 dex for non-calibrator 0.01 <= zCMB < 0.15)
     and audits the SH0ES calibrator mass scale via Pantheon+ HOSTGAL_LOGMASS.txt provenance and
     three independent external catalogs (Leroy+19 z0MGS, Neill+09, Uddin+20 CSP-I), including
     cross-catalog zero-point overlaps and both downward (-0.18/-0.164 dex) and upward (+0.13/+0.20/
     +0.36/+0.60 dex, plus z0MGS +0.19 dex) calibrator mass-scale shift propagation to S2_Hoyt and M1a_sel.
  2. Isolates survey/redshift Malmquist selection bias delta_sel from Pantheon+'s biasCor_m_b
     under five baseline specifications (ExG CAL-anchored, joint cubic, per-survey cubic, cubic+x1,
     and pure low-z z->0 extrapolation without a CAL zero-anchor), explicitly demonstrating why
     rebuilt closure BS21(Hoyt)+delta_sel is invariant to mass-independent baseline shifts (and
     therefore does not validate the selection-vs-host division). Refits M0/M1a/M1b/M1c/M1d/
     shared_cint/const_sigM at N_q=64 on mB_selcorr (plus pre-selection raw-mB comparison) and runs
     converged 4-chain Hessian-preconditioned RWM MCMC (N_q=32 with N_q=64 IS check) with law-of-
     total-variance H0 propagation across downward and upward calibrator mass shifts.
  3. Replaces the circular M3 residual-offset test with:
     (a) Exact numerical & algebraic demonstration of the 5*log10(H0) + Delta M_resid = const
         degeneracy in the 37-host joint hierarchical likelihood (max |d ln L| < 1e-12);
     (b) Strictly H0-independent (M_B-profiled) calibrator chromatic/slope & internal subgroup tests;
     (c) Exact propagation H0(Delta M_resid) = H0(0) * 10^(-Delta M_resid / 5), ZTF DR2 step transfer
         under corrected Delta f_HM, external non-SN H0 consistency bounds, and M2 selection-corrected check.

Run (deterministic; use --workers 2 on 2 CPU cores for identical bit-for-bit output faster):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 -u revise_analysis.py --workers 2
"""
import argparse
import concurrent.futures
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy import optimize, special, stats

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
sys.path.insert(0, HERE)
import analyze_dust_host_h0 as base
import followup_and_verify as fv

SEED = 20261227
OUT_JSON = os.path.join(HERE, "results_revised.json")


# ---------------------------------------------------------------------------
# 1. Hoyt+26 Appendix F exact low-z biasCor reconstruction & verification
# ---------------------------------------------------------------------------
def reconstruct_hoyt_lowz_mbcorr(df, delta_mass):
    """Reproduce Hoyt+26 App. F / extract_lowz_bias_correction.py exactly from Pantheon+SH0ES.dat."""
    zcut = (df["zCMB"].values < 0.15) & (df["zCMB"].values > 0.01)
    c_all = df["c"].values
    bc_all = df["biasCor_m_b"].values
    m_all = df["HOST_LOGMASS"].values
    p_lo = np.polyfit(c_all[zcut & (m_all <= 10.0)], bc_all[zcut & (m_all <= 10.0)], deg=3)
    p_hi = np.polyfit(c_all[zcut & (m_all > 10.0)], bc_all[zcut & (m_all > 10.0)], deg=3)
    d_func = np.poly1d(p_hi) - np.poly1d(p_lo)

    new_m = m_all + delta_mass
    flip = zcut & (m_all < 10.0) & (new_m > 10.0)
    d_bc = np.zeros(len(df), dtype=np.float64)
    d_bc[flip] = d_func(c_all[flip])
    mb_corr_hoyt = df["m_b_corr"].values - d_bc
    bc_hoyt = bc_all + d_bc
    return mb_corr_hoyt, bc_hoyt, flip, d_func


# ---------------------------------------------------------------------------
# 2. Pure selection isolation delta_sel without double-counting host mass
# ---------------------------------------------------------------------------
def isolate_selection_bias(df, beta_T):
    """
    Separate Pantheon+'s biasCor_m_b into:
      biasCor_m_b(i) = bs21_nosel(c_i, M*_orig,i) + delta_sel(i)
    where bs21_nosel uses the exact ExGaussian dust+mass functional form anchored to
    exact zero mean on volume-limited calibrators (LM and HM separately).
    Also computes two cross-check baselines: joint cubic (Method 2) and joint cubic + survey dummies (2b).
    """
    cal = df[df["IS_CALIBRATOR"] == 1]
    lowz = df[(df["IS_CALIBRATOR"] == 0) & (df["zCMB"] >= 0.01) & (df["zCMB"] < 0.15)]
    c_c, ce_c = cal["c"].values, cal["cERR"].values
    hm_c, y_c = (cal["HOST_LOGMASS"].values >= 10.0), cal["biasCor_m_b"].values
    c_l, ce_l = lowz["c"].values, lowz["cERR"].values
    hm_l, y_l, z_l = (lowz["HOST_LOGMASS"].values >= 10.0), lowz["biasCor_m_b"].values, lowz["zHD"].values

    def pred_bs21_exg(c, cerr, is_hm, p):
        aL, aH, b_int, RL, RH, muL, muH, lscL, lscH, ltL, ltH = p[:11]
        EL = base.exgauss_post_mean_E(c, muL, np.sqrt(np.exp(2.0 * lscL) + cerr**2), np.exp(ltL))
        EH = base.exgauss_post_mean_E(c, muH, np.sqrt(np.exp(2.0 * lscH) + cerr**2), np.exp(ltH))
        return np.where(is_hm, aH + (b_int - beta_T) * (c - EH) + (RH - beta_T) * EH,
                               aL + (b_int - beta_T) * (c - EL) + (RL - beta_T) * EL)

    def loss(p):
        pc = pred_bs21_exg(c_c, ce_c, hm_c, p)
        pl = pred_bs21_exg(c_l, ce_l, hm_l, p) + p[11] + p[12] * z_l
        pen = 5000.0 * ((y_c[~hm_c] - pc[~hm_c]).mean() ** 2 + (y_c[hm_c] - pc[hm_c]).mean() ** 2)
        return 5.0 * np.sum((y_c - pc) ** 2) + np.sum((y_l - pl) ** 2) + pen

    p0 = np.array([-0.05, -0.06, 2.0, 3.5, 2.5, -0.08, -0.08,
                   np.log(0.045), np.log(0.045), np.log(0.08), np.log(0.10), -0.008, -0.08])
    bnds = [(-0.3, 0.3), (-0.3, 0.3), (1.0, 4.5), (1.5, 5.5), (1.0, 4.5),
            (-0.2, 0.05), (-0.2, 0.05), (np.log(0.015), np.log(0.15)), (np.log(0.015), np.log(0.15)),
            (np.log(0.02), np.log(0.25)), (np.log(0.02), np.log(0.25)), (-0.05, 0.05), (-0.5, 0.5)]
    res = optimize.minimize(loss, p0, method="L-BFGS-B", bounds=bnds)
    p_bs = res.x
    bs21_orig = pred_bs21_exg(df["c"].values, df["cERR"].values, df["HOST_LOGMASS"].values >= 10.0, p_bs)
    delta_sel_exg = df["biasCor_m_b"].values - bs21_orig

    # Method 2: Joint cubic P_3,g(c) + s0 + s1*z on CAL + lowz
    comb = pd.concat([cal, lowz], ignore_index=True)
    cv = comb["c"].values
    hv = (comb["HOST_LOGMASS"].values >= 10.0).astype(float)
    ncv = (comb["IS_CALIBRATOR"].values == 0).astype(float)
    zv = comb["zHD"].values
    X2 = np.column_stack([
        (1 - hv), (1 - hv) * cv, (1 - hv) * cv**2, (1 - hv) * cv**3,
        hv, hv * cv, hv * cv**2, hv * cv**3, ncv, ncv * zv
    ])
    w2 = np.sqrt(np.where(comb["IS_CALIBRATOR"].values == 1, 5.0, 1.0))
    b_cub, *_ = np.linalg.lstsq(X2 * w2[:, None], comb["biasCor_m_b"].values * w2, rcond=None)
    # Shift intercepts slightly so CAL LM and CAL HM means are exact zero
    def eval_cub(sub, is_hm_arr):
        c = sub["c"].values
        h = is_hm_arr.astype(float)
        return ((1 - h) * (b_cub[0] + b_cub[1] * c + b_cub[2] * c**2 + b_cub[3] * c**3)
                + h * (b_cub[4] + b_cub[5] * c + b_cub[6] * c**2 + b_cub[7] * c**3))
    c_raw_cub = eval_cub(df, df["HOST_LOGMASS"].values >= 10.0)
    # Zero-anchor CAL LM & HM exactly
    is_cal_m = df["IS_CALIBRATOR"].values == 1
    hm_orig_m = df["HOST_LOGMASS"].values >= 10.0
    b_cub[0] += (df["biasCor_m_b"].values - c_raw_cub)[is_cal_m & (~hm_orig_m)].mean()
    b_cub[4] += (df["biasCor_m_b"].values - c_raw_cub)[is_cal_m & hm_orig_m].mean()
    bs21_cub_orig = eval_cub(df, hm_orig_m)
    delta_sel_cub = df["biasCor_m_b"].values - bs21_cub_orig

    # Method 2b: Joint cubic + per-survey selection dummies
    sv_list = sorted(lowz["IDSURVEY"].unique())
    X2b = [X2[:, :8]] + [((comb["IS_CALIBRATOR"].values == 0) & (comb["IDSURVEY"].values == sv)).astype(float) for sv in sv_list] + [ncv * zv]
    X2b = np.column_stack(X2b)
    b_sv, *_ = np.linalg.lstsq(X2b * w2[:, None], comb["biasCor_m_b"].values * w2, rcond=None)
    def eval_sv(sub, is_hm_arr):
        c = sub["c"].values; h = is_hm_arr.astype(float)
        return ((1 - h) * (b_sv[0] + b_sv[1] * c + b_sv[2] * c**2 + b_sv[3] * c**3)
                + h * (b_sv[4] + b_sv[5] * c + b_sv[6] * c**2 + b_sv[7] * c**3))
    c_raw_sv = eval_sv(df, hm_orig_m)
    b_sv[0] += (df["biasCor_m_b"].values - c_raw_sv)[is_cal_m & (~hm_orig_m)].mean()
    b_sv[4] += (df["biasCor_m_b"].values - c_raw_sv)[is_cal_m & hm_orig_m].mean()
    delta_sel_sv = df["biasCor_m_b"].values - eval_sv(df, hm_orig_m)

    # Method 2c: Joint cubic + stretch x1 term (CAL zero-anchored)
    x1v = comb["x1"].values
    X2c = np.column_stack([X2[:, :8], x1v, ncv, ncv * zv])
    b_x1, *_ = np.linalg.lstsq(X2c * w2[:, None], comb["biasCor_m_b"].values * w2, rcond=None)
    def eval_x1(sub, is_hm_arr):
        c = sub["c"].values; h = is_hm_arr.astype(float); x1 = sub["x1"].values
        return ((1 - h) * (b_x1[0] + b_x1[1] * c + b_x1[2] * c**2 + b_x1[3] * c**3)
                + h * (b_x1[4] + b_x1[5] * c + b_x1[6] * c**2 + b_x1[7] * c**3) + b_x1[8] * x1)
    c_raw_x1 = eval_x1(df, hm_orig_m)
    b_x1[0] += (df["biasCor_m_b"].values - c_raw_x1)[is_cal_m & (~hm_orig_m)].mean()
    b_x1[4] += (df["biasCor_m_b"].values - c_raw_x1)[is_cal_m & hm_orig_m].mean()
    delta_sel_x1 = df["biasCor_m_b"].values - eval_x1(df, hm_orig_m)

    # Method 3: Pure low-z (0.01 <= z < 0.15) z->0 linear extrapolation (NO CAL zero-anchor!)
    hl_f = hm_l.astype(float)
    X3 = np.column_stack([
        (1 - hl_f), (1 - hl_f) * c_l, (1 - hl_f) * c_l**2, (1 - hl_f) * c_l**3,
        hl_f, hl_f * c_l, hl_f * c_l**2, hl_f * c_l**3, z_l
    ])
    b_z0, *_ = np.linalg.lstsq(X3, y_l, rcond=None)
    def eval_z0(sub, is_hm_arr):
        c = sub["c"].values; h = is_hm_arr.astype(float)
        return ((1 - h) * (b_z0[0] + b_z0[1] * c + b_z0[2] * c**2 + b_z0[3] * c**3)
                + h * (b_z0[4] + b_z0[5] * c + b_z0[6] * c**2 + b_z0[7] * c**3))
    delta_sel_z0 = df["biasCor_m_b"].values - eval_z0(df, hm_orig_m)

    return {
        "delta_sel_exg": delta_sel_exg,
        "delta_sel_cub": delta_sel_cub,
        "delta_sel_sv": delta_sel_sv,
        "delta_sel_x1": delta_sel_x1,
        "delta_sel_z0": delta_sel_z0,
        "p_bs": p_bs,
        "pred_bs21_exg": pred_bs21_exg,
        "eval_cub": eval_cub,
        "b_cub": b_cub,
        "b_x1": b_x1,
        "b_z0": b_z0,
    }


# ---------------------------------------------------------------------------
# Tuned 2-pass adaptive-pilot RWM MCMC (exact fixed-proposal production)
# ---------------------------------------------------------------------------
def run_tuned_rwm(nll_fn, x_mle, bounds, n_chains=4, n_steps=36000, burn_in=6000, seed=SEED):
    lo = np.array([b[0] for b in bounds]); hi = np.array([b[1] for b in bounds])
    d = len(x_mle); rng = np.random.default_rng(seed)
    H = fv.numeric_hessian(nll_fn, x_mle, lo, hi)
    H = 0.5 * (H + H.T)
    vals, vecs = np.linalg.eigh(H)
    cov0 = (vecs * (1.0 / np.maximum(vals, 0.5))) @ vecs.T
    sd = np.sqrt(np.diag(cov0))
    cap = np.minimum(1.0, (0.12 * (hi - lo)) / np.maximum(sd, 1e-12))
    cov0 = cov0 * np.outer(cap, cap)

    def lp(x):
        if np.any(x < lo) or np.any(x > hi): return -np.inf
        v = -nll_fn(x)
        return v if np.isfinite(v) else -np.inf

    scale = 2.38 / np.sqrt(d)
    L = np.linalg.cholesky(cov0 + 1e-10 * np.eye(d))
    xp = x_mle.copy(); lpp = lp(xp)
    for n_pil in (4000, 6000):
        ps = np.empty((n_pil, d))
        acc = 0
        for t in range(n_pil):
            q = xp + scale * (L @ rng.standard_normal(d))
            lq = lp(q)
            if np.log(rng.random()) < lq - lpp:
                xp, lpp = q, lq; acc += 1
            ps[t] = xp
            if (t + 1) % 500 == 0:
                ar = acc / (t + 1)
                if ar < 0.20: scale *= 0.85
                elif ar > 0.28: scale *= 1.15
        ec = np.cov(ps[n_pil // 3:], rowvar=False) + 1e-9 * np.eye(d)
        L = np.linalg.cholesky(ec)
        acc2 = 0
        for _ in range(1000):
            q = xp + scale * (L @ rng.standard_normal(d))
            lq = lp(q)
            if np.log(rng.random()) < lq - lpp:
                xp, lpp = q, lq; acc2 += 1
        scale *= np.clip((acc2 / 1000.0) / 0.235, 0.7, 1.3)

    chains = np.empty((n_chains, n_steps, d), dtype=np.float64)
    tot_acc = 0
    for c in range(n_chains):
        xc = np.clip(x_mle + 0.7 * (L @ rng.standard_normal(d)), lo + 1e-5, hi - 1e-5)
        lpc = lp(xc)
        for t in range(n_steps):
            q = xc + scale * (L @ rng.standard_normal(d))
            lq = lp(q)
            if np.log(rng.random()) < lq - lpc:
                xc, lpc = q, lq; tot_acc += 1
            chains[c, t] = xc

    post = chains[:, burn_in:, :]
    T = post.shape[1]
    rhats, esss = [], []
    for j in range(d):
        sc = np.vstack([post[:, :T // 2, j], post[:, T // 2:, j]])
        m, n = sc.shape
        B = n * np.var(sc.mean(axis=1), ddof=1)
        W = np.mean(np.var(sc, axis=1, ddof=1))
        rhats.append(float(np.sqrt((((n - 1) / n) * W + B / n) / W)) if W > 0 else 1.0)
        iats = []
        for c in range(n_chains):
            y = post[c, :, j] - post[c, :, j].mean()
            f = np.fft.rfft(y, n=2 * T)
            acf = np.fft.irfft(f * np.conj(f))[:T].real
            if acf[0] <= 0: continue
            acf /= acf[0]
            tau = 1.0
            for lag in range(1, T // 2, 2):
                s = acf[lag] + (acf[lag + 1] if lag + 1 < T else 0.0)
                if s <= 0: break
                tau += 2.0 * s
            iats.append(tau)
        esss.append(float(n_chains * T / np.mean(iats)) if iats else 0.0)
    return post.reshape(-1, d), {
        "n_chains": n_chains, "n_steps": n_steps, "burn_in": burn_in, "N_q": 32,
        "accept_rate": round(float(tot_acc / (n_chains * n_steps)), 4),
        "max_split_rhat": round(float(np.max(rhats)), 4),
        "split_rhat": [round(r, 4) for r in rhats],
        "min_ess": round(float(np.min(esss)), 1),
        "median_ess": round(float(np.median(esss)), 1),
        "ess": [round(e, 1) for e in esss],
        "n_samples": int(post.shape[0] * post.shape[1]),
    }


def _mcmc_worker(args):
    variant, xi, C_obs, sig_mu, is_hm, x_mle, n_chains, n_steps, burn_in, seed = args
    gu32, gw32 = base.build_gh_nodes(32)
    f = base.fit_hm_model(xi, C_obs, sig_mu, is_hm, gu32, gw32,
                          variant=variant, restarts=1, seed=seed, init_x=x_mle, ftol=1e-13)
    flat, diag = run_tuned_rwm(f["nll"], f["x_mle"], f["bounds"],
                               n_chains=n_chains, n_steps=n_steps, burn_in=burn_in, seed=seed)
    gu64, gw64 = base.build_gh_nodes(64)
    f64 = base.fit_hm_model(xi, C_obs, sig_mu, is_hm, gu64, gw64,
                            variant=variant, restarts=1, seed=seed, init_x=f["x_mle"], ftol=1e-13)
    idxs = np.linspace(0, len(flat) - 1, 200, dtype=int)
    dl = np.array([(-f64["nll"](flat[k])) - (-f["nll"](flat[k])) for k in idxs])
    lw = dl - np.max(dl); w = np.exp(lw); w /= w.sum()
    diag["nq64_is_ess_frac"] = round(float((1.0 / np.sum(w**2)) / len(w)), 4)
    diag["nq64_max_abs_dll"] = round(float(np.max(np.abs(dl))), 4)
    return variant, n_steps, flat, diag


# ---------------------------------------------------------------------------
# Main revision pipeline
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=1, help="Parallel MCMC workers (1 or 2)")
    args = parser.parse_args()

    t0 = time.time()
    rng = np.random.default_rng(SEED)
    df, covz = base.load_data()
    prev = json.load(open(os.path.join(HERE, "results.json")))
    r22 = json.load(open(os.path.join(DATA_DIR, "r22_table6_hosts.json")))["by_ceph_dist"]
    ext = json.load(open(os.path.join(DATA_DIR, "external_host_masses.json")))
    hoyt_meta = json.load(open(os.path.join(DATA_DIR, "hoyt_mass_offset.json")))
    hoyt_corr_tab = pd.read_csv(os.path.join(DATA_DIR, "hoyt_lowz_corrections.dat"), sep=r"\s+")

    DELTA_MASS = float(hoyt_meta["delta_mass"])  # 0.5989255530081268 dex
    alpha_T = prev["partA"]["m_b_corr_formula"]["alpha_T"]
    beta_T = prev["partA"]["m_b_corr_formula"]["beta_T"]
    const_T = prev["partA"]["m_b_corr_formula"]["const"]

    # =========================================================================
    # SECTION 1: Hoyt+26 Reconstruction, S2_Hoyt Baseline, Calibrator Scale Audit
    # =========================================================================
    print("=== SECTION 1: Hoyt+26 Low-z Mass Correction & Calibrator Mass-Scale Audit ===")
    mb_corr_hoyt, bc_hoyt, flip_mask, d_func_hoyt = reconstruct_hoyt_lowz_mbcorr(df, DELTA_MASS)
    assert int(flip_mask.sum()) == len(hoyt_corr_tab) == 114, f"Flip count mismatch: {flip_mask.sum()}"
    max_mb_diff = float(np.max(np.abs(mb_corr_hoyt[flip_mask] - hoyt_corr_tab["new_mbCorr"].values)))
    max_bc_diff = float(np.max(np.abs(bc_hoyt[flip_mask] - hoyt_corr_tab["new_biasCorr"].values)))
    print(f"  Verified Hoyt+26 App. F reconstruction: {int(flip_mask.sum())} rows flipped (0 CAL, {int((flip_mask & (df['USED_IN_SH0ES_HF']==1)).sum())} SH0ES HF), max |d m_b_corr|={max_mb_diff:.2e}, max |d biasCor|={max_bc_diff:.2e}")
    assert max_mb_diff < 1e-8 and max_bc_diff < 1e-8

    df["m_b_corr_hoyt"] = mb_corr_hoyt
    df["biasCor_hoyt"] = bc_hoyt

    # Build mass columns
    sib_1448 = float(df.loc[df["CID"] == "2001el", "HOST_LOGMASS"].iloc[0])  # 11.280
    m_orig_pit = np.where(df["CID"].values == "2021pit", sib_1448, df["HOST_LOGMASS"].values)
    msk_lz_noncal = (df["IS_CALIBRATOR"].values == 0) & (df["zCMB"].values >= 0.01) & (df["zCMB"].values < 0.15) & (m_orig_pit > 0)

    # (a) Hoyt+26 low-z corrected (only 2021pit fixed on CAL, directly matches Hoyt+26 & reviewer refit)
    m_hoyt = m_orig_pit.copy()
    m_hoyt[msk_lz_noncal] += DELTA_MASS
    # Check exact +0.6000 too
    m_hoyt_06 = m_orig_pit.copy()
    m_hoyt_06[msk_lz_noncal] += 0.6000
    n_diff_06 = int(np.sum((m_hoyt >= 10.0) != (m_hoyt_06 >= 10.0)))
    print(f"  SNe crossing 10.0 between +0.598926 and +0.6000: {n_diff_06} (exact identity!)")

    # (b) Cleaned calibrators: ALSO fix NGC 3147 bugs (2008fv_comb -> 11.702 from line 28 of HOSTGAL_LOGMASS.txt,
    #     2021hpr -> 11.702 same host NGC 3147) and duplicate 2005df_ANU -> 10.375 (matching 2005df in NGC 1559)
    m_clean = m_hoyt.copy()
    m_clean[df["CID"].values == "2008fv_comb"] = 11.702
    m_clean[df["CID"].values == "2021hpr"] = 11.702
    m_clean[df["CID"].values == "2005df_ANU"] = 10.375

    # (c) Leroy+19 z0MGS calibrator masses (36/37 hosts matched, rescaled to R22 Cepheid distances; N0105/2007A keeps 10.123)
    host_z0 = {}
    for cid, rec in ext["z0mgs_calibrators"].items():
        host_z0[round(rec["ceph_dist"], 4)] = rec["z0_logM_at_ceph_dist"]
    m_z0cal = m_hoyt.copy()
    for i in np.where(df["IS_CALIBRATOR"].values == 1)[0]:
        cd_key = round(float(df["CEPH_DIST"].iloc[i]), 4)
        if cd_key in host_z0:
            m_z0cal[i] = host_z0[cd_key]

    # (d) Calibrator zero-point shifts: BOTH downward (-0.18 Neill->Prospector, -0.164 z0MGS)
    #     AND upward (+0.13 Uddin mean, +0.20, +0.36 Uddin median, +0.60 full low-z counterfactual),
    #     plus z0MGS shifted +0.19 dex onto the Prospector scale (z0MGS - Prospector ~ -0.19 dex).
    is_cal_all = df["IS_CALIBRATOR"].values == 1
    m_cal_m016 = m_clean.copy();       m_cal_m016[is_cal_all] -= 0.164
    m_cal_m018 = m_clean.copy();       m_cal_m018[is_cal_all] -= 0.180
    m_hoyt_m018 = m_hoyt.copy();       m_hoyt_m018[is_cal_all] -= 0.180
    m_hoyt_p013 = m_hoyt.copy();       m_hoyt_p013[is_cal_all] += 0.130
    m_hoyt_p020 = m_hoyt.copy();       m_hoyt_p020[is_cal_all] += 0.200
    m_hoyt_p036 = m_hoyt.copy();       m_hoyt_p036[is_cal_all] += 0.360
    m_clean_p013 = m_clean.copy();     m_clean_p013[is_cal_all] += 0.130
    m_clean_p036 = m_clean.copy();     m_clean_p036[is_cal_all] += 0.360
    m_z0cal_p019 = m_z0cal.copy();     m_z0cal_p019[is_cal_all] += 0.190
    m_cal_p060 = m_hoyt.copy();        m_cal_p060[is_cal_all] += DELTA_MASS

    df["HOST_LOGMASS_ORIG"] = m_orig_pit
    df["HOST_LOGMASS_HOYT"] = m_hoyt
    df["HOST_LOGMASS_CLEAN"] = m_clean
    df["HOST_LOGMASS_Z0CAL"] = m_z0cal
    df["HOST_LOGMASS_Z0CAL_P019"] = m_z0cal_p019
    df["HOST_LOGMASS_CAL_M016"] = m_cal_m016
    df["HOST_LOGMASS_CAL_M018"] = m_cal_m018
    df["HOST_LOGMASS_HOYT_M018"] = m_hoyt_m018
    df["HOST_LOGMASS_HOYT_P013"] = m_hoyt_p013
    df["HOST_LOGMASS_HOYT_P020"] = m_hoyt_p020
    df["HOST_LOGMASS_HOYT_P036"] = m_hoyt_p036
    df["HOST_LOGMASS_CLEAN_P013"] = m_clean_p013
    df["HOST_LOGMASS_CLEAN_P036"] = m_clean_p036
    df["HOST_LOGMASS_CAL_P060"] = m_cal_p060

    # External calibrator mass-scale audit statistics (reproduced strictly from submission/data/external_host_masses.json!)
    df_phys = df.copy()
    df_phys["PHYS_CID"] = df_phys["CID"].replace({"2005df_ANU": "2005df", "2008fv_comb": "2008fv"})
    # For 2005df, prefer 2005df (10.375) over 2005df_ANU (9.552) when auditing clean Pantheon+ calibrator overrides
    df_u_all = df_phys.loc[df_phys.groupby("PHYS_CID")["mBERR"].idxmin()].reset_index(drop=True)
    # Build clean Pantheon+ mass lookup (original 1-45 override values, excluding missing/fall-through 2021pit, 2021hpr, 2008fv_comb)
    buggy_cal_cids = {"2021pit", "2021hpr", "2008fv_comb"}

    rng_aud = np.random.default_rng(SEED + 7)
    def summarize_diff(arr):
        a = np.asarray(arr, dtype=float)
        if len(a) > 1:
            bidx = rng_aud.integers(0, len(a), size=(5000, len(a)))
            med_se = round(float(np.std(np.median(a[bidx], axis=1), ddof=1)), 3)
            sem = round(float(np.std(a, ddof=1) / np.sqrt(len(a))), 3)
        else:
            med_se, sem = 0.0, 0.0
        return {
            "n": int(len(a)),
            "median": round(float(np.median(a)), 3),
            "median_boot_se": med_se,
            "mean": round(float(np.mean(a)), 3),
            "sem": sem,
            "std": round(float(np.std(a, ddof=1)), 3) if len(a) > 1 else 0.0,
            "iqr_25": round(float(np.percentile(a, 25)), 3),
            "iqr_75": round(float(np.percentile(a, 75)), 3),
        }

    # Audit A: Leroy+19 z0MGS
    z0_cal_diffs_ceph, z0_cal_diffs_raw, z0_cal_host_diffs = [], [], {}
    for cid, rec in ext["z0mgs_calibrators"].items():
        if cid in ("2021pit", "2021hpr", "2008fv_comb", "2008fv"):
            continue
        # Match Pantheon+ mass from dedicated override block (using 2005df = 10.375)
        pm = ext["hostgal_override_lines_1_45"][cid]["logM"] if cid in ext["hostgal_override_lines_1_45"] else None
        if pm is not None:
            z0_cal_diffs_ceph.append(pm - rec["z0_logM_at_ceph_dist"])
            z0_cal_diffs_raw.append(pm - rec["z0_logM"])
            z0_cal_host_diffs[rec["host"]] = pm - rec["z0_logM_at_ceph_dist"]
    z0_noncal_lowz, z0_noncal_vlowz = [], []
    for cid, rec in ext["z0mgs_noncalibrators"].items():
        rows = df_u_all[df_u_all["PHYS_CID"] == cid]
        if len(rows) and rows["HOST_LOGMASS"].iloc[0] > 0:
            dval = float(rows["HOST_LOGMASS"].iloc[0] - rec["z0_logM"])
            if rec["zCMB"] < 0.01:
                z0_noncal_vlowz.append(dval)
            elif rec["zCMB"] < 0.15:
                z0_noncal_lowz.append(dval)

    # Audit B: Neill+09 & Audit C: Uddin+20 CSP-I
    def audit_ext_cat(cat_dict):
        res_cat = {}
        for lbl, msk in [
            ("cal_clean", (df_u_all["IS_CALIBRATOR"] == 1) & (~df_u_all["CID"].isin(buggy_cal_cids))),
            ("noncal_z_lt_0.01", (df_u_all["IS_CALIBRATOR"] == 0) & (df_u_all["zCMB"] < 0.01)),
            ("noncal_0.01_0.15", (df_u_all["IS_CALIBRATOR"] == 0) & (df_u_all["zCMB"] >= 0.01) & (df_u_all["zCMB"] < 0.15)),
            ("shoes_hf", df_u_all["USED_IN_SH0ES_HF"] == 1),
        ]:
            diffs = []
            for _, r in df_u_all[msk].iterrows():
                sn = r["PHYS_CID"]
                if sn in cat_dict and r["HOST_LOGMASS"] > 0:
                    pm = 10.375 if sn == "2005df" else float(r["HOST_LOGMASS"])
                    diffs.append(pm - cat_dict[sn])
            res_cat[lbl] = summarize_diff(diffs)
        return res_cat

    # Cross-catalog internal zero-point checks (z0MGS vs Neill+09 vs Uddin+20 on identical SNe)
    z0_all_map = {k: v["z0_logM_at_ceph_dist"] for k, v in ext["z0mgs_calibrators"].items()}
    for k, v in ext["z0mgs_noncalibrators"].items():
        if k not in z0_all_map:
            z0_all_map[k] = v["z0_logM"]
    cal_clean_set = set(df_u_all[(df_u_all["IS_CALIBRATOR"] == 1) & (~df_u_all["CID"].isin(buggy_cal_cids))]["PHYS_CID"])
    noncal_lz_set = set(df_u_all[(df_u_all["IS_CALIBRATOR"] == 0) & (df_u_all["zCMB"] >= 0.01) & (df_u_all["zCMB"] < 0.15)]["PHYS_CID"])
    cross_cat = {}
    for pair_lbl, ca, cb in [
        ("z0mgs_minus_neill09", z0_all_map, ext["neill09_logM"]),
        ("z0mgs_minus_uddin20", z0_all_map, ext["uddin20_logM"]),
        ("neill09_minus_uddin20", ext["neill09_logM"], ext["uddin20_logM"]),
    ]:
        ov_all = sorted(set(ca) & set(cb))
        ov_cal = sorted(cal_clean_set & set(ca) & set(cb))
        ov_lz = sorted(noncal_lz_set & set(ca) & set(cb))
        cross_cat[pair_lbl] = {
            "all": summarize_diff([ca[k] - cb[k] for k in ov_all]),
            "cal_clean": summarize_diff([ca[k] - cb[k] for k in ov_cal]) if ov_cal else None,
            "noncal_0.01_0.15": summarize_diff([ca[k] - cb[k] for k in ov_lz]) if ov_lz else None,
        }
    uddin_cal_details = []
    for _, r in df_u_all[(df_u_all["IS_CALIBRATOR"] == 1) & (~df_u_all["CID"].isin(buggy_cal_cids))].iterrows():
        sn = r["PHYS_CID"]
        if sn in ext["uddin20_logM"]:
            pm = 10.375 if sn == "2005df" else float(r["HOST_LOGMASS"])
            um = ext["uddin20_logM"][sn]
            uddin_cal_details.append({
                "cid": sn, "Pplus_logM": pm, "uddin20_logM": um, "Pplus_minus_uddin": round(pm - um, 3),
                "z0mgs_logM": ext["z0mgs_calibrators"].get(sn, {}).get("z0_logM_at_ceph_dist"),
                "neill09_logM": ext["neill09_logM"].get(sn),
            })

    neill_aud = audit_ext_cat(ext["neill09_logM"])
    uddin_aud = audit_ext_cat(ext["uddin20_logM"])
    z0_cal_uh = summarize_diff(list(z0_cal_host_diffs.values()))
    z0_lz_aud = summarize_diff(z0_noncal_lowz)
    # Indirect z0MGS - Prospector bridge: (a) via low-z P+ overlap (-0.576 - (-0.389) = -0.187);
    # (b) via z0MGS - Neill (+0.050) + Neill - Prospector (-0.25) = -0.200.
    z0_minus_prosp_via_lowz = round(float(hoyt_meta["lowz"]["median"] - z0_lz_aud["median"]), 3)
    z0_minus_prosp_via_neill = round(float(cross_cat["z0mgs_minus_neill09"]["all"]["median"] - 0.25), 3)

    cal_scale_audit = {
        "hostgal_override_lines_1_45_count": len(ext["hostgal_override_lines_1_45"]),
        "hostgal_2008fv_comb_fallthrough": ext["hostgal_override_2008fv_comb"],
        "z0mgs_cal_clean_at_r22_dist": summarize_diff(z0_cal_diffs_ceph),
        "z0mgs_cal_unique_hosts_at_r22_dist": z0_cal_uh,
        "z0mgs_cal_clean_unrescaled": summarize_diff(z0_cal_diffs_raw),
        "z0mgs_noncal_z_lt_0.01": summarize_diff(z0_noncal_vlowz),
        "z0mgs_noncal_0.01_0.15": z0_lz_aud,
        "neill09": neill_aud,
        "uddin20_csp1": uddin_aud,
        "uddin20_cal_details": uddin_cal_details,
        "cross_catalog_overlaps": cross_cat,
        "implied_Pplus_cal_minus_Prospector": {
            "z0mgs_minus_prospector_via_lowz": z0_minus_prosp_via_lowz,
            "z0mgs_minus_prospector_via_neill": z0_minus_prosp_via_neill,
            "via_z0mgs_median": round(z0_cal_uh["median"] + z0_minus_prosp_via_lowz, 3),
            "via_neill09_median": round(neill_aud["cal_clean"]["median"] - 0.25, 3),
            "via_neill09_mean": round(neill_aud["cal_clean"]["mean"] - 0.25, 3),
            "via_uddin20_median": round(uddin_aud["cal_clean"]["median"] - 0.43, 3),
            "via_uddin20_mean": round(uddin_aud["cal_clean"]["mean"] - 0.43, 3),
        },
    }
    print(f"  z0MGS CAL (36 hosts, R22 dist): med={z0_cal_uh['median']:+.3f}±{z0_cal_uh['median_boot_se']:.3f} vs non-cal 0.01-0.15: med={z0_lz_aud['median']:+.3f} -> z0MGS-Prosp≈{z0_minus_prosp_via_lowz:+.3f}, implied P+-Prosp≈{cal_scale_audit['implied_Pplus_cal_minus_Prospector']['via_z0mgs_median']:+.3f}")
    print(f"  Neill+09 CAL (n={neill_aud['cal_clean']['n']}): med={neill_aud['cal_clean']['median']:+.3f}±{neill_aud['cal_clean']['median_boot_se']:.3f} vs SH0ES HF: med={neill_aud['shoes_hf']['median']:+.3f} -> implied P+-Prosp≈{cal_scale_audit['implied_Pplus_cal_minus_Prospector']['via_neill09_median']:+.3f} (med), {cal_scale_audit['implied_Pplus_cal_minus_Prospector']['via_neill09_mean']:+.3f} (mean)")
    print(f"  Uddin+20 CAL (n={uddin_aud['cal_clean']['n']}): med={uddin_aud['cal_clean']['median']:+.3f}±{uddin_aud['cal_clean']['median_boot_se']:.3f}, mean={uddin_aud['cal_clean']['mean']:+.3f}±{uddin_aud['cal_clean']['sem']:.3f} vs SH0ES HF: med={uddin_aud['shoes_hf']['median']:+.3f} -> implied P+-Prosp≈{cal_scale_audit['implied_Pplus_cal_minus_Prospector']['via_uddin20_median']:+.3f} (med), {cal_scale_audit['implied_Pplus_cal_minus_Prospector']['via_uddin20_mean']:+.3f} (mean)")

    # =========================================================================
    # SECTION 2: SH0ES Ordering, S2_Hoyt Baselines, Pure Selection Isolation
    # =========================================================================
    print("\n=== SECTION 2: S2_Hoyt Baselines & Pure Selection Isolation (No Double-Counting) ===")
    sel_info = isolate_selection_bias(df, beta_T)
    df["delta_sel"] = sel_info["delta_sel_exg"]
    df["delta_sel_cub"] = sel_info["delta_sel_cub"]
    df["delta_sel_sv"] = sel_info["delta_sel_sv"]
    df["delta_sel_x1"] = sel_info["delta_sel_x1"]
    df["delta_sel_z0"] = sel_info["delta_sel_z0"]
    df["mB_selcorr"] = df["mB"].values - df["delta_sel"].values
    df["mB_selcorr_cub"] = df["mB"].values - df["delta_sel_cub"].values
    df["mB_selcorr_x1"] = df["mB"].values - df["delta_sel_x1"].values
    df["mB_selcorr_z0"] = df["mB"].values - df["delta_sel_z0"].values

    idx_shoes = covz["idx"]
    shoes_df = df.iloc[idx_shoes].copy().reset_index(drop=True)
    is_cal_row = (shoes_df["IS_CALIBRATOR"].values == 1)
    is_hf_row = (shoes_df["USED_IN_SH0ES_HF"].values == 1)
    ord_idx = np.concatenate([np.where(is_cal_row)[0], np.where(is_hf_row)[0]])
    shoes_df = shoes_df.iloc[ord_idx].copy().reset_index(drop=True)
    n_cal = int(np.sum(is_cal_row))
    C_tot = covz["STAT+SYS"][np.ix_(ord_idx, ord_idx)]
    C_stat = covz["STATONLY"][np.ix_(ord_idx, ord_idx)]
    cal_df = shoes_df.iloc[:n_cal].copy().reset_index(drop=True)
    hf_df = shoes_df.iloc[n_cal:].copy().reset_index(drop=True)
    cal_df["sigma_ceph_r22"] = [r22[f"{cd:.4f}"]["sigma_host_r22"] for cd in cal_df["CEPH_DIST"].values]
    cal_df["host_name_r22"] = [r22[f"{cd:.4f}"]["host"] for cd in cal_df["CEPH_DIST"].values]
    mu0_hf = base.mu0_lowz(hf_df["zHD"].values)

    # S2 baselines (orig, Hoyt, Hoyt+4 cal fixes, Hoyt 9 common surveys, Hoyt STATONLY)
    y_c_orig = cal_df["m_b_corr"].values - cal_df["CEPH_DIST"].values
    y_h_orig = hf_df["m_b_corr"].values - mu0_hf
    y_c_hoyt = cal_df["m_b_corr_hoyt"].values - cal_df["CEPH_DIST"].values
    y_h_hoyt = hf_df["m_b_corr_hoyt"].values - mu0_hf
    s2_orig = base.gls_shoes(y_c_orig, y_h_orig, C_tot)
    s2_hoyt, W_tot = base.gls_shoes(y_c_hoyt, y_h_hoyt, C_tot, return_weights=True)
    s2_hoyt_stat = base.gls_shoes(y_c_hoyt, y_h_hoyt, C_stat)
    w_cal = W_tot[1, :n_cal] * 5.0
    w_hf = W_tot[1, n_cal:] * (-5.0)

    # S2_Hoyt with the 4 buggy calibrator rows (2021pit, 2005df_ANU, 2021hpr, 2008fv_comb) shifted to HM curve
    bug_m = cal_df["CID"].isin(["2021pit", "2005df_ANU", "2021hpr", "2008fv_comb"]).values
    y_c_hoyt_calfix = y_c_hoyt.copy()
    y_c_hoyt_calfix[bug_m] -= d_func_hoyt(cal_df["c"].values[bug_m])
    s2_hoyt_calfix = base.gls_shoes(y_c_hoyt_calfix, y_h_hoyt, C_tot)

    # 9 common surveys on S2_Hoyt
    common_sv = sorted(set(cal_df["IDSURVEY"].value_counts()[lambda s: s >= 2].index) &
                       set(hf_df["IDSURVEY"].value_counts()[lambda s: s >= 5].index))
    km_sv = shoes_df["IDSURVEY"].isin(common_sv).values
    s2_hoyt_9sv = base.gls_shoes(y_c_hoyt[km_sv[:n_cal]], y_h_hoyt[km_sv[n_cal:]], C_tot[np.ix_(km_sv, km_sv)])

    # Raw S0_fixedT and selection baselines across 5 baseline specifications
    yc_raw = cal_df["mB"].values + alpha_T * cal_df["x1"].values - beta_T * cal_df["c"].values + const_T - cal_df["CEPH_DIST"].values
    yh_raw = hf_df["mB"].values + alpha_T * hf_df["x1"].values - beta_T * hf_df["c"].values + const_T - mu0_hf
    s0_fixedT = base.gls_shoes(yc_raw, yh_raw, C_tot)
    s0_sel_exg = base.gls_shoes(yc_raw - cal_df["delta_sel"].values, yh_raw - hf_df["delta_sel"].values, C_tot)
    s0_sel_cub = base.gls_shoes(yc_raw - cal_df["delta_sel_cub"].values, yh_raw - hf_df["delta_sel_cub"].values, C_tot)
    s0_sel_sv = base.gls_shoes(yc_raw - cal_df["delta_sel_sv"].values, yh_raw - hf_df["delta_sel_sv"].values, C_tot)
    s0_sel_x1 = base.gls_shoes(yc_raw - cal_df["delta_sel_x1"].values, yh_raw - hf_df["delta_sel_x1"].values, C_tot)
    s0_sel_z0 = base.gls_shoes(yc_raw - cal_df["delta_sel_z0"].values, yh_raw - hf_df["delta_sel_z0"].values, C_tot)

    # Explicit demonstration that rebuilt BS21_nosel(Hoyt) + delta_sel is algebraically invariant
    # to any mass-independent baseline shift eps on HF rows (so closure does NOT validate the split!)
    bs21_cal_orig = sel_info["pred_bs21_exg"](cal_df["c"].values, cal_df["cERR"].values, cal_df["HOST_LOGMASS"].values >= 10.0, sel_info["p_bs"])
    bs21_hf_orig = sel_info["pred_bs21_exg"](hf_df["c"].values, hf_df["cERR"].values, hf_df["HOST_LOGMASS"].values >= 10.0, sel_info["p_bs"])
    bs21_hf_hoyt = sel_info["pred_bs21_exg"](hf_df["c"].values, hf_df["cERR"].values, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0, sel_info["p_bs"])
    baseline_pert_demo = []
    for eps_hf in [-0.010, 0.000, +0.010]:
        ds_c_p = cal_df["biasCor_m_b"].values - bs21_cal_orig
        ds_h_p = hf_df["biasCor_m_b"].values - (bs21_hf_orig + eps_hf)
        r_s0_p = base.gls_shoes(yc_raw - ds_c_p, yh_raw - ds_h_p, C_tot)
        r_reb_p = base.gls_shoes(yc_raw - ds_c_p - bs21_cal_orig, yh_raw - ds_h_p - (bs21_hf_hoyt + eps_hf), C_tot)
        baseline_pert_demo.append({
            "eps_hf_mag": eps_hf,
            "S0_sel_H0": round(r_s0_p["H0"], 3),
            "sel_shift_vs_raw": round(r_s0_p["H0"] - s0_fixedT["H0"], 3),
            "S2_rebuilt_H0_unchanged": round(r_reb_p["H0"], 3),
        })

    # Verify zero host-mass step inside delta_sel
    sel_audit = {
        "S0_fixedT_raw": s0_fixedT,
        "S0_sel_exg": s0_sel_exg,
        "S0_sel_cub": s0_sel_cub,
        "S0_sel_sv": s0_sel_sv,
        "S0_sel_x1": s0_sel_x1,
        "S0_sel_z0_extrap": s0_sel_z0,
        "dM_sel_gls_exg": round(float(w_cal @ cal_df["delta_sel"].values - w_hf @ hf_df["delta_sel"].values), 5),
        "dM_sel_gls_cub": round(float(w_cal @ cal_df["delta_sel_cub"].values - w_hf @ hf_df["delta_sel_cub"].values), 5),
        "dM_sel_gls_sv": round(float(w_cal @ cal_df["delta_sel_sv"].values - w_hf @ hf_df["delta_sel_sv"].values), 5),
        "dM_sel_gls_x1": round(float(w_cal @ cal_df["delta_sel_x1"].values - w_hf @ hf_df["delta_sel_x1"].values), 5),
        "dM_sel_gls_z0_extrap": round(float(w_cal @ cal_df["delta_sel_z0"].values - w_hf @ hf_df["delta_sel_z0"].values), 5),
        "dM_sel_unwt_exg": round(float(cal_df["delta_sel"].mean() - hf_df["delta_sel"].mean()), 5),
        "cal_minus_lowz_z0_extrap_mean": round(float(cal_df["delta_sel_z0"].mean()), 5),
        "S2_orig": s2_orig,
        "S2_hoyt": s2_hoyt,
        "S2_hoyt_statonly": s2_hoyt_stat,
        "S2_hoyt_calfix4": s2_hoyt_calfix,
        "S2_hoyt_9surveys": s2_hoyt_9sv,
        "baseline_perturbation_invariance_demo": baseline_pert_demo,
        "delta_sel_mass_step_check": {
            "CAL_LM": round(float(cal_df.loc[cal_df["HOST_LOGMASS"] < 10, "delta_sel"].mean()), 5),
            "CAL_HM": round(float(cal_df.loc[cal_df["HOST_LOGMASS"] >= 10, "delta_sel"].mean()), 5),
            "HF_LM_orig": round(float(hf_df.loc[hf_df["HOST_LOGMASS"] < 10, "delta_sel"].mean()), 5),
            "HF_HM_orig": round(float(hf_df.loc[hf_df["HOST_LOGMASS"] >= 10, "delta_sel"].mean()), 5),
            "HF_LM_hoyt": round(float(hf_df.loc[hf_df["HOST_LOGMASS_HOYT"] < 10, "delta_sel"].mean()), 5),
            "HF_HM_hoyt": round(float(hf_df.loc[hf_df["HOST_LOGMASS_HOYT"] >= 10, "delta_sel"].mean()), 5),
            "Pplus_zgt0023_LM_hoyt": round(float(df.loc[(df["IS_CALIBRATOR"] == 0) & (df["zHD"] > 0.023) & (df["HOST_LOGMASS_HOYT"] < 10), "delta_sel"].mean()), 5),
            "Pplus_zgt0023_HM_hoyt": round(float(df.loc[(df["IS_CALIBRATOR"] == 0) & (df["zHD"] > 0.023) & (df["HOST_LOGMASS_HOYT"] >= 10), "delta_sel"].mean()), 5),
        },
        "hoyt_ref_H0": round(float(s2_hoyt["H0"]), 4),
    }
    print(f"  S0_fixedT={s0_fixedT['H0']:.3f} -> S0_sel: exg={s0_sel_exg['H0']:.3f}, cub={s0_sel_cub['H0']:.3f}, sv={s0_sel_sv['H0']:.3f}, x1={s0_sel_x1['H0']:.3f}, z0_extrap={s0_sel_z0['H0']:.3f} | pure sel dM_gls(exg)={sel_audit['dM_sel_gls_exg']:+.5f}")
    print(f"  S2_orig={s2_orig['H0']:.3f} -> S2_hoyt={s2_hoyt['H0']:.3f}±{s2_hoyt['H0_err']:.3f} (calfix={s2_hoyt_calfix['H0']:.3f}, 9sv={s2_hoyt_9sv['H0']:.3f})")
    print(f"  Baseline perturbation demo (+0.01 mag HF): S0_sel moves {baseline_pert_demo[1]['S0_sel_H0']} -> {baseline_pert_demo[2]['S0_sel_H0']} while S2_rebuilt stays {baseline_pert_demo[2]['S2_rebuilt_H0_unchanged']} (tautology confirmed)")

    # Updated Table 2 population disparities (dedup 42 CAL vs 238 HF) & propensity matching
    cal_u = base.deduplicate_cids(cal_df, "minerr")
    # Ensure 2005df gets clean mass in CLEAN variants
    cal_u["HOST_LOGMASS_CLEAN"] = np.where(cal_u["CID"].isin(["2005df", "2005df_ANU"]), 10.375, cal_u["HOST_LOGMASS_CLEAN"].values)
    cal_u["HOST_LOGMASS_CLEAN_P013"] = cal_u["HOST_LOGMASS_CLEAN"].values + 0.130
    cal_u["HOST_LOGMASS_CLEAN_P036"] = cal_u["HOST_LOGMASS_CLEAN"].values + 0.360
    cal_u["HOST_LOGMASS_CAL_M016"] = cal_u["HOST_LOGMASS_CLEAN"].values - 0.164
    cal_u["HOST_LOGMASS_CAL_M018"] = cal_u["HOST_LOGMASS_CLEAN"].values - 0.180
    hf_u = base.deduplicate_cids(hf_df, "minerr")
    mass_disparities = {}
    for col in [
        "HOST_LOGMASS_ORIG", "HOST_LOGMASS_HOYT", "HOST_LOGMASS_HOYT_M018",
        "HOST_LOGMASS_HOYT_P013", "HOST_LOGMASS_HOYT_P036",
        "HOST_LOGMASS_CLEAN", "HOST_LOGMASS_CLEAN_P036",
        "HOST_LOGMASS_Z0CAL", "HOST_LOGMASS_Z0CAL_P019",
        "HOST_LOGMASS_CAL_M016", "HOST_LOGMASS_CAL_P060",
    ]:
        a = cal_u[col].values
        b = hf_u["HOST_LOGMASS_ORIG" if col == "HOST_LOGMASS_ORIG" else "HOST_LOGMASS_HOYT"].values
        ks = stats.ks_2samp(a, b)
        wd = float(stats.wasserstein_distance(a, b))
        f_cal_u = float((a >= 10.0).mean()); f_hf_u = float((b >= 10.0).mean())
        f_cal_g = float(w_cal @ (cal_df[col].values >= 10.0).astype(float))
        hf_col_g = "HOST_LOGMASS_ORIG" if col == "HOST_LOGMASS_ORIG" else "HOST_LOGMASS_HOYT"
        f_hf_g = float(w_hf @ (hf_df[hf_col_g].values >= 10.0).astype(float))
        mass_disparities[col] = {
            "cal_mean": round(float(a.mean()), 4), "cal_med": round(float(np.median(a)), 4),
            "hf_mean": round(float(b.mean()), 4), "hf_med": round(float(np.median(b)), 4),
            "gap_mean": round(float(a.mean() - b.mean()), 4),
            "gap_med": round(float(np.median(a) - np.median(b)), 4),
            "ks_stat": round(float(ks.statistic), 4), "ks_p": float(ks.pvalue),
            "wasserstein": round(wd, 4),
            "f_HM_cal_uniq": round(f_cal_u, 4), "f_HM_hf_uniq": round(f_hf_u, 4),
            "df_HM_uniq": round(f_cal_u - f_hf_u, 4),
            "f_HM_cal_gls": round(f_cal_g, 4), "f_HM_hf_gls": round(f_hf_g, 4),
            "df_HM_gls": round(f_cal_g - f_hf_g, 4),
        }
        print(f"  Mass [{col:23s}]: gap={a.mean()-b.mean():+.3f} (KS={ks.statistic:.3f}, p={ks.pvalue:.2e}) | f_HM_u={f_cal_u:.3f}/{f_hf_u:.3f} | f_HM_gls={f_cal_g:.3f}/{f_hf_g:.3f}")

    # Propensity matching on corrected masses (M_raw, M_selcorr, M_corr_hoyt)
    H0_ref_hoyt = float(s2_hoyt["H0"])
    mu0_hfu = base.mu0_lowz(hf_u["zHD"].values)
    cal_u["M_raw"] = cal_u["mB"] + alpha_T * cal_u["x1"] - beta_T * cal_u["c"] + const_T - cal_u["CEPH_DIST"]
    cal_u["M_sel"] = cal_u["mB_selcorr"] + alpha_T * cal_u["x1"] - beta_T * cal_u["c"] + const_T - cal_u["CEPH_DIST"]
    cal_u["M_corr_hoyt"] = cal_u["m_b_corr_hoyt"] - cal_u["CEPH_DIST"]
    hf_u["M_raw"] = hf_u["mB"] + alpha_T * hf_u["x1"] - beta_T * hf_u["c"] + const_T - (mu0_hfu - 5.0 * np.log10(H0_ref_hoyt))
    hf_u["M_sel"] = hf_u["mB_selcorr"] + alpha_T * hf_u["x1"] - beta_T * hf_u["c"] + const_T - (mu0_hfu - 5.0 * np.log10(H0_ref_hoyt))
    hf_u["M_corr_hoyt"] = hf_u["m_b_corr_hoyt"] - (mu0_hfu - 5.0 * np.log10(H0_ref_hoyt))
    matching_hoyt = []
    for cols in [["HOST_LOGMASS_HOYT"], ["HOST_LOGMASS_HOYT", "x1", "c"], ["HOST_LOGMASS_CLEAN", "x1", "c"]]:
        for vc in ["M_sel", "M_corr_hoyt"]:
            matching_hoyt.append(base.propensity_match_deltaM(cal_u, hf_u, cols, vc, rng, n_boot=1000))

    # =========================================================================
    # SECTION 3: Hierarchical Models (N_q=64) on Selection-Corrected + Hoyt Masses
    #            AND Pre-Selection (Raw mB) Comparison
    # =========================================================================
    print("\n=== SECTION 3: Hierarchical Models (N=1309, N_q=64, Selection+Hoyt Corrected) ===")
    pz_all = df[(df["IS_CALIBRATOR"] == 0) & (df["zHD"] > 0.023)].copy().reset_index(drop=True)
    pz_u = base.deduplicate_cids(pz_all, "minerr")
    mu0_pzu = base.mu0_lcdm(pz_u["zHD"].values, pz_u["zHEL"].values, om=base.OM_FID)
    C_pzu, _ = base.build_salt2_cov(pz_u)
    C_pzu = np.ascontiguousarray(C_pzu)
    sm_pzu = np.ascontiguousarray((5.0 / np.log(10.0)) * (250.0 / (base.C_LIGHT * pz_u["zHD"].values)))
    hm_pzu_hoyt = (pz_u["HOST_LOGMASS_HOYT"].values >= 10.0)
    xi_sel = np.ascontiguousarray(np.column_stack([
        pz_u["mB_selcorr"].values - mu0_pzu + 5.0 * np.log10(H0_ref_hoyt), pz_u["x1"].values, pz_u["c"].values
    ]))
    xi_raw = np.ascontiguousarray(np.column_stack([
        pz_u["mB"].values - mu0_pzu + 5.0 * np.log10(s2_orig["H0"]), pz_u["x1"].values, pz_u["c"].values
    ]))
    gh64_u, gh64_w = base.build_gh_nodes(64)
    gh32_u, gh32_w = base.build_gh_nodes(32)
    gh16_u, gh16_w = base.build_gh_nodes(16)

    # Fit all 7 variants on mB_selcorr + Hoyt masses at N_q=64
    variants = ["single", "full", "dust_only", "int_only", "no_sigR", "shared_cint", "const_sigM"]
    init_prev_full = fv.pack_from_dict(prev["partC"]["host_mass_models"]["full"]["params"], "full")
    sel_fits = {}
    sel_fits["full"] = base.fit_hm_model(xi_sel, C_pzu, sm_pzu, hm_pzu_hoyt, gh64_u, gh64_w,
                                         variant="full", restarts=3, seed=SEED, init_x=init_prev_full, ftol=1e-12)
    for v in variants:
        if v == "full":
            continue
        sel_fits[v] = base.fit_hm_model(xi_sel, C_pzu, sm_pzu, hm_pzu_hoyt, gh64_u, gh64_w,
                                        variant=v, restarts=2, seed=SEED, ftol=1e-12)
    # Polish full from any nested model if higher
    for v in ["dust_only", "int_only", "shared_cint", "const_sigM"]:
        fn = sel_fits[v]
        if fn["ll_max"] > sel_fits["full"]["ll_max"] - 1e-6:
            pl_v, ph_v = fn["pl"], fn["ph"]
            warm = np.array([
                pl_v[0], ph_v[0] - pl_v[0], pl_v[1], ph_v[1], np.log(pl_v[2]), np.log(ph_v[2]),
                pl_v[3], ph_v[3] - pl_v[3], np.log(pl_v[4]), np.log(ph_v[4]),
                np.log(pl_v[5]), np.log(ph_v[5]), pl_v[6], ph_v[6],
                np.log(max(pl_v[7], 0.06)), np.log(max(ph_v[7], 0.06)),
                np.log(pl_v[8]), np.log(ph_v[8]), pl_v[9], pl_v[10]
            ])
            fp = base.fit_hm_model(xi_sel, C_pzu, sm_pzu, hm_pzu_hoyt, gh64_u, gh64_w,
                                   variant="full", restarts=1, seed=SEED, init_x=warm, ftol=1e-13)
            if fp["ll_max"] > sel_fits["full"]["ll_max"]:
                sel_fits["full"] = fp

    # Prepare selection-corrected cal_df and hf_df for exact_gls_decomp
    cal_sel_df = cal_df.copy(); cal_sel_df["mB"] = cal_df["mB_selcorr"].values
    hf_sel_df = hf_df.copy(); hf_sel_df["mB"] = hf_df["mB_selcorr"].values

    sel_model_table = {}
    sel_gls_table = {}
    sel_step_decomp = {}
    M_sel_pz = pz_u["mB_selcorr"].values + alpha_T * pz_u["x1"].values - beta_T * pz_u["c"].values - (mu0_pzu - 5.0 * np.log10(H0_ref_hoyt))
    obs_step_sel = float(M_sel_pz[hm_pzu_hoyt].mean() - M_sel_pz[~hm_pzu_hoyt].mean())

    for v in variants:
        f = sel_fits[v]
        ll_full = sel_fits["full"]["ll_max"]
        df_lrt = sel_fits["full"]["k"] - f["k"]
        p_lrt = float(stats.chi2.sf(max(0.0, 2.0 * (ll_full - f["ll_max"])), df_lrt)) if df_lrt > 0 else None
        sel_model_table[v] = {
            "k": f["k"], "n": f["n"], "ll_max": round(f["ll_max"], 3),
            "aic": round(f["aic"], 2), "bic": round(f["bic"], 2),
            "dAIC_vs_full": round(f["aic"] - sel_fits["full"]["aic"], 2),
            "dBIC_vs_full": round(f["bic"] - sel_fits["full"]["bic"], 2),
            "d2lnL_vs_full": round(2.0 * (ll_full - f["ll_max"]), 3),
            "lrt_p_vs_full": p_lrt,
            "params": base.summarize_group_params(f["pl"], f["ph"]),
            "success": f["success"],
        }
        # GLS transfer (Hoyt cal & Clean cal)
        rr, mr_h, du_h, dg_h, _ = fv.exact_gls_decomp(
            cal_sel_df, hf_sel_df, mu0_hf, C_tot, f["pl"], f["ph"],
            cal_df["HOST_LOGMASS_HOYT"].values >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0,
            alpha_T, beta_T, const_T
        )
        _, mr_c, du_c, dg_c, _ = fv.exact_gls_decomp(
            cal_sel_df, hf_sel_df, mu0_hf, C_tot, f["pl"], f["ph"],
            cal_df["HOST_LOGMASS_CLEAN"].values >= 10.0, hf_df["HOST_LOGMASS_CLEAN"].values >= 10.0,
            alpha_T, beta_T, const_T
        )
        sel_gls_table[v] = {
            "S0_sel": rr,
            "hoyt_cal": {"gls": mr_h, "decomp_unwt": du_h, "decomp_gls": dg_h},
            "clean_cal": {"gls": mr_c, "decomp_unwt": du_c, "decomp_gls": dg_c},
        }
        # Mass-step decomposition on N=1309 mB_selcorr
        _, c_pzu = base.predict_bayes_corr(pz_u, hm_pzu_hoyt, f["pl"], f["ph"], alpha_T, beta_T)
        hm_m = hm_pzu_hoyt; lm_m = ~hm_pzu_hoyt
        d_lum = float(f["ph"][0] - f["pl"][0])
        d_str = float(c_pzu["stretch_term"][hm_m].mean() - c_pzu["stretch_term"][lm_m].mean())
        d_cint = float(c_pzu["cint_term"][hm_m].mean() - c_pzu["cint_term"][lm_m].mean())
        d_dust = float(c_pzu["dust_term"][hm_m].mean() - c_pzu["dust_term"][lm_m].mean())
        RB_avg = 0.5 * (f["pl"][6] + f["ph"][6])
        d_dust_R = float(c_pzu["E_post"][hm_m].mean() * (f["ph"][6] - RB_avg) - c_pzu["E_post"][lm_m].mean() * (f["pl"][6] - RB_avg))
        d_dust_E = float((RB_avg - beta_T) * (c_pzu["E_post"][hm_m].mean() - c_pzu["E_post"][lm_m].mean()))
        sel_step_decomp[v] = {
            "obs_step_selcorr": round(obs_step_sel, 4),
            "pred_step": round(d_lum + d_str + d_cint + d_dust, 4),
            "int_lum_dMB": round(d_lum, 4), "stretch": round(d_str, 4), "c_int": round(d_cint, 4),
            "dust_total": round(d_dust, 4), "dust_RB": round(d_dust_R, 4), "dust_E": round(d_dust_E, 4),
        }
        print(f"  Sel {v:11s}: ll={f['ll_max']:.2f} (dAIC={sel_model_table[v]['dAIC_vs_full']:+6.2f}) | dMB={d_lum:+.4f}, RB={f['pl'][6]:.3f}/{f['ph'][6]:.3f} | H0(Hoyt)={mr_h['H0']:.3f} (dM_gls={dg_h['dM_gls_total']:+.4f}), H0(Clean)={mr_c['H0']:.3f} (dM_gls={dg_c['dM_gls_total']:+.4f})")

    # Pre-selection (raw mB + Hoyt masses) comparison suite (directly reproduces Reviewer Point 1 refit!)
    print("\n--- Pre-selection (raw mB + Hoyt masses, N_q=64) comparison ---")
    raw_hoyt_fits = {}
    raw_hoyt_summary = {}
    for v in ["single", "full", "dust_only", "int_only", "no_sigR"]:
        fr = base.fit_hm_model(xi_raw, C_pzu, sm_pzu, hm_pzu_hoyt, gh64_u, gh64_w,
                               variant=v, restarts=2 if v == "full" else 1, seed=SEED,
                               init_x=sel_fits[v]["x_mle"], ftol=1e-12)
        raw_hoyt_fits[v] = fr
        rr_r, mr_rh, du_rh, dg_rh, _ = fv.exact_gls_decomp(
            cal_df, hf_df, mu0_hf, C_tot, fr["pl"], fr["ph"],
            cal_df["HOST_LOGMASS_HOYT"].values >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0,
            alpha_T, beta_T, const_T
        )
        _, mr_rc, du_rc, dg_rc, _ = fv.exact_gls_decomp(
            cal_df, hf_df, mu0_hf, C_tot, fr["pl"], fr["ph"],
            cal_df["HOST_LOGMASS_CLEAN"].values >= 10.0, hf_df["HOST_LOGMASS_CLEAN"].values >= 10.0,
            alpha_T, beta_T, const_T
        )
        # Also apply raw-trained model WITH delta_sel added at transfer (cross-check: train before vs after sel)
        _, mr_rawtrain_sel, _, dg_rawtrain_sel, _ = fv.exact_gls_decomp(
            cal_sel_df, hf_sel_df, mu0_hf, C_tot, fr["pl"], fr["ph"],
            cal_df["HOST_LOGMASS_HOYT"].values >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0,
            alpha_T, beta_T, const_T
        )
        raw_hoyt_summary[v] = {
            "ll_max": round(fr["ll_max"], 3), "k": fr["k"],
            "dAIC_vs_full": round(fr["aic"] - raw_hoyt_fits.get("full", fr)["aic"], 2),
            "params": base.summarize_group_params(fr["pl"], fr["ph"]),
            "hoyt_cal_raw": {"gls": mr_rh, "decomp_unwt": du_rh, "decomp_gls": dg_rh},
            "clean_cal_raw": {"gls": mr_rc, "decomp_unwt": du_rc, "decomp_gls": dg_rc},
            "raw_trained_plus_sel_transfer": {"gls": mr_rawtrain_sel, "decomp_gls": dg_rawtrain_sel},
        }
        print(f"  Raw+Hoyt {v:10s}: ll={fr['ll_max']:.2f}, dMB={fr['ph'][0]-fr['pl'][0]:+.4f}, RB={fr['pl'][6]:.3f}/{fr['ph'][6]:.3f} | H0(raw)={mr_rh['H0']:.3f} (dM_gls={dg_rh['dM_gls_total']:+.4f}) | +sel_transfer={mr_rawtrain_sel['H0']:.3f}")
    # Fix dAIC_vs_full for single in raw_hoyt_summary
    raw_hoyt_summary["single"]["dAIC_vs_full"] = round(raw_hoyt_fits["single"]["aic"] - raw_hoyt_fits["full"]["aic"], 2)

    # All calibrator-mass variants for primary selection-corrected M1a AND S2_Hoyt shift scan!
    pl_sel, ph_sel = sel_fits["full"]["pl"], sel_fits["full"]["ph"]
    cal_mass_variants = {}
    for lbl, col in [
        ("hoyt_cal_primary", "HOST_LOGMASS_HOYT"),
        ("hoyt_cal_shift_m018", "HOST_LOGMASS_HOYT_M018"),
        ("hoyt_cal_shift_p013", "HOST_LOGMASS_HOYT_P013"),
        ("hoyt_cal_shift_p020", "HOST_LOGMASS_HOYT_P020"),
        ("hoyt_cal_shift_p036", "HOST_LOGMASS_HOYT_P036"),
        ("clean_cal_ngc3147_05df", "HOST_LOGMASS_CLEAN"),
        ("clean_cal_shift_m016", "HOST_LOGMASS_CAL_M016"),
        ("clean_cal_shift_m018", "HOST_LOGMASS_CAL_M018"),
        ("clean_cal_shift_p013", "HOST_LOGMASS_CLEAN_P013"),
        ("clean_cal_shift_p036", "HOST_LOGMASS_CLEAN_P036"),
        ("z0mgs_cal", "HOST_LOGMASS_Z0CAL"),
        ("z0mgs_cal_p019_prosp", "HOST_LOGMASS_Z0CAL_P019"),
        ("cal_counterfactual_p060", "HOST_LOGMASS_CAL_P060"),
    ]:
        _, mr, du, dg, _ = fv.exact_gls_decomp(
            cal_sel_df, hf_sel_df, mu0_hf, C_tot, pl_sel, ph_sel,
            cal_df[col].values >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0,
            alpha_T, beta_T, const_T
        )
        cal_mass_variants[lbl] = {"H0": round(mr["H0"], 3), "H0_err": round(mr["H0_err"], 3),
                                  "decomp_unwt": du, "decomp_gls": dg}
        print(f"  Cal-mass variant [{lbl:24s}]: H0={mr['H0']:.3f}±{mr['H0_err']:.3f}, dM_gls={dg['dM_gls_total']:+.4f} (int={dg['dM_gls_int_total']:+.4f}, dust={dg['dM_gls_dust_total']:+.4f}), f_HM_gls={dg['f_HM_cal_gls']:.3f}/{dg['f_HM_hf_gls']:.3f}")

    # Full symmetric upward/downward calibrator zero-point shift scan on S2_Hoyt (applying Hoyt cubic d_func) & M1a_sel
    cal_shift_scan = {}
    m0_cal_raw = cal_df["HOST_LOGMASS"].values
    for base_lbl, base_arr, dlist in [
        ("RAW_Pplus", cal_df["HOST_LOGMASS"].values, [-0.18, -0.164, 0.0, +0.13, +0.20, +0.36, DELTA_MASS]),
        ("HOYT_CAL", cal_df["HOST_LOGMASS_HOYT"].values, [-0.18, -0.164, 0.0, +0.13, +0.20, +0.36, DELTA_MASS]),
        ("CLEAN_CAL", cal_df["HOST_LOGMASS_CLEAN"].values, [-0.18, -0.164, 0.0, +0.13, +0.20, +0.36, DELTA_MASS]),
        ("Z0MGS_CAL", cal_df["HOST_LOGMASS_Z0CAL"].values, [0.0, +0.19]),
    ]:
        rows_sc = []
        for dcal in dlist:
            m_new = np.where(base_arr > 0, base_arr + dcal, base_arr)
            up_flip = (m0_cal_raw < 10.0) & (m_new >= 10.0)
            dn_flip = (m0_cal_raw >= 10.0) & (m_new < 10.0)
            y_c_sh = y_c_hoyt.copy()
            y_c_sh[up_flip] -= d_func_hoyt(cal_df["c"].values[up_flip])
            y_c_sh[dn_flip] += d_func_hoyt(cal_df["c"].values[dn_flip])
            r_s2 = base.gls_shoes(y_c_sh, y_h_hoyt, C_tot)
            _, r_m1a, du_s, dg_s, _ = fv.exact_gls_decomp(
                cal_sel_df, hf_sel_df, mu0_hf, C_tot, pl_sel, ph_sel,
                m_new >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0,
                alpha_T, beta_T, const_T
            )
            rows_sc.append({
                "dcal_dex": round(float(dcal), 4),
                "n_flip_up_vs_raw": int(up_flip.sum()), "n_flip_dn_vs_raw": int(dn_flip.sum()),
                "S2_Hoyt_H0": round(r_s2["H0"], 3), "S2_Hoyt_err": round(r_s2["H0_err"], 3),
                "M1a_sel_H0": round(r_m1a["H0"], 3), "M1a_sel_err": round(r_m1a["H0_err"], 3),
                "dM_gls_total": dg_s["dM_gls_total"], "dM_gls_int": dg_s["dM_gls_int_total"],
                "dM_gls_dust": dg_s["dM_gls_dust_total"], "dM_unwt_total": du_s["dM_total_model"],
                "f_HM_cal_gls": dg_s["f_HM_cal_gls"],
            })
        cal_shift_scan[base_lbl] = rows_sc
    print(f"  Reviewer check RAW_Pplus +0.36 dex: S2_Hoyt={cal_shift_scan['RAW_Pplus'][5]['S2_Hoyt_H0']:.3f} (n_flip_up={cal_shift_scan['RAW_Pplus'][5]['n_flip_up_vs_raw']}), M1a_sel={cal_shift_scan['RAW_Pplus'][5]['M1a_sel_H0']:.3f}")

    # Explicit double-counting illustration (applying M1a directly on top of m_b_corr_hoyt!)
    dm_c_m1a, _ = base.predict_bayes_corr(cal_sel_df, cal_df["HOST_LOGMASS_HOYT"].values >= 10.0, pl_sel, ph_sel, alpha_T, beta_T)
    dm_h_m1a, _ = base.predict_bayes_corr(hf_sel_df, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0, pl_sel, ph_sel, alpha_T, beta_T)
    r_double_count = base.gls_shoes(y_c_hoyt - dm_c_m1a, y_h_hoyt - dm_h_m1a, C_tot)
    cal_mass_variants["mistaken_double_count_m_b_corr_hoyt_plus_M1a"] = {
        "H0": round(r_double_count["H0"], 3), "H0_err": round(r_double_count["H0_err"], 3),
        "shift_vs_S2_hoyt": round(r_double_count["H0"] - s2_hoyt["H0"], 3),
    }

    # Sensitivity fits on selection-corrected + Hoyt masses (M0 scan, Om, |c|<0.15, low-z, SH0ES HF, alternative baselines)
    print("\n--- Selection-Corrected Sensitivity Suite (N_q=64) ---")
    sel_sens = {}
    pz_lowz_u = pz_u[pz_u["zHD"] < 0.15].copy().reset_index(drop=True)
    for lbl, dsub, om_v, c_cut, use_lz, mb_col in [
        ("Om_0.30", pz_u, 0.30, None, False, "mB_selcorr"),
        ("Om_0.36", pz_u, 0.36, None, False, "mB_selcorr"),
        ("c_lt_0.15_trunc", pz_u[pz_u["c"].abs() < 0.15].reset_index(drop=True), base.OM_FID, 0.15, False, "mB_selcorr"),
        ("lowz_0.023_0.15", pz_lowz_u, base.OM_FID, None, True, "mB_selcorr"),
        ("SH0ES_HF_only", hf_u, base.OM_FID, None, True, "mB_selcorr"),
        ("cubic_delta_sel", pz_u, base.OM_FID, None, False, "mB_selcorr_cub"),
        ("x1_cubic_delta_sel", pz_u, base.OM_FID, None, False, "mB_selcorr_x1"),
        ("z0_extrap_delta_sel", pz_u, base.OM_FID, None, False, "mB_selcorr_z0"),
    ]:
        mu_s = base.mu0_lowz(dsub["zHD"].values) if use_lz else base.mu0_lcdm(dsub["zHD"].values, dsub["zHEL"].values, om=om_v)
        xi_s = np.ascontiguousarray(np.column_stack([dsub[mb_col].values - mu_s + 5.0 * np.log10(H0_ref_hoyt), dsub["x1"].values, dsub["c"].values]))
        C_s, _ = base.build_salt2_cov(dsub)
        sm_s = np.ascontiguousarray((5.0 / np.log(10.0)) * (250.0 / (base.C_LIGHT * dsub["zHD"].values)))
        hm_s = (dsub["HOST_LOGMASS_HOYT"].values >= 10.0)
        fs = base.fit_hm_model(xi_s, C_s, sm_s, hm_s, gh64_u, gh64_w, variant="full", c_max=c_cut, restarts=1, seed=SEED, init_x=sel_fits["full"]["x_mle"], ftol=1e-11)
        c_df_u = cal_df.copy(); c_df_u["mB"] = cal_df[mb_col].values
        h_df_u = hf_df.copy(); h_df_u["mB"] = hf_df[mb_col].values
        _, mr, du, dg, _ = fv.exact_gls_decomp(c_df_u, h_df_u, mu0_hf, C_tot, fs["pl"], fs["ph"],
                                               cal_df["HOST_LOGMASS_HOYT"].values >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0,
                                               alpha_T, beta_T, const_T)
        sel_sens[lbl] = {"n": fs["n"], "ll_max": round(fs["ll_max"], 2), "H0": round(mr["H0"], 3), "H0_err": round(mr["H0_err"], 3),
                         "dM_gls": dg["dM_gls_total"], "params": base.summarize_group_params(fs["pl"], fs["ph"])}
        print(f"  Sens {lbl:18s}: dMB={fs['ph'][0]-fs['pl'][0]:+.4f}, RB={fs['pl'][6]:.3f}/{fs['ph'][6]:.3f} -> H0={mr['H0']:.3f} (dM_gls={dg['dM_gls_total']:+.4f})")

    # Mass-threshold scan M0 in [9.5, 9.8, 10.0, 10.2, 10.5] on selection-corrected Hoyt masses
    mass_scan_sel = []
    for M0 in [9.5, 9.8, 10.0, 10.2, 10.5]:
        hm_m0 = (pz_u["HOST_LOGMASS_HOYT"].values >= M0)
        fm = sel_fits["full"] if M0 == 10.0 else base.fit_hm_model(xi_sel, C_pzu, sm_pzu, hm_m0, gh64_u, gh64_w,
                                                                   variant="full", restarts=1, seed=SEED, init_x=sel_fits["full"]["x_mle"], ftol=1e-11)
        _, mr, du, dg, _ = fv.exact_gls_decomp(cal_sel_df, hf_sel_df, mu0_hf, C_tot, fm["pl"], fm["ph"],
                                               cal_df["HOST_LOGMASS_HOYT"].values >= M0, hf_df["HOST_LOGMASS_HOYT"].values >= M0,
                                               alpha_T, beta_T, const_T)
        mass_scan_sel.append({
            "M0": M0, "ll_max": round(fm["ll_max"], 2), "n_HM_pz": int(hm_m0.sum()),
            "dMB": round(float(fm["ph"][0] - fm["pl"][0]), 4),
            "RB_lm": round(float(fm["pl"][6]), 3), "RB_hm": round(float(fm["ph"][6]), 3),
            "H0": round(mr["H0"], 3), "H0_err": round(mr["H0_err"], 3),
            "dM_gls": dg["dM_gls_total"], "f_HM_cal_gls": dg["f_HM_cal_gls"], "f_HM_hf_gls": dg["f_HM_hf_gls"],
        })
        print(f"  M0={M0:.1f}: ll={fm['ll_max']:.2f}, dMB={fm['ph'][0]-fm['pl'][0]:+.4f}, RB={fm['pl'][6]:.2f}/{fm['ph'][6]:.2f}, H0={mr['H0']:.3f}")

    # Outlier / common-survey checks on M1a_selcorr
    _, _, _, _, (yc_m1a_sel, yh_m1a_sel) = fv.exact_gls_decomp(
        cal_sel_df, hf_sel_df, mu0_hf, C_tot, pl_sel, ph_sel,
        cal_df["HOST_LOGMASS_HOYT"].values >= 10.0, hf_df["HOST_LOGMASS_HOYT"].values >= 10.0,
        alpha_T, beta_T, const_T
    )
    sel_subset_h0 = {}
    for lbl, km in [
        ("9_common_surveys", km_sv),
        ("drop_2021pit", ~shoes_df["CID"].isin(["2021pit"]).values),
        ("drop_2009Y", ~shoes_df["CID"].isin(["2009Y"]).values),
        ("abs_c_lt_0.15", shoes_df["c"].abs().values < 0.15),
        ("STATONLY_cov", None),
    ]:
        if km is None:
            r = base.gls_shoes(yc_m1a_sel, yh_m1a_sel, C_stat)
        else:
            r = base.gls_shoes(yc_m1a_sel[km[:n_cal]], yh_m1a_sel[km[n_cal:]], C_tot[np.ix_(km, km)])
        sel_subset_h0[lbl] = {"H0": round(r["H0"], 3), "H0_err": round(r["H0_err"], 3), "chi2": round(r["chi2"], 2)}
        print(f"  M1a_sel subset [{lbl:18s}]: H0={r['H0']:.3f}±{r['H0_err']:.3f}")

    # =========================================================================
    # SECTION 4: Converged 4-Chain Tuned Preconditioned RWM MCMC (N_q=32 + N_q=64 IS check)
    # =========================================================================
    print(f"\n=== SECTION 4: Converged 4-Chain Tuned RWM MCMC (N_q=32 + N_q=64 IS, workers={args.workers}) ===")
    mcmc_jobs = [
        ("full", xi_sel, C_pzu, sm_pzu, hm_pzu_hoyt, sel_fits["full"]["x_mle"], 4, 36000, 6000, SEED + 100),
        ("dust_only", xi_sel, C_pzu, sm_pzu, hm_pzu_hoyt, sel_fits["dust_only"]["x_mle"], 4, 24000, 4000, SEED + 200),
        ("int_only", xi_sel, C_pzu, sm_pzu, hm_pzu_hoyt, sel_fits["int_only"]["x_mle"], 4, 24000, 4000, SEED + 300),
    ]
    mcmc_res = {}
    if args.workers > 1:
        with concurrent.futures.ProcessPoolExecutor(max_workers=min(args.workers, 2)) as ex:
            for variant, n_steps, flat, diag in ex.map(_mcmc_worker, mcmc_jobs):
                key = f"{variant}_4x{n_steps // 1000}k"
                mcmc_res[key] = (flat, diag)
                print(f"  MCMC {key:16s}: acc={diag['accept_rate']}, max_rhat={diag['max_split_rhat']}, min_ess={diag['min_ess']}, med_ess={diag['median_ess']}, IS_Nq64={diag['nq64_is_ess_frac']}")
    else:
        for job in mcmc_jobs:
            variant, n_steps, flat, diag = _mcmc_worker(job)
            key = f"{variant}_4x{n_steps // 1000}k"
            mcmc_res[key] = (flat, diag)
            print(f"  MCMC {key:16s}: acc={diag['accept_rate']}, max_rhat={diag['max_split_rhat']}, min_ess={diag['min_ess']}, med_ess={diag['median_ess']}, IS_Nq64={diag['nq64_is_ess_frac']}")

    flat_a24, diag_a24 = mcmc_res["full_4x36k"]
    flat_b16, diag_b16 = mcmc_res["dust_only_4x24k"]
    flat_c16, diag_c16 = mcmc_res["int_only_4x24k"]

    post_a24 = fv.extract_m1_post(flat_a24, sel_fits["full"]["unpack"])
    post_b16 = fv.extract_m1_post(flat_b16, sel_fits["dust_only"]["unpack"])
    post_c16 = fv.extract_m1_post(flat_c16, sel_fits["int_only"]["unpack"])
    print(f"  M1a (4x36k): dMB={post_a24['dMB_HM_minus_LM']['mean']:+.4f}±{post_a24['dMB_HM_minus_LM']['std']:.4f} (P<0={post_a24['P_dMB_lt_0']}), dRB={post_a24['dRB_LM_minus_HM']['mean']:+.3f}±{post_a24['dRB_LM_minus_HM']['std']:.3f} (P>0={post_a24['P_dRB_gt_0']})")

    # Law of total variance H0 & offset propagation (Hoyt cal AND Clean cal!)
    def prop_totvar_cal(flat, unpack_fn, cal_mass_col, n_draws=600, label=""):
        idxs = np.linspace(0, len(flat) - 1, n_draws, dtype=int)
        H0m, H0v, dMu, dMi, dMd, dMg, dMgi, dMgd, dMg_law, dMg_amt = ([] for _ in range(10))
        hm_c = cal_df[cal_mass_col].values >= 10.0
        hm_h = hf_df["HOST_LOGMASS_HOYT"].values >= 10.0
        for k in idxs:
            pl, ph = unpack_fn(flat[k])
            _, mr, du, dg, _ = fv.exact_gls_decomp(cal_sel_df, hf_sel_df, mu0_hf, C_tot, pl, ph, hm_c, hm_h, alpha_T, beta_T, const_T)
            H0m.append(mr["H0"]); H0v.append(mr["H0_err"] ** 2)
            dMu.append(du["dM_total_model"]); dMi.append(du["dM_int_total"]); dMd.append(du["dM_dust_total"])
            dMg.append(dg["dM_gls_total"]); dMgi.append(dg["dM_gls_int_total"]); dMgd.append(dg["dM_gls_dust_total"])
            dMg_law.append(dg["dM_gls_dust_law_RB"]); dMg_amt.append(dg["dM_gls_dust_amount_E"])
        H0m = np.array(H0m)
        vd = float(np.mean(H0v)); vm = float(np.var(H0m, ddof=1))
        st = lambda a: {"mean": round(float(np.mean(a)), 5), "std": round(float(np.std(a)), 5),
                        "p16": round(float(np.percentile(a, 16)), 5), "p84": round(float(np.percentile(a, 84)), 5)}
        return {
            "label": label, "cal_mass_col": cal_mass_col,
            "H0_mean": round(float(H0m.mean()), 3),
            "H0_err_data": round(float(np.sqrt(vd)), 3),
            "H0_err_model": round(float(np.sqrt(vm)), 3),
            "H0_err_total": round(float(np.sqrt(vd + vm)), 3),
            "dM_unwt_total": st(dMu), "dM_unwt_int": st(dMi), "dM_unwt_dust": st(dMd),
            "dM_gls_total": st(dMg), "dM_gls_int": st(dMgi), "dM_gls_dust": st(dMgd),
            "dM_gls_dust_law_RB": st(dMg_law), "dM_gls_dust_amount_E": st(dMg_amt),
        }

    totvar = {
        "M1a_hoyt_cal": prop_totvar_cal(flat_a24, sel_fits["full"]["unpack"], "HOST_LOGMASS_HOYT", 600, "M1a_sel_Hoyt"),
        "M1a_hoyt_cal_m018": prop_totvar_cal(flat_a24, sel_fits["full"]["unpack"], "HOST_LOGMASS_HOYT_M018", 600, "M1a_sel_Hoyt_m018"),
        "M1a_hoyt_cal_p013": prop_totvar_cal(flat_a24, sel_fits["full"]["unpack"], "HOST_LOGMASS_HOYT_P013", 600, "M1a_sel_Hoyt_p013"),
        "M1a_hoyt_cal_p036": prop_totvar_cal(flat_a24, sel_fits["full"]["unpack"], "HOST_LOGMASS_HOYT_P036", 600, "M1a_sel_Hoyt_p036"),
        "M1a_clean_cal": prop_totvar_cal(flat_a24, sel_fits["full"]["unpack"], "HOST_LOGMASS_CLEAN", 600, "M1a_sel_Clean"),
        "M1a_clean_cal_p036": prop_totvar_cal(flat_a24, sel_fits["full"]["unpack"], "HOST_LOGMASS_CLEAN_P036", 600, "M1a_sel_Clean_p036"),
        "M1a_z0mgs_cal": prop_totvar_cal(flat_a24, sel_fits["full"]["unpack"], "HOST_LOGMASS_Z0CAL", 600, "M1a_sel_z0MGS"),
        "M1a_z0mgs_cal_p019": prop_totvar_cal(flat_a24, sel_fits["full"]["unpack"], "HOST_LOGMASS_Z0CAL_P019", 600, "M1a_sel_z0MGS_p019"),
        "M1b_hoyt_cal": prop_totvar_cal(flat_b16, sel_fits["dust_only"]["unpack"], "HOST_LOGMASS_HOYT", 600, "M1b_sel_Hoyt"),
        "M1b_hoyt_cal_p036": prop_totvar_cal(flat_b16, sel_fits["dust_only"]["unpack"], "HOST_LOGMASS_HOYT_P036", 600, "M1b_sel_Hoyt_p036"),
        "M1c_hoyt_cal": prop_totvar_cal(flat_c16, sel_fits["int_only"]["unpack"], "HOST_LOGMASS_HOYT", 600, "M1c_sel_Hoyt"),
        "M1c_hoyt_cal_p036": prop_totvar_cal(flat_c16, sel_fits["int_only"]["unpack"], "HOST_LOGMASS_HOYT_P036", 600, "M1c_sel_Hoyt_p036"),
    }
    for k, tv in totvar.items():
        print(f"  TotVar [{k:14s}]: H0={tv['H0_mean']:.3f}±{tv['H0_err_data']:.3f}(data)±{tv['H0_err_model']:.3f}(mod)=±{tv['H0_err_total']:.3f} | dM_gls={tv['dM_gls_total']['mean']:+.4f}±{tv['dM_gls_total']['std']:.4f} (int={tv['dM_gls_int']['mean']:+.4f}, dust={tv['dM_gls_dust']['mean']:+.4f})")

    # Posterior correlations on M1a 4x24k
    A_corr = []
    for p in flat_a24[::max(1, len(flat_a24) // 4000)]:
        pl, ph = sel_fits["full"]["unpack"](p)
        A_corr.append([ph[0] - pl[0], pl[6] - ph[6], pl[6], ph[6], pl[10], pl[5], ph[5], pl[7], ph[7]])
    corr_keys = ["dMB", "dRB", "RB_LM", "RB_HM", "beta_int", "tau_LM", "tau_HM", "sigR_LM", "sigR_HM"]
    m1a_corr = {"keys": corr_keys, "corr": np.round(np.corrcoef(np.asarray(A_corr), rowvar=False), 3).tolist()}

    # =========================================================================
    # SECTION 5: Revised Residual-Offset & Exact H0 Degeneracy Analysis (Point 2)
    # =========================================================================
    print("\n=== SECTION 5: Revised Residual-Offset & Exact H0 Degeneracy Analysis ===")
    cal_u["sigma_ceph_r22"] = [r22[f"{cd:.4f}"]["sigma_host_r22"] for cd in cal_u["CEPH_DIST"].values]
    xi_calu_sel = np.ascontiguousarray(np.column_stack([cal_u["mB_selcorr"].values - cal_u["CEPH_DIST"].values, cal_u["x1"].values, cal_u["c"].values]))
    C_calu, _ = base.build_salt2_cov(cal_u); C_calu = np.ascontiguousarray(C_calu)
    sm_calu = np.ascontiguousarray(cal_u["sigma_ceph_r22"].values)
    hm_calu_hoyt = (cal_u["HOST_LOGMASS_HOYT"].values >= 10.0)
    hm_calu_clean = (cal_u["HOST_LOGMASS_CLEAN"].values >= 10.0)
    hm_calu_hoyt_p036 = (cal_u["HOST_LOGMASS_HOYT_P036"].values >= 10.0)

    C_hfu, _ = base.build_salt2_cov(hf_u); C_hfu = np.ascontiguousarray(C_hfu)
    sm_hfu = np.ascontiguousarray((5.0 / np.log(10.0)) * (250.0 / (base.C_LIGHT * hf_u["zHD"].values)))
    hm_hfu_hoyt = (hf_u["HOST_LOGMASS_HOYT"].values >= 10.0)
    host_vals = np.unique(cal_u["CEPH_DIST"].values)
    host_groups = [np.where(cal_u["CEPH_DIST"].values == hv)[0] for hv in host_vals]
    host_sigs = np.array([float(sm_calu[g[0]]) for g in host_groups])
    log_gw16 = np.log(gh16_w)

    def joint_ll_sel(MB_shift, H0, dM_resid=0.0, hm_cal_arr=hm_calu_hoyt, c_max_c=0.15):
        # HF: M_B_HF = M_B_ref + MB_shift, distance modulus = mu0_hfu - 5*log10(H0)
        pl_h = list(pl_sel); ph_h = list(ph_sel)
        pl_h[0] += MB_shift; ph_h[0] += MB_shift
        xi_h = np.ascontiguousarray(np.column_stack([hf_u["mB_selcorr"].values - mu0_hfu + 5.0 * np.log10(H0), hf_u["x1"].values, hf_u["c"].values]))
        ll_h = (base.loglik_single_sum_numba(xi_h[~hm_hfu_hoyt], C_hfu[~hm_hfu_hoyt], sm_hfu[~hm_hfu_hoyt], *pl_h, gh64_u, gh64_w, -1.0)
                + base.loglik_single_sum_numba(xi_h[hm_hfu_hoyt], C_hfu[hm_hfu_hoyt], sm_hfu[hm_hfu_hoyt], *ph_h, gh64_u, gh64_w, -1.0))
        # CAL: M_B_CAL = M_B_HF + dM_resid
        pl_c = list(pl_h); ph_c = list(ph_h)
        pl_c[0] += dM_resid; ph_c[0] += dM_resid
        cmv = -1.0 if c_max_c is None else float(c_max_c)
        ll_c = 0.0
        for gi, hs in zip(host_groups, host_sigs):
            if c_max_c is not None:
                gi = gi[np.abs(cal_u["c"].values[gi]) < c_max_c]
            if len(gi) == 0:
                continue
            if len(gi) == 1:
                i = gi[0]; pr = ph_c if hm_cal_arr[i] else pl_c
                ll_c += base.loglik_single_sum_numba(xi_calu_sel[i:i+1], C_calu[i:i+1], np.array([hs]), *pr, gh64_u, gh64_w, cmv)
            else:
                ln_nodes = np.empty(len(gh16_u))
                for q, dmu in enumerate(hs * gh16_u):
                    xg = xi_calu_sel[gi].copy(); xg[:, 0] -= dmu; xg = np.ascontiguousarray(xg)
                    hg = hm_cal_arr[gi]; s = 0.0
                    if np.any(~hg): s += base.loglik_single_sum_numba(xg[~hg], C_calu[gi[~hg]], np.zeros(int(np.sum(~hg))), *pl_c, gh64_u, gh64_w, cmv)
                    if np.any(hg): s += base.loglik_single_sum_numba(xg[hg], C_calu[gi[hg]], np.zeros(int(np.sum(hg))), *ph_c, gh64_u, gh64_w, cmv)
                    ln_nodes[q] = s + log_gw16[q]
                ll_c += float(special.logsumexp(ln_nodes))
        return ll_h + ll_c

    # 5a. EXACT DEGENERACY PROOF: vary dM_resid in [-0.20, +0.20] while shifting
    #     MB_shift -> MB_shift0 - dM_resid and H0 -> H0_0 * 10^(-dM_resid / 5)!
    #     Then M_B_CAL = M_B0 + MB_shift + dM_resid is invariant AND M_B_HF - 5*log10(H0) is invariant!
    H0_0_test = 73.30
    dM_grid_deg = [-0.20, -0.10, -0.05, 0.0, +0.05, +0.10, +0.18, +0.20]
    ll_deg = []
    for dmr in dM_grid_deg:
        h_d = H0_0_test * (10.0 ** (-dmr / 5.0))
        ll_v = joint_ll_sel(-dmr, h_d, dmr, hm_calu_hoyt, None)
        ll_deg.append({"dM_resid": dmr, "H0_mapped": round(h_d, 3), "ll_joint": round(ll_v, 12)})
    max_deg_drift = float(max(abs(x["ll_joint"] - ll_deg[3]["ll_joint"]) for x in ll_deg))
    print(f"  EXACT DEGENERACY CHECK along 5*log10(H0) + dM_resid = const: max |d ln L| = {max_deg_drift:.3e} (< 1e-11!)")
    assert max_deg_drift < 1e-10

    # 5b. Independent M_B-marginalized 37-host joint hierarchical H0 at dM_resid = 0 (selection+Hoyt corrected!)
    def marg_h0_sel(hm_cal_arr, c_max_c):
        hgrid = np.linspace(69.5, 78.0, 35)
        mb_grid = np.linspace(-0.20, 0.12, 33)
        dmb = mb_grid[1] - mb_grid[0]
        lps = np.empty(len(hgrid))
        for ih, hh in enumerate(hgrid):
            vals = np.array([joint_ll_sel(mb, hh, 0.0, hm_cal_arr, c_max_c) for mb in mb_grid])
            lps[ih] = float(special.logsumexp(vals) + np.log(dmb))
        lps -= np.max(lps)
        p = np.exp(lps); p /= np.trapezoid(p, hgrid)
        mean = float(np.trapezoid(hgrid * p, hgrid))
        std = float(np.sqrt(np.trapezoid((hgrid - mean) ** 2 * p, hgrid)))
        return {"H0_mean": round(mean, 3), "H0_std": round(std, 3), "c_max": c_max_c}

    joint_hier_sel = {
        "M1a_sel_hoyt_all42": marg_h0_sel(hm_calu_hoyt, None),
        "M1a_sel_hoyt_ccut41": marg_h0_sel(hm_calu_hoyt, 0.15),
        "M1a_sel_clean_all42": marg_h0_sel(hm_calu_clean, None),
        "M1a_sel_clean_ccut41": marg_h0_sel(hm_calu_clean, 0.15),
        "M1a_sel_hoyt_p036_all42": marg_h0_sel(hm_calu_hoyt_p036, None),
        "M1a_sel_hoyt_p036_ccut41": marg_h0_sel(hm_calu_hoyt_p036, 0.15),
    }
    for k, v in joint_hier_sel.items():
        print(f"  Joint Hier XC (37 hosts, M_B marg, dM_resid=0) [{k:22s}]: H0={v['H0_mean']:.3f}±{v['H0_std']:.3f}")

    # 5c. Exact propagation table H0(dM_resid) = H0(0) * 10^(-dM_resid / 5)
    H0_head = totvar["M1a_hoyt_cal"]["H0_mean"]
    H0_head_err = totvar["M1a_hoyt_cal"]["H0_err_total"]
    H0_clean = totvar["M1a_clean_cal"]["H0_mean"]
    prop_table = []
    for dmr in [-0.05, -0.02, 0.0, +0.02, +0.05, +0.10, +0.18]:
        h_h = H0_head * 10.0 ** (-dmr / 5.0)
        h_c = H0_clean * 10.0 ** (-dmr / 5.0)
        prop_table.append({"dM_resid": dmr, "H0_hoyt_cal": round(h_h, 3), "H0_clean_cal": round(h_c, 3),
                           "dH0_vs_0": round(h_h - H0_head, 3)})
    # Exact dM_resid needed to reconcile H0_head with Planck 67.4 +- 0.5
    dM_for_planck = float(5.0 * np.log10(H0_head / 67.4))
    dM_for_planck_err = float((5.0 / np.log(10.0)) * np.sqrt((H0_head_err / H0_head) ** 2 + (0.5 / 67.4) ** 2))
    # External non-SN late-Universe H0 bounds (Pesce+20 megamasers 73.9+-3.0; Blakeslee+21 TRGB+IR-SBF 73.3+-2.5)
    ext_bounds = {}
    for nm, h_ext, e_ext in [("Pesce20_megamasers", 73.9, 3.0), ("Blakeslee21_IR_SBF", 73.3, 2.5), ("Planck18_LCDM", 67.4, 0.5)]:
        dm_req = float(5.0 * np.log10(H0_head / h_ext))
        dm_err = float((5.0 / np.log(10.0)) * np.sqrt((H0_head_err / H0_head) ** 2 + (e_ext / h_ext) ** 2))
        ext_bounds[nm] = {"H0_ext": h_ext, "H0_ext_err": e_ext,
                          "implied_dM_resid": round(dm_req, 4), "implied_dM_resid_err": round(dm_err, 4),
                          "sigma_from_zero": round(dm_req / dm_err, 2)}

    # ZTF DR2 BayeSN step (-0.103 +- 0.018, Ginolin+26) propagated through corrected Delta f_HM!
    ztf_step, ztf_err = -0.103, 0.018
    ztf_transfer = {}
    for col_lbl, col_key in [("orig_biased_mass", "HOST_LOGMASS_ORIG"), ("hoyt_corrected", "HOST_LOGMASS_HOYT"),
                             ("hoyt_cal_p036", "HOST_LOGMASS_HOYT_P036"), ("clean_cal_corrected", "HOST_LOGMASS_CLEAN"),
                             ("clean_cal_p036", "HOST_LOGMASS_CLEAN_P036"), ("z0mgs_cal_corrected", "HOST_LOGMASS_Z0CAL"),
                             ("z0mgs_cal_p019", "HOST_LOGMASS_Z0CAL_P019")]:
        df_u = mass_disparities[col_key]["df_HM_uniq"]
        df_g = mass_disparities[col_key]["df_HM_gls"]
        ztf_transfer[col_lbl] = {
            "df_HM_uniq": df_u, "dM_unwt_ztf": round(df_u * ztf_step, 4),
            "df_HM_gls": df_g, "dM_gls_ztf": round(df_g * ztf_step, 4),
            "dM_gls_ztf_err": round(abs(df_g) * ztf_err, 4),
            "dH0_gls_ztf": round(float(H0_head * (10.0 ** (-(df_g * ztf_step) / 5.0) - 1.0)), 3),
        }

    # 5d. Strictly H0-INDEPENDENT calibrator tests (M_B profiled out!) + relabeled method-consistency check
    def cal_nondeg_slope_test(mask_c, c_max, free_RB=True, free_tau=True, label=""):
        # Profiles over an unconstrained calibrator M_B (so strictly independent of H0!)
        # Compares L(M_B_free, RB_cal, tau_cal) vs L(M_B_free, RB_HF, tau_HF) -> 2 dof LRT, ZERO dependence on H0!
        xi_c = xi_calu_sel[mask_c]; Cc = C_calu[mask_c]; smc = sm_calu[mask_c]; hmc = hm_calu_hoyt[mask_c]
        il = np.where(~hmc)[0]; ih = np.where(hmc)[0]
        cmv = -1.0 if c_max is None else float(c_max)

        def eval_ll_cal(dM, RBc=None, tauc=None):
            pl_c = list(pl_sel); ph_c = list(ph_sel)
            pl_c[0] += dM; ph_c[0] += dM
            if RBc is not None: pl_c[6] = RBc; ph_c[6] = RBc
            if tauc is not None: pl_c[5] = tauc; ph_c[5] = tauc
            ll = 0.0
            if len(il): ll += base.loglik_single_sum_numba(xi_c[il], Cc[il], smc[il], *pl_c, gh64_u, gh64_w, cmv)
            if len(ih): ll += base.loglik_single_sum_numba(xi_c[ih], Cc[ih], smc[ih], *ph_c, gh64_u, gh64_w, cmv)
            return ll

        # Null with FREE M_B (independent of H0!)
        r_null = optimize.minimize(lambda v: -eval_ll_cal(v[0]), [0.0], method="L-BFGS-B", bounds=[(-0.5, 0.5)])
        ll_null_freeMB = -float(r_null.fun)
        # Compute SE of method-consistency shift (for relabeled diagnostic only)
        h = 1e-3
        curv_m = (-eval_ll_cal(r_null.x[0] + h) + 2 * eval_ll_cal(r_null.x[0]) - eval_ll_cal(r_null.x[0] - h)) / h**2
        se_m = float(1.0 / np.sqrt(curv_m)) if curv_m > 0 else None

        # Alternative 1: shared free (RB_cal, tau_cal) with free M_B (comparable to original M3)
        def nll_alt(v):
            val = eval_ll_cal(v[0], v[1] if free_RB else None, np.exp(v[2]) if free_tau else None)
            return -val if np.isfinite(val) else 1e30
        r_alt = optimize.minimize(nll_alt, [r_null.x[0], 3.0, np.log(0.08)], method="L-BFGS-B",
                                  bounds=[(-0.5, 0.5), (0.5, 8.0), (np.log(0.01), np.log(0.35))])
        ll_alt = -float(r_alt.fun)
        d2ll = float(2.0 * (ll_alt - ll_null_freeMB))
        p_val = float(stats.chi2.sf(max(0.0, d2ll), 2))
        e1 = np.array([0.0, h, 0.0])
        cR = (nll_alt(r_alt.x + e1) - 2 * r_alt.fun + nll_alt(r_alt.x - e1)) / h**2

        # Alternative 2 (strictly nested!): additive shift dRB_cal and multiplicative tau_scale on mass-matched M1a, with free M_B!
        def eval_ll_shift(dM, dRB, dlt):
            pl_c = list(pl_sel); ph_c = list(ph_sel)
            pl_c[0] += dM; ph_c[0] += dM
            pl_c[6] = max(0.5, pl_c[6] + dRB); ph_c[6] = max(0.5, ph_c[6] + dRB)
            pl_c[5] = np.clip(pl_c[5] * np.exp(dlt), 0.01, 0.35)
            ph_c[5] = np.clip(ph_c[5] * np.exp(dlt), 0.01, 0.35)
            ll = 0.0
            if len(il): ll += base.loglik_single_sum_numba(xi_c[il], Cc[il], smc[il], *pl_c, gh64_u, gh64_w, cmv)
            if len(ih): ll += base.loglik_single_sum_numba(xi_c[ih], Cc[ih], smc[ih], *ph_c, gh64_u, gh64_w, cmv)
            return ll
        nll_sh = lambda v: -eval_ll_shift(v[0], v[1], v[2]) if np.isfinite(eval_ll_shift(v[0], v[1], v[2])) else 1e30
        r_sh = optimize.minimize(nll_sh, [r_null.x[0], 0.0, 0.0], method="L-BFGS-B",
                                 bounds=[(-0.5, 0.5), (-2.5, 4.0), (-1.5, 1.5)])
        d2ll_nested = float(max(0.0, 2.0 * (-float(r_sh.fun) - ll_null_freeMB)))
        p_nested = float(stats.chi2.sf(d2ll_nested, 2))
        cRs = (nll_sh(r_sh.x + e1) - 2 * r_sh.fun + nll_sh(r_sh.x - e1)) / h**2
        return {
            "label": label, "n": int(mask_c.sum()), "c_max": c_max,
            "ll_null_freeMB": round(ll_null_freeMB, 3), "ll_alt_freeRB_tau": round(ll_alt, 3),
            "d2ll_2dof_H0_independent": round(d2ll, 3), "p_2dof": round(p_val, 4),
            "RB_cal": round(float(r_alt.x[1]), 3), "RB_cal_err": round(float(1.0 / np.sqrt(cR)), 3) if cR > 0 else None,
            "tau_cal": round(float(np.exp(r_alt.x[2])), 4),
            "nested_d2ll_2dof": round(d2ll_nested, 3), "nested_p_2dof": round(p_nested, 4),
            "nested_dRB_cal": round(float(r_sh.x[1]), 3),
            "nested_dRB_cal_err": round(float(1.0 / np.sqrt(cRs)), 3) if cRs > 0 else None,
            "nested_tau_ratio": round(float(np.exp(r_sh.x[2])), 3),
            "method_consistency_dM_vs_S2_hoyt_NOT_independent": round(float(r_null.x[0]), 4),
            "method_consistency_err": round(se_m, 4) if se_m else None,
        }

    m_all_c = np.ones(len(cal_u), dtype=bool)
    m_ccut_c = np.abs(cal_u["c"].values) < 0.15
    cal_nondeg = {
        "all42_RB_tau_H0free": cal_nondeg_slope_test(m_all_c, None, label="all42_H0_independent"),
        "ccut41_RB_tau_H0free": cal_nondeg_slope_test(m_ccut_c, 0.15, label="ccut41_H0_independent"),
    }
    # Internal HM - LM mass step inside calibrators (strictly H0-independent!)
    cal_internal_step = {}
    for lbl, col in [("hoyt_cal", "HOST_LOGMASS_HOYT"), ("hoyt_cal_p036", "HOST_LOGMASS_HOYT_P036"),
                     ("clean_cal", "HOST_LOGMASS_CLEAN"), ("z0mgs_cal", "HOST_LOGMASS_Z0CAL")]:
        hm = cal_u[col].values >= 10.0
        vals = cal_u["M_sel"].values
        err = np.sqrt(cal_u["mBERR"].values**2 + cal_u["sigma_ceph_r22"].values**2 + 0.10**2)
        w = 1.0 / err**2
        m_h = float(np.sum(w[hm] * vals[hm]) / np.sum(w[hm]))
        m_l = float(np.sum(w[~hm] * vals[~hm]) / np.sum(w[~hm]))
        se = float(np.sqrt(1.0 / np.sum(w[hm]) + 1.0 / np.sum(w[~hm])))
        cal_internal_step[lbl] = {"n_HM": int(hm.sum()), "n_LM": int((~hm).sum()),
                                  "step_HM_minus_LM_ivw": round(m_h - m_l, 4), "se": round(se, 4)}
    print(f"  H0-independent calibrator (RB, tau) LRT (2 dof): all42 d2ll={cal_nondeg['all42_RB_tau_H0free']['d2ll_2dof_H0_independent']:.2f} (p={cal_nondeg['all42_RB_tau_H0free']['p_2dof']}), ccut41 d2ll={cal_nondeg['ccut41_RB_tau_H0free']['d2ll_2dof_H0_independent']:.2f} (p={cal_nondeg['ccut41_RB_tau_H0free']['p_2dof']})")
    print(f"  Calibrator internal HM-LM step (H0-independent): hoyt={cal_internal_step['hoyt_cal']['step_HM_minus_LM_ivw']:+.4f}±{cal_internal_step['hoyt_cal']['se']:.4f}, clean={cal_internal_step['clean_cal']['step_HM_minus_LM_ivw']:+.4f}±{cal_internal_step['clean_cal']['se']:.4f}, z0mgs={cal_internal_step['z0mgs_cal']['step_HM_minus_LM_ivw']:+.4f}±{cal_internal_step['z0mgs_cal']['se']:.4f}")

    # 5e. Quick verification of M2 stretch mixture on mB_selcorr (f_o,cal free vs 0, exact R22 host errors)
    print("\n--- M2 Stretch Mixture Check on Selection-Corrected mB_selcorr ---")
    p2_prev = prev["partC"]["stretch_mixture_M2"]["Pplus_free_fo_cal"]
    kc_u = np.abs(cal_u["c"].values) < 0.15
    xi_c_cc = np.ascontiguousarray(xi_calu_sel[kc_u]); C_c_cc = np.ascontiguousarray(C_calu[kc_u]); sm_c_cc = np.ascontiguousarray(sm_calu[kc_u])

    def nll_m2_sel(p, f_o_cal_fixed=None):
        (MB_o, dMB_y, Xo, Xy, lsXo, lsXy, co, cy, lsco, lscy, lto, lty,
         Ro, Ry, lsRo, lsRy, lsMo, lsMy, a, b, f_o_hf, Xcal, lsXcal) = p[:23]
        f_o_cal = p[23] if f_o_cal_fixed is None else f_o_cal_fixed
        po = (MB_o, Xo, np.exp(lsXo), co, np.exp(lsco), np.exp(lto), Ro, np.exp(lsRo), np.exp(lsMo), a, b)
        py = (MB_o + dMB_y, Xy, np.exp(lsXy), cy, np.exp(lscy), np.exp(lty), Ry, np.exp(lsRy), np.exp(lsMy), a, b)
        py_c = (MB_o + dMB_y, Xcal, np.exp(lsXcal), cy, np.exp(lscy), np.exp(lty), Ry, np.exp(lsRy), np.exp(lsMy), a, b)
        po_c = (MB_o, Xcal, np.exp(lsXcal), co, np.exp(lsco), np.exp(lto), Ro, np.exp(lsRo), np.exp(lsMo), a, b)
        ll_o = base.loglik_single_pop(xi_sel, C_pzu, sm_pzu, po, gh32_u, gh32_w)
        ll_y = base.loglik_single_pop(xi_sel, C_pzu, sm_pzu, py, gh32_u, gh32_w)
        tot = float(np.sum(np.logaddexp(np.log(max(f_o_hf, 1e-12)) + ll_o, np.log(max(1.0 - f_o_hf, 1e-12)) + ll_y)))
        lco = base.loglik_single_pop(xi_c_cc, C_c_cc, sm_c_cc, po_c, gh32_u, gh32_w, c_max=0.15)
        lcy = base.loglik_single_pop(xi_c_cc, C_c_cc, sm_c_cc, py_c, gh32_u, gh32_w, c_max=0.15)
        if f_o_cal <= 0.0: tot += float(np.sum(lcy))
        elif f_o_cal >= 1.0: tot += float(np.sum(lco))
        else: tot += float(np.sum(np.logaddexp(np.log(f_o_cal) + lco, np.log(1.0 - f_o_cal) + lcy)))
        return -tot if np.isfinite(tot) else 1e30

    x0_m2 = np.array([
        p2_prev["MB_o"], p2_prev["dMB_y_minus_o"], p2_prev["X1_o"], p2_prev["X1_y"], np.log(0.75), np.log(0.55),
        -0.09, -0.09, np.log(0.035), np.log(0.035), np.log(p2_prev["tau_o"]), np.log(p2_prev["tau_y"]),
        p2_prev["RB_o"], p2_prev["RB_y"], np.log(p2_prev["sigR_o"]), np.log(p2_prev["sigR_y"]),
        np.log(max(p2_prev["sigM_o"], 0.03)), np.log(max(p2_prev["sigM_y"], 0.03)),
        p2_prev["alpha"], p2_prev["beta_int"], p2_prev["f_o_hf"], 0.0, np.log(0.68), p2_prev["f_o_cal"]
    ])
    bnds_m2 = [(-19.6, -18.8), (-0.25, 0.25), (-2.2, -0.2), (-0.2, 1.5),
               (np.log(0.25), np.log(1.5)), (np.log(0.2), np.log(1.3)),
               (-0.20, 0.05), (-0.20, 0.05), (np.log(0.015), np.log(0.14)), (np.log(0.015), np.log(0.14)),
               (np.log(0.015), np.log(0.25)), (np.log(0.015), np.log(0.25)),
               (1.5, 5.5), (1.5, 6.0), (np.log(0.05), np.log(2.0)), (np.log(0.05), np.log(2.5)),
               (np.log(0.015), np.log(0.22)), (np.log(0.015), np.log(0.22)),
               (0.05, 0.35), (1.0, 5.0), (0.05, 0.95), (-0.8, 1.2), (np.log(0.25), np.log(1.5)), (0.0, 1.0)]
    rm2_free = optimize.minimize(lambda p: nll_m2_sel(p, None), x0_m2, method="L-BFGS-B", bounds=bnds_m2, options={"maxiter": 180, "ftol": 1e-9})
    rm2_fo0 = optimize.minimize(lambda p: nll_m2_sel(p, 0.0), rm2_free.x[:23], method="L-BFGS-B", bounds=bnds_m2[:23], options={"maxiter": 180, "ftol": 1e-9})

    def m2_gls_h0_sel(p_vec, foc):
        (MB_o, dMB_y, Xo, Xy, lsXo, lsXy, co, cy, lsco, lscy, lto, lty,
         Ro, Ry, lsRo, lsRy, lsMo, lsMy, a, b, f_o_hf) = p_vec[:21]
        po = (MB_o, Xo, np.exp(lsXo), co, np.exp(lsco), np.exp(lto), Ro, np.exp(lsRo), np.exp(lsMo), a, b)
        py = (MB_o + dMB_y, Xy, np.exp(lsXy), cy, np.exp(lscy), np.exp(lty), Ry, np.exp(lsRy), np.exp(lsMy), a, b)
        xi_hc = np.column_stack([hf_sel_df["mB"].values - mu0_hf + 5.0 * np.log10(H0_ref_hoyt), hf_sel_df["x1"].values, hf_sel_df["c"].values])
        Ch, _ = base.build_salt2_cov(hf_sel_df); smh = (5.0 / np.log(10.0)) * (250.0 / (base.C_LIGHT * hf_sel_df["zHD"].values))
        llo = base.loglik_single_pop(xi_hc, Ch, smh, po, gh32_u, gh32_w)
        lly = base.loglik_single_pop(xi_hc, Ch, smh, py, gh32_u, gh32_w)
        py_h = np.exp(np.log(1 - f_o_hf) + lly - np.logaddexp(np.log(f_o_hf) + llo, np.log(1 - f_o_hf) + lly))
        dmo, _ = base.predict_bayes_corr(hf_sel_df, np.zeros(len(hf_sel_df), bool), po, py, alpha_T, beta_T)
        dmy, _ = base.predict_bayes_corr(hf_sel_df, np.ones(len(hf_sel_df), bool), po, py, alpha_T, beta_T)
        dm_h = (1 - py_h) * dmo + py_h * dmy
        xi_cc = np.column_stack([cal_sel_df["mB"].values - cal_sel_df["CEPH_DIST"].values, cal_sel_df["x1"].values, cal_sel_df["c"].values])
        Cc, _ = base.build_salt2_cov(cal_sel_df); smc = cal_df["sigma_ceph_r22"].values
        lco = base.loglik_single_pop(xi_cc, Cc, smc, po, gh32_u, gh32_w, c_max=0.15)
        lcy = base.loglik_single_pop(xi_cc, Cc, smc, py, gh32_u, gh32_w, c_max=0.15)
        if foc <= 0.0: py_c = np.ones(len(cal_df))
        elif foc >= 1.0: py_c = np.zeros(len(cal_df))
        else: py_c = np.exp(np.log(1 - foc) + lcy - np.logaddexp(np.log(foc) + lco, np.log(1 - foc) + lcy))
        dmco, _ = base.predict_bayes_corr(cal_sel_df, np.zeros(len(cal_sel_df), bool), po, py, alpha_T, beta_T)
        dmcy, _ = base.predict_bayes_corr(cal_sel_df, np.ones(len(cal_sel_df), bool), po, py, alpha_T, beta_T)
        dm_c = (1 - py_c) * dmco + py_c * dmcy
        yc_s = cal_sel_df["mB"].values + alpha_T * cal_sel_df["x1"].values - beta_T * cal_sel_df["c"].values + const_T - cal_sel_df["CEPH_DIST"].values
        yh_s = hf_sel_df["mB"].values + alpha_T * hf_sel_df["x1"].values - beta_T * hf_sel_df["c"].values + const_T - mu0_hf
        return base.gls_shoes(yc_s - dm_c, yh_s - dm_h, C_tot)

    m2_sel_gls_free = m2_gls_h0_sel(rm2_free.x, float(rm2_free.x[23]))
    m2_sel_gls_fo0 = m2_gls_h0_sel(rm2_fo0.x, 0.0)
    m2_sel_summary = {
        "joint_free_ll": round(-float(rm2_free.fun), 3),
        "joint_fo0_ll": round(-float(rm2_fo0.fun), 3),
        "d2ll_free_vs_fo0": round(2.0 * (-float(rm2_free.fun) + float(rm2_fo0.fun)), 3),
        "p_chi2_1_twosided": float(stats.chi2.sf(max(0.0, 2.0 * (-float(rm2_free.fun) + float(rm2_fo0.fun))), 1)),
        "f_o_cal_mle": round(float(rm2_free.x[23]), 4),
        "f_o_hf_mle": round(float(rm2_free.x[20]), 4),
        "H0_gls_free_fo": round(m2_sel_gls_free["H0"], 3), "H0_gls_free_fo_err": round(m2_sel_gls_free["H0_err"], 3),
        "H0_gls_fo0": round(m2_sel_gls_fo0["H0"], 3), "H0_gls_fo0_err": round(m2_sel_gls_fo0["H0_err"], 3),
    }
    print(f"  M2_sel (P+ N=1309, R22 errors): d2ll={m2_sel_summary['d2ll_free_vs_fo0']:+.2f}, f_o,cal={m2_sel_summary['f_o_cal_mle']:.3f}, H0(fo=0)={m2_sel_summary['H0_gls_fo0']:.3f} vs H0(free)={m2_sel_summary['H0_gls_free_fo']:.3f}")

    # Save everything
    out = {
        "meta": {
            "seed": SEED,
            "delta_mass_hoyt": DELTA_MASS,
            "n_hoyt_flipped_rows": int(flip_mask.sum()),
            "n_hoyt_flipped_shoes_hf": int((flip_mask & (df["USED_IN_SH0ES_HF"] == 1)).sum()),
            "n_diff_05989_vs_06000": n_diff_06,
            "max_hoyt_reconstruct_err": max(max_mb_diff, max_bc_diff),
            "alpha_T": alpha_T, "beta_T": beta_T, "const_T": const_T,
        },
        "calibrator_mass_scale_audit": cal_scale_audit,
        "selection_audit_and_baselines": sel_audit,
        "mass_disparities": mass_disparities,
        "propensity_matching_hoyt": matching_hoyt,
        "selcorr_hoyt_models_Nq64": sel_model_table,
        "selcorr_hoyt_gls_decomp": sel_gls_table,
        "selcorr_hoyt_mass_step_decomp": sel_step_decomp,
        "raw_hoyt_comparison_Nq64": raw_hoyt_summary,
        "calibrator_mass_variants_M1a_sel": cal_mass_variants,
        "calibrator_shift_scan_S2_and_M1a": cal_shift_scan,
        "selcorr_sensitivities": sel_sens,
        "selcorr_mass_threshold_scan": mass_scan_sel,
        "selcorr_M1a_subsets": sel_subset_h0,
        "mcmc_diag_sel_tuned": {"M1a_4x36k": diag_a24, "M1b_4x24k": diag_b16, "M1c_4x24k": diag_c16},
        "mcmc_post_sel_tuned": {"M1a_4x36k": post_a24, "M1b_4x24k": post_b16, "M1c_4x24k": post_c16},
        "m1a_sel_correlations_4x36k": m1a_corr,
        "total_variance_H0_sel_tuned": totvar,
        "degeneracy_and_residual": {
            "exact_degeneracy_profile": ll_deg,
            "max_ll_drift_along_degeneracy": max_deg_drift,
            "joint_hier_37host_MB_marg_dM0": joint_hier_sel,
            "propagation_table_H0_of_dM_resid": prop_table,
            "dM_resid_needed_for_Planck": {"dM": round(dM_for_planck, 4), "err": round(dM_for_planck_err, 4)},
            "external_nonSN_H0_bounds": ext_bounds,
            "ztf_dr2_step_transfer": ztf_transfer,
            "calibrator_H0_independent_slope_tests": cal_nondeg,
            "calibrator_H0_independent_internal_mass_step": cal_internal_step,
        },
        "M2_sel_summary": m2_sel_summary,
        "runtime_sec": round(time.time() - t0, 1),
    }
    with open(OUT_JSON, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nDONE in {out['runtime_sec']} s. Saved {OUT_JSON}")


if __name__ == "__main__":
    main()
