#!/usr/bin/env python3
"""Master reproducible analysis script for PC-007591:
'Is late-time structure growth suppressed at a LambdaCDM expansion history?'

Runs strictly on 1 CPU core (<3 GB RAM). Reproduces:
  1. Validation & cross-checks (ACT DR6, DESI Table 11, ShapeFit Taylor, KiDS-Legacy PeeE, RK45 ODE)
  2. Forensic audit & 2M++ covariance ladder on NHW23 / ACT DR6 20-pt f*sigma_8 compilation
  3. Growth-factor normalization audit (a=1 vs physical early-time a_star = 0.01)
  4. Full 7D converged MCMC joint constraints on gamma with independent DESI DR1 PV,
     DESI DR1 ShapeFit+BAO, DESI DR2 BAO, BOSS/eBOSS DR16 BAO+RSD, CMB primary + lensing
     (Planck+ACT DR6, WMAP+ACT DR6), KiDS-Legacy PeeE (168-pt), and DES Y6 3x2pt
  5. Complete numerical & MCMC convergence tables (one resolution beyond what is relied on)
"""
import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
DATA = os.path.join(HERE, "data")
CACHE = os.environ.get("PC007591_CACHE") or (
    os.path.join(os.environ["TMPDIR"], "PC-007591")
    if os.environ.get("TMPDIR")
    else os.path.join(HERE, ".cache")
)
os.makedirs(CACHE, exist_ok=True)

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.stats import gaussian_kde, norm

from cosmo_lib import (
    C_KMS,
    DESIDR1ShapeFit,
    GaussianBAO,
    KiDSLegacyBandpowers,
    NHW23_PTS_20,
    OM_NU_H2,
    RAD_COEFF,
    bao_distances_vec,
    compute_AL_eff_grid,
    growth_gr_exact_ode,
    growth_lnD_and_f,
    growth_lnD_and_f_vec,
)

# ---------- Utilities ----------

def weighted_stats(x, w, g0=0.55, prior_width=2.0):
    w = np.asarray(w, dtype=np.float64)
    w = w / np.sum(w)
    mu = float(np.sum(w * x))
    sd = float(np.sqrt(np.sum(w * (x - mu)**2)))
    ess = float(1.0 / np.sum(w**2))
    idx = np.argsort(x)
    cdf = np.cumsum(w[idx])
    q16, q50, q84 = [float(v) for v in np.interp([0.15865, 0.5, 0.84135], cdf, x[idx])]
    p_le = float(np.sum(w[x <= g0]))
    p_tail = min(p_le, 1.0 - p_le)
    if p_tail == 0.0:
        sig = np.inf if q50 > g0 else -np.inf
    else:
        sig = float(norm.isf(p_tail))
        if q50 < g0:
            sig = -sig
    # Savage-Dickey log10 BF_10 = -log10(p(g0|d) / p_prior(g0)), prior = 1/prior_width
    # Subsample up to 20k weighted draws for fast KDE
    rng = np.random.default_rng(42)
    n_sub = min(20000, len(x))
    sel = rng.choice(len(x), size=n_sub, replace=True, p=w)
    xs = x[sel]
    kde = gaussian_kde(xs, bw_method="silverman")
    p_post = float(kde.evaluate([g0])[0])
    p_prior = 1.0 / prior_width
    log10_bf10 = float(np.log10(p_prior / max(p_post, 1e-30)))
    return dict(
        mean=mu, std=sd, med=q50, ep=q84 - q50, em=q50 - q16,
        ess=ess, p_le_055=p_le, sigma_from_055=sig, log10_bf10=log10_bf10,
    )


def split_rhat(chains):
    """Gelman-Rubin split R-hat across M chains of shape (M, N, D)."""
    M, N, D = chains.shape
    half = N // 2
    spl = np.concatenate([chains[:, :half, :], chains[:, half:2*half, :]], axis=0)  # (2M, half, D)
    m = spl.shape[0]
    n = spl.shape[1]
    means = spl.mean(axis=1)
    vars_ = spl.var(axis=1, ddof=1)
    W = vars_.mean(axis=0)
    B = n * means.var(axis=0, ddof=1)
    var_hat = ((n - 1.0) / n) * W + (1.0 / n) * B
    return np.sqrt(np.where(W > 0, var_hat / W, 1.0))


def batch_ess(chains, n_blocks=20):
    """Conservative block-means ESS across M chains of shape (M, N) for 1D parameter."""
    M, N = chains.shape
    bs = N // n_blocks
    bmeans = chains[:, :n_blocks*bs].reshape(M, n_blocks, bs).mean(axis=2)
    var_tot = chains.var(ddof=1)
    var_b = bmeans.var(ddof=1)
    if var_b <= 0:
        return float(M * N)
    tau = max(1.0, bs * var_b / var_tot)
    return float(M * N / tau)


def make_surrogates():
    z = np.load(os.path.join(DATA, "camb_surrogates.npz"))
    c_rd, c_s8 = z["c_rd"], z["c_s8"]
    def rd_fn(ob, oc):
        X = np.column_stack([np.ones_like(ob), np.log(ob), np.log(oc),
                             np.log(ob)**2, np.log(oc)**2, np.log(ob)*np.log(oc)])
        return np.exp(X @ c_rd)
    def s8_fn(ob, oc, h, la, ns):
        X = np.column_stack([np.ones_like(ob), np.log(ob), np.log(oc), np.log(h), la, ns,
                             np.log(ob)**2, np.log(oc)**2, np.log(h)**2, ns**2,
                             np.log(ob)*np.log(oc), np.log(oc)*np.log(h), np.log(oc)*ns, np.log(h)*ns])
        return np.exp(X @ c_s8)
    return rd_fn, s8_fn


def build_AL_interps():
    z = np.load(os.path.join(DATA, "AL_eff_tables.npz"))
    om_g, g_g = z["om_g"], z["g_g"]
    return {
        "a1": RegularGridInterpolator((om_g, g_g), z["AL_a1"], method="cubic", bounds_error=False, fill_value=None),
        "astar": RegularGridInterpolator((om_g, g_g), z["AL_astar"], method="cubic", bounds_error=False, fill_value=None),
    }


def build_or_load_kids_spline(kl, norm_name, n_om=7, n_s8=7, n_g=11, n_z_lim=60,
                              ia_prior="broad", dmo_only=False, tag=""):
    fname = os.path.join(CACHE, f"kids_spline_{norm_name}_{n_om}x{n_s8}x{n_g}_nz{n_z_lim}_{ia_prior}_dmo{int(dmo_only)}{tag}.npz")
    if os.path.exists(fname):
        z = np.load(fname)
        return RegularGridInterpolator((z["om_g"], z["s8_g"], z["g_g"]), z["ll"],
                                       method="cubic", bounds_error=False, fill_value=None)
    om_g = np.linspace(0.255, 0.345, n_om)
    s8_g = np.linspace(0.755, 0.855, n_s8)
    g_g = np.linspace(0.0, 2.0, n_g)
    ll = np.empty((n_om, n_s8, n_g), dtype=np.float64)
    ob0, h0, ns0 = 0.02257 / (0.6828**2), 0.6828, 0.974
    t0 = time.time()
    for i, om in enumerate(om_g):
        for j, s8 in enumerate(s8_g):
            for k, gam in enumerate(g_g):
                ll[i, j, k] = kl.logL_marg(om, ob0, h0, ns0, s8, gamma=gam, norm=norm_name,
                                           n_z_lim=n_z_lim, ia_prior=ia_prior, dmo_only=dmo_only)
    np.savez(fname, om_g=om_g, s8_g=s8_g, g_g=g_g, ll=ll)
    print(f"  [built {os.path.basename(fname)} in {time.time()-t0:.1f}s]")
    return RegularGridInterpolator((om_g, s8_g, g_g), ll, method="cubic", bounds_error=False, fill_value=None)


# ---------- 7D MCMC Sampler ----------

def run_mcmc_7d(logpost_fn, init_mu, init_cov, n_chains=4, n_burn=10000, n_prod=50000,
                g_bounds=(0.0, 2.0), seed=12345, adapt_pilot=6000):
    """Vectorized-over-chains Random-Walk Metropolis-Hastings in 7D:
    theta = [ombh2, omch2, H0, logA, ns, tau, gamma0].
    Uses a pilot burn-in to tune the proposal covariance, then runs n_chains
    independent Markov chains of (n_burn + n_prod) steps each.
    """
    rng = np.random.default_rng(seed)
    D = 7
    scale = 2.38 / np.sqrt(D)

    def step_block(cur, cur_lp, L_prop, n_steps):
        tr = np.empty((n_steps, n_chains, D), dtype=np.float64)
        lps = np.empty((n_steps, n_chains), dtype=np.float64)
        acc = np.zeros(n_chains, dtype=np.int64)
        # Pre-generate standard normals in batches of 500 for vector speed
        bs = 500
        for s0 in range(0, n_steps, bs):
            nb = min(bs, n_steps - s0)
            Z = rng.standard_normal((nb, n_chains, D)) @ L_prop.T
            U = np.log(rng.random((nb, n_chains)))
            for t in range(nb):
                prop = cur + Z[t]
                prop_lp = logpost_fn(prop)
                accept = U[t] < (prop_lp - cur_lp)
                cur = np.where(accept[:, None], prop, cur)
                cur_lp = np.where(accept, prop_lp, cur_lp)
                acc += accept
                tr[s0 + t] = cur
                lps[s0 + t] = cur_lp
        return cur, cur_lp, tr, lps, acc / n_steps

    # Init near init_mu with small jitter
    L0 = np.linalg.cholesky(init_cov + np.diag([1e-12]*D))
    cur = init_mu[None, :] + 0.3 * rng.standard_normal((n_chains, D)) @ L0.T
    cur[:, 6] = np.clip(cur[:, 6], g_bounds[0] + 0.05, g_bounds[1] - 0.05)
    cur_lp = logpost_fn(cur)
    # Retry any -inf init
    for c in range(n_chains):
        while not np.isfinite(cur_lp[c]):
            cur[c] = init_mu + 0.1 * (L0 @ rng.standard_normal(D))
            cur[c, 6] = np.clip(cur[c, 6], max(g_bounds[0]+0.05, 0.3), min(g_bounds[1]-0.05, 0.9))
            cur_lp[c] = logpost_fn(cur[c:c+1])[0]

    # Pilot to adapt proposal covariance
    cur, cur_lp, tr_p, _, acc_p = step_block(cur, cur_lp, scale * L0, adapt_pilot)
    flat_p = tr_p[adapt_pilot // 3:].reshape(-1, D)
    cov_p = np.cov(flat_p.T)
    L_p = np.linalg.cholesky(cov_p + 1e-14 * np.eye(D))
    # Adjust scale slightly toward ~0.23-0.30 acceptance
    mean_acc = float(acc_p.mean())
    if mean_acc < 0.15:
        scale *= 0.65
    elif mean_acc > 0.40:
        scale *= 1.35

    # Clean burn-in with fixed proposal, then production
    cur, cur_lp, _, _, _ = step_block(cur, cur_lp, scale * L_p, n_burn)
    cur, cur_lp, tr, lps, acc = step_block(cur, cur_lp, scale * L_p, n_prod)
    # Return chains shaped (n_chains, n_prod, D)
    chains = np.transpose(tr, (1, 0, 2))
    rhat = split_rhat(chains)
    ess_g = batch_ess(chains[:, :, 6])
    return chains, float(acc.mean()), float(rhat.max()), ess_g


def summarize_chains(chains, rd_fn, s8_fn, norm_name, g_bounds=(0.0, 2.0), label="", rhat_max=1.0, ess_g=0.0, acc=0.0):
    flat = chains.reshape(-1, 7)
    ob, oc, H0, la, ns, tau, gam = flat.T
    h = H0 / 100.0
    om0 = (ob + oc + OM_NU_H2) / h**2
    s8_gr = s8_fn(ob, oc, h, la, ns)
    # Physical S8(z=0, gamma)
    if norm_name == "a1":
        s8_0 = s8_gr
    else:
        # Subsample 20k for fast exact D_gamma(0)/D_GR(0)
        rng = np.random.default_rng(7)
        sel = rng.choice(len(flat), size=min(25000, len(flat)), replace=False)
        drel0, _ = growth_lnD_and_f_vec([0.0], om0[sel], gam[sel], n_grid=500, norm="astar")
        s8_0 = s8_gr[sel] * drel0[:, 0]
        om0_s = om0[sel]
        S8_0 = s8_0 * np.sqrt(om0_s / 0.3)
    if norm_name == "a1":
        S8_0 = s8_0 * np.sqrt(om0 / 0.3)
    S8_gr = s8_gr * np.sqrt(om0 / 0.3)
    pw = g_bounds[1] - g_bounds[0]
    ones = np.ones_like(gam)
    st = weighted_stats(gam, ones, g0=0.55, prior_width=pw)
    st_S8 = weighted_stats(S8_0, np.ones_like(S8_0), g0=0.80, prior_width=1.0)
    st_om = weighted_stats(om0, ones)
    st_H0 = weighted_stats(H0, ones)
    res = dict(
        label=label, norm=norm_name, g_bounds=list(g_bounds),
        gamma_mean=st["mean"], gamma_std=st["std"],
        gamma_med=st["med"], gamma_ep=st["ep"], gamma_em=st["em"],
        sigma_from_055=st["sigma_from_055"], p_le_055=st["p_le_055"],
        log10_bf10=st["log10_bf10"],
        S8_0_mean=st_S8["mean"], S8_0_std=st_S8["std"],
        S8_gr_mean=float(S8_gr.mean()), S8_gr_std=float(S8_gr.std()),
        Om_mean=st_om["mean"], Om_std=st_om["std"],
        H0_mean=st_H0["mean"], H0_std=st_H0["std"],
        rhat_max=rhat_max, ess_gamma=ess_g, acc_rate=acc,
    )
    print(f"{label:56s} [{norm_name:5s}] | g={st['mean']:.4f}+-{st['std']:.4f} "
          f"({st['sigma_from_055']:+5.2f}s, P<={st['p_le_055']:.4f}, BF10={st['log10_bf10']:+.2f}) | "
          f"S8={st_S8['mean']:.4f}+-{st_S8['std']:.4f} | Om={st_om['mean']:.4f} | R={rhat_max:.4f} ESS={ess_g:6.0f}")
    return res


def build_logpost(gauss_npz, AL_interp, rd_fn, s8_fn, norm_name="a1", g_bounds=(0.0, 2.0),
                  bao_likes=(), sf_likes=(), fs8_pts=None, fs8_cov=None,
                  kids_spline=None, ext_S8=None, sn_pv_sig8=None, sigma8g_hier=None, a_star=0.01):
    z = np.load(gauss_npz)
    mu_g = z["mu"]
    invc_g = np.linalg.inv(z["cov"])
    if fs8_pts is not None:
        z_f = np.array([p[1] for p in fs8_pts], dtype=np.float64)
        y_f = np.array([p[2] for p in fs8_pts], dtype=np.float64)
        if fs8_cov is not None:
            inv_f = np.linalg.inv(fs8_cov)
        else:
            inv_f = np.diag(1.0 / np.array([p[3] for p in fs8_pts], dtype=np.float64)**2)
    sf_taylors = [sf.build_m_Ap0_taylor() for sf in sf_likes] if sf_likes else []
    # Precompute union of growth redshifts for speed!
    def logpost(theta):
        # theta: (M, 7) -> [ombh2, omch2, H0, logA, ns, tau, gamma]
        ob, oc, H0, la, ns, tau, gam = theta.T
        M = len(ob)
        lp = np.zeros(M, dtype=np.float64)
        h = H0 / 100.0
        om0 = (ob + oc + OM_NU_H2) / h**2
        ok = (
            (gam >= g_bounds[0]) & (gam <= g_bounds[1])
            & (om0 > 0.21) & (om0 < 0.44)
            & (ob > 0.018) & (ob < 0.028)
            & (oc > 0.09) & (oc < 0.15)
            & (H0 > 55.0) & (H0 < 82.0)
            & (tau > 0.01) & (tau < 0.12)
        )
        lp[~ok] = -np.inf
        if not np.any(ok):
            return lp
        # Evaluate only ok rows
        ob_k, oc_k, H0_k, la_k, ns_k, tau_k, gam_k = ob[ok], oc[ok], H0[ok], la[ok], ns[ok], tau[ok], gam[ok]
        h_k = h[ok]; om_k = om0[ok]
        om_r_k = RAD_COEFF / h_k**2
        AL_k = AL_interp(np.column_stack([om_k, gam_k]))
        X = np.column_stack([ob_k, oc_k, H0_k, la_k, ns_k, tau_k, AL_k]) - mu_g[None, :]
        c2 = np.einsum('ni,ij,nj->n', X, invc_g, X)
        rd_k = rd_fn(ob_k, oc_k)
        s8_gr = s8_fn(ob_k, oc_k, h_k, la_k, ns_k)

        for bl in bao_likes:
            c2 += bl.chi2(H0_k, om_k, om_r_k, rd_k, s8_0=s8_gr, gamma=gam_k, norm=norm_name, a_star=a_star)
        for sf, tay in zip(sf_likes, sf_taylors):
            c2 += sf.chi2_fast(ob_k, oc_k, H0_k, ns_k, s8_gr, rd_k, gam_k, tay, norm=norm_name, a_star=a_star)
        if fs8_pts is not None:
            drel, fz = growth_lnD_and_f_vec(z_f, om_k, gam_k, om_r0=om_r_k, n_grid=500, norm=norm_name, a_star=a_star)
            pred = fz * s8_gr[:, None] * drel
            df = pred - y_f[None, :]
            c2 += np.einsum('ni,ij,nj->n', df, inv_f, df)
        if sigma8g_hier is not None:
            # Hierarchical marginalization over 2M++ sigma_{8,g} ~ N(mu_s8g, sig_s8g^2)
            # for (beta_B, sig_B, z_B, lin_fac_B) and (beta_S, sig_S, z_S, lin_fac_S)
            mu_sg, sig_sg, b_list = sigma8g_hier
            zs_h = np.array([b[0] for b in b_list])
            betas = np.array([b[1] for b in b_list])
            sbetas = np.array([b[2] for b in b_list])
            lfacs = np.array([b[3] for b in b_list])
            drel_h, fz_h = growth_lnD_and_f_vec(zs_h, om_k, gam_k, om_r0=om_r_k, n_grid=500, norm=norm_name, a_star=a_star)
            fs8_h = fz_h * s8_gr[:, None] * drel_h
            # Exact analytic marginalization over linear Gaussian sigma_{8,g}
            # Each observation: fs8_i / lfac_i = beta_i * sigma_{8,g}  =>  (fs8_i/(lfac_i*sg)) ~ N(beta_i, sbeta_i^2)
            # Use small 11-pt Gauss-Hermite-like quadrature on sigma_{8,g}
            sg_g = np.linspace(mu_sg - 4*sig_sg, mu_sg + 4*sig_sg, 17)
            lp_sg_prior = -0.5 * ((sg_g - mu_sg) / sig_sg)**2
            # shape (nk, 17, nb)
            pred_b = fs8_h[:, None, :] / (lfacs[None, None, :] * sg_g[None, :, None])
            c2_b = np.sum(((pred_b - betas[None, None, :]) / sbetas[None, None, :])**2, axis=2)
            ll_sg = -0.5 * c2_b + lp_sg_prior[None, :]
            mm = ll_sg.max(axis=1, keepdims=True)
            lp_hier = mm[:, 0] + np.log(np.mean(np.exp(ll_sg - mm), axis=1))
            c2 -= 2.0 * lp_hier
        if ext_S8 is not None:
            for s8_obs, s8_err, z_wl in ext_S8:
                if z_wl == 0.0 and norm_name == "a1":
                    S8_pred = s8_gr * np.sqrt(om_k / 0.3)
                else:
                    dr_g, _ = growth_lnD_and_f_vec([z_wl], om_k, gam_k, om_r0=om_r_k, n_grid=500, norm=norm_name, a_star=a_star)
                    dr_gr, _ = growth_lnD_and_f_vec([z_wl], om_k, np.full_like(gam_k, 0.55), om_r0=om_r_k, n_grid=500, norm="a1")
                    S8_pred = s8_gr * np.sqrt(om_k / 0.3) * (dr_g[:, 0] / dr_gr[:, 0])
                c2 += ((S8_pred - s8_obs) / s8_err)**2
        if sn_pv_sig8 is not None:
            # Flat-LCDM SN Ia PV sigma_8(z~0.02) mapped consistently
            obs_s8, err_s8, z_sn = sn_pv_sig8
            dr_g, _ = growth_lnD_and_f_vec([z_sn], om_k, gam_k, om_r0=om_r_k, n_grid=500, norm=norm_name, a_star=a_star)
            dr_gr, _ = growth_lnD_and_f_vec([z_sn], om_k, np.full_like(gam_k, 0.55), om_r0=om_r_k, n_grid=500, norm="a1")
            s8_sn = s8_gr * (dr_g[:, 0] / dr_gr[:, 0])
            c2 += ((s8_sn - obs_s8) / err_s8)**2
        val = -0.5 * c2
        if kids_spline is not None:
            pts = np.column_stack([np.clip(om_k, 0.255, 0.345), np.clip(s8_gr, 0.755, 0.855), np.clip(gam_k, 0.0, 2.0)])
            val += kids_spline(pts)
        lp[ok] = val
        return lp
    return logpost


def main():
    t_start = time.time()
    rd_fn, s8_fn = make_surrogates()
    AL_interps = build_AL_interps()
    results = {"validation": {}, "ladder": [], "norm_audit": [], "main_mcmc": [], "sensitivity": [], "convergence": {}}

    # Initial proposal cov from P_ACT_L extended with gamma
    z_pl = np.load(os.path.join(DATA, "gauss_P_ACT_L.npz"))
    mu_init = np.append(z_pl["mu"][:6], 0.58)
    cov_init = np.zeros((7, 7))
    cov_init[:6, :6] = z_pl["cov"][:6, :6]
    cov_init[6, 6] = 0.05**2

    # ---------- SECTION 1: Validation ----------
    print("=" * 100)
    print("SECTION 1: VALIDATION & CROSS-CHECKS")
    print("=" * 100)
    # 1a. Independent RK45 ODE check at gamma=0.55
    z_chk = np.array([0.0, 0.035, 0.07, 0.3, 0.5, 1.0, 1.5, 2.0])
    D_ode, f_ode = growth_gr_exact_ode(z_chk, 0.30)
    dln_ap, f_ap = growth_lnD_and_f(z_chk, 0.30, 0.55, om_r0=0.0, n_grid=1200, norm="a1")
    fs8_err = np.max(np.abs(f_ap * np.exp(dln_ap) - f_ode * D_ode) / (f_ode * D_ode))
    print(f"GR ODE (RK45) vs gamma=0.55 approx (Om=0.30, z<=2): max rel diff in f(z)D(z) = {100*fs8_err:.4f}%")
    results["validation"]["rk45_vs_gamma055_max_rel_pct"] = float(100 * fs8_err)

    # 1b. ShapeFit Taylor vs exact check
    sf_all = DESIDR1ShapeFit(os.path.join(DATA, "desi_sf"), include_bgs=True, include_lya=True)
    sf_nobgs = DESIDR1ShapeFit(os.path.join(DATA, "desi_sf"), include_bgs=False, include_lya=True)
    tay_all = sf_all.build_m_Ap0_taylor()
    rng = np.random.default_rng(1)
    X_test = rng.multivariate_normal(z_pl["mu"][:6], z_pl["cov"][:6, :6], size=100)
    ob_t, oc_t, H0_t, la_t, ns_t = X_test[:,0], X_test[:,1], X_test[:,2], X_test[:,3], X_test[:,4]
    h_t = H0_t / 100.0
    rd_t = rd_fn(ob_t, oc_t)
    s8_t = s8_fn(ob_t, oc_t, h_t, la_t, ns_t)
    g_t = rng.uniform(0.3, 0.9, size=100)
    c2_ex = sf_all.chi2_batch(ob_t, oc_t, H0_t, ns_t, s8_t, rd_t, g_t, norm="astar")
    c2_fa = sf_all.chi2_fast(ob_t, oc_t, H0_t, ns_t, s8_t, rd_t, g_t, tay_all, norm="astar")
    sf_diff = np.max(np.abs(c2_ex - c2_fa))
    print(f"DESI DR1 ShapeFit Taylor vs exact (100 random draws): max|dchi2| = {sf_diff:.5f}, rms = {(c2_ex-c2_fa).std():.5f}")
    results["validation"]["shapefit_taylor_max_dchi2"] = float(sf_diff)

    # 1c. Build/load KiDS-Legacy PeeE splines (both normalizations) & verify vs exact!
    kl = KiDSLegacyBandpowers(os.path.join(DATA, "KiDS_Legacy_bandpowers.fits"), n_ell=800, n_theta=2400)
    sp_kids_a1 = build_or_load_kids_spline(kl, "a1", 7, 7, 11, 60, ia_prior="broad")
    sp_kids_as = build_or_load_kids_spline(kl, "astar", 7, 7, 11, 60, ia_prior="broad")
    # Validate spline vs exact on 25 random draws (varying ob, h, ns too!)
    diffs_sp = []
    for i in range(25):
        om_i = float((ob_t[i] + oc_t[i] + OM_NU_H2) / h_t[i]**2)
        if not (0.255 <= om_i <= 0.345 and 0.755 <= s8_t[i] <= 0.855):
            continue
        ll_ex = kl.logL_marg(om_i, float(ob_t[i]/h_t[i]**2), float(h_t[i]), float(ns_t[i]), float(s8_t[i]),
                             gamma=float(g_t[i]), norm="astar", n_z_lim=60, ia_prior="broad")
        ll_sp = float(sp_kids_as(np.array([[om_i, s8_t[i], g_t[i]]]))[0])
        diffs_sp.append(ll_sp - ll_ex)
    diffs_sp = np.array(diffs_sp)
    print(f"KiDS-Legacy 3D spline vs exact 7D ({len(diffs_sp)} draws): mean={diffs_sp.mean():+.4f}, rms={diffs_sp.std():.4f}, max|dlogL|={np.max(np.abs(diffs_sp)):.4f}")
    results["validation"]["kids_spline_vs_exact_rms_dlogL"] = float(diffs_sp.std())
    results["validation"]["kids_spline_vs_exact_max_dlogL"] = float(np.max(np.abs(diffs_sp)))

    # 1d. Check KiDS-Legacy PeeE recovered S_8 at gamma=0.55, Om=0.30 (broad A_IA vs gauss A_IA vs DMO)
    s8_grid = np.linspace(0.74, 0.88, 15)
    for tag, kw in [("broad A_IA + T_AGN", dict(ia_prior="broad", dmo_only=False)),
                    ("gauss A_IA + T_AGN", dict(ia_prior="gauss", dmo_only=False)),
                    ("no IA + DMO",        dict(ia_prior="none",  dmo_only=True))]:
        lls = np.array([kl.logL_marg(0.30, 0.048, 0.68, 0.97, x, gamma=0.55, **kw) for x in s8_grid])
        pr = np.exp(lls - lls.max()); pr /= np.trapezoid(pr, s8_grid)
        m = float(np.trapezoid(s8_grid*pr, s8_grid))
        s = float(np.sqrt(np.trapezoid((s8_grid-m)**2*pr, s8_grid)))
        print(f"  KiDS-Legacy PeeE (Om=0.30, {tag:18s}): S8 = {m:.4f} +- {s:.4f}, chi2_min ~ {-2*lls.max():.2f}/168")
        results["validation"][f"kids_S8_{tag.replace(' ','_')}"] = dict(mean=m, std=s, chi2_min=float(-2*lls.max()))

    # ---------- SECTION 2: Forensic Audit Ladder (exact LAMBDA chains, a=1 norm) ----------
    print("\n" + "=" * 100)
    print("SECTION 2: FORENSIC AUDIT & 2M++ COVARIANCE LADDER (exact LAMBDA chains, a=1 norm)")
    print("=" * 100)
    p_lb_path = os.path.join(CACHE, "p_actbase_l_b.npz")
    p_fs_path = os.path.join(CACHE, "p_actbase_l_b_fsig8.npz")
    if os.path.exists(p_lb_path) and os.path.exists(p_fs_path):
        zl = np.load(p_lb_path, allow_pickle=True)
        zf = np.load(p_fs_path, allow_pickle=True)
        cl, dl = list(zl["cols"]), zl["data"]
        cf, df = list(zf["cols"]), zf["data"]
        # Use step=2 (~303k / ~262k samples) for clean speed
        dl = dl[::2]; df = df[::2]
        wl = dl[:, cl.index("weight")]; wf = df[:, cf.index("weight")]
        gl = dl[:, cl.index("gamma0")]; gf = df[:, cf.index("gamma0")]
        hl = dl[:, cl.index("H0")] / 100.0; hf = df[:, cf.index("H0")] / 100.0
        oml = dl[:, cl.index("Omega_m")] if "Omega_m" in cl else (dl[:, cl.index("ombh2")]+dl[:, cl.index("omch2")]+OM_NU_H2)/hl**2
        omf = df[:, cf.index("Omega_m")] if "Omega_m" in cf else (df[:, cf.index("ombh2")]+df[:, cf.index("omch2")]+OM_NU_H2)/hf**2
        omrl = RAD_COEFF / hl**2; omrf = RAD_COEFF / hf**2
        s8l = dl[:, cl.index("sigma8")]; s8f = df[:, cf.index("sigma8")]
        zs20 = [p[1] for p in NHW23_PTS_20]
        dr_l, f_l = growth_lnD_and_f_vec(zs20, oml, gl, om_r0=omrl, n_grid=600, norm="a1")
        pr_l = f_l * s8l[:, None] * dr_l
        dr_f, f_f = growth_lnD_and_f_vec(zs20, omf, gf, om_r0=omrf, n_grid=600, norm="a1")
        pr_f = f_f * s8f[:, None] * dr_f

        # Verify chain chi2_fsigma8 reproduction
        ct_f = df[:, cf.index("chi2__fsigma8.fsigma8")]
        ys20 = np.array([p[2] for p in NHW23_PTS_20]); es20 = np.array([p[3] for p in NHW23_PTS_20])
        cp_f = np.sum(((pr_f - ys20[None, :]) / es20[None, :])**2, axis=1)
        print(f"  Exact chain chi2_fsigma8 check (262k pts): mean_diff={np.mean(cp_f-ct_f):+.4f}, std={np.std(cp_f-ct_f):.4f}")
        results["validation"]["chi2_fsigma8_mean_diff"] = float(np.mean(cp_f - ct_f))
        results["validation"]["chi2_fsigma8_std_diff"] = float(np.std(cp_f - ct_f))

        def add_ladder(label, g_arr, w_arr):
            st = weighted_stats(g_arr, w_arr, g0=0.55, prior_width=2.0)
            print(f"  {label:50s} | g={st['mean']:.4f}+-{st['std']:.4f} ({st['sigma_from_055']:+5.2f}s, P<={st['p_le_055']:.4f}, BF10={st['log10_bf10']:+.2f}) | ESS={st['ess']:8.0f}")
            st["label"] = label
            results["ladder"].append(st)

        def fwd_eval(label, pts, cov=None):
            # reuse pr_l if z matches NHW23_PTS_20
            name_to_idx = {p[0]: i for i, p in enumerate(NHW23_PTS_20)}
            reuse = all(p[0] in name_to_idx and abs(p[1] - NHW23_PTS_20[name_to_idx[p[0]]][1]) < 1e-9 for p in pts)
            if reuse:
                idxs = [name_to_idx[p[0]] for p in pts]
                pr = pr_l[:, idxs]
            else:
                dr_, f_ = growth_lnD_and_f_vec([p[1] for p in pts], oml, gl, om_r0=omrl, n_grid=600, norm="a1")
                pr = f_ * s8l[:, None] * dr_
            ys = np.array([p[2] for p in pts])
            dd = pr - ys[None, :]
            if cov is None:
                es = np.array([p[3] for p in pts])
                c2 = np.sum((dd / es[None, :])**2, axis=1)
            else:
                invc = np.linalg.inv(cov)
                c2 = np.einsum('ni,ij,nj->n', dd, invc, dd)
            lw = -0.5 * c2; lw -= lw.max()
            add_ladder(label, gl, wl * np.exp(lw))

        def rev_drop(label, drop_names):
            dm = np.array([p[0] in drop_names for p in NHW23_PTS_20])
            ys_d = ys20[dm]; es_d = es20[dm]
            c2 = np.sum(((pr_f[:, dm] - ys_d[None, :]) / es_d[None, :])**2, axis=1)
            lw = +0.5 * c2; lw -= lw.max()
            add_ladder(label, gf, wf * np.exp(lw))

        add_ladder("P-ACT-LB (exact chain, no fsigma8)", gl, wl)
        add_ladder("P-ACT-LB-fsig8 (exact chain, 20 pts)", gf, wf)
        fwd_eval("FWD: P-ACT-LB + 20 pts (repro)", NHW23_PTS_20)
        fwd_eval("19 pts: drop duplicate Howlett+15 MGS", [p for p in NHW23_PTS_20 if p[0] != "Howlett+15"])
        pts_19_v2 = [("Turner+22", 0.025, 0.358, 0.075) if p[0] == "Turner+22" else p for p in NHW23_PTS_20 if p[0] != "Howlett+15"]
        fwd_eval("19 pts: drop Howlett + Turner+22 v2", pts_19_v2)
        fwd_eval("19 pts: drop Said+20 only (FWD)", [p for p in NHW23_PTS_20 if p[0] != "Said+20"])
        rev_drop("REV check: drop Said+20 only", {"Said+20"})
        fwd_eval("18 pts: drop Said+20 & Turner+22 (FWD)", [p for p in NHW23_PTS_20 if p[0] not in {"Said+20", "Turner+22"}])
        rev_drop("REV check: drop Said+20 & Turner+22", {"Said+20", "Turner+22"})
        fwd_eval("17 pts: drop Said+20, Turner+22, Boruah+20 (FWD)", [p for p in NHW23_PTS_20 if p[0] not in {"Said+20", "Turner+22", "Boruah+20"}])
        rev_drop("REV check: drop Said, Turner, Boruah", {"Said+20", "Turner+22", "Boruah+20"})
        fwd_eval("16 pts: drop ALL 4 legacy PV (B,H,T,S)", [p for p in NHW23_PTS_20 if p[0] not in {"Said+20", "Turner+22", "Boruah+20", "Huterer+17"}])
        fwd_eval("11 pts: clean RSD (GAMA+VIPERS+eBOSS+FS)", [p for p in NHW23_PTS_20 if p[0] in {"GAMA_1","GAMA_2","VIPERS_1","VIPERS_2","eBOSS_MGS","eBOSS_LRG1","eBOSS_LRG2","eBOSS_LRG3","eBOSS_ELG","eBOSS_QSO","FastSound"}])
        # 2M++ sigma_{8,g}=0.99+-0.04 shared covariance
        rho_min = (0.04/0.99)**2 / ((0.017/0.400) * (0.027/0.338))
        for rho in (rho_min, 0.70):
            cov = np.diag(es20**2)
            cov[0, 3] = cov[3, 0] = rho * es20[0] * es20[3]
            fwd_eval(f"20 pts + 2M++ cov(B,S) rho={rho:.3f}", NHW23_PTS_20, cov=cov)
        # Consistent raw (no Juszkiewicz) for BOTH Boruah & Said
        pts_raw = [("Boruah+20", 0.020, 0.424, 0.021) if p[0] == "Boruah+20" else p for p in NHW23_PTS_20]
        cov_raw = np.diag([p[3]**2 for p in pts_raw])
        rho_raw = (0.04/0.99)**2 / ((0.021/0.424) * (0.027/0.338))
        cov_raw[0, 3] = cov_raw[3, 0] = rho_raw * 0.021 * 0.027
        fwd_eval(f"20 pts: both raw + 2M++ cov rho={rho_raw:.3f}", pts_raw, cov=cov_raw)
        # Consistent Juszkiewicz-linearized for BOTH Boruah & Said
        pts_lin = [("Said+20", 0.035, 0.311, 0.027) if p[0] == "Said+20" else p for p in NHW23_PTS_20]
        cov_lin = np.diag([p[3]**2 for p in pts_lin])
        rho_lin = (0.04/0.99)**2 / ((0.017/0.400) * (0.027/0.311))
        cov_lin[0, 3] = cov_lin[3, 0] = rho_lin * 0.017 * 0.027
        fwd_eval(f"20 pts: both J10-lin + 2M++ cov rho={rho_lin:.3f}", pts_lin, cov=cov_lin)
        # Exact DESI DR1 PV replacement on P-ACT-LB (still a=1 norm for apples-to-apples comparison)
        pts_desi_12 = [("DESI_PV", 0.070, 0.4497, 0.0548)] + [p for p in NHW23_PTS_20 if p[0] in {"GAMA_1","GAMA_2","VIPERS_1","VIPERS_2","eBOSS_MGS","eBOSS_LRG1","eBOSS_LRG2","eBOSS_LRG3","eBOSS_ELG","eBOSS_QSO","FastSound"}]
        fwd_eval("DESI_PV + 11 clean RSD (on P-ACT-LB, a=1)", pts_desi_12)
        del dl, df, pr_l, pr_f

    # ---------- Load BAO likelihoods ----------
    desi_dr2 = GaussianBAO(os.path.join(DATA, "bao_data/desi_dr2_mean.txt"),
                           os.path.join(DATA, "bao_data/desi_dr2_cov.txt"))
    desi_dr1 = GaussianBAO(os.path.join(DATA, "bao_data/desi_2024_gaussian_bao_ALL_GCcomb_mean.txt"),
                           os.path.join(DATA, "bao_data/desi_2024_gaussian_bao_ALL_GCcomb_cov.txt"))
    eboss_lrg = GaussianBAO(os.path.join(DATA, "bao_data/sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8.dat"),
                            os.path.join(DATA, "bao_data/sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8_covtot.txt"))
    eboss_qso = GaussianBAO(os.path.join(DATA, "bao_data/sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8.dat"),
                            os.path.join(DATA, "bao_data/sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8_covtot.txt"))

    desi_pv = [("DESI_PV", 0.070, 0.4497, 0.0548)]
    rsd_no_sdss = [p for p in NHW23_PTS_20 if p[0] in {"GAMA_1","GAMA_2","WiggleZ_1","WiggleZ_2","WiggleZ_3","VIPERS_1","VIPERS_2","FastSound"}]
    rsd_11_clean = [p for p in NHW23_PTS_20 if p[0] in {"GAMA_1","GAMA_2","VIPERS_1","VIPERS_2","eBOSS_MGS","eBOSS_LRG1","eBOSS_LRG2","eBOSS_LRG3","eBOSS_ELG","eBOSS_QSO","FastSound"}]

    p_act_npz = os.path.join(DATA, "gauss_P_ACT.npz")
    p_act_l_npz = os.path.join(DATA, "gauss_P_ACT_L.npz")
    w_act_l_npz = os.path.join(DATA, "gauss_W_ACT_L.npz")

    # Helper to run & record one MCMC config
    def run_cfg(bucket, label, g_npz, norm_name, g_bounds=(0.0, 2.0), n_burn=8000, n_prod=40000,
                seed=1, **lp_kwargs):
        lp = build_logpost(g_npz, AL_interps[norm_name], rd_fn, s8_fn,
                           norm_name=norm_name, g_bounds=g_bounds, **lp_kwargs)
        mu0 = mu_init.copy()
        cov0 = cov_init.copy()
        if norm_name == "astar" and not any(k in lp_kwargs and lp_kwargs[k] is not None for k in ("fs8_pts", "sf_likes", "kids_spline", "ext_S8")):
            cov0[6, 6] = 0.35**2
        chains, acc, rhat, ess = run_mcmc_7d(lp, mu0, cov0, n_chains=4, n_burn=n_burn,
                                             n_prod=n_prod, g_bounds=g_bounds, seed=seed)
        res = summarize_chains(chains, rd_fn, s8_fn, norm_name, g_bounds=g_bounds,
                               label=label, rhat_max=rhat, ess_g=ess, acc=acc)
        results[bucket].append(res)
        return chains, res

    # ---------- SECTION 3: Growth-Factor Normalization Audit ----------
    print("\n" + "=" * 100)
    print("SECTION 3: NORMALIZATION AUDIT (a=1 NHW23/ACT vs physical early-time a*=0.01)")
    print("=" * 100)
    run_cfg("norm_audit", "P-ACT (primary only, U[0,2])", p_act_npz, "a1", (0.0, 2.0), seed=10)
    run_cfg("norm_audit", "P-ACT (primary only, U[0,2])", p_act_npz, "astar", (0.0, 2.0), seed=11)
    run_cfg("norm_audit", "P-ACT-L (primary+CMB lens, U[0,2])", p_act_l_npz, "a1", (0.0, 2.0), seed=12)
    run_cfg("norm_audit", "P-ACT-L (primary+CMB lens, U[0,2])", p_act_l_npz, "astar", (0.0, 2.0), seed=13)
    run_cfg("norm_audit", "P-ACT-LB DR1 (repro, U[0,2])", p_act_l_npz, "a1", (0.0, 2.0), bao_likes=(desi_dr1,), seed=14)
    run_cfg("norm_audit", "P-ACT-LB DR1 (U[0,2])", p_act_l_npz, "astar", (0.0, 2.0), bao_likes=(desi_dr1,), seed=15)
    run_cfg("norm_audit", "P-ACT-LB DR2 (U[0,2])", p_act_l_npz, "a1", (0.0, 2.0), bao_likes=(desi_dr2,), seed=16)
    run_cfg("norm_audit", "P-ACT-LB DR2 (U[0,2])", p_act_l_npz, "astar", (0.0, 2.0), bao_likes=(desi_dr2,), seed=17)
    run_cfg("norm_audit", "P-ACT-LB DR1 (wide U[-0.5,2.5])", p_act_l_npz, "astar", (-0.5, 2.5), seed=18, bao_likes=(desi_dr1,))

    # ---------- SECTION 4: Main Joint 7D MCMC Constraints ----------
    print("\n" + "=" * 100)
    print("SECTION 4: MAIN JOINT FLAT-LCDM CONSTRAINTS ON gamma (4x40k 7D MCMC, BOTH NORMS)")
    print("=" * 100)
    sp_map = {"a1": sp_kids_a1, "astar": sp_kids_as}
    for nm in ("a1", "astar"):
        print(f"--- Normalization: {nm} ---")
        sp = sp_map[nm]
        # Repro baseline 20-pt NHW23/ACT
        run_cfg("main_mcmc", "P-ACT-L + DR1 BAO + 20 pts (NHW23/ACT)", p_act_l_npz, nm,
                bao_likes=(desi_dr1,), fs8_pts=NHW23_PTS_20, seed=101 if nm=="a1" else 201)
        run_cfg("main_mcmc", "P-ACT-L + DR2 BAO + 20 pts (NHW23/ACT)", p_act_l_npz, nm,
                bao_likes=(desi_dr2,), fs8_pts=NHW23_PTS_20, seed=102 if nm=="a1" else 202)
        # Drop Said, Turner, Boruah
        pts_17 = [p for p in NHW23_PTS_20 if p[0] not in {"Said+20", "Turner+22", "Boruah+20"}]
        run_cfg("main_mcmc", "P-ACT-L + DR2 BAO + 17 pts (no S,T,B)", p_act_l_npz, nm,
                bao_likes=(desi_dr2,), fs8_pts=pts_17, seed=103 if nm=="a1" else 203)
        # DESI DR2 BAO + DESI PV
        run_cfg("main_mcmc", "P-ACT-L + DR2 BAO + DESI PV", p_act_l_npz, nm,
                bao_likes=(desi_dr2,), fs8_pts=desi_pv, seed=104 if nm=="a1" else 204)
        run_cfg("main_mcmc", "P-ACT-L + DR2 BAO + DESI PV + KiDS-L", p_act_l_npz, nm,
                bao_likes=(desi_dr2,), fs8_pts=desi_pv, kids_spline=sp, seed=105 if nm=="a1" else 205)
        # 100% DESI LSS: ShapeFit+BAO + DESI PV (+KiDS-Legacy!)
        run_cfg("main_mcmc", "P-ACT-L + DR1 SF+BAO + DESI PV", p_act_l_npz, nm,
                sf_likes=(sf_all,), fs8_pts=desi_pv, seed=106 if nm=="a1" else 206)
        run_cfg("main_mcmc", "P-ACT-L + DR1 SF+BAO(no BGS) + DESI PV", p_act_l_npz, nm,
                sf_likes=(sf_nobgs,), fs8_pts=desi_pv, seed=107 if nm=="a1" else 207)
        c_flag, _ = run_cfg("main_mcmc", "P-ACT-L + DR1 SF+BAO + DESI PV + KiDS-L [FLAGSHIP]", p_act_l_npz, nm,
                            sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp, n_burn=10000, n_prod=50000,
                            seed=108 if nm=="a1" else 208)
        run_cfg("main_mcmc", "P-ACT-L + DR1 SF+BAO(no BGS) + DESI PV + KiDS-L", p_act_l_npz, nm,
                sf_likes=(sf_nobgs,), fs8_pts=desi_pv, kids_spline=sp, seed=109 if nm=="a1" else 209)
        # DESI DR2 BAO + DESI PV + non-BOSS/DESI RSD + KiDS-Legacy
        run_cfg("main_mcmc", "P-ACT-L + DR2 BAO + DESI PV + GAMA/WZ/VIP/FS + KiDS-L", p_act_l_npz, nm,
                bao_likes=(desi_dr2,), fs8_pts=desi_pv + rsd_no_sdss, kids_spline=sp, seed=110 if nm=="a1" else 210)
        # BOSS/eBOSS DR16 BAO+RSD full covariances + DESI PV + KiDS-Legacy
        run_cfg("main_mcmc", "P-ACT-L + eBOSS16(LRG+QSO) + DESI PV + KiDS-L", p_act_l_npz, nm,
                bao_likes=(eboss_lrg, eboss_qso), fs8_pts=desi_pv, kids_spline=sp, seed=111 if nm=="a1" else 211)
        # Adding DES Y6 3x2pt (2601.14559: S8=0.789+-0.012 at z_WL=0.45)
        run_cfg("main_mcmc", "FLAGSHIP + DES Y6 3x2pt (z_WL=0.45)", p_act_l_npz, nm,
                sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp,
                ext_S8=((0.789, 0.012, 0.45),), seed=112 if nm=="a1" else 212)
        run_cfg("main_mcmc", "P-ACT-L + DR2 BAO + DESI PV + KiDS-L + DES Y6", p_act_l_npz, nm,
                bao_likes=(desi_dr2,), fs8_pts=desi_pv, kids_spline=sp,
                ext_S8=((0.789, 0.012, 0.45),), seed=113 if nm=="a1" else 213)
        run_cfg("main_mcmc", "P-ACT-L + DR1 SF+BAO + DESI PV + DES Y6 (no KiDS)", p_act_l_npz, nm,
                sf_likes=(sf_all,), fs8_pts=desi_pv,
                ext_S8=((0.789, 0.012, 0.45),), seed=114 if nm=="a1" else 214)
        # Cross-check with KiDS-Legacy COSEBIs summary (2503.19441: 0.815+-0.0185 at z_WL=0.45)
        run_cfg("main_mcmc", "P-ACT-L + DR1 SF+BAO + DESI PV + KiDS COSEBIs", p_act_l_npz, nm,
                sf_likes=(sf_all,), fs8_pts=desi_pv,
                ext_S8=((0.815, 0.0185, 0.45),), seed=115 if nm=="a1" else 215)
        # Legacy PV + DESI comparison: adding Boruah+20 (raw or lin) or Said+20 to FLAGSHIP
        run_cfg("main_mcmc", "FLAGSHIP + Boruah+20 raw (0.424+-0.021, z=0.02)", p_act_l_npz, nm,
                sf_likes=(sf_all,), fs8_pts=desi_pv + [("Boruah+20", 0.020, 0.424, 0.021)],
                kids_spline=sp, seed=116 if nm=="a1" else 216)
        run_cfg("main_mcmc", "FLAGSHIP + Boruah+20 lin (0.400+-0.017, z=0.02)", p_act_l_npz, nm,
                sf_likes=(sf_all,), fs8_pts=desi_pv + [("Boruah+20", 0.020, 0.400, 0.017)],
                kids_spline=sp, seed=117 if nm=="a1" else 217)
        run_cfg("main_mcmc", "FLAGSHIP + Said+20 (0.338+-0.027, z=0.035)", p_act_l_npz, nm,
                sf_likes=(sf_all,), fs8_pts=desi_pv + [("Said+20", 0.035, 0.338, 0.027)],
                kids_spline=sp, seed=118 if nm=="a1" else 218)

    # ---------- SECTION 4b: Sensitivity Tests (astar norm) ----------
    print("\n" + "=" * 100)
    print("SECTION 4b: SENSITIVITY TESTS (physical a*=0.01 norm unless noted)")
    print("=" * 100)
    # Individual DESI DR1 PV methods
    for nm_pv, val, err in [("CF (Turner+25)", 0.391, 0.0805),
                            ("PS (Qin+25)",    0.440, 0.088),
                            ("MLF (Lai+25)",   0.483, 0.064)]:
        run_cfg("sensitivity", f"FLAGSHIP w/ DESI PV {nm_pv}", p_act_l_npz, "astar",
                sf_likes=(sf_all,), fs8_pts=[("pv", 0.070, val, err)], kids_spline=sp_kids_as, seed=301)
    # DES Y6 z_WL sensitivity
    for zw in (0.0, 0.30, 0.45, 0.60):
        run_cfg("sensitivity", f"FLAGSHIP + DES Y6 at z_WL={zw:.2f}", p_act_l_npz, "astar",
                sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_kids_as,
                ext_S8=((0.789, 0.012, zw),), seed=310)
    # Pantheon+ SN Ia PV (2604.06361 flat LCDM: sigma_8 = 0.73 +- 0.22 at z~0.02)
    run_cfg("sensitivity", "FLAGSHIP + Pantheon+ SN PV (0.73+-0.22)", p_act_l_npz, "astar",
            sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_kids_as,
            sn_pv_sig8=(0.73, 0.22, 0.02), seed=320)
    # Hierarchical 2M++ sigma_{8,g} = 0.99 +- 0.04 nuisance test on FLAGSHIP + B + S!
    run_cfg("sensitivity", "FLAGSHIP + 2M++ hier(B_raw, S_raw)", p_act_l_npz, "astar",
            sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_kids_as,
            sigma8g_hier=(0.99, 0.04, [(0.020, 0.428, 0.012, 1.0), (0.035, 0.341, 0.024, 1.0)]), seed=325)
    # KiDS-Legacy nuisance sensitivity
    sp_kids_g = build_or_load_kids_spline(kl, "astar", 7, 7, 11, 60, ia_prior="gauss")
    sp_kids_dmo = build_or_load_kids_spline(kl, "astar", 7, 7, 11, 60, ia_prior="none", dmo_only=True)
    run_cfg("sensitivity", "FLAGSHIP (KiDS gauss A_IA + T_AGN)", p_act_l_npz, "astar",
            sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_kids_g, seed=330)
    run_cfg("sensitivity", "FLAGSHIP (KiDS no IA + DMO)", p_act_l_npz, "astar",
            sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_kids_dmo, seed=331)
    # Prior range sensitivity on FLAGSHIP (astar)
    run_cfg("sensitivity", "FLAGSHIP (wide prior U[-0.5,2.5])", p_act_l_npz, "astar",
            g_bounds=(-0.5, 2.5), sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_kids_as, seed=340)
    # WMAP+ACT cross-check (if gauss_W_ACT_L.npz exists)
    if os.path.exists(w_act_l_npz):
        run_cfg("sensitivity", "W-ACT-L + DR1 SF+BAO + DESI PV + KiDS-L (no Planck)", w_act_l_npz, "astar",
                sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_kids_as, seed=350)
        run_cfg("sensitivity", "W-ACT-L + DR1 SF+BAO + DESI PV + KiDS-L (a=1)", w_act_l_npz, "a1",
                sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_kids_a1, seed=351)
        run_cfg("sensitivity", "W-ACT-L + eBOSS16 + 20 pts (a=1 repro)", w_act_l_npz, "a1",
                bao_likes=(eboss_lrg,), fs8_pts=[p for p in NHW23_PTS_20 if p[0] not in {"eBOSS_LRG1","eBOSS_LRG2","eBOSS_LRG3"}], seed=352)

    # ---------- SECTION 5: Convergence Tables ----------
    print("\n" + "=" * 100)
    print("SECTION 5: CONVERGENCE TABLES (one resolution beyond what is relied on)")
    print("=" * 100)
    # 5a. Growth integral n_grid & a_star
    conv_growth = []
    for ng in (200, 600, 1200, 2400):
        d1, f1 = growth_lnD_and_f([0.0, 0.07, 0.5, 1.5], 0.30, 0.63, norm="astar", n_grid=ng, a_star=0.01)
        conv_growth.append(dict(n_grid=ng, fs8_007=float(f1[1]*np.exp(d1[1])), D0=float(np.exp(d1[0]))))
        print(f"  Growth n_grid={ng:4d}: D(0)/D_GR(0)={np.exp(d1[0]):.8f}, fD(0.07)={f1[1]*np.exp(d1[1]):.8f}")
    results["convergence"]["growth_ngrid"] = conv_growth

    conv_astar = []
    for ast in (0.05, 0.02, 0.01, 0.005, 0.002):
        d1, f1 = growth_lnD_and_f([0.0, 0.07, 0.5, 1.5], 0.30, 0.63, norm="astar", n_grid=1200, a_star=ast)
        conv_astar.append(dict(a_star=ast, z_star=float(1/ast-1), D0=float(np.exp(d1[0])), D2=float(np.exp(d1[-1]))))
        print(f"  Growth a_star={ast:.3f} (z*={1/ast-1:5.1f}): D(0)/D_GR(0)={np.exp(d1[0]):.8f}")
    results["convergence"]["growth_astar"] = conv_astar

    # 5b. KiDS-Legacy Limber n_z, n_k, and Hankel window resolution
    conv_kids = []
    for ne, nt, nz_l, nk in [(400, 1200, 40, 140), (800, 2400, 60, 220), (800, 2400, 120, 220), (1600, 4800, 120, 360)]:
        klt = KiDSLegacyBandpowers(os.path.join(DATA, "KiDS_Legacy_bandpowers.fits"), n_ell=ne, n_theta=nt, n_k=nk)
        ll55 = klt.logL_marg(0.30, 0.048, 0.68, 0.97, 0.805, gamma=0.55, norm="astar", n_z_lim=nz_l)
        ll63 = klt.logL_marg(0.30, 0.048, 0.68, 0.97, 0.805, gamma=0.63, norm="astar", n_z_lim=nz_l)
        conv_kids.append(dict(n_ell=ne, n_theta=nt, n_z=nz_l, n_k=nk, logL_55=ll55, dlogL_63_55=ll63-ll55))
        print(f"  KiDS ne={ne:4d} nt={nt:4d} nz={nz_l:3d} nk={nk:3d}: logL(0.55)={ll55:.4f}, dlogL(0.63-0.55)={ll63-ll55:+.4f}")
    results["convergence"]["kids_quadrature"] = conv_kids

    # 5c. KiDS-Legacy 3D spline resolution check (5x5x9 vs 7x7x11 vs 9x9x13)
    conv_sp = []
    for nom, ns8, ng in [(5, 5, 9), (7, 7, 11), (9, 9, 13)]:
        sp_c = build_or_load_kids_spline(kl, "astar", nom, ns8, ng, 60, ia_prior="broad")
        _, rc = run_cfg("sensitivity" if False else "norm_audit", f"[conv] FLAGSHIP spline {nom}x{ns8}x{ng}",
                        p_act_l_npz, "astar", sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_c,
                        n_burn=6000, n_prod=30000, seed=400) if False else (None, None)
        lp_c = build_logpost(p_act_l_npz, AL_interps["astar"], rd_fn, s8_fn, norm_name="astar",
                             sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_c)
        ch_c, acc_c, rh_c, ess_c = run_mcmc_7d(lp_c, mu_init, cov_init, n_chains=4, n_burn=8000, n_prod=40000, seed=400)
        st_c = weighted_stats(ch_c[:, :, 6].ravel(), np.ones(ch_c.shape[0]*ch_c.shape[1]), g0=0.55)
        conv_sp.append(dict(grid=f"{nom}x{ns8}x{ng}", mean=st_c["mean"], std=st_c["std"], bf10=st_c["log10_bf10"], rhat=rh_c))
        print(f"  KiDS spline {nom}x{ns8}x{ng}: g={st_c['mean']:.5f}+-{st_c['std']:.5f}, BF10={st_c['log10_bf10']:+.3f}, Rhat={rh_c:.4f}")
    results["convergence"]["kids_spline"] = conv_sp

    # 5d. MCMC chain length convergence on FLAGSHIP (astar): 10k, 30k, 50k, 100k per chain x 4 chains
    conv_mcmc = []
    lp_fl = build_logpost(p_act_l_npz, AL_interps["astar"], rd_fn, s8_fn, norm_name="astar",
                          sf_likes=(sf_all,), fs8_pts=desi_pv, kids_spline=sp_kids_as)
    for npr in (10000, 30000, 50000, 100000):
        ch_m, acc_m, rh_m, ess_m = run_mcmc_7d(lp_fl, mu_init, cov_init, n_chains=4, n_burn=10000, n_prod=npr, seed=500)
        st_m = weighted_stats(ch_m[:, :, 6].ravel(), np.ones(ch_m.shape[0]*ch_m.shape[1]), g0=0.55)
        conv_mcmc.append(dict(n_prod_per_chain=npr, total=4*npr, mean=st_m["mean"], std=st_m["std"],
                              sigma=st_m["sigma_from_055"], bf10=st_m["log10_bf10"], rhat=rh_m, ess=ess_m, acc=acc_m))
        print(f"  MCMC 4x{npr:6d}: g={st_m['mean']:.5f}+-{st_m['std']:.5f}, sig={st_m['sigma_from_055']:+.3f}, BF10={st_m['log10_bf10']:+.3f}, Rhat={rh_m:.4f}, ESS={ess_m:.0f}")
    results["convergence"]["mcmc_length"] = conv_mcmc

    out_json = os.path.join(HERE, "results_summary.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {out_json} in {time.time()-t_start:.1f}s")


if __name__ == "__main__":
    main()
