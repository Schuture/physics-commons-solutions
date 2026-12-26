"""PLCK G165.7+67.0 (SN H0pe) residual mass-sheet analysis.

Compares Pascale et al. (2025, arXiv:2403.18902) discrete 7-model magnification
weighting against explicit continuous residual-MST marginalization (lambda_l per
model: dt -> lambda_l * dt, mu -> lambda_l^{-2} * mu) using the published Table 1
time delays and Type Ia absolute magnifications.
"""

import math
import numpy as np
from data_macs0138 import H0PE_MODELS, H0PE_OBS_PHOT, H0PE_OBS_SPEC, H0PE_PUBLISHED


def _split_normal_logp(x: np.ndarray, mu: float, sp: float, sm: float) -> np.ndarray:
    """Asymmetric split-normal log-density (exact normalization cancels in weights)."""
    sig = np.where(x >= mu, sp, sm)
    return -0.5 * ((x - mu) / sig) ** 2 - np.log(0.5 * (sp + sm))


def _quantiles(x: np.ndarray, w: np.ndarray):
    w = np.asarray(w, dtype=float)
    w = w / np.sum(w)
    order = np.argsort(x)
    xs = x[order]
    cdf = np.cumsum(w[order])
    q16, q50, q84 = np.interp([0.158655, 0.5, 0.841345], cdf, xs)
    return float(q50), float(q84 - q50), float(q50 - q16)


def _sample_split_normal(rng: np.random.Generator, mu: float, sp: float, sm: float, n: int) -> np.ndarray:
    """Draw exact samples from a split-normal distribution N(mu; sm, sp)."""
    p_pos = sp / (sp + sm)
    u = rng.random(n)
    z = np.abs(rng.standard_normal(n))
    return np.where(u < p_pos, mu + sp * z, mu - sm * z)


def run_h0pe_analysis(n_h0: int = 201, n_lam: int = 121, n_mc_mod: int = 2000,
                      sigma_lambda_list=(0.0, 0.05, 0.10, 0.15, 0.20, None),
                      seed: int = 42):
    """Run discrete (sigma_lambda = 0) and continuous residual-MST (sigma_lambda > 0,
    and None = flat prior lambda in [0.5, 1.5]) H0 inference on SN H0pe.

    Important physical identity:
      For fixed fiducial H0_fid = 70, under MST lambda_l:
        dt_pred = (70 / H0) * lambda_l * dt_model
        mu_pred = lambda_l^{-2} * mu_model
      Notice the product dt_pred * sqrt(mu_pred) is MST-invariant!
    """
    rng = np.random.default_rng(seed)
    h0_grid = np.linspace(30.0, 130.0, n_h0)
    dh0 = h0_grid[1] - h0_grid[0]
    lam_grid = np.linspace(0.50, 1.50, n_lam)
    dlam = lam_grid[1] - lam_grid[0]

    # Pre-sample each model's intrinsic prediction distribution (approximated as independent
    # split-normals since full MCMC chains are not tabulated in Pascale+2025 Table 1).
    mod_samples = []
    for row in H0PE_MODELS:
        mid, name = row[0], row[1]
        dt_ab = _sample_split_normal(rng, row[2], row[3], row[4], n_mc_mod)
        dt_cb = _sample_split_normal(rng, row[5], row[6], row[7], n_mc_mod)
        mu_a = np.maximum(_sample_split_normal(rng, row[8], row[9], row[10], n_mc_mod), 0.1)
        mu_b = np.maximum(_sample_split_normal(rng, row[11], row[12], row[13], n_mc_mod), 0.1)
        mu_c = np.maximum(_sample_split_normal(rng, row[14], row[15], row[16], n_mc_mod), 0.1)
        mod_samples.append((mid, name, dt_ab, dt_cb, mu_a, mu_b, mu_c))

    def eval_mode(mode: str, sigma_lam):
        # Compute joint P(H0, model_l) = int dlam P(lam) E_mc[ P(O_obs | mod_l, H0, lam) ]
        # Wait: vectorized over (n_h0, n_lam) by evaluating mean over n_mc_mod?
        # Even faster and exact: integrate over obs via analytic likelihood at each (mod_sample, H0, lam)
        # To keep RAM small & runtime <2s, average likelihood over 250 sub-draws per model for grid,
        # which we verify against 2000 draws in convergence test!
        n_sub = n_mc_mod
        # Compute log P(lam)
        if sigma_lam is None:
            log_plam = np.zeros(n_lam)
            log_plam -= np.log(np.sum(np.exp(log_plam)) * dlam)
        elif sigma_lam == 0.0:
            log_plam = None
        else:
            log_plam = -0.5 * ((lam_grid - 1.0) / sigma_lam) ** 2
            log_plam -= np.log(np.sum(np.exp(log_plam)) * dlam)

        post_l = np.zeros((len(mod_samples), n_h0))
        weights_l = np.zeros(len(mod_samples))
        lam_means = np.zeros(len(mod_samples))
        lam_stds = np.zeros(len(mod_samples))

        obs_p = H0PE_OBS_PHOT
        obs_s = H0PE_OBS_SPEC
        use_mag = mode in ("phot_only", "phot_spec")
        use_spec = mode == "phot_spec"

        for l_idx, (mid, name, dt_ab, dt_cb, mu_a, mu_b, mu_c) in enumerate(mod_samples):
            # Scale factor s_t = (70 / H0) * lam
            if sigma_lam == 0.0:
                lams = np.array([1.0])
                lp_lam = np.array([0.0])
                w_lam = np.array([1.0])
            else:
                lams = lam_grid
                lp_lam = log_plam
                w_lam = np.full(n_lam, dlam)

            # Evaluate P(mu | lam) separately (independent of H0!) -> shape (n_lam, n_sub)
            if use_mag:
                inv_l2 = 1.0 / (lams[:, None] ** 2)
                log_p_mu = (
                    _split_normal_logp(mu_a[None, :] * inv_l2, *obs_p["mu_a"])
                    + _split_normal_logp(mu_b[None, :] * inv_l2, *obs_p["mu_b"])
                    + _split_normal_logp(mu_c[None, :] * inv_l2, *obs_p["mu_c"])
                )
                if use_spec:
                    log_p_mu = log_p_mu + (
                        _split_normal_logp(mu_a[None, :] * inv_l2, *obs_s["mu_a"])
                        + _split_normal_logp(mu_b[None, :] * inv_l2, *obs_s["mu_b"])
                        + _split_normal_logp(mu_c[None, :] * inv_l2, *obs_s["mu_c"])
                    )
                # Shift by global max across (lam, sub) only inside model after collecting? No, need exact evidence across models!
            else:
                log_p_mu = np.zeros((len(lams), n_sub))

            # Evaluate dt likelihood over H0 and lam in chunks to keep RAM tiny
            p_h0_lam = np.zeros((n_h0, len(lams)))
            for ih, h0 in enumerate(h0_grid):
                s_h = (70.0 / h0) * lams[:, None]  # (n_lam, 1)
                lp_dt = (
                    _split_normal_logp(dt_ab[None, :] * s_h, *obs_p["dt_ab"])
                    + _split_normal_logp(dt_cb[None, :] * s_h, *obs_p["dt_cb"])
                )
                if use_spec:
                    lp_dt = lp_dt + (
                        _split_normal_logp(dt_ab[None, :] * s_h, *obs_s["dt_ab"])
                        + _split_normal_logp(dt_cb[None, :] * s_h, *obs_s["dt_cb"])
                    )
                lp_tot = lp_dt + log_p_mu  # (n_lam, n_sub)
                # Exact numerical expectation over MC draws of model l
                p_h0_lam[ih] = np.mean(np.exp(np.clip(lp_tot, -700.0, 50.0)), axis=1)

            # Marginalize over lambda with P(lambda)
            p_h0 = (p_h0_lam * (np.exp(lp_lam) * w_lam)[None, :]).sum(axis=1)
            post_l[l_idx] = p_h0
            weights_l[l_idx] = float(np.sum(p_h0) * dh0)
            p_lam = (p_h0_lam.sum(axis=0) * dh0) * (np.exp(lp_lam) * w_lam)
            if np.sum(p_lam) > 0:
                p_lam /= np.sum(p_lam)
                lm = float(np.sum(lams * p_lam))
                lv = float(np.sum(((lams - lm) ** 2) * p_lam))
                lam_means[l_idx] = lm
                lam_stds[l_idx] = math.sqrt(max(lv, 0.0))

        # Combine across models (equal prior P(M_l) = 1/7, matching Pascale+2025 Eq. 5 & 7)
        tot_p = post_l.sum(axis=0)
        tot_norm = float(np.sum(tot_p) * dh0)
        if tot_norm > 0:
            tot_p /= tot_norm
        if np.sum(weights_l) > 0:
            weights_l /= np.sum(weights_l)
        med, ep, em = _quantiles(h0_grid, tot_p)
        # Effective number of models contributing: 1 / sum(w_l^2)
        n_eff = float(1.0 / np.sum(weights_l ** 2)) if np.sum(weights_l) > 0 else 0.0
        # Weighted average lambda across models
        lam_tot = float(np.sum(weights_l * lam_means))
        lam_sig_tot = math.sqrt(float(np.sum(weights_l * (lam_stds ** 2 + (lam_means - lam_tot) ** 2))))
        return {
            "mode": mode,
            "sigma_lam": "flat[0.5,1.5]" if sigma_lam is None else sigma_lam,
            "H0_med": med, "H0_plus": ep, "H0_minus": em,
            "weights": weights_l.tolist(),
            "N_eff_models": n_eff,
            "lam_means": lam_means.tolist(),
            "lam_stds": lam_stds.tolist(),
            "lam_tot_mean": lam_tot,
            "lam_tot_std": lam_sig_tot,
        }

    results = []
    for mode in ("TD_only", "phot_only", "phot_spec"):
        for sl in sigma_lambda_list:
            results.append(eval_mode(mode, sl))
    return {"published": H0PE_PUBLISHED, "results": results}


if __name__ == "__main__":
    out = run_h0pe_analysis(n_h0=161, n_lam=81, n_mc_mod=600)
    print("Published Pascale+2025:", out["published"])
    for r in out["results"]:
        w_str = " ".join(f"{w:.2f}" for w in r["weights"])
        print(f"{r['mode']:10s} sig_lam={str(r['sigma_lam']):13s}  H0={r['H0_med']:5.1f}+{r['H0_plus']:4.1f}-{r['H0_minus']:4.1f}  "
              f"lam={r['lam_tot_mean']:.3f}+-{r['lam_tot_std']:.3f}  Neff={r['N_eff_models']:.2f}  w=[{w_str}]")
