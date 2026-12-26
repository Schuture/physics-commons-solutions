"""Exact Bayesian evidence and posterior inference: Student-t Mixture AIS + Tempered SMC cross-check."""
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln, logsumexp


def _log_mv_t_pdf(x, mean, cov, df):
    """Log density of multivariate Student-t(mean, cov, df) for x of shape (N, d)."""
    d = x.shape[1]
    L = np.linalg.cholesky(cov)
    diff = (x - mean[None, :]).T  # (d, N)
    sol = np.linalg.solve(L, diff)
    maha2 = np.sum(sol * sol, axis=0)
    logdet = 2.0 * np.sum(np.log(np.diag(L)))
    const = gammaln(0.5 * (df + d)) - gammaln(0.5 * df) - 0.5 * d * np.log(df * np.pi) - 0.5 * logdet
    return const - 0.5 * (df + d) * np.log1p(maha2 / df)


def _sample_mv_t(mean, cov, df, n, rng):
    d = len(mean)
    L = np.linalg.cholesky(cov)
    z = rng.standard_normal((n, d)) @ L.T
    g = rng.chisquare(df, size=n) / df
    return mean[None, :] + z / np.sqrt(g[:, None])


def _make_pd(cov, min_scale=1e-10, max_eig_ratio=1e10):
    cov = 0.5 * (cov + cov.T)
    evals, evecs = np.linalg.eigh(cov)
    top = max(float(np.max(evals)), min_scale)
    floor = max(min_scale, top / max_eig_ratio)
    evals = np.maximum(evals, floor)
    cov_pd = (evecs * evals[None, :]) @ evecs.T
    return 0.5 * (cov_pd + cov_pd.T)


def find_map(logpost_fn, x0, step_scales, maxiter=3500):
    """Multi-start Nelder-Mead MAP finder minimizing -logpost(x)."""
    x0 = np.asarray(x0, dtype=np.float64)
    sc = np.asarray(step_scales, dtype=np.float64)
    d = len(x0)

    def obj(x):
        lp = float(logpost_fn(x[None, :])[0])
        return -lp if np.isfinite(lp) else 1e30

    # Build initial simplex scaled to parameter scales
    best_x, best_f = x0.copy(), obj(x0)
    starts = [x0]
    rng_s = np.random.default_rng(12345)
    for _ in range(2):
        cand = x0 + rng_s.normal(0.0, 0.3 * sc)
        if obj(cand) < 1e20:
            starts.append(cand)
    for s in starts:
        simplex = np.tile(s, (d + 1, 1))
        for j in range(d):
            simplex[j + 1, j] += sc[j]
        res = minimize(obj, s, method="Nelder-Mead",
                       options={"initial_simplex": simplex, "xatol": 1e-6, "fatol": 1e-6, "maxiter": maxiter})
        if res.fun < best_f:
            best_f = float(res.fun)
            best_x = res.x.copy()
    return best_x, -best_f


def estimate_hessian_cov(logpost_fn, x_map, step_scales):
    """Central finite-difference Hessian of -logpost at x_map, with safe PD inversion."""
    d = len(x_map)
    h = np.asarray(step_scales, dtype=np.float64) * 1e-2
    f0 = float(logpost_fn(x_map[None, :])[0])
    # Shrink step if stepping outside support
    for j in range(d):
        for _ in range(10):
            xp = x_map.copy(); xp[j] += h[j]
            xm = x_map.copy(); xm[j] -= h[j]
            if np.isfinite(logpost_fn(xp[None, :])[0]) and np.isfinite(logpost_fn(xm[None, :])[0]):
                break
            h[j] *= 0.5
    H = np.zeros((d, d), dtype=np.float64)
    # Collect all evaluation points for vectorized evaluation
    pts = []
    meta = []
    for i in range(d):
        xp = x_map.copy(); xp[i] += h[i]
        xm = x_map.copy(); xm[i] -= h[i]
        pts.extend([xp, xm])
        meta.append(("diag", i, i))
        for j in range(i + 1, d):
            xpp = x_map.copy(); xpp[i] += h[i]; xpp[j] += h[j]
            xpm = x_map.copy(); xpm[i] += h[i]; xpm[j] -= h[j]
            xmp = x_map.copy(); xmp[i] -= h[i]; xmp[j] += h[j]
            xmm = x_map.copy(); xmm[i] -= h[i]; xmm[j] -= h[j]
            pts.extend([xpp, xpm, xmp, xmm])
            meta.append(("off", i, j))
    vals = -logpost_fn(np.array(pts))
    k = 0
    for kind, i, j in meta:
        if kind == "diag":
            fp, fm = vals[k], vals[k + 1]
            k += 2
            if np.isfinite(fp) and np.isfinite(fm):
                H[i, i] = (fp - 2.0 * (-f0) + fm) / (h[i] * h[i])
            else:
                H[i, i] = 1.0 / (step_scales[i] ** 2)
        else:
            fpp, fpm, fmp, fmm = vals[k], vals[k + 1], vals[k + 2], vals[k + 3]
            k += 4
            if np.all(np.isfinite([fpp, fpm, fmp, fmm])):
                val = (fpp - fpm - fmp + fmm) / (4.0 * h[i] * h[j])
                H[i, j] = H[j, i] = val
    # Scale into correlation units for numerical stability
    D = np.sqrt(np.maximum(np.diag(H), 1e-12))
    inv_D = 1.0 / D
    H_s = (H * inv_D[:, None]) * inv_D[None, :]
    H_s = 0.5 * (H_s + H_s.T)
    evals, evecs = np.linalg.eigh(H_s)
    evals = np.maximum(evals, 1e-3)
    cov_s = (evecs / evals[None, :]) @ evecs.T
    cov = (cov_s * inv_D[:, None]) * inv_D[None, :]
    return _make_pd(cov, min_scale=1e-12, max_eig_ratio=1e12)


def _fit_t_mixture(x, w_norm, n_comp=3, df=5.0, rng=None):
    """Weighted EM fit of a Student-t mixture (fixed df) to importance-weighted samples."""
    N, d = x.shape
    if rng is None:
        rng = np.random.default_rng(0)
    # Weighted mean & cov
    mu0 = w_norm @ x
    dx0 = x - mu0[None, :]
    cov0 = _make_pd((dx0 * w_norm[:, None]).T @ dx0, min_scale=1e-12)
    if n_comp == 1:
        return [1.0], [mu0], [cov0]

    # Resample subset for stable initialization
    idx = rng.choice(N, size=min(n_comp, N), replace=False, p=w_norm)
    means = [x[i].copy() for i in idx]
    covs = [cov0.copy() * 0.6 for _ in range(n_comp)]
    weights = np.full(n_comp, 1.0 / n_comp, dtype=np.float64)

    for _ in range(12):
        # E-step
        log_resp = np.empty((N, n_comp), dtype=np.float64)
        u_m = np.empty((N, n_comp), dtype=np.float64)
        for k in range(n_comp):
            L = np.linalg.cholesky(covs[k])
            sol = np.linalg.solve(L, (x - means[k][None, :]).T)
            maha2 = np.sum(sol * sol, axis=0)
            logdet = 2.0 * np.sum(np.log(np.diag(L)))
            const = gammaln(0.5 * (df + d)) - gammaln(0.5 * df) - 0.5 * d * np.log(df * np.pi) - 0.5 * logdet
            log_resp[:, k] = np.log(max(weights[k], 1e-12)) + const - 0.5 * (df + d) * np.log1p(maha2 / df)
            u_m[:, k] = (df + d) / (df + maha2)
        lse = logsumexp(log_resp, axis=1, keepdims=True)
        resp = np.exp(log_resp - lse)
        # M-step weighted by w_norm
        wr = w_norm[:, None] * resp
        nk = np.sum(wr, axis=0)
        valid_k = nk > 1e-4
        if not np.all(valid_k):
            # Drop collapsed components
            n_comp = int(np.sum(valid_k))
            if n_comp <= 1:
                return [1.0], [mu0], [cov0]
            wr = wr[:, valid_k]
            u_m = u_m[:, valid_k]
            nk = nk[valid_k]
            means = [means[k] for k in range(len(valid_k)) if valid_k[k]]
            covs = [covs[k] for k in range(len(valid_k)) if valid_k[k]]
            weights = nk / np.sum(nk)
        else:
            weights = nk / np.sum(nk)
        for k in range(n_comp):
            w_u = wr[:, k] * u_m[:, k]
            denom = np.sum(w_u)
            means[k] = (w_u @ x) / denom
            dx = x - means[k][None, :]
            ck = (dx * w_u[:, None]).T @ dx / nk[k]
            covs[k] = _make_pd(ck + 0.02 * cov0, min_scale=1e-12)
    return list(weights), means, covs


def ais_evidence(loglike_fn, logprior_fn, x0, step_scales, rng,
                 n_adapt=15000, n_eval=60000, n_rounds=3, n_comp=3, df_eval=5.0,
                 wide_frac=0.12, wide_scale=2.6, batch_size=20000, x_map_hint=None):
    """Unbiased Adaptive Student-t Mixture Importance Sampling for log-evidence and posterior."""
    def logpost_fn(x):
        lp = logprior_fn(x)
        ok = np.isfinite(lp)
        out = np.full(len(x), -np.inf, dtype=np.float64)
        if np.any(ok):
            ll = loglike_fn(x[ok])
            out[ok] = lp[ok] + ll
        return out

    if x_map_hint is None:
        x_map, lp_map = find_map(logpost_fn, x0, step_scales)
    else:
        x_map = np.asarray(x_map_hint, dtype=np.float64)
        lp_map = float(logpost_fn(x_map[None, :])[0])
    cov_init = estimate_hessian_cov(logpost_fn, x_map, step_scales)

    # Initial wide single-t proposal
    mix_w = [1.0]
    mix_m = [x_map]
    mix_c = [cov_init * 1.4]
    mix_df = [df_eval]

    def sample_and_score(n, mw, mm, mc, mdf):
        counts = rng.multinomial(n, mw)
        xs = []
        for k, ck in enumerate(counts):
            if ck > 0:
                xs.append(_sample_mv_t(mm[k], mc[k], mdf[k], ck, rng))
        x = np.vstack(xs)
        perm = rng.permutation(n)
        x = x[perm]
        logq = np.empty((n, len(mw)), dtype=np.float64)
        for k in range(len(mw)):
            logq[:, k] = np.log(mw[k]) + _log_mv_t_pdf(x, mm[k], mc[k], mdf[k])
        lq = logsumexp(logq, axis=1)
        lp = np.empty(n, dtype=np.float64)
        ll = np.empty(n, dtype=np.float64)
        for start in range(0, n, batch_size):
            sl = slice(start, min(n, start + batch_size))
            lp_s = logprior_fn(x[sl])
            lp[sl] = lp_s
            ll_s = np.full(len(lp_s), -np.inf, dtype=np.float64)
            ok = np.isfinite(lp_s)
            if np.any(ok):
                ll_s[ok] = loglike_fn(x[sl][ok])
            ll[sl] = ll_s
        logw = lp + ll - lq
        return x, ll, lp, logw

    # Adaptive rounds (discarded for unbiasedness)
    for r in range(n_rounds):
        x, ll, lp, logw = sample_and_score(n_adapt, mix_w, mix_m, mix_c, mix_df)
        fin = np.isfinite(logw)
        if np.sum(fin) < 50:
            # Inflate covariance and retry
            mix_c = [c * 2.5 for c in mix_c]
            continue
        lw_fin = logw[fin]
        lse = logsumexp(lw_fin)
        wn = np.exp(lw_fin - lse)
        x_fin = x[fin]
        # Track better MAP if found
        best_i = np.argmax(lp[fin] + ll[fin])
        if (lp[fin][best_i] + ll[fin][best_i]) > lp_map:
            x_map = x_fin[best_i].copy()
            lp_map = float(lp[fin][best_i] + ll[fin][best_i])
        mw, mm, mc = _fit_t_mixture(x_fin, wn, n_comp=n_comp, df=df_eval, rng=rng)
        # Keep slight inflation + a wide defensive heavy-tailed component
        mu_all = wn @ x_fin
        dx = x_fin - mu_all[None, :]
        cov_all = _make_pd((dx * wn[:, None]).T @ dx, min_scale=1e-12)
        mix_w = [(1.0 - wide_frac) * w for w in mw] + [wide_frac]
        mix_m = mm + [mu_all]
        mix_c = [c * 1.15 for c in mc] + [cov_all * wide_scale]
        mix_df = [df_eval] * len(mw) + [3.0]

    # Final frozen independent evaluation (strictly unbiased!)
    x, ll, lp, logw = sample_and_score(n_eval, mix_w, mix_m, mix_c, mix_df)
    fin = np.isfinite(logw)
    n_fin = int(np.sum(fin))
    if n_fin < 20:
        raise RuntimeError(f"AIS failed: only {n_fin} finite weights")
    lw_fin = logw[fin]
    lse = logsumexp(lw_fin)
    lnZ = float(lse - np.log(n_eval))
    # Normalized ratios r_i = w_i / (N * Z_hat) -> sum r_i = 1; unbiased Var(Z_hat)/Z^2 = (1/N) * mean((N r_i - 1)^2)
    w_norm = np.exp(lw_fin - lse)
    # Include zeros from non-finite points!
    sum_w2_ratio = float(np.sum(w_norm * w_norm))
    var_rel = max(sum_w2_ratio - 1.0 / n_eval, 0.0)
    lnZ_err = float(np.sqrt(var_rel))
    ess = float(1.0 / sum_w2_ratio)
    max_w_frac = float(np.max(w_norm))

    x_fin = x[fin]
    ll_fin = ll[fin]
    lp_fin = lp[fin]
    mean_lnL = float(w_norm @ ll_fin)
    occam_kl = float(mean_lnL - lnZ)
    # MAP (take best of optimizer and evaluated draws)
    best_i = int(np.argmax(lp_fin + ll_fin))
    if (lp_fin[best_i] + ll_fin[best_i]) > lp_map:
        x_map = x_fin[best_i].copy()
        lp_map = float(lp_fin[best_i] + ll_fin[best_i])
    ll_map = float(loglike_fn(x_map[None, :])[0])
    chi2_map = -2.0 * ll_map
    # Posterior mean and DIC
    theta_mean = w_norm @ x_fin
    ll_at_mean = float(loglike_fn(theta_mean[None, :])[0]) if np.isfinite(logprior_fn(theta_mean[None, :])[0]) else ll_map
    D_bar = -2.0 * mean_lnL
    D_hat = -2.0 * ll_at_mean
    p_D = float(D_bar - D_hat)
    dic = float(D_bar + p_D)
    theta_cov = (x_fin - theta_mean[None, :]).T @ ((x_fin - theta_mean[None, :]) * w_norm[:, None])
    theta_std = np.sqrt(np.maximum(np.diag(theta_cov), 0.0))

    return dict(
        lnZ=lnZ, lnZ_err=lnZ_err, ess=ess, max_w_frac=max_w_frac, n_eval=n_eval, n_fin=n_fin,
        mean_lnL=mean_lnL, occam_kl=occam_kl, chi2_map=chi2_map, p_D=p_D, dic=dic,
        x_map=x_map, theta_mean=theta_mean, theta_std=theta_std, theta_cov=theta_cov,
        samples=x_fin, w_norm=w_norm, ll=ll_fin, lp=lp_fin,
    )


def smc_evidence(loglike_fn, prior_sample_fn, logprior_fn, rng,
                 n_particles=3000, ess_frac=0.65, n_mcmc=12):
    """Independent tempered Sequential Monte Carlo (SMC) starting directly from the exact prior."""
    x = prior_sample_fn(n_particles, rng)
    d = x.shape[1]
    lp = logprior_fn(x)
    ll = np.full(n_particles, -np.inf, dtype=np.float64)
    ok = np.isfinite(lp)
    ll[ok] = loglike_fn(x[ok])
    # Replace any invalid initial prior points (e.g. ODE/early-DE fail) cleanly -> weight 0 in step 1
    beta = 0.0
    lnZ = 0.0
    n_steps = 0
    scale = 2.38 / np.sqrt(d)

    # First handle any -inf likelihood particles carefully in tempering
    while beta < 1.0 - 1e-12:
        n_steps += 1
        # Bisection for next beta so ESS(dw) = ess_frac * n_particles
        def ess_for_db(db):
            lw = np.where(np.isfinite(ll), db * ll, -np.inf)
            lse = logsumexp(lw)
            wn = np.exp(lw - lse)
            return float(1.0 / np.sum(wn * wn))

        rem = 1.0 - beta
        if ess_for_db(rem) >= ess_frac * n_particles:
            db = rem
        else:
            lo, hi = 0.0, rem
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if ess_for_db(mid) >= ess_frac * n_particles:
                    lo = mid
                else:
                    hi = mid
            db = max(lo, 1e-7)
            if beta + db > 1.0:
                db = 1.0 - beta

        lw = np.where(np.isfinite(ll), db * ll, -np.inf)
        lse = logsumexp(lw)
        lnZ += float(lse - np.log(n_particles))
        wn = np.exp(lw - lse)
        beta += db

        # Systematic resampling
        u0 = rng.uniform(0.0, 1.0 / n_particles)
        cdf = np.cumsum(wn)
        cdf[-1] = 1.0
        u = u0 + np.arange(n_particles) / n_particles
        idx = np.searchsorted(cdf, u)
        x = x[idx].copy()
        ll = ll[idx].copy()
        lp = lp[idx].copy()

        # Empirical covariance for RWM rejuvenation
        mu = np.mean(x, axis=0)
        dx = x - mu[None, :]
        cov = _make_pd((dx.T @ dx) / max(n_particles - 1, 1), min_scale=1e-12)
        L_prop = np.linalg.cholesky(cov) * scale

        n_acc = 0
        cur_logp = lp + beta * ll
        for _ in range(n_mcmc):
            prop = x + rng.standard_normal((n_particles, d)) @ L_prop.T
            lp_p = logprior_fn(prop)
            ll_p = np.full(n_particles, -np.inf, dtype=np.float64)
            ok_p = np.isfinite(lp_p)
            if np.any(ok_p):
                ll_p[ok_p] = loglike_fn(prop[ok_p])
            prop_logp = np.where(ok_p, lp_p + beta * ll_p, -np.inf)
            log_alpha = prop_logp - cur_logp
            acc = np.log(rng.uniform(size=n_particles)) < log_alpha
            x[acc] = prop[acc]
            lp[acc] = lp_p[acc]
            ll[acc] = ll_p[acc]
            cur_logp[acc] = prop_logp[acc]
            n_acc += int(np.sum(acc))
        acc_rate = n_acc / (n_particles * n_mcmc)
        # Adapt proposal scale gently for next step
        if acc_rate < 0.15:
            scale *= 0.65
        elif acc_rate > 0.45:
            scale *= 1.3
        scale = float(np.clip(scale, 0.05, 3.0))

    return dict(lnZ=float(lnZ), n_steps=n_steps, samples=x, ll=ll, lp=lp,
                w_norm=np.full(n_particles, 1.0 / n_particles, dtype=np.float64),
                mean_lnL=float(np.mean(ll)), theta_mean=np.mean(x, axis=0), theta_std=np.std(x, axis=0))


def weighted_quantile(vals, w, qs):
    vals = np.asarray(vals, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    order = np.argsort(vals)
    vs = vals[order]
    cs = np.cumsum(w[order])
    cs /= cs[-1]
    return np.interp(qs, cs, vs)


def compute_de_diagnostics(eval_w_lnf_fn, samples, w_norm, z_diag, z_report=(0.0, 0.2, 0.5, 0.7, 1.0, 1.5, 2.0),
                           max_sub=25000, rng=None):
    """Compute exact weighted posterior diagnostics for w(z), phantom crossing, z_c, and f_DE peak."""
    if rng is None:
        rng = np.random.default_rng(7)
    N = len(w_norm)
    if N > max_sub:
        # Subsample proportionally to keep exact expectation with negligible variance
        idx = rng.choice(N, size=max_sub, replace=True, p=w_norm)
        s = samples[idx]
        w = np.full(max_sub, 1.0 / max_sub, dtype=np.float64)
    else:
        s = samples
        w = w_norm / np.sum(w_norm)

    w_grid, lnf_grid = eval_w_lnf_fn(s[:, 3:], z_diag)  # (M, G)
    M = len(w)

    # w(z) quantiles at reported redshifts
    w_stats = {}
    for zr in z_report:
        j = int(np.argmin(np.abs(z_diag - zr)))
        q16, q50, q84, q025, q975 = weighted_quantile(w_grid[:, j], w, [0.15865, 0.5, 0.84135, 0.025, 0.975])
        w_stats[f"z={zr:.1f}"] = dict(
            median=float(q50), lo68=float(q16), hi68=float(q84), lo95=float(q025), hi95=float(q975),
            mean=float(w @ w_grid[:, j]), std=float(np.sqrt(max(w @ (w_grid[:, j] - (w @ w_grid[:, j])) ** 2, 0.0))),
        )

    # Features on z <= 1.0 and z <= z_max
    m_z1 = z_diag <= 1.0 + 1e-12
    w0 = w_grid[:, 0]
    p_w0_gt_m1 = float(np.sum(w[w0 > -1.0]))
    has_phantom_z1 = np.any(w_grid[:, m_z1] < -1.0, axis=1)
    has_quint_z1 = np.any(w_grid[:, m_z1] > -1.0, axis=1)
    cross_z1_any = has_phantom_z1 & has_quint_z1
    cross_desi_z1 = (w0 > -1.0) & has_phantom_z1
    non_cross_ge_m1_all = np.all(w_grid >= -1.0, axis=1)
    non_cross_le_m1_all = np.all(w_grid <= -1.0, axis=1)
    has_phantom_all = np.any(w_grid < -1.0, axis=1)

    # Count crossings on z <= 2.5 and locate first crossing z_c going back from z=0
    m_z25 = z_diag <= 2.5 + 1e-12
    z_sub = z_diag[m_z25]
    dw = w_grid[:, m_z25] + 1.0
    sgn = np.sign(dw)
    # Treat exact 0 as positive for crossing check
    sgn[sgn == 0] = 1.0
    flips = (sgn[:, :-1] * sgn[:, 1:]) < 0
    n_cross = np.sum(flips, axis=1)
    p_multi_cross = float(np.sum(w[n_cross >= 2]))

    zc_vals = []
    zc_wts = []
    has_flip = flips.any(axis=1)
    for i in np.where(has_flip)[0]:
        j = int(np.argmax(flips[i]))
        d0, d1 = dw[i, j], dw[i, j + 1]
        frac = -d0 / (d1 - d0) if d1 != d0 else 0.5
        zc_vals.append(z_sub[j] + frac * (z_sub[j + 1] - z_sub[j]))
        zc_wts.append(w[i])
    if zc_vals:
        q16, q50, q84 = weighted_quantile(zc_vals, zc_wts, [0.15865, 0.5, 0.84135])
        zc_summary = dict(median=float(q50), lo68=float(q16), hi68=float(q84), frac=float(np.sum(zc_wts)))
    else:
        zc_summary = dict(median=None, lo68=None, hi68=None, frac=0.0)

    # Peak of f_DE(z) on z in [0, 2.5]
    if lnf_grid is not None:
        lnf_sub = lnf_grid[:, m_z25]
        pk_idx = np.argmax(lnf_sub, axis=1)
        z_pk = z_sub[pk_idx]
        f_pk = np.exp(np.clip(lnf_sub[np.arange(M), pk_idx], -50.0, 50.0))
        zpk_16, zpk_50, zpk_84 = weighted_quantile(z_pk, w, [0.15865, 0.5, 0.84135])
        fpk_16, fpk_50, fpk_84 = weighted_quantile(f_pk, w, [0.15865, 0.5, 0.84135])
        p_fde_gt1 = float(np.sum(w[f_pk > 1.001]))
        peak_info = dict(
            z_peak_med=float(zpk_50), z_peak_lo68=float(zpk_16), z_peak_hi68=float(zpk_84),
            f_peak_med=float(fpk_50), f_peak_lo68=float(fpk_16), f_peak_hi68=float(fpk_84),
            p_f_peak_gt1=p_fde_gt1,
        )
    else:
        peak_info = {}

    return dict(
        w_stats=w_stats,
        p_w0_gt_m1=p_w0_gt_m1,
        p_phantom_z1=float(np.sum(w[has_phantom_z1])),
        p_cross_z1_any=float(np.sum(w[cross_z1_any])),
        p_cross_desi_z1=float(np.sum(w[cross_desi_z1])),
        p_noncross_ge_m1_all=float(np.sum(w[non_cross_ge_m1_all])),
        p_noncross_le_m1_all=float(np.sum(w[non_cross_le_m1_all])),
        p_phantom_all=float(np.sum(w[has_phantom_all])),
        p_multi_cross=p_multi_cross,
        zc=zc_summary,
        f_de_peak=peak_info,
    )
