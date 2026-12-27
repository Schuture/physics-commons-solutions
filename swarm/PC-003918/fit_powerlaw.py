"""Rigorous discrete power-law fitting (Clauset-Shalizi-Newman 2009)
for avalanche size distributions P(s) ~ s^{-tau} on integers s >= s_min.
Uses exact Hurwitz zeta MLE, KS statistic, and Vuong log-likelihood ratio tests
against discrete exponential, lognormal, and exponentially truncated power law.
"""
import numpy as np
from scipy import optimize, special, stats


def zeta_hurwitz(tau, xmin):
    return float(special.zeta(tau, xmin))


def discrete_pl_loglik(data_tail, tau, xmin):
    if tau <= 1.0001:
        return -np.inf
    n = len(data_tail)
    return float(-tau * np.sum(np.log(data_tail)) - n * np.log(zeta_hurwitz(tau, xmin)))


def fit_discrete_pl(data, xmin):
    tail = data[data >= xmin]
    n = len(tail)
    if n < 20:
        return None
    # Maximize log-likelihood over tau > 1.01
    s_log = float(np.sum(np.log(tail)))
    def neg_ll(tau):
        return tau * s_log + n * np.log(float(special.zeta(tau, xmin)))
    res = optimize.minimize_scalar(neg_ll, bounds=(1.05, 6.0), method="bounded")
    tau = float(res.x)
    ll = -float(res.fun)
    # Exact standard error via Fisher information (numerical 2nd derivative)
    h = 1e-4
    d2 = (neg_ll(tau + h) - 2 * neg_ll(tau) + neg_ll(tau - h)) / (h * h)
    se = float(1.0 / np.sqrt(d2)) if d2 > 0 else np.nan
    # KS distance between empirical CDF and fitted discrete power-law CDF on [xmin, max(tail)]
    vals, counts = np.unique(tail, return_counts=True)
    emp_cdf = np.cumsum(counts) / n
    z0 = float(special.zeta(tau, xmin))
    # P(S <= v) = 1 - zeta(tau, v+1) / zeta(tau, xmin)
    mod_cdf = np.array([1.0 - float(special.zeta(tau, v + 1)) / z0 for v in vals])
    # Exact two-sided KS distance between right-continuous CDFs F_emp(v) and F_mod(v)
    # Note: for discrete distributions supported on integers >= xmin, both jump only at integers,
    # so sup_x |F_emp(x) - F_mod(x)| = max_{v in vals} |F_emp(v) - F_mod(v)| (exact, since F_emp is flat between vals
    # and F_mod increases between vals -> wait, check left limit at v: |F_emp(v_prev) - F_mod(v-1)|!).
    mod_prev = np.array([0.0] + [1.0 - float(special.zeta(tau, v)) / z0 for v in vals[1:]])
    emp_prev = np.concatenate([[0.0], emp_cdf[:-1]])
    ks = float(np.max(np.maximum(np.abs(emp_cdf - mod_cdf), np.abs(emp_prev - mod_prev))))
    return dict(xmin=int(xmin), n_tail=int(n), tau=tau, se=se, ks=ks, ll=ll,
                xmax=int(vals[-1]), decades=float(np.log10(vals[-1] / xmin)))


def fit_discrete_exp(tail, xmin):
    # P(s) = (1 - e^{-lam}) e^{-lam (s - xmin)}, s >= xmin
    m = float(np.mean(tail - xmin))
    if m <= 0:
        return None
    lam = float(np.log1p(1.0 / m))
    p = 1.0 - np.exp(-lam)
    ll_i = np.log(p) - lam * (tail - xmin)
    return dict(lam=lam, ll=float(np.sum(ll_i)), ll_i=ll_i)


def fit_discrete_trunc_pl(tail, xmin):
    # P(s) proportional to s^{-tau} * exp(-lam * s), s >= xmin
    smax_eval = max(int(tail.max()) * 4, 2000)
    grid = np.arange(xmin, smax_eval + 1, dtype=np.float64)
    log_grid = np.log(grid)
    log_t = np.log(tail.astype(np.float64))
    n = len(tail)
    def neg_ll(params):
        tau, log_lam = params
        lam = np.exp(log_lam)
        if tau < 0.0 or tau > 6.0 or lam > 5.0:
            return 1e30
        lw = -tau * log_grid - lam * grid
        lZ = float(special.logsumexp(lw))
        return float(tau * np.sum(log_t) + lam * np.sum(tail) + n * lZ)
    res = optimize.minimize(neg_ll, [2.0, np.log(0.01)], method="Nelder-Mead",
                            options={"maxiter": 400})
    tau, log_lam = res.x
    lam = float(np.exp(log_lam))
    lw = -tau * log_grid - lam * grid
    lZ = float(special.logsumexp(lw))
    ll_i = -tau * log_t - lam * tail - lZ
    return dict(tau=float(tau), lam=lam, cutoff=float(1.0 / lam), ll=float(np.sum(ll_i)), ll_i=ll_i)


def fit_discrete_lognorm(tail, xmin):
    # Discrete approximation: P(s) proportional to (1/s) exp(-(ln s - mu)^2 / (2 sigma^2)), s >= xmin
    # Use tail cutoff up to large value via exact erfc normalization for continuous or grid sum.
    # For xmin >= 1, grid sum for s <= 10^5 + integral tail is fast & exact.
    log_t = np.log(tail.astype(np.float64))
    n = len(tail)
    def ll_pointwise(mu, sigma, vals):
        if sigma <= 0.05:
            return np.full_like(vals, -1e30, dtype=np.float64)
        # Exact continuous-interval probability P(s - 0.5 <= X < s + 0.5 | X >= xmin - 0.5)
        a = (np.log(np.maximum(1e-12, vals - 0.5)) - mu) / (sigma * np.sqrt(2.0))
        b = (np.log(vals + 0.5) - mu) / (sigma * np.sqrt(2.0))
        lo = (np.log(max(1e-12, xmin - 0.5)) - mu) / (sigma * np.sqrt(2.0))
        num = 0.5 * (special.erf(b) - special.erf(a))
        den = 0.5 * special.erfc(lo)
        p = np.maximum(num / max(den, 1e-300), 1e-300)
        return np.log(p)
    mu0 = float(np.mean(log_t))
    sig0 = max(0.3, float(np.std(log_t)))
    def neg_ll(params):
        mu, log_sig = params
        sig = np.exp(log_sig)
        if sig < 0.05 or sig > 10.0:
            return 1e30
        return -float(np.sum(ll_pointwise(mu, sig, tail.astype(np.float64))))
    res = optimize.minimize(neg_ll, [mu0, np.log(sig0)], method="Nelder-Mead",
                            options={"maxiter": 400})
    mu, sig = float(res.x[0]), float(np.exp(res.x[1]))
    ll_i = ll_pointwise(mu, sig, tail.astype(np.float64))
    return dict(mu=mu, sigma=sig, ll=float(np.sum(ll_i)), ll_i=ll_i)


def vuong_llr(ll1, ll2):
    d = ll1 - ll2
    n = len(d)
    R = float(np.sum(d))
    s = float(np.std(d, ddof=1))
    if s <= 0:
        return R, 0.0, 1.0
    z = R / (np.sqrt(n) * s)
    p = float(2.0 * stats.norm.sf(abs(z)))
    return R, float(z), p


def analyze_avalanches(data, xmin_candidates=(1, 2, 3, 4, 5)):
    data = np.asarray(data, dtype=np.int64)
    if len(data) < 50:
        return None
    best = None
    for xm in xmin_candidates:
        r = fit_discrete_pl(data, xm)
        if r is not None and r["n_tail"] >= 50:
            if best is None or r["ks"] < best["ks"]:
                best = r
    if best is None:
        return None
    xm = best["xmin"]
    tail = data[data >= xm].astype(np.float64)
    z0 = float(special.zeta(best["tau"], xm))
    pl_lli = -best["tau"] * np.log(tail) - np.log(z0)
    ex = fit_discrete_exp(tail, xm)
    ln = fit_discrete_lognorm(tail, xm)
    tp = fit_discrete_trunc_pl(tail, xm)
    R_exp, z_exp, p_exp = vuong_llr(pl_lli, ex["ll_i"])
    R_ln, z_ln, p_ln = vuong_llr(pl_lli, ln["ll_i"])
    R_tpl_ln, z_tpl_ln, p_tpl_ln = vuong_llr(tp["ll_i"], ln["ll_i"])
    # Nested test: PL vs truncated PL (2*(ll_tp - ll_pl) ~ chi2_1 or half chi2)
    lr_tp = 2.0 * (tp["ll"] - best["ll"])
    p_tp = float(stats.chi2.sf(max(0.0, lr_tp), 1))
    best.update(dict(
        R_vs_exp=R_exp, z_vs_exp=z_exp, p_vs_exp=p_exp,
        R_vs_ln=R_ln, z_vs_ln=z_ln, p_vs_ln=p_ln,
        R_tpl_vs_ln=R_tpl_ln, z_tpl_vs_ln=z_tpl_ln, p_tpl_vs_ln=p_tpl_ln,
        tpl_tau=tp["tau"], tpl_cutoff=tp["cutoff"], lr_tpl_vs_pl=lr_tp, p_tpl_vs_pl=p_tp,
    ))
    return best


if __name__ == "__main__":
    import glob, os, sys
    files = sorted(glob.glob(sys.argv[1] if len(sys.argv) > 1 else "pilot/*_aval.bin"))
    rows = []
    for f in files:
        arr = np.fromfile(f, dtype=np.int32)
        if len(arr) < 100 or arr.max() < 15:
            continue
        r = analyze_avalanches(arr, xmin_candidates=(1, 2, 3, 4, 5, 6))
        if r is None:
            continue
        r["name"] = os.path.basename(f).replace("_aval.bin", "")
        r["n_all"] = len(arr)
        r["p99"] = int(np.percentile(arr, 99))
        r["n_ge10"] = int(np.sum(arr >= 10))
        r["n_ge30"] = int(np.sum(arr >= 30))
        r["n_ge100"] = int(np.sum(arr >= 100))
        rows.append(r)
    rows.sort(key=lambda x: (-x["decades"], x["ks"]))
    print(f"{'name':34s} {'n_all':>6s} {'xmin':>4s} {'ntail':>6s} {'smax':>5s} {'dec':>4s} {'tau':>5s} {'se':>5s} {'ks':>6s} {'z_exp':>6s} {'z_ln':>6s} {'tp_tau':>6s} {'tp_cut':>7s} {'n>=30':>5s}")
    for r in rows[:40]:
        print(f"{r['name']:34s} {r['n_all']:6d} {r['xmin']:4d} {r['n_tail']:6d} {r['xmax']:5d} {r['decades']:4.2f} "
              f"{r['tau']:5.2f} {r['se']:5.2f} {r['ks']:6.4f} {r['z_vs_exp']:6.1f} {r['z_vs_ln']:6.1f} "
              f"{r['tpl_tau']:6.2f} {r['tpl_cutoff']:7.1f} {r['n_ge30']:5d}")
