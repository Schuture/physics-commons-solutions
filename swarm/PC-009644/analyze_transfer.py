#!/usr/bin/env python3
"""Comprehensive criticality signature analysis for paired spike + LFP simulations.

Computes for every modality (full pop, subsampled spikes, continuous LFP with
varying overlap lambda & temporal filter, thresholded LFP events):
  - Truncated discrete power-law MLE (alpha, tau), KS distance, LLR vs exp & lognormal
  - Mean size vs duration scaling exponent gamma_fit
  - Crackling noise relation gamma_pred = (tau - 1)/(alpha - 1), DCC = |gamma_pred - gamma_fit|
  - Shape collapse exponent gamma_collapse & normalized collapse residual
  - MR branching ratio m_hat over standard & delayed lag windows + bi-exp fit
  - Integrated autocorrelation time tau_ACF
  - DFA exponents (short/medium and long windows)
  - Variance, Fano factor, mean cross-electrode correlation, NN correlation
  - Held-out global step & localized pulse perturbation response metrics & predictions
"""
import json
import os
import numpy as np
from scipy import optimize, signal, stats


# ---------------------------------------------------------------------------
# Temporal filtering
# ---------------------------------------------------------------------------
def apply_filter_1d(x, filt_name, dt_ms=2.0, *, initial="steady"):
    """Filter along axis 0. For causal stages, use a constant prehistory at
    x[0] by default. initial="zero" reproduces the published Part E2 runs.
    """
    if initial not in ("steady", "zero"):
        raise ValueError(f"Unknown initial state: {initial}")
    x = np.asarray(x, dtype=np.float64)
    if filt_name == "none":
        return x.copy()
    if filt_name.startswith("syn_"):
        tau_ms = float(filt_name.split("_")[1])
        a = np.exp(-dt_ms / tau_ms)
        # Causal exact AR(1): y[t] = a*y[t-1] + (1-a)*x[t]
        # Initialize filter state to steady state at x[0] so non-zero mean signals
        # have zero startup step transient (preserves DC gain = 1 for perturbations).
        b = np.array([1.0 - a], dtype=np.float64)
        ar = np.array([1.0, -a], dtype=np.float64)
        if initial == "zero":
            return signal.lfilter(b, ar, x, axis=0)
        zi_base = signal.lfilter_zi(b, ar)
        if x.ndim == 1:
            y, _ = signal.lfilter(b, ar, x, axis=0, zi=zi_base * x[0])
        else:
            zi = zi_base[:, None] * x[0:1, :]
            y, _ = signal.lfilter(b, ar, x, axis=0, zi=zi)
        return y
    if filt_name.startswith("bp_causal_"):
        parts = filt_name.split("_")
        fl, fh = float(parts[2]), float(parts[3])
        nyq = 500.0 / dt_ms
        if fh >= nyq:
            fh = 0.95 * nyq
        sos = signal.butter(2, [fl / nyq, fh / nyq], btype="bandpass", output="sos")
        if initial == "zero":
            return signal.sosfilt(sos, x, axis=0)
        zi_base = signal.sosfilt_zi(sos)
        if x.ndim == 1:
            y, _ = signal.sosfilt(sos, x, axis=0, zi=zi_base * x[0])
        else:
            zi = zi_base[:, :, None] * x[0:1, :]
            y, _ = signal.sosfilt(sos, x, axis=0, zi=zi)
        return y
    if filt_name.startswith("bp_"):
        parts = filt_name.split("_")
        fl, fh = float(parts[1]), float(parts[2])
        nyq = 500.0 / dt_ms
        if fh >= nyq:
            fh = 0.95 * nyq
        sos = signal.butter(2, [fl / nyq, fh / nyq], btype="bandpass", output="sos")
        return signal.sosfiltfilt(sos, x, axis=0)
    if filt_name.startswith("synbp_"):
        # Realistic cortical LFP: demean + steady-state causal synaptic exp + 0.1-200 Hz bandpass
        parts = filt_name.split("_")
        tau_ms, fl, fh = float(parts[1]), float(parts[2]), float(parts[3])
        xm = x - np.mean(x, axis=0, keepdims=True)
        y = apply_filter_1d(xm, f"syn_{tau_ms}", dt_ms=dt_ms, initial=initial)
        return apply_filter_1d(y, f"bp_{fl}_{fh}", dt_ms=dt_ms)
    if filt_name.startswith("hp_"):
        fl = float(filt_name.split("_")[1])
        nyq = 500.0 / dt_ms
        sos = signal.butter(2, fl / nyq, btype="highpass", output="sos")
        return signal.sosfiltfilt(sos, x, axis=0)
    if filt_name.startswith("lp_"):
        fh = float(filt_name.split("_")[1])
        nyq = 500.0 / dt_ms
        if fh >= nyq:
            fh = 0.95 * nyq
        sos = signal.butter(2, fh / nyq, btype="lowpass", output="sos")
        return signal.sosfiltfilt(sos, x, axis=0)
    raise ValueError(f"Unknown filter: {filt_name}")


# ---------------------------------------------------------------------------
# LFP event extraction (thresholding)
# ---------------------------------------------------------------------------
def lfp_to_events(V, theta=3.0, method="peak_exc"):
    """Convert (T, NE) continuous LFP array to binary (T, NE) event raster.
    method='peak_exc': matches Pinheiro Neto et al. (2022) Sec 4.7 literally:
      demean + z-score per electrode; for every positive excursion (V>0), find
      the single global maximum between zero crossings; emit 1 event at argmax
      if max > theta.
    method='thr_cross': upward threshold crossing V[t-1] <= theta < V[t].
    """
    T, NE = V.shape
    mu = V.mean(axis=0, keepdims=True)
    sd = V.std(axis=0, keepdims=True)
    sd = np.where(sd > 0, sd, 1.0)
    Z = (V - mu) / sd
    ev = np.zeros((T, NE), dtype=np.uint8)
    if method == "thr_cross":
        ev[1:] = ((Z[:-1] <= theta) & (Z[1:] > theta)).astype(np.uint8)
        return ev
    elif method == "peak_exc":
        # One maximum per positive excursion exceeding the threshold
        for k in range(NE):
            z = Z[:, k]
            pos = z > 0.0
            if not np.any(pos):
                continue
            d = np.diff(pos.astype(np.int8), prepend=0, append=0)
            starts = np.where(d == 1)[0]
            ends = np.where(d == -1)[0]
            # Fast filter: only inspect excursions whose max > theta!
            ex_max = np.maximum.reduceat(z, starts)
            # Note: reduceat over [starts[i], starts[i+1]) includes zeros between ends[i] and starts[i+1],
            # and since theta > 0 and non-pos values are <= 0, max is identical!
            # Only caveat: if starts[-1] has trailing <=0 values, max is still > 0 since z[starts[-1]] > 0!
            hit = np.where(ex_max > theta)[0]
            for idx in hit:
                s, e = starts[idx], ends[idx]
                ev[s + int(np.argmax(z[s:e])), k] = 1
        return ev
    else:
        raise ValueError(f"Unknown method: {method}")


# ---------------------------------------------------------------------------
# Avalanche extraction
# ---------------------------------------------------------------------------
def extract_avalanches_from_counts(counts, bin_factor=1, threshold=0, keep_profiles=True, max_prof_D=40):
    """Given 1D event count per step, bin by bin_factor, define active iff binned > threshold.
    Returns (sizes, durations, profiles_by_D).
    """
    if bin_factor > 1:
        n = (len(counts) // bin_factor) * bin_factor
        c = counts[:n].reshape(-1, bin_factor).sum(axis=1)
    else:
        c = counts
    if threshold > 0:
        active = c > threshold
        # Subtract threshold or keep raw count? Standard (Hengen/Shew): count above threshold or raw.
        # For threshold=0 (standard Beggs-Plenz), active = c > 0 and value = c.
        val = np.where(active, c - threshold, 0)
    else:
        active = c > 0
        val = c
    if not np.any(active):
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64), {}
    d = np.diff(active.astype(np.int8), prepend=0, append=0)
    starts = np.where(d == 1)[0]
    ends = np.where(d == -1)[0]
    # Drop boundary avalanches touching start or end
    if len(starts) > 0 and starts[0] == 0:
        starts, ends = starts[1:], ends[1:]
    if len(ends) > 0 and ends[-1] == len(c):
        starts, ends = starts[:-1], ends[:-1]
    durs = (ends - starts).astype(np.int64)
    # Fast prefix sum for sizes
    cs = np.concatenate(([0], np.cumsum(val, dtype=np.int64)))
    sizes = cs[ends] - cs[starts]
    profiles = {}
    if keep_profiles:
        # Store sum and count for each D <= max_prof_D
        for D_val in np.unique(durs):
            if 2 <= D_val <= max_prof_D:
                idx = np.where(durs == D_val)[0]
                if len(idx) >= 15:
                    # Limit to 5000 examples for speed
                    if len(idx) > 5000:
                        idx = idx[:5000]
                    acc = np.zeros(int(D_val), dtype=np.float64)
                    for ii in idx:
                        acc += val[starts[ii]:ends[ii]]
                    profiles[int(D_val)] = (acc / len(idx), int(len(idx)))
    return sizes, durs, profiles


# ---------------------------------------------------------------------------
# Truncated discrete power-law MLE, KS, LLR vs exponential and lognormal
# ---------------------------------------------------------------------------
def fit_trunc_powerlaw(data, xmin, xmax):
    """Exact MLE for discrete P(x) ~ x^{-alpha} on integer support [xmin, xmax]."""
    x = data[(data >= xmin) & (data <= xmax)]
    n = len(x)
    if n < 50:
        return dict(alpha=np.nan, ks=np.nan, llr_exp=np.nan, p_exp=np.nan,
                    llr_ln=np.nan, p_ln=np.nan, n=int(n), xmin=int(xmin), xmax=int(xmax))
    vals = np.arange(xmin, xmax + 1, dtype=np.float64)
    log_vals = np.log(vals)
    sum_logx = float(np.sum(np.log(x.astype(np.float64))))

    def nll_pl(alpha):
        lw = -alpha * log_vals
        lw_max = np.max(lw)
        logZ = lw_max + np.log(np.sum(np.exp(lw - lw_max)))
        return alpha * sum_logx + n * logZ

    res = optimize.minimize_scalar(nll_pl, bounds=(0.1, 6.0), method="bounded")
    alpha = float(res.x)
    lw = -alpha * log_vals
    lw -= np.max(lw)
    pmf_pl = np.exp(lw)
    pmf_pl /= pmf_pl.sum()
    cdf_pl = np.cumsum(pmf_pl)

    # Empirical CDF on [xmin, xmax]
    hist = np.bincount((x - xmin).astype(np.int64), minlength=int(xmax - xmin + 1)).astype(np.float64)
    ecdf = np.cumsum(hist) / n
    ks = float(np.max(np.abs(ecdf - cdf_pl)))

    # Truncated discrete exponential MLE: P(x) ~ exp(-lam * x)
    def nll_exp(lam):
        le = -lam * (vals - xmin)
        le_max = np.max(le)
        logZ = le_max + np.log(np.sum(np.exp(le - le_max)))
        return lam * float(np.sum(x - xmin)) + n * logZ

    res_e = optimize.minimize_scalar(nll_exp, bounds=(1e-5, 5.0), method="bounded")
    lam = float(res_e.x)
    le = -lam * (vals - xmin)
    le -= np.max(le)
    pmf_exp = np.exp(le)
    pmf_exp /= pmf_exp.sum()

    # Pointwise log-likelihood differences for Vuong test
    idx_x = (x - xmin).astype(np.int64)
    d_exp = np.log(pmf_pl[idx_x] + 1e-300) - np.log(pmf_exp[idx_x] + 1e-300)
    llr_exp = float(np.sum(d_exp))
    sd_exp = float(np.std(d_exp, ddof=1))
    z_exp = llr_exp / (sd_exp * np.sqrt(n)) if sd_exp > 0 else 0.0
    p_exp = float(2.0 * stats.norm.sf(abs(z_exp)))

    # Truncated discrete lognormal MLE
    def nll_ln(params):
        mu, sig = params
        if sig <= 0.05 or sig > 10.0:
            return 1e20
        ll_v = -0.5 * ((log_vals - mu) / sig) ** 2 - log_vals
        lm = np.max(ll_v)
        logZ = lm + np.log(np.sum(np.exp(ll_v - lm)))
        return -float(np.sum(ll_v[idx_x] - logZ))

    lx = np.log(x.astype(np.float64))
    res_ln = optimize.minimize(nll_ln, [float(np.mean(lx)), max(0.3, float(np.std(lx)))],
                               method="Nelder-Mead", options={"maxiter": 400})
    mu_ln, sig_ln = res_ln.x
    if 0.05 < sig_ln < 10.0:
        ll_v = -0.5 * ((log_vals - mu_ln) / sig_ln) ** 2 - log_vals
        ll_v -= np.max(ll_v)
        pmf_ln = np.exp(ll_v)
        pmf_ln /= pmf_ln.sum()
        d_ln = np.log(pmf_pl[idx_x] + 1e-300) - np.log(pmf_ln[idx_x] + 1e-300)
        llr_ln = float(np.sum(d_ln))
        sd_ln = float(np.std(d_ln, ddof=1))
        z_ln = llr_ln / (sd_ln * np.sqrt(n)) if sd_ln > 0 else 0.0
        p_ln = float(2.0 * stats.norm.sf(abs(z_ln)))
    else:
        llr_ln, p_ln = np.nan, np.nan

    return dict(alpha=alpha, ks=ks, llr_exp=llr_exp, z_exp=z_exp, p_exp=p_exp,
                llr_ln=llr_ln, z_ln=z_ln if np.isfinite(llr_ln) else np.nan, p_ln=p_ln,
                n=int(n), xmin=int(xmin), xmax=int(xmax))


def crackling_relation(alpha, tau, gamma_fit):
    """Predict the slope of log E[S | D] vs log D and return its absolute mismatch.

    For P(S) ~ S**(-alpha), P(D) ~ D**(-tau), the scaling relation is
    tau - 1 = gamma * (alpha - 1). The 0.05 denominator margin therefore
    belongs to the size exponent. Restrict the extended-tail exponents to values above one and
    keep an estimable prediction even if the conditional slope is missing.
    """
    if not (np.isfinite(alpha) and np.isfinite(tau) and alpha > 1.05 and tau > 1):
        return np.nan, np.nan
    gamma_pred = float((tau - 1.0) / (alpha - 1.0))
    dcc = float(abs(gamma_pred - gamma_fit)) if np.isfinite(gamma_fit) else np.nan
    return gamma_pred, dcc


def avalanche_metrics(sizes, durs, profiles, s_range=(2, 64), d_range=(2, 25),
                      fit_s_max_auto=True):
    if len(sizes) < 100:
        return dict(n_aval=int(len(sizes)), valid=False)
    s_min, s_max = s_range
    if fit_s_max_auto:
        s_max = min(s_max, int(np.percentile(sizes, 99.5)))
        if s_max < s_min + 5:
            s_max = min(s_range[1], int(sizes.max()))
    d_min, d_max = d_range
    d_max = min(d_max, int(np.percentile(durs, 99.5)))
    if d_max < d_min + 3:
        d_max = min(d_range[1], int(durs.max()))

    fit_s = fit_trunc_powerlaw(sizes, s_min, s_max)
    fit_d = fit_trunc_powerlaw(durs, d_min, d_max)

    # Mean size vs duration <S>(D) ~ D^gamma_fit over D in [2, 24] with count >= 20
    ds, ms, cnts = [], [], []
    for D_val in range(2, min(25, int(durs.max()) + 1)):
        sel = sizes[durs == D_val]
        if len(sel) >= 20:
            ds.append(D_val)
            ms.append(float(np.mean(sel)))
            cnts.append(len(sel))
    if len(ds) >= 3:
        lx = np.log(np.asarray(ds, dtype=np.float64))
        ly = np.log(np.asarray(ms, dtype=np.float64))
        # OLS on log-log
        slope, intercept, r_val, _, se = stats.linregress(lx, ly)
        gamma_fit = float(slope)
        gamma_r2 = float(r_val ** 2)
        gamma_se = float(se)
    else:
        gamma_fit, gamma_r2, gamma_se = np.nan, np.nan, np.nan

    # fit_trunc_powerlaw names its exponent "alpha" for either marginal.
    gamma_pred, dcc = crackling_relation(fit_s["alpha"], fit_d["alpha"], gamma_fit)

    # Shape collapse error over durations D in profiles (at least 3 durations, D >= 4)
    cand_Ds = sorted([D for D, (_, c) in profiles.items() if D >= 4 and c >= 20])
    if len(cand_Ds) >= 3:
        u_grid = np.linspace(0.0, 1.0, 50)
        interp_profs = []
        D_arr = []
        for D in cand_Ds:
            prof, _ = profiles[D]
            u_orig = np.linspace(0.0, 1.0, D)
            interp_profs.append(np.interp(u_grid, u_orig, prof))
            D_arr.append(float(D))
        P = np.asarray(interp_profs)  # (nD, 50)
        D_arr = np.asarray(D_arr)[:, None]

        def collapse_err(gam):
            F = P * (D_arr ** (1.0 - gam))
            mean_F = F.mean(axis=0)
            span = float(mean_F.max() - mean_F.min())
            if span <= 1e-12:
                return 1e6
            return float(np.mean(np.var(F, axis=0)) / (span ** 2))

        res_c = optimize.minimize_scalar(collapse_err, bounds=(0.5, 3.0), method="bounded")
        gamma_col = float(res_c.x)
        err_col = float(res_c.fun)
    else:
        gamma_col, err_col = np.nan, np.nan

    return dict(
        n_aval=int(len(sizes)), valid=True,
        mean_S=float(np.mean(sizes)), mean_D=float(np.mean(durs)), max_S=int(sizes.max()), max_D=int(durs.max()),
        alpha=fit_s["alpha"], alpha_ks=fit_s["ks"], alpha_llr_exp=fit_s["llr_exp"], alpha_z_exp=fit_s.get("z_exp", np.nan),
        alpha_llr_ln=fit_s["llr_ln"], alpha_xmax=fit_s["xmax"], alpha_n=fit_s["n"],
        tau=fit_d["alpha"], tau_ks=fit_d["ks"], tau_llr_exp=fit_d["llr_exp"], tau_z_exp=fit_d.get("z_exp", np.nan),
        tau_xmax=fit_d["xmax"], tau_n=fit_d["n"],
        gamma_fit=gamma_fit, gamma_r2=gamma_r2, gamma_se=gamma_se, n_gamma_D=len(ds),
        gamma_pred=gamma_pred, dcc=dcc,
        gamma_col=gamma_col, err_col=err_col, n_col_D=len(cand_Ds),
    )


# ---------------------------------------------------------------------------
# Continuous & discrete second-order metrics: ACF, MR, DFA, variance/Fano
# ---------------------------------------------------------------------------
def compute_acf(x, max_lag=200):
    """Exact demeaned normalized autocorrelation of 1D series x via FFT."""
    x = np.asarray(x, dtype=np.float64)
    x = x - np.mean(x)
    n = len(x)
    var = float(np.dot(x, x) / n)
    if var <= 1e-24:
        return np.zeros(max_lag + 1), 0.0
    nfft = 1 << int(np.ceil(np.log2(2 * n)))
    fx = np.fft.rfft(x, n=nfft)
    ac = np.fft.irfft(fx * np.conj(fx), n=nfft)[:max_lag + 1]
    ac /= np.arange(n, n - max_lag - 1, -1)
    return ac / ac[0], var


def fit_mr_estimator(acf, dt_ms=2.0, k_min=1, k_max=30, stop_at_zero=True, noise_floor=0.0):
    """Wilting & Priesemann (2018) multistep regression estimator: fit r(k) = b * m^k
    on k in [k_min, k_max]. Returns dict with m_hat, b_hat, tau_ms, r2.
    """
    ks = np.arange(k_min, min(k_max + 1, len(acf)), dtype=np.float64)
    ys = acf[k_min:k_min + len(ks)]
    # Guard against flat zero white-noise ACF (where b->0 makes m unidentifiable -> upper bound!)
    if len(ys) < 3 or np.max(np.abs(ys[:min(5, len(ys))])) < max(1e-6, noise_floor):
        return dict(m_hat=0.0, b_hat=0.0, tau_ms=0.0, r2=0.0, k_end=int(k_min), unident=True)
    if stop_at_zero:
        neg = np.where(ys <= 0.0)[0]
        if len(neg) > 0:
            cut = int(neg[0])
            if cut < 3:
                ks = np.arange(k_min, min(k_min + 10, len(acf)), dtype=np.float64)
                ys = acf[k_min:k_min + len(ks)]
            else:
                ks, ys = ks[:cut], ys[:cut]
    if len(ks) < 3 or np.all(np.abs(ys) < 1e-8):
        return dict(m_hat=0.0, b_hat=0.0, tau_ms=0.0, r2=0.0, k_end=int(k_min), unident=True)

    def residuals(p):
        b, m = p
        return b * (m ** ks) - ys

    # Initial guess from positive log-linear fit if possible
    m0, b0 = 0.5, max(0.01, float(ys[0]))
    pos = ys > 1e-6
    if np.sum(pos) >= 3:
        sl, ic = np.polyfit(ks[pos], np.log(ys[pos]), 1)
        m0 = float(np.clip(np.exp(sl), 0.05, 0.9999))
        b0 = float(np.clip(np.exp(ic), 0.01, 5.0))
    try:
        sol = optimize.least_squares(residuals, [b0, m0], bounds=([0.0, 0.0], [10.0, 0.99999]))
        b_hat, m_hat = float(sol.x[0]), float(sol.x[1])
        pred = b_hat * (m_hat ** ks)
        ss_res = float(np.sum((ys - pred) ** 2))
        ss_tot = float(np.sum((ys - np.mean(ys)) ** 2))
        r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-18 else 0.0
        # If fitted amplitude is negligible relative to noise, return m_hat=0 (no correlated decay)
        if b_hat < max(1e-4, noise_floor):
            return dict(m_hat=0.0, b_hat=b_hat, tau_ms=0.0, r2=float(r2), k_end=int(ks[-1]), unident=True)
        tau_ms = (-dt_ms / np.log(m_hat)) if 1e-6 < m_hat < 1.0 else (np.inf if m_hat >= 1.0 else 0.0)
        return dict(m_hat=m_hat, b_hat=b_hat, tau_ms=float(tau_ms), r2=float(r2), k_end=int(ks[-1]), unident=False)
    except Exception:
        return dict(m_hat=np.nan, b_hat=np.nan, tau_ms=np.nan, r2=np.nan, k_end=int(ks[-1]), unident=True)


def fit_biexp_mr(acf, dt_ms=2.0, k_min=1, k_max=100):
    """Fit r(k) = w * m1^k + (1-w) * m2^k with m1 >= m2 to test bi-exponential
    pole recovery and demonstrate (m, a) <-> (a, m) non-identifiability."""
    ks = np.arange(k_min, min(k_max + 1, len(acf)), dtype=np.float64)
    ys = acf[k_min:k_min + len(ks)]
    if len(ks) < 10:
        return dict(m_slow=np.nan, m_fast=np.nan, w_slow=np.nan, r2=np.nan)

    def resid(p):
        w, m1, m2 = p
        return w * (m1 ** ks) + (1.0 - w) * (m2 ** ks) - ys

    best = None
    for w0, m1_0, m2_0 in [(1.5, 0.96, 0.85), (1.2, 0.98, 0.90), (0.8, 0.95, 0.70), (2.0, 0.92, 0.85)]:
        try:
            sol = optimize.least_squares(resid, [w0, m1_0, m2_0], bounds=([-10.0, 0.0, 0.0], [10.0, 0.99999, 0.99999]))
            cost = float(sol.cost)
            if best is None or cost < best[0]:
                best = (cost, sol.x)
        except Exception:
            pass
    if best is None:
        return dict(m_slow=np.nan, m_fast=np.nan, w_slow=np.nan, r2=np.nan)
    w, m1, m2 = best[1]
    if m2 > m1:
        m1, m2, w = m2, m1, 1.0 - w
    pred = w * (m1 ** ks) + (1.0 - w) * (m2 ** ks)
    ss_res = float(np.sum((ys - pred) ** 2))
    ss_tot = float(np.sum((ys - np.mean(ys)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 1e-18 else np.nan
    return dict(m_slow=float(m1), m_fast=float(m2), w_slow=float(w), r2=float(r2))


def compute_tau_int(acf, dt_ms=2.0, k_max=150):
    ys = acf[1:k_max + 1]
    neg = np.where(ys <= 0.0)[0]
    if len(neg) > 0:
        ys = ys[:neg[0]]
    return float(dt_ms * (0.5 + np.sum(ys)))


def compute_dfa(x, box_sizes=None):
    """Fast vectorized 1st-order Detrended Fluctuation Analysis (DFA-1).
    Returns (box_sizes, F_n, alpha_short [8..128], alpha_long [64..2048]).
    """
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    y = np.cumsum(x - np.mean(x))
    if box_sizes is None:
        box_sizes = np.unique(np.geomspace(8, min(4096, n // 8), 20).astype(int))
    F = np.empty(len(box_sizes), dtype=np.float64)
    for i, w in enumerate(box_sizes):
        nb = n // w
        if nb < 4:
            F[i] = np.nan
            continue
        seg = y[:nb * w].reshape(nb, w)
        t = np.arange(w, dtype=np.float64)
        t -= t.mean()
        tt = np.dot(t, t)
        # Slope & intercept vectorized over all nb boxes
        s_mean = seg.mean(axis=1, keepdims=True)
        slope = ((seg - s_mean) @ t) / tt
        det = (seg - s_mean) - slope[:, None] * t[None, :]
        F[i] = np.sqrt(np.mean(det ** 2))

    def fit_win(lo, hi):
        sel = (box_sizes >= lo) & (box_sizes <= hi) & np.isfinite(F) & (F > 0)
        if np.sum(sel) < 3:
            return np.nan
        sl, _ = np.polyfit(np.log10(box_sizes[sel]), np.log10(F[sel]), 1)
        return float(sl)

    return box_sizes, F, fit_win(8, 128), fit_win(64, 2048)


def second_order_suite(x, dt_ms=2.0, max_lag=200):
    acf, var = compute_acf(x, max_lag=max_lag)
    n_len = len(x)
    nfloor = 3.0 / np.sqrt(max(1, n_len))
    mu = float(np.mean(x))
    fano = float(var / mu) if abs(mu) > 1e-12 else np.nan
    mr_30 = fit_mr_estimator(acf, dt_ms=dt_ms, k_min=1, k_max=30, noise_floor=nfloor)
    mr_80 = fit_mr_estimator(acf, dt_ms=dt_ms, k_min=1, k_max=80, noise_floor=nfloor)
    mr_del15 = fit_mr_estimator(acf, dt_ms=dt_ms, k_min=15, k_max=80, noise_floor=nfloor)
    mr_del25 = fit_mr_estimator(acf, dt_ms=dt_ms, k_min=25, k_max=100, noise_floor=nfloor)
    biexp = fit_biexp_mr(acf, dt_ms=dt_ms, k_min=1, k_max=100)
    tau_int = compute_tau_int(acf, dt_ms=dt_ms, k_max=min(150, max_lag))
    _, _, dfa_short, dfa_long = compute_dfa(x)
    # ACF power-law decay exponent over lags 2..40 (when positive)
    ks_pl = np.arange(2, 41)
    ys_pl = acf[2:41]
    if np.all(ys_pl > 0):
        acf_beta = float(-np.polyfit(np.log(ks_pl), np.log(ys_pl), 1)[0])
    else:
        acf_beta = np.nan
    return dict(
        mean=mu, var=var, fano=fano,
        acf_1=float(acf[1]), acf_5=float(acf[5]), acf_15=float(acf[15]),
        acf_30=float(acf[30]), acf_60=float(acf[60]), acf_100=float(acf[100]),
        mr_m_30=mr_30["m_hat"], mr_tau_30=mr_30["tau_ms"], mr_r2_30=mr_30["r2"],
        mr_m_80=mr_80["m_hat"], mr_tau_80=mr_80["tau_ms"], mr_r2_80=mr_80["r2"],
        mr_m_del15=mr_del15["m_hat"], mr_tau_del15=mr_del15["tau_ms"],
        mr_m_del25=mr_del25["m_hat"], mr_tau_del25=mr_del25["tau_ms"],
        biexp_m1=biexp["m_slow"], biexp_m2=biexp["m_fast"], biexp_w1=biexp["w_slow"], biexp_r2=biexp["r2"],
        tau_int=tau_int, dfa_short=dfa_short, dfa_long=dfa_long, acf_beta=acf_beta,
    )


def pair_corr_stats(X, nE_side=8):
    """Mean off-diagonal and nearest-neighbor Pearson correlation across (T, NE) channels."""
    sd = X.std(axis=0)
    if np.any(sd <= 1e-12):
        # Exclude dead channels
        ok = sd > 1e-12
        if np.sum(ok) < 2:
            return np.nan, np.nan
        C = np.corrcoef(X[:, ok].T)
        iu = np.triu_indices(C.shape[0], k=1)
        return float(np.nanmean(C[iu])), np.nan
    C = np.corrcoef(X.T)
    NE = C.shape[0]
    iu = np.triu_indices(NE, k=1)
    mean_c = float(np.nanmean(C[iu]))
    nns = []
    for iy in range(nE_side):
        for ix in range(nE_side):
            k = iy * nE_side + ix
            if ix + 1 < nE_side:
                nns.append(C[k, k + 1])
            if iy + 1 < nE_side:
                nns.append(C[k, k + nE_side])
    return mean_c, float(np.nanmean(nns))


def analyze_perturbation_trace(trace, T_pre, T_on, dt_ms, dh=None):
    """Extract baseline, steady/late-ON response, peak response, susceptibility chi,
    and post-pulse exponential relaxation tau_rel from trial-averaged trace."""
    trace = np.asarray(trace, dtype=np.float64)
    base = float(np.mean(trace[:T_pre]))
    resp = trace - base
    on_seg = resp[T_pre:T_pre + T_on]
    off_seg = resp[T_pre + T_on:]
    late_on = float(np.mean(on_seg[int(0.5 * T_on):]))
    peak_on = float(np.max(on_seg)) if len(on_seg) > 0 else np.nan
    chi_late = (late_on / dh) if (dh is not None and dh > 0) else np.nan
    chi_peak = (peak_on / dh) if (dh is not None and dh > 0) else np.nan
    # Fit exponential decay on OFF segment: A0 * exp(-t / tau_rel)
    y0 = float(np.mean(on_seg[-min(10, T_on):])) if len(on_seg) > 0 else 0.0
    if y0 > 1e-9 and len(off_seg) >= 20:
        ts = np.arange(len(off_seg), dtype=np.float64) * dt_ms
        # Stop at the first dip below 5% of the late-on mean if at least five samples remain to fit.
        cut = len(off_seg)
        below = np.where(off_seg < 0.05 * y0)[0]
        if len(below) > 0 and below[0] >= 5:
            cut = int(below[0])
        try:
            popt, _ = optimize.curve_fit(
                lambda t, A, tau: A * np.exp(-t / tau),
                ts[:cut], off_seg[:cut], p0=[y0, 40.0], bounds=([0.0, 0.5], [10.0 * max(y0, 1e-6), 5000.0]),
                maxfev=2000,
            )
            tau_rel = float(popt[1])
            m_from_rel = float(np.exp(-dt_ms / tau_rel))
        except Exception:
            tau_rel, m_from_rel = np.nan, np.nan
    else:
        tau_rel, m_from_rel = np.nan, np.nan
    return dict(base=base, late_on=late_on, peak_on=peak_on,
                chi_late=chi_late, chi_peak=chi_peak, tau_rel=tau_rel, m_from_rel=m_from_rel)


def load_run(run_dir):
    meta = json.load(open(os.path.join(run_dir, "meta.json")))
    T = meta["T_steps"]
    NE = meta["NE"]
    n_sub = len(meta["sub_sizes"])
    n_kern = len(meta["kern_names"])
    n_full = len(meta["full_kids"])
    out = {"meta": meta}
    out["pop_A"] = np.fromfile(os.path.join(run_dir, "pop_A.i32"), dtype=np.int32)
    out["sub_counts"] = np.fromfile(os.path.join(run_dir, "sub_counts.i32"), dtype=np.int32).reshape(T, n_sub)
    out["lfp_sum"] = np.fromfile(os.path.join(run_dir, "lfp_sum.f32"), dtype=np.float32).reshape(T, n_kern)
    rp = os.path.join(run_dir, "raster64.u8")
    if os.path.exists(rp):
        out["raster64"] = np.fromfile(rp, dtype=np.uint8).reshape(T, NE)
    lp = os.path.join(run_dir, "lfp_full.f32")
    if os.path.exists(lp) and n_full > 0:
        out["lfp_full"] = np.fromfile(lp, dtype=np.float32).reshape(n_full, T, NE)
    out["ex"] = np.fromfile(os.path.join(run_dir, "ex.f64"), dtype=np.float64)
    out["ey"] = np.fromfile(os.path.join(run_dir, "ey.f64"), dtype=np.float64)
    if meta.get("run_perturb", 0):
        Tp = meta["T_pre"] + meta["T_on"] + meta["T_off"]
        out["p_glob_A"] = np.fromfile(os.path.join(run_dir, "p_glob_A.f64"), dtype=np.float64)
        out["p_glob_sub64"] = np.fromfile(os.path.join(run_dir, "p_glob_sub64.f64"), dtype=np.float64)
        out["p_glob_sub640"] = np.fromfile(os.path.join(run_dir, "p_glob_sub640.f64"), dtype=np.float64)
        out["p_glob_lfp_sum"] = np.fromfile(os.path.join(run_dir, "p_glob_lfp_sum.f64"), dtype=np.float64).reshape(Tp, n_kern)
        out["p_glob_lfp_e"] = np.fromfile(os.path.join(run_dir, "p_glob_lfp_e.f64"), dtype=np.float64).reshape(n_full, Tp, NE)
        out["p_loc_A"] = np.fromfile(os.path.join(run_dir, "p_loc_A.f64"), dtype=np.float64)
        out["p_loc_r2"] = np.fromfile(os.path.join(run_dir, "p_loc_r2.f64"), dtype=np.float64)
        out["p_loc_sub64"] = np.fromfile(os.path.join(run_dir, "p_loc_sub64.f64"), dtype=np.float64)
        out["p_loc_lfp_sum"] = np.fromfile(os.path.join(run_dir, "p_loc_lfp_sum.f64"), dtype=np.float64).reshape(Tp, n_kern)
        out["p_loc_lfp_e"] = np.fromfile(os.path.join(run_dir, "p_loc_lfp_e.f64"), dtype=np.float64).reshape(n_full, Tp, NE)
    return out
