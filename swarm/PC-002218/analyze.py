#!/usr/bin/env python3
"""Legacy analysis utilities for PC-002218.

Use reanalysis.py for the reported tables. The functions here can process raw
umbrella windows if supplied, summarize hits or test a one-coordinate inversion.
WHAM estimates are projections. No automatic peak or critical size is assigned.
"""
import argparse
import glob
import math
import os
import numpy as np
import pandas as pd
from scipy.special import logsumexp


def wham_1d(samples_list, k_list, x0_list, T, bins, tol=1e-8, max_iter=50000):
    """
    Solve binned WHAM equations in 1D for harmonic biases V_j(x) = 0.5 * k_j * (x - x0_j)^2.
    Returns bin_centers, F (in k_B T, shifted so min=0), f_j (window free energies in k_B T),
    and per-sample weights w_samples (normalized to sum to 1).
    """
    W = len(samples_list)
    N_j = np.array([len(s) for s in samples_list], dtype=float)
    if not W or np.any(N_j == 0) or not (len(k_list) == len(x0_list) == W):
        raise ValueError("Supply one centre and one spring constant per nonempty window.")
    if not np.isfinite(T) or T <= 0:
        raise ValueError("The sampling temperature must be finite and positive.")
    beta = 1.0 / T
    all_x = np.concatenate(samples_list)
    edges = np.asarray(bins, dtype=float)
    centers = 0.5 * (edges[:-1] + edges[1:])
    nb = len(centers)
    widths = np.diff(edges)
    if not nb or not np.all(np.isfinite(edges)) or np.any(widths <= 0):
        raise ValueError("Expected increasing, finite bin edges.")

    # Bin counts across all windows
    bin_idx = np.clip(np.digitize(all_x, edges) - 1, 0, nb - 1)
    in_range = (all_x >= edges[0]) & (all_x <= edges[-1])
    if not in_range.all():
        raise ValueError("Every sample must be finite and covered by the histogram.")
    counts = np.bincount(bin_idx[in_range], minlength=nb).astype(float)

    # Bias matrix u_mat[j, b] = beta * V_j(centers[b])  (shape W x nb)
    k_arr = np.asarray(k_list, dtype=float)
    x0_arr = np.asarray(x0_list, dtype=float)
    u_mat = 0.5 * beta * k_arr[:, None] * (centers[None, :] - x0_arr[:, None]) ** 2

    # Solve using the bias at each bin centre.
    log_N = np.log(np.maximum(N_j, 1e-300))
    f = np.zeros(W)
    active = counts > 0
    log_c = np.where(active, np.log(np.maximum(counts, 1e-300)), -np.inf)

    for it in range(max_iter):
        # log denom[b] = log sum_j N_j exp(f_j - u_mat[j, b])
        log_denom = logsumexp(log_N[:, None] + f[:, None] - u_mat, axis=0)
        log_P = np.where(active, log_c - log_denom, -np.inf)
        # f_new[j] = -log sum_b P_b exp(-u_mat[j, b])
        f_new = -logsumexp(log_P[None, active] - u_mat[:, active], axis=1)
        f_new -= f_new[0]
        if np.max(np.abs(f_new - f)) < tol:
            f = f_new
            break
        f = f_new
    else:
        raise RuntimeError(f"WHAM did not converge in {max_iter} iterations.")

    log_denom = logsumexp(log_N[:, None] + f[:, None] - u_mat, axis=0)
    log_P = np.where(active, log_c - log_denom - np.log(widths), -np.inf)
    F = -log_P
    finite = np.isfinite(F)
    if np.any(finite):
        F[finite] -= np.min(F[finite])

    # Evaluate weights at the observed sample values with the fitted window offsets.
    u_samp = 0.5 * beta * k_arr[:, None] * (all_x[None, :] - x0_arr[:, None]) ** 2
    log_denom_samp = logsumexp(log_N[:, None] + f[:, None] - u_samp, axis=0)
    log_w = -log_denom_samp
    log_w -= logsumexp(log_w)
    w_samp = np.exp(log_w)
    return centers, F, f, w_samp, all_x


def test_wham():
    """Exact discrete two-window test with one intentionally empty internal bin."""
    # Unbiased weights are 4, 2, 0, 1 at x=0,1,2,3. At T=1, multiplying by
    # 2^(-(x-x0)^2) then by 512 gives the integer counts below for each x0.
    samples = [np.repeat(np.arange(4), counts)
               for counts in ([2048, 512, 0, 1], [4, 64, 0, 512])]
    args = (samples, [2*np.log(2)]*2, [0, 3], 1., np.arange(-.5, 4.5))
    x, f, _, w, obs = wham_1d(*args, tol=1.e-12)
    assert np.array_equal(x, np.arange(4)) and np.isposinf(f[2])
    expected = np.log([1., 2., 4.])
    err = np.max(np.abs(f[[0, 1, 3]] - expected))
    assert err < 1.e-9
    np.testing.assert_allclose(np.bincount(obs, weights=w), np.array([4, 2, 0, 1])/7,
                               rtol=1.e-9, atol=1.e-12)
    try:
        wham_1d(*args, max_iter=1)
    except RuntimeError:
        pass
    else:
        raise AssertionError("Failed to flag a deliberately unconverged WHAM solve.")
    print(f"[WHAM UNIT TEST] empty bin retained, max finite error = {err:.4e}")


def load_us_windows(pattern):
    files = sorted(glob.glob(pattern))
    if not files:
        raise FileNotFoundError(f"No files match {pattern}")
    dfs = []
    k_list, x0_list = [], []
    # Expect filename encoding ..._op0_<val>_k_<val>.csv or meta passed separately
    import re
    for fn in files:
        m = re.search(r"op0_([0-9.eE+-]+)_k_([0-9.eE+-]+)\.csv$", os.path.basename(fn))
        if not m:
            continue
        x0 = float(m.group(1))
        k = float(m.group(2))
        df = pd.read_csv(fn, dtype={"csizes": str})
        if len(df) == 0:
            continue
        dfs.append(df)
        x0_list.append(x0)
        k_list.append(k)
    return dfs, k_list, x0_list


def reweighted_fes(values, weights, bins):
    edges = np.asarray(bins, dtype=float)
    centers = 0.5 * (edges[:-1] + edges[1:])
    widths = np.diff(edges)
    hist, _ = np.histogram(values, bins=edges, weights=weights)
    F = np.full_like(centers, np.nan)
    ok = hist > 0
    F[ok] = -np.log(hist[ok] / widths[ok])
    if np.any(ok):
        F[ok] -= np.nanmin(F[ok])
    return centers, F, hist


def analyze_us(pattern, T, N, out_prefix, n_boot=40, discrete=True):
    dfs, k_list, x0_list = load_us_windows(pattern)
    print(f"[WHAM] Loaded {len(dfs)} windows from {pattern}, total samples={sum(len(d) for d in dfs)}")
    samples = [d["bias_cv"].to_numpy(dtype=float) for d in dfs]
    if discrete:
        lo = int(np.floor(min(s.min() for s in samples)))
        hi = int(np.ceil(max(s.max() for s in samples)))
        bins = np.arange(lo - 0.5, hi + 1.5, 1.0)
    else:
        lo = min(s.min() for s in samples)
        hi = max(s.max() for s in samples)
        bins = np.linspace(lo, hi, 61)

    centers, F, f, w, all_x = wham_1d(samples, k_list, x0_list, T, bins)

    # Block bootstrap (split each window into 4 blocks, resample blocks with replacement)
    rng = np.random.default_rng(42)
    F_boots = []
    for _ in range(n_boot):
        bs = []
        for s in samples:
            if len(s) >= 20:
                chunks = np.array_split(s, 4)
                idx = rng.integers(0, 4, size=4)
                bs.append(np.concatenate([chunks[i] for i in idx]))
            else:
                bs.append(s)
        _, Fb, _, _, _ = wham_1d(bs, k_list, x0_list, T, bins, tol=1e-6, max_iter=10000)
        F_boots.append(Fb)
    # A bootstrap with an empty bin has undefined log density there. Preserve
    # the archived convention of withholding errors for such bins.
    F_err = np.full_like(F, np.nan)
    if n_boot > 1:
        F_boots = np.array(F_boots)
        complete = np.all(np.isfinite(F_boots), axis=0)
        F_err[complete] = np.std(F_boots[:, complete], axis=0)

    # Save main biased-CV FES
    df_out = pd.DataFrame({"cv": centers, "F_kBT": F, "F_err": F_err})
    df_out.to_csv(f"{out_prefix}_fes_cv.csv", index=False)

    # Reweight the tWF cluster counts (sizes >=2 in csizes) for each bias.
    df_all = pd.concat(dfs, ignore_index=True)
    # 1. All-clusters intensive free energy: Delta G_all(n) = -ln( <N(n)> / N )
    max_c = 250
    c_avg = np.zeros(max_c)
    for w_i, cs_str in zip(w, df_all["csizes"].fillna("").astype(str)):
        if not cs_str:
            continue
        for tok in cs_str.split(";"):
            if not tok:
                continue
            c = int(tok)
            if 0 <= c < max_c:
                c_avg[c] += w_i
    # Estimated mean count of n-clusters per box.
    ns = np.arange(max_c)
    ok_c = c_avg > 0
    dg_all = np.full(max_c, np.nan)
    dg_all[ok_c] = -np.log(c_avg[ok_c] / N)
    # Also nmax probability distribution P(nmax)
    nmax_arr = df_all["nmax"].to_numpy(dtype=float)
    nmax_bins = np.arange(-0.5, min(max_c, int(nmax_arr.max()) + 2) + 0.5, 1.0)
    nc, F_nmax, _ = reweighted_fes(nmax_arr, w, nmax_bins)

    # Combine cluster-size comparison
    cl_df = pd.DataFrame({
        "n": ns,
        "avg_N_n": c_avg,
        "dG_all_kBT": dg_all,
    })
    cl_df.to_csv(f"{out_prefix}_all_clusters.csv", index=False)

    # 2. Reweight Q6, mean_q6bar, n_q6bar, nmax_q6bar, u, rho
    for col, nbins in [("Q6", 60), ("mean_q6bar", 60), ("n_q6bar", 60), ("nmax_q6bar", 60), ("u", 60), ("rho", 50)]:
        vals = df_all[col].to_numpy(dtype=float)
        edges = np.linspace(vals.min(), vals.max(), nbins + 1)
        cc, Fc, hc = reweighted_fes(vals, w, edges)
        pd.DataFrame({col: cc, "F_kBT": Fc, "prob": hc}).to_csv(f"{out_prefix}_fes_{col}.csv", index=False)

    # A finite range or a numerical extremum is not evidence for a saddle.
    print("  Sampled support only (internal gaps counted between outer finite bins):")
    for name, xx, yy in [
        ("bias_cv", centers, F), ("nmax", nc, F_nmax),
        ("all_clusters", ns[2:], dg_all[2:]),
    ]:
        ids = np.flatnonzero(np.isfinite(yy))
        if not len(ids):
            print(f"    {name}: no finite bins")
            continue
        i, j = ids[0], ids[-1]
        print(f"    {name}: {len(ids)} finite bins in [{xx[i]:g}, {xx[j]:g}], "
              f"{j-i+1-len(ids)} internal gaps")


def analyze_mfpt(csv_files):
    for fn in csv_files:
        df = pd.read_csv(fn)
        print(f"\n=== First passages among hits: {fn} (nseeds={len(df)}) ===")
        for col in ["t_n15", "t_n25", "t_n40", "t_n60", "t_n80", "t_n120", "t_q6_10", "t_q6b25", "t_q6b30", "t_fs05", "t_fs15", "t_qb40", "t_qb60"]:
            if col not in df.columns:
                continue
            vals = df[col].to_numpy(dtype=float)
            hit = vals[vals > 0]
            if len(hit) < 2:
                continue
            mean = float(np.mean(hit))
            med = float(np.median(hit))
            std = float(np.std(hit, ddof=1)) if len(hit) > 1 else 0.0
            cv = std / mean
            t10 = float(np.percentile(hit, 10))
            cv_shift = std / max(mean - t10, 1e-6)
            frac = len(hit) / len(df)
            print(f"  {col:8s}: hit={len(hit):3d}/{len(df):3d} ({100*frac:5.1f}%), mean={mean:7.2f}±{std/math.sqrt(len(hit)):5.2f}, "
                  f"med={med:7.2f}, std={std:6.2f}, CV={cv:.2f}, t10={t10:6.2f}, CV_shift={cv_shift:.2f}")
        n40 = df["n_nuc_at_40"].to_numpy()
        n60 = df["n_nuc_at_60"].to_numpy() if "n_nuc_at_60" in df.columns else np.array([-1])
        n80 = df["n_nuc_at_80"].to_numpy()
        ta = df["tau_alpha_pre"].to_numpy()
        ok_r = df["rho_liq"] > 0
        print(f"  rho_liq={df['rho_liq'][ok_r].mean():.4f}, u_liq={df['u_liq'][ok_r].mean():.4f}, "
              f"clusters_ge10@40={n40[n40>=0].mean() if (n40>=0).any() else -1:.2f}, "
              f"clusters_ge10@60={n60[n60>=0].mean() if (n60>=0).any() else -1:.2f}, "
              f"clusters_ge10@80={n80[n80>=0].mean() if (n80>=0).any() else -1:.2f}, "
              f"tau_alpha_hit={(ta>0).sum()}/{len(ta)}" + (f" (mean={ta[ta>0].mean():.3f})" if (ta>0).sum()>0 else ""))


def wedekind_reguera_inversion(q, P_plus, tau_plus):
    """
    Discretized Wedekind & Reguera (2008, JCP 128, 224103) / Richard & Speck (2018, Eqs. 7-8)
    reconstruction of beta*F(q) from forward steady-state probability P+(q) and MFPT tau+(q).
    Assumes uniform spacing and a stationary one-dimensional diffusion model.
    The archived post-quench counts need not satisfy these conditions.
    """
    q = np.asarray(q, dtype=float)
    P_plus = np.asarray(P_plus, dtype=float)
    tau_plus = np.asarray(tau_plus, dtype=float)
    dq = np.gradient(q)
    # Normalize P_plus so integral P_plus dq = 1
    Z = np.sum(P_plus * dq)
    Pp = P_plus / Z
    tau_b = tau_plus[-1]
    # Right tail integral int_q^{q_b} P+(y) dy
    tail_int = np.cumsum((Pp * dq)[::-1])[::-1]
    surv = (tau_b - tau_plus) / tau_b
    # B(q) = (1/P+(q)) * (surv - tail_int)  [positive!]
    # Check sign on 1D double well test below!
    numer = surv - tail_int
    ok = (Pp > 1e-12) & (numer > 1e-12)
    B = np.full_like(q, np.nan)
    B[ok] = numer[ok] / Pp[ok]
    # Integrate 1/B(y)
    F = np.full_like(q, np.nan)
    idxs = np.where(ok)[0]
    if len(idxs) < 2:
        return F, B
    invB = 1.0 / B[idxs]
    integral = np.zeros(len(idxs))
    for i in range(1, len(idxs)):
        integral[i] = integral[i - 1] + 0.5 * (invB[i] + invB[i - 1]) * (q[idxs[i]] - q[idxs[i - 1]])
    F_sub = np.log(B[idxs] / B[idxs[0]]) - integral
    F_sub -= np.min(F_sub)
    F[idxs] = F_sub
    return F, B


def test_wr():
    """Unit test of Wedekind-Reguera inversion on an exact 1D double well F(x) = dG * (1 - x^2)^2."""
    from scipy.integrate import cumulative_trapezoid
    dG = 5.0
    D = 1.0
    q = np.linspace(-1.4, 1.0, 2401)
    F_true = dG * (1.0 - q ** 2) ** 2
    inner = cumulative_trapezoid(np.exp(-F_true), q, initial=0.0)
    tau = cumulative_trapezoid((np.exp(F_true) / D) * inner, q, initial=0.0)
    j = 1.0 / tau[-1]
    outer = cumulative_trapezoid(np.exp(F_true)[::-1], -q[::-1], initial=0.0)[::-1]
    Pp = (j / D) * np.exp(-F_true) * outer
    F_rec, _ = wedekind_reguera_inversion(q, Pp, tau)
    mask = (q >= -1.1) & (q <= 0.8) & np.isfinite(F_rec)
    diff = (F_rec[mask] - F_rec[mask].min()) - (F_true[mask] - F_true[mask].min())
    print(f"[WR UNIT TEST] 1D double well dG={dG}: max |F_rec - F_true| = {np.max(np.abs(diff)):.4e}")
    assert np.max(np.abs(diff)) < 0.05, "WR inversion failed!"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["test_wr", "test_wham", "wham", "mfpt"])
    ap.add_argument("--pattern", default="")
    ap.add_argument("--T", type=float, default=0.65)
    ap.add_argument("--N", type=int, default=1000)
    ap.add_argument("--out", default="wham_out")
    ap.add_argument("--cont", action="store_true")
    ap.add_argument("--nboot", type=int, default=40)
    ap.add_argument("files", nargs="*")
    args = ap.parse_args()
    if args.cmd == "test_wr":
        test_wr()
    elif args.cmd == "test_wham":
        test_wham()
    elif args.cmd == "wham":
        analyze_us(args.pattern, args.T, args.N, args.out, n_boot=args.nboot, discrete=not args.cont)
    elif args.cmd == "mfpt":
        analyze_mfpt(args.files)
