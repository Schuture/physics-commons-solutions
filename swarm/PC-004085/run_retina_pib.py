#!/usr/bin/env python3
"""End-to-end zero-shot evaluation of purely stimulus-statistics predictive
compression on real mammalian retinal ganglion cells (Karamanlis et al., 2025,
Nature 637:394-401, GIN doi:10.12751/g-node.ejk8kx).

Strict non-circular protocol:
  - Stimulus-only compression encoders are trained EXCLUSIVELY on the disjoint
    `running` natural movie images (308 scenes marmoset / 300 scenes mouse).
    ZERO neural data and ZERO pre-selected salient variables touch training.
  - Zero-shot evaluation runs EXCLUSIVELY on the disjoint `frozen` repeated
    natural movie (22 scenes x 30 trials marmoset / 25 scenes x 32 trials mouse):
      (1) Pure geometry: fraction of white-noise STA energy captured by top-K subspace.
      (2) Held-out RGC response prediction: 5-fold scene-blocked CV LN readout CC_norm
          (all frames AND within-scene frames excluding image cuts), by cell type,
          across rank K and horizon dt, plus exact bit-budget I(Z; X_p) curves.
      (3) Filter-property signatures: spatial-freq centroid, biphasic index, recency,
          and dynamic/motion spectral energy ratio.
      (4) Post-hoc scene/behavioral-variable profile (8 variables including ground-truth
          gaze velocity, speed, saccade, scene cut, contrast, edge, flicker, luminance):
          compare compressed code Z vs REAL RGC population PSTH.
      (5) Activity-PIB vs Stimulus-PIB gap in the exact same retina (Durian et al. 2026
          comparison): R_t -> R_{t+dt} vs R_t -> X_{t+dt} subspace overlap & transfer.

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    python3 run_retina_pib.py --data_dir <dir> --wn_bin <bin> --out_json <out.json>
"""
import argparse
import json
import os
import time
import h5py
import numpy as np
from scipy import linalg, ndimage, stats
import torch
import torch.nn as nn
import torch.nn.functional as F

torch.set_num_threads(1)


def decode_mat_str(arr):
    return "".join(chr(int(c)) for c in arr.ravel() if c != 0)


def compute_wn_stas(data_dir, wn_bin_path, L_wn=14, smooth_sigma=0.0):
    """Compute exact white-noise STAs aligned to returnFixMovie screen coords (y top->bottom)."""
    with h5py.File(os.path.join(data_dir, "frozencheckerflicker_data.mat"), "r") as f:
        nx = int(f["stimPara/Nx"][:].item())
        ny = int(f["stimPara/Ny"][:].item())
        nf = int(f["stimPara/FrozenFrames"][:].item())
        sx = f["spaceVecX"][:].ravel().astype(np.float64)
        sy = f["spaceVecY"][:].ravel().astype(np.float64)
        stix = float(f["stimPara/stixelwidth"][:].item())
        fb = f["frozenbin"][:]
        psth = fb.mean(axis=0).astype(np.float32)  # (nf, nc)
    nc = psth.shape[1]
    stim = np.fromfile(wn_bin_path, dtype=np.int8).reshape(nf, ny, nx).astype(np.float32)
    S_flat = stim.reshape(nf, ny * nx)
    psth_c = psth - psth.mean(axis=0, keepdims=True)
    sta = np.zeros((nc, L_wn, ny, nx), dtype=np.float32)
    for lag in range(L_wn):
        sta[:, lag] = (psth_c[lag:].T @ S_flat[:nf - lag]).reshape(nc, ny, nx) / (nf - lag)

    # Optionally smooth spatially (helpful for fine mouse stixels) to locate RF peak cleanly
    sta_loc = sta.copy()
    if smooth_sigma > 0:
        for c in range(nc):
            for lg in range(L_wn):
                sta_loc[c, lg] = ndimage.gaussian_filter(sta[c, lg], sigma=smooth_sigma)
    bg_std = sta_loc[:, :1].std(axis=(1, 2, 3)) + 1e-12
    zmax = np.abs(sta_loc).max(axis=(1, 2, 3)) / bg_std

    # Align y axis to returnFixMovie (top->bottom): verified dx=0, dy=0 with y_scr = 600 - spaceVecY!
    centers = []
    for c in range(nc):
        lg, iy, ix = np.unravel_index(np.argmax(np.abs(sta_loc[c])), sta_loc[c].shape)
        centers.append({
            "cell": c,
            "zmax": float(zmax[c]),
            "peak_lag": int(lg),
            "scr_x": float(sx[ix]),
            "scr_y": float(600.0 - sy[iy]),
            "sign": int(1 if sta_loc[c, lg, iy, ix] > 0 else -1),
        })
    # Flip sta along y so sta_top[:, lag, 0, :] is top of screen (y_scr ~ 0)
    sta_top = sta[:, :, ::-1, :].copy()
    sy_top = (600.0 - sy)[::-1].copy()
    return sta_top, sx, sy_top, stix, centers


def compute_cc_max(fb):
    """Exact Schoppe et al. (2016) noise ceiling CC_max for trial array (nreps, T, ncells)."""
    N = fb.shape[0]
    psth = fb.mean(axis=0)
    var_psth = psth.var(axis=0, ddof=1)
    var_trials = fb.var(axis=1, ddof=1).mean(axis=0)
    sig_pow = (N * var_psth - var_trials) / (N - 1)
    return np.sqrt(np.clip(sig_pow / np.maximum(var_psth, 1e-12), 0.0, 1.0))


def sample_running_patches(imgs_yx, rf_arr, G, step_px, L, max_dt, n_samples, seed=0, within_scene=True):
    """Sample random valid spatiotemporal patches from disjoint `running` movies.
    No neural data and no salient scene variable are used.
    Returns past X_p (N, L, G, G) and dict of future frames X_f[dt] (N, G, G) for dt list.
    """
    rng = np.random.default_rng(seed)
    n_blocks, n_frames, _ = rf_arr.shape
    H_im, W_im = imgs_yx.shape[1], imgs_yx.shape[2]
    half = (G * step_px) // 2
    # We need frames [t - L, ..., t - 1] for past and t + max_dt - 1 for future
    # Wait: define past ends at t - 1, future frame at offset dt >= 0 is frame t - 1 + dt
    # (so dt=0 is exact present frame t-1, dt=1 is next frame t, dt=k is k frames ahead!)
    X_past = np.empty((n_samples, L, G, G), dtype=np.float32)
    X_meta = np.empty((n_samples, 3), dtype=np.int32)  # (block, t_end, y0, x0) -> store b, t, y0, x0
    X_pos = np.empty((n_samples, 4), dtype=np.int32)

    got = 0
    attempts = 0
    # Precompute valid image-id masks per block
    while got < n_samples and attempts < n_samples * 25:
        attempts += 1
        b = int(rng.integers(0, n_blocks))
        t_end = int(rng.integers(L - 1, n_frames - max_dt))
        t_start = t_end - L + 1
        iid = int(rf_arr[b, t_end, 0]) - 1
        if within_scene:
            if int(rf_arr[b, t_start, 0]) - 1 != iid or int(rf_arr[b, t_end + max_dt, 0]) - 1 != iid:
                continue
        # Screen coordinate randomly chosen within [half+20, 800-half-20] x [half+20, 600-half-20]
        xs = int(rng.integers(half + 20, 800 - half - 20))
        ys = int(rng.integers(half + 20, 600 - half - 20))
        # Ensure all frames [t_start .. t_end + max_dt] lie strictly inside image bounds
        trX_min = int(rf_arr[b, t_start:t_end + max_dt + 1, 1].min())
        trX_max = int(rf_arr[b, t_start:t_end + max_dt + 1, 1].max())
        trY_min = int(rf_arr[b, t_start:t_end + max_dt + 1, 2].min())
        trY_max = int(rf_arr[b, t_start:t_end + max_dt + 1, 2].max())
        ox_min = trX_min - 400 + xs - 1 - half
        ox_max = trX_max - 400 + xs - 1 + half
        oy_min = trY_min - 300 + ys - 1 - half
        oy_max = trY_max - 300 + ys - 1 + half
        if ox_min < 0 or oy_min < 0 or ox_max > W_im or oy_max > H_im:
            continue
        X_pos[got] = (b, t_end, xs, ys)
        got += 1

    # Extract all patches using exact box averaging into G x G bins
    dts = [0, 1, 2, 4, 6, 8, 12, 16, 24]
    dts = [d for d in dts if d <= max_dt]
    X_fut = {d: np.empty((got, G, G), dtype=np.float32) for d in dts}
    X_p_out = np.empty((got, L, G, G), dtype=np.float32)

    for i in range(got):
        b, t_end, xs, ys = X_pos[i]
        for l_idx in range(L):
            t = t_end - L + 1 + l_idx
            iid = int(rf_arr[b, t, 0]) - 1
            ox = int(rf_arr[b, t, 1]) - 400 + xs - 1 - half
            oy = int(rf_arr[b, t, 2]) - 300 + ys - 1 - half
            raw = imgs_yx[iid, oy:oy + G * step_px, ox:ox + G * step_px]
            X_p_out[i, l_idx] = raw.reshape(G, step_px, G, step_px).mean(axis=(1, 3))
        for d in dts:
            t = t_end + d
            iid = int(rf_arr[b, t, 0]) - 1
            ox = int(rf_arr[b, t, 1]) - 400 + xs - 1 - half
            oy = int(rf_arr[b, t, 2]) - 300 + ys - 1 - half
            raw = imgs_yx[iid, oy:oy + G * step_px, ox:ox + G * step_px]
            X_fut[d][i] = raw.reshape(G, step_px, G, step_px).mean(axis=(1, 3))

    return X_p_out, X_fut


def extract_cell_frozen_patches(imgs_yx, ff_arr, scr_x, scr_y, G, step_px, L, mean_val, std_val):
    """Extract causal movie patch X_p(t) = [t-L+1 .. t] aligned to (scr_x, scr_y) for all frozen frames."""
    T = ff_arr.shape[0]
    H_im, W_im = imgs_yx.shape[1], imgs_yx.shape[2]
    half = (G * step_px) // 2
    xs = int(round(scr_x))
    ys = int(round(scr_y))
    # First compute per-frame G x G patch (pad out-of-bounds with mean_val = 127.5)
    frames = np.full((T, G, G), mean_val, dtype=np.float32)
    for t in range(T):
        iid = int(ff_arr[t, 0]) - 1
        ox = int(ff_arr[t, 1]) - 400 + xs - 1 - half
        oy = int(ff_arr[t, 2]) - 300 + ys - 1 - half
        sz = G * step_px
        if ox >= 0 and oy >= 0 and ox + sz <= W_im and oy + sz <= H_im:
            raw = imgs_yx[iid, oy:oy + sz, ox:ox + sz]
        else:
            raw = np.full((sz, sz), mean_val, dtype=np.float32)
            sx0, sy0 = max(0, ox), max(0, oy)
            sx1, sy1 = min(W_im, ox + sz), min(H_im, oy + sz)
            if sx1 > sx0 and sy1 > sy0:
                raw[sy0 - oy:sy1 - oy, sx0 - ox:sx1 - ox] = imgs_yx[iid, sy0:sy1, sx0:sx1]
        frames[t] = raw.reshape(G, step_px, G, step_px).mean(axis=(1, 3))
    frames = (frames - mean_val) / std_val
    # Causal stack: at frame t, input is frames[t-L+1 .. t] (clamp start to frame 0)
    Xp = np.empty((T, L, G, G), dtype=np.float32)
    for l_idx in range(L):
        src = np.clip(np.arange(T) - (L - 1 - l_idx), 0, T - 1)
        Xp[:, l_idx] = frames[src]
    return Xp, frames


def extract_full_frozen_downsampled(imgs_yx, ff_arr, ds=20):
    """Downsample full 600x800 frozen movie by factor ds (for scene features & pop stimulus-PIB)."""
    T = ff_arr.shape[0]
    H_im, W_im = imgs_yx.shape[1], imgs_yx.shape[2]
    hs, ws = 600 // ds, 800 // ds
    mov = np.full((T, hs, ws), 127.5, dtype=np.float32)
    for t in range(T):
        iid = int(ff_arr[t, 0]) - 1
        ox0 = int(ff_arr[t, 1]) - 400
        oy0 = int(ff_arr[t, 2]) - 300
        raw = np.full((600, 800), 127.5, dtype=np.float32)
        sx0, sy0 = max(0, ox0), max(0, oy0)
        sx1, sy1 = min(W_im, ox0 + 800), min(H_im, oy0 + 600)
        if sx1 > sx0 and sy1 > sy0:
            raw[sy0 - oy0:sy1 - oy0, sx0 - ox0:sx1 - ox0] = imgs_yx[iid, sy0:sy1, sx0:sx1]
        mov[t] = raw.reshape(hs, ds, ws, ds).mean(axis=(1, 3))
    return mov


def fit_linear_encoders(Xp, Xf, reg_frac=1e-3, sigma_n2_frac=0.01):
    """Fit exact linear encoders strictly from stimulus patches (N, dp) and (N, df):
      - pca: unwhitened variance eigenvectors
      - past_ib: exact Gaussian IB on (X_p + noise) -> X_p (ordered by SNR = lam/(lam+sigma_n2),
                 plus noise-weighted ranking identical to Atick-Redlich/PCA ordering!)
      - rrr: exact MSE Reduced-Rank Regression minimizing E||X_f - B A X_p||^2
      - pib: exact Gaussian PIB (CCA) maximizing I(Z; X_f) - beta^{-1} I(Z; X_p)
    Each returns W of shape (r, dp) with Cov(W X_p) = I (or orthonormal rows for subspace geometry!).
    """
    Xp = Xp.astype(np.float64)
    Xf = Xf.astype(np.float64)
    N, dp = Xp.shape
    df = Xf.shape[1]
    Xp_c = Xp - Xp.mean(axis=0, keepdims=True)
    Xf_c = Xf - Xf.mean(axis=0, keepdims=True)
    Sp = (Xp_c.T @ Xp_c) / N
    Sf = (Xf_c.T @ Xf_c) / N
    Spf = (Xp_c.T @ Xf_c) / N

    reg_p = reg_frac * np.trace(Sp) / dp
    reg_f = reg_frac * np.trace(Sf) / df
    Sp_r = 0.5 * (Sp + Sp.T) + reg_p * np.eye(dp)
    Sf_r = 0.5 * (Sf + Sf.T) + reg_f * np.eye(df)

    # 1. Past-PCA (orthonormal filters ordered by variance)
    ep, Vp = linalg.eigh(Sp)
    idx_desc = np.argsort(ep)[::-1]
    ep = np.maximum(ep[idx_desc], 1e-12)
    Vp = Vp[:, idx_desc]
    W_pca = Vp.T  # (dp, dp) orthonormal rows

    # 2. Past-IB (Atick-Redlich / whitening-like past IB under sensor noise sigma_n2)
    # With X_obs = X_p + n, maximizing I(Z; X_p) - beta^{-1} I(Z; X_obs):
    # Optimal modes are PCA eigenvectors weighted by shrinkage u_i, ranked by lam_i/(lam_i+sig_n2)
    # -> Same eigenvectors as PCA, different continuous channel gain (bit allocation)!
    sigma_n2 = sigma_n2_frac * np.trace(Sp) / dp
    rho2_past = ep / (ep + sigma_n2)
    # Also compute whitened-random/high-k-retaining Past-IB filter matrix for bit-budget curve
    W_past_ib = (Vp * (ep ** -0.5)).T

    # Whitening factors for RRR & PIB
    ep_r, Vp_r = linalg.eigh(Sp_r)
    ef_r, Vf_r = linalg.eigh(Sf_r)
    ep_r = np.maximum(ep_r, 1e-12)
    ef_r = np.maximum(ef_r, 1e-12)
    Sp_mhalf = (Vp_r * (ep_r ** -0.5)) @ Vp_r.T
    Sf_mhalf = (Vf_r * (ef_r ** -0.5)) @ Vf_r.T

    # 3. MSE-RRR (linear limit of Taylor et al. 2026)
    T_rrr = Spf.T @ Sp_mhalf  # (df, dp)
    _, s_rrr, Vt_rrr = linalg.svd(T_rrr, full_matrices=False)
    W_rrr = (Sp_mhalf @ Vt_rrr.T).T  # (df, dp), Cov(W X_p) = I
    # Orthonormal basis of the linear readout directions for STA geometry
    W_rrr_orth = W_rrr / np.maximum(np.linalg.norm(W_rrr, axis=1, keepdims=True), 1e-12)

    # 4. Exact Gaussian PIB (CCA)
    M_cca = Sp_mhalf @ Spf @ Sf_mhalf
    U_cca, s_cca, _ = linalg.svd(M_cca, full_matrices=False)
    rho = np.clip(s_cca, 0.0, 1.0 - 1e-12)
    W_pib = (Sp_mhalf @ U_cca).T  # (df, dp), Cov(W X_p) = I
    W_pib_orth = W_pib / np.maximum(np.linalg.norm(W_pib, axis=1, keepdims=True), 1e-12)

    # Also compute exact PCA-whitened PIB check and Past-IB gains
    return {
        "W_pca": W_pca,
        "W_pca_white": W_past_ib,
        "W_rrr": W_rrr,
        "W_rrr_orth": W_rrr_orth,
        "W_pib": W_pib,
        "W_pib_orth": W_pib_orth,
        "evals_p": ep,
        "rho2_past": rho2_past,
        "s2_rrr": s_rrr ** 2,
        "rho_pib": rho,
        "Sp": Sp,
        "Sf": Sf,
        "Spf": Spf,
        "mu_p": Xp.mean(axis=0),
        "mu_f": Xf.mean(axis=0),
    }


def filter_properties(W, L, G):
    """Quantify spatiotemporal filter properties (no neural data):
      - k_centroid: normalized spatial frequency centroid (0=DC, 1=Nyquist)
      - biphasic_idx: |min_lob| / |max_lob| of temporal trace at peak spatial pixel
      - recency_idx: normalized temporal centroid (0=oldest frame, 1=most recent frame)
      - dynamic_ratio: fraction of (k, omega) Fourier power at |omega| > 0 (motion/transient)
    """
    ks, bpis, recs, dyns = [], [], [], []
    # Frequency grids
    fx = np.fft.fftfreq(G)
    fy = np.fft.fftfreq(G)
    KY, KX = np.meshgrid(fy, fx, indexing="ij")
    K_rad = np.hypot(KX, KY)
    k_norm = K_rad / max(K_rad.max(), 1e-12)
    for i in range(W.shape[0]):
        w = W[i].reshape(L, G, G)
        # Spatial FFT power averaged over time
        ps = np.mean(np.abs(np.fft.fft2(w)) ** 2, axis=0)
        ks.append(float(np.sum(ps * k_norm) / max(np.sum(ps), 1e-12)))
        # Temporal trace at peak spatial pixel
        iy, ix = np.unravel_index(np.argmax(np.sum(w ** 2, axis=0)), (G, G))
        tt = w[:, iy, ix]
        pos, neg = float(np.max(tt)), float(-np.min(tt))
        mx, mn = max(pos, neg), min(pos, neg)
        bpis.append(float(max(0.0, mn) / max(mx, 1e-12)))
        # Temporal energy centroid: 0=oldest (lag L-1), 1=newest (lag 0)
        te = np.sum(w ** 2, axis=(1, 2))
        recs.append(float(np.sum(te * np.arange(L)) / max((L - 1) * np.sum(te), 1e-12)))
        # 3D FFT dynamic power (omega != 0)
        p3 = np.abs(np.fft.fftn(w)) ** 2
        static_p = np.sum(p3[0])
        dyns.append(float(1.0 - static_p / max(np.sum(p3), 1e-12)))
    return {
        "k_centroid": round(float(np.mean(ks)), 4),
        "biphasic_idx": round(float(np.mean(bpis)), 4),
        "recency_idx": round(float(np.mean(recs)), 4),
        "dynamic_power_frac": round(float(np.mean(dyns)), 4),
    }


def bit_rate_of_projection(Sp, W_sub, sigma0=0.1):
    """Exact Gaussian-channel rate I(W_sub X_p + sigma0*eps; X_p) in bits."""
    C = W_sub @ Sp @ W_sub.T
    # Normalize each row of W_sub to unit latent variance so noise SNR is matched across methods!
    d = np.sqrt(np.maximum(np.diag(C), 1e-12))
    Cn = C / (d[:, None] * d[None, :])
    _, ld = np.linalg.slogdet(np.eye(len(d)) + Cn / (sigma0 ** 2))
    return float(0.5 * ld / np.log(2.0))


def gib_rate_distortion_curve(rho, betas):
    r2 = rho ** 2
    pts = []
    for b in betas:
        u = np.where(r2 > 1.0 / b, (b * r2 - 1.0) / (r2 * (b - 1.0)), 0.0)
        u = np.clip(u, 0.0, 1.0 - 1e-12)
        I_p = float(np.sum(-0.5 * np.log2(1.0 - u)))
        I_f = float(np.sum(-0.5 * np.log2(1.0 - r2 * u)))
        pts.append({"beta": float(b), "I_xp_bits": round(I_p, 4), "I_xf_bits": round(I_f, 4),
                    "active_modes": int(np.sum(u > 1e-4))})
    return pts


def ridge_ln_cv(Z, y, scene_ids, alphas=(1e-2, 1e-1, 1.0, 10.0, 100.0, 1000.0), n_folds=5, use_relu=True):
    """Scene-blocked cross-validated Ridge (+ optional post-fit monotonic nonlinearity a*ReLU(s-b)+c
    fit inside training fold ONLY) returning held-out Pearson CC and Poisson bits/spike proxy."""
    unique_scenes = np.unique(scene_ids)
    fold_map = {s: i % n_folds for i, s in enumerate(unique_scenes)}
    folds = np.array([fold_map[s] for s in scene_ids])
    best_r = -2.0
    best_pred = np.zeros_like(y)

    # Pre-standardize Z globally? No — strictly inside each fold!
    for alpha in alphas:
        pred = np.zeros_like(y)
        for k in range(n_folds):
            tr = folds != k
            te = folds == k
            Ztr = Z[tr]
            mu = Ztr.mean(axis=0, keepdims=True)
            sd = np.maximum(Ztr.std(axis=0, keepdims=True), 1e-6)
            Ztr_s = (Ztr - mu) / sd
            Zte_s = (Z[te] - mu) / sd
            ym = y[tr].mean()
            yt = y[tr] - ym
            # Solve (Z^T Z + alpha I) w = Z^T y
            A = Ztr_s.T @ Ztr_s + alpha * np.eye(Ztr_s.shape[1])
            w = linalg.solve(A, Ztr_s.T @ yt, assume_a="pos")
            s_tr = Ztr_s @ w + ym
            s_te = Zte_s @ w + ym
            if use_relu:
                # 1-param optimal non-negative threshold nonlinearity (clipped at 0 = firing rate >= 0)
                # Search simple threshold b over quantiles on train fold
                best_mse = np.inf
                b_opt, a_opt = 0.0, 1.0
                for q in [0.0, 0.25, 0.4, 0.55]:
                    b = float(np.quantile(s_tr, q))
                    h = np.maximum(0.0, s_tr - b)
                    denom = float(np.dot(h, h))
                    if denom < 1e-10:
                        continue
                    a = float(np.dot(h, y[tr]) / denom)
                    mse = float(np.mean((y[tr] - a * h) ** 2))
                    if mse < best_mse:
                        best_mse = mse
                        b_opt, a_opt = b, a
                pred[te] = a_opt * np.maximum(0.0, s_te - b_opt)
            else:
                pred[te] = s_te
        if np.std(pred) < 1e-10 or np.std(y) < 1e-10:
            r = 0.0
        else:
            r = float(np.corrcoef(y, pred)[0, 1])
        if r > best_r:
            best_r = r
            best_pred = pred
    return best_r, best_pred


def ridge_r2_cv(Z, Y, scene_ids, alphas=(1e-1, 1.0, 10.0, 100.0, 1000.0), n_folds=5):
    """Scene-blocked CV R^2 for decoding scalar behavioral/scene variable Y from Z."""
    unique_scenes = np.unique(scene_ids)
    fold_map = {s: i % n_folds for i, s in enumerate(unique_scenes)}
    folds = np.array([fold_map[s] for s in scene_ids])
    best_r2 = -1.0
    var_y = float(np.var(Y))
    if var_y < 1e-12:
        return 0.0
    for alpha in alphas:
        pred = np.zeros_like(Y)
        for k in range(n_folds):
            tr = folds != k
            te = folds == k
            mu = Z[tr].mean(axis=0, keepdims=True)
            sd = np.maximum(Z[tr].std(axis=0, keepdims=True), 1e-6)
            Ztr = (Z[tr] - mu) / sd
            Zte = (Z[te] - mu) / sd
            ym = Y[tr].mean()
            A = Ztr.T @ Ztr + alpha * np.eye(Ztr.shape[1])
            w = linalg.solve(A, Ztr.T @ (Y[tr] - ym), assume_a="pos")
            pred[te] = Zte @ w + ym
        r2 = 1.0 - float(np.mean((Y - pred) ** 2)) / var_y
        if r2 > best_r2:
            best_r2 = r2
    return float(max(0.0, best_r2))


# -------- Nonlinear stimulus-only models (PyTorch CPU, fast, shared architecture) --------

class MLPEncoder(nn.Module):
    def __init__(self, dp, K, hidden=128):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(dp, hidden),
            nn.LayerNorm(hidden),
            nn.GELU(),
            nn.Linear(hidden, hidden // 2),
            nn.LayerNorm(hidden // 2),
            nn.GELU(),
        )
        self.mu = nn.Linear(hidden // 2, K)
        self.logvar = nn.Linear(hidden // 2, K)

    def forward(self, x):
        h = self.net(x)
        return self.mu(h), torch.clamp(self.logvar(h), -6.0, 2.0)


def train_nonlinear_model(Xp_tr, Xf_tr, K, mode="pib", beta=2.0, epochs=12, batch_size=256, seed=0):
    """Train purely stimulus-only nonlinear bottleneck encoder:
      mode='ae':  reconstruct X_p (MSE, dt=0)
      mode='mse': predict X_f (MSE, Taylor-style objective)
      mode='pib': InfoNCE mutual-information lower bound I(Z; X_f) - beta^{-1} KL(q(Z|X_p)||N(0,I))
    """
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    N, dp = Xp_tr.shape
    df = Xf_tr.shape[1]
    Xt = torch.from_numpy(Xp_tr.astype(np.float32))
    Yt = torch.from_numpy((Xp_tr if mode == "ae" else Xf_tr).astype(np.float32))
    dy = Yt.shape[1]

    enc = MLPEncoder(dp, K, hidden=128)
    if mode in ("ae", "mse"):
        dec = nn.Sequential(
            nn.Linear(K, 64), nn.GELU(), nn.Linear(64, dy)
        )
        params = list(enc.parameters()) + list(dec.parameters())
    else:
        # Critic projection for InfoNCE
        critic = nn.Sequential(
            nn.Linear(dy, 96), nn.LayerNorm(96), nn.GELU(), nn.Linear(96, K)
        )
        log_temp = nn.Parameter(torch.tensor(np.log(0.2), dtype=torch.float32))
        params = list(enc.parameters()) + list(critic.parameters()) + [log_temp]

    opt = torch.optim.Adam(params, lr=2e-3, weight_decay=1e-5)
    # Use subset if very large to stay crisp on 1 CPU core
    n_use = min(N, 40000)
    idx_all = np.arange(n_use)
    last_info = {}
    for ep in range(epochs):
        rng.shuffle(idx_all)
        tot_loss, tot_nce, tot_kl, n_b = 0.0, 0.0, 0.0, 0
        for s in range(0, n_use - batch_size + 1, batch_size):
            bi = idx_all[s:s + batch_size]
            xb = Xt[bi]
            yb = Yt[bi]
            mu, logvar = enc(xb)
            opt.zero_grad()
            if mode in ("ae", "mse"):
                pred = dec(mu)
                loss = F.mse_loss(pred, yb)
                tot_loss += float(loss.item())
            else:
                std = torch.exp(0.5 * logvar)
                z = mu + std * torch.randn_like(std)
                g = critic(yb)
                # Normalize or dot-product InfoNCE (cosine-scaled keeps temperature stable)
                zn = F.normalize(z, dim=-1)
                gn = F.normalize(g, dim=-1)
                inv_t = torch.exp(-torch.clamp(log_temp, -3.5, 1.0))
                logits = (zn @ gn.T) * inv_t
                labels = torch.arange(batch_size)
                ce = F.cross_entropy(logits, labels)
                # InfoNCE lower bound in nats: log(B) - ce
                nce_nats = np.log(batch_size) - ce
                # Exact KL(N(mu, sigma^2) || N(0, I)) in nats
                kl_nats = -0.5 * torch.mean(torch.sum(1.0 + logvar - mu.pow(2) - logvar.exp(), dim=-1))
                loss = -nce_nats + (1.0 / beta) * kl_nats
                tot_nce += float(nce_nats.item()) / np.log(2.0)
                tot_kl += float(kl_nats.item()) / np.log(2.0)
                tot_loss += float(loss.item())
            loss.backward()
            opt.step()
            n_b += 1
        last_info = {"loss": round(tot_loss / max(n_b, 1), 4)}
        if mode == "pib":
            last_info["I_nce_bits"] = round(tot_nce / max(n_b, 1), 4)
            last_info["I_kl_bits"] = round(tot_kl / max(n_b, 1), 4)

    enc.eval()
    return enc, last_info


def encode_nonlinear(enc, X_np):
    with torch.no_grad():
        mu, _ = enc(torch.from_numpy(X_np.astype(np.float32)))
    return mu.numpy().astype(np.float64)


def compute_scene_features(mov_ds, ff_arr):
    """8 post-hoc physical/behavioral variables on frozen natural movie (NEVER used in training!)."""
    T = mov_ds.shape[0]
    lum = mov_ds.mean(axis=(1, 2))
    contrast = mov_ds.std(axis=(1, 2))
    gx = np.diff(mov_ds, axis=2, prepend=mov_ds[:, :, :1])
    gy = np.diff(mov_ds, axis=1, prepend=mov_ds[:, :1, :])
    edge = np.hypot(gx, gy).mean(axis=(1, 2))
    flicker = np.abs(np.diff(mov_ds, axis=0, prepend=mov_ds[:1])).mean(axis=(1, 2))
    scene_cut = np.concatenate([[0.0], (np.diff(ff_arr[:, 0]) != 0).astype(np.float64)])
    vx = np.concatenate([[0.0], np.diff(ff_arr[:, 1])])
    vy = np.concatenate([[0.0], np.diff(ff_arr[:, 2])])
    # Zero out jumps at scene cuts so velocity reflects gaze motion within a scene
    vx[scene_cut > 0] = 0.0
    vy[scene_cut > 0] = 0.0
    speed = np.hypot(vx, vy)
    log_speed = np.log1p(speed)
    saccade = ((speed > 10.0) | (scene_cut > 0)).astype(np.float64)
    return {
        "luminance": lum,
        "contrast": contrast,
        "edge_energy": edge,
        "temporal_change": flicker,
        "gaze_vx": vx,
        "gaze_vy": vy,
        "log_gaze_speed": log_speed,
        "saccade_or_cut": saccade,
    }


def activity_vs_stimulus_pib(running_bin, running_imgs_yx, running_rf, frozen_bin, frozen_mov_ds, dt_frames, top_cells, K=6, ds_pop=40):
    """Directly compare Activity-PIB (I(Z; R_{t+dt}), Durian et al. 2026) vs
    Stimulus-PIB (I(Z; X_{t+dt})) using the EXACT same neural population R_t!
    """
    # Use first 10 running blocks (fast, plenty of frames!)
    n_blk = min(running_bin.shape[0], 12)
    T_blk = running_bin.shape[1]
    R_list, Rf_list, Xf_list = [], [], []
    hs, ws = 600 // ds_pop, 800 // ds_pop
    H_im, W_im = running_imgs_yx.shape[1], running_imgs_yx.shape[2]
    # Subsample every 2 frames so running extraction is super fast (~2 seconds)
    for b in range(n_blk):
        for t in range(0, T_blk - dt_frames, 2):
            iid = int(running_rf[b, t + dt_frames, 0]) - 1
            if int(running_rf[b, t, 0]) - 1 != iid:
                continue
            ox0 = int(running_rf[b, t + dt_frames, 1]) - 400
            oy0 = int(running_rf[b, t + dt_frames, 2]) - 300
            if ox0 < 0 or oy0 < 0 or ox0 + 800 > W_im or oy0 + 600 > H_im:
                continue
            raw = running_imgs_yx[iid, oy0:oy0 + 600, ox0:ox0 + 800]
            Xf_list.append(raw.reshape(hs, ds_pop, ws, ds_pop).mean(axis=(1, 3)).ravel())
            R_list.append(running_bin[b, t, top_cells])
            Rf_list.append(running_bin[b, t + dt_frames, top_cells])

    R = np.asarray(R_list, dtype=np.float64)
    Rf = np.asarray(Rf_list, dtype=np.float64)
    Xf = np.asarray(Xf_list, dtype=np.float64)
    # Standardize stimulus pixels strictly using training-set statistics
    Xf_mu = Xf.mean(axis=0, keepdims=True)
    Xf_sd = np.maximum(Xf.std(axis=0, keepdims=True), 1e-6)
    Xf = (Xf - Xf_mu) / Xf_sd
    # Compress Xf to top 30 PCs (keeps full visual variance while eliminating collinearity)
    Xc = Xf
    _, _, Vt_x = linalg.svd(Xc[:min(4000, len(Xc))], full_matrices=False)
    Xf_pc = Xc @ Vt_x[:30].T

    # Fit CCA (exact Gaussian PIB) on R -> Rf (activity-PIB) vs R -> Xf_pc (stimulus-PIB)
    def cca_W(A, B, reg=1e-2):
        Ac = A - A.mean(0, keepdims=True)
        Bc = B - B.mean(0, keepdims=True)
        Sa = (Ac.T @ Ac) / len(A) + reg * np.trace((Ac.T @ Ac) / len(A)) / A.shape[1] * np.eye(A.shape[1])
        Sb = (Bc.T @ Bc) / len(B) + reg * np.trace((Bc.T @ Bc) / len(B)) / B.shape[1] * np.eye(B.shape[1])
        Sab = (Ac.T @ Bc) / len(A)
        ea, Va = linalg.eigh(Sa); eb, Vb = linalg.eigh(Sb)
        Sa_mh = (Va * (np.maximum(ea, 1e-12) ** -0.5)) @ Va.T
        Sb_mh = (Vb * (np.maximum(eb, 1e-12) ** -0.5)) @ Vb.T
        U, s, _ = linalg.svd(Sa_mh @ Sab @ Sb_mh, full_matrices=False)
        return (Sa_mh @ U).T, np.clip(s, 0.0, 1.0 - 1e-12)

    W_act, rho_act = cca_W(R, Rf)
    W_stm, rho_stm = cca_W(R, Xf_pc)
    # Orthonormalize readout directions in R space to compute exact principal-angle subspace overlap
    Q_act, _ = linalg.qr(W_act[:K].T, mode="economic")
    Q_stm, _ = linalg.qr(W_stm[:K].T, mode="economic")
    cos_angles = linalg.svdvals(Q_act.T @ Q_stm)
    overlap_mean_cos2 = float(np.mean(cos_angles ** 2))
    rand_overlap = float(K / len(top_cells))

    # Evaluate BOTH subspaces on held-out `frozen` movie!
    R_te = frozen_bin.mean(axis=0)[:, top_cells].astype(np.float64)
    T_te = R_te.shape[0]
    # Future stimulus on frozen movie (downsample to match ds_pop, then project to same 30 PCs)
    hs2, ws2 = frozen_mov_ds.shape[1], frozen_mov_ds.shape[2]
    if hs2 != hs or ws2 != ws:
        fy = hs2 // hs
        fx = ws2 // ws
        mov_use = frozen_mov_ds.reshape(T_te, hs, fy, ws, fx).mean(axis=(2, 4))
    else:
        mov_use = frozen_mov_ds
    X_te_raw = mov_use.reshape(T_te, -1).astype(np.float64)
    X_te_raw = (X_te_raw - Xf_mu) / Xf_sd
    X_te_pc = X_te_raw @ Vt_x[:30].T

    Z_act = (R_te[:-dt_frames] - R_te[:-dt_frames].mean(0)) @ W_act[:K].T
    Z_stm = (R_te[:-dt_frames] - R_te[:-dt_frames].mean(0)) @ W_stm[:K].T
    # Measure held-out Gaussian MI proxy -0.5 log det(I - CCA_corr^2) in bits
    def heldout_cca_mi(Z, Y, reg=1e-3):
        Zc = Z - Z.mean(0, keepdims=True); Yc = Y - Y.mean(0, keepdims=True)
        Sz = (Zc.T @ Zc) / len(Z) + reg * np.eye(Z.shape[1])
        Sy = (Yc.T @ Yc) / len(Y) + reg * np.trace((Yc.T @ Yc) / len(Y)) / Y.shape[1] * np.eye(Y.shape[1])
        Szy = (Zc.T @ Yc) / len(Z)
        ez, Vz = linalg.eigh(Sz); ey, Vy = linalg.eigh(Sy)
        M = (Vz * (ez ** -0.5)) @ Vz.T @ Szy @ (Vy * (ey ** -0.5)) @ Vy.T
        r = np.clip(linalg.svdvals(M), 0.0, 1.0 - 1e-9)
        return float(np.sum(-0.5 * np.log2(1.0 - r ** 2)))

    I_act_on_Rf = heldout_cca_mi(Z_act, R_te[dt_frames:])
    I_stm_on_Rf = heldout_cca_mi(Z_stm, R_te[dt_frames:])
    I_act_on_Xf = heldout_cca_mi(Z_act, X_te_pc[dt_frames:])
    I_stm_on_Xf = heldout_cca_mi(Z_stm, X_te_pc[dt_frames:])
    return {
        "n_train_samples": int(len(R)),
        "n_cells": int(len(top_cells)),
        "dt_frames": int(dt_frames),
        "K": int(K),
        "subspace_overlap_mean_cos2": round(overlap_mean_cos2, 4),
        "subspace_overlap_random_baseline": round(rand_overlap, 4),
        "principal_cosines": [round(float(c), 4) for c in cos_angles],
        "heldout_I_on_future_activity_bits": {
            "act_pib": round(I_act_on_Rf, 4),
            "stim_pib": round(I_stm_on_Rf, 4),
            "ratio_stim_over_act": round(I_stm_on_Rf / max(I_act_on_Rf, 1e-9), 4),
        },
        "heldout_I_on_future_stimulus_bits": {
            "act_pib": round(I_act_on_Xf, 4),
            "stim_pib": round(I_stm_on_Xf, 4),
            "ratio_act_over_stim": round(I_act_on_Xf / max(I_stm_on_Xf, 1e-9), 4),
        },
    }


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--data_dir", required=True)
    ap.add_argument("--wn_bin", required=True)
    ap.add_argument("--out_json", required=True)
    ap.add_argument("--grid_sz", type=int, default=6)
    ap.add_argument("--step_px", type=int, default=16)
    ap.add_argument("--L", type=int, default=8)
    ap.add_argument("--n_train", type=int, default=40000)
    ap.add_argument("--dt_main", type=int, default=6)
    ap.add_argument("--smooth_sta", type=float, default=0.0)
    ap.add_argument("--nl_epochs", type=int, default=10)
    ap.add_argument("--run_nl", action="store_true")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    # Load experiment metadata
    with h5py.File(os.path.join(args.data_dir, "expdata.mat"), "r") as f:
        animal = decode_mat_str(f["animal"][:])
        fps = float(f["projector/refreshrate"][:].item())
        px_um = float(f["projector/pixelsize"][:].item()) * 1e6
        typelabels = [decode_mat_str(f[r][:]) for r in f["typelabels"][:].ravel()]
        clus = f["cellclus_id"][:].ravel().astype(int)

    print(f"[{animal}] fps={fps} Hz, px={px_um:.2f} um, patch={args.grid_sz}x{args.grid_sz} step={args.step_px}px ({args.grid_sz*args.step_px*px_um:.0f} um), L={args.L} ({args.L*1000/fps:.0f} ms)")

    # 1. Exact white-noise STAs (only for RF location, polarity, cell filtering, and Eval 1 geometry!)
    sta_top, sx_wn, sy_top, stix_wn, centers = compute_wn_stas(args.data_dir, args.wn_bin, L_wn=12, smooth_sigma=args.smooth_sta)

    # 2. Load fixationmovie_data.mat
    with h5py.File(os.path.join(args.data_dir, "fixationmovie_data.mat"), "r") as f:
        r_imgs = f["runningImages"][:].transpose(0, 2, 1)  # uint8 (N, 1024, 1532)
        r_rf = f["runningfixations"][:].astype(np.int32)
        r_bin = f["runningbin"][:]
        f_imgs = f["frozenImages"][:].transpose(0, 2, 1)
        f_rf = f["frozenfixations"][:].astype(np.int32)
        f_bin = f["frozenbin"][:]

    cc_max = compute_cc_max(f_bin)
    psth_f = f_bin.mean(axis=0)  # (T_f, ncells)
    scene_ids_f = f_rf[:, 0]
    is_cut = np.concatenate([[True], np.diff(scene_ids_f) != 0])
    # Within-scene mask: exclude first L frames after any image cut so patch contains 1 single scene!
    within_mask = np.ones(len(scene_ids_f), dtype=bool)
    for t in np.where(is_cut)[0]:
        within_mask[t:min(len(scene_ids_f), t + args.L)] = False

    # Filter well-characterized cells inside screen margin so patches fit cleanly
    margin = (args.grid_sz * args.step_px) // 2 + 12
    good_cells = []
    for c_info in centers:
        c = c_info["cell"]
        if (c_info["zmax"] > 5.5 and cc_max[c] > 0.5
                and margin <= c_info["scr_x"] <= 800 - margin
                and margin <= c_info["scr_y"] <= 600 - margin):
            good_cells.append(c_info)
    good_cells = sorted(good_cells, key=lambda d: -d["zmax"])
    print(f"[{animal}] good cells (z>5.5, CC_max>0.5, inside margin): {len(good_cells)} / {len(centers)}")

    # 3. Sample PURE STIMULUS patches from disjoint `running` movies (within-scene)
    max_dt = 24
    print(f"[{animal}] sampling {args.n_train} disjoint running movie patches...")
    Xp_raw, Xf_dict = sample_running_patches(r_imgs, r_rf, args.grid_sz, args.step_px, args.L, max_dt, args.n_train, seed=args.seed, within_scene=True)
    mean_px = float(Xp_raw.mean())
    std_px = float(Xp_raw.std()) + 1e-8
    N_got = Xp_raw.shape[0]
    dp = args.L * args.grid_sz * args.grid_sz
    df = args.grid_sz * args.grid_sz
    Xp_tr = ((Xp_raw - mean_px) / std_px).reshape(N_got, dp)
    Xf_tr_dict = {d: ((Xf_dict[d] - mean_px) / std_px).reshape(N_got, df) for d in Xf_dict}
    print(f"[{animal}] sampled {N_got} valid patches in {time.time()-t0:.1f}s (dp={dp}, df={df}, mean={mean_px:.2f}, std={std_px:.2f})")

    # Split running patches 80/20 to verify stimulus-only held-out I(Z; X_f) & convergence!
    n_fit = int(0.8 * N_got)
    Xp_fit, Xp_val = Xp_tr[:n_fit], Xp_tr[n_fit:]

    # 4. Horizon sweep (stimulus-only: exact Gaussian PIB vs MSE-RRR vs Past-PCA)
    horizon_sweep = []
    enc_main = None
    for d in sorted(Xf_tr_dict.keys()):
        enc = fit_linear_encoders(Xp_fit, Xf_tr_dict[d][:n_fit], reg_frac=1e-3, sigma_n2_frac=0.01)
        # Held-out predictive MI on running validation split (top K=8)
        def val_cca_mi(W, K_eval=8):
            Z = (Xp_val - enc["mu_p"]) @ W[:K_eval].T
            Y = Xf_tr_dict[d][n_fit:] - enc["mu_f"]
            Sz = np.cov(Z, rowvar=False) + 1e-4 * np.eye(K_eval)
            Sy = np.cov(Y, rowvar=False) + 1e-3 * np.eye(df)
            Szy = (Z.T @ Y) / len(Z)
            ez, Vz = linalg.eigh(Sz); ey, Vy = linalg.eigh(Sy)
            r = np.clip(linalg.svdvals((Vz * (ez ** -0.5)) @ Vz.T @ Szy @ (Vy * (ey ** -0.5)) @ Vy.T), 0.0, 1.0 - 1e-9)
            return float(np.sum(-0.5 * np.log2(1.0 - r ** 2)))

        # Held-out MSE R^2 (top K=8)
        def val_mse_r2(W, K_eval=8):
            Ztr = (Xp_fit - enc["mu_p"]) @ W[:K_eval].T
            Zva = (Xp_val - enc["mu_p"]) @ W[:K_eval].T
            Ytr = Xf_tr_dict[d][:n_fit] - enc["mu_f"]
            Yva = Xf_tr_dict[d][n_fit:] - enc["mu_f"]
            B = linalg.solve(Ztr.T @ Ztr + 1e-3 * np.eye(K_eval), Ztr.T @ Ytr, assume_a="pos")
            pred = Zva @ B
            return float(1.0 - np.mean((Yva - pred) ** 2) / np.mean(Yva ** 2))

        if d == args.dt_main:
            enc_main = enc
        if d > 0:
            horizon_sweep.append({
                "dt_frames": int(d),
                "dt_ms": round(float(d * 1000.0 / fps), 1),
                "I_full_bits_val": round(float(np.sum(-0.5 * np.log2(1.0 - enc["rho_pib"] ** 2))), 3),
                "K8_val_I_xf_bits": {
                    "past_pca": round(val_cca_mi(enc["W_pca"]), 3),
                    "mse_rrr": round(val_cca_mi(enc["W_rrr"]), 3),
                    "gaussian_pib": round(val_cca_mi(enc["W_pib"]), 3),
                },
                "K8_val_mse_r2": {
                    "past_pca": round(val_mse_r2(enc["W_pca"]), 4),
                    "mse_rrr": round(val_mse_r2(enc["W_rrr"]), 4),
                    "gaussian_pib": round(val_mse_r2(enc["W_pib"]), 4),
                },
                "filter_props_top8": {
                    "past_pca": filter_properties(enc["W_pca"][:8], args.L, args.grid_sz),
                    "mse_rrr": filter_properties(enc["W_rrr"][:8], args.L, args.grid_sz),
                    "gaussian_pib": filter_properties(enc["W_pib"][:8], args.L, args.grid_sz),
                },
            })

    # Re-fit main encoders on FULL running training set for zero-shot RGC test
    enc_main = fit_linear_encoders(Xp_tr, Xf_tr_dict[args.dt_main], reg_frac=1e-3, sigma_n2_frac=0.01)
    # Also train a dt=1 (short horizon ~12ms) and dt=12 (long ~141-160ms) Gaussian-PIB check
    enc_dt1 = fit_linear_encoders(Xp_tr, Xf_tr_dict[1], reg_frac=1e-3)
    enc_dt12 = fit_linear_encoders(Xp_tr, Xf_tr_dict[12], reg_frac=1e-3)
    # Time-shuffled control (destroys temporal prediction structure!)
    rng = np.random.default_rng(args.seed + 99)
    shuf_idx = rng.permutation(N_got)
    enc_shuf = fit_linear_encoders(Xp_tr, Xf_tr_dict[args.dt_main][shuf_idx], reg_frac=1e-3)
    # Random orthonormal projection control (averaged over 3 seeds at eval)
    W_rands = []
    for sd_r in range(3):
        rr = np.random.default_rng(100 + sd_r)
        Q, _ = linalg.qr(rr.normal(size=(dp, df)), mode="economic")
        W_rands.append(Q.T)

    # 5. Eval 1: Pure STA subspace geometry (ZERO neural fitting!)
    # Crop each cell's flipped WN STA onto exact (L, G, G) grid centered at (scr_x, scr_y)
    half = (args.grid_sz * args.step_px) // 2
    sta_vecs = []
    for c_info in good_cells:
        c = c_info["cell"]
        xs, ys = c_info["scr_x"], c_info["scr_y"]
        # Sample sta_top[c] at grid centers using linear interpolation
        gx = np.linspace(xs - half + args.step_px / 2, xs + half - args.step_px / 2, args.grid_sz)
        gy = np.linspace(ys - half + args.step_px / 2, ys + half - args.step_px / 2, args.grid_sz)
        # Convert to WN array indices (sx_wn asc, sy_top asc)
        ix_f = (gx - sx_wn[0]) / max(sx_wn[1] - sx_wn[0], 1e-6)
        iy_f = (gy - sy_top[0]) / max(sy_top[1] - sy_top[0], 1e-6)
        GY, GX = np.meshgrid(iy_f, ix_f, indexing="ij")
        K_cell = np.zeros((args.L, args.grid_sz, args.grid_sz), dtype=np.float64)
        for l_idx in range(args.L):
            lag = args.L - 1 - l_idx  # l_idx=L-1 is lag=0 (newest frame)
            if lag < sta_top.shape[1]:
                K_cell[l_idx] = ndimage.map_coordinates(sta_top[c, lag], [GY, GX], order=1, mode="constant", cval=0.0)
        v = K_cell.ravel()
        nrm = np.linalg.norm(v)
        if nrm > 1e-12:
            sta_vecs.append((c_info, v / nrm))

    def sta_energy_in_subspace(W_rows, K):
        Q, _ = linalg.qr(W_rows[:K].T, mode="economic")
        vals = [float(np.sum((Q.T @ v) ** 2)) for _, v in sta_vecs]
        return round(float(np.mean(vals)), 4), round(float(np.std(vals, ddof=1) / np.sqrt(len(vals))), 4)

    K_list = [k for k in [1, 2, 4, 8, 12, 16, 24, 32] if k <= df]
    sta_geometry = {}
    for K in K_list:
        sta_geometry[str(K)] = {
            "random_theoretical": round(K / dp, 4),
            "random_emp": sta_energy_in_subspace(W_rands[0], K),
            "past_pca": sta_energy_in_subspace(enc_main["W_pca"], K),
            "mse_rrr": sta_energy_in_subspace(enc_main["W_rrr_orth"], K),
            "gaussian_pib_dt1": sta_energy_in_subspace(enc_dt1["W_pib_orth"], K),
            "gaussian_pib_main": sta_energy_in_subspace(enc_main["W_pib_orth"], K),
            "gaussian_pib_dt12": sta_energy_in_subspace(enc_dt12["W_pib_orth"], K),
            "shuffled_pib": sta_energy_in_subspace(enc_shuf["W_pib_orth"], K),
        }

    # 6. Train Nonlinear stimulus-only models (if --run_nl) at K_nl = 8 and K_nl = 16
    nl_models = {}
    nl_train_info = {}
    if args.run_nl:
        for K_nl in [k for k in [8, 16] if k <= df]:
            nl_models[K_nl] = {}
            nl_train_info[str(K_nl)] = {}
            for mname, mode, beta in [
                ("nl_ae", "ae", 1.0),
                ("nl_mse", "mse", 1.0),
                ("nl_pib_b2", "pib", 2.0),
                ("nl_pib_b8", "pib", 8.0),
            ]:
                print(f"[{animal}] training {mname} (K={K_nl}, epochs={args.nl_epochs})...")
                enc_nl, info = train_nonlinear_model(Xp_tr, Xf_tr_dict[args.dt_main], K_nl, mode=mode, beta=beta,
                                                     epochs=args.nl_epochs, batch_size=256, seed=args.seed)
                nl_models[K_nl][mname] = enc_nl
                nl_train_info[str(K_nl)][mname] = info

    # 7. Eval 2: Zero-shot Held-Out RGC Response Prediction (CC_norm) on disjoint `frozen` movie!
    eval_cells = good_cells[:min(len(good_cells), 45)]
    # Pre-extract cell frozen patches once
    cell_patches = {}
    for c_info in eval_cells:
        c = c_info["cell"]
        Xp_c, _ = extract_cell_frozen_patches(f_imgs, f_rf, c_info["scr_x"], c_info["scr_y"],
                                              args.grid_sz, args.step_px, args.L, mean_px, std_px)
        cell_patches[c] = Xp_c.reshape(len(f_rf), dp)

    rgc_eval = {"n_cells": len(eval_cells), "by_K": {}, "by_cell_type_K8": {}, "within_scene_K8_K16": {}, "bit_rates": {}}
    K_eval_list = [k for k in [2, 4, 8, 16, 32] if k <= df]
    for K in K_eval_list:
        methods = {
            "past_pca": lambda X, K=K: (X - enc_main["mu_p"]) @ enc_main["W_pca"][:K].T,
            "mse_rrr": lambda X, K=K: (X - enc_main["mu_p"]) @ enc_main["W_rrr"][:K].T,
            "gaussian_pib_dt1": lambda X, K=K: (X - enc_dt1["mu_p"]) @ enc_dt1["W_pib"][:K].T,
            "gaussian_pib_main": lambda X, K=K: (X - enc_main["mu_p"]) @ enc_main["W_pib"][:K].T,
            "gaussian_pib_dt12": lambda X, K=K: (X - enc_dt12["mu_p"]) @ enc_dt12["W_pib"][:K].T,
            "shuffled_pib": lambda X, K=K: (X - enc_shuf["mu_p"]) @ enc_shuf["W_pib"][:K].T,
            "random": lambda X, K=K: X @ W_rands[0][:K].T,
        }
        if args.run_nl and K in nl_models:
            for mname, enc_nl in nl_models[K].items():
                methods[mname] = lambda X, e=enc_nl: encode_nonlinear(e, X)
        if K == K_eval_list[-1]:
            methods["oracle_full_Xp"] = lambda X: X

        # Bit rates (at fixed sensor noise sigma0=0.1) for linear methods
        rgc_eval["bit_rates"][str(K)] = {
            "past_pca": round(bit_rate_of_projection(enc_main["Sp"], enc_main["W_pca"][:K], 0.1), 3),
            "mse_rrr": round(bit_rate_of_projection(enc_main["Sp"], enc_main["W_rrr"][:K], 0.1), 3),
            "gaussian_pib_main": round(bit_rate_of_projection(enc_main["Sp"], enc_main["W_pib"][:K], 0.1), 3),
        }

        res_k = {m: [] for m in methods}
        res_k_lin = {m: [] for m in methods}
        res_k_ws = {m: [] for m in methods}
        per_type = {}
        for c_info in eval_cells:
            c = c_info["cell"]
            y = psth_f[:, c].astype(np.float64)
            cm = float(cc_max[c])
            Xc = cell_patches[c]
            ct = typelabels[clus[c] - 1] if clus[c] > 0 else "unclassified"
            for m, fn in methods.items():
                Z = fn(Xc)
                r_ln, _ = ridge_ln_cv(Z, y, scene_ids_f, use_relu=True)
                r_lin, _ = ridge_ln_cv(Z, y, scene_ids_f, use_relu=False)
                ccn = r_ln / cm
                res_k[m].append(ccn)
                res_k_lin[m].append(r_lin / cm)
                if K in (8, 16):
                    r_ws, _ = ridge_ln_cv(Z[within_mask], y[within_mask], scene_ids_f[within_mask], use_relu=True)
                    res_k_ws[m].append(r_ws / cm)
                if K == 8:
                    per_type.setdefault(ct, {}).setdefault(m, []).append(ccn)

        rgc_eval["by_K"][str(K)] = {
            m: {
                "cc_norm_ln": [round(float(np.mean(res_k[m])), 4), round(float(np.std(res_k[m], ddof=1) / np.sqrt(len(res_k[m]))), 4)],
                "cc_norm_lin": [round(float(np.mean(res_k_lin[m])), 4), round(float(np.std(res_k_lin[m], ddof=1) / np.sqrt(len(res_k_lin[m]))), 4)],
            } for m in methods
        }
        if K in (8, 16):
            rgc_eval["within_scene_K8_K16"][str(K)] = {
                m: [round(float(np.mean(res_k_ws[m])), 4), round(float(np.std(res_k_ws[m], ddof=1) / np.sqrt(len(res_k_ws[m]))), 4)]
                for m in methods
            }
        if K == 8:
            rgc_eval["by_cell_type_K8"] = {
                ct: {
                    "n": len(next(iter(d_m.values()))),
                    "cc_norm_ln": {m: round(float(np.mean(vs)), 4) for m, vs in d_m.items()},
                } for ct, d_m in per_type.items()
            }

    # Also test paired differences (gaussian_pib_main vs past_pca, gaussian_pib_main vs mse_rrr) at K=8
    paired_stats = {}
    if "8" in rgc_eval["by_K"]:
        # Recompute quick per-cell paired t-test / Wilcoxon at K=8
        vals_m = {}
        for m, fn in [
            ("past_pca", lambda X: (X - enc_main["mu_p"]) @ enc_main["W_pca"][:8].T),
            ("mse_rrr", lambda X: (X - enc_main["mu_p"]) @ enc_main["W_rrr"][:8].T),
            ("gaussian_pib_main", lambda X: (X - enc_main["mu_p"]) @ enc_main["W_pib"][:8].T),
            ("gaussian_pib_dt1", lambda X: (X - enc_dt1["mu_p"]) @ enc_dt1["W_pib"][:8].T),
            ("oracle_full_Xp", lambda X: X),
        ]:
            vals_m[m] = np.array([ridge_ln_cv(fn(cell_patches[ci["cell"]]), psth_f[:, ci["cell"]].astype(np.float64), scene_ids_f, use_relu=True)[0] / float(cc_max[ci["cell"]]) for ci in eval_cells])
        for a, b in [("gaussian_pib_main", "past_pca"), ("gaussian_pib_main", "mse_rrr"),
                     ("gaussian_pib_dt1", "past_pca"), ("oracle_full_Xp", "gaussian_pib_main")]:
            diff = vals_m[a] - vals_m[b]
            w_p = float(stats.wilcoxon(diff).pvalue) if np.any(diff != 0) else 1.0
            paired_stats[f"{a}_minus_{b}"] = {
                "mean_diff": round(float(diff.mean()), 4),
                "sem_diff": round(float(diff.std(ddof=1) / np.sqrt(len(diff))), 4),
                "frac_positive": round(float((diff > 0).mean()), 3),
                "wilcoxon_p": float(f"{w_p:.3e}"),
            }

    # 8. Eval 4: Post-hoc Behavioral / Scene Feature Profile (NEVER used in training!)
    mov_ds = extract_full_frozen_downsampled(f_imgs, f_rf, ds=20)  # (T_f, 30, 40)
    feats = compute_scene_features(mov_ds, f_rf)
    # Use a central patch on frozen movie (or average decoded R^2 across 5 representative positions!)
    centers_5 = [(280, 220), (400, 300), (520, 380), (320, 360), (480, 240)]
    beh_methods = ["past_pca", "mse_rrr", "gaussian_pib_main", "gaussian_pib_dt1"]
    if args.run_nl and 8 in nl_models:
        beh_methods += ["nl_ae", "nl_mse", "nl_pib_b2", "nl_pib_b8"]
    beh_profile = {m: {} for m in beh_methods + ["real_rgc_pop"]}

    # Real RGC population decoder (all good cells, aligned at causal lag +3 frames = ~35-40 ms)
    pop_cells = [ci["cell"] for ci in good_cells]
    R_pop = psth_f[:, pop_cells].astype(np.float64)
    # Build short temporal window [t+1..t+5] of spikes to decode scene event at frame t (exact causal latency!)
    T_f = len(f_rf)
    R_pop_lag = np.concatenate([R_pop[np.clip(np.arange(T_f) + lg, 0, T_f - 1)] for lg in [2, 3, 4]], axis=1)
    for fname, y_f in feats.items():
        beh_profile["real_rgc_pop"][fname] = round(ridge_r2_cv(R_pop_lag, y_f, scene_ids_f), 4)

    for m in beh_methods:
        for fname, y_f in feats.items():
            r2s = []
            for (xs, ys) in centers_5:
                Xp_pos, _ = extract_cell_frozen_patches(f_imgs, f_rf, xs, ys, args.grid_sz, args.step_px, args.L, mean_px, std_px)
                Xp_pos = Xp_pos.reshape(T_f, dp)
                if m == "past_pca":
                    Z = (Xp_pos - enc_main["mu_p"]) @ enc_main["W_pca"][:8].T
                elif m == "mse_rrr":
                    Z = (Xp_pos - enc_main["mu_p"]) @ enc_main["W_rrr"][:8].T
                elif m == "gaussian_pib_main":
                    Z = (Xp_pos - enc_main["mu_p"]) @ enc_main["W_pib"][:8].T
                elif m == "gaussian_pib_dt1":
                    Z = (Xp_pos - enc_dt1["mu_p"]) @ enc_dt1["W_pib"][:8].T
                else:
                    Z = encode_nonlinear(nl_models[8][m], Xp_pos)
                r2s.append(ridge_r2_cv(Z, y_f, scene_ids_f))
            beh_profile[m][fname] = round(float(np.mean(r2s)), 4)

    # Compare profile alignment with REAL RGC population
    fnames = list(feats.keys())
    v_rgc = np.array([beh_profile["real_rgc_pop"][k] for k in fnames])
    beh_alignment = {}
    for m in beh_methods:
        v_m = np.array([beh_profile[m][k] for k in fnames])
        cos = float(np.dot(v_m, v_rgc) / max(np.linalg.norm(v_m) * np.linalg.norm(v_rgc), 1e-12))
        spr = float(stats.spearmanr(v_m, v_rgc).statistic)
        beh_alignment[m] = {"cosine_to_rgc": round(cos, 4), "spearman_to_rgc": round(spr, 4),
                            "mean_r2": round(float(v_m.mean()), 4)}

    # 9. Eval 5: Activity-PIB vs Stimulus-PIB gap in this exact mammalian retina!
    pop_top = [ci["cell"] for ci in good_cells[:min(24, len(good_cells))]]
    act_vs_stim = activity_vs_stimulus_pib(r_bin, r_imgs, r_rf, f_bin, mov_ds, args.dt_main, pop_top, K=6, ds_pop=40)

    out = {
        "meta": {
            "animal": animal,
            "data_dir": os.path.basename(args.data_dir),
            "fps": fps,
            "px_um": px_um,
            "grid_sz": args.grid_sz,
            "step_px": args.step_px,
            "patch_um": round(args.grid_sz * args.step_px * px_um, 1),
            "L_frames": args.L,
            "L_ms": round(args.L * 1000.0 / fps, 1),
            "dt_main_frames": args.dt_main,
            "dt_main_ms": round(args.dt_main * 1000.0 / fps, 1),
            "n_train_patches": N_got,
            "dp": dp,
            "df": df,
            "n_good_cells": len(good_cells),
            "n_eval_cells": len(eval_cells),
            "median_cc_max_eval": round(float(np.median([cc_max[ci["cell"]] for ci in eval_cells])), 4),
            "elapsed_sec": round(time.time() - t0, 1),
            "seed": args.seed,
        },
        "gib_rd_curve_main": gib_rate_distortion_curve(enc_main["rho_pib"], [1.05, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0, 25.0, 100.0]),
        "horizon_sweep": horizon_sweep,
        "sta_geometry": sta_geometry,
        "nl_train_info": nl_train_info,
        "rgc_eval": rgc_eval,
        "paired_stats_K8": paired_stats,
        "behavior_profile_K8": beh_profile,
        "behavior_alignment_to_rgc": beh_alignment,
        "activity_vs_stimulus_pib": act_vs_stim,
    }
    os.makedirs(os.path.dirname(os.path.abspath(args.out_json)), exist_ok=True)
    with open(args.out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[{animal}] DONE in {time.time()-t0:.1f}s -> {args.out_json}")
    print("K=8 CC_norm (LN):", json.dumps(rgc_eval["by_K"].get("8", {}), indent=2))
    print("Paired stats K=8:", json.dumps(paired_stats, indent=2))
    print("Act vs Stim PIB:", json.dumps(act_vs_stim, indent=2))


if __name__ == "__main__":
    main()
