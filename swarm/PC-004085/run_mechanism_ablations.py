#!/usr/bin/env python3
"""Causal mechanistic ablations explaining WHY unconstrained stimulus-only PIB
diverges from real mammalian RGCs, and EXACTLY which biological constraints
(transduction delay tau_lat, photoreceptor noise sigma_n, optimal readout lag,
horizon dt, spatial vs temporal filtering, and rectified decoding) bridge the gap!

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_mechanism_ablations.py \
    --data_dir <marmoset_or_mouse_dir> --wn_bin <bin> --out_json <out.json>
"""
import argparse
import json
import os
import time
import h5py
import numpy as np
from scipy import linalg, ndimage, stats
from run_retina_pib import (
    decode_mat_str, compute_wn_stas, compute_cc_max,
    sample_running_patches, extract_cell_frozen_patches,
    extract_full_frozen_downsampled, compute_scene_features,
    filter_properties, ridge_ln_cv, ridge_r2_cv,
)


def fit_noisy_encoders(Xp, Xf, sigma_n=0.0, reg_frac=1e-2, seed=0):
    """Exact analytical noisy-input linear encoders (adding i.i.d. photoreceptor noise
    sigma_n^2 * I to Sigma_pp, exact analytical limit of infinite noisy training data!).
    """
    N, dp = Xp.shape
    df = Xf.shape[1]
    Xp = Xp.astype(np.float64)
    Xf = Xf.astype(np.float64)
    mu_p, mu_f = Xp.mean(0), Xf.mean(0)
    Xc, Yc = Xp - mu_p, Xf - mu_f
    Sp_clean = (Xc.T @ Xc) / N
    Sp = Sp_clean + (sigma_n ** 2) * np.eye(dp)
    Sf = (Yc.T @ Yc) / N
    Spf = (Xc.T @ Yc) / N  # noise uncorrelated with future Xf!

    # PCA of noisy input (ordered by variance)
    ep, Vp = linalg.eigh(Sp)
    idx = np.argsort(ep)[::-1]
    W_pca = Vp[:, idx].T

    # Ridge whitening for RRR & PIB
    reg_p = reg_frac * np.trace(Sp) / dp
    reg_f = reg_frac * np.trace(Sf) / df
    Sp_r = 0.5 * (Sp + Sp.T) + reg_p * np.eye(dp)
    Sf_r = 0.5 * (Sf + Sf.T) + reg_f * np.eye(df)
    epr, Vpr = linalg.eigh(Sp_r); efr, Vfr = linalg.eigh(Sf_r)
    Sp_mh = (Vpr * (np.maximum(epr, 1e-12) ** -0.5)) @ Vpr.T
    Sf_mh = (Vfr * (np.maximum(efr, 1e-12) ** -0.5)) @ Vfr.T

    # MSE-RRR: minimizes E||Xf - B A (Xp + n)||^2 -> top SVD of Spf^T Sp^{-1/2}
    _, _, Vt = linalg.svd(Spf.T @ Sp_mh, full_matrices=False)
    W_rrr = (Sp_mh @ Vt.T).T
    W_rrr_orth = W_rrr / np.maximum(np.linalg.norm(W_rrr, axis=1, keepdims=True), 1e-12)

    # Exact Gaussian PIB (CCA): maximizes I(Z; Xf) - beta^{-1} I(Z; Xp+n)
    U, s, _ = linalg.svd(Sp_mh @ Spf @ Sf_mh, full_matrices=False)
    W_pib = (Sp_mh @ U).T
    W_pib_orth = W_pib / np.maximum(np.linalg.norm(W_pib, axis=1, keepdims=True), 1e-12)

    # Also spatially-decoupled control: PCA on single most-recent frame vs full window
    # And exact "Wiener" temporal-only whitening (spatial PCA + temporal)
    return {
        "mu_p": mu_p, "mu_f": mu_f,
        "W_pca": W_pca, "W_rrr": W_rrr, "W_rrr_orth": W_rrr_orth,
        "W_pib": W_pib, "W_pib_orth": W_pib_orth,
        "rho": np.clip(s, 0.0, 1.0 - 1e-12),
    }


def val_mi_and_r2(enc, Xp_va, Xf_va, Xp_tr, Xf_tr, K=8, reg_y=1e-2):
    df = Xf_va.shape[1]
    res_mi, res_r2 = {}, {}
    for name, W in [("past_pca", enc["W_pca"]), ("mse_rrr", enc["W_rrr"]), ("gaussian_pib", enc["W_pib"])]:
        Zva = (Xp_va - enc["mu_p"]) @ W[:K].T
        Ztr = (Xp_tr - enc["mu_p"]) @ W[:K].T
        Yva = Xf_va - enc["mu_f"]
        Ytr = Xf_tr - enc["mu_f"]
        Sz = np.cov(Zva, rowvar=False) + 1e-4 * np.eye(K)
        Sy = np.cov(Yva, rowvar=False) + reg_y * np.eye(df)
        Szy = (Zva.T @ Yva) / len(Zva)
        ez, Vz = linalg.eigh(Sz); ey, Vy = linalg.eigh(Sy)
        r = np.clip(linalg.svdvals((Vz * (ez ** -0.5)) @ Vz.T @ Szy @ (Vy * (ey ** -0.5)) @ Vy.T), 0.0, 1.0 - 1e-9)
        res_mi[name] = round(float(np.sum(-0.5 * np.log2(1.0 - r ** 2))), 4)
        B = linalg.solve(Ztr.T @ Ztr + 1e-2 * np.eye(K), Ztr.T @ Ytr, assume_a="pos")
        res_r2[name] = round(float(1.0 - np.mean((Yva - Zva @ B) ** 2) / np.mean(Yva ** 2)), 4)
    return res_mi, res_r2


def eval_on_rgcs(enc, cell_patches, eval_cells, psth_f, cc_max, scene_ids_f, clus, typelabels, K=8, lag_shift=0):
    """Evaluate encoders at K with optional causal shift: Z(t - lag_shift) -> R(t)."""
    out = {}
    for name, W in [("past_pca", enc["W_pca"]), ("mse_rrr", enc["W_rrr"]), ("gaussian_pib", enc["W_pib"])]:
        vals = []
        by_type = {}
        for ci in eval_cells:
            c = ci["cell"]
            Z = (cell_patches[c] - enc["mu_p"]) @ W[:K].T
            if lag_shift > 0:
                Z = np.concatenate([np.repeat(Z[:1], lag_shift, axis=0), Z[:-lag_shift]], axis=0)
            r_ln, _ = ridge_ln_cv(Z, psth_f[:, c].astype(np.float64), scene_ids_f, use_relu=True)
            ccn = r_ln / float(cc_max[c])
            vals.append(ccn)
            ct = typelabels[clus[c] - 1] if clus[c] > 0 else "unclassified"
            by_type.setdefault(ct, []).append(ccn)
        out[name] = {
            "mean": round(float(np.mean(vals)), 4),
            "sem": round(float(np.std(vals, ddof=1) / np.sqrt(len(vals))), 4),
            "by_type": {k: round(float(np.mean(v)), 4) for k, v in by_type.items()},
        }
    return out


def sta_energy(W_rows, sta_vecs, K=8):
    Q, _ = linalg.qr(W_rows[:K].T, mode="economic")
    vals = [float(np.sum((Q.T @ v) ** 2)) for v in sta_vecs]
    return round(float(np.mean(vals)), 4)


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--data_dir", required=True)
    ap.add_argument("--wn_bin", required=True)
    ap.add_argument("--out_json", required=True)
    ap.add_argument("--grid_sz", type=int, default=6)
    ap.add_argument("--step_px", type=int, default=16)
    ap.add_argument("--L", type=int, default=8)
    ap.add_argument("--smooth_sta", type=float, default=0.0)
    ap.add_argument("--n_train", type=int, default=40000)
    args = ap.parse_args()

    with h5py.File(os.path.join(args.data_dir, "expdata.mat"), "r") as f:
        animal = decode_mat_str(f["animal"][:])
        fps = float(f["projector/refreshrate"][:].item())
        px_um = float(f["projector/pixelsize"][:].item()) * 1e6
        typelabels = [decode_mat_str(f[r][:]) for r in f["typelabels"][:].ravel()]
        clus = f["cellclus_id"][:].ravel().astype(int)

    sta_top, sx_wn, sy_top, stix_wn, centers = compute_wn_stas(args.data_dir, args.wn_bin, L_wn=12, smooth_sigma=args.smooth_sta)
    with h5py.File(os.path.join(args.data_dir, "fixationmovie_data.mat"), "r") as f:
        r_imgs = f["runningImages"][:].transpose(0, 2, 1)
        r_rf = f["runningfixations"][:].astype(np.int32)
        f_imgs = f["frozenImages"][:].transpose(0, 2, 1)
        f_rf = f["frozenfixations"][:].astype(np.int32)
        f_bin = f["frozenbin"][:]

    cc_max = compute_cc_max(f_bin)
    psth_f = f_bin.mean(axis=0)
    scene_ids_f = f_rf[:, 0]
    margin = (args.grid_sz * args.step_px) // 2 + 12
    good_cells = sorted([ci for ci in centers if ci["zmax"] > 5.5 and cc_max[ci["cell"]] > 0.5
                         and margin <= ci["scr_x"] <= 800 - margin and margin <= ci["scr_y"] <= 600 - margin],
                        key=lambda d: -d["zmax"])
    eval_cells = good_cells[:min(45, len(good_cells))]

    # Sample running patches with max_dt=24
    Xp_raw, Xf_dict = sample_running_patches(r_imgs, r_rf, args.grid_sz, args.step_px, args.L, 24, args.n_train, seed=0, within_scene=True)
    mean_px, std_px = float(Xp_raw.mean()), float(Xp_raw.std()) + 1e-8
    N = Xp_raw.shape[0]
    dp = args.L * args.grid_sz * args.grid_sz
    df = args.grid_sz * args.grid_sz
    Xp_tr = ((Xp_raw - mean_px) / std_px).reshape(N, dp)
    Xf_dict_n = {d: ((Xf_dict[d] - mean_px) / std_px).reshape(N, df) for d in Xf_dict}
    nf = int(0.8 * N)

    # STA vectors
    half = (args.grid_sz * args.step_px) // 2
    sta_vecs = []
    for ci in good_cells:
        xs, ys = ci["scr_x"], ci["scr_y"]
        gx = np.linspace(xs - half + args.step_px / 2, xs + half - args.step_px / 2, args.grid_sz)
        gy = np.linspace(ys - half + args.step_px / 2, ys + half - args.step_px / 2, args.grid_sz)
        GY, GX = np.meshgrid((gy - sy_top[0]) / (sy_top[1] - sy_top[0]),
                             (gx - sx_wn[0]) / (sx_wn[1] - sx_wn[0]), indexing="ij")
        K_cell = np.zeros((args.L, args.grid_sz, args.grid_sz))
        for l_idx in range(args.L):
            lag = args.L - 1 - l_idx
            if lag < sta_top.shape[1]:
                K_cell[l_idx] = ndimage.map_coordinates(sta_top[ci["cell"], lag], [GY, GX], order=1, mode="constant", cval=0.0)
        v = K_cell.ravel()
        if np.linalg.norm(v) > 1e-12:
            sta_vecs.append(v / np.linalg.norm(v))

    # Pre-extract cell frozen patches
    cell_patches = {}
    for ci in eval_cells:
        Xp_c, _ = extract_cell_frozen_patches(f_imgs, f_rf, ci["scr_x"], ci["scr_y"], args.grid_sz, args.step_px, args.L, mean_px, std_px)
        cell_patches[ci["cell"]] = Xp_c.reshape(len(f_rf), dp)

    results = {"meta": {"animal": animal, "fps": fps, "n_eval_cells": len(eval_cells), "grid_sz": args.grid_sz, "L": args.L}}

    # --- Ablation 1: Regularization check on val I(Z; X_f) (dt=6) ---
    reg_check = []
    for rf_val in [1e-5, 1e-4, 1e-3, 1e-2, 1e-1]:
        enc = fit_noisy_encoders(Xp_tr[:nf], Xf_dict_n[6][:nf], sigma_n=0.0, reg_frac=rf_val)
        mi, r2 = val_mi_and_r2(enc, Xp_tr[nf:], Xf_dict_n[6][nf:], Xp_tr[:nf], Xf_dict_n[6][:nf], K=8, reg_y=1e-4)
        reg_check.append({"reg_frac": rf_val, "val_I_xf_bits_K8": mi, "val_mse_r2_K8": r2,
                          "sta_energy_K8": {"past_pca": sta_energy(enc["W_pca"], sta_vecs),
                                            "mse_rrr": sta_energy(enc["W_rrr_orth"], sta_vecs),
                                            "gaussian_pib": sta_energy(enc["W_pib_orth"], sta_vecs)}})
    results["ablation_1_reg_check"] = reg_check

    # --- Ablation 2: Photoreceptor noise sigma_n sweep (at dt=6, tau_lat=0) ---
    noise_sweep = []
    for sn in [0.0, 0.1, 0.3, 0.6, 1.0, 2.0]:
        enc = fit_noisy_encoders(Xp_tr, Xf_dict_n[6], sigma_n=sn, reg_frac=1e-3)
        rgc = eval_on_rgcs(enc, cell_patches, eval_cells, psth_f, cc_max, scene_ids_f, clus, typelabels, K=8, lag_shift=0)
        noise_sweep.append({
            "sigma_n": sn,
            "sta_energy_K8": {"past_pca": sta_energy(enc["W_pca"], sta_vecs),
                              "mse_rrr": sta_energy(enc["W_rrr_orth"], sta_vecs),
                              "gaussian_pib": sta_energy(enc["W_pib_orth"], sta_vecs)},
            "filter_props_K8": {"past_pca": filter_properties(enc["W_pca"][:8], args.L, args.grid_sz),
                                "mse_rrr": filter_properties(enc["W_rrr"][:8], args.L, args.grid_sz),
                                "gaussian_pib": filter_properties(enc["W_pib"][:8], args.L, args.grid_sz)},
            "cc_norm_ln_K8": rgc,
        })
    results["ablation_2_photoreceptor_noise"] = noise_sweep

    # --- Ablation 3: Readout lag shift check (Z(t - tau) -> R(t), removing lag=0 boundary mismatch!) ---
    lag_sweep = []
    enc_clean = fit_noisy_encoders(Xp_tr, Xf_dict_n[6], sigma_n=0.0, reg_frac=1e-3)
    enc_sn1 = fit_noisy_encoders(Xp_tr, Xf_dict_n[6], sigma_n=1.0, reg_frac=1e-3)
    for lag in [0, 1, 2, 3, 4]:
        lag_sweep.append({
            "lag_shift_frames": lag,
            "lag_shift_ms": round(lag * 1000.0 / fps, 1),
            "sigma_n_0": eval_on_rgcs(enc_clean, cell_patches, eval_cells, psth_f, cc_max, scene_ids_f, clus, typelabels, K=8, lag_shift=lag),
            "sigma_n_1": eval_on_rgcs(enc_sn1, cell_patches, eval_cells, psth_f, cc_max, scene_ids_f, clus, typelabels, K=8, lag_shift=lag),
        })
    results["ablation_3_optimal_readout_lag"] = lag_sweep

    # --- Ablation 4: Single-frame t-lag vs full spatiotemporal PCA/PIB + Long horizon dt=16, 24 ---
    horizon_rgc = []
    for d in [1, 6, 12, 16, 24]:
        enc_d = fit_noisy_encoders(Xp_tr, Xf_dict_n[d], sigma_n=0.6, reg_frac=1e-3)
        rgc_l0 = eval_on_rgcs(enc_d, cell_patches, eval_cells, psth_f, cc_max, scene_ids_f, clus, typelabels, K=8, lag_shift=0)
        rgc_l3 = eval_on_rgcs(enc_d, cell_patches, eval_cells, psth_f, cc_max, scene_ids_f, clus, typelabels, K=8, lag_shift=3)
        horizon_rgc.append({
            "dt_frames": d, "dt_ms": round(d * 1000.0 / fps, 1),
            "sta_energy_K8": {"past_pca": sta_energy(enc_d["W_pca"], sta_vecs),
                              "mse_rrr": sta_energy(enc_d["W_rrr_orth"], sta_vecs),
                              "gaussian_pib": sta_energy(enc_d["W_pib_orth"], sta_vecs)},
            "filter_props_pib": filter_properties(enc_d["W_pib"][:8], args.L, args.grid_sz),
            "filter_props_rrr": filter_properties(enc_d["W_rrr"][:8], args.L, args.grid_sz),
            "cc_norm_lag0": rgc_l0,
            "cc_norm_lag3": rgc_l3,
        })
    results["ablation_4_horizon_with_noise_06"] = horizon_rgc

    # --- Ablation 5: Nonlinear/rectified behavioral probe ([Z, |Z|]) at K=8 (sigma_n=0.0 and 0.6) ---
    mov_ds = extract_full_frozen_downsampled(f_imgs, f_rf, ds=20)
    feats = compute_scene_features(mov_ds, f_rf)
    centers_5 = [(280, 220), (400, 300), (520, 380), (320, 360), (480, 240)]
    beh_rect = {}
    for label, enc_u in [("sn0.0_dt6", enc_clean), ("sn0.6_dt6", fit_noisy_encoders(Xp_tr, Xf_dict_n[6], sigma_n=0.6, reg_frac=1e-3))]:
        beh_rect[label] = {}
        for mname, W in [("past_pca", enc_u["W_pca"]), ("mse_rrr", enc_u["W_rrr"]), ("gaussian_pib", enc_u["W_pib"])]:
            beh_rect[label][mname] = {}
            for fname, y_f in feats.items():
                r2_lin, r2_rect = [], []
                for (xs, ys) in centers_5:
                    Xp_pos, _ = extract_cell_frozen_patches(f_imgs, f_rf, xs, ys, args.grid_sz, args.step_px, args.L, mean_px, std_px)
                    Z = (Xp_pos.reshape(len(f_rf), dp) - enc_u["mu_p"]) @ W[:8].T
                    r2_lin.append(ridge_r2_cv(Z, y_f, scene_ids_f))
                    # ON/OFF split rectification [ReLU(Z), ReLU(-Z)] (same biological operation as RGCs!)
                    Zr = np.concatenate([np.maximum(0, Z), np.maximum(0, -Z)], axis=1)
                    r2_rect.append(ridge_r2_cv(Zr, y_f, scene_ids_f))
                beh_rect[label][mname][fname] = {"lin": round(float(np.mean(r2_lin)), 4), "on_off_rect": round(float(np.mean(r2_rect)), 4)}
    # Also include real_rgc_pop for direct comparison
    pop_cells = [ci["cell"] for ci in good_cells]
    R_pop = psth_f[:, pop_cells].astype(np.float64)
    T_f = len(f_rf)
    R_pop_lag = np.concatenate([R_pop[np.clip(np.arange(T_f) + lg, 0, T_f - 1)] for lg in [2, 3, 4]], axis=1)
    beh_rect["real_rgc_pop"] = {fname: round(ridge_r2_cv(R_pop_lag, y_f, scene_ids_f), 4) for fname, y_f in feats.items()}
    results["ablation_5_rectified_behavior_probe"] = beh_rect

    # --- Ablation 6: Simple single-frame lag-3 spatial PCA (does lag alone explain Past-PCA?) ---
    # Take ONLY frame index L-4 (lag=3) with spatial PCA (top 8 spatial modes)
    Xp_3d = Xp_tr.reshape(N, args.L, df)
    S_f3 = np.cov(Xp_3d[:, args.L - 4], rowvar=False)
    e3, V3 = linalg.eigh(S_f3)
    V3 = V3[:, np.argsort(e3)[::-1]]
    vals_lag3_sp = []
    for ci in eval_cells:
        X_f3 = cell_patches[ci["cell"]].reshape(T_f, args.L, df)[:, args.L - 4]
        Z = X_f3 @ V3[:, :8]
        r_ln, _ = ridge_ln_cv(Z, psth_f[:, ci["cell"]].astype(np.float64), scene_ids_f, use_relu=True)
        vals_lag3_sp.append(r_ln / float(cc_max[ci["cell"]]))
    # Same for frame L-1 (lag=0) spatial PCA!
    S_f0 = np.cov(Xp_3d[:, args.L - 1], rowvar=False)
    e0, V0 = linalg.eigh(S_f0)
    V0 = V0[:, np.argsort(e0)[::-1]]
    vals_lag0_sp = []
    for ci in eval_cells:
        X_f0 = cell_patches[ci["cell"]].reshape(T_f, args.L, df)[:, args.L - 1]
        Z = X_f0 @ V0[:, :8]
        r_ln, _ = ridge_ln_cv(Z, psth_f[:, ci["cell"]].astype(np.float64), scene_ids_f, use_relu=True)
        vals_lag0_sp.append(r_ln / float(cc_max[ci["cell"]]))
    results["ablation_6_single_frame_controls_K8"] = {
        "spatial_pca_lag0_only": [round(float(np.mean(vals_lag0_sp)), 4), round(float(np.std(vals_lag0_sp, ddof=1)/np.sqrt(len(vals_lag0_sp))), 4)],
        "spatial_pca_lag3_only": [round(float(np.mean(vals_lag3_sp)), 4), round(float(np.std(vals_lag3_sp, ddof=1)/np.sqrt(len(vals_lag3_sp))), 4)],
    }

    results["elapsed_sec"] = round(time.time() - t0, 1)
    with open(args.out_json, "w") as f:
        json.dump(results, f, indent=2)
    print(f"DONE in {results['elapsed_sec']}s -> {args.out_json}")
    print("\n--- NOISE SWEEP (K=8, lag=0) ---")
    for r in noise_sweep:
        print(f"sn={r['sigma_n']:.1f} | STA: pca={r['sta_energy_K8']['past_pca']:.3f} rrr={r['sta_energy_K8']['mse_rrr']:.3f} pib={r['sta_energy_K8']['gaussian_pib']:.3f} | "
              f"CCn: pca={r['cc_norm_ln_K8']['past_pca']['mean']:.3f} rrr={r['cc_norm_ln_K8']['mse_rrr']['mean']:.3f} pib={r['cc_norm_ln_K8']['gaussian_pib']['mean']:.3f} | "
              f"pib_rec={r['filter_props_K8']['gaussian_pib']['recency_idx']:.2f} pib_k={r['filter_props_K8']['gaussian_pib']['k_centroid']:.2f} pib_bpi={r['filter_props_K8']['gaussian_pib']['biphasic_idx']:.2f}")
    print("\n--- LAG SHIFT (K=8, dt=6) ---")
    for r in lag_sweep:
        print(f"lag={r['lag_shift_frames']} ({r['lag_shift_ms']}ms) | sn=0: pca={r['sigma_n_0']['past_pca']['mean']:.3f} rrr={r['sigma_n_0']['mse_rrr']['mean']:.3f} pib={r['sigma_n_0']['gaussian_pib']['mean']:.3f} | "
              f"sn=1: pca={r['sigma_n_1']['past_pca']['mean']:.3f} rrr={r['sigma_n_1']['mse_rrr']['mean']:.3f} pib={r['sigma_n_1']['gaussian_pib']['mean']:.3f}")
    print("\n--- SINGLE FRAME CONTROLS ---", results["ablation_6_single_frame_controls_K8"])


if __name__ == "__main__":
    main()
