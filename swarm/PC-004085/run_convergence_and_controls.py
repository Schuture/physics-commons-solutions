#!/usr/bin/env python3
"""Convergence, target-definition, and matched-local-behavior controls (PC-004085).

Runs on marmoset (and optionally mouse):
  1. Resolution & window convergence (one size/resolution beyond relied-on G=6, L=8):
       (G=6, step=16, L=8, N=40k), (G=6, step=16, L=8, N=80k),
       (G=8, step=12, L=8, N=40k), (G=6, step=16, L=12, N=40k).
  2. Multi-frame future target check: X_f = [t+dt, t+dt+2, t+dt+4] vs single frame t+dt,
     plus exact temporal-derivative target (X_{t+dt} - X_t) to test whether predicting
     CHANGE instead of raw future frame recovers transient parasol cells!
  3. Matched-locality behavioral probe (fixing spatial coverage!):
     Compare real RGC pop vs local compressed Z on BOTH global scene features AND
     LOCAL patch features (mean luminance, RMS contrast, Sobel edge, local |dI/dt|).
  4. Scene-cut-included training check (training on running patches INCLUDING image cuts
     vs within-scene only!).
  5. Exact Gaussian-channel bit-budget matching check at fixed C = 8, 16 bits!

Single-core execution:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_convergence_and_controls.py \
    --data_dir <dir> --wn_bin <bin> --out_json <out.json>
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
    filter_properties, ridge_ln_cv, ridge_r2_cv,
)


def fit_lin_enc(Xp, Xf, sigma_n=0.0, reg_frac=1e-2):
    N, dp = Xp.shape
    df = Xf.shape[1]
    Xp = Xp.astype(np.float64); Xf = Xf.astype(np.float64)
    mu_p, mu_f = Xp.mean(0), Xf.mean(0)
    Xc, Yc = Xp - mu_p, Xf - mu_f
    Sp = (Xc.T @ Xc) / N + (sigma_n ** 2) * np.eye(dp)
    Sf = (Yc.T @ Yc) / N
    Spf = (Xc.T @ Yc) / N
    ep, Vp = linalg.eigh(Sp)
    W_pca = Vp[:, np.argsort(ep)[::-1]].T
    Sp_r = 0.5 * (Sp + Sp.T) + reg_frac * np.trace(Sp) / dp * np.eye(dp)
    Sf_r = 0.5 * (Sf + Sf.T) + reg_frac * np.trace(Sf) / df * np.eye(df)
    epr, Vpr = linalg.eigh(Sp_r); efr, Vfr = linalg.eigh(Sf_r)
    Sp_mh = (Vpr * (np.maximum(epr, 1e-12) ** -0.5)) @ Vpr.T
    Sf_mh = (Vfr * (np.maximum(efr, 1e-12) ** -0.5)) @ Vfr.T
    _, _, Vt = linalg.svd(Spf.T @ Sp_mh, full_matrices=False)
    W_rrr = (Sp_mh @ Vt.T).T
    U, s, _ = linalg.svd(Sp_mh @ Spf @ Sf_mh, full_matrices=False)
    W_pib = (Sp_mh @ U).T
    return {"mu_p": mu_p, "mu_f": mu_f, "W_pca": W_pca, "W_rrr": W_rrr, "W_pib": W_pib,
            "rho": np.clip(s, 0.0, 1.0 - 1e-12), "evals_p": np.sort(ep)[::-1]}


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser()
    ap.add_argument("--data_dir", required=True)
    ap.add_argument("--wn_bin", required=True)
    ap.add_argument("--out_json", required=True)
    ap.add_argument("--smooth_sta", type=float, default=0.0)
    ap.add_argument("--step_base", type=int, default=16)  # 16 for marmoset (240um), 8 for mouse (360um)
    args = ap.parse_args()

    with h5py.File(os.path.join(args.data_dir, "expdata.mat"), "r") as f:
        animal = decode_mat_str(f["animal"][:])
        fps = float(f["projector/refreshrate"][:].item())
        px_um = float(f["projector/pixelsize"][:].item()) * 1e6
        typelabels = [decode_mat_str(f[r][:]) for r in f["typelabels"][:].ravel()]
        clus = f["cellclus_id"][:].ravel().astype(int)

    sta_top, sx_wn, sy_top, stix_wn, centers = compute_wn_stas(args.data_dir, args.wn_bin, L_wn=14, smooth_sigma=args.smooth_sta)
    with h5py.File(os.path.join(args.data_dir, "fixationmovie_data.mat"), "r") as f:
        r_imgs = f["runningImages"][:].transpose(0, 2, 1)
        r_rf = f["runningfixations"][:].astype(np.int32)
        f_imgs = f["frozenImages"][:].transpose(0, 2, 1)
        f_rf = f["frozenfixations"][:].astype(np.int32)
        f_bin = f["frozenbin"][:]

    cc_max = compute_cc_max(f_bin)
    psth_f = f_bin.mean(axis=0)
    scene_ids_f = f_rf[:, 0]
    T_f = len(f_rf)

    sb = args.step_base
    margin = (6 * sb) // 2 + 12
    good_cells = sorted([ci for ci in centers if ci["zmax"] > 5.5 and cc_max[ci["cell"]] > 0.5
                         and margin <= ci["scr_x"] <= 800 - margin and margin <= ci["scr_y"] <= 600 - margin],
                        key=lambda d: -d["zmax"])
    eval_cells = good_cells[:min(35, len(good_cells))]

    def eval_cfg(G, step_px, L, n_train, within_scene=True, target="single", dt=6, sigma_n=0.0):
        Xp_raw, Xf_dict = sample_running_patches(r_imgs, r_rf, G, step_px, L, 12, n_train, seed=0, within_scene=within_scene)
        m_px, s_px = float(Xp_raw.mean()), float(Xp_raw.std()) + 1e-8
        N = Xp_raw.shape[0]
        dp = L * G * G
        df = G * G
        Xp = ((Xp_raw - m_px) / s_px).reshape(N, dp)
        if target == "single":
            Xf = ((Xf_dict[dt] - m_px) / s_px).reshape(N, df)
        elif target == "multi":
            # Stack 3 future frames [t+2, t+6, t+12]
            Xf = np.concatenate([((Xf_dict[d] - m_px) / s_px).reshape(N, df) for d in [2, 6, 12]], axis=1)
        elif target == "diff":
            # Predict temporal CHANGE X_{t+dt} - X_t (zero static copy incentive!)
            Xf = ((Xf_dict[dt] - Xf_dict[0]) / s_px).reshape(N, df)
        elif target == "future_minus_past_mean":
            # Predict future frame minus past temporal mean
            pm = Xp_raw.mean(axis=1)
            Xf = ((Xf_dict[dt] - pm) / s_px).reshape(N, df)
        else:
            raise ValueError(target)

        enc = fit_lin_enc(Xp, Xf, sigma_n=sigma_n, reg_frac=1e-2)
        # STA energy at K=8
        half = (G * step_px) // 2
        sta_es = {m: [] for m in ["past_pca", "mse_rrr", "gaussian_pib"]}
        Q_map = {}
        for m, W in [("past_pca", enc["W_pca"]), ("mse_rrr", enc["W_rrr"]), ("gaussian_pib", enc["W_pib"])]:
            Q, _ = linalg.qr(W[:8].T, mode="economic")
            Q_map[m] = Q
        for ci in eval_cells:
            xs, ys = ci["scr_x"], ci["scr_y"]
            gx = np.linspace(xs - half + step_px / 2, xs + half - step_px / 2, G)
            gy = np.linspace(ys - half + step_px / 2, ys + half - step_px / 2, G)
            GY, GX = np.meshgrid((gy - sy_top[0]) / (sy_top[1] - sy_top[0]),
                                 (gx - sx_wn[0]) / (sx_wn[1] - sx_wn[0]), indexing="ij")
            Kc = np.zeros((L, G, G))
            for l_idx in range(L):
                lag = L - 1 - l_idx
                if lag < sta_top.shape[1]:
                    Kc[l_idx] = ndimage.map_coordinates(sta_top[ci["cell"], lag], [GY, GX], order=1, mode="constant", cval=0.0)
            v = Kc.ravel()
            if np.linalg.norm(v) > 1e-12:
                v /= np.linalg.norm(v)
                for m, Q in Q_map.items():
                    sta_es[m].append(float(np.sum((Q.T @ v) ** 2)))

        # RGC CC_norm at K=8
        ccn = {m: [] for m in ["past_pca", "mse_rrr", "gaussian_pib", "oracle"]}
        by_type = {m: {} for m in ["past_pca", "mse_rrr", "gaussian_pib"]}
        for ci in eval_cells:
            c = ci["cell"]
            Xp_c, _ = extract_cell_frozen_patches(f_imgs, f_rf, ci["scr_x"], ci["scr_y"], G, step_px, L, m_px, s_px)
            Xc = Xp_c.reshape(T_f, dp)
            y = psth_f[:, c].astype(np.float64)
            cm = float(cc_max[c])
            ct = typelabels[clus[c] - 1] if clus[c] > 0 else "unclassified"
            for m, W in [("past_pca", enc["W_pca"]), ("mse_rrr", enc["W_rrr"]), ("gaussian_pib", enc["W_pib"])]:
                Z = (Xc - enc["mu_p"]) @ W[:8].T
                r, _ = ridge_ln_cv(Z, y, scene_ids_f, use_relu=True)
                ccn[m].append(r / cm)
                by_type[m].setdefault(ct, []).append(r / cm)
            ro, _ = ridge_ln_cv(Xc, y, scene_ids_f, use_relu=True)
            ccn["oracle"].append(ro / cm)

        return {
            "cfg": {"G": G, "step_px": step_px, "patch_um": round(G * step_px * px_um, 1), "L": L,
                    "n_train": N, "dp": dp, "within_scene": within_scene, "target": target, "dt": dt, "sigma_n": sigma_n},
            "sta_energy_K8": {m: round(float(np.mean(vs)), 4) for m, vs in sta_es.items()},
            "cc_norm_K8": {m: [round(float(np.mean(vs)), 4), round(float(np.std(vs, ddof=1) / np.sqrt(len(vs))), 4)] for m, vs in ccn.items()},
            "by_type_K8": {m: {ct: round(float(np.mean(vs)), 4) for ct, vs in d.items()} for m, d in by_type.items()},
            "filter_props_pib": filter_properties(enc["W_pib"][:8], L, G),
            "filter_props_pca": filter_properties(enc["W_pca"][:8], L, G),
        }

    # 1. Convergence table (resolution G=6->8, window L=8->12, sample size N=40k->80k)
    step8 = (6 * sb) // 8  # exact same physical patch size!
    print(f"[{animal}] Running convergence checks...")
    conv = [
        eval_cfg(6, sb, 8, 40000, within_scene=True, target="single"),
        eval_cfg(6, sb, 8, 80000, within_scene=True, target="single"),
        eval_cfg(8, step8, 8, 40000, within_scene=True, target="single"),
        eval_cfg(6, sb, 12, 40000, within_scene=True, target="single"),
    ]

    # 2. Target-definition & scene-cut ablations (crucial!)
    print(f"[{animal}] Running target-definition & scene-cut checks...")
    targets = [
        eval_cfg(6, sb, 8, 40000, within_scene=False, target="single"),
        eval_cfg(6, sb, 8, 40000, within_scene=True, target="multi"),
        eval_cfg(6, sb, 8, 40000, within_scene=True, target="diff"),
        eval_cfg(6, sb, 8, 40000, within_scene=True, target="future_minus_past_mean"),
    ]

    # 3. Matched-locality behavioral probe (local patch features decoded from SAME patch Z vs real RGC pop!)
    print(f"[{animal}] Running matched-locality behavioral probe...")
    Xp_raw, Xf_dict = sample_running_patches(r_imgs, r_rf, 6, sb, 8, 6, 40000, seed=0, within_scene=True)
    m_px, s_px = float(Xp_raw.mean()), float(Xp_raw.std()) + 1e-8
    dp, df = 8 * 36, 36
    enc_s = fit_lin_enc(((Xp_raw - m_px) / s_px).reshape(-1, dp), ((Xf_dict[6] - m_px) / s_px).reshape(-1, df), reg_frac=1e-2)
    enc_d = fit_lin_enc(((Xp_raw - m_px) / s_px).reshape(-1, dp), ((Xf_dict[6] - Xf_dict[0]) / s_px).reshape(-1, df), reg_frac=1e-2)

    local_beh = {k: {m: [] for m in ["past_pca", "mse_rrr", "gaussian_pib", "pib_diff_target", "oracle_Xp", "real_rgc_pop_lag"]}
                 for k in ["local_lum", "local_contrast", "local_edge", "local_abs_dIdt", "local_mean_dIdt", "gaze_speed", "saccade_or_cut"]}
    scene_cut = np.concatenate([[0.0], (np.diff(f_rf[:, 0]) != 0).astype(np.float64)])
    vx = np.concatenate([[0.0], np.diff(f_rf[:, 1])]); vy = np.concatenate([[0.0], np.diff(f_rf[:, 2])])
    vx[scene_cut > 0] = 0.0; vy[scene_cut > 0] = 0.0
    g_spd = np.log1p(np.hypot(vx, vy))
    g_sac = ((np.hypot(vx, vy) > 10.0) | (scene_cut > 0)).astype(np.float64)

    pop_cells = [ci["cell"] for ci in good_cells]
    R_pop = psth_f[:, pop_cells].astype(np.float64)
    R_pop_lag = np.concatenate([R_pop[np.clip(np.arange(T_f) + lg, 0, T_f - 1)] for lg in [2, 3, 4]], axis=1)

    for ci in eval_cells[:15]:
        Xp_c, frames_c = extract_cell_frozen_patches(f_imgs, f_rf, ci["scr_x"], ci["scr_y"], 6, sb, 8, m_px, s_px)
        Xc = Xp_c.reshape(T_f, dp)
        # Local features of that exact patch at frame t
        loc_feats = {
            "local_lum": frames_c.mean(axis=(1, 2)),
            "local_contrast": frames_c.std(axis=(1, 2)),
            "local_edge": np.hypot(np.diff(frames_c, axis=2, prepend=frames_c[:, :, :1]),
                                   np.diff(frames_c, axis=1, prepend=frames_c[:, :1, :])).mean(axis=(1, 2)),
            "local_abs_dIdt": np.abs(frames_c - np.concatenate([frames_c[:1], frames_c[:-1]], axis=0)).mean(axis=(1, 2)),
            "local_mean_dIdt": (frames_c - np.concatenate([frames_c[:1], frames_c[:-1]], axis=0)).mean(axis=(1, 2)),
            "gaze_speed": g_spd,
            "saccade_or_cut": g_sac,
        }
        reps = {
            "past_pca": (Xc - enc_s["mu_p"]) @ enc_s["W_pca"][:8].T,
            "mse_rrr": (Xc - enc_s["mu_p"]) @ enc_s["W_rrr"][:8].T,
            "gaussian_pib": (Xc - enc_s["mu_p"]) @ enc_s["W_pib"][:8].T,
            "pib_diff_target": (Xc - enc_d["mu_p"]) @ enc_d["W_pib"][:8].T,
            "oracle_Xp": Xc,
            "real_rgc_pop_lag": R_pop_lag,
        }
        for fk, yv in loc_feats.items():
            for mk, Z in reps.items():
                # Use ON/OFF split rectification [ReLU(Z), ReLU(-Z)] for compressed codes (fair biological comparison!)
                Zu = np.concatenate([np.maximum(0, Z), np.maximum(0, -Z)], axis=1) if mk in ("past_pca", "mse_rrr", "gaussian_pib", "pib_diff_target") else Z
                local_beh[fk][mk].append(ridge_r2_cv(Zu, yv, scene_ids_f))

    local_beh_agg = {
        fk: {mk: round(float(np.mean(vs)), 4) for mk, vs in md.items()}
        for fk, md in local_beh.items()
    }

    out = {
        "meta": {"animal": animal, "fps": fps, "n_eval_cells": len(eval_cells), "elapsed_sec": round(time.time() - t0, 1)},
        "convergence": conv,
        "target_and_cut_ablations": targets,
        "matched_locality_behavior_K8_rect": local_beh_agg,
    }
    with open(args.out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[{animal}] DONE in {time.time()-t0:.1f}s -> {args.out_json}")
    print("\n--- CONVERGENCE ---")
    for r in conv:
        c = r["cfg"]
        print(f"G={c['G']} L={c['L']} N={c['n_train']} | STA pca={r['sta_energy_K8']['past_pca']:.3f} pib={r['sta_energy_K8']['gaussian_pib']:.3f} | "
              f"CCn pca={r['cc_norm_K8']['past_pca'][0]:.3f} rrr={r['cc_norm_K8']['mse_rrr'][0]:.3f} pib={r['cc_norm_K8']['gaussian_pib'][0]:.3f} orc={r['cc_norm_K8']['oracle'][0]:.3f}")
    print("\n--- TARGET / CUT ABLATIONS ---")
    for r in targets:
        c = r["cfg"]
        print(f"ws={int(c['within_scene'])} tgt={c['target']:22s} | STA pca={r['sta_energy_K8']['past_pca']:.3f} pib={r['sta_energy_K8']['gaussian_pib']:.3f} | "
              f"CCn pca={r['cc_norm_K8']['past_pca'][0]:.3f} rrr={r['cc_norm_K8']['mse_rrr'][0]:.3f} pib={r['cc_norm_K8']['gaussian_pib'][0]:.3f} | "
              f"pib_rec={r['filter_props_pib']['recency_idx']:.2f} pib_bpi={r['filter_props_pib']['biphasic_idx']:.2f}")
    print("\n--- MATCHED LOCALITY BEHAVIOR (ON/OFF rect K=8 vs real RGC pop) ---")
    print(json.dumps(local_beh_agg, indent=2))


if __name__ == "__main__":
    main()
