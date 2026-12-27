"""High-statistics 2D BM NRCH steady-state runner with full in-situ kinetic rate extraction."""
import sys, os, time, json
import numpy as np
from scipy.stats import ks_2samp
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
from nrch2d import NRCH2D
from droplets import segment_periodic, match_frames

GAMMA = np.sqrt(2.0) / 3.0


def run_steady_state(label, L, N, D22, D_tilde, phi_bar, T_burn=15000.0, T_meas=30000.0,
                     dt=0.4, dt_frame=40.0, seed=0, thresh=0.0, min_area=4.0,
                     dealias="2/3", ic="spinodal", phi0_custom=None, psi0_custom=None,
                     out_dir="runs"):
    os.makedirs(out_dir, exist_ok=True)
    dx = L / N
    sol = NRCH2D(N, N, L, L, D22=D22, D_tilde=D_tilde, dt=dt, dealias=dealias)

    if phi0_custom is not None:
        phi = phi0_custom.copy()
        psi = psi0_custom.copy()
    else:
        rng = np.random.default_rng(seed)
        phi = phi_bar + 0.1 * rng.uniform(-1.0, 1.0, (N, N))
        psi = 0.1 * rng.uniform(-1.0, 1.0, (N, N))
    phi -= (phi.mean() - phi_bar)
    psi -= psi.mean()

    t0 = time.perf_counter()
    # Burn-in, logging coarse N(t) every 2000 time units
    burn_chunk = min(2000.0, T_burn) if T_burn > 0 else 0.0
    burn_log = []
    if T_burn > 0:
        nb = max(1, int(round(T_burn / burn_chunk)))
        steps_b = int(round((T_burn / nb) / dt))
        for ib in range(nb):
            phi, psi = sol.run(phi, psi, steps_b)
            if not np.all(np.isfinite(phi)):
                return {"ok": False, "label": label, "reason": "non-finite in burn"}
            _, pr = segment_periodic(phi, dx, dx, thresh=thresh, min_area=min_area)
            burn_log.append((float((ib + 1) * steps_b * dt), len(pr),
                               float(np.mean([p["d"] for p in pr])) if pr else 0.0))

    # Measurement
    n_frames = int(round(T_meas / dt_frame))
    spf = int(round(dt_frame / dt))
    eff_dtf = spf * dt

    ts, Ns, d_means, d_stds, d_maxs, f_areas, pols, v_vecs_mean = [], [], [], [], [], [], [], []
    all_A, all_d, all_asp, all_comp, all_t = [], [], [], [], []
    # Kept (1->1) tracks
    kept_A, kept_sp, kept_dAdt = [], [], []
    # Splits (1 -> k>=2)
    split_par_A, split_z = [], []
    split_mult = []
    # Merges (k>=2 -> 1)
    merge_pairs = []  # (A1, A2, A_child) for binary merges
    merge_mult = []
    # Nucleation / dissolution
    nuc_A, dis_A = [], []
    n_complex = 0
    # Pair counts for coalescence kernel normalization: use coarse 8 bins in d=[0, 100]
    d_edges = np.array([0.0, 10.0, 16.0, 22.0, 28.0, 36.0, 46.0, 60.0, 200.0])
    A_edges = d_edges ** 2
    nbins = len(d_edges) - 1
    pair_frame_sum = np.zeros((nbins, nbins), dtype=np.float64)
    merge_bin_cnt = np.zeros((nbins, nbins), dtype=np.float64)
    # Pair relative speed statistics |v_i - v_j|
    rel_speeds_all = []
    # Also save 1-to-1 instantaneous speeds in frame for pair relative velocity
    lab_p, props_p = segment_periodic(phi, dx, dx, thresh=thresh, min_area=min_area)
    t_now = T_burn

    for fi in range(n_frames):
        # Count frame-start populations in area bins
        As_p = np.array([p["area"] for p in props_p], dtype=np.float64)
        if len(As_p) >= 2:
            bidx = np.clip(np.digitize(As_p, A_edges) - 1, 0, nbins - 1)
            cnt = np.bincount(bidx, minlength=nbins).astype(np.float64)
            # unordered pair counts: cnt_i * cnt_j (i!=j), cnt_i*(cnt_i-1)/2 (i==j)
            pm = np.outer(cnt, cnt)
            np.fill_diagonal(pm, cnt * (cnt - 1.0) * 0.5)
            pair_frame_sum += pm

        phi, psi = sol.run(phi, psi, spf)
        t_now += eff_dtf
        if not np.all(np.isfinite(phi)):
            return {"ok": False, "label": label, "reason": f"non-finite at t={t_now}"}
        lab, props = segment_periodic(phi, dx, dx, thresh=thresh, min_area=min_area)

        cur_A = np.array([p["area"] for p in props], dtype=np.float64)
        cur_d = np.sqrt(cur_A)
        ts.append(t_now)
        Ns.append(len(props))
        d_means.append(float(cur_d.mean()) if len(cur_d) else 0.0)
        d_stds.append(float(cur_d.std()) if len(cur_d) else 0.0)
        d_maxs.append(float(cur_d.max()) if len(cur_d) else 0.0)
        f_areas.append(float(cur_A.sum() / (L * L)))
        for p in props:
            all_A.append(p["area"])
            all_d.append(p["d"])
            all_asp.append(p["aspect"])
            all_comp.append(p["compactness"])
            all_t.append(t_now)

        ev = match_frames(lab_p, props_p, lab, props, L, L, eff_dtf)
        n_complex += ev["complex"]
        frame_vels = []
        frame_uvs = []
        for p1, p2, vx, vy, sp, dAdt in ev["kept"]:
            kept_A.append(0.5 * (p1["area"] + p2["area"]))
            kept_sp.append(sp)
            kept_dAdt.append(dAdt)
            if sp > 1e-5:
                frame_uvs.append((vx / sp, vy / sp))
                frame_vels.append((vx, vy))
        if len(frame_uvs) >= 2:
            uv = np.array(frame_uvs)
            pols.append(float(np.hypot(uv[:, 0].mean(), uv[:, 1].mean())))
            vv = np.array(frame_vels)
            v_vecs_mean.append((float(vv[:, 0].mean()), float(vv[:, 1].mean())))
            if fi % 5 == 0:
                dv = vv[:, None, :] - vv[None, :, :]
                iu, ju = np.triu_indices(len(vv), k=1)
                rel_speeds_all.extend(np.hypot(dv[iu, ju, 0], dv[iu, ju, 1]).tolist())
        else:
            pols.append(np.nan)

        for par, dtrs in ev["splits"]:
            split_par_A.append(par["area"])
            split_mult.append(len(dtrs))
            tot_d = sum(q["area"] for q in dtrs)
            if len(dtrs) == 2 and tot_d > 0:
                split_z.append(dtrs[0]["area"] / tot_d)
                split_z.append(dtrs[1]["area"] / tot_d)
            elif tot_d > 0:
                for q in dtrs:
                    split_z.append(q["area"] / tot_d)

        for pars, ch in ev["merges"]:
            merge_mult.append(len(pars))
            if len(pars) == 2:
                a1, a2 = sorted([pars[0]["area"], pars[1]["area"]])
                merge_pairs.append((a1, a2, ch["area"]))
                i1 = int(np.clip(np.digitize(a1, A_edges) - 1, 0, nbins - 1))
                i2 = int(np.clip(np.digitize(a2, A_edges) - 1, 0, nbins - 1))
                merge_bin_cnt[i1, i2] += 1.0
                if i1 != i2:
                    merge_bin_cnt[i2, i1] += 1.0

        for p in ev["nucleated"]:
            nuc_A.append(p["area"])
        for p in ev["dissolved"]:
            dis_A.append(p["area"])

        lab_p, props_p = lab, props

    el = time.perf_counter() - t0
    all_d = np.array(all_d, dtype=np.float64)
    all_A = np.array(all_A, dtype=np.float64)
    all_t = np.array(all_t, dtype=np.float64)
    # Stationarity check: 1st half vs 2nd half KS test
    t_mid = T_burn + 0.5 * T_meas
    d1 = all_d[all_t < t_mid]
    d2 = all_d[all_t >= t_mid]
    ks_half = float(ks_2samp(d1, d2).statistic) if len(d1) > 10 and len(d2) > 10 else np.nan
    ks_half_p = float(ks_2samp(d1, d2).pvalue) if len(d1) > 10 and len(d2) > 10 else np.nan

    mu_d = float(all_d.mean())
    sd_d = float(all_d.std())
    alpha_mom = (mu_d / sd_d) ** 2 if sd_d > 0 else 0.0
    beta_mom = (sd_d ** 2) / mu_d if mu_d > 0 else 0.0
    # Effective area-based coalescence kernel (global scalar K_eff = L^2 * R_merge / (N(N-1)/2))
    N_mean = float(np.mean(Ns))
    n_pairs_mean = float(np.mean([n * (n - 1) * 0.5 for n in Ns]))
    R_merge_bin = len(merge_pairs) / (n_frames * eff_dtf)
    R_split = len(split_par_A) / (n_frames * eff_dtf)
    K_eff = (L * L) * R_merge_bin / max(1e-12, n_pairs_mean)
    B_eff = R_split / max(1e-12, N_mean)
    l0 = GAMMA / D22
    v0 = D22 * D22 / GAMMA
    t0_s = GAMMA * GAMMA / (D22 ** 3)
    pol_arr = np.array(pols, dtype=np.float64)
    pol_mean = float(np.nanmean(pol_arr)) if np.any(np.isfinite(pol_arr)) else np.nan
    rel_sp_mean = float(np.mean(rel_speeds_all)) if rel_speeds_all else np.nan
    kept_sp_arr = np.array(kept_sp, dtype=np.float64)

    summary = {
        "ok": True, "label": label, "ic": ic, "seed": seed,
        "L": L, "N_grid": N, "dx": dx, "dt": dt, "dt_frame": eff_dtf,
        "dealias": dealias, "thresh": thresh, "min_area": min_area,
        "D22": D22, "D_tilde": D_tilde, "theta": -(D_tilde / D22) ** 2,
        "phi_bar": phi_bar, "T_burn": T_burn, "T_meas": n_frames * eff_dtf,
        "phi_final_mean": float(phi.mean()), "phi_final_std": float(phi.std()),
        "phi_min": float(phi.min()), "phi_max": float(phi.max()),
        "f_area": float(np.mean(f_areas)),
        "N_mean": N_mean, "N_std": float(np.std(Ns)),
        "n_samples": int(len(all_d)),
        "d_mean": mu_d, "d_std": sd_d, "d_median": float(np.median(all_d)),
        "d_max": float(all_d.max()), "d_q10": float(np.quantile(all_d, 0.1)), "d_q90": float(np.quantile(all_d, 0.9)),
        "d_hat_mean": mu_d / l0, "d_hat_std": sd_d / l0,
        "A_mean": float(all_A.mean()), "A_std": float(all_A.std()),
        "gamma_alpha": alpha_mom, "gamma_beta": beta_mom,
        "aspect_mean": float(np.mean(all_asp)), "compact_mean": float(np.mean(all_comp)),
        "P_pol": pol_mean, "P_pol_std": float(np.nanstd(pol_arr)) if np.any(np.isfinite(pol_arr)) else np.nan,
        "v_mean": float(kept_sp_arr.mean()) if len(kept_sp_arr) else np.nan,
        "v_hat_mean": float(kept_sp_arr.mean() / v0) if len(kept_sp_arr) else np.nan,
        "v_rel_mean": rel_sp_mean,
        "n_merges_bin": len(merge_pairs), "n_merges_all": len(merge_mult),
        "n_splits": len(split_par_A), "n_nuc": len(nuc_A), "n_dis": len(dis_A), "n_complex": n_complex,
        "R_merge_bin": R_merge_bin, "R_split": R_split,
        "K_eff": K_eff, "K_eff_hat": K_eff * t0_s / (l0 * l0),
        "B_eff": B_eff, "B_eff_hat": B_eff * t0_s,
        "ks_half": ks_half, "ks_half_p": ks_half_p,
        "elapsed_s": el,
        "burn_log": burn_log,
    }
    np.savez_compressed(
        os.path.join(out_dir, f"{label}.npz"),
        phi_final=phi.astype(np.float32),
        psi_final=psi.astype(np.float32),
        ts=np.array(ts), Ns=np.array(Ns), d_means=np.array(d_means), d_stds=np.array(d_stds),
        d_maxs=np.array(d_maxs), f_areas=np.array(f_areas), pols=pol_arr,
        all_A=all_A, all_d=all_d, all_asp=np.array(all_asp), all_comp=np.array(all_comp), all_t=all_t,
        kept_A=np.array(kept_A), kept_sp=kept_sp_arr, kept_dAdt=np.array(kept_dAdt),
        split_par_A=np.array(split_par_A), split_z=np.array(split_z), split_mult=np.array(split_mult),
        merge_pairs=np.array(merge_pairs) if merge_pairs else np.zeros((0, 3)),
        nuc_A=np.array(nuc_A), dis_A=np.array(dis_A),
        d_edges=d_edges, pair_frame_sum=pair_frame_sum, merge_bin_cnt=merge_bin_cnt,
        rel_speeds=np.array(rel_speeds_all),
    )
    json.dump(summary, open(os.path.join(out_dir, f"{label}.json"), "w"), indent=2)
    print(f"[{label}] N={N_mean:.1f} f={summary['f_area']:.3f} <d>={mu_d:.2f}±{sd_d:.2f} (dh={summary['d_hat_mean']:.2f}) "
          f"a={alpha_mom:.2f} b={beta_mom:.2f} P={pol_mean:.3f} v={summary['v_mean']:.4f} vrel={rel_sp_mean:.4f} "
          f"M={len(merge_pairs)}/{len(merge_mult)} S={len(split_par_A)} N/D/C={len(nuc_A)}/{len(dis_A)}/{n_complex} "
          f"Keff={K_eff:.3f} Beff={B_eff:.2e} KS½={ks_half:.3f} ({el:.1f}s)")
    return summary


if __name__ == "__main__":
    # CLI: label L N D22 D_tilde phi_bar T_burn T_meas dt dt_frame seed
    args = sys.argv[1:]
    label = args[0]
    L, N = float(args[1]), int(args[2])
    D22, Dt, pbar = float(args[3]), float(args[4]), float(args[5])
    Tb, Tm, dt, dtf = float(args[6]), float(args[7]), float(args[8]), float(args[9])
    seed = int(args[10]) if len(args) > 10 else 0
    dealias = args[11] if len(args) > 11 else "2/3"
    run_steady_state(label, L, N, D22, Dt, pbar, Tb, Tm, dt, dtf, seed=seed, dealias=dealias)
