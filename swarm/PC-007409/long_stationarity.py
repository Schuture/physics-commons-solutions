"""Long-time, multi-seed stationarity and PBE analysis for 2D BM NRCH traveling droplets.

Matches measure_ss.py numerics and initialization bit-for-bit over [0, 45000], then continues
recording full timestamped droplet populations, tracks, mergers, breakups, and dissolutions
through T_end (e.g. 135,000) so arbitrary time windows [t_start, t_end] can be analyzed
for stationarity (split-half KS/W1, rolling-window drift, inter-seed KS/W1) and PBE fits.
"""
import os
import sys
import time
import json
import numpy as np
from scipy.stats import ks_2samp, wasserstein_distance, gamma as gamma_dist
from scipy.special import digamma
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from nrch2d import NRCH2D
from droplets import segment_periodic, match_frames
from sharp_interface import circle_peclet, GAMMA
from pbe_solver import build_frag_matrix
from pbe_master import FastSmoluchowskiPBE, poisson_fit_B, poisson_fit_D, fit_v_obs, ks_disc


D_EDGES = np.array([0.0, 10.0, 16.0, 22.0, 28.0, 36.0, 46.0, 60.0, 200.0])
A_EDGES = D_EDGES ** 2


def run_long_trajectory(label, L, N, D22, D_tilde, phi_bar, T_burn=15000.0, T_meas=120000.0,
                        dt=0.4, dt_frame=40.0, seed=0, thresh=0.0, min_area=4.0,
                        dealias="2/3", out_dir="long_runs", report_every=15000.0):
    os.makedirs(out_dir, exist_ok=True)
    dx = L / N
    sol = NRCH2D(N, N, L, L, D22=D22, D_tilde=D_tilde, dt=dt, dealias=dealias)

    rng = np.random.default_rng(seed)
    phi = phi_bar + 0.1 * rng.uniform(-1.0, 1.0, (N, N))
    psi = 0.1 * rng.uniform(-1.0, 1.0, (N, N))
    phi -= (phi.mean() - phi_bar)
    psi -= psi.mean()

    t0 = time.perf_counter()
    # Exact measure_ss.py burn-in chunking for bit-for-bit reproducibility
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
            burn_log.append([float((ib + 1) * steps_b * dt), len(pr),
                             float(np.mean([p["d"] for p in pr])) if pr else 0.0])

    n_frames = int(round(T_meas / dt_frame))
    spf = int(round(dt_frame / dt))
    eff_dtf = spf * dt
    nbins = len(D_EDGES) - 1

    ts = np.empty(n_frames, dtype=np.float64)
    Ns = np.empty(n_frames, dtype=np.int32)
    d_means = np.empty(n_frames, dtype=np.float64)
    d_stds = np.empty(n_frames, dtype=np.float64)
    f_areas = np.empty(n_frames, dtype=np.float64)
    pols = np.full(n_frames, np.nan, dtype=np.float64)
    frame_bin_cnt = np.zeros((n_frames, nbins), dtype=np.int16)
    n_complex_frame = np.zeros(n_frames, dtype=np.int16)

    all_A, all_d, all_t = [], [], []
    kept_A, kept_sp, kept_dAdt, kept_t = [], [], [], []
    split_par_A, split_t, split_mult = [], [], []
    split_z, split_z_t = [], []
    merge_pairs, merge_t = [], []
    merge_mult, merge_all_t = [], []
    nuc_A, nuc_t, dis_A, dis_t = [], [], [], []

    lab_p, props_p = segment_periodic(phi, dx, dx, thresh=thresh, min_area=min_area)
    t_now = T_burn
    next_report = T_burn + report_every
    block_start_idx = 0

    for fi in range(n_frames):
        As_p = np.array([p["area"] for p in props_p], dtype=np.float64)
        if len(As_p) > 0:
            bidx = np.clip(np.digitize(As_p, A_EDGES) - 1, 0, nbins - 1)
            frame_bin_cnt[fi] = np.bincount(bidx, minlength=nbins)

        phi, psi = sol.run(phi, psi, spf)
        t_now += eff_dtf
        if not np.all(np.isfinite(phi)):
            return {"ok": False, "label": label, "reason": f"non-finite at t={t_now}"}
        lab, props = segment_periodic(phi, dx, dx, thresh=thresh, min_area=min_area)

        cur_A = np.array([p["area"] for p in props], dtype=np.float64)
        cur_d = np.sqrt(cur_A)
        ts[fi] = t_now
        Ns[fi] = len(props)
        d_means[fi] = float(cur_d.mean()) if len(cur_d) else 0.0
        d_stds[fi] = float(cur_d.std()) if len(cur_d) else 0.0
        f_areas[fi] = float(cur_A.sum() / (L * L))
        for p in props:
            all_A.append(p["area"])
            all_d.append(p["d"])
            all_t.append(t_now)

        ev = match_frames(lab_p, props_p, lab, props, L, L, eff_dtf)
        n_complex_frame[fi] = ev["complex"]
        frame_uvs = []
        for p1, p2, vx, vy, sp, dAdt in ev["kept"]:
            kept_A.append(0.5 * (p1["area"] + p2["area"]))
            kept_sp.append(sp)
            kept_dAdt.append(dAdt)
            kept_t.append(t_now)
            if sp > 1e-5:
                frame_uvs.append((vx / sp, vy / sp))
        if len(frame_uvs) >= 2:
            uv = np.array(frame_uvs)
            pols[fi] = float(np.hypot(uv[:, 0].mean(), uv[:, 1].mean()))

        for par, dtrs in ev["splits"]:
            split_par_A.append(par["area"])
            split_t.append(t_now)
            split_mult.append(len(dtrs))
            tot_d = sum(q["area"] for q in dtrs)
            if tot_d > 0:
                for q in dtrs:
                    split_z.append(q["area"] / tot_d)
                    split_z_t.append(t_now)

        for pars, ch in ev["merges"]:
            merge_mult.append(len(pars))
            merge_all_t.append(t_now)
            if len(pars) == 2:
                a1, a2 = sorted([pars[0]["area"], pars[1]["area"]])
                merge_pairs.append((a1, a2, ch["area"]))
                merge_t.append(t_now)

        for p in ev["nucleated"]:
            nuc_A.append(p["area"])
            nuc_t.append(t_now)
        for p in ev["dissolved"]:
            dis_A.append(p["area"])
            dis_t.append(t_now)

        lab_p, props_p = lab, props

        if t_now >= next_report - 1e-9 or fi == n_frames - 1:
            t_lo = T_burn if block_start_idx == 0 else ts[block_start_idx - 1]
            # Extract block stats
            m_b = (np.array(all_t) > t_lo) & (np.array(all_t) <= t_now)
            db = np.array(all_d)[m_b]
            mu_b = float(db.mean()) if len(db) else 0.0
            sd_b = float(db.std()) if len(db) else 0.0
            al_b = (mu_b / sd_b) ** 2 if sd_b > 0 else 0.0
            nm_b = float(Ns[block_start_idx:fi + 1].mean())
            pp_b = float(np.nanmean(pols[block_start_idx:fi + 1]))
            nmb = int(np.sum((np.array(merge_t) > t_lo) & (np.array(merge_t) <= t_now))) if merge_t else 0
            nsb = int(np.sum((np.array(split_t) > t_lo) & (np.array(split_t) <= t_now))) if split_t else 0
            print(f"[{label}] t=({t_lo:6.0f},{t_now:6.0f}] N={nm_b:5.2f} <d>={mu_b:5.2f}±{sd_b:5.2f} "
                  f"a={al_b:5.2f} P={pp_b:.3f} M={nmb:3d} S={nsb:3d} ({time.perf_counter()-t0:.1f}s)",
                  flush=True)
            block_start_idx = fi + 1
            next_report += report_every

    el = time.perf_counter() - t0
    npz_path = os.path.join(out_dir, f"{label}.npz")
    np.savez_compressed(
        npz_path,
        phi_final=phi.astype(np.float32),
        psi_final=psi.astype(np.float32),
        ts=ts, Ns=Ns, d_means=d_means, d_stds=d_stds, f_areas=f_areas, pols=pols,
        frame_bin_cnt=frame_bin_cnt, n_complex_frame=n_complex_frame,
        all_A=np.array(all_A, dtype=np.float64),
        all_d=np.array(all_d, dtype=np.float64),
        all_t=np.array(all_t, dtype=np.float64),
        kept_A=np.array(kept_A, dtype=np.float64),
        kept_sp=np.array(kept_sp, dtype=np.float64),
        kept_dAdt=np.array(kept_dAdt, dtype=np.float64),
        kept_t=np.array(kept_t, dtype=np.float64),
        split_par_A=np.array(split_par_A, dtype=np.float64),
        split_t=np.array(split_t, dtype=np.float64),
        split_mult=np.array(split_mult, dtype=np.int16),
        split_z=np.array(split_z, dtype=np.float64),
        split_z_t=np.array(split_z_t, dtype=np.float64),
        merge_pairs=np.array(merge_pairs, dtype=np.float64) if merge_pairs else np.zeros((0, 3)),
        merge_t=np.array(merge_t, dtype=np.float64),
        merge_mult=np.array(merge_mult, dtype=np.int16),
        merge_all_t=np.array(merge_all_t, dtype=np.float64),
        nuc_A=np.array(nuc_A, dtype=np.float64),
        nuc_t=np.array(nuc_t, dtype=np.float64),
        dis_A=np.array(dis_A, dtype=np.float64),
        dis_t=np.array(dis_t, dtype=np.float64),
        d_edges=D_EDGES,
    )
    meta = {
        "ok": True, "label": label, "seed": seed,
        "L": L, "N_grid": N, "dx": dx, "dt": dt, "dt_frame": eff_dtf,
        "dealias": dealias, "thresh": thresh, "min_area": min_area,
        "D22": D22, "D_tilde": D_tilde, "theta": -(D_tilde / D22) ** 2,
        "phi_bar": phi_bar, "T_burn": T_burn, "T_meas": n_frames * eff_dtf,
        "T_end": T_burn + n_frames * eff_dtf,
        "elapsed_s": el, "burn_log": burn_log,
    }
    json.dump(meta, open(os.path.join(out_dir, f"{label}.json"), "w"), indent=2)
    print(f"[{label}] DONE total {el:.1f}s -> {npz_path}", flush=True)
    return meta


def extract_window_arrays(npz_paths, t_start, t_end):
    """Pool one or more trajectory npz files over (t_start, t_end]."""
    all_A_l, all_d_l, kept_A_l, kept_sp_l = [], [], [], []
    split_par_A_l, split_z_l, dis_A_l, nuc_A_l = [], [], [], []
    merge_pairs_l = []
    Ns_l, f_l, pols_l = [], [], []
    nbins = len(D_EDGES) - 1
    pair_frame_sum = np.zeros((nbins, nbins), dtype=np.float64)
    merge_bin_cnt = np.zeros((nbins, nbins), dtype=np.float64)
    n_frames_tot = 0
    dt_f = None
    L = D22 = Dt = phi_bar = None
    per_run = []

    for p in npz_paths:
        d = np.load(p)
        meta = json.load(open(p.replace(".npz", ".json")))
        dt_f = meta["dt_frame"]
        L, D22, Dt, phi_bar = meta["L"], meta["D22"], meta["D_tilde"], meta["phi_bar"]

        ts = d["ts"]
        mf = (ts > t_start) & (ts <= t_end)
        nf = int(np.sum(mf))
        n_frames_tot += nf

        Ns_r = d["Ns"][mf]
        f_r = d["f_areas"][mf]
        pol_r = d["pols"][mf]
        Ns_l.append(Ns_r); f_l.append(f_r); pols_l.append(pol_r)

        # Pair frame sum from frame_bin_cnt
        fbc = d["frame_bin_cnt"][mf].astype(np.float64)
        pfs_r = fbc.T @ fbc
        # Diagonal correction: cnt*(cnt-1)/2 instead of cnt*cnt
        np.fill_diagonal(pfs_r, 0.5 * np.sum(fbc * (fbc - 1.0), axis=0))
        pair_frame_sum += pfs_r

        ma = (d["all_t"] > t_start) & (d["all_t"] <= t_end)
        a_r, ad_r, at_r = d["all_A"][ma], d["all_d"][ma], d["all_t"][ma]
        all_A_l.append(a_r); all_d_l.append(ad_r)

        mk = (d["kept_t"] > t_start) & (d["kept_t"] <= t_end)
        kept_A_l.append(d["kept_A"][mk]); kept_sp_l.append(d["kept_sp"][mk])

        ms = (d["split_t"] > t_start) & (d["split_t"] <= t_end)
        sp_r = d["split_par_A"][ms]
        split_par_A_l.append(sp_r)
        msz = (d["split_z_t"] > t_start) & (d["split_z_t"] <= t_end)
        split_z_l.append(d["split_z"][msz])

        mm = (d["merge_t"] > t_start) & (d["merge_t"] <= t_end)
        mp_r = d["merge_pairs"][mm] if len(d["merge_pairs"]) else np.zeros((0, 3))
        merge_pairs_l.append(mp_r)
        for a1, a2, _ in mp_r:
            i1 = int(np.clip(np.digitize(a1, A_EDGES) - 1, 0, nbins - 1))
            i2 = int(np.clip(np.digitize(a2, A_EDGES) - 1, 0, nbins - 1))
            merge_bin_cnt[i1, i2] += 1.0
            if i1 != i2:
                merge_bin_cnt[i2, i1] += 1.0

        md = (d["dis_t"] > t_start) & (d["dis_t"] <= t_end)
        dis_A_l.append(d["dis_A"][md])
        mn = (d["nuc_t"] > t_start) & (d["nuc_t"] <= t_end)
        nuc_A_l.append(d["nuc_A"][mn])

        # Split-half metrics for this single run
        t_mid = 0.5 * (t_start + t_end)
        d1 = ad_r[at_r <= t_mid]
        d2 = ad_r[at_r > t_mid]
        ks_h = float(ks_2samp(d1, d2).statistic) if len(d1) > 10 and len(d2) > 10 else np.nan
        w1_h = float(wasserstein_distance(d1, d2)) if len(d1) > 10 and len(d2) > 10 else np.nan
        mu_r = float(ad_r.mean())
        sd_r = float(ad_r.std())
        per_run.append({
            "label": meta["label"], "seed": meta["seed"],
            "T_window": [t_start, t_end], "T_meas": nf * dt_f,
            "N_mean": float(Ns_r.mean()), "N_std": float(Ns_r.std()),
            "f_area": float(f_r.mean()),
            "d_mean": mu_r, "d_std": sd_r,
            "gamma_alpha": (mu_r / sd_r) ** 2 if sd_r > 0 else 0.0,
            "P_pol": float(np.nanmean(pol_r)),
            "n_merges_bin": int(len(mp_r)), "n_splits": int(len(sp_r)),
            "R_merge_bin": float(len(mp_r) / (nf * dt_f)),
            "R_split": float(len(sp_r) / (nf * dt_f)),
            "ks_half": ks_h, "w1_half": w1_h,
            "d_first_half": float(d1.mean()) if len(d1) else np.nan,
            "d_second_half": float(d2.mean()) if len(d2) else np.nan,
            "N_first_half": float(Ns_r[ts[mf] <= t_mid].mean()),
            "N_second_half": float(Ns_r[ts[mf] > t_mid].mean()),
            "all_d": ad_r,
        })

    return {
        "L": L, "D22": D22, "D_tilde": Dt, "phi_bar": phi_bar, "dt_frame": dt_f,
        "T_window": [t_start, t_end], "T_meas_tot": n_frames_tot * dt_f,
        "n_runs": len(npz_paths),
        "all_A": np.concatenate(all_A_l), "all_d": np.concatenate(all_d_l),
        "kept_A": np.concatenate(kept_A_l), "kept_sp": np.concatenate(kept_sp_l),
        "split_par_A": np.concatenate(split_par_A_l), "split_z": np.concatenate(split_z_l),
        "merge_pairs": np.vstack(merge_pairs_l) if merge_pairs_l else np.zeros((0, 3)),
        "dis_A": np.concatenate(dis_A_l), "nuc_A": np.concatenate(nuc_A_l),
        "Ns": np.concatenate(Ns_l), "f_areas": np.concatenate(f_l), "pols": np.concatenate(pols_l),
        "pair_frame_sum": pair_frame_sum, "merge_bin_cnt": merge_bin_cnt,
        "per_run": per_run,
    }


def fit_pbe_on_window(data):
    """Run the exact pbe_master.py unbinned MLEs and PBE models on pooled/single window data."""
    L, D22, Dt, dt_f = data["L"], data["D22"], data["D_tilde"], data["dt_frame"]
    f_area = float(np.mean(data["f_areas"]))
    P_pol = float(np.nanmean(data["pols"]))
    th = -(Dt / D22) ** 2
    pe = circle_peclet(th)
    all_A, all_d = data["all_A"], data["all_d"]
    kept_A, kept_sp = data["kept_A"], data["kept_sp"]
    split_par_A, split_z = data["split_par_A"], data["split_z"]
    dis_A = data["dis_A"]
    pair_frame_sum, merge_bin_cnt = data["pair_frame_sum"], data["merge_bin_cnt"]

    B_fits = poisson_fit_B(all_A, split_par_A, dt_f)
    b0_p, p_p, ll_p = B_fits["pow"]
    b0_t, Ac_t, p_t, ll_t = B_fits["thr"]
    d0_dis, Ad_dis = poisson_fit_D(all_A, dis_A, dt_f)
    cv_obs, av_obs = fit_v_obs(kept_A, kept_sp)
    cv_si = D22 * np.sqrt(np.pi) * pe

    zz = np.clip(split_z, 1e-4, 1.0 - 1e-4)
    zm = float(np.mean(np.log(zz * (1.0 - zz))))
    beta_a = float(brentq(lambda a: 2.0 * (digamma(a) - digamma(2.0 * a)) - zm, 0.2, 20.0)) if len(zz) >= 10 else 1.0

    dc = 0.5 * (D_EDGES[:-1] + D_EDGES[1:])
    dc[-1] = min(dc[-1], float(all_d.max()))
    sp_est = float(np.sqrt(max(0.05, 1.0 - P_pol ** 2)))

    def mk_G(cv, av):
        v = cv / (np.maximum(dc, 5.0) ** av)
        vr = np.sqrt((v[:, None] - v[None, :]) ** 2 + (sp_est ** 2) * (v[:, None] ** 2 + v[None, :] ** 2))
        return (2.0 / np.sqrt(np.pi)) * (dc[:, None] + dc[None, :]) * vr

    G_const = np.ones((len(dc), len(dc)))
    G_si = mk_G(cv_si, 1.0)
    G_obs = mk_G(cv_obs, av_obs)

    def mle_c(Gm):
        num = float(np.sum(np.triu(merge_bin_cnt)))
        den = float(np.sum(np.triu(pair_frame_sum * dt_f * Gm / (L * L))))
        return num / den if den > 0 else 0.0

    c_const = mle_c(G_const)
    eta_si = mle_c(G_si)
    eta_obs = mle_c(G_obs)

    d_max_g = max(120.0, 1.8 * float(all_d.max()))
    A_grid = np.geomspace(4.0, d_max_g ** 2, 120)
    d_g = np.sqrt(A_grid)
    F_unif = build_frag_matrix(A_grid, shape="uniform", min_A_split=8.0)
    F_beta = build_frag_matrix(A_grid, shape="beta", beta_a=beta_a, beta_b=beta_a, min_A_split=8.0)

    def mk_K_grid(eta, cv, av):
        v = cv / (d_g ** av)
        vr = np.sqrt((v[:, None] - v[None, :]) ** 2 + (sp_est ** 2) * (v[:, None] ** 2 + v[None, :] ** 2))
        return eta * (2.0 / np.sqrt(np.pi)) * (d_g[:, None] + d_g[None, :]) * vr

    K_const_g = c_const * np.ones((len(A_grid), len(A_grid)))
    K_si_g = mk_K_grid(eta_si, cv_si, 1.0)
    K_obs_g = mk_K_grid(eta_obs, cv_obs, av_obs)
    B_pow_g = b0_p * (A_grid ** p_p)
    B_thr_g = b0_t * (np.maximum(0.0, A_grid - Ac_t) ** p_t)
    D_g = d0_dis * np.exp(-A_grid / Ad_dis)
    b1_lin = float(len(split_par_A) / (dt_f * np.sum(all_A)))

    models = {
        "analytic_Rayleigh": FastSmoluchowskiPBE(A_grid, K_const_g, b1_lin * A_grid, F_unif, f_area),
        "constK_powB_betaF": FastSmoluchowskiPBE(A_grid, K_const_g, B_pow_g, F_beta, f_area),
        "constK_powB_disG":  FastSmoluchowskiPBE(A_grid, K_const_g, B_pow_g, F_beta, f_area, D_g, d_g),
        "ballSI_powB_betaF": FastSmoluchowskiPBE(A_grid, K_si_g, B_pow_g, F_beta, f_area),
        "ballSI_powB_disG":  FastSmoluchowskiPBE(A_grid, K_si_g, B_pow_g, F_beta, f_area, D_g, d_g),
        "ballObs_thrB_disG": FastSmoluchowskiPBE(A_grid, K_obs_g, B_thr_g, F_beta, f_area, D_g, d_g),
    }

    mu_d = float(all_d.mean())
    sd_d = float(all_d.std())
    ga_a, _, ga_b = gamma_dist.fit(all_d, floc=0.0)

    # Inter-seed pairwise KS & W1 and per-seed vs pooled KS & W1
    runs = data["per_run"]
    pair_ks, pair_w1 = [], []
    for i in range(len(runs)):
        for j in range(i + 1, len(runs)):
            pair_ks.append(float(ks_2samp(runs[i]["all_d"], runs[j]["all_d"]).statistic))
            pair_w1.append(float(wasserstein_distance(runs[i]["all_d"], runs[j]["all_d"])))

    out = {
        "D22": D22, "D_tilde": Dt, "theta": th, "phi_bar": data["phi_bar"], "L": L,
        "T_window": data["T_window"], "n_runs": data["n_runs"],
        "N_mean": float(np.mean(data["Ns"])), "f_area": f_area,
        "d_mean": mu_d, "d_std": sd_d, "gamma_alpha": (mu_d / sd_d) ** 2,
        "gamma_mle": [float(ga_a), float(ga_b)],
        "P_pol": P_pol, "v_mean": float(np.mean(kept_sp)),
        "n_merges_bin": int(len(data["merge_pairs"])), "n_splits": int(len(split_par_A)),
        "cv_si": cv_si, "cv_obs": cv_obs, "av_obs": av_obs,
        "c_const": c_const, "eta_si": eta_si, "eta_obs": eta_obs,
        "B_pow": [b0_p, p_p, ll_p], "B_thr": [b0_t, Ac_t, p_t, ll_t],
        "D_dis": [d0_dis, Ad_dis], "beta_a": beta_a,
        "inter_seed_ks": pair_ks, "inter_seed_w1": pair_w1,
        "per_run_summary": [{k: v for k, v in r.items() if k != "all_d"} for r in runs],
        "d_grid": d_g.tolist(), "models": {},
    }

    for name, pbe in models.items():
        n_ss, info = pbe.solve_steady(dt=2.0, max_steps=25000, tol=1e-9)
        Nt = float(np.sum(n_ss))
        w = n_ss / max(1e-30, Nt)
        mu = float(np.sum(d_g * w))
        sd = float(np.sqrt(np.sum(((d_g - mu) ** 2) * w)))
        w1 = float(wasserstein_distance(all_d, d_g, v_weights=w))
        ks = ks_disc(all_d, d_g, w)
        # Also evaluate this pooled-rate PBE against each individual seed!
        w1_seeds = [float(wasserstein_distance(r["all_d"], d_g, v_weights=w)) for r in runs]
        ks_seeds = [ks_disc(r["all_d"], d_g, w) for r in runs]
        out["models"][name] = {
            "N": Nt * L * L, "d_mean": mu, "d_std": sd, "alpha": (mu / sd) ** 2 if sd > 0 else 0.0,
            "W1": w1, "KS": ks, "W1_per_seed": w1_seeds, "KS_per_seed": ks_seeds,
            "mass_err": info["mass_err"], "w": w.tolist(),
        }
    return out


if __name__ == "__main__":
    # CLI: run <label> <D_tilde> <seed> [T_meas=120000] [out_dir=long_runs]
    cmd = sys.argv[1]
    if cmd == "run":
        label = sys.argv[2]
        Dt = float(sys.argv[3])
        seed = int(sys.argv[4])
        T_meas = float(sys.argv[5]) if len(sys.argv) > 5 else 120000.0
        out_dir = sys.argv[6] if len(sys.argv) > 6 else "long_runs"
        run_long_trajectory(label, 288.0, 192, 0.10, Dt, -0.50,
                            T_burn=15000.0, T_meas=T_meas, dt=0.4, dt_frame=40.0,
                            seed=seed, out_dir=out_dir)
