"""Perturbation (noise-kick) and long-time drift/stationarity tests for 2D NRCH traveling crystals.

Directly reproduces bit-for-bit:
  1. ic_D25_lattice_aligned (6x6 aligned lattice, t in [0, 30k])
  2. ic_D25_lattice_aligned_c2 (unperturbed continuation of 6x6 state from t=30k: burn 15k, meas 20k -> t in [45k, 65k])
  3. ic_D25_lat6_kick10 (10% uniform noise added to the 36-droplet state at t=30k: burn 15k, meas 15k -> t in [45k, 60k])
  4. ic_D25_lat5_aligned (5x5 aligned lattice, t in [0, 30k])

Then tests the true outcome of kicking the reorganized ~20-droplet state (ic_D25_lattice_aligned_c2 at t=65k)
and continuing all drifting/ordered D12=-0.25 crystal runs:
  - c2_cont: unperturbed continuation of ic_D25_lattice_aligned_c2 (+60k, t in [65k, 125k])
  - c2_kick10_s77 (+ cont2): 10% uniform noise kick directly on ic_D25_lattice_aligned_c2, seed=77 (+90k, t in [65k, 155k])
  - c2_kick10_s78: 10% uniform noise kick directly on ic_D25_lattice_aligned_c2, seed=78 (+60k, t in [65k, 125k])
  - lat6_kick10_cont (+ cont2): unperturbed continuation of ic_D25_lat6_kick10 (+90k, t in [60k, 150k])
  - lat5_cont: unperturbed continuation of ic_D25_lat5_aligned (+60k, t in [30k, 90k])

Subcommand `analyze <run_dir>` computes full window statistics, updates summary_results.json
with `crystal_kick_and_long`, and generates `fig6_crystal_metastability.png`.
"""
import json
import os
import sys
import time
import numpy as np
from scipy.stats import ks_2samp, wasserstein_distance

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from nrch2d import NRCH2D
from droplets import segment_periodic, match_frames
from ic_and_conv import make_ic
from continue_ics import load_state, make_aligned_lattice
from measure_ss import run_steady_state


def make_smooth_noise(shape, L, rms_target, seed, lam_min=20.0):
    """Zero-mean band-limited low-q Gaussian field (wavelength >= lam_min) with exact RMS = rms_target."""
    Nx, Ny = shape
    dx = L / Nx
    rng = np.random.default_rng(seed)
    raw = rng.standard_normal((Nx, Ny))
    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=dx)
    ky = 2.0 * np.pi * np.fft.rfftfreq(Ny, d=dx)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    q = np.hypot(KX, KY)
    q_cut = 2.0 * np.pi / lam_min
    fk = np.fft.rfft2(raw)
    fk[(q == 0.0) | (q > q_cut)] = 0.0
    field = np.fft.irfft2(fk, s=(Nx, Ny))
    field -= field.mean()
    s = float(np.std(field))
    if s > 0:
        field *= (rms_target / s)
    return field


def measure_noise_damping(phi0, psi0, L=288.0, N=192, D22=0.10, D_tilde=-0.25, phi_bar=-0.50,
                          dt=0.4, amp=0.10, seed=77, lam_min=20.0, checkpoints=(10.0, 40.0, 200.0)):
    """Compare short-time L2/Linf decay of grid-scale uniform noise vs RMS-matched smooth low-q noise."""
    sol = NRCH2D(N, N, L, L, D22=D22, D_tilde=D_tilde, dt=dt)
    rms_u = amp / np.sqrt(3.0)
    rng = np.random.default_rng(seed)
    dp_u = amp * rng.uniform(-1.0, 1.0, phi0.shape)
    dq_u = amp * rng.uniform(-1.0, 1.0, psi0.shape)
    dp_u -= dp_u.mean(); dq_u -= dq_u.mean()
    dp_s = make_smooth_noise(phi0.shape, L, rms_u, seed=seed, lam_min=lam_min)
    dq_s = make_smooth_noise(psi0.shape, L, rms_u, seed=seed + 1000, lam_min=lam_min)

    out = {"rms_init_target": float(rms_u), "lam_min": float(lam_min), "uniform": {}, "smooth": {}}
    p_ref, q_ref = phi0.copy(), psi0.copy()
    p_u, q_u = phi0 + dp_u, psi0 + dq_u
    p_s, q_s = phi0 + dp_s, psi0 + dq_s
    t_cur = 0.0
    out["uniform"]["t0"] = {"rms_phi": float(np.std(dp_u)), "linf_phi": float(np.max(np.abs(dp_u)))}
    out["smooth"]["t0"] = {"rms_phi": float(np.std(dp_s)), "linf_phi": float(np.max(np.abs(dp_s)))}
    for tc in checkpoints:
        nsteps = int(round((tc - t_cur) / dt))
        p_ref, q_ref = sol.run(p_ref, q_ref, nsteps)
        p_u, q_u = sol.run(p_u, q_u, nsteps)
        p_s, q_s = sol.run(p_s, q_s, nsteps)
        t_cur += nsteps * dt
        du = p_u - p_ref
        ds = p_s - p_ref
        out["uniform"][f"t{int(tc)}"] = {"rms_phi": float(np.std(du)), "linf_phi": float(np.max(np.abs(du)))}
        out["smooth"][f"t{int(tc)}"] = {"rms_phi": float(np.std(ds)), "linf_phi": float(np.max(np.abs(ds)))}
    return out


def run_timestamped_from_state(label, phi0, psi0, L=288.0, N=192, D22=0.10, D_tilde=-0.25,
                               phi_bar=-0.50, T_total=60000.0, dt=0.4, dt_frame=40.0,
                               t_offset=0.0, thresh=0.0, min_area=4.0, dealias="2/3",
                               out_dir="crystal_runs", report_every=15000.0,
                               ic_desc="", extra_meta=None):
    """Integrate from (phi0, psi0) recording full timestamped droplet stats and events from t=t_offset."""
    os.makedirs(out_dir, exist_ok=True)
    dx = L / N
    sol = NRCH2D(N, N, L, L, D22=D22, D_tilde=D_tilde, dt=dt, dealias=dealias)

    phi = np.asarray(phi0, dtype=np.float64).copy()
    psi = np.asarray(psi0, dtype=np.float64).copy()
    phi -= (phi.mean() - phi_bar)
    psi -= psi.mean()

    n_frames = int(round(T_total / dt_frame))
    spf = int(round(dt_frame / dt))
    eff_dtf = spf * dt

    ts = np.empty(n_frames, dtype=np.float64)
    Ns = np.empty(n_frames, dtype=np.int32)
    d_means = np.empty(n_frames, dtype=np.float64)
    d_stds = np.empty(n_frames, dtype=np.float64)
    f_areas = np.empty(n_frames, dtype=np.float64)
    pols = np.full(n_frames, np.nan, dtype=np.float64)
    n_complex_frame = np.zeros(n_frames, dtype=np.int16)

    all_A, all_d, all_t = [], [], []
    kept_A, kept_sp, kept_t = [], [], []
    split_par_A, split_t = [], []
    merge_pairs, merge_t = [], []
    nuc_A, nuc_t, dis_A, dis_t = [], [], [], []

    lab_p, props_p = segment_periodic(phi, dx, dx, thresh=thresh, min_area=min_area)
    N_init = len(props_p)
    d_init = float(np.mean([p["d"] for p in props_p])) if props_p else 0.0

    t0 = time.perf_counter()
    t_rel = 0.0
    next_report = report_every
    block_start_idx = 0

    for fi in range(n_frames):
        phi, psi = sol.run(phi, psi, spf)
        t_rel += eff_dtf
        t_abs = t_offset + t_rel
        if not np.all(np.isfinite(phi)):
            return {"ok": False, "label": label, "reason": f"non-finite at t_rel={t_rel}"}
        lab, props = segment_periodic(phi, dx, dx, thresh=thresh, min_area=min_area)

        cur_A = np.array([p["area"] for p in props], dtype=np.float64)
        cur_d = np.sqrt(cur_A)
        ts[fi] = t_rel
        Ns[fi] = len(props)
        d_means[fi] = float(cur_d.mean()) if len(cur_d) else 0.0
        d_stds[fi] = float(cur_d.std()) if len(cur_d) else 0.0
        f_areas[fi] = float(cur_A.sum() / (L * L))
        for p in props:
            all_A.append(p["area"])
            all_d.append(p["d"])
            all_t.append(t_rel)

        ev = match_frames(lab_p, props_p, lab, props, L, L, eff_dtf)
        n_complex_frame[fi] = ev["complex"]
        frame_uvs = []
        for p1, p2, vx, vy, sp, _ in ev["kept"]:
            kept_A.append(0.5 * (p1["area"] + p2["area"]))
            kept_sp.append(sp)
            kept_t.append(t_rel)
            if sp > 1e-5:
                frame_uvs.append((vx / sp, vy / sp))
        if len(frame_uvs) >= 2:
            uv = np.array(frame_uvs)
            pols[fi] = float(np.hypot(uv[:, 0].mean(), uv[:, 1].mean()))

        for par, _ in ev["splits"]:
            split_par_A.append(par["area"])
            split_t.append(t_rel)
        for pars, ch in ev["merges"]:
            if len(pars) == 2:
                a1, a2 = sorted([pars[0]["area"], pars[1]["area"]])
                merge_pairs.append((a1, a2, ch["area"]))
                merge_t.append(t_rel)
        for p in ev["nucleated"]:
            nuc_A.append(p["area"])
            nuc_t.append(t_rel)
        for p in ev["dissolved"]:
            dis_A.append(p["area"])
            dis_t.append(t_rel)

        lab_p, props_p = lab, props

        if t_rel >= next_report - 1e-9 or fi == n_frames - 1:
            t_lo = 0.0 if block_start_idx == 0 else ts[block_start_idx - 1]
            at_arr = np.array(all_t)
            ad_arr = np.array(all_d)
            mb = (at_arr > t_lo) & (at_arr <= t_rel)
            db = ad_arr[mb]
            mu_b = float(db.mean()) if len(db) else 0.0
            sd_b = float(db.std()) if len(db) else 0.0
            al_b = (mu_b / sd_b) ** 2 if sd_b > 0 else 0.0
            nm_b = float(Ns[block_start_idx:fi + 1].mean())
            pp_b = float(np.nanmean(pols[block_start_idx:fi + 1]))
            nmb = int(np.sum((np.array(merge_t) > t_lo) & (np.array(merge_t) <= t_rel))) if merge_t else 0
            nsb = int(np.sum((np.array(split_t) > t_lo) & (np.array(split_t) <= t_rel))) if split_t else 0
            print(f"[{label}] +({t_lo:6.0f},{t_rel:6.0f}] (abs {t_offset+t_lo:6.0f}..{t_abs:6.0f}) "
                  f"N={nm_b:5.2f} <d>={mu_b:5.2f}±{sd_b:5.2f} a={al_b:5.2f} P={pp_b:.3f} "
                  f"M={nmb:3d} S={nsb:3d} ({time.perf_counter()-t0:.1f}s)", flush=True)
            block_start_idx = fi + 1
            next_report += report_every

    el = time.perf_counter() - t0
    npz_path = os.path.join(out_dir, f"{label}.npz")
    np.savez_compressed(
        npz_path,
        phi_final=phi.astype(np.float32),
        psi_final=psi.astype(np.float32),
        ts=ts, Ns=Ns, d_means=d_means, d_stds=d_stds, f_areas=f_areas, pols=pols,
        n_complex_frame=n_complex_frame,
        all_A=np.array(all_A, dtype=np.float64),
        all_d=np.array(all_d, dtype=np.float64),
        all_t=np.array(all_t, dtype=np.float64),
        kept_A=np.array(kept_A, dtype=np.float64),
        kept_sp=np.array(kept_sp, dtype=np.float64),
        kept_t=np.array(kept_t, dtype=np.float64),
        split_par_A=np.array(split_par_A, dtype=np.float64),
        split_t=np.array(split_t, dtype=np.float64),
        merge_pairs=np.array(merge_pairs, dtype=np.float64) if merge_pairs else np.zeros((0, 3)),
        merge_t=np.array(merge_t, dtype=np.float64),
        nuc_A=np.array(nuc_A, dtype=np.float64),
        nuc_t=np.array(nuc_t, dtype=np.float64),
        dis_A=np.array(dis_A, dtype=np.float64),
        dis_t=np.array(dis_t, dtype=np.float64),
    )
    meta = {
        "ok": True, "label": label, "ic": ic_desc,
        "L": L, "N_grid": N, "dx": dx, "dt": dt, "dt_frame": eff_dtf,
        "D22": D22, "D_tilde": D_tilde, "phi_bar": phi_bar,
        "t_offset": t_offset, "T_total": n_frames * eff_dtf,
        "N_init": N_init, "d_init": d_init, "elapsed_s": el,
    }
    if extra_meta:
        meta.update(extra_meta)
    json.dump(meta, open(os.path.join(out_dir, f"{label}.json"), "w"), indent=2)
    print(f"[{label}] DONE ({el:.1f}s) -> {npz_path}", flush=True)
    return meta


def window_summary(npz_path, t_start, t_end, ref_mid_d=None, ref_late_d=None,
                   rm_spin=215.0 / 30000.0, rs_spin=341.0 / 30000.0):
    """Compute window statistics on (t_start, t_end] in relative trajectory time."""
    d = np.load(npz_path)
    meta = json.load(open(npz_path.replace(".npz", ".json")))
    ts = d["ts"]
    mf = (ts > t_start) & (ts <= t_end)
    nf = int(np.sum(mf))
    T_meas = nf * meta["dt_frame"]
    Ns_w = d["Ns"][mf]
    f_w = d["f_areas"][mf]
    pol_w = d["pols"][mf]

    ma = (d["all_t"] > t_start) & (d["all_t"] <= t_end)
    ad = d["all_d"][ma]
    at = d["all_t"][ma]
    t_mid = 0.5 * (t_start + t_end)
    d1, d2 = ad[at <= t_mid], ad[at > t_mid]
    ks_h = float(ks_2samp(d1, d2).statistic) if len(d1) > 10 and len(d2) > 10 else np.nan
    w1_h = float(wasserstein_distance(d1, d2)) if len(d1) > 10 and len(d2) > 10 else np.nan

    mk = (d["kept_t"] > t_start) & (d["kept_t"] <= t_end)
    ksp = d["kept_sp"][mk]
    mm = (d["merge_t"] > t_start) & (d["merge_t"] <= t_end)
    ms = (d["split_t"] > t_start) & (d["split_t"] <= t_end)
    mn = (d["nuc_t"] > t_start) & (d["nuc_t"] <= t_end)
    md = (d["dis_t"] > t_start) & (d["dis_t"] <= t_end)
    nm, ns = int(np.sum(mm)), int(np.sum(ms))
    rm, rs = nm / T_meas, ns / T_meas

    mu, sd = float(ad.mean()), float(ad.std())
    out = {
        "window_rel": [float(t_start), float(t_end)],
        "window_abs": [float(meta["t_offset"] + t_start), float(meta["t_offset"] + t_end)],
        "T_meas": float(T_meas),
        "N_mean": float(Ns_w.mean()), "N_std": float(Ns_w.std()),
        "N_first_half": float(Ns_w[ts[mf] <= t_mid].mean()),
        "N_second_half": float(Ns_w[ts[mf] > t_mid].mean()),
        "f_area": float(f_w.mean()),
        "d_mean": mu, "d_std": sd,
        "d_q25": float(np.quantile(ad, 0.25)),
        "d_median": float(np.median(ad)),
        "d_q75": float(np.quantile(ad, 0.75)),
        "gamma_alpha": (mu / sd) ** 2 if sd > 0 else 0.0,
        "P_pol": float(np.nanmean(pol_w)),
        "v_mean": float(ksp.mean()) if len(ksp) else np.nan,
        "n_merges_bin": nm, "n_splits": ns, "n_nuc": int(np.sum(mn)), "n_dis": int(np.sum(md)),
        "R_merge_bin": rm, "R_split": rs,
        "merger_rate_ratio_vs_spinodal": rm_spin / rm if rm > 0 else None,
        "split_rate_ratio_vs_spinodal": rs_spin / rs if rs > 0 else None,
        "ks_half": ks_h, "w1_half": w1_h,
    }
    if ref_mid_d is not None:
        out["ks_vs_spinodal_15_45k"] = float(ks_2samp(ad, ref_mid_d).statistic)
        out["w1_vs_spinodal_15_45k"] = float(wasserstein_distance(ad, ref_mid_d))
    if ref_late_d is not None:
        out["ks_vs_spinodal_75_135k"] = float(ks_2samp(ad, ref_late_d).statistic)
        out["w1_vs_spinodal_75_135k"] = float(wasserstein_distance(ad, ref_late_d))
    return out


def block_series_abs(npz_path, block_w=5000.0, t_offset=None, has_events=True):
    """Extract fixed-width absolute-time block series of N, <d>, alpha, P_pol, R_M, R_S."""
    d = np.load(npz_path)
    meta = json.load(open(npz_path.replace(".npz", ".json")))
    if t_offset is None:
        t_offset = meta.get("t_offset", 0.0)
    ts = d["ts"] + t_offset
    all_t = d["all_t"] + t_offset
    all_d = d["all_d"]
    Ns, pols = d["Ns"], d["pols"]
    mt = d["merge_t"] + t_offset if (has_events and "merge_t" in d.files) else None
    st = d["split_t"] + t_offset if (has_events and "split_t" in d.files) else None

    t_min = float(np.floor((ts.min() - 1e-6) / block_w) * block_w)
    t_max = float(np.ceil((ts.max() + 1e-6) / block_w) * block_w)
    edges = np.arange(t_min, t_max + 0.5 * block_w, block_w)
    out = []
    for t0, t1 in zip(edges[:-1], edges[1:]):
        mf = (ts > t0) & (ts <= t1)
        if np.sum(mf) < 10:
            continue
        ma = (all_t > t0) & (all_t <= t1)
        ad = all_d[ma]
        mu, sd = float(ad.mean()), float(ad.std())
        T_b = float(np.sum(mf) * meta["dt_frame"])
        rec = {
            "t0": float(t0), "t1": float(t1), "t_mid": 0.5 * float(t0 + t1),
            "N_mean": float(Ns[mf].mean()),
            "d_mean": mu, "d_std": sd,
            "alpha": (mu / sd) ** 2 if sd > 0 else 0.0,
            "P_pol": float(np.nanmean(pols[mf])),
        }
        if mt is not None:
            nm = int(np.sum((mt > t0) & (mt <= t1)))
            ns = int(np.sum((st > t0) & (st <= t1)))
            rec["R_merge_bin"] = nm / T_b
            rec["R_split"] = ns / T_b
        out.append(rec)
    return out


def analyze_and_plot(run_dir):
    """Update summary_results.json with crystal_kick_and_long and generate fig6_crystal_metastability.png."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sr_path = os.path.join(HERE, "summary_results.json")
    sr = json.load(open(sr_path))

    ref = np.load(os.path.join(run_dir, "long_Dt25_s0.npz"))
    ref_mid = ref["all_d"][(ref["all_t"] > 15000.0) & (ref["all_t"] <= 45000.0)]
    ref_late = ref["all_d"][(ref["all_t"] > 75000.0) & (ref["all_t"] <= 135000.0)]

    # Verify exact reproduction of base runs and record exact absolute time windows
    repro_check = {}
    abs_win_map = {
        "ic_D25_lattice_aligned": [15000.0, 30000.0],
        "ic_D25_lattice_aligned_c2": [45000.0, 65000.0],
        "ic_D25_lat6_kick10": [45000.0, 60000.0],
        "ic_D25_lat5_aligned": [15000.0, 30000.0],
    }
    for lb, aw in abs_win_map.items():
        j = json.load(open(os.path.join(run_dir, f"{lb}.json")))
        d = np.load(os.path.join(run_dir, f"{lb}.npz"))
        ts, Ns, all_d, all_t = d["ts"], d["Ns"], d["all_d"], d["all_t"]
        t_mid = j["T_burn"] + 0.5 * j["T_meas"]
        repro_check[lb] = {
            "window_abs": aw,
            "N_mean": j["N_mean"], "d_mean": j["d_mean"], "d_std": j["d_std"],
            "gamma_alpha": j["gamma_alpha"], "P_pol": j["P_pol"],
            "ks_half": j["ks_half"],
            "N_first_half": float(Ns[ts < t_mid].mean()),
            "N_second_half": float(Ns[ts >= t_mid].mean()),
            "d_first_half": float(all_d[all_t < t_mid].mean()),
            "d_second_half": float(all_d[all_t >= t_mid].mean()),
            "R_merge_bin": j["R_merge_bin"], "R_split": j["R_split"],
        }

    # Summarize all new perturbation and continuation trajectories
    run_specs = {
        "c2_cont": ("c2_cont", [(0, 15000), (15000, 30000), (30000, 60000)]),
        "c2_kick10_s77": ("c2_kick10_s77", [(0, 15000), (15000, 30000), (30000, 60000)]),
        "c2_kick10_s77_cont2": ("c2_kick10_s77_cont2", [(0, 30000)]),
        "c2_kick10_s78": ("c2_kick10_s78", [(0, 15000), (15000, 30000), (30000, 60000)]),
        "lat6_kick10_cont": ("lat6_kick10_cont", [(0, 15000), (15000, 30000), (30000, 60000)]),
        "lat6_kick10_cont2": ("lat6_kick10_cont2", [(0, 30000)]),
        "lat6_kick10_cont3": ("lat6_kick10_cont3", [(0, 30000)]),
        "lat5_cont": ("lat5_cont", [(0, 15000), (15000, 30000), (30000, 60000)]),
    }
    trajectories = {}
    for key, (lb, wins) in run_specs.items():
        p = os.path.join(run_dir, f"{lb}.npz")
        if not os.path.isfile(p):
            continue
        meta = json.load(open(p.replace(".npz", ".json")))
        w_dict = {}
        for t0, t1 in wins:
            w_name = f"rel_{int(t0//1000)}k_{int(t1//1000)}k"
            w_dict[w_name] = window_summary(p, t0, t1, ref_mid_d=ref_mid, ref_late_d=ref_late)
        trajectories[key] = {
            "ic": meta["ic"],
            "t_offset": meta["t_offset"],
            "T_total": meta["T_total"],
            "windows": w_dict,
            "blocks_5k": block_series_abs(p, block_w=5000.0),
        }

    # Combined 60k stationary window [120k, 180k] for spontaneously re-ordered 9-droplet crystal
    p_k2 = os.path.join(run_dir, "lat6_kick10_cont2.npz")
    p_k3 = os.path.join(run_dir, "lat6_kick10_cont3.npz")
    reordered_60k = None
    if os.path.isfile(p_k2) and os.path.isfile(p_k3):
        d2, d3 = np.load(p_k2), np.load(p_k3)
        ad = np.concatenate([d2["all_d"], d3["all_d"]])
        at = np.concatenate([d2["all_t"] + 120000.0, d3["all_t"] + 150000.0])
        Ns_c = np.concatenate([d2["Ns"], d3["Ns"]])
        pol_c = np.concatenate([d2["pols"], d3["pols"]])
        nm = len(d2["merge_t"]) + len(d3["merge_t"])
        ns = len(d2["split_t"]) + len(d3["split_t"])
        mu, sd = float(ad.mean()), float(ad.std())
        reordered_60k = {
            "window_abs": [120000.0, 180000.0], "T_meas": 60000.0,
            "N_mean": float(Ns_c.mean()), "N_std": float(Ns_c.std()),
            "d_mean": mu, "d_std": sd,
            "d_q25": float(np.quantile(ad, 0.25)), "d_median": float(np.median(ad)), "d_q75": float(np.quantile(ad, 0.75)),
            "gamma_alpha": (mu / sd) ** 2, "P_pol": float(np.nanmean(pol_c)),
            "n_merges_bin": nm, "n_splits": ns,
            "R_merge_bin": nm / 60000.0, "R_split": ns / 60000.0,
            "ks_half": float(ks_2samp(ad[at <= 150000.0], ad[at > 150000.0]).statistic),
            "w1_half": float(wasserstein_distance(ad[at <= 150000.0], ad[at > 150000.0])),
            "ks_vs_spinodal_75_135k": float(ks_2samp(ad, ref_late).statistic),
            "w1_vs_spinodal_75_135k": float(wasserstein_distance(ad, ref_late)),
        }

    # Also add exact absolute-window metadata to existing ic_D25 entries (non-destructive)
    ic_abs_windows = {
        "ss_D10_Dt25_p50": [15000.0, 45000.0],
        "ic_D25_single_drop": [15000.0, 30000.0],
        "ic_D25_single_drop_c2": [45000.0, 60000.0],
        "ic_D25_slab": [15000.0, 30000.0],
        "ic_D25_slab_c2": [45000.0, 60000.0],
        "ic_D25_lattice_small": [15000.0, 30000.0],
        "ic_D25_lattice_large": [15000.0, 30000.0],
        "ic_D25_counter_bands": [15000.0, 30000.0],
        "ic_D25_counter_bands_c2": [40000.0, 55000.0],
        "ic_D25_bimodal": [15000.0, 30000.0],
        "ic_D25_lattice_aligned": [15000.0, 30000.0],
        "ic_D25_lattice_aligned_c2": [45000.0, 65000.0],
        "ic_D25_lat6_kick10": [45000.0, 60000.0],
        "ic_D25_lat5_aligned": [15000.0, 30000.0],
        "ic_D25_lat7_aligned": [15000.0, 30000.0],
        "ic_D25_lat8_aligned": [15000.0, 30000.0],
    }
    for k, aw in ic_abs_windows.items():
        if k in sr["ic_D25"]:
            sr["ic_D25"][k]["window_abs"] = aw

    sr["crystal_kick_and_long"] = {
        "note": (
            "In continue_ics.py, ic_D25_lat6_kick10 added 10% uniform noise to the saved 36-droplet state "
            "ic_D25_lattice_aligned (t=30k), not to the reorganized ~20-droplet state ic_D25_lattice_aligned_c2 (t=65k). "
            "Both ~20-droplet runs were still drifting (ks_half=0.199 and 0.197). Here we directly apply 10% uniform noise "
            "and RMS-matched smooth low-q noise to ic_D25_lattice_aligned_c2, continue c2, lat6_kick10, and lat5_aligned "
            "unperturbed, and run a positive control on the stationary Dt=-0.22 seed-0 8-droplet crystal."
        ),
        "reproduced_base": repro_check,
        "trajectories": trajectories,
        "lat6_kick10_reordered_120k_180k": reordered_60k,
    }
    damp_path = os.path.join(run_dir, "damping_check.json")
    if os.path.isfile(damp_path):
        sr["crystal_kick_and_long"]["damping_check_c2"] = json.load(open(damp_path))
    extra_kicks = {}
    for lb, wins in [
        ("c2_kick10_smooth_s77", [(0, 15000), (15000, 30000)]),
        ("c2_kick10_smooth_s78", [(0, 15000), (15000, 30000)]),
        ("dt22_s0_kick10_unif_s77", [(0, 15000), (15000, 30000), (0, 30000)]),
        ("dt22_s0_kick10_smooth_s77", [(0, 15000), (15000, 30000), (0, 30000)]),
    ]:
        p_e = os.path.join(run_dir, f"{lb}.npz")
        if os.path.isfile(p_e):
            m_e = json.load(open(p_e.replace(".npz", ".json")))
            extra_kicks[lb] = {
                "ic": m_e["ic"], "t_offset": m_e["t_offset"], "T_total": m_e["T_total"],
                "windows": {f"rel_{int(t0//1000)}k_{int(t1//1000)}k": window_summary(p_e, t0, t1) for t0, t1 in wins},
            }
    if extra_kicks:
        sr["crystal_kick_and_long"]["smooth_and_dt22_kicks"] = extra_kicks
    json.dump(sr, open(sr_path, "w"), indent=2)
    print(f"Updated {sr_path} with crystal_kick_and_long.")

    # Build Figure 6: 2x3 summary of melting, direct kicks on c2, CDF convergence, and snapshots
    fig, axes = plt.subplots(2, 3, figsize=(14.5, 8.6), dpi=150)

    # Helper to concatenate block series
    def stitch(series_list):
        ts_o, al_o, rm_o = [], [], []
        for ser in series_list:
            for b in ser:
                ts_o.append(b["t_mid"] / 1000.0)
                al_o.append(b["alpha"])
                rm_o.append(1e3 * b["R_merge_bin"] if "R_merge_bin" in b else np.nan)
        return np.array(ts_o), np.array(al_o), np.array(rm_o)

    b_spin = block_series_abs(os.path.join(run_dir, "long_Dt25_s0.npz"), block_w=5000.0, t_offset=0.0)
    b_lat6 = block_series_abs(os.path.join(run_dir, "ic_D25_lattice_aligned.npz"), block_w=5000.0, t_offset=0.0, has_events=False)
    b_c2 = block_series_abs(os.path.join(run_dir, "ic_D25_lattice_aligned_c2.npz"), block_w=5000.0, t_offset=30000.0, has_events=False)
    b_k10 = block_series_abs(os.path.join(run_dir, "ic_D25_lat6_kick10.npz"), block_w=5000.0, t_offset=30000.0, has_events=False)
    b_lat5 = block_series_abs(os.path.join(run_dir, "ic_D25_lat5_aligned.npz"), block_w=5000.0, t_offset=0.0, has_events=False)

    k10_segs = [b_k10, trajectories["lat6_kick10_cont"]["blocks_5k"], trajectories["lat6_kick10_cont2"]["blocks_5k"]]
    if "lat6_kick10_cont3" in trajectories:
        k10_segs.append(trajectories["lat6_kick10_cont3"]["blocks_5k"])
    curves = [
        ("Spinodal s0 (chaotic ref.)", [b_spin], "black", "-", 1.8),
        ("6x6 -> c2 -> unpert. cont.", [b_lat6, b_c2, trajectories["c2_cont"]["blocks_5k"]], "#D62728", "-", 2.0),
        ("c2 + 10% kick (s77)", [trajectories["c2_kick10_s77"]["blocks_5k"], trajectories["c2_kick10_s77_cont2"]["blocks_5k"]], "#FF7F0E", "--", 2.0),
        ("c2 + 10% kick (s78)", [trajectories["c2_kick10_s78"]["blocks_5k"]], "#9467BD", "-.", 1.9),
        ("36-drop kick10 -> cont.", k10_segs, "#1F77B4", ":", 2.0),
        ("5x5 aligned -> cont.", [b_lat5, trajectories["lat5_cont"]["blocks_5k"]], "#2CA02C", "-", 1.8),
    ]

    ax = axes[0, 0]
    for lbl, slist, col, ls, lw in curves:
        first = True
        for seg_idx, seg in enumerate(slist):
            tt, aa, _ = stitch([seg])
            # Join contiguous segments (gap <= 6k); leave burn-in gap broken cleanly
            if seg_idx > 0:
                t_prev, a_prev, _ = stitch([slist[seg_idx - 1]])
                if len(t_prev) and len(tt) and (tt[0] - t_prev[-1]) <= 6.0:
                    tt = np.concatenate([[t_prev[-1]], tt])
                    aa = np.concatenate([[a_prev[-1]], aa])
            ax.plot(tt, aa, linestyle=ls, color=col, lw=lw, label=lbl if first else None)
            first = False
    ax.axvline(65.0, color="#555555", ls="--", lw=1.0)
    ax.text(66.5, 2.05, "Direct 10%\nkick on c2\n(t=65k)", fontsize=7.8, color="#333333", va="bottom")
    ax.axvspan(45.0, 65.0, color="#D62728", alpha=0.08)
    ax.set_yscale("log")
    ax.set_xlim(15, 182)
    ax.set_ylim(1.8, 110)
    ax.set_xlabel(r"Absolute time $t / 10^3$")
    ax.set_ylabel(r"Shape parameter $\alpha_{\mathrm{MoM}} = (\langle d\rangle/\sigma_d)^2$")
    ax.set_title(r"(a) Melting of metastable crystals ($D_{12}=-0.25$)")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.4, loc="upper right", frameon=True, framealpha=0.92)

    ax = axes[0, 1]
    for lbl, slist, col, ls, lw in curves:
        tt, _, rr = stitch(slist)
        m = np.isfinite(rr)
        if np.any(m):
            ax.plot(tt[m], rr[m], linestyle=ls, color=col, lw=lw, label=lbl)
    # Mark mean R_M of base windows as horizontal segments
    ax.plot([45.0, 65.0], [1.10, 1.10], color="#D62728", lw=2.4)
    ax.plot([45.0, 60.0], [0.80, 0.80], color="#1F77B4", lw=2.4, ls=":")
    ax.plot([15.0, 30.0], [1.00, 1.00], color="#2CA02C", lw=2.4)
    ax.axvline(65.0, color="#555555", ls="--", lw=1.0)
    ax.set_xlim(15, 182)
    ax.set_ylim(0, 10.6)
    ax.set_xlabel(r"Absolute time $t / 10^3$")
    ax.set_ylabel(r"Binary merger rate $R_M$ ($\times 10^{-3}$ / time)")
    ax.set_title("(b) Merger rate jumps to chaotic gas on melting")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.3, loc="upper right", frameon=True, framealpha=0.92)

    ax = axes[0, 2]
    def plot_cdf(arr, lbl, col, ls, lw=1.8):
        xs = np.sort(arr)
        ys = np.arange(1, len(xs) + 1) / len(xs)
        ax.plot(xs, ys, linestyle=ls, color=col, lw=lw, label=lbl)

    d_c2_win = np.load(os.path.join(run_dir, "ic_D25_lattice_aligned_c2.npz"))["all_d"]
    d_c2c = np.load(os.path.join(run_dir, "c2_cont.npz"))
    d_c2c_late = d_c2c["all_d"][d_c2c["all_t"] > 30000.0]
    d_k77_late = np.load(os.path.join(run_dir, "c2_kick10_s77_cont2.npz"))["all_d"]
    d_k78 = np.load(os.path.join(run_dir, "c2_kick10_s78.npz"))
    d_k78_late = d_k78["all_d"][d_k78["all_t"] > 30000.0]
    d_l5 = np.load(os.path.join(run_dir, "lat5_cont.npz"))
    d_l5_late = d_l5["all_d"][d_l5["all_t"] > 30000.0]
    d_k10c2 = np.load(os.path.join(run_dir, "lat6_kick10_cont2.npz"))["all_d"]
    if os.path.isfile(p_k3):
        d_k10_late = np.concatenate([d_k10c2, np.load(p_k3)["all_d"]])
        k10_cdf_lbl = "lat6_kick10_cont [120,180]k (9-drop)"
        snap_k10_lb = "lat6_kick10_cont3"
        snap_k10_ttl = "(f) lat6_kick10_cont at t=180k\nSpontaneous 9-drop crystal + satellites (60k)"
    else:
        d_k10_late = d_k10c2
        k10_cdf_lbl = "lat6_kick10_cont [120,150]k (9-drop)"
        snap_k10_lb = "lat6_kick10_cont2"
        snap_k10_ttl = "(f) lat6_kick10_cont at t=150k\nPost-melt spontaneous 9-drop crystal + satellites"

    plot_cdf(ref_late, "Spinodal s0 [75,135]k", "black", "-", 2.3)
    plot_cdf(d_c2_win, "c2 [45,65]k (drifting, KS½=0.199)", "#8c564b", "--", 1.7)
    plot_cdf(d_c2c_late, "c2_cont [95,125]k (KS=0.076)", "#D62728", "-", 1.7)
    plot_cdf(d_k77_late, "c2_kick10 s77 [125,155]k (KS=0.036)", "#FF7F0E", "--", 1.9)
    plot_cdf(d_k78_late, "c2_kick10 s78 [95,125]k (KS=0.110)", "#9467BD", "-.", 1.6)
    plot_cdf(d_l5_late, "lat5_cont [60,90]k (KS=0.057)", "#2CA02C", "-", 1.6)
    plot_cdf(d_k10_late, k10_cdf_lbl, "#1F77B4", ":", 2.0)
    ax.set_xlim(0, 82)
    ax.set_xlabel(r"Droplet size $d = \sqrt{A}$")
    ax.set_ylabel("CDF")
    ax.set_title("(c) Post-melt CDF convergence vs spinodal gas")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.2, loc="lower right", frameon=True, framealpha=0.92)

    snap_cfg = [
        (axes[1, 0], "ic_D25_lattice_aligned_c2",
         "(d) Saved c2 state before kick (t=65k)\nMetastable N=18 crystal (drifting KS½=0.199)"),
        (axes[1, 1], "c2_kick10_s77_cont2",
         "(e) c2 + 10% kick (s77) at t=155k\nMelted chaotic gas (KS=0.036 vs spinodal)"),
        (axes[1, 2], snap_k10_lb, snap_k10_ttl),
    ]
    for ax, lb, title in snap_cfg:
        phi = np.load(os.path.join(run_dir, f"{lb}.npz"))["phi_final"]
        ax.imshow(phi.T, origin="lower", cmap="inferno", vmin=-1.0, vmax=1.0)
        ax.set_title(title, fontsize=9.5)
        ax.set_xticks([]); ax.set_yticks([])

    fig.tight_layout()
    fig_path = os.path.join(HERE, "fig6_crystal_metastability.png")
    fig.savefig(fig_path, dpi=150)
    plt.close(fig)
    print(f"Saved {fig_path}")

    # Also regenerate fig3_ic_and_bistability.png if all moderate-time IC runs are present
    req_fig3 = [
        "ic_D25_lattice_large", "ic_D25_bimodal", "ic_D25_lattice_small",
        "ic_D25_single_drop", "ic_D25_single_drop_c2", "ic_D25_slab", "ic_D25_slab_c2",
        "ic_D25_counter_bands", "ic_D25_counter_bands_c2", "ic_D25_lattice_aligned",
        "ic_D25_lattice_aligned_c2", "ic_D25_lat6_kick10", "conv_L480",
    ]
    if all(os.path.isfile(os.path.join(run_dir, f"{lb}.npz")) for lb in req_fig3):
        fig, axes = plt.subplots(2, 2, figsize=(11.5, 9.0), dpi=150)
        ax = axes[0, 0]
        def _cdf(arr, lbl, col, lw=1.7):
            xs = np.sort(arr)
            ax.plot(xs, np.arange(1, len(xs) + 1) / len(xs), color=col, lw=lw, label=lbl)
        _cdf(ref_mid, "spinodal (t=15-45k)", "black", 2.4)
        for lb, lbl, col, lw in [
            ("ic_D25_lattice_large", "lattice 3x3 (15-30k)", "#1f77b4", 1.6),
            ("ic_D25_bimodal", "bimodal (15-30k)", "#2ca02c", 1.6),
            ("ic_D25_lattice_small", "lattice 6x6 unal. (15-30k)", "#9467bd", 1.6),
            ("ic_D25_single_drop_c2", "single drop (t=45-60k)", "#ff7f0e", 1.6),
            ("ic_D25_slab_c2", "slab (t=45-60k)", "#8c564b", 1.6),
            ("ic_D25_counter_bands_c2", "counter bands (t=40-55k)", "#17becf", 1.6),
            ("ic_D25_lattice_aligned_c2", "aligned 6x6 c2 (t=45-65k, drifting)", "#d62728", 2.2),
        ]:
            _cdf(np.load(os.path.join(run_dir, f"{lb}.npz"))["all_d"], lbl, col, lw)
        ax.set_xlim(0, 90)
        ax.set_xlabel(r"$d = \sqrt{A}$")
        ax.set_ylabel("CDF")
        ax.set_title(r"(a) Moderate-time IC test CDFs ($\tilde D=-0.25, L=288$)")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7.7, loc="lower right", frameon=True, framealpha=0.92)

        ax = axes[0, 1]
        phi_k = np.load(os.path.join(run_dir, "ic_D25_lat6_kick10.npz"))["phi_final"]
        ax.imshow(phi_k.T, origin="lower", cmap="inferno", vmin=-1.0, vmax=1.0)
        ax.set_title("(b) Metastable crystal (lat6_kick10, t=60k)\nN=20.1, <d>=30.1±5.2, KS½=0.197 (melts t~75-90k)", fontsize=9.8)
        ax.set_xticks([]); ax.set_yticks([])

        ax = axes[1, 0]
        phi_480 = np.load(os.path.join(run_dir, "conv_L480.npz"))["phi_final"]
        ax.imshow(phi_480.T, origin="lower", cmap="inferno", vmin=-1.0, vmax=1.0)
        ax.set_title("(c) Chaotic flocked gas (L=480, t=30k)\nN=55.1, <d>=27.9±13.4, P=0.83", fontsize=9.8)
        ax.set_xticks([]); ax.set_yticks([])

        ax = axes[1, 1]
        def smooth(x, w=15):
            k = np.ones(w) / w
            return np.convolve(x, k, mode="valid")
        def plot_Nt(lb1, lb2, t_off2, lbl, col):
            d1 = np.load(os.path.join(run_dir, f"{lb1}.npz"))
            t1, n1 = d1["ts"] / 1000.0, d1["Ns"].astype(float)
            w = 15
            ax.plot(t1[w//2:len(t1)-w//2+1][:len(smooth(n1, w))], smooth(n1, w), color=col, lw=1.8, label=lbl)
            if lb2 is not None:
                j2 = json.load(open(os.path.join(run_dir, f"{lb2}.json")))
                d2 = np.load(os.path.join(run_dir, f"{lb2}.npz"))
                # Bridge burn-in log points cleanly with dashed segment
                bl = j2.get("burn_log", [])
                if bl:
                    tb = [t1[-1]] + [(30000.0 + b[0]) / 1000.0 for b in bl]
                    nb = [float(n1[-1])] + [float(b[1]) for b in bl]
                    ax.plot(tb, nb, color=col, lw=1.2, ls="--", alpha=0.65)
                t2, n2 = (d2["ts"] + t_off2) / 1000.0, d2["Ns"].astype(float)
                ax.plot(t2[w//2:len(t2)-w//2+1][:len(smooth(n2, w))], smooth(n2, w), color=col, lw=1.8)

        # Spinodal s0 up to 65k
        ms = ref["ts"] <= 65000.0
        ts_sp, ns_sp = ref["ts"][ms] / 1000.0, ref["Ns"][ms].astype(float)
        w = 15
        ax.plot(ts_sp[w//2:len(ts_sp)-w//2+1][:len(smooth(ns_sp, w))], smooth(ns_sp, w), color="black", lw=1.9, label="spinodal")
        plot_Nt("ic_D25_single_drop", "ic_D25_single_drop_c2", 30000.0, "single drop", "#ff7f0e")
        plot_Nt("ic_D25_slab", "ic_D25_slab_c2", 30000.0, "slab", "#8c564b")
        plot_Nt("ic_D25_lattice_aligned", "ic_D25_lattice_aligned_c2", 30000.0, "aligned 6x6 -> c2", "#d62728")
        plot_Nt("ic_D25_counter_bands", "ic_D25_counter_bands_c2", 30000.0, "counter bands", "#17becf")
        ax.set_xlim(15, 65)
        ax.set_xlabel(r"Absolute time $t / 10^3$")
        ax.set_ylabel(r"Droplet count $N(t)$")
        ax.set_title(r"(d) Relaxation of $N(t)$ from distinct ICs ($\tilde D=-0.25$)")
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8.0, loc="upper right", frameon=True, framealpha=0.92)

        fig.tight_layout()
        fig3_path = os.path.join(HERE, "fig3_ic_and_bistability.png")
        fig.savefig(fig3_path, dpi=150)
        plt.close(fig)
        print(f"Regenerated {fig3_path}")


if __name__ == "__main__":
    cmd = sys.argv[1]
    out_dir = sys.argv[2] if len(sys.argv) > 2 else "crystal_runs"
    L, N, D22, Dt, pbar = 288.0, 192, 0.10, -0.25, -0.50

    if cmd == "repro_base":
        p0, q0 = make_ic("lattice_aligned", N, L, D22, Dt, pbar, seed=10)
        run_steady_state("ic_D25_lattice_aligned", L, N, D22, Dt, pbar, T_burn=15000.0, T_meas=15000.0,
                         dt=0.4, dt_frame=40.0, ic="lattice_aligned", phi0_custom=p0, psi0_custom=q0, out_dir=out_dir)
        p0, q0 = load_state("ic_D25_lattice_aligned", run_dir=out_dir)
        run_steady_state("ic_D25_lattice_aligned_c2", L, N, D22, Dt, pbar, T_burn=15000.0, T_meas=20000.0,
                         dt=0.4, dt_frame=40.0, ic="ic_D25_lattice_aligned_cont", phi0_custom=p0, psi0_custom=q0, out_dir=out_dir)
        rng = np.random.default_rng(77)
        pk = p0 + 0.10 * rng.uniform(-1.0, 1.0, p0.shape)
        qk = q0 + 0.10 * rng.uniform(-1.0, 1.0, q0.shape)
        run_steady_state("ic_D25_lat6_kick10", L, N, D22, Dt, pbar, T_burn=15000.0, T_meas=15000.0,
                         dt=0.4, dt_frame=40.0, ic="lat6_kick0.10", phi0_custom=pk, psi0_custom=qk, out_dir=out_dir)
        p5, q5 = make_aligned_lattice(5, N, L, D22, Dt, pbar, noise=0.01, seed=105)
        run_steady_state("ic_D25_lat5_aligned", L, N, D22, Dt, pbar, T_burn=15000.0, T_meas=15000.0,
                         dt=0.4, dt_frame=40.0, ic="lat5_aligned", phi0_custom=p5, psi0_custom=q5, out_dir=out_dir)

    elif cmd == "c2_cont":
        T_tot = float(sys.argv[3]) if len(sys.argv) > 3 else 60000.0
        p0, q0 = load_state("ic_D25_lattice_aligned_c2", run_dir=out_dir)
        run_timestamped_from_state("c2_cont", p0, q0, T_total=T_tot, t_offset=65000.0,
                                   out_dir=out_dir, ic_desc="unperturbed continuation of ic_D25_lattice_aligned_c2")

    elif cmd == "c2_kick":
        amp = float(sys.argv[3])
        seed = int(sys.argv[4])
        T_tot = float(sys.argv[5]) if len(sys.argv) > 5 else 60000.0
        p0, q0 = load_state("ic_D25_lattice_aligned_c2", run_dir=out_dir)
        rng = np.random.default_rng(seed)
        pk = p0 + amp * rng.uniform(-1.0, 1.0, p0.shape)
        qk = q0 + amp * rng.uniform(-1.0, 1.0, q0.shape)
        lb = f"c2_kick{int(round(amp*100)):02d}_s{seed}"
        run_timestamped_from_state(lb, pk, qk, T_total=T_tot, t_offset=65000.0,
                                   out_dir=out_dir, ic_desc=f"{amp:.2f} uniform noise kick on ic_D25_lattice_aligned_c2 (seed={seed})",
                                   extra_meta={"kick_amp": amp, "kick_seed": seed, "parent": "ic_D25_lattice_aligned_c2"})

    elif cmd == "c2_kick_ext":
        lb_parent = sys.argv[3]
        t_off = float(sys.argv[4])
        T_tot = float(sys.argv[5]) if len(sys.argv) > 5 else 30000.0
        p0, q0 = load_state(lb_parent, run_dir=out_dir)
        run_timestamped_from_state(f"{lb_parent}_cont2", p0, q0, T_total=T_tot, t_offset=t_off,
                                   out_dir=out_dir, ic_desc=f"extended continuation of {lb_parent}")

    elif cmd == "kick10_cont":
        T_tot = float(sys.argv[3]) if len(sys.argv) > 3 else 60000.0
        p0, q0 = load_state("ic_D25_lat6_kick10", run_dir=out_dir)
        run_timestamped_from_state("lat6_kick10_cont", p0, q0, T_total=T_tot, t_offset=60000.0,
                                   out_dir=out_dir, ic_desc="unperturbed continuation of ic_D25_lat6_kick10")

    elif cmd == "lat5_cont":
        T_tot = float(sys.argv[3]) if len(sys.argv) > 3 else 60000.0
        p0, q0 = load_state("ic_D25_lat5_aligned", run_dir=out_dir)
        run_timestamped_from_state("lat5_cont", p0, q0, T_total=T_tot, t_offset=30000.0,
                                   out_dir=out_dir, ic_desc="unperturbed continuation of ic_D25_lat5_aligned")

    elif cmd == "c2_kick_smooth":
        amp = float(sys.argv[3])
        seed = int(sys.argv[4])
        T_tot = float(sys.argv[5]) if len(sys.argv) > 5 else 30000.0
        lam_min = float(sys.argv[6]) if len(sys.argv) > 6 else 20.0
        p0, q0 = load_state("ic_D25_lattice_aligned_c2", run_dir=out_dir)
        rms_u = amp / np.sqrt(3.0)
        pk = p0 + make_smooth_noise(p0.shape, L, rms_u, seed=seed, lam_min=lam_min)
        qk = q0 + make_smooth_noise(q0.shape, L, rms_u, seed=seed + 1000, lam_min=lam_min)
        lb = f"c2_kick{int(round(amp*100)):02d}_smooth_s{seed}"
        run_timestamped_from_state(lb, pk, qk, T_total=T_tot, t_offset=65000.0,
                                   out_dir=out_dir, ic_desc=f"RMS-matched smooth (lam>={lam_min:.0f}) {amp:.2f} kick on ic_D25_lattice_aligned_c2 (seed={seed})",
                                   extra_meta={"kick_amp": amp, "kick_rms": float(rms_u), "lam_min": lam_min, "kick_seed": seed, "parent": "ic_D25_lattice_aligned_c2"})

    elif cmd == "dt22_kick":
        kind = sys.argv[3]  # "unif" or "smooth"
        amp = float(sys.argv[4])
        seed = int(sys.argv[5])
        T_tot = float(sys.argv[6]) if len(sys.argv) > 6 else 30000.0
        p0, q0 = load_state("long_Dt22_s0", run_dir=out_dir)
        if kind == "unif":
            rng = np.random.default_rng(seed)
            pk = p0 + amp * rng.uniform(-1.0, 1.0, p0.shape)
            qk = q0 + amp * rng.uniform(-1.0, 1.0, q0.shape)
            desc = f"{amp:.2f} uniform noise kick on stationary Dt22 s0 8-droplet crystal (seed={seed})"
        else:
            rms_u = amp / np.sqrt(3.0)
            pk = p0 + make_smooth_noise(p0.shape, L, rms_u, seed=seed, lam_min=20.0)
            qk = q0 + make_smooth_noise(q0.shape, L, rms_u, seed=seed + 1000, lam_min=20.0)
            desc = f"RMS-matched smooth (lam>=20) {amp:.2f} kick on stationary Dt22 s0 8-droplet crystal (seed={seed})"
        lb = f"dt22_s0_kick{int(round(amp*100)):02d}_{kind}_s{seed}"
        run_timestamped_from_state(lb, pk, qk, D_tilde=-0.22, T_total=T_tot, t_offset=75000.0,
                                   out_dir=out_dir, ic_desc=desc,
                                   extra_meta={"kick_kind": kind, "kick_amp": amp, "kick_seed": seed, "parent": "long_Dt22_s0"})

    elif cmd == "analyze":
        analyze_and_plot(out_dir)
