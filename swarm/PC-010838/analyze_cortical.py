"""Extract compact cortical spike trains from DANDI NWB files and analyze with BRC.

Datasets (all CC-BY public on DANDI Archive):
  - DANDI:000041 (Watson et al., Neuron 2016): Rat frontal/ACC cortex single units
    during natural Awake, Non-REM, and REM sleep (BWRat17_121912, BWRat17_121712).
  - DANDI:000017 (Steinmetz et al., Nature 2019): Mouse Neuropixels spontaneous
    awake cortical single units (Richards_2017-10-31: ORB, RSP, MOs; Cori_2016-12-14).

Runs:
  1. If raw NWB files exist in .tmp/PC-010838/data/, extracts compact 1-ms binned
     (or spike-time list) .npz files into submission/PC-010838/data/.
  2. Analyzes each cortical area / vigilance state with:
     - BRC (auto/cross decomposition, Z_cross vs Bartlett & circular time-shift,
       tau_cross, R_tau_cross relative to baseline state or NREM reference,
       D_causal / Q_cross / Z_causal, and split-half directed lag asymmetry Z_asym)
     - Univariate population MR estimator (tau_pop, R_tau_pop)
     - Sooter et al. (PNAS 2026) AR(8) temporal-RG KL distance d_2
     - Artificial time-shift adversarial control (preserving real single-neuron
       colored autocorrelations while removing inter-neuronal coupling!)
     - Artificial subsampling sweep (keeping f_sub = 0.25, 0.5, 0.75, 1.0 of recorded units)
     - Bin-width sweep (dt = 2, 5, 10, 20, 40 ms)
  3. Saves compact summary to submission/PC-010838/results/cortical.json.
"""

from __future__ import annotations

import json
import os
import time
import numpy as np
from scipy import stats

from brc_method import (
    bartlett_cov_cross,
    compute_all_acfs_and_blocks,
    compute_auto_cross_acf,
    compute_d2_ar,
    compute_unit_acfs,
    cv_lag_asymmetry,
    fit_exp_decay_mr,
    jackknife_m_and_causal_se,
    time_shift_null_cross,
)


def _bin_spike_list(spike_times_list: list[np.ndarray], t_start: float, t_stop: float, dt: float) -> np.ndarray:
    n = len(spike_times_list)
    T = int(np.floor((t_stop - t_start) / dt))
    X = np.zeros((T, n), dtype=np.int16)
    for i, st in enumerate(spike_times_list):
        sel = st[(st >= t_start) & (st < t_start + T * dt)]
        idx = np.floor((sel - t_start) / dt).astype(np.int64)
        np.add.at(X[:, i], idx, 1)
    return X


def extract_from_nwb(raw_dir: str = ".tmp/PC-010838/data", out_dir: str = "submission/PC-010838/data") -> None:
    """Extract compact spike-time NPZ files from downloaded NWBs."""
    import h5py
    os.makedirs(out_dir, exist_ok=True)

    # 1. Watson et al. 2016 sessions
    for tag, fn in [
        ("watson_bwrat17_121912", "watson_bwrat17.nwb"),
        ("watson_bwrat17_121712", "watson_bwrat17_121712.nwb"),
    ]:
        p = os.path.join(raw_dir, fn)
        if not os.path.exists(p):
            continue
        out_p = os.path.join(out_dir, f"{tag}.npz")
        with h5py.File(p, "r") as f:
            st = f["units"]["spike_times"][:]
            st_idx = f["units"]["spike_times_index"][:]
            ss = f["processing"]["behavior"]["sleep_states"]
            labels = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in ss["label"][:]])
            b_start = ss["start_time"][:]
            b_stop = ss["stop_time"][:]
            regs = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["units"]["region"][:]])
        np.savez_compressed(
            out_p,
            spike_times=st.astype(np.float32),
            spike_times_index=st_idx.astype(np.int64),
            state_labels=labels,
            state_start=b_start.astype(np.float64),
            state_stop=b_stop.astype(np.float64),
            regions=regs,
        )
        print(f"Extracted {out_p} ({os.path.getsize(out_p)/1e6:.2f} MB), n_units={len(st_idx)}, n_spikes={len(st)}")

    # 2. Steinmetz et al. 2019 sessions (spontaneous intervals, good cortical units phy >= 2)
    for tag, fn in [
        ("steinmetz_richards", "steinmetz_richards.nwb"),
        ("steinmetz_cori", "steinmetz_cori.nwb"),
    ]:
        p = os.path.join(raw_dir, fn)
        if not os.path.exists(p):
            continue
        out_p = os.path.join(out_dir, f"{tag}.npz")
        with h5py.File(p, "r") as f:
            sp_start = f["intervals"]["spontaneous"]["start_time"][:]
            sp_stop = f["intervals"]["spontaneous"]["stop_time"][:]
            # pick longest spontaneous interval
            i_long = int(np.argmax(sp_stop - sp_start))
            t0, t1 = float(sp_start[i_long]), float(sp_stop[i_long])

            phy = f["units"]["phy_annotations"][:]
            peak_ch = np.asarray(f["units"]["peak_channel"][:]).ravel()
            el_id = np.asarray(f["general"]["extracellular_ephys"]["electrodes"]["id"][:]).ravel()
            locs = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in f["general"]["extracellular_ephys"]["electrodes"]["location"][:]])
            id2loc = dict(zip(el_id.tolist(), locs.tolist()))
            unit_loc = np.array([id2loc.get(int(c), "unk") for c in peak_ch])

            st_all = f["units"]["spike_times"][:]
            st_idx = f["units"]["spike_times_index"][:]
            starts = np.concatenate([[0], st_idx[:-1]])
            keep_st = []
            keep_idx = []
            keep_loc = []
            offset = 0
            # Keep cortical units (exclude root, subcortical if huge, or keep areas >= 15 good units)
            areas, counts = np.unique(unit_loc[phy >= 2], return_counts=True)
            keep_areas = set(a for a, c in zip(areas, counts) if c >= 15 and a not in ("root", "unk"))
            for u in range(len(st_idx)):
                if phy[u] >= 2 and unit_loc[u] in keep_areas:
                    su = st_all[starts[u] : st_idx[u]]
                    su = su[(su >= t0) & (su < t1)] - t0
                    keep_st.append(su.astype(np.float32))
                    offset += len(su)
                    keep_idx.append(offset)
                    keep_loc.append(unit_loc[u])
            st_cat = np.concatenate(keep_st) if keep_st else np.array([], dtype=np.float32)
        np.savez_compressed(
            out_p,
            spike_times=st_cat,
            spike_times_index=np.array(keep_idx, dtype=np.int64),
            unit_loc=np.array(keep_loc),
            dur=np.array([t1 - t0], dtype=np.float64),
            t0=np.array([t0], dtype=np.float64),
        )
        print(f"Extracted {out_p} ({os.path.getsize(out_p)/1e6:.2f} MB), dur={t1-t0:.1f}s, n_units={len(keep_idx)}, areas={dict(zip(*np.unique(keep_loc, return_counts=True)))}")


def analyze_bouts(bouts: list[np.ndarray], dt: float, K: int, min_bins: int = 250, n_shifts: int = 99, seed: int = 0) -> dict:
    """Compute segment-averaged auto/cross ACF (matching Sooter et al. 2026 Sec 5.3),
    exact weighted Bartlett Z_cross, circular time-shift p-value, MR decay times,
    causal jump D_causal/Q_cross, split-half lag asymmetry, and AR(8) d_2."""
    valid = [X for X in bouts if X.shape[0] >= max(min_bins, 4 * K + 10)]
    if not valid:
        return {"error": "no valid bouts"}
    n = valid[0].shape[1]
    T_min = min(X.shape[0] for X in valid)
    # Dynamic Bartlett ACF window (up to 10 s, capped at T_min // 3) so slow single-unit tails are not truncated
    L_acf = min(T_min // 3, max(K + 20, int(round(10.0 / dt))))

    # Concatenate after demeaning each bout (or weighted average of unbiased ACFs)
    tot_T = sum(X.shape[0] for X in valid)
    c_auto_acc = np.zeros(K + 1)
    c_cross_acc = np.zeros(K + 1)
    c_pop_acc = np.zeros(K + 1)
    u_acf_acc = np.zeros((L_acf + 1, n))
    wt_sum = 0.0
    d2_list = []
    # For global block SE of D_causal, use one concatenated demeaned array (or per-bout D_causal!)
    D_bouts = []
    w_bouts = []
    for X in valid:
        T_b = X.shape[0]
        # Skip silent bouts
        if X.sum() == 0:
            continue
        ua, ca, cc, cp, _ = compute_all_acfs_and_blocks(X, K=K, L_acf=L_acf, n_blocks=4)
        c_auto_acc += T_b * ca
        c_cross_acc += T_b * cc
        c_pop_acc += T_b * cp
        u_acf_acc += T_b * ua
        wt_sum += T_b
        D_bouts.append(float(cc[1] - cc[0]))
        w_bouts.append(T_b)
        if T_b >= 200:
            d2_list.append((T_b, compute_d2_ar(X.sum(axis=1), order=8, n_freq=256)))

    c_auto = c_auto_acc / wt_sum
    c_cross = c_cross_acc / wt_sum
    c_pop = c_pop_acc / wt_sum
    u_acf = u_acf_acc / wt_sum

    # Fit exponential decay for k >= 1 (subsampling-invariant, bypassing lag-0 shot noise)
    m_cross, A_cross, _ = fit_exp_decay_mr(c_cross, k_min=1, k_max=K, m_bounds=(1e-4, 0.9995))
    m_pop, A_pop, _ = fit_exp_decay_mr(c_pop, k_min=1, k_max=K, m_bounds=(1e-4, 0.9995))
    m_auto, A_auto, _ = fit_exp_decay_mr(c_auto, k_min=1, k_max=K, m_bounds=(1e-4, 0.9995))
    tau_cross = -dt / np.log(m_cross)
    tau_pop = -dt / np.log(m_pop)
    tau_auto = -dt / np.log(m_auto)

    # Bartlett SE of sum_{k=1}^K w_k c_cross(k) (uniform weighting or mild exponential w = exp(-k*dt / 0.2s))
    w = np.exp(-np.arange(K, dtype=np.float64) * dt / 0.2)
    S_X = float(np.dot(w, c_cross[1 : K + 1]))
    Sigma = bartlett_cov_cross(u_acf, T=int(wt_sum), max_k=K, taper="flattop")
    se_S = float(np.sqrt(max(1e-24, float(w @ Sigma[1 : K + 1, 1 : K + 1] @ w))))
    Z_cross = S_X / se_S

    # Longest bout circular time-shift validation & split-half lag asymmetry
    X_long = max(valid, key=lambda a: a.shape[0])
    # Filter to units that fired at least once in X_long
    active = X_long.sum(axis=0) > 0
    X_la = X_long[:, active]
    if X_la.shape[1] >= 4 and n_shifts > 0:
        nc, _ = time_shift_null_cross(X_la, K=K, n_shifts=n_shifts, seed=seed)
        _, cc_l, _ = compute_auto_cross_acf(X_la, K)
        sx_l = float(np.dot(w, cc_l[1 : K + 1]))
        ns = nc[:, 1 : K + 1] @ w
        Z_cross_ts = float(sx_l / (ns.std(ddof=1) + 1e-18))
        p_ts = float((1.0 + np.sum(ns >= sx_l)) / (n_shifts + 1.0))
        asym = cv_lag_asymmetry(X_la, lags=(1, 2, 3), seed=seed)
        jk = jackknife_m_and_causal_se(X_la, k_min=1, k_max=K, n_blocks=min(20, max(6, X_la.shape[0] // (6 * K))), m_bounds=(1e-4, 0.9995))
        se_tau_cross = jk["se_tau_bins"] * dt
        Z_causal_long = float((cc_l[1] - cc_l[0]) / (jk["se_D_causal"] + 1e-18))
    else:
        Z_cross_ts, p_ts, se_tau_cross, Z_causal_long = np.nan, np.nan, np.nan, np.nan
        asym = {"Z_asym": np.nan, "asym_frac": np.nan}

    # Global D_causal and Q_cross across all bouts
    D_causal = float(c_cross[1] - c_cross[0])
    Q_cross = float(c_cross[1] / c_cross[0]) if abs(c_cross[0]) > 1e-18 else np.nan
    d2_wt = float(sum(tb * d for tb, d in d2_list) / sum(tb for tb, _ in d2_list)) if d2_list else np.nan

    # Mean firing rate (Hz)
    mean_rate_hz = float(sum(X.sum() for X in valid) / (wt_sum * n * dt))

    return {
        "n_bouts": len(valid),
        "n_units": int(n),
        "total_dur_s": float(wt_sum * dt),
        "longest_bout_s": float(X_long.shape[0] * dt),
        "mean_rate_hz": mean_rate_hz,
        "dt_s": dt,
        "K": int(K),
        "m_cross": float(m_cross),
        "tau_cross_ms": float(tau_cross * 1000.0),
        "se_tau_cross_ms_long": float(se_tau_cross * 1000.0) if np.isfinite(se_tau_cross) else None,
        "m_pop": float(m_pop),
        "tau_pop_ms": float(tau_pop * 1000.0),
        "m_auto": float(m_auto),
        "tau_auto_ms": float(tau_auto * 1000.0),
        "c_auto_0": float(c_auto[0]),
        "c_cross_0": float(c_cross[0]),
        "c_cross_1": float(c_cross[1]),
        "c_cross_5": float(c_cross[min(5, K)]),
        "Q_cross": Q_cross if np.isfinite(Q_cross) else None,
        "D_causal": D_causal,
        "Z_causal_long": Z_causal_long if np.isfinite(Z_causal_long) else None,
        "Z_cross_bartlett": float(Z_cross),
        "Z_cross_timeshift_long": Z_cross_ts if np.isfinite(Z_cross_ts) else None,
        "p_timeshift_long": p_ts if np.isfinite(p_ts) else None,
        "Z_asym_long": float(asym["Z_asym"]) if np.isfinite(asym["Z_asym"]) else None,
        "asym_frac_long": float(asym["asym_frac"]) if np.isfinite(asym["asym_frac"]) else None,
        "d2_ar8_bits": d2_wt if np.isfinite(d2_wt) else None,
        "c_cross_norm": [float(v / c_cross[1]) if abs(c_cross[1]) > 1e-18 else 0.0 for v in c_cross[: min(21, K + 1)]],
        "c_auto_norm": [float(v / c_auto[1]) if abs(c_auto[1]) > 1e-18 else 0.0 for v in c_auto[: min(21, K + 1)]],
    }


def _split_spikes(st: np.ndarray, st_idx: np.ndarray) -> list[np.ndarray]:
    starts = np.concatenate([[0], st_idx[:-1]])
    return [st[s:e].astype(np.float64) for s, e in zip(starts, st_idx)]


def analyze_all(data_dir: str = "submission/PC-010838/data", out_path: str = "submission/PC-010838/results/cortical.json") -> None:
    t0 = time.time()
    out = {"watson_sleep_wake": {}, "steinmetz_spontaneous": {}, "timeshift_adversarial": {}, "subsampling_check": {}}

    # 1. Watson et al. 2016: Rat ACC frontal cortex across Awake, Non-REM, REM
    for tag in ["watson_bwrat17_121912", "watson_bwrat17_121712"]:
        p = os.path.join(data_dir, f"{tag}.npz")
        if not os.path.exists(p):
            continue
        d = np.load(p, allow_pickle=True)
        spikes = _split_spikes(d["spike_times"], d["spike_times_index"])
        labels = d["state_labels"]
        t_start = d["state_start"]
        t_stop = d["state_stop"]
        sess = {}
        for dt in [0.005, 0.010, 0.040]:
            K = max(12, int(round(0.6 / dt)))  # 600 ms max lag
            dt_key = f"dt_{int(round(dt*1000))}ms"
            sess[dt_key] = {}
            for st_name in ["Awake", "Non-REM", "REM"]:
                bouts = [
                    _bin_spike_list(spikes, float(a), float(b), dt)
                    for l, a, b in zip(labels, t_start, t_stop)
                    if str(l) == st_name and (b - a) >= 15.0
                ]
                if bouts:
                    ns_b = 199 if int(round(dt * 1000)) >= 10 else 0
                    sess[dt_key][st_name] = analyze_bouts(bouts, dt=dt, K=K, min_bins=int(15.0 / dt), n_shifts=ns_b, seed=42)
            # Compute baseline-relative slowing ratio (Awake vs Non-REM baseline!)
            if "Awake" in sess[dt_key] and "Non-REM" in sess[dt_key]:
                aw, nr = sess[dt_key]["Awake"], sess[dt_key]["Non-REM"]
                sess[dt_key]["R_Awake_vs_NREM_cross"] = aw["tau_cross_ms"] / nr["tau_cross_ms"]
                sess[dt_key]["R_Awake_vs_NREM_pop"] = aw["tau_pop_ms"] / nr["tau_pop_ms"]
                sess[dt_key]["R_Awake_vs_NREM_auto"] = aw["tau_auto_ms"] / nr["tau_auto_ms"]
        # Also compute block-demeaned sensitivity (10s, 30s, 60s) at dt=10ms to detect ultra-slow drift pedestals
        bd_res = {}
        for st_name in ["Awake", "Non-REM"]:
            raw_bouts = [
                _bin_spike_list(spikes, float(a), float(b), 0.010)
                for l, a, b in zip(labels, t_start, t_stop)
                if str(l) == st_name and (b - a) >= 15.0
            ]
            bd_res[st_name] = {}
            for win_s in [10, 30, 60]:
                win_bins = int(round(win_s / 0.010))
                sub_bouts = []
                for Xb in raw_bouts:
                    n_seg = Xb.shape[0] // win_bins
                    for s_i in range(n_seg):
                        seg = Xb[s_i * win_bins : (s_i + 1) * win_bins]
                        if seg.sum() > 0:
                            sub_bouts.append(seg)
                if sub_bouts:
                    # Compute segment-averaged c_cross(0..60) directly (fast, demeaned per win_s block)
                    K_bd = 60
                    cc_acc = np.zeros(K_bd + 1)
                    ca_acc = np.zeros(K_bd + 1)
                    wt = 0.0
                    for seg in sub_bouts:
                        _, ca_s, cc_s, _, _ = compute_all_acfs_and_blocks(seg, K=K_bd, L_acf=K_bd, n_blocks=4)
                        cc_acc += seg.shape[0] * cc_s
                        ca_acc += seg.shape[0] * ca_s
                        wt += seg.shape[0]
                    cc_m = cc_acc / wt
                    ca_m = ca_acc / wt
                    mc, _, _ = fit_exp_decay_mr(cc_m, k_min=1, k_max=K_bd, m_bounds=(1e-4, 0.9995))
                    ma, _, _ = fit_exp_decay_mr(ca_m, k_min=1, k_max=K_bd, m_bounds=(1e-4, 0.9995))
                    bd_res[st_name][f"{win_s}s"] = {
                        "n_segs": len(sub_bouts),
                        "total_dur_s": float(wt * 0.010),
                        "tau_cross_ms": float(-0.010 / np.log(mc) * 1000.0),
                        "tau_auto_ms": float(-0.010 / np.log(ma) * 1000.0),
                        "c_cross_1": float(cc_m[1]),
                        "c_cross_60_over_1": float(cc_m[60] / cc_m[1]) if abs(cc_m[1]) > 1e-18 else 0.0,
                    }
        sess["block_demean_10ms"] = bd_res
        out["watson_sleep_wake"][tag] = sess

        # Adversarial circular time-shift test on longest Awake bout (dt=10ms):
        # preserves real single-neuron colored autocorrelations while destroying coupling!
        aw_bouts = [(b - a, float(a), float(b)) for l, a, b in zip(labels, t_start, t_stop) if str(l) == "Awake"]
        _, a_mx, b_mx = max(aw_bouts)
        X_aw = _bin_spike_list(spikes, a_mx, b_mx, 0.010)
        rng = np.random.default_rng(123)
        shifts = rng.integers(100, X_aw.shape[0] - 100, size=X_aw.shape[1])
        X_sh = np.column_stack([np.roll(X_aw[:, i], int(shifts[i])) for i in range(X_aw.shape[1])])
        out["timeshift_adversarial"][tag] = {
            "real_Awake_10ms": analyze_bouts([X_aw], dt=0.010, K=60, min_bins=300, seed=1),
            "shifted_Awake_10ms": analyze_bouts([X_sh], dt=0.010, K=60, min_bins=300, seed=2),
        }

    # 2. Steinmetz et al. 2019: Mouse spontaneous awake cortical areas
    for tag in ["steinmetz_richards", "steinmetz_cori"]:
        p = os.path.join(data_dir, f"{tag}.npz")
        if not os.path.exists(p):
            continue
        d = np.load(p, allow_pickle=True)
        spikes = _split_spikes(d["spike_times"], d["spike_times_index"])
        locs = np.array([str(x) for x in d["unit_loc"]])
        dur = float(d["dur"][0])
        sess = {}
        for area in sorted(set(locs)):
            idx = np.where(locs == area)[0]
            if len(idx) < 15:
                continue
            sp_area = [spikes[i] for i in idx]
            area_res = {}
            for dt in [0.004, 0.010, 0.040]:
                K = max(12, int(round(0.6 / dt)))
                X = _bin_spike_list(sp_area, 0.0, dur, dt)
                # Drop completely silent units
                X = X[:, X.sum(axis=0) > 0]
                ns_s = 199 if int(round(dt * 1000)) >= 10 else 0
                area_res[f"dt_{int(round(dt*1000))}ms"] = analyze_bouts([X], dt=dt, K=K, min_bins=200, n_shifts=ns_s, seed=7)
            sess[area] = area_res

            # Subsampling check on dt=10ms for the largest cortical area (and artificial time-shift control)
            if len(idx) >= 50:
                X10 = _bin_spike_list(sp_area, 0.0, dur, 0.010)
                X10 = X10[:, X10.sum(axis=0) > 0]
                rng = np.random.default_rng(999)
                sub_rows = []
                for frac in [0.2, 0.4, 0.6, 0.8, 1.0]:
                    n_s = max(10, int(round(frac * X10.shape[1])))
                    taus_c, taus_p, zs = [], [], []
                    n_sub = 10 if frac < 1.0 else 1
                    for r in range(n_sub):
                        sel = rng.choice(X10.shape[1], size=n_s, replace=False) if frac < 1.0 else np.arange(X10.shape[1])
                        res_s = analyze_bouts([X10[:, sel]], dt=0.010, K=60, min_bins=200, n_shifts=0, seed=r)
                        taus_c.append(res_s["tau_cross_ms"])
                        taus_p.append(res_s["tau_pop_ms"])
                        zs.append(res_s["Z_cross_bartlett"])
                    sub_rows.append({
                        "frac": frac, "n_units": n_s,
                        "tau_cross_mean_ms": float(np.mean(taus_c)),
                        "tau_cross_sd_ms": float(np.std(taus_c, ddof=1)) if len(taus_c) > 1 else 0.0,
                        "tau_pop_mean_ms": float(np.mean(taus_p)),
                        "Z_cross_mean": float(np.mean(zs)),
                    })
                out["subsampling_check"][f"{tag}_{area}"] = sub_rows

                # Time-shift adversarial control preserving exact real single-neuron slowness
                shifts = rng.integers(100, X10.shape[0] - 100, size=X10.shape[1])
                X10_sh = np.column_stack([np.roll(X10[:, i], int(shifts[i])) for i in range(X10.shape[1])])
                out["timeshift_adversarial"][f"{tag}_{area}"] = {
                    "real_10ms": analyze_bouts([X10], dt=0.010, K=60, min_bins=200, seed=1),
                    "shifted_10ms": analyze_bouts([X10_sh], dt=0.010, K=60, min_bins=200, seed=2),
                }
        # Also check 10s/30s/60s block-demeaned sensitivity on cortical areas of Richards/Cori (dt=10ms)
        bd_m = {}
        for area in sorted(set(locs)):
            idx = np.where(locs == area)[0]
            if len(idx) < 15:
                continue
            X10_a = _bin_spike_list([spikes[i] for i in idx], 0.0, dur, 0.010)
            X10_a = X10_a[:, X10_a.sum(axis=0) > 0]
            bd_m[area] = {}
            for win_s in [10, 30, 60]:
                wb = int(round(win_s / 0.010))
                n_seg = X10_a.shape[0] // wb
                if n_seg == 0:
                    continue
                K_bd = 60
                cc_acc = np.zeros(K_bd + 1)
                wt = 0.0
                for s_i in range(n_seg):
                    seg = X10_a[s_i * wb : (s_i + 1) * wb]
                    if seg.sum() == 0:
                        continue
                    _, _, cc_s, _, _ = compute_all_acfs_and_blocks(seg, K=K_bd, L_acf=K_bd, n_blocks=4)
                    cc_acc += seg.shape[0] * cc_s
                    wt += seg.shape[0]
                if wt > 0:
                    cc_m = cc_acc / wt
                    mc, _, _ = fit_exp_decay_mr(cc_m, k_min=1, k_max=K_bd, m_bounds=(1e-4, 0.9995))
                    bd_m[area][f"{win_s}s"] = float(-0.010 / np.log(mc) * 1000.0)
        sess["block_demean_10ms"] = bd_m
        out["steinmetz_spontaneous"][tag] = sess

    out["elapsed_s"] = time.time() - t0
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Cortical analysis done in {out['elapsed_s']:.1f}s -> {out_path}")

    # Summary print
    for tag, sess in out["watson_sleep_wake"].items():
        print(f"\n=== {tag} ===")
        for dk, sv in sess.items():
            if dk == "block_demean_10ms":
                print("  [block_demean_10ms]")
                for st_name, bd in sv.items():
                    print(f"    {st_name:7s}: " + " | ".join(f"{wk}: tau_x={wv['tau_cross_ms']:.1f}ms tau_a={wv['tau_auto_ms']:.1f}ms c60/c1={wv['c_cross_60_over_1']:.3f}" for wk, wv in bd.items()))
                continue
            print(f"  [{dk}]")
            for st_name in ["Awake", "Non-REM", "REM"]:
                if st_name in sv and "tau_cross_ms" in sv[st_name]:
                    r = sv[st_name]
                    print(f"    {st_name:7s}: dur={r['total_dur_s']:6.0f}s tau_cross={r['tau_cross_ms']:6.1f}ms (se_long={r['se_tau_cross_ms_long']}) tau_pop={r['tau_pop_ms']:6.1f}ms tau_auto={r['tau_auto_ms']:6.1f}ms Z_cr={r['Z_cross_bartlett']:+6.1f} Z_ts={r['Z_cross_timeshift_long']} Q={r['Q_cross']} Z_asym={r['Z_asym_long']} d2={r['d2_ar8_bits']:.5f}")
            if "R_Awake_vs_NREM_cross" in sv:
                print(f"    R(Aw/NR): cross={sv['R_Awake_vs_NREM_cross']:.2f} pop={sv['R_Awake_vs_NREM_pop']:.2f} auto={sv['R_Awake_vs_NREM_auto']:.2f}")

    for tag, sess in out["steinmetz_spontaneous"].items():
        print(f"\n=== {tag} ===")
        for area, av in sess.items():
            if area == "block_demean_10ms":
                continue
            r = av["dt_10ms"]
            print(f"  {area:4s} (n={r['n_units']:3d}, {r['total_dur_s']:.0f}s): tau_cross={r['tau_cross_ms']:6.1f}ms tau_pop={r['tau_pop_ms']:6.1f}ms tau_auto={r['tau_auto_ms']:6.1f}ms Z_cr={r['Z_cross_bartlett']:+6.1f} Z_ts={r['Z_cross_timeshift_long']} Q={r['Q_cross']:.3f} Z_cau={r['Z_causal_long']} Z_asym={r['Z_asym_long']} d2={r['d2_ar8_bits']:.5f}")
        print("  block_demean_10ms (tau_cross ms):", sess.get("block_demean_10ms", {}))

    print("\n=== Time-shift adversarial controls (real vs shifted, dt=10ms) ===")
    for k, v in out["timeshift_adversarial"].items():
        ks = list(v.keys())
        rr, rs = v[ks[0]], v[ks[1]]
        print(f"  {k}: real(tau_pop={rr['tau_pop_ms']:.1f}ms, d2={rr['d2_ar8_bits']:.5f}, Z_cr={rr['Z_cross_bartlett']:+.1f}) | shift(tau_pop={rs['tau_pop_ms']:.1f}ms, d2={rs['d2_ar8_bits']:.5f}, Z_cr={rs['Z_cross_bartlett']:+.1f})")


if __name__ == "__main__":
    import sys
    if "--extract" in sys.argv:
        extract_from_nwb()
    analyze_all()
