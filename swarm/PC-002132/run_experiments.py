#!/usr/bin/env python3
"""Reproducible experiment driver for PC-002132:
Finite-window and size diagnostics in Brunel networks.
"""
import argparse
import json
import data_io
import os
import subprocess
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(HERE)
SIM_BIN = os.path.join(REPO_ROOT, ".tmp", "PC-002132", "brunel_sim")
TMP_DIR = os.path.join(REPO_ROOT, ".tmp", "PC-002132")
DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import avalanche_stats as avs
import analyze_runs as ar


def compile_sim():
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "brunel_sim.cpp")
    if not os.path.exists(SIM_BIN) or os.path.getmtime(src) > os.path.getmtime(SIM_BIN):
        tmp = SIM_BIN + ".new"
        cmd = ["g++", "-O3", "-march=native", "-std=c++17", "-Wall", "-Wextra", src, "-o", tmp]
        subprocess.run(cmd, check=True)
        os.replace(tmp, SIM_BIN)


def run_sim(tag, cleanup_raw=True, **kw):
    prefix = os.path.join(TMP_DIR, tag)
    cmd = [SIM_BIN, "--out_prefix", prefix]
    for k, v in kw.items():
        cmd += [f"--{k}", str(v)]
    t0 = time.time()
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    wall = time.time() - t0
    with open(prefix + "_summary.json") as f:
        meta = json.load(f)
    meta["wall_sec"] = wall
    return prefix, meta


def compact_run_record(prefix, meta, M_match=10000, n_boot_csn=60, do_surrogate=True, seed=0):
    avS = np.fromfile(prefix + "_avS.bin", dtype=np.int32)
    avT = np.fromfile(prefix + "_avT.bin", dtype=np.int32)
    rec = {"meta": meta}
    if len(avS) < 300 or meta["rate_all"] < 0.05:
        rec["skipped"] = True
        return rec
    rec["skipped"] = False
    mid = len(avS) // 2
    rec["stationarity"] = {
        "rate_all_h2_h1": meta["rate_all_h2"] / max(1e-12, meta["rate_all_h1"]),
        "rate_rec_h2_h1": meta["rate_rec_h2"] / max(1e-12, meta["rate_rec_h1"]),
        "cv_rec_h1": meta["cv_rec_h1"], "cv_rec_h2": meta["cv_rec_h2"],
        "S_q99_h1": float(np.percentile(avS[:mid], 99)),
        "S_q99_h2": float(np.percentile(avS[mid:], 99)),
        "T_q99_h1": float(np.percentile(avT[:mid], 99)),
        "T_q99_h2": float(np.percentile(avT[mid:], 99)),
    }
    # Check dt_bin / dt_sim ratio!
    rec["dt_bin_over_dt"] = meta["dt_bin"] / meta["dt"] if np.isfinite(meta["dt_bin"]) else np.nan
    for nm, arr in [("S", avS), ("T", avT)]:
        mq = avs.matched_quantiles(arr, M=M_match, n_sub=20, seed=seed)
        csn = avs.csn_select_xmin(arr, min_tail=min(500, max(100, len(arr) // 10)))
        cmp_csn = avs.compare_distributions(arr, xmin=csn["xmin"]) if csn else {}
        p_csn = np.nan
        if csn and n_boot_csn > 0:
            tail = arr[arr >= csn["xmin"]]
            if len(tail) > 15000:
                rng = np.random.default_rng(seed)
                tail_s = tail[rng.choice(len(tail), 15000, replace=False)]
                f_s = avs.fit_discrete_pl(tail_s, xmin=csn["xmin"])
                p_csn = avs.csn_bootstrap_pvalue(tail_s, csn["xmin"], f_s["alpha"], f_s["ks"],
                                                 n_boot=n_boot_csn, seed=seed)
            else:
                p_csn = avs.csn_bootstrap_pvalue(tail, csn["xmin"], csn["alpha"], csn["ks"],
                                                 n_boot=n_boot_csn, seed=seed)
        cmp_x2 = avs.compare_distributions(arr, xmin=2)
        cmp_x3 = avs.compare_distributions(arr, xmin=3)
        w2_03 = avs.find_pl_window(arr, xmin=2, ks_thresh=0.03)
        w2_05 = avs.find_pl_window(arr, xmin=2, ks_thresh=0.05)
        w3_03 = avs.find_pl_window(arr, xmin=3, ks_thresh=0.03)
        c, pdf, mc, sl = avs.local_log_slope(arr, n_bins=16)
        rec[nm] = {
            "matched_q": mq,
            "raw_q": {
                "q50": float(np.percentile(arr, 50)),
                "q90": float(np.percentile(arr, 90)),
                "q95": float(np.percentile(arr, 95)),
                "q99": float(np.percentile(arr, 99)),
                "q999": float(np.percentile(arr, 99.9)),
                "q9999": float(np.percentile(arr, 99.99)) if len(arr) >= 10000 else np.nan,
                "max": float(np.max(arr)),
                "mean": float(np.mean(arr)),
            },
            "csn_best": csn,
            "csn_p_boot": p_csn,
            "cmp_csn": cmp_csn,
            "cmp_x2": cmp_x2,
            "cmp_x3": cmp_x3,
            "win_x2_ks03": w2_03,
            "win_x2_ks05": w2_05,
            "win_x3_ks03": w3_03,
            "local_slope": {"centers": c, "pdf": pdf, "mid_c": mc, "slopes": sl},
        }
    t_q99 = int(np.percentile(avT, 99))
    t_q995 = int(np.percentile(avT, 99.5))
    t_xc = rec["T"]["cmp_x2"].get("tpl_xc", np.nan)
    t_hi_main = max(10, min(t_q995, int(t_xc) if (np.isfinite(t_xc) and 10 <= t_xc < 1e5) else t_q995))
    rec["crackling_main"] = avs.crackling_test(avS, avT, t_min=2, t_max=t_hi_main, min_cnt=15, n_boot=250, seed=seed)
    rec["crackling_bulk_2_20"] = avs.crackling_test(avS, avT, t_min=2, t_max=max(8, min(20, t_q99)), min_cnt=15, n_boot=200, seed=seed)
    rec["crackling_mid"] = avs.crackling_test(avS, avT, t_min=4, t_max=max(12, t_q995), min_cnt=15, n_boot=200, seed=seed)
    rec["crackling_full_q995"] = avs.crackling_test(avS, avT, t_min=2, t_max=max(10, t_q995), min_cnt=15, n_boot=200, seed=seed)
    # Strip big arrays in secondary crackling dicts
    for k in ["crackling_bulk_2_20", "crackling_mid", "crackling_full_q995"]:
        rec[k].pop("T_vals", None); rec[k].pop("mean_S", None); rec[k].pop("cnt_S", None)

    pop_all_path = prefix + "_pop_all.bin"
    if os.path.exists(pop_all_path):
        pop_all = np.fromfile(pop_all_path, dtype=np.uint32)
        pa = ar.analyze_psd_and_ac(pop_all, meta["dt_pop"])
        rec["psd_all"] = {k: v for k, v in pa.items() if k not in ("ac_lags_ms", "ac_vals")}
        rec["ac_sample"] = {"lags": pa.get("ac_lags_ms", []), "vals": pa.get("ac_vals", [])}
        # Save rate distribution quantiles for slow-rate theory test!
        lam_norm = pop_all.astype(np.float64) / max(1e-12, float(np.mean(pop_all)))
        rec["pop_rate_quantiles"] = {
            "q10": float(np.percentile(lam_norm, 10)),
            "q50": float(np.percentile(lam_norm, 50)),
            "q90": float(np.percentile(lam_norm, 90)),
            "q99": float(np.percentile(lam_norm, 99)),
            "max": float(np.max(lam_norm)),
            "cv": float(np.std(lam_norm)),
            "skew": float(np.mean((lam_norm - 1.0) ** 3) / (np.std(lam_norm) ** 3 + 1e-12)),
            "frac_zero": float(np.mean(pop_all == 0)),
        }
        if do_surrogate:
            scale = meta["n_rec"] / float(meta["N"])
            surS, surT, sur_dt = avs.inhomogeneous_poisson_surrogate(pop_all * scale, meta["dt_pop"], seed=seed + 101)
            if len(surS) >= 500:
                s_crk = avs.crackling_test(surS, surT, t_min=2, t_max=max(10, int(np.percentile(surT, 99.5))), min_cnt=25, n_boot=150, seed=seed)
                s_crk.pop("T_vals", None); s_crk.pop("mean_S", None); s_crk.pop("cnt_S", None)
                rec["surrogate"] = {
                    "n_av": int(len(surS)), "dt_bin": float(sur_dt),
                    "S_mq": avs.matched_quantiles(surS, M=M_match, n_sub=15, seed=seed),
                    "T_mq": avs.matched_quantiles(surT, M=M_match, n_sub=15, seed=seed),
                    "S_tpl": avs.fit_discrete_tpl(surS, xmin=2),
                    "T_tpl": avs.fit_discrete_tpl(surT, xmin=2),
                    "S_win_ks03": avs.find_pl_window(surS, xmin=2, ks_thresh=0.03),
                    "T_win_ks03": avs.find_pl_window(surT, xmin=2, ks_thresh=0.03),
                    "crackling": s_crk,
                }
            # Also homogeneous Poisson control matched to mean rate!
            mean_arr = np.full_like(pop_all, float(np.mean(pop_all)) * scale, dtype=np.float64)
            hpS, hpT, hp_dt = avs.inhomogeneous_poisson_surrogate(mean_arr, meta["dt_pop"], seed=seed + 202)
            if len(hpS) >= 500:
                rec["homog_poisson"] = {
                    "n_av": int(len(hpS)),
                    "S_mq": avs.matched_quantiles(hpS, M=M_match, n_sub=10, seed=seed),
                    "T_mq": avs.matched_quantiles(hpT, M=M_match, n_sub=10, seed=seed),
                    "S_tpl": avs.fit_discrete_tpl(hpS, xmin=2),
                    "T_tpl": avs.fit_discrete_tpl(hpT, xmin=2),
                }
    spk_path = prefix + "_rec_spikes.bin"
    if os.path.exists(spk_path):
        spks = np.fromfile(spk_path, dtype=np.float64)
        rec["shape_collapse"] = ar.shape_collapse_error(spks, meta["dt_bin"],
                                                        T_range=(8, max(20, min(60, t_q99))))
    return rec


def cleanup_prefix(prefix):
    for suf in ["_avS.bin", "_avT.bin", "_pop_all.bin", "_pop_rec.bin", "_rec_spikes.bin", "_cells.bin", "_summary.json"]:
        p = prefix + suf
        if os.path.exists(p):
            os.remove(p)


def map_configs():
    """The 28 original settings, in phase_map.json order. Units are mV and ms."""
    return [
        # (group, N, CE, g, eta, J, D, dt, T_rec, frac)
        # Group 1: CE=1000, J=0.1. The last setting uses D=1.8.
        ("canon", 5000, 1000, 4.2, 0.85, 0.1, 1.5, 0.1, 20000, 0.1),
        ("canon", 5000, 1000, 4.5, 0.85, 0.1, 1.5, 0.1, 25000, 0.1),
        ("canon", 5000, 1000, 4.5, 0.90, 0.1, 1.5, 0.1, 20000, 0.1),
        ("canon", 5000, 1000, 5.0, 0.88, 0.1, 1.5, 0.1, 25000, 0.1),
        ("canon", 5000, 1000, 5.0, 0.90, 0.1, 1.5, 0.1, 25000, 0.1),
        ("canon", 5000, 1000, 5.0, 1.00, 0.1, 1.5, 0.1, 15000, 0.1),
        ("canon", 5000, 1000, 5.0, 1.20, 0.1, 1.5, 0.05, 10000, 0.1),
        ("canon", 5000, 1000, 5.0, 1.50, 0.1, 1.5, 0.05, 8000, 0.1),
        ("canon", 5000, 1000, 6.0, 0.90, 0.1, 1.5, 0.1, 25000, 0.1),
        ("canon", 5000, 1000, 8.0, 0.90, 0.1, 1.5, 0.1, 30000, 0.1),
        ("canon", 5000, 1000, 6.0, 4.00, 0.1, 1.5, 0.05, 6000, 0.05),
        ("canon", 5000, 1000, 8.0, 3.00, 0.1, 1.8, 0.05, 8000, 0.05),
        # Group 2: (CE=400, J=0.2, D=1.8) sweep over (g, eta)
        ("c400", 5000, 400, 4.5, 0.80, 0.2, 1.8, 0.05, 18000, 0.1),
        ("c400", 5000, 400, 5.0, 0.80, 0.2, 1.8, 0.05, 18000, 0.1),
        ("c400", 5000, 400, 6.0, 0.80, 0.2, 1.8, 0.05, 18000, 0.1),
        ("c400", 5000, 400, 8.0, 0.80, 0.2, 1.8, 0.05, 20000, 0.1),
        ("c400", 5000, 400, 10.0, 0.80, 0.2, 1.8, 0.05, 22000, 0.1),
        ("c400", 5000, 400, 5.0, 0.75, 0.2, 1.8, 0.05, 25000, 0.1),
        ("c400", 5000, 400, 5.0, 0.90, 0.2, 1.8, 0.05, 15000, 0.1),
        ("c400", 5000, 400, 5.0, 1.00, 0.2, 1.8, 0.05, 10000, 0.1),
        ("c400", 5000, 400, 5.0, 1.50, 0.2, 1.8, 0.05, 6000, 0.05),
        # Group 3: Vary J and D at g=5.0, eta=0.80 (CE=400)
        ("varyJ", 5000, 400, 5.0, 0.80, 0.1, 1.8, 0.05, 25000, 0.1),
        ("varyJ", 5000, 400, 5.0, 0.80, 0.4, 1.8, 0.05, 15000, 0.1),
        ("varyJ", 5000, 400, 5.0, 0.80, 0.8, 1.8, 0.05, 12000, 0.1),
        ("varyD", 5000, 400, 5.0, 0.80, 0.2, 0.8, 0.05, 18000, 0.1),
        ("varyD", 5000, 400, 5.0, 0.80, 0.2, 2.5, 0.05, 18000, 0.1),
        ("varyD", 5000, 400, 5.0, 0.80, 0.2, 4.0, 0.05, 18000, 0.1),
        # Group 4: Touboul & Destexhe (2017) N=1000 comparison (CE=80, J=0.2, D=1.8)
        ("td17", 1000, 80, 5.0, 0.90, 0.2, 1.8, 0.05, 30000, 0.5),
    ]


def stage_map():
    """Original single-seed survey, including controls."""
    configs = map_configs()
    results = []
    for idx, (grp, N, CE, g, eta, J, D, dt, T_rec, frac) in enumerate(configs):
        tag = f"map_{idx}_{grp}_g{g}_e{eta}_J{J}_D{D}"
        prefix, meta = run_sim(tag, N=N, CE=CE, g=g, eta=eta, J=J, D=D, dt=dt,
                               T_warm=1500, T_rec=T_rec, frac=frac, seed=1,
                               dt_pop=0.5, save_pop=1, save_spikes=0, jitter=1)
        rec = compact_run_record(prefix, meta, M_match=5000, n_boot_csn=40, do_surrogate=True, seed=idx)
        rec["group"] = grp
        cleanup_prefix(prefix)
        results.append(rec)
        if not rec["skipped"]:
            m = rec["meta"]
            ws = rec["S"]["win_x2_ks03"]; wt = rec["T"]["win_x2_ks03"]
            ts = rec["S"]["cmp_x2"]; tt = rec["T"]["cmp_x2"]
            ck = rec["crackling_main"]
            print(f"[{idx+1:2d}/{len(configs)}] {grp:5s} g={g:4.1f} e={eta:.2f} J={J} D={D} | "
                  f"r={m['rate_all']:5.2f} cv={m['cv_rec']:.2f} chi={m['chi']:.3f} f1={m['fano1_all']:5.1f} sil={m['silent1_all']:.2f} "
                  f"S[{ws['decades_ks']:.2f}/{ws['decades_strict']:.2f}d a={ts['tpl_alpha']:.2f} xc={ts['tpl_xc']:6.0f}] "
                  f"T[{wt['decades_ks']:.2f}/{wt['decades_strict']:.2f}d a={tt['tpl_alpha']:.2f} xc={tt['tpl_xc']:5.1f}] "
                  f"g={ck.get('gamma_wls', np.nan):.2f} pred={ck.get('gamma_pred', np.nan):.2f} ok={ck.get('consistent_95')} ({m['wall_sec']:.1f}s)",
                  flush=True)
        else:
            print(f"[{idx+1:2d}/{len(configs)}] {grp:5s} g={g} e={eta} SKIPPED rate={rec['meta']['rate_all']:.3f}", flush=True)
        with open(os.path.join(DATA_DIR, "phase_map.json"), "w") as f:
            data_io.dump(results, f, indent=1)


def stage_fss(fresh=False):
    """Stage 2: Finite-size scaling at fixed sampling fraction f with bin width = mean recorded ISI."""
    print("=== STAGE: FSS ===")
    # The bin/step ratios are measured per run. Family names are historical labels.
    families = [
        # 1. Low drive (fixed CE=400, J=0.2, D=1.8, g=4.5, eta=0.80, maxRe=1.20*) — up to N=64000!
        ("SI_slow_c400_g45_e080", 400, 0.0, 4.5, 0.80, 0.2, 1.8, 0.05, [
            (2000,  40000, 0.05, [1, 2]),
            (4000,  25000, 0.05, [1, 2]),
            (8000,  18000, 0.05, [1, 2]),
            (16000, 12000, 0.05, [1, 2]),
            (32000,  8000, 0.025, [1]),
            (64000,  6000, 0.025, [1]),
        ]),
        # 2. Strong coupling (fixed CE=400, J=0.4, D=1.8, g=5.0, eta=0.80, maxRe=1.04*) — up to N=64000!
        #    Note: r ~ 6.7 Hz, so f=0.02 keeps dt_bin >= 0.116 ms at N=64000 (dt_bin/dt ~ 5.8 at dt=0.02)
        ("SI_slow_c400_g5_e080_J04", 400, 0.0, 5.0, 0.80, 0.4, 1.8, 0.02, [
            (2000,  35000, 0.05, [1, 2]),
            (4000,  22000, 0.05, [1, 2]),
            (8000,  15000, 0.05, [1, 2]),
            (16000, 10000, 0.05, [1, 2]),
            (32000,  7000, 0.025, [1]),
            (64000,  5000, 0.02, [1]),
        ]),
        # 3. Canonical low drive (fixed CE=1000, J=0.1, D=1.5, g=4.5, eta=0.85, maxRe=1.16*)
        ("SI_slow_canon_g45_e085", 1000, 0.0, 4.5, 0.85, 0.1, 1.5, 0.05, [
            (2000,  40000, 0.05, [1, 2]),
            (4000,  25000, 0.05, [1, 2]),
            (8000,  18000, 0.05, [1, 2]),
            (16000, 12000, 0.05, [1]),
            (32000,  8000, 0.05, [1]),
        ]),
        # 4. Canonical Brunel Fig 8D near-boundary SI_slow (fixed CE=1000, J=0.1, D=1.5, g=4.5, eta=0.90, maxRe=1.03*)
        ("SI_slow_canon_g45_e090", 1000, 0.0, 4.5, 0.90, 0.1, 1.5, 0.05, [
            (2000,  20000, 0.05, [1, 2]),
            (4000,  14000, 0.05, [1, 2]),
            (8000,  10000, 0.05, [1]),
            (16000,  7000, 0.025, [1]),
            (32000,  5000, 0.025, [1]),
        ]),
        # 5. Touboul & Destexhe (2017) FIXED-EPSILON eps=0.1 (diffusion gain crosses one between N=5000 and N=8000)
        ("TD17_fixed_eps_g5_e090", -1, 0.1, 5.0, 0.90, 0.2, 1.8, 0.05, [
            (1000,  40000, 0.05, [1, 2]),
            (2000,  25000, 0.05, [1, 2]),
            (4000,  16000, 0.05, [1, 2]),
            (8000,  10000, 0.025, [1]),
            (16000,  6000, 0.025, [1]),
        ]),
        # 6. High drive, canonical Brunel Fig 8B (fixed CE=1000, J=0.1, D=1.5, g=6.0, eta=4.0, maxRe=1.12*, ~188 Hz)
        ("SI_fast_canon_g6_e40", 1000, 0.0, 6.0, 4.0, 0.1, 1.5, 0.005, [
            (2500,  16000, 0.05, [1]),
            (5000,  10000, 0.05, [1]),
            (10000,  6000, 0.025, [1]),
            (20000,  4000, 0.025, [1]),
        ]),
        # 7. AI control (fixed CE=1000, J=0.1, D=1.5, g=5.0, eta=1.5, maxRe=0.72)
        ("AI_canon_g5_e15", 1000, 0.0, 5.0, 1.5, 0.1, 1.5, 0.01, [
            (2500,  12000, 0.05, [1]),
            (5000,   8000, 0.05, [1]),
            (10000,  5000, 0.025, [1]),
            (20000,  4000, 0.025, [1]),
        ]),
    ]
    out_path = os.path.join(DATA_DIR, "fss_results.json")
    hist_dir = os.path.join(DATA_DIR, "fss_histograms")
    os.makedirs(hist_dir, exist_ok=True)
    all_res = {}
    if not fresh and os.path.exists(out_path):
        with open(out_path) as f:
            all_res = json.load(f)
    for fname, CE, eps, g, eta, J, D, frac, schedule in families:
        if fname in all_res and len(all_res[fname]) >= sum(len(x[3]) for x in schedule):
            print(f"Skipping completed {fname}")
            continue
        fres = []
        for N, T_rec, dt, seeds in schedule:
            for sd in seeds:
                tag = f"fss_{fname}_N{N}_s{sd}"
                kw = dict(N=N, g=g, eta=eta, J=J, D=D, dt=dt,
                          T_warm=2000, T_rec=T_rec, frac=frac, seed=sd,
                          dt_pop=0.2, save_pop=1, save_spikes=(1 if (sd == 1 and N in (4000, 8000, 16000)) else 0), jitter=1)
                if CE > 0:
                    kw["CE"] = CE
                else:
                    kw["eps"] = eps
                prefix, meta = run_sim(tag, **kw)
                # Save compact exact histograms (seed=1) for plotting PDFs/CDFs
                if sd == 1:
                    avS = np.fromfile(prefix + "_avS.bin", dtype=np.int32)
                    avT = np.fromfile(prefix + "_avT.bin", dtype=np.int32)
                    su, sc = np.unique(avS, return_counts=True)
                    tu, tc = np.unique(avT, return_counts=True)
                    np.savez_compressed(os.path.join(hist_dir, f"{fname}_N{N}.npz"),
                                        S_vals=su, S_cnts=sc, T_vals=tu, T_cnts=tc)
                rec = compact_run_record(prefix, meta, M_match=8000, n_boot_csn=60, do_surrogate=True, seed=sd)
                cleanup_prefix(prefix)
                fres.append(rec)
                m = rec["meta"]
                if not rec["skipped"]:
                    ws = rec["S"]["win_x2_ks03"]; wt = rec["T"]["win_x2_ks03"]
                    sq = rec["S"]["matched_q"]; tq = rec["T"]["matched_q"]
                    ts = rec["S"]["cmp_x2"]; tt = rec["T"]["cmp_x2"]
                    ck = rec["crackling_main"]
                    msl_S = min(rec["S"]["local_slope"]["slopes"]) if rec["S"]["local_slope"]["slopes"] else np.nan
                    msl_T = min(rec["T"]["local_slope"]["slopes"]) if rec["T"]["local_slope"]["slopes"] else np.nan
                    print(f"[{fname}] N={N:5d} s={sd} | r={m['rate_all']:5.2f} cv={m['cv_rec']:.2f} chi={m['chi']:.3f} "
                          f"dtB/dt={rec['dt_bin_over_dt']:4.1f} n={m['n_av']:6d} | "
                          f"S[q999={sq['q999']:6.0f} xc={ts['tpl_xc']:6.0f} w={ws['decades_ks']:.2f}/{ws['decades_strict']:.2f}d minSl={msl_S:+.2f}] "
                          f"T[q999={tq['q999']:5.1f} xc={tt['tpl_xc']:5.1f} w={wt['decades_ks']:.2f}/{wt['decades_strict']:.2f}d minSl={msl_T:+.2f}] "
                          f"g={ck.get('gamma_wls', np.nan):.2f} p={ck.get('gamma_pred', np.nan):.2f} ok={ck.get('consistent_95')} ({m['wall_sec']:.1f}s)",
                          flush=True)
                else:
                    print(f"[{fname}] N={N:5d} s={sd} SKIPPED", flush=True)
        all_res[fname] = fres
        with open(out_path, "w") as f:
            data_io.dump(all_res, f, indent=1)


def stage_checks():
    """Stage 3: dt convergence, jitter, sampling fraction f, bin-width ratio, and post-pulse diagnostics."""
    print("=== STAGE: CHECKS ===")
    out = {"dt_conv": [], "jitter": [], "frac_sens": [], "bin_mult": [], "relaxation": []}

    # 1. dt convergence on primary SI_slow (N=8000, CE=400, g=5.0, eta=0.80, J=0.2, D=1.8, f=0.05)
    for dt in [0.1, 0.05, 0.025, 0.0125]:
        tag = f"chk_dt_{dt}"
        prefix, meta = run_sim(tag, N=8000, CE=400, g=5.0, eta=0.80, J=0.2, D=1.8,
                               dt=dt, T_warm=2000, T_rec=25000, frac=0.05, seed=1,
                               dt_pop=0.5, save_pop=1, jitter=1)
        rec = compact_run_record(prefix, meta, M_match=8000, n_boot_csn=40, do_surrogate=False, seed=1)
        cleanup_prefix(prefix)
        out["dt_conv"].append(rec)
        print(f"dt={dt:6.4f}: r={meta['rate_all']:.3f} cv={meta['cv_rec']:.3f} chi={meta['chi']:.3f} "
              f"S_xc={rec['S']['cmp_x2']['tpl_xc']:.1f} T_xc={rec['T']['cmp_x2']['tpl_xc']:.2f} "
              f"S_q999={rec['S']['matched_q']['q999']:.1f} T_q999={rec['T']['matched_q']['q999']:.1f} "
              f"g={rec['crackling_main'].get('gamma_wls', np.nan):.3f}", flush=True)

    # 2. jitter=0 vs 1 at dt=0.05
    for jit in [0, 1]:
        tag = f"chk_jit_{jit}"
        prefix, meta = run_sim(tag, N=16000, CE=400, g=5.0, eta=0.80, J=0.2, D=1.8,
                               dt=0.05, T_warm=2000, T_rec=20000, frac=0.05, seed=1, jitter=jit)
        rec = compact_run_record(prefix, meta, M_match=8000, n_boot_csn=0, do_surrogate=False, seed=1)
        cleanup_prefix(prefix)
        out["jitter"].append(rec)
        print(f"jitter={jit} (N=16000, dt_bin/dt={rec['dt_bin_over_dt']:.1f}): S_q999={rec['S']['matched_q']['q999']:.1f} T_q999={rec['T']['matched_q']['q999']:.1f}", flush=True)

    # 3. Sampling fraction sensitivity at N=8000 (CE=400, g=5.0, eta=0.80, J=0.2, D=1.8)
    for frac in [0.02, 0.05, 0.1, 0.25, 0.5, 1.0]:
        dt = 0.025 if frac >= 0.25 else 0.05
        tag = f"chk_frac_{frac}"
        prefix, meta = run_sim(tag, N=8000, CE=400, g=5.0, eta=0.80, J=0.2, D=1.8,
                               dt=dt, T_warm=2000, T_rec=20000, frac=frac, seed=1, jitter=1)
        rec = compact_run_record(prefix, meta, M_match=5000, n_boot_csn=0, do_surrogate=False, seed=1)
        cleanup_prefix(prefix)
        out["frac_sens"].append(rec)
        print(f"frac={frac:.2f}: dt_bin={meta['dt_bin']:.4f}ms S_q999={rec['S']['matched_q']['q999']:.1f} "
              f"S_xc={rec['S']['cmp_x2']['tpl_xc']:.1f} T_xc={rec['T']['cmp_x2']['tpl_xc']:.2f} "
              f"S_win={rec['S']['win_x2_ks03']['decades_ks']:.2f}d T_win={rec['T']['win_x2_ks03']['decades_ks']:.2f}d", flush=True)

    # 4. Bin-width multiplier check at N=8000
    base_dt_bin = out["frac_sens"][1]["meta"]["dt_bin"]
    for mult in [0.5, 1.0, 2.0, 4.0]:
        tag = f"chk_bmult_{mult}"
        prefix, meta = run_sim(tag, N=8000, CE=400, g=5.0, eta=0.80, J=0.2, D=1.8,
                               dt=0.05, T_warm=2000, T_rec=25000, frac=0.05, seed=1,
                               dt_bin_override=base_dt_bin * mult, jitter=1)
        rec = compact_run_record(prefix, meta, M_match=5000, n_boot_csn=0, do_surrogate=False, seed=1)
        cleanup_prefix(prefix)
        rec["bin_mult"] = mult
        out["bin_mult"].append(rec)
        print(f"bin_mult={mult:.1f} (dt_bin={meta['dt_bin']:.3f}ms): S_a={rec['S']['cmp_x2']['tpl_alpha']:.3f} S_xc={rec['S']['cmp_x2']['tpl_xc']:.1f} "
              f"T_a={rec['T']['cmp_x2']['tpl_alpha']:.3f} T_xc={rec['T']['cmp_x2']['tpl_xc']:.2f}", flush=True)

    # 5. Post-pulse descriptive statistics. First silence is not a decay time.
    pert_pts = [
        ("SI_deep_g5_e080", 400, 5.0, 0.80, 0.2, 1.8),
        ("SI_deep_g8_e080", 400, 8.0, 0.80, 0.2, 1.8),
        ("SI_deep_g45_e085", 1000, 4.5, 0.85, 0.1, 1.5),
        ("SI_near_g45_e090", 1000, 4.5, 0.90, 0.1, 1.5),
        ("AI_g5_e15", 1000, 5.0, 1.50, 0.1, 1.5),
    ]
    for pname, CE, g, eta, J, D in pert_pts:
        # Eight trials with additive eta increment 1.5 for 50 ms
        rel_times = []
        sil_after = []
        pre_rates, post_traces = [], []
        for tr in range(8):
            tag = f"chk_rel_{pname}_{tr}"
            prefix, meta = run_sim(tag, N=5000, CE=CE, g=g, eta=eta, J=J, D=D,
                                   dt=0.05, T_warm=1500, T_rec=2000, frac=0.1, seed=100 + tr,
                                   dt_pop=0.5, save_pop=1, perturb_t=1000.0, perturb_dur=50.0, perturb_deta=1.5)
            pop = np.fromfile(prefix + "_pop_all.bin", dtype=np.uint32).astype(np.float64)
            cleanup_prefix(prefix)
            # Perturbation ends at t = 1050 ms -> index 2100
            pre = pop[400:2000]
            post = pop[2100:2400]  # 150 ms after end
            pre_rates.append(float(np.mean(pre)))
            post_traces.append(post)
            zeros = np.where(post == 0)[0]
            if len(zeros) > 0:
                rel_times.append(float(zeros[0] * 0.5))
        mean_post = np.mean(post_traces, axis=0)
        mean_pre = float(np.mean(pre_rates))
        std_pre = float(np.std(mean_post[-100:])) + 1e-6
        # Time for trial-averaged population rate to settle back within 2*std_pre of mean_pre (for 10 consecutive ms = 20 bins)
        t_settle = 150.0
        for i in range(len(mean_post) - 20):
            if np.all(np.abs(mean_post[i:i + 20] - mean_pre) <= max(2.0 * std_pre, 0.25 * mean_pre)):
                t_settle = i * 0.5
                break
        out["relaxation"].append({
            "name": pname, "g": g, "eta": eta, "CE": CE,
            "mean_first_silence_ms": float(np.mean(rel_times)) if rel_times else None,
            "n_with_silence": len(rel_times),
            "t_settle_ms": float(t_settle),
            "pre_mean_pop_per_05ms": mean_pre,
            "post_0_30ms": mean_post[:60].tolist(),
        })
        print(f"relax {pname:18s}: first_silence={np.mean(rel_times) if rel_times else np.nan:.2f}ms ({len(rel_times)}/8) settle={t_settle:.1f}ms", flush=True)

    with open(os.path.join(DATA_DIR, "checks.json"), "w") as f:
        data_io.dump(out, f, indent=1)


def stage_theory():
    """Stage 4: diffusion-model crossing diagnostics on the historical grids."""
    import exact_theory as et
    out = {"hopf_c1000_D15": [], "hopf_c400_D18": [], "fixed_eps_drift": []}
    for g in [4.2, 4.5, 5.0, 5.5, 6.0, 8.0, 10.0]:
        for eta in [0.80, 0.85, 0.88, 0.90, 0.95, 1.00, 1.20, 1.50, 2.00, 3.00, 4.00]:
            r = et.brunel_linear_stability(g, eta, C_E=1000, J=0.1, D=0.0015)
            out["hopf_c1000_D15"].append({"g": g, "eta": eta, **r})
    for g in [4.5, 5.0, 6.0, 8.0, 10.0]:
        for eta in [0.75, 0.80, 0.85, 0.90, 1.00, 1.20, 1.50, 2.00]:
            r = et.brunel_linear_stability(g, eta, C_E=400, J=0.2, D=0.0018)
            out["hopf_c400_D18"].append({"g": g, "eta": eta, **r})
    for N in [1000, 2000, 4000, 5000, 8000, 12500, 16000, 20000]:
        CE = int(round(0.08 * N))
        r = et.brunel_linear_stability(5.0, 0.90, C_E=CE, J=0.2, D=0.0018)
        out["fixed_eps_drift"].append({"N": N, "CE": CE, **r})
    with open(os.path.join(DATA_DIR, "theory_hopf.json"), "w") as f:
        data_io.dump(out, f, indent=1)
    print("Saved theory_hopf.json")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["map", "fss", "checks", "theory", "all"], required=True)
    ap.add_argument("--fresh", action="store_true", help="Rebuild every FSS family")
    args = ap.parse_args()
    compile_sim()
    if args.stage in ("theory", "all"):
        stage_theory()
    if args.stage in ("map", "all"):
        stage_map()
    if args.stage in ("fss", "all"):
        stage_fss(fresh=args.fresh)
    if args.stage in ("checks", "all"):
        stage_checks()
