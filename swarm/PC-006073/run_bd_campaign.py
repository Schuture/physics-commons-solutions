#!/usr/bin/env python3
"""
Parallel (<=2 CPU cores) 3D Brownian Dynamics campaign orchestrator for PC-006073.
Runs chromatin_bd on the real mouse activated B-cell chr19 A/B sequence (GSE98119)
for active ON/OFF decomposition at fixed affinity & geometry (both passive-OFF and
forcing-ON WT calibrations), kinetic cross-link reversibility toy-model sweep with
parameter-matched no-cross-link control, cohesin loop-extrusion separation, 4x4
nonlinear perturbation Jacobians, nonlinear forward checks, and full
convergence/hysteresis tests (including N=1163 at 50 kb).
"""
import argparse
import concurrent.futures
import json
import os
import subprocess
import time
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("CHROMATIN_BD_BIN", os.path.join(BASE_DIR, "chromatin_bd"))
OUT_DIR = os.environ.get("BD_RUNS_DIR", os.path.join(os.environ.get("TMPDIR", BASE_DIR), "bd_runs"))
SEQ_100 = os.path.join(BASE_DIR, "chr19_100kb_AB.txt")
SEQ_200 = os.path.join(BASE_DIR, "chr19_200kb_AB.txt")
SEQ_50 = os.path.join(BASE_DIR, "chr19_50kb_AB.txt")


def run_one(tag: str, params: dict) -> dict:
    os.makedirs(OUT_DIR, exist_ok=True)
    out_file = os.path.join(OUT_DIR, f"{tag}.json")
    if os.path.exists(out_file):
        with open(out_file) as f:
            return json.load(f)
    cmd = [BIN]
    for k, v in params.items():
        cmd.extend([f"--{k}", str(v)])
    cmd.extend(["--out", out_file])
    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
    })
    res = subprocess.run(cmd, env=env, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"BD failed ({tag}): {res.stderr}")
    with open(out_file) as f:
        return json.load(f)


def aggregate(runs: list) -> dict:
    keys = [
        "S_AA", "S_BB", "S_comp", "S_geom", "comp2",
        "S_AA_short", "S_BB_short", "S_AA_long", "S_BB_long",
        "oe_AA", "oe_BB", "oe_AB",
        "mean_rA", "mean_rB", "dr_BA",
        "slope_short", "slope_mid", "slope_long", "extr_shoulder",
        "msd_ratio_last", "xl_frac",
    ]
    n = len(runs)
    out = {"n_reps": n}
    for k in keys:
        vals = np.array([r[k] for r in runs], dtype=np.float64)
        out[k] = float(vals.mean())
        out[k + "_sem"] = float(vals.std(ddof=1) / np.sqrt(n)) if n > 1 else 0.0
    if runs and runs[0]["msd_A"]:
        out["msd_lag_t"] = runs[0]["msd_lag_t"]
        out["msd_A_mean"] = np.mean([r["msd_A"] for r in runs], axis=0).tolist()
        out["msd_B_mean"] = np.mean([r["msd_B"] for r in runs], axis=0).tolist()
    return out


def run_batch(jobs: list, max_workers: int = 2) -> dict:
    t0 = time.time()
    grouped = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = {ex.submit(run_one, tag, p): (gkey, tag) for gkey, tag, p in jobs}
        done_cnt = 0
        for fut in concurrent.futures.as_completed(futs):
            gkey, tag = futs[fut]
            res = fut.result()
            grouped.setdefault(gkey, []).append(res)
            done_cnt += 1
            if done_cnt % 10 == 0 or done_cnt == len(jobs):
                print(f"  [{done_cnt}/{len(jobs)}] completed ({time.time()-t0:.1f}s)", flush=True)
    return {g: aggregate(rs) for g, rs in grouped.items()}


def stage_full(eA_cal: float, eB_cal: float, e_sym: float, eB_only: float, max_workers: int = 2):
    print(f"=== STAGE B: Full Converged Campaign (eA={eA_cal}, eB={eB_cal}, e_sym={e_sym}, eB_only={eB_only}) ===", flush=True)
    # Standard run: dt=0.004, eq=30000 (120 tau_B), prod=35000 (140 tau_B), total=260 tau_B (~15s/job on 2 cores)
    base = dict(seq=SEQ_100, phi=0.18, dt=0.004, eq_steps=30000, prod_steps=35000, sample_every=200, min_sep=10)
    jobs = []

    # 1. Purely active control (eps=0, Goychuk 2023 / Smrek-Kremer benchmark)
    for Ta in (0.0, 1.0, 2.5, 5.0, 8.0):
        for sd in range(1, 4):
            p = dict(base, eps_AA=0.0, eps_BB=0.0, eps_AB=0.0, Ta=Ta, tau_a=0.0, init="mixed", seed=1000 + sd)
            jobs.append((f"pure_act_Ta{Ta:.1f}", f"pure_act_Ta{Ta:.1f}_s{sd}", p))

    # 2. Calibrated Hybrid Mammalian Regime (fixed eA_cal, eB_cal, phi=0.18)
    # White-noise Ta sweep (4 reps each)
    for Ta in (0.0, 0.5, 1.0, 1.5, 2.5, 5.0, 8.0):
        for sd in range(1, 5):
            p = dict(base, eps_AA=eA_cal, eps_BB=eB_cal, eps_AB=0.0, Ta=Ta, tau_a=0.0, init="mixed", seed=2000 + sd)
            jobs.append((f"hyb_white_Ta{Ta:.1f}", f"hyb_white_Ta{Ta:.1f}_s{sd}", p))
    # Colored AOUP persistence time sweep at Ta=1.5 and Ta=3.0 (3 reps each)
    for Ta in (1.5, 3.0):
        for tau in (0.5, 2.0, 8.0):
            for sd in range(1, 4):
                p = dict(base, eps_AA=eA_cal, eps_BB=eB_cal, eps_AB=0.0, Ta=Ta, tau_a=tau, init="mixed", seed=2100 + sd)
                jobs.append((f"hyb_aoup_Ta{Ta:.1f}_tau{tau:.1f}", f"hyb_aoup_Ta{Ta:.1f}_tau{tau:.1f}_s{sd}", p))

    # 3. Symmetric passive control (eA=eB=e_sym) & B-only passive control (eA=0, eB=eB_only)
    for Ta in (0.0, 1.5, 5.0):
        for sd in range(1, 4):
            p1 = dict(base, eps_AA=e_sym, eps_BB=e_sym, eps_AB=0.0, Ta=Ta, tau_a=0.0, init="mixed", seed=2200 + sd)
            jobs.append((f"sym_hyb_Ta{Ta:.1f}", f"sym_hyb_Ta{Ta:.1f}_s{sd}", p1))
            p2 = dict(base, eps_AA=0.0, eps_BB=eB_only, eps_AB=0.0, Ta=Ta, tau_a=0.0, init="mixed", seed=2300 + sd)
            jobs.append((f"Bonly_hyb_Ta{Ta:.1f}", f"Bonly_hyb_Ta{Ta:.1f}_s{sd}", p2))

    # 4. Non-equilibrium kinetic cross-link reversibility k_off toy-model sweep
    # Expanded replicates (n=8 at k_off=0.0, 0.02, 0.1, 0.5; n=5 at 0.005) + matched xl_kon=0 control (n=8)
    for koff, nrep_xl in [(0.0, 8), (0.005, 5), (0.02, 8), (0.1, 8), (0.5, 8)]:
        for Ta in (0.0, 3.0):
            for sd in range(1, nrep_xl + 1):
                p = dict(base, eps_AA=0.0, eps_BB=0.15, eps_AB=0.0, Ta=Ta, tau_a=0.0,
                         xl_kon=0.5, xl_koff=koff, xl_k=15.0, init="mixed", seed=3000 + sd)
                jobs.append((f"xl_koff{koff:.3f}_Ta{Ta:.1f}", f"xl_koff{koff:.3f}_Ta{Ta:.1f}_s{sd}", p))
    for Ta in (0.0, 3.0):
        for sd in range(1, 9):
            p = dict(base, eps_AA=0.0, eps_BB=0.15, eps_AB=0.0, Ta=Ta, tau_a=0.0,
                     xl_kon=0.0, xl_koff=0.0, init="mixed", seed=3500 + sd)
            jobs.append((f"xl_none_Ta{Ta:.1f}", f"xl_none_Ta{Ta:.1f}_s{sd}", p))
    # Hysteresis check for permanent (koff=0) vs reversible (koff=0.5) cross-links (n=6 reps)
    for koff in (0.0, 0.5):
        for sd in range(1, 7):
            p = dict(base, eps_AA=0.0, eps_BB=0.15, eps_AB=0.0, Ta=0.0, tau_a=0.0,
                     xl_kon=0.5, xl_koff=koff, xl_k=15.0, init="segregated", seed=3100 + sd)
            jobs.append((f"xl_seg_koff{koff:.3f}_Ta0.0", f"xl_seg_koff{koff:.3f}_Ta0.0_s{sd}", p))

    # 5. Cohesin loop extrusion + Orthogonal 4x4 Nonlinear BD Jacobian around calibrated state
    # Baseline: Ta=1.5, tau_a=1.0, n_lefs=12, eps=(eA_cal, eB_cal), phi=0.18
    jac_base = dict(base, eps_AA=eA_cal, eps_BB=eB_cal, eps_AB=0.0, Ta=1.5, tau_a=1.0,
                    n_lefs=12, lef_v=0.05, lef_lambda=25.0, init="mixed")
    jac_points = {
        "jac_base": {},
        "jac_Ta_lo": {"Ta": 0.5},
        "jac_Ta_hi": {"Ta": 2.5},
        "jac_Ta_zero": {"Ta": 0.0},
        "jac_lef_zero": {"n_lefs": 0},
        "jac_lef_lo": {"n_lefs": 4},
        "jac_lef_hi": {"n_lefs": 20},
        "jac_lef_28": {"n_lefs": 28},
        "jac_eps_lo": {"eps_AA": round(0.80 * eA_cal, 4), "eps_BB": round(0.80 * eB_cal, 4)},
        "jac_eps_hi": {"eps_AA": round(1.20 * eA_cal, 4), "eps_BB": round(1.20 * eB_cal, 4)},
        "jac_phi_lo": {"phi": 0.13},
        "jac_phi_hi": {"phi": 0.23},
    }
    for jname, ov in jac_points.items():
        for sd in range(1, 5):
            p = dict(jac_base, **ov, seed=5000 + sd)
            jobs.append((jname, f"{jname}_s{sd}", p))

    # 6. Full Convergence & Hysteresis Verification (Guardrail #3)
    # 6a. Pre-segregated hysteresis checks at Ta=0 and Ta=2.5 (mixed runs are in hyb_white_Ta0.0 & 2.5)
    for Ta in (0.0, 2.5):
        for sd in range(1, 5):
            p = dict(base, eps_AA=eA_cal, eps_BB=eB_cal, eps_AB=0.0, Ta=Ta, tau_a=0.0, init="segregated", seed=6000 + sd)
            jobs.append((f"conv_hyst_seg_Ta{Ta:.1f}", f"conv_hyst_seg_Ta{Ta:.1f}_s{sd}", p))
    # 6b. Timestep convergence dt = 0.004, 0.002, 0.001 at matched physical time (eq=120, prod=140 tau_B)
    for dt_v, eq_s, pr_s, sm_s, nrep in [
        (0.004, 30000, 35000, 200, 3),
        (0.002, 60000, 70000, 400, 3),
        (0.001, 120000, 140000, 800, 2),
    ]:
        for sd in range(1, nrep + 1):
            p = dict(seq=SEQ_100, phi=0.18, eps_AA=eA_cal, eps_BB=eB_cal, eps_AB=0.0, Ta=1.5, tau_a=1.0,
                     dt=dt_v, eq_steps=eq_s, prod_steps=pr_s, sample_every=sm_s, min_sep=10, init="mixed", seed=6100 + sd)
            jobs.append((f"conv_dt{dt_v}", f"conv_dt{dt_v}_s{sd}", p))
    # 6c. Run-length convergence T -> 2T (T05=130 tau_B, T10=260 tau_B, T20=520 tau_B)
    for label, eq_s, pr_s, nrep in [("T05", 15000, 17500, 3), ("T20", 60000, 70000, 3)]:
        for sd in range(1, nrep + 1):
            p = dict(seq=SEQ_100, phi=0.18, eps_AA=eA_cal, eps_BB=eB_cal, eps_AB=0.0, Ta=1.5, tau_a=1.0,
                     dt=0.004, eq_steps=eq_s, prod_steps=pr_s, sample_every=200, min_sep=10, init="mixed", seed=6200 + sd)
            jobs.append((f"conv_len_{label}", f"conv_len_{label}_s{sd}", p))
    # 6d. System-size / resolution convergence: 200kb (N=291), 100kb (N=583, reused), 50kb (N=1163, ONE SIZE BEYOND!)
    for rlab, sq, ms, nrep in [("N291_200kb", SEQ_200, 5, 3), ("N1163_50kb", SEQ_50, 20, 2)]:
        for Ta in (0.0, 2.5):
            for sd in range(1, nrep + 1):
                p = dict(seq=sq, phi=0.18, eps_AA=eA_cal, eps_BB=eB_cal, eps_AB=0.0, Ta=Ta, tau_a=0.0,
                         dt=0.004, eq_steps=30000, prod_steps=35000, sample_every=250, min_sep=ms, init="mixed", seed=6300 + sd)
                jobs.append((f"conv_size_{rlab}_Ta{Ta:.1f}", f"conv_size_{rlab}_Ta{Ta:.1f}_s{sd}", p))
    # 6e. Contact cutoff sensitivity r_contact = 1.8, 2.4 (2.0 reused from hyb_white)
    for rc in (1.8, 2.4):
        for Ta in (0.0, 2.5):
            for sd in range(1, 3):
                p = dict(base, eps_AA=eA_cal, eps_BB=eB_cal, eps_AB=0.0, Ta=Ta, tau_a=0.0, r_contact=rc, init="mixed", seed=6400 + sd)
                jobs.append((f"conv_rc{rc:.1f}_Ta{Ta:.1f}", f"conv_rc{rc:.1f}_Ta{Ta:.1f}_s{sd}", p))

    # 7. Forcing-ON WT calibrations (refitting passive affinities with active forcing ON to match chr19 WT_24h)
    # 7a. Full forcing-ON + LEF WT baseline (eps_AA=0.41, eps_BB=0.43, Ta=1.5, tau_a=1.0, n_lefs=12, phi=0.18; n=6 reps)
    eA_on, eB_on = 0.41, 0.43
    wt_on_base = dict(base, eps_AA=eA_on, eps_BB=eB_on, eps_AB=0.0, Ta=1.5, tau_a=1.0,
                      n_lefs=12, lef_v=0.05, lef_lambda=25.0, init="mixed")
    wt_on_points = {
        "wt_on_base": {},
        "wt_on_Ta_zero": {"Ta": 0.0},
        "wt_on_Ta_lo": {"Ta": 0.5},
        "wt_on_Ta_hi": {"Ta": 2.5},
        "wt_on_lef_zero": {"n_lefs": 0},
        "wt_on_lef_lo": {"n_lefs": 4},
        "wt_on_lef_hi": {"n_lefs": 20},
        "wt_on_both_off": {"Ta": 0.0, "n_lefs": 0},
        "wt_on_eps_lo": {"eps_AA": round(0.80 * eA_on, 4), "eps_BB": round(0.80 * eB_on, 4)},
        "wt_on_eps_hi": {"eps_AA": round(1.20 * eA_on, 4), "eps_BB": round(1.20 * eB_on, 4)},
        "wt_on_phi_lo": {"phi": 0.13},
        "wt_on_phi_hi": {"phi": 0.23},
    }
    for jname, ov in wt_on_points.items():
        for sd in range(1, 7):
            p = dict(wt_on_base, **ov, seed=8000 + sd)
            jobs.append((jname, f"{jname}_s{sd}", p))
    # 7b. Forcing-ON white-noise calibration (Ta=2.5, n_lefs=0 -> eps_AA=0.72, eps_BB=0.46 matches chr19 WT S_comp=2.45)
    eA_w, eB_w = 0.72, 0.46
    for Ta in (0.0, 0.5, 1.5, 2.5, 5.0):
        for sd in range(1, 5):
            p = dict(base, eps_AA=eA_w, eps_BB=eB_w, eps_AB=0.0, Ta=Ta, tau_a=0.0, n_lefs=0, init="mixed", seed=8500 + sd)
            jobs.append((f"hyb_on_white_Ta{Ta:.1f}", f"hyb_on_white_Ta{Ta:.1f}_s{sd}", p))
    for Ta in (0.0, 2.5):
        for sd in range(1, 5):
            p = dict(base, eps_AA=eA_w, eps_BB=eB_w, eps_AB=0.0, Ta=Ta, tau_a=0.0, n_lefs=0, init="segregated", seed=8600 + sd)
            jobs.append((f"hyb_on_seg_Ta{Ta:.1f}", f"hyb_on_seg_Ta{Ta:.1f}_s{sd}", p))
    # 7c. Direct nonlinear forward checks from wt_on_base (n=6 reps each)
    for sd in range(1, 7):
        jobs.append(("fwd_eps_drop_Ta1.5", f"fwd_eps_drop_Ta1.5_s{sd}",
                     dict(wt_on_base, eps_AA=0.363, eps_BB=0.381, Ta=1.5, seed=8700 + sd)))
        jobs.append(("fwd_eps_drop_Ta0.15", f"fwd_eps_drop_Ta0.15_s{sd}",
                     dict(wt_on_base, eps_AA=0.304, eps_BB=0.319, Ta=0.15, seed=8800 + sd)))
    # 7d. Forcing-ON+LEF pre-segregated hysteresis & separate eps_AA/eps_BB 5-parameter check (n=4 reps each)
    for sd in range(1, 5):
        jobs.append(("wt_on_seg_base", f"wt_on_seg_base_s{sd}", dict(wt_on_base, init="segregated", seed=8900 + sd)))
        jobs.append(("wt_on_seg_both_off", f"wt_on_seg_both_off_s{sd}", dict(wt_on_base, Ta=0.0, n_lefs=0, init="segregated", seed=8910 + sd)))
    for jname, ov in [
        ("wt_on_epsA_lo", {"eps_AA": round(0.80 * eA_on, 4)}),
        ("wt_on_epsA_hi", {"eps_AA": round(1.20 * eA_on, 4)}),
        ("wt_on_epsB_lo", {"eps_BB": round(0.80 * eB_on, 4)}),
        ("wt_on_epsB_hi", {"eps_BB": round(1.20 * eB_on, 4)}),
    ]:
        for sd in range(1, 5):
            jobs.append((jname, f"{jname}_s{sd}", dict(wt_on_base, **ov, seed=8920 + sd)))
    # 7e. Closer-to-physiological LEF processivity check (500 kb & 1.0 Mb, n_lefs=30; n=4 reps each)
    for jname, ov in [
        ("wt_on_lef_lam5_Ta1.5", {"n_lefs": 30, "lef_lambda": 5.0, "Ta": 1.5}),
        ("wt_on_lef_lam10_Ta1.5", {"n_lefs": 30, "lef_lambda": 10.0, "Ta": 1.5}),
        ("wt_on_lef_lam5_Ta0.0", {"n_lefs": 30, "lef_lambda": 5.0, "Ta": 0.0}),
    ]:
        for sd in range(1, 5):
            jobs.append((jname, f"{jname}_s{sd}", dict(wt_on_base, **ov, seed=8950 + sd)))

    print(f"Total jobs queued: {len(jobs)} on {max_workers} CPU cores.", flush=True)
    results = run_batch(jobs, max_workers=max_workers)
    out = {
        "calibrated_params": {
            "eps_AA": eA_cal, "eps_BB": eB_cal, "eps_sym": e_sym, "eps_B_only": eB_only, "phi": 0.18,
            "forcing_on_wt_lef_eps_AA": eA_on, "forcing_on_wt_lef_eps_BB": eB_on,
            "forcing_on_white_Ta25_eps_AA": eA_w, "forcing_on_white_Ta25_eps_BB": eB_w,
        },
        "groups": results,
    }
    out_path = os.path.join(BASE_DIR, "bd_campaign_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--eA", type=float, default=0.32)
    ap.add_argument("--eB", type=float, default=0.40)
    ap.add_argument("--e_sym", type=float, default=0.36)
    ap.add_argument("--eB_only", type=float, default=0.48)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()
    stage_full(args.eA, args.eB, args.e_sym, args.eB_only, args.workers)
