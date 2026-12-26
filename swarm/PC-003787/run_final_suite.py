#!/usr/bin/env python3
"""Final quantitative threshold & 4-resolution convergence suite for PC-003787.

Produces:
  - probe_F_exact_thresholds.csv
  - convergence.csv
  - flagship_ekpx_grad_wl.csv, flagship_ekpx_phoenix_wl.csv, flagship_ekpx_shear_wl.csv
  - (Also records pre-turnaround Eq69 check and two-mode test.)

Uses at most 3 parallel workers (OMP/CPU safe).
Usage: python3 run_final_suite.py
"""
import concurrent.futures
import csv
import json
import math
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
WORK = ROOT.parent.parent / ".tmp" / "pc003787"
WORK.mkdir(parents=True, exist_ok=True)
BIN = WORK / "gh1d_bounce"
MAX_WORKERS = 3
LAM = -0.3
LAM_FAC = 1.0 + LAM * LAM + (1.0 + LAM) ** 2


def ekpx_bg(c=4.0, cm=math.sqrt(3.0), V0=0.1, phib=0.0, D=0.5, fm=0.51, phi0=0.8, r0=30.0):
    V1 = fm * V0 * math.exp((cm - c) * phib)
    th = math.tanh((phi0 - phib) / D)
    s = 0.5 * (1.0 + th)
    V = -V0 * math.exp(-c * phi0) * s + V1 * math.exp(-cm * phi0) * (1.0 - s)
    Vek = V0 * math.exp(-c * phi0)
    pd0 = -math.sqrt(2.0 * Vek * c * c / (c * c - 6.0))
    rhop0 = 0.5 * pd0 * pd0 + V
    Echi0_abs = rhop0 / r0
    H0 = -math.sqrt((rhop0 - Echi0_abs) / 3.0)
    return dict(V=V, pd0=pd0, rhop0=rhop0, Echi0_abs=Echi0_abs, H0=H0)


def xue_bg(V0=0.1, c=math.sqrt(3.0), phi0=0.0, r0=30.0):
    V = V0 * math.exp(-c * phi0)
    pd0 = -math.sqrt(2.0 * c * c * V / (6.0 - c * c))
    rhop0 = 0.5 * pd0 * pd0 + V
    Echi0_abs = rhop0 / r0
    H0 = -math.sqrt((rhop0 - Echi0_abs) / 3.0)
    return dict(V=V, pd0=pd0, rhop0=rhop0, Echi0_abs=Echi0_abs, H0=H0)


def run_one(tag, args_list, timeout=240):
    out_j = WORK / f"_f_{tag}.json"
    cmd = [str(BIN)] + [str(x) for x in args_list] + ["--summary_json", str(out_j), "--quiet"]
    t0 = time.time()
    try:
        subprocess.run(cmd, check=True, timeout=timeout, capture_output=True)
        d = json.load(open(out_j))
    except subprocess.TimeoutExpired:
        d = {"status": "timeout", "outcome": "timeout", "stop_reason": "timeout"}
    except subprocess.CalledProcessError as e:
        err = e.stderr.decode(errors="replace").strip().replace("\n", " ")[:240]
        d = {"status": "error", "outcome": "error", "stop_reason": err}
    d["tag"] = tag
    d["wall_s"] = round(time.time() - t0, 3)
    if out_j.exists():
        out_j.unlink()
    return d


def write_csv(path, rows):
    keys = []
    for r in rows:
        for k in r.keys():
            if k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print(f"Wrote {len(rows)} rows -> {path}", flush=True)


def run_batch(jobs, path):
    rows = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {ex.submit(run_one, t, a): (t, m) for t, a, m in jobs}
        for fut in concurrent.futures.as_completed(futs):
            t, m = futs[fut]
            d = fut.result()
            d.update(m)
            rows.append(d)
            print(f"  [{t:26s}] {d.get('outcome','?'):15s} bf={d.get('bounced_frac',-1):.3f} "
                  f"Nekp={d.get('N_ekp_glob',-1):.2f} s_i={d.get('init_sig_Echi_max',-1):.3f} "
                  f"gp={d.get('init_gphi_Echi_max',-1):.2e}->{d.get('b_pk_gphi_max',-1):.2e} "
                  f"R3={d.get('init_R3_Echi_max',-1):.2e}->{d.get('b_pk_R3_max',-1):.2e} "
                  f"b_s1={d.get('b_s1_sig_max',-1)} c_s1={d.get('c_s1_sig_min',-1)} "
                  f"Hn={d.get('max_H_adm_norm',-1):.2e} w={d.get('wall_s',-1):.1f}s", flush=True)
    rows.sort(key=lambda r: r["tag"])
    write_csv(path, rows)
    return rows


def main():
    bg = ekpx_bg(4.0, math.sqrt(3.0), 0.1, 0.0, 0.5, 0.51, 0.8, 30.0)
    bx = xue_bg(0.1, math.sqrt(3.0), 0.0, 30.0)
    base = ["--model", "ekpx", "--c", 4.0, "--V0", 0.1, "--phib", 0.0, "--D", 0.5, "--fm", 0.51,
            "--phi0", 0.8, "--r0", 30.0, "--lam", LAM,
            "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1,
            "--dt_max", 0.5, "--t_max", 1200, "--rel_expand_stop", 0.8, "--H_crunch_stop", 500, "--max_steps", 200000]

    # ========== PROBE F: EXACT THRESHOLDS ==========
    print("\n================ PROBE F: EXACT THRESHOLDS ================", flush=True)
    jobs_F = []

    # F1: Shear scan at strongly inhomogeneous, ekpyrotically smoothed background (k1=0.80, f1=0.03)
    for sig_r in [0.0, 0.20, 0.40, 0.55, 0.65, 0.75, 0.85, 0.95, 1.05, 1.20]:
        for sgn in ([1.0] if sig_r == 0.0 else [1.0, -1.0]):
            s_sh = sgn * math.sqrt(2.0 * sig_r * bg["Echi0_abs"] / LAM_FAC)
            extra = []
            if sig_r == 0.85 and sgn == 1.0:
                extra = ["--snapshot_worldline_csv", ROOT / "flagship_ekpx_shear_wl.csv"]
            jobs_F.append((f"F1_sh_{sig_r:.2f}_s{int(sgn):+d}",
                           base + ["--k1", 0.80, "--f1", 0.03, "--s_shear", f"{s_sh:.14g}"] + extra,
                           {"suite": "F1_shear_smoothed", "sig_r_bg": sig_r, "shear_sgn": int(sgn)}))

    # F2: Matched k1/|H0| scan at f1=0.03 comparing ekpx (N_ekp~1.5) vs xue (N_ekp=0)
    # Use eps_ko=0.025 uniformly so fine-dx high-k runs have minimal dissipation.
    k_rels = [1.0, 1.6, 2.4, 3.2, 4.8, 6.3, 8.5, 9.5, 11.1, 15.8, 25.3, 38.0, 44.0, 50.6, 53.8, 63.3]
    base_f2 = [x for i, x in enumerate(base) if x != "--eps_ko" and (i == 0 or base[i - 1] != "--eps_ko")] + ["--eps_ko", "0.025"]
    for kr in k_rels:
        ke = kr * abs(bg["H0"])
        extra = ["--snapshot_worldline_csv", ROOT / "flagship_ekpx_grad_wl.csv"] if kr == 25.3 else []
        jobs_F.append((f"F2_ekpx_kH{kr:04.1f}",
                       base_f2 + ["--k1", f"{ke:.6f}", "--f1", 0.03] + extra,
                       {"suite": "F2_ekpx_vs_xue", "series": "ekpx", "k_over_H0": kr}))
        kx = kr * abs(bx["H0"])
        jobs_F.append((f"F2_xue_kH{kr:04.1f}",
                       ["--model", "xue", "--c", f"{math.sqrt(3):.15g}", "--V0", 0.1, "--phi0", 0.0, "--r0", 30.0,
                        "--k1", f"{kx:.6f}", "--f1", 0.03, "--lam", LAM,
                        "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.025,
                        "--dt_max", 0.5, "--t_max", 500, "--rel_expand_stop", 0.8, "--H_crunch_stop", 500],
                       {"suite": "F2_ekpx_vs_xue", "series": "xue", "k_over_H0": kr}))

    # F3: Ghost gradient f3 scan at k1=0.0316 (sharp test of momentum-constraint shear = |Echi|)
    for f3 in [0.20, 0.40, 0.60, 0.70, 0.75, 0.78, 0.80, 0.82, 0.85]:
        jobs_F.append((f"F3_k03_f3_{f3:.2f}",
                       base + ["--k1", 0.0316, "--f3", f3],
                       {"suite": "F3_ghost_grad_k03", "f3_val": f3}))
    # Also ghost-velocity mixed phoenix flagship (small CSV in submission/PC-003787)
    s025 = math.sqrt(2.0 * 0.25 * bg["Echi0_abs"] / LAM_FAC)
    jobs_F.append(("F3_flagship_phoenix",
                   base + ["--k1", 0.0316, "--s_shear", f"{s025:.14g}", "--f2", 0.008,
                           "--snapshot_worldline_csv", ROOT / "flagship_ekpx_phoenix_wl.csv"],
                   {"suite": "F3_flagship_phoenix", "sig_r_bg": 0.25, "f2_val": 0.008}))

    # F4: Ekpyrotic duration N_ekp sweep at matched k/H0=15.8, f1=0.03
    for p0, r0_p in [(0.6, 30.0), (0.8, 30.0), (1.0, 30.0), (1.2, 20.0)]:
        bp = ekpx_bg(4.0, math.sqrt(3.0), 0.1, 0.0, 0.5, 0.51, p0, r0_p)
        kp = 15.8 * abs(bp["H0"])
        jobs_F.append((f"F4_nekp_p{p0:.1f}",
                       ["--model", "ekpx", "--c", 4.0, "--V0", 0.1, "--phib", 0.0, "--D", 0.5, "--fm", 0.51,
                        "--phi0", p0, "--r0", r0_p, "--k1", f"{kp:.6f}", "--f1", 0.03, "--lam", LAM,
                        "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1,
                        "--dt_max", 0.5, "--t_max", 1200, "--rel_expand_stop", 0.8, "--H_crunch_stop", 500],
                       {"suite": "F4_Nekp_sweep", "phi0_val": p0, "r0_val": r0_p, "k_over_H0": 15.8}))
    # F4: r0 sweep at fixed phi0=0.8, k/H0=15.8, f1=0.03
    for r0_p in [10.0, 20.0, 30.0, 60.0, 100.0]:
        bp = ekpx_bg(4.0, math.sqrt(3.0), 0.1, 0.0, 0.5, 0.51, 0.8, r0_p)
        kp = 15.8 * abs(bp["H0"])
        jobs_F.append((f"F4_r0_{int(r0_p):03d}",
                       ["--model", "ekpx", "--c", 4.0, "--V0", 0.1, "--phib", 0.0, "--D", 0.5, "--fm", 0.51,
                        "--phi0", 0.8, "--r0", r0_p, "--k1", f"{kp:.6f}", "--f1", 0.03, "--lam", LAM,
                        "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1,
                        "--dt_max", 0.5, "--t_max", 1500, "--rel_expand_stop", 0.8, "--H_crunch_stop", 500],
                       {"suite": "F4_r0_sweep", "r0_val": r0_p, "k_over_H0": 15.8}))

    # F5: Two-mode asymmetric test + Xue Eq69 pre-turnaround check (t_max=134.8)
    jobs_F.append(("F5_twomode_pass",
                   base + ["--k1", 0.50, "--k2_mult", 2, "--f1", 0.025, "--g1", 0.012, "--f3", 0.05, "--g3", 0.02, "--d2", 0.7],
                   {"suite": "F5_twomode"}))
    jobs_F.append(("F5_twomode_shear_mix",
                   base + ["--k1", 0.50, "--k2_mult", 2, "--f1", 0.025, "--g1", 0.012, "--f2", 0.008, "--s_shear", f"{s025:.14g}", "--d2", 0.7],
                   {"suite": "F5_twomode"}))
    jobs_F.append(("F5_Eq69_pre_turn",
                   ["--model", "xue", "--c", f"{math.sqrt(3):.15g}", "--V0", 0.1, "--phi0", 0.0, "--r0", 1000.0,
                    "--k1", 0.01, "--lam", LAM, "--f0", -0.010, "--f1", 0.003, "--f2", 0.007, "--f3", -0.015,
                    "--fixed_K", "--N", 256, "--cfl", 0.35, "--c_dyn", 0.02, "--eps_ko", 0.1,
                    "--dt_max", 0.2, "--t_max", 134.8, "--rel_expand_stop", 5.0, "--H_crunch_stop", 1000],
                   {"suite": "F5_Eq69_pre_turn"}))

    run_batch(jobs_F, ROOT / "probe_F_exact_thresholds.csv")

    # ========== CONVERGENCE & BISECTIONS ==========
    print("\n================ CONVERGENCE & BISECTIONS ================", flush=True)
    jobs_C = []
    s030 = math.sqrt(2.0 * 0.30 * bg["Echi0_abs"] / LAM_FAC)
    base_noN = [x for i, x in enumerate(base) if x != "--N" and (i == 0 or base[i - 1] != "--N")]

    # 1) 4-resolution: flagship smoothed strong-gradient + shear global bounce
    for N in [128, 256, 512, 1024]:
        jobs_C.append((f"C1_glob_N{N}",
                       base_noN + ["--k1", 0.80, "--f1", 0.03, "--s_shear", f"{s030:.14g}", "--N", N],
                       {"suite": "C1_res_global", "N_res": N, "c_dyn": 0.02, "eps_ko": 0.1, "n_per": 1}))

    # 2) 4-resolution: flagship mixed/phoenix (ghost velocity modulation + shear)
    for N in [128, 256, 512, 1024]:
        jobs_C.append((f"C2_mix_N{N}",
                       base_noN + ["--k1", 0.0316, "--s_shear", f"{s025:.14g}", "--f2", 0.008, "--N", N],
                       {"suite": "C2_res_mixed", "N_res": N, "c_dyn": 0.02, "eps_ko": 0.1, "n_per": 1}))

    # 3) Time-step / CFL halving on C1 at N=256
    for cdyn, cfl in [(0.04, 0.4), (0.02, 0.35), (0.01, 0.2), (0.005, 0.1)]:
        b_t = [x for i, x in enumerate(base_noN) if x not in ("--cfl", "--c_dyn") and (i == 0 or base_noN[i - 1] not in ("--cfl", "--c_dyn"))]
        jobs_C.append((f"C3_dt_{cdyn}",
                       b_t + ["--k1", 0.80, "--f1", 0.03, "--s_shear", f"{s030:.14g}", "--N", 256, "--cfl", cfl, "--c_dyn", cdyn],
                       {"suite": "C3_dt_halving", "N_res": 256, "c_dyn": cdyn, "cfl": cfl, "eps_ko": 0.1, "n_per": 1}))

    # 4) KO dissipation sensitivity on C1 & C2 at N=256
    b_ko = [x for i, x in enumerate(base_noN) if x != "--eps_ko" and (i == 0 or base_noN[i - 1] != "--eps_ko")]
    for ko in [0.025, 0.05, 0.1, 0.2]:
        jobs_C.append((f"C4_glob_ko{ko}",
                       b_ko + ["--k1", 0.80, "--f1", 0.03, "--s_shear", f"{s030:.14g}", "--N", 256, "--eps_ko", ko],
                       {"suite": "C4_ko_global", "N_res": 256, "c_dyn": 0.02, "eps_ko": ko, "n_per": 1}))
        jobs_C.append((f"C4_mix_ko{ko}",
                       b_ko + ["--k1", 0.0316, "--s_shear", f"{s025:.14g}", "--f2", 0.008, "--N", 256, "--eps_ko", ko],
                       {"suite": "C4_ko_mixed", "N_res": 256, "c_dyn": 0.02, "eps_ko": ko, "n_per": 1}))

    # 5) Domain-size check (n_periods=1 vs 2 at identical dx)
    for nper, N in [(1, 256), (2, 512)]:
        jobs_C.append((f"C5_dom_p{nper}",
                       base_noN + ["--k1", 0.80, "--f1", 0.03, "--s_shear", f"{s030:.14g}", "--N", N, "--n_periods", nper],
                       {"suite": "C5_domain_size", "N_res": N, "c_dyn": 0.02, "eps_ko": 0.1, "n_per": nper}))

    rows_C = run_batch(jobs_C, WORK / "_conv_runs.csv")

    # 6) 4-resolution critical bisections:
    #    (a) shear threshold sig_r_bg at k1=0.80, f1=0.03 (sgn=+1)
    #    (b) ghost gradient threshold f3_crit at k1=0.0316
    #    (c) upper strong-gradient k1_crit at f1=0.03
    bis_rows = []
    for N in [128, 256, 512, 1024]:
        # (a) shear
        lo, hi = 0.05, 1.35
        for it in range(12):
            mid = 0.5 * (lo + hi)
            s_sh = math.sqrt(2.0 * mid * bg["Echi0_abs"] / LAM_FAC)
            d = run_one(f"ba_N{N}_{it}", base_noN + ["--k1", 0.80, "--f1", 0.03, "--s_shear", f"{s_sh:.14g}", "--N", N])
            if d["outcome"] == "global_bounce":
                lo = mid
            else:
                hi = mid
        print(f"  BIS_SHEAR (k1=0.80,f1=0.03) N={N:4d}: sig_r_bg in [{lo:.6f}, {hi:.6f}] (last_Hn={d.get('max_H_adm_norm',-1):.2e})", flush=True)
        bis_rows.append({"suite": "C6_bisect_shear", "tag": f"bis_shear_N{N}", "N_res": N,
                         "val_lo": lo, "val_hi": hi, "val_mid": 0.5 * (lo + hi)})
        # (b) ghost grad f3 (all-ever-bounced threshold; unpinned bracket [0.40, 0.65])
        lo, hi = 0.40, 0.65
        for it in range(12):
            mid = 0.5 * (lo + hi)
            d = run_one(f"bb_N{N}_{it}", base_noN + ["--k1", 0.0316, "--f3", f"{mid:.12g}", "--N", N, "--rel_expand_stop", 1.5])
            if d["n_ever_bounced"] == N:
                lo = mid
            else:
                hi = mid
        print(f"  BIS_F3    (k1=0.0316,ever)  N={N:4d}: f3_crit  in [{lo:.6f}, {hi:.6f}] (s_i~{LAM_FAC*(0.5*(lo+hi))**2:.4f})", flush=True)
        bis_rows.append({"suite": "C7_bisect_f3", "tag": f"bis_f3_N{N}", "N_res": N,
                         "val_lo": lo, "val_hi": hi, "val_mid": 0.5 * (lo + hi)})
        # (c) upper k1 at f1=0.03 (eps_ko=0.025, bracket [1.85, 2.05] spanning bounce->mixed->collapse)
        b_k1 = [x for i, x in enumerate(base_noN) if x != "--eps_ko" and (i == 0 or base_noN[i - 1] != "--eps_ko")] + ["--eps_ko", "0.025"]
        lo, hi = 1.85, 2.05
        for it in range(10):
            mid = 0.5 * (lo + hi)
            d = run_one(f"bc_N{N}_{it}", b_k1 + ["--k1", f"{mid:.12g}", "--f1", 0.03, "--N", N])
            if d["outcome"] == "global_bounce":
                lo = mid
            else:
                hi = mid
        print(f"  BIS_K1HI  (f1=0.03,ko025)   N={N:4d}: k1_crit  in [{lo:.6f}, {hi:.6f}] (last_out={d['outcome']} Hn={d.get('max_H_adm_norm',-1):.2e})", flush=True)
        bis_rows.append({"suite": "C8_bisect_k1hi", "tag": f"bis_k1hi_N{N}", "N_res": N,
                         "val_lo": lo, "val_hi": hi, "val_mid": 0.5 * (lo + hi)})

    write_csv(ROOT / "convergence.csv", rows_C + bis_rows)


if __name__ == "__main__":
    main()
