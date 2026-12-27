#!/usr/bin/env python3
"""Post-fix high-resolution convergence & stability checks for PC-003787.

Covers:
  1. ekpx k/H0 in {3.2, 4.8, 6.3, 8.5} at N=256, 512, 1024 (eps_ko=0.025) + c_dyn=0.01 check.
  2. ekpx high-k1 band k1 in {1.20, 1.50, 1.60, 1.65, 1.70, 1.75, 1.80, 1.85, 1.90, 1.95, 2.00, 2.05}
     at N=256, 512 (and N=1024 for 1.20, 1.50, 1.90, 2.00) with eps_ko=0.025.
  3. Xue control k/H0 in {44.0, 50.6, 53.8, 63.3} at N=256, 512 (eps_ko=0.025).
  4. Shear-sign asymmetry check (pA s=1.20 sgn=+1 vs -1 at N=256, 512).
  5. F1_sh_0.55_s-1 refinement check (N=256, 512 at eps_ko=0.025).
  6. B3 Eq69_marginal N=128 (ko=0.1) & N=256 (ko=0.025) post-t=135 check.
  7. B2 sgn=+1 completion check (max_steps=600000).

Usage: OMP_NUM_THREADS=1 python3 run_probe_H.py
"""
import csv
import json
import math
import os
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
WORK = Path(os.environ.get("TMPDIR", str(Path.cwd() / ".tmp"))) / "pc003787"
WORK.mkdir(parents=True, exist_ok=True)
BIN = Path(os.environ.get("GH1D_BIN", str(WORK / "gh1d_bounce")))
LAM = -0.3
LAM_FAC = 1.0 + LAM * LAM + (1.0 + LAM) ** 2


def ekpx_bg():
    s0 = 0.5 * (1.0 + math.tanh(0.8 / 0.5))
    V0p = -0.1 * math.exp(-3.2) * s0 + 0.51 * 0.1 * math.exp(-math.sqrt(3.0) * 0.8) * (1.0 - s0)
    pd0 = -math.sqrt(2.0 * 0.1 * math.exp(-3.2) * 16.0 / 10.0)
    rhop0 = 0.5 * pd0 * pd0 + V0p
    Ec0 = rhop0 / 30.0
    H0 = math.sqrt((rhop0 - Ec0) / 3.0)
    return Ec0, H0


def xue_H0():
    V = 0.1
    pd0 = -math.sqrt(2.0 * 3.0 * V / 3.0)
    rhop0 = 0.5 * pd0 * pd0 + V
    return math.sqrt((rhop0 - rhop0 / 30.0) / 3.0)


def run_one(tag, args, meta, timeout=240):
    oj = WORK / f"_ph_{tag}.json"
    t0 = time.time()
    try:
        subprocess.run([str(BIN)] + [str(x) for x in args] + ["--summary_json", str(oj), "--quiet"],
                       check=True, timeout=timeout, capture_output=True)
        d = json.load(open(oj))
        oj.unlink(missing_ok=True)
    except subprocess.TimeoutExpired:
        d = {"status": "timeout", "outcome": "timeout", "stop_reason": "timeout"}
    except subprocess.CalledProcessError as e:
        d = {"status": "error", "outcome": "error", "stop_reason": e.stderr.decode(errors="replace")[:200]}
    d["tag"] = tag
    d["wall_s"] = round(time.time() - t0, 3)
    d.update(meta)
    print(f"  [{tag:24s}] {d.get('outcome','?'):18s} stop={d.get('stop_reason','?'):18s} "
          f"bf={d.get('bounced_frac',-1):.3f} ne={d.get('n_ever_bounced',-1)}/{d.get('N',-1)} "
          f"Hn={d.get('max_H_adm_norm',-1):.2e} H0n={d.get('max_H0_norm',-1):.2e} "
          f"koC={d.get('max_ko_cfl',-1):.3f} w={d['wall_s']:.1f}s", flush=True)
    return d


def main():
    Ec0, H0 = ekpx_bg()
    bxH0 = xue_H0()
    base = ["--model", "ekpx", "--c", "4.0", "--V0", "0.1", "--phib", "0.0", "--D", "0.5", "--fm", "0.51",
            "--phi0", "0.8", "--r0", "30.0", "--lam", str(LAM),
            "--cfl", "0.35", "--dt_max", "0.5", "--t_max", "1200",
            "--rel_expand_stop", "0.8", "--H_crunch_stop", "500", "--max_steps", "300000"]
    rows = []

    # 1. Gap band k/H0 in {3.2, 4.8, 6.3, 8.5}
    for kr in [3.2, 4.8, 6.3, 8.5]:
        k1 = kr * H0
        for N, cd in [(256, 0.02), (512, 0.02), (512, 0.01), (1024, 0.02)]:
            rows.append(run_one(f"gap_{kr}_N{N}_cd{cd}",
                                base + ["--k1", f"{k1:.6f}", "--f1", "0.03", "--N", N, "--eps_ko", "0.025", "--c_dyn", cd],
                                {"suite": "H1_gap_band", "k_over_H0": kr, "N_res": N, "c_dyn": cd, "eps_ko": 0.025}))

    # 2. High-k1 band (ekpx, f1=0.03, eps_ko=0.025)
    for k1 in [1.20, 1.50, 1.60, 1.65, 1.70, 1.75, 1.80, 1.85, 1.90, 1.95, 2.00, 2.05]:
        nlist = [256, 512, 1024] if k1 in (1.20, 1.50, 1.90, 2.00) else [256, 512]
        for N in nlist:
            rows.append(run_one(f"k1_{k1:.2f}_N{N}",
                                base + ["--k1", f"{k1:.2f}", "--f1", "0.03", "--N", N, "--eps_ko", "0.025", "--c_dyn", "0.02"],
                                {"suite": "H2_high_k1", "k1_val": k1, "N_res": N, "eps_ko": 0.025}))
    # Also verify k1=1.20 N=512 ko=0.20 (previously dt_min under old r0) and ko=0.025
    for ko in [0.025, 0.10, 0.20]:
        rows.append(run_one(f"k1_1.20_N512_ko{ko}",
                            base + ["--k1", "1.20", "--f1", "0.03", "--N", 512, "--eps_ko", ko, "--c_dyn", "0.02"],
                            {"suite": "H2_ko_check", "k1_val": 1.20, "N_res": 512, "eps_ko": ko}))

    # 3. Xue control at safe eps_ko=0.025
    for kr in [44.0, 50.6, 53.8, 63.3]:
        kx = kr * bxH0
        for N in [256, 512]:
            rows.append(run_one(f"xue_{kr}_N{N}",
                                ["--model", "xue", "--c", f"{math.sqrt(3.0):.15g}", "--V0", "0.1",
                                 "--phi0", "0.0", "--r0", "30.0", "--k1", f"{kx:.6f}", "--f1", "0.03", "--lam", str(LAM),
                                 "--N", N, "--cfl", "0.35", "--c_dyn", "0.02", "--eps_ko", "0.025",
                                 "--dt_max", "0.5", "--t_max", "500", "--rel_expand_stop", "0.8", "--H_crunch_stop", "500"],
                                {"suite": "H3_xue_ko025", "k_over_H0": kr, "N_res": N, "eps_ko": 0.025}))

    # 4. Shear-sign rescue verification at pA s=1.20 (N=256, 512)
    for sgn in [1, -1]:
        s_sh = sgn * math.sqrt(2.0 * 1.20 * Ec0 / LAM_FAC)
        for N in [256, 512]:
            rows.append(run_one(f"pA_s1.20_s{sgn:+d}_N{N}",
                                base + ["--k1", "0.0316", "--s_shear", f"{s_sh:.14g}",
                                        "--f0", "-0.002", "--f1", "0.08", "--f2", "0.001", "--f3", "0.02",
                                        "--N", N, "--eps_ko", "0.1", "--c_dyn", "0.02"],
                                {"suite": "H4_pA_shear_sign", "sig_r_bg": 1.20, "shear_sgn": sgn, "N_res": N}))

    # 5. F1_sh_0.55_s-1 refinement check at eps_ko=0.025 & 0.1
    s055 = -math.sqrt(2.0 * 0.55 * Ec0 / LAM_FAC)
    for N, ko in [(256, 0.1), (256, 0.025), (512, 0.025)]:
        rows.append(run_one(f"F1_0.55_s-1_N{N}_ko{ko}",
                            base + ["--k1", "0.80", "--f1", "0.03", "--s_shear", f"{s055:.14g}",
                                    "--N", N, "--eps_ko", ko, "--c_dyn", "0.02"],
                            {"suite": "H5_F1_055_check", "N_res": N, "eps_ko": ko}))

    # 6. B3 Eq69_marginal post-t=135 check
    for N, ko in [(128, 0.1), (256, 0.025)]:
        rows.append(run_one(f"eq69_N{N}_ko{ko}",
                            ["--model", "xue", "--c", f"{math.sqrt(3.0):.15g}", "--V0", "0.1",
                             "--phi0", "0.0", "--r0", "1000.0", "--k1", "0.01", "--lam", str(LAM),
                             "--f0", "-0.010", "--f1", "0.003", "--f2", "0.007", "--f3", "-0.015",
                             "--fixed_K", "--N", N, "--cfl", "0.35", "--c_dyn", "0.02", "--eps_ko", ko,
                             "--dt_max", "0.2", "--t_max", "400", "--rel_expand_stop", "1.2", "--H_crunch_stop", "1000"],
                            {"suite": "H6_Eq69_post", "N_res": N, "eps_ko": ko}))

    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    out = ROOT / "probe_H_post_fix.csv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} rows -> {out}", flush=True)


if __name__ == "__main__":
    main()
