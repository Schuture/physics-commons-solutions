#!/usr/bin/env python3
"""
Deterministic finite-strain-rate (FSR) power-spectrum & flow-curve runner for PC-006011.

Runs epm_dynamic.cpp (--mode fsr) across all 6 model families
(inst_u, inst_p, diff_u, diff_p, kv_u, ball_u) at L=256 and
gdot in {3e-4, 1e-3, 3e-3, 1e-2, 3e-2} with explicit, uniform settings:
    --nu2 0.70 --DT 4.0 --tau_kv 1.0 --cT 2.0 --dt 0.2 --spec_dt 0.4 --seed 12345

Computes Hamming-windowed temporal power spectra S_A(omega) of the plastic
power dissipation A(t) (following Clemmer, Salerno & Robbins, PRE 103, 042606, 2021),
log-bins them into the compact input table data/power_spectra.tsv, and optionally
prints the full command manifest for regenerating data/fsr_flowcurves.tsv.
"""
import argparse
import concurrent.futures
import os
import subprocess
import time
import numpy as np

FAMILIES = [
    ("inst_u", "inst", 0.0),
    ("inst_p", "inst", 0.5),
    ("diff_u", "diff", 0.0),
    ("diff_p", "diff", 0.5),
    ("kv_u",   "kv",   0.0),
    ("ball_u", "ball", 0.0),
]

# (gdot_tag, gdot, fsr_warm, fsr_meas)
SPEC_RATES = [
    ("3e-4", 3e-4, 1.5,  4.5),
    ("1e-3", 1e-3, 2.0,  6.0),
    ("3e-3", 3e-3, 3.0, 10.0),
    ("1e-2", 1e-2, 4.0, 15.0),
    ("3e-2", 3e-2, 5.0, 25.0),
]


def compute_binned_spectrum(ts_fn, L, gdot, n_seg=4, bins_per_dec=8, min_cnt=2):
    """Compute one-sided Welch Hamming-windowed PSD S_A(omega) and log-bin in omega."""
    t_list, a_list = [], []
    with open(ts_fn) as f:
        f.readline()
        for line in f:
            p = line.split()
            if len(p) >= 3:
                t_list.append(float(p[0]))
                a_list.append(float(p[2]))
    t = np.asarray(t_list, dtype=np.float64)
    a = np.asarray(a_list, dtype=np.float64)
    n = len(a)
    if n < 64:
        return []
    dt_s = float(np.median(np.diff(t)))
    if n_seg <= 1:
        a0 = a - np.mean(a)
        win = np.hamming(n)
        w_norm = np.sum(win * win)
        ft = np.fft.rfft(a0 * win)
        omega = 2.0 * np.pi * np.fft.rfftfreq(n, d=dt_s)
        psd = (dt_s / w_norm) * (ft.real**2 + ft.imag**2)
    else:
        seg = int(2 * n / (n_seg + 1))
        hop = seg // 2
        win = np.hamming(seg)
        w_norm = np.sum(win * win)
        ps_acc = None
        k = 0
        for s0 in range(0, n - seg + 1, hop):
            sa = a[s0:s0 + seg] - np.mean(a[s0:s0 + seg])
            ft = np.fft.rfft(sa * win)
            p1 = (dt_s / w_norm) * (ft.real**2 + ft.imag**2)
            ps_acc = p1 if ps_acc is None else (ps_acc + p1)
            k += 1
        omega = 2.0 * np.pi * np.fft.rfftfreq(seg, d=dt_s)
        psd = ps_acc / max(k, 1)

    m = (omega > 0.0) & (psd > 0.0)
    om = omega[m]
    ps = psd[m]
    if len(om) < 8:
        return []

    lo = np.log10(om[0])
    hi = np.log10(om[-1])
    nb = max(8, int(np.ceil((hi - lo) * bins_per_dec)))
    edges = np.logspace(lo, hi, nb + 1)

    rows = []
    for i in range(nb):
        sel = (om >= edges[i]) & (om < edges[i + 1] if i < nb - 1 else om <= edges[i + 1])
        cnt = int(np.sum(sel))
        if cnt >= min_cnt:
            om_mid = float(np.exp(np.mean(np.log(om[sel]))))
            sa_mean = float(np.mean(ps[sel]))
            sa_norm = sa_mean / (float(L * L) * gdot)
            rows.append((om_mid, sa_mean, sa_norm, cnt))
    return rows


def run_one(args):
    binp, workdir, fam, prop, eta, L, gtag, gdot, warm, meas, seed, force, use_seed_subdir = args
    run_dir = os.path.join(workdir, f"s{seed}") if use_seed_subdir else workdir
    os.makedirs(run_dir, exist_ok=True)
    tag = f"{fam}_L{L}_g{gtag}"
    outp = os.path.join(run_dir, tag)
    ts_fn = outp + "_ts.tsv"
    fsr_fn = outp + "_fsr.tsv"
    need = force or (not os.path.exists(ts_fn)) or (not os.path.exists(fsr_fn))
    cmd = [
        binp,
        "--mode", "fsr",
        "--prop", prop,
        "--L", str(L),
        "--nu2", "0.70",
        "--DT", "4.0",
        "--tau_kv", "1.0",
        "--cT", "2.0",
        "--dt", "0.2",
        "--eta", f"{eta:g}",
        "--gdot", f"{gdot:g}",
        "--fsr_warm", f"{warm:g}",
        "--fsr_meas", f"{meas:g}",
        "--spec_dt", "0.4",
        "--seed", str(seed),
        "--out", outp,
    ]
    t0 = time.time()
    if need:
        subprocess.run(cmd, check=True)
    elapsed = time.time() - t0
    with open(fsr_fn) as f:
        f.readline()
        p = f.readline().strip().split("\t")
    mean_sig, se_sig, std_sig = float(p[9]), float(p[10]), float(p[11])
    bins = compute_binned_spectrum(ts_fn, L, gdot)
    print(
        f"[FSR-SPEC] s{seed:<5d} {tag:18s} ({elapsed:5.1f}s{' cached' if not need else ''}) "
        f"sig={mean_sig:.5f}+-{se_sig:.5f} bins={len(bins)}",
        flush=True,
    )
    return dict(family=fam, prop=prop, eta=eta, L=L, gdot=gdot, seed=seed,
                mean_sig=mean_sig, se_sig=se_sig, std_sig=std_sig, bins=bins)


def main():
    ap = argparse.ArgumentParser(description="Regenerate PC-006011 FSR power spectra at L=256.")
    ap.add_argument("--binary", default="./epm_dynamic")
    ap.add_argument("--cpp", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "epm_dynamic.cpp"))
    ap.add_argument("--workdir", default="./_fsr_spec_raw")
    ap.add_argument("--data-dir", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data"))
    ap.add_argument("--L", type=int, default=256)
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--seeds", default="", help="Optional comma-separated seed list (overrides --seed)")
    ap.add_argument("--families", default="", help="Optional comma-separated subset of model families")
    ap.add_argument(
        "--preset",
        choices=["", "multiseed", "sizecheck"],
        default="",
        help="Use 'multiseed' for data/power_spectra_multiseed.tsv or 'sizecheck' for L=128 (4-seed) diff_p",
    )
    ap.add_argument("--out-name", default="power_spectra.tsv", help="Output TSV filename inside --data-dir")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    os.makedirs(os.path.dirname(os.path.abspath(args.binary)), exist_ok=True)
    os.makedirs(args.workdir, exist_ok=True)
    os.makedirs(args.data_dir, exist_ok=True)

    if not os.path.exists(args.binary):
        compiled = False
        for lib_arg in ["-lfftw3", "/lib/x86_64-linux-gnu/libfftw3.so.3"]:
            cmd = ["g++", "-O3", "-std=c++20", "-march=native", args.cpp, lib_arg, "-lm", "-o", args.binary]
            if subprocess.run(cmd, stderr=subprocess.DEVNULL).returncode == 0:
                print("Compiled:", " ".join(cmd), flush=True)
                compiled = True
                break
        if not compiled:
            raise RuntimeError("Failed to compile epm_dynamic.cpp with libfftw3")

    jobs = []
    if args.preset == "sizecheck":
        use_seed_subdir = True
        out_name = "power_spectra_size_check.tsv" if args.out_name == "power_spectra.tsv" else args.out_name
        for seed in [12345, 1, 2, 3]:
            for gtag, gdot, warm, meas in SPEC_RATES:
                jobs.append((args.binary, os.path.join(args.workdir, "L128"), "diff_p", "diff", 0.5, 128, gtag, gdot, warm, meas, seed, args.force, True))
        jobs.sort(key=lambda j: (j[5] ** 2) / j[7], reverse=True)
        t0 = time.time()
        results = []
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
            for res in ex.map(run_one, jobs):
                results.append(res)
        results.sort(key=lambda r: (r["L"], 0 if r["seed"] == 12345 else 1, r["seed"], r["gdot"]))
        spec_path = os.path.join(args.data_dir, out_name)
        n_rows = 0
        with open(spec_path, "w") as f:
            f.write("family\tL\tgdot\tomega\tS_A\tS_A_norm\tn_modes\tseed\n")
            for res in results:
                for om, sa, san, cnt in res["bins"]:
                    f.write(f"{res['family']}\t{res['L']}\t{res['gdot']:g}\t{om:.8g}\t{sa:.8g}\t{san:.8g}\t{cnt}\t{res['seed']}\n")
                    n_rows += 1
        print(f"Wrote {spec_path} ({n_rows} binned points) in {time.time() - t0:.1f}s", flush=True)
        return

    if args.preset == "multiseed":
        fam_seed_pairs = [
            (fam, prop, eta, [1, 2, 3, 4, 5, 6, 7] if fam == "diff_p" else [1, 2, 3])
            for fam, prop, eta in FAMILIES
        ]
        use_seed_subdir = True
        out_name = "power_spectra_multiseed.tsv" if args.out_name == "power_spectra.tsv" else args.out_name
    else:
        if args.seeds.strip():
            seeds = [int(x.strip()) for x in args.seeds.split(",") if x.strip()]
            use_seed_subdir = True
        else:
            seeds = [args.seed]
            use_seed_subdir = False
        if args.families.strip():
            fam_set = {x.strip() for x in args.families.split(",") if x.strip()}
            fams = [f for f in FAMILIES if f[0] in fam_set]
        else:
            fams = list(FAMILIES)
        fam_seed_pairs = [(fam, prop, eta, seeds) for fam, prop, eta in fams]
        out_name = args.out_name

    for fam, prop, eta, slist in fam_seed_pairs:
        for seed in slist:
            for gtag, gdot, warm, meas in SPEC_RATES:
                jobs.append((args.binary, args.workdir, fam, prop, eta, args.L, gtag, gdot, warm, meas, seed, args.force, use_seed_subdir))

    # Schedule slowest (lowest gdot) first
    jobs.sort(key=lambda j: (j[7], 0 if j[3] != "inst" else 1, j[10]))

    t0 = time.time()
    out_map = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(run_one, j) for j in jobs]
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            out_map[(res["seed"], res["family"], res["gdot"])] = res

    spec_path = os.path.join(args.data_dir, out_name)
    n_rows = 0
    with open(spec_path, "w") as f:
        f.write("family\tL\tgdot\tomega\tS_A\tS_A_norm\tn_modes\tseed\n")
        for fam, _, _, slist in fam_seed_pairs:
            for seed in slist:
                for _, gdot, _, _ in SPEC_RATES:
                    res = out_map[(seed, fam, gdot)]
                    for om, sa, san, cnt in res["bins"]:
                        f.write(f"{fam}\t{args.L}\t{gdot:g}\t{om:.8g}\t{sa:.8g}\t{san:.8g}\t{cnt}\t{seed}\n")
                        n_rows += 1
    print(f"Wrote {spec_path} ({n_rows} binned points) in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
