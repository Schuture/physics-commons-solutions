#!/usr/bin/env python3
"""Parallel resumable driver for hs_swap production sweeps (PC-009294)."""
import argparse, json, os, subprocess, time
from concurrent.futures import ProcessPoolExecutor, as_completed


def run_one(task):
    exe, args, meta_path = task
    if os.path.exists(meta_path):
        try:
            with open(meta_path) as f:
                m = json.load(f)
            if "Z_lin" in m and m.get("max_plane_err", 1.0) < 1e-9:
                return f"SKIP {os.path.basename(meta_path)}", 0.0
        except Exception:
            pass
    t0 = time.time()
    p = subprocess.run([exe] + args, capture_output=True, text=True)
    dt = time.time() - t0
    if p.returncode != 0:
        return f"FAIL {os.path.basename(meta_path)} (rc={p.returncode}): {p.stderr.strip()[:200]}", dt
    return f"OK ({dt:.1f}s) {p.stdout.strip()}", dt


def build_tasks(stage, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    exe = os.path.abspath("./.tmp/glass-frag/hs_swap")
    tasks = []

    def add(tag, N, phi, fR, fP, eq, tune, prod, seeds, pswap=0.20, dist="power3", extra=None):
        for s in seeds:
            pref = os.path.join(out_dir, f"{tag}_N{N}_{dist}_fR{fR:.2f}_fP{fP:.2f}_phi{phi:.4f}_s{s}")
            args = [
                "--N", str(N), "--phi", f"{phi:.5f}",
                "--fR", f"{fR:.4f}", "--fP", f"{fP:.4f}",
                "--pswap", f"{pswap:.4f}", "--dist", dist,
                "--eq", str(eq), "--tune", str(tune), "--prod", str(prod),
                "--seed", str(s), "--k1", "6.2831853", "--k2", "7.3",
                "--out", pref,
            ]
            if extra:
                args += extra
            tasks.append((exe, args, pref + "_meta.json"))

    if stage == "prod_main":
        # Push all 4 primary rules cleanly to log10(tau_alpha) ~ 5.5 - 6.0+ (N=512, power3, delta=0.23)
        # (0, 0): unrestricted swap
        add("prd", 512, 0.580, 0.0, 0.0, 40000, 5000, 200000, [10, 11])
        add("prd", 512, 0.600, 0.0, 0.0, 80000, 5000, 450000, [10, 11, 12])
        add("prd", 512, 0.615, 0.0, 0.0, 120000, 5000, 850000, [10, 11, 12])
        add("prd", 512, 0.628, 0.0, 0.0, 200000, 5000, 1500000, [10, 11, 12])
        add("prd", 512, 0.638, 0.0, 0.0, 300000, 5000, 2200000, [10, 11, 12])
        # (0, 0.5): 50% planar-restricted + swap
        add("prd", 512, 0.550, 0.0, 0.5, 40000, 5000, 200000, [10, 11])
        add("prd", 512, 0.570, 0.0, 0.5, 60000, 5000, 450000, [10, 11, 12])
        add("prd", 512, 0.585, 0.0, 0.5, 100000, 5000, 1000000, [10, 11, 12])
        add("prd", 512, 0.595, 0.0, 0.5, 150000, 5000, 1800000, [10, 11, 12])
        # (0, 0.8): 80% planar-restricted + swap
        add("prd", 512, 0.530, 0.0, 0.8, 40000, 5000, 200000, [10, 11])
        add("prd", 512, 0.548, 0.0, 0.8, 60000, 5000, 450000, [10, 11, 12])
        add("prd", 512, 0.562, 0.0, 0.8, 100000, 5000, 1000000, [10, 11, 12])
        add("prd", 512, 0.572, 0.0, 0.8, 120000, 5000, 1800000, [10, 11, 12])
        # (1, 0): normal dynamics (no swaps)
        add("prd", 512, 0.550, 1.0, 0.0, 40000, 5000, 200000, [10, 11])
        add("prd", 512, 0.568, 1.0, 0.0, 60000, 5000, 450000, [10, 11, 12])
        add("prd", 512, 0.580, 1.0, 0.0, 100000, 5000, 900000, [10, 11, 12])
        add("prd", 512, 0.589, 1.0, 0.0, 120000, 5000, 1800000, [10, 11, 12])

    elif stage == "prod_controls":
        # 1) Matched-phi_g control (f_R=0.63, f_P=0.0) matching (0, 0.5)
        for phi, eq, prod, ns in [
            (0.470, 20000, 40000, 2), (0.505, 20000, 80000, 2),
            (0.535, 30000, 150000, 2), (0.555, 50000, 350000, 3),
            (0.572, 80000, 700000, 3), (0.586, 100000, 1400000, 3),
            (0.596, 150000, 2000000, 2),
        ]:
            add("ctl", 512, phi, 0.63, 0.0, eq, 5000, prod, list(range(20, 20 + ns)))

        # 2) Normal dynamics WITH planar constraint: (1.0, 0.5) vs (1.0, 0.0)
        for phi, eq, prod, ns in [
            (0.440, 20000, 40000, 2), (0.475, 20000, 80000, 2),
            (0.505, 30000, 150000, 2), (0.525, 40000, 350000, 3),
            (0.542, 60000, 750000, 3), (0.556, 80000, 1600000, 3),
        ]:
            add("npl", 512, phi, 1.0, 0.5, eq, 5000, prod, list(range(20, 20 + ns)))

        # 3) Matched-MSD planar step (--planar_match_msd 1) for (0, 0.5)
        for phi, eq, prod in [
            (0.500, 20000, 60000), (0.530, 30000, 100000),
            (0.550, 40000, 200000), (0.570, 60000, 450000),
            (0.585, 100000, 900000),
        ]:
            add("mmsd", 512, phi, 0.0, 0.5, eq, 5000, prod, [30, 31], extra=["--planar_match_msd", "1"])

    elif stage == "prod_fss_dist":
        # 1) Finite-size checks: N=1000 (one size beyond 512!) and N=256
        for phi, eq, prod in [
            (0.550, 30000, 100000), (0.580, 50000, 200000),
            (0.600, 80000, 400000), (0.615, 120000, 800000),
        ]:
            add("fss", 1000, phi, 0.0, 0.0, eq, 5000, prod, [40, 41])
        for phi, eq, prod in [
            (0.500, 20000, 60000), (0.530, 30000, 120000),
            (0.550, 40000, 220000), (0.570, 60000, 500000),
            (0.585, 100000, 900000),
        ]:
            add("fss", 1000, phi, 0.0, 0.5, eq, 5000, prod, [40, 41])
        for phi, eq, prod in [
            (0.550, 30000, 100000), (0.580, 50000, 200000),
            (0.600, 80000, 450000), (0.615, 120000, 850000),
        ]:
            add("fss", 256, phi, 0.0, 0.0, eq, 5000, prod, [40, 41])
        for phi, eq, prod in [
            (0.500, 20000, 60000), (0.530, 30000, 120000),
            (0.550, 40000, 220000), (0.570, 60000, 500000),
            (0.585, 100000, 900000),
        ]:
            add("fss", 256, phi, 0.0, 0.5, eq, 5000, prod, [40, 41])

        # 2) Uniform diameter distribution (delta=0.23, matching arXiv:2611.17092)
        for phi, eq, prod in [
            (0.520, 20000, 60000), (0.550, 30000, 120000),
            (0.580, 50000, 250000), (0.600, 80000, 500000),
            (0.615, 120000, 900000),
        ]:
            add("uni", 512, phi, 0.0, 0.0, eq, 5000, prod, [50, 51], dist="uniform")
        for phi, eq, prod in [
            (0.500, 20000, 60000), (0.530, 30000, 120000),
            (0.550, 40000, 220000), (0.570, 60000, 500000),
            (0.585, 100000, 950000),
        ]:
            add("uni", 512, phi, 0.0, 0.5, eq, 5000, prod, [50, 51], dist="uniform")

        # 3) Deep equilibration / aging check at phi=0.638 (0,0) eq=800k, prod=2.2M (cures aging_ratio=1.74!)
        add("eqchk", 512, 0.638, 0.0, 0.0, 800000, 5000, 2200000, [60, 61])

    elif stage == "prod_ultra":
        # Push (0,0) to phi=0.644 and 0.648 (checking if m_phi climbs steeply past phi=0.64!)
        add("ult", 512, 0.644, 0.0, 0.0, 500000, 5000, 3500000, [70, 71])
        add("ult", 512, 0.602, 0.0, 0.5, 250000, 5000, 2800000, [70, 71])
        add("ult", 512, 0.579, 0.0, 0.8, 200000, 5000, 2600000, [70, 71])
        add("ult", 512, 0.596, 1.0, 0.0, 200000, 5000, 2800000, [70, 71])

    return tasks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="prod_main")
    ap.add_argument("--out-dir", default="./.tmp/glass-frag/data")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()

    tasks = build_tasks(args.stage, args.out_dir)
    # Sort longest tasks last? No, longest tasks FIRST (LPT scheduling) to minimize tail wait!
    def est_cost(t):
        a = t[1]
        eq = int(a[a.index("--eq") + 1])
        prod = int(a[a.index("--prod") + 1])
        N = int(a[a.index("--N") + 1])
        return (eq + prod) * N
    tasks.sort(key=est_cost, reverse=True)

    print(f"Launching {len(tasks)} tasks on {args.workers} workers (stage={args.stage})", flush=True)
    t_start = time.time()
    n_ok = n_fail = 0
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(run_one, t) for t in tasks]
        for f in as_completed(futs):
            msg, _ = f.result()
            print(msg, flush=True)
            if msg.startswith("FAIL"):
                n_fail += 1
            else:
                n_ok += 1
    print(f"DONE stage={args.stage}: ok={n_ok} fail={n_fail} wall={time.time()-t_start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
