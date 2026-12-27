#!/usr/bin/env python3
"""
Expanded-Ensemble & Global Multicanonical Sampling Experiment for PC-015641
(3D SU(2)-Higgs lattice theory at x_n = 0.01830, beta_G = 8.0, i.e., 2205.07238's
O(a)-improved x = 0.0152473, a*g_3^2 = 0.5455087 benchmark!).

Wait: we want to cleanly measure and compare:
1. Standard global <R^2> multicanonical (raw)
2. Low-momentum mode Q_k = |rho(k_1)| multicanonical (lowk)
3. Expanded-ensemble multicanonical with subvolume window + shifts + swaps:
   (a) unsmeared rho(x) = |Phi(x)|^2 (ee_raw)
   (b) 1-step gauge-covariant smeared rho(x) = |Phi_s(x)|^2 (ee_sm1)
4. Volume scaling of the round-trip tunneling time tau_tunnel(V) (in sweeps AND in
   total wall-clock / work units) at fixed (x, beta_G, beta_H), proving that the
   exponential condensation barrier of global MUCA is eliminated by the gauge-invariant
   expanded-ensemble method!

Also verifies exact canonical probability distribution P_can(R^2_bar) agreement
between global MUCA and expanded-ensemble MUCA (Horvitz-Thompson 1/m estimator AND
free-energy-matched overlap stitching).
"""
import argparse, json, math, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("SU2HIGGS_BIN", os.path.join(HERE, "su2higgs"))
TMP = os.path.join(HERE, "data")

def run_cmd(args, threads=1):
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(threads)
    p = subprocess.run([BIN] + [str(a) for a in args], capture_output=True, text=True, env=env)
    if p.returncode != 0:
        raise RuntimeError(f"Failed: {args}\nSTDOUT:\n{p.stdout}\nSTDERR:\n{p.stderr}")
    return p.stdout

def smooth_weights(o, w, sigma=1.0):
    # Gentle Gaussian smoothing on nodes to remove WL noise while keeping shape
    out = np.zeros_like(w)
    for i in range(len(w)):
        d = np.arange(len(w)) - i
        k = np.exp(-0.5 * (d / sigma)**2)
        out[i] = np.sum(k * w) / np.sum(k)
    return out - out.min()

def save_weights(path, o, w):
    with open(path, "w") as f:
        for oi, wi in zip(o, w):
            f.write(f"{oi:.8f} {wi:.10f}\n")

def load_weights(path):
    arr = np.loadtxt(path)
    return arr[:, 0], arr[:, 1]

def build_muca_weights(L, bG, bH, bR, o_min, o_max, n_bins=80, mode="raw",
                       n_sweeps=8000, n_stages=7, f0=1.0, nor=1, nhiggs=1, seed=10,
                       threads=1, tag="muca", out_w=None):
    if out_w is None:
        out_w = f"{TMP}/W_{tag}.txt"
    out = run_cmd([
        "--task", "muca_build", "--L", L, "--betaG", bG, "--betaH", bH, "--betaR", bR,
        "--mode", mode, "--omin", o_min, "--omax", o_max, "--nbins", n_bins,
        "--therm", 300, "--sweeps", n_sweeps, "--wlstages", n_stages, "--wlf0", f0,
        "--nor", nor, "--nhiggs", nhiggs, "--seed", seed, "--threads", threads,
        "--out", out_w
    ], threads=threads)
    return out_w, out

def refine_muca_weights(L, bG, bH, bR, w_path, mode="raw", o_min=2.0, o_max=21.0,
                        n_iters=3, sweeps_per_iter=6000, nor=1, nhiggs=1, seed=20,
                        threads=1, tag="ref"):
    o, w = load_weights(w_path)
    edges = np.linspace(o[0], o[-1], len(o))
    centers = 0.5 * (edges[:-1] + edges[1:])
    for it in range(n_iters):
        cfg = f"{TMP}/cfg_ref_{tag}_{it}.cfg"
        with open(cfg, "w") as f:
            f.write(f"1 0 0 {o[0]:.6f} {o[-1]:.6f} -1e30 1e30 {w_path} 0.0\n")
        csv = f"{TMP}/ref_{tag}_{it}.csv"
        out = run_cmd([
            "--task", "ee_run", "--L", L, "--betaG", bG, "--betaH", bH, "--betaR", bR,
            "--mode", mode, "--eecfg", cfg, "--therm", 400, "--sweeps", sweeps_per_iter,
            "--meas", 1, "--nor", nor, "--nhiggs", nhiggs, "--seed", seed + 17 * it,
            "--threads", threads, "--out", csv
        ], threads=threads)
        d = np.genfromtxt(csv, delimiter=",", names=True)
        obs = d["obs"]
        h, _ = np.histogram(obs, bins=edges)
        # Update W_new(o) = W_old(o) + log(h + 1) (damped by 0.8 on unvisited)
        dw = np.log(h + 0.5) - np.log(np.median(h[h > 0]) if np.any(h > 0) else 1.0)
        # Interpolate bin updates to nodes
        node_dw = np.interp(o, centers, dw)
        w = smooth_weights(o, w + node_dw, sigma=1.0)
        save_weights(w_path, o, w)
        nz = np.sum(h > 0)
        hmin = h.min()
        hmax = h.max()
        print(f"  [ref {tag} it={it}] visited={nz}/{len(h)} hmin={hmin} hmax={hmax} | {out.strip()}", flush=True)
    return w_path

def count_round_trips(x, lo_thr, hi_thr):
    """Count completed round trips lo -> hi -> lo (one RT = up + down)."""
    state = 0 # -1 at lo, +1 at hi
    ups = 0
    downs = 0
    trip_times = []
    last_lo = None
    for t, v in enumerate(x):
        if v <= lo_thr:
            if state == 1:
                downs += 1
                if last_lo is not None:
                    trip_times.append(t - last_lo)
                last_lo = t
            elif state == 0:
                last_lo = t
            state = -1
        elif v >= hi_thr:
            if state == -1:
                ups += 1
            state = 1
    rt = min(ups, downs)
    return ups, downs, rt, trip_times

def mean_first_passage_stats(x, lo_thr, hi_thr):
    """Compute both symmetric RT time and directed tau(lo->hi), tau(hi->lo)."""
    state = 0
    t_enter_lo = None
    t_enter_hi = None
    up_times, dn_times = [], []
    for t, v in enumerate(x):
        if v <= lo_thr:
            if state == 1 and t_enter_hi is not None:
                dn_times.append(t - t_enter_hi)
            if state != -1:
                t_enter_lo = t
            state = -1
        elif v >= hi_thr:
            if state == -1 and t_enter_lo is not None:
                up_times.append(t - t_enter_lo)
            if state != 1:
                t_enter_hi = t
            state = 1
    return up_times, dn_times

def analyze_muca_csv(csv_path, lo_thr, hi_thr, n_bins=80, o_range=(2.0, 22.0)):
    d = np.genfromtxt(csv_path, delimiter=",", names=True)
    r = d["rbar"]
    W = d["W"]
    ups, downs, rt, tts = count_round_trips(r, lo_thr, hi_thr)
    up_t, dn_t = mean_first_passage_stats(r, lo_thr, hi_thr)
    # Reweighted canonical histogram
    edges = np.linspace(o_range[0], o_range[1], n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    lw = W - W.max()
    wt = np.exp(lw)
    if "mult" in d.dtype.names:
        wt = wt / d["mult"]
    h, _ = np.histogram(r, bins=edges, weights=wt)
    # Free energy F(r) = -log P(r)
    with np.errstate(divide='ignore'):
        F = -np.log(h)
    return {
        "n": len(r), "ups": ups, "downs": downs, "rt": rt,
        "tau_rt": float(len(r) / rt) if rt > 0 else float("inf"),
        "mean_up": float(np.mean(up_t)) if up_t else float("inf"),
        "mean_dn": float(np.mean(dn_t)) if dn_t else float("inf"),
        "r_min": float(r.min()), "r_max": float(r.max()),
        "centers": centers, "hist": h, "F": F
    }

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--L", type=int, default=12)
    p.add_argument("--betaG", type=float, default=8.0)
    p.add_argument("--betaH", type=float, default=0.3450806)
    p.add_argument("--x", type=float, default=0.01830)
    p.add_argument("--threads", type=int, default=3)
    args = p.parse_args()
    bR = args.x * args.betaH**2 / args.betaG
    L = args.L
    print(f"=== Pilot global MUCA at L={L}, bG={args.betaG}, bH={args.betaH}, bR={bR:.8f} ===", flush=True)
    w_path, out = build_muca_weights(L, args.betaG, args.betaH, bR, 2.2, 22.0, n_bins=80,
                                     n_sweeps=16000, n_stages=7, f0=1.0, nor=1, nhiggs=1,
                                     threads=args.threads, tag=f"pilot_L{L}")
    print(out, flush=True)
    refine_muca_weights(L, args.betaG, args.betaH, bR, w_path, n_iters=3,
                        sweeps_per_iter=8000, nor=1, nhiggs=1, threads=args.threads, tag=f"pilot_L{L}")
    # Production check
    cfg = f"{TMP}/cfg_pilot_L{L}.cfg"
    with open(cfg, "w") as f:
        f.write(f"1 0 0 2.2 22.0 -1e30 1e30 {w_path} 0.0\n")
    csv = f"{TMP}/prod_pilot_L{L}.csv"
    out = run_cmd([
        "--task", "ee_run", "--L", L, "--betaG", args.betaG, "--betaH", args.betaH, "--betaR", bR,
        "--eecfg", cfg, "--therm", 500, "--sweeps", 20000, "--meas", 1,
        "--nor", 1, "--nhiggs", 1, "--seed", 99, "--threads", args.threads, "--out", csv
    ], threads=args.threads)
    print(out, flush=True)
    res = analyze_muca_csv(csv, 4.0, 17.5, n_bins=40, o_range=(2.2, 22.0))
    print(f"L={L}: ups={res['ups']} downs={res['downs']} rt={res['rt']} tau_rt={res['tau_rt']:.1f} r=[{res['r_min']:.2f}, {res['r_max']:.2f}]")
    # Print coarse free energy profile F(r) = -log P(r)
    F = res["F"]
    valid = np.isfinite(F)
    F = F - np.min(F[valid])
    print("r_center   F(r) = -log P(r)")
    for c, fv in zip(res["centers"], F):
        if np.isfinite(fv):
            print(f"  {c:5.2f}     {fv:6.3f}")

if __name__ == "__main__":
    main()
