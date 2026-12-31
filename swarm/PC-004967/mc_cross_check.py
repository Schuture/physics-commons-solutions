#!/usr/bin/env python3
"""Independent Python cross-validation of tep_sim.cpp Gillespie KMC against
Ozawa & Biroli (PRL 2023) original random-sequential Monte Carlo dynamics
using the corrected four-site-averaged scalar Eshelby kernel (ob_avg).
"""
import argparse
import json
import math
import os
import subprocess
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"


def build_scalar_ob_avg(L, n_ori=36):
    Lf = 2 * L
    kf = np.fft.fftfreq(Lf) * 2 * np.pi
    KFX, KFY = np.meshgrid(kf, kf)
    kernels = []
    for o in range(n_ori):
        psi = (0.5 * np.pi) * o / n_ori
        cp, sp = math.cos(psi), math.sin(psi)
        qxp = cp * KFX + sp * KFY
        qyp = -sp * KFX + cp * KFY
        c1 = 1.0 - np.cos(qxp)
        c2 = 1.0 - np.cos(qyp)
        d = c1 + c2
        fs = np.zeros_like(d)
        nz = d > 1e-30
        fs[nz] = -4.0 * c1[nz] * c2[nz] / (d[nz] ** 2)
        gsf = np.fft.ifft2(fs).real
        G = 0.25 * (gsf[0::2, 0::2] + gsf[0::2, 1::2] + gsf[1::2, 0::2] + gsf[1::2, 1::2])
        G /= (-G[0, 0])
        s = G.sum()
        flat = G.ravel()
        flat[1:] -= s / (L * L - 1)
        flat[0] = -1.0
        kernels.append(G)
    return np.array(kernels)


def run_mc(L=16, T=0.10, z0=0.5, n_eq_sweeps=800, n_prod_sweeps=4000, max_lag_sweeps=250, n_ori=36, seed=42):
    rng = np.random.default_rng(seed)
    N = L * L
    kernels = build_scalar_ob_avg(L, n_ori)
    sig = rng.normal(0.0, 0.5, size=(L, L))
    sig -= sig.mean(axis=1, keepdims=True)
    sig -= sig.mean(axis=0, keepdims=True)
    ori = rng.integers(0, n_ori, size=(L, L))
    invT = 1.0 / T

    def sweep(track_mask=None):
        n_ev = 0
        idxs = rng.integers(0, N, size=N)
        us = rng.random(size=N)
        for k in range(N):
            i = int(idxs[k])
            iy, ix = divmod(i, L)
            s0 = sig[iy, ix]
            ab = abs(s0)
            if ab >= 1.0:
                fire = True
            else:
                E = (1.0 - ab) ** 1.5
                fire = (us[k] < math.exp(-E * invT))
            if fire:
                sgn = 1.0 if s0 >= 0.0 else -1.0
                z = rng.exponential(z0)
                ds = (z + ab - 1.0) * sgn
                G = kernels[ori[iy, ix]]
                ori[iy, ix] = int(rng.integers(0, n_ori))
                sig[:] += ds * np.roll(np.roll(G, iy, axis=0), ix, axis=1)
                n_ev += 1
                if track_mask is not None:
                    track_mask[iy, ix] = False
        return n_ev

    for _ in range(n_eq_sweeps):
        sweep()

    lags = np.unique(np.round(np.geomspace(1, max_lag_sweeps, 60)).astype(int))
    max_lag = int(lags[-1])
    P_acc = np.zeros(len(lags))
    n_orig = 0
    total_ev = 0
    cur = 0
    while cur + max_lag <= n_prod_sweeps:
        mask = np.ones((L, L), dtype=bool)
        li = 0
        for dt in range(1, max_lag + 1):
            total_ev += sweep(mask)
            cur += 1
            if li < len(lags) and dt == lags[li]:
                P_acc[li] += mask.mean()
                li += 1
        n_orig += 1
    P = P_acc / n_orig
    target = math.exp(-1.0)
    tau_a = float("nan")
    for i in range(1, len(lags)):
        if P[i - 1] >= target >= P[i] and P[i - 1] > P[i]:
            f = (P[i - 1] - target) / (P[i - 1] - P[i])
            tau_a = math.exp(math.log(lags[i - 1]) * (1 - f) + math.log(lags[i]) * f)
            break
    rate = total_ev / (N * cur)
    return {"L": L, "T": T, "z0": z0, "tau_alpha": tau_a, "D_onsite_tau": 0.25 * rate * tau_a,
            "ev_per_site_tau": rate * tau_a, "mean_sig": float(sig.mean()), "std_sig": float(sig.std()),
            "n_orig": n_orig}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", default=os.path.join(SCRIPT_DIR, "tep_sim_v2"))
    ap.add_argument("--out", default=os.path.join(SCRIPT_DIR, "data", "mc_vs_kmc.json"))
    args = ap.parse_args()
    bin_path = args.bin
    results = []
    # Test ob_avg in both the glassy sub-critical regime (z0=0.5, T=0.12 & 0.10) and z0=1.0 (T=0.10)
    for z0, T, eq_s, pr_s, ml in [
        (0.5, 0.12, 400, 4000, 150),
        (0.5, 0.10, 600, 6000, 260),
        (1.0, 0.10, 200, 2000, 40),
    ]:
        mc = run_mc(L=16, T=T, z0=z0, n_eq_sweeps=eq_s, n_prod_sweeps=pr_s, max_lag_sweeps=ml, seed=7)
        cmd = [bin_path, "--model", "scalar", "--kmode", "ob_avg", "--coupling", "eshelby",
               "--disorder", "uniform", "--p1", "1.0", "--z0", str(z0), "--L", "16", "--T", str(T),
               "--eq_tau", "20", "--prod_tau", "120", "--max_eq_events", "80000",
               "--max_events", "300000", "--n_el_tracers", "16", "--seed", "7"]
        p = subprocess.run(cmd, capture_output=True, text=True, check=True)
        kmc = json.loads(p.stdout.strip().splitlines()[-1])
        rec = {
            "kmode": "ob_avg", "z0": z0, "T": T, "L": 16,
            "MC_tau_alpha": mc["tau_alpha"], "KMC_tau_alpha": kmc["tau_alpha"],
            "tau_rel_diff": abs(mc["tau_alpha"] - kmc["tau_alpha"]) / kmc["tau_alpha"],
            "MC_D_onsite_tau": mc["D_onsite_tau"], "KMC_D_onsite_tau": kmc["D_onsite_tau"],
            "MC_std_sig": mc["std_sig"], "KMC_std_sig": kmc["std_sig"],
        }
        results.append(rec)
        print(json.dumps(rec))
    out_path = args.out
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
