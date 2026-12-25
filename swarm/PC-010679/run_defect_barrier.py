#!/usr/bin/env python3
"""
Reproduce the defect-sector scaling / flux-tube imaging (defect_scaling.json)
and umbrella-sampling WHAM + UI phase-coexistence barrier (barrier_scaling.json)
for the 4D classical Z2 LGT (simple-cubic ideal) at and around g = h = 1.
Compiles C binaries into .tmp/PC-010679/mc_bin/ (no binaries in submission/).
"""
import json
import math
import os
import subprocess

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BUILD_DIR = os.path.abspath(os.path.join(HERE, "..", "..", ".tmp", "PC-010679", "mc_bin"))


def run_defect(bin_def):
    def one(L, Lt, g, dt, nsweeps, hot, seed, nblocks=20):
        bs = dt
        bt = -0.5 * math.log(math.tanh(g * dt))
        out = subprocess.check_output([
            bin_def, str(L), str(Lt), f"{bs:.8f}", f"{bt:.8f}",
            str(nsweeps), str(hot), str(seed), str(nblocks),
        ]).decode().strip()
        d = json.loads(out)
        d.update({"g": g, "dt": dt, "beta": Lt * dt,
                  "tx": math.cosh(2 * bt) - math.sinh(2 * bt) * d["Pt"]})
        for v in d["PP"].values():
            v["tx_def"] = math.cosh(2 * bt) - math.sinh(2 * bt) * v["Pt_def"]
        return d

    dt = 0.15
    rows = [one(6, Lt, 1.0, dt, 3000, hot, (1001 if hot == 0 else 2001) + Lt)
            for Lt in (8, 12, 16, 20, 24) for hot in (0, 1)]
    g_rows = [one(6, 16, g, dt, 2400, hot, 3001 if hot == 0 else 4001)
              for g in (0.85, 0.95, 1.00, 1.05, 1.15) for hot in (0, 1)]
    l8_rows = [one(8, Lt, 1.0, dt, 3000, hot, 5001 if hot == 0 else 6001)
               for Lt in (12, 16) for hot in (0, 1)]
    out_path = os.path.join(HERE, "defect_scaling.json")
    with open(out_path, "w") as f:
        json.dump({"L6_beta": rows, "L6_g": g_rows, "L8_flux": l8_rows}, f, indent=2)
    print(f"Wrote {out_path}")


def run_barrier(bin_bar):
    def wham(label, L, Lt, bs, bt, mode, ps_lo, ps_hi, p0_list, K, nbins, nsweeps, seed_base):
        hists, means = [], []
        for wi, p0 in enumerate(p0_list):
            init_hot = 1 if p0 < 0.5 * (ps_lo + ps_hi) else 0
            out = subprocess.check_output([
                bin_bar, str(L), str(Lt), f"{bs:.8f}", f"{bt:.8f}", str(mode),
                f"{p0:.4f}", f"{K:.1f}", f"{ps_lo:.4f}", f"{ps_hi:.4f}",
                str(nbins), str(nsweeps), str(seed_base + wi), str(init_hot),
            ]).decode().strip()
            d = json.loads(out)
            hists.append(np.array(d["H"], dtype=np.float64))
            means.append((float(p0), d["mean_p"], d["std_p"]))
        H = np.stack(hists, axis=0)
        W, B = H.shape
        pc = ps_lo + (np.arange(B) + 0.5) * (ps_hi - ps_lo) / B
        exp_mU = np.exp(-0.5 * K * (np.array(p0_list)[:, None] - pc[None, :]) ** 2)
        N, H_sum = H.sum(axis=1), H.sum(axis=0)
        f = np.zeros(W)
        for _ in range(500):
            denom = (N * np.exp(f)) @ exp_mU
            P = np.where(denom > 0, H_sum / denom, 0.0)
            fn = -np.log(np.maximum(exp_mU @ P, 1e-300))
            fn -= fn[0]
            if np.max(np.abs(fn - f)) < 1e-6:
                f = fn
                break
            f = fn
        denom = (N * np.exp(f)) @ exp_mU
        P = np.where((denom > 0) & (H_sum > 0), H_sum / denom, 0.0)
        mask = P > 0
        lnP = np.full(B, -1e9)
        lnP[mask] = np.log(P[mask])
        lnP[mask] -= np.max(lnP[mask])
        mid = 0.70 if abs(bs - bt) < 1e-3 else 0.58
        il = max((i for i in range(B) if mask[i] and pc[i] < mid), key=lambda i: lnP[i])
        ir = max((i for i in range(B) if mask[i] and pc[i] >= mid), key=lambda i: lnP[i])
        iv = min((i for i in range(il, ir + 1) if mask[i]), key=lambda i: lnP[i])
        dF_wham = 0.5 * (lnP[il] + lnP[ir]) - lnP[iv]

        pts = sorted(means, key=lambda t: t[1])
        F_ui, p_ui = [0.0], [pts[0][1]]
        for (p0a, ma, _), (p0b, mb, _) in zip(pts[:-1], pts[1:]):
            F_ui.append(F_ui[-1] + 0.5 * (K * (p0a - ma) + K * (p0b - mb)) * (mb - ma))
            p_ui.append(mb)
        i1 = min((i for i, p in enumerate(p_ui) if p < mid), key=lambda i: F_ui[i])
        i2 = min((i for i, p in enumerate(p_ui) if p >= mid), key=lambda i: F_ui[i])
        im = max(range(i1, i2 + 1), key=lambda i: F_ui[i])
        dF_ui = F_ui[im] - 0.5 * (F_ui[i1] + F_ui[i2])
        print(f"{label:22s} | dF_WHAM={dF_wham:.2f} dF_UI={dF_ui:.2f}")
        return {
            "label": label, "L": L, "Lt": Lt, "bs": bs, "bt": bt, "mode": mode, "K": K,
            "p_left": float(pc[il]), "p_val": float(pc[iv]), "p_right": float(pc[ir]),
            "lnP_left": float(lnP[il]), "lnP_val": float(lnP[iv]), "lnP_right": float(lnP[ir]),
            "dF_wham": float(dF_wham), "dF_ui": float(dF_ui),
            "windows": means, "p_centers": pc.tolist(),
            "lnP": [float(x) if mask[i] else None for i, x in enumerate(lnP)],
        }

    res = {}
    for L, K, nsw in [(4, 6000, 3000), (5, 14000, 3000), (6, 28000, 3000)]:
        res[f"iso_L{L}"] = wham(f"iso L={L}", L, L, 0.440687, 0.440687, 0,
                                0.40, 0.98, np.linspace(0.46, 0.94, 17), K, 116, nsw, 100 + 50 * L)
    dt = 0.15
    bt = -0.5 * math.log(math.tanh(dt))
    for L, Lt, K, nsw in [(4, 8, 8000, 2500), (4, 12, 12000, 2500), (4, 16, 16000, 2500), (5, 10, 22000, 2500)]:
        res[f"ham_L{L}_Lt{Lt}"] = wham(f"ham L={L} Lt={Lt} b={Lt*dt:.1f}", L, Lt, dt, bt, 0,
                                       0.24, 0.92, np.linspace(0.30, 0.86, 19), K, 136, nsw, 500 + 20 * L + Lt)
    for L, K, nsw in [(4, 4000, 3000), (5, 8000, 3000), (6, 14000, 3000)]:
        res[f"slice_L{L}"] = wham(f"slice L={L} Lt=12", L, 12, dt, bt, 1,
                                  0.22, 0.94, np.linspace(0.30, 0.86, 19), K, 144, nsw, 900 + 30 * L)
    out_path = os.path.join(HERE, "barrier_scaling.json")
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Wrote {out_path}")


def main():
    os.makedirs(BUILD_DIR, exist_ok=True)
    bin_def = os.path.join(BUILD_DIR, "lgt4d_defect")
    bin_bar = os.path.join(BUILD_DIR, "lgt4d_barrier")
    subprocess.check_call(["gcc", "-O3", "-o", bin_def, os.path.join(HERE, "lgt4d_defect.c"), "-lm"])
    subprocess.check_call(["gcc", "-O3", "-o", bin_bar, os.path.join(HERE, "lgt4d_barrier.c"), "-lm"])
    run_defect(bin_def)
    run_barrier(bin_bar)


if __name__ == "__main__":
    main()
