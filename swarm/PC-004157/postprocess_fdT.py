#!/usr/bin/env python3
"""Compare pinned HMC results in sim_results.json with exact finite-T shell theory (gamma^-1 = 2T)."""
import json
import math
import numpy as np
from scipy.optimize import root
from simulate_stealthy import make_kvecs


def pred_shell_T(k2, chi, eps_hat, T):
    ig = 2.0 * T
    def eqs(v):
        y, yt = math.exp(v[0]), math.exp(v[1])
        q = np.exp(-0.5 * k2 * y)
        qt2 = np.exp(-k2 * yt)
        den = ig + 1.0 - q
        e1 = -1.0 / y + 0.5 * eps_hat + chi * float(np.mean(k2 * qt2 / den))
        e2 = -0.5 / y + yt / (y * y) + 0.5 * chi * float(np.mean(k2 * q * (qt2 - q) / (den * den)))
        return [e1 * y, e2 * y]
    y0 = max(1e-3, 2.0 * (1.0 - 2.0 * chi) / eps_hat)
    sol = root(eqs, [math.log(y0), math.log(0.5 * y0)])
    return float(math.exp(sol.x[0])), float(math.exp(sol.x[1]))


def main():
    d = json.load(open("submission/PC-004157/sim_results.json"))
    kbox_map = {18: 3.6, 32: 1.75, 44: 2.0, 116: 2.46, 36: 1.45}
    rows = []
    for section in ("main_runs", "conv_T_d6", "conv_N_d4"):
        for r in d["pinned_fp"][section]:
            T = r.get("T", 0.005)
            K = 2.0 * math.pi * kbox_map[r["M"]]
            kv = make_kvecs(r["d"], 1.0, K)
            k2 = (kv ** 2).sum(axis=1) / (K ** 2)
            yT, ytT = pred_shell_T(k2, r["chi"], r["eps_hat"], T)
            row = {
                "section": section,
                "d": r["d"], "N": r["N"], "M": r["M"], "chi": r["chi"],
                "eps_hat": r["eps_hat"], "T": T,
                "n_steps": r.get("n_steps", 6000 if (section == "conv_N_d4" and r["N"] == 80) else 10000),
                "yt_mean": r["yt_mean"], "yt_se": r["yt_se"],
                "y12_mean": r["y12_mean"], "y12_se": r["y12_se"],
                "y12_over_yt": r["y12_mean"] / r["yt_mean"],
                "y12_excess_kurt": r["y12_excess_kurt"],
                "yt_fd0": r["yt_fd"], "yt_fdT": ytT, "y_fdT": yT,
                "yt_inf": r.get("yt_inf"),
                "rel_err_fdT_pct": 100.0 * (r["yt_mean"] - ytT) / ytT,
                "pull_fdT": (r["yt_mean"] - ytT) / r["yt_se"],
                "S_constrained_mean": r["S_constrained_mean"],
            }
            rows.append(row)
    with open("submission/PC-004157/fdT_comparison.json", "w") as f:
        json.dump(rows, f, indent=2)
    for row in rows:
        print(f"{row['section']:9s} d={row['d']} N={row['N']:2d} M={row['M']:3d} chi={row['chi']:.4f} "
              f"eps={row['eps_hat']:3.1f} T={row['T']:.3f} | yt={row['yt_mean']:.4f}+-{row['yt_se']:.4f} "
              f"fd0={row['yt_fd0']:.4f} fdT={row['yt_fdT']:.4f} ({row['rel_err_fdT_pct']:+5.1f}%, pull={row['pull_fdT']:+5.2f}) "
              f"y12/yt={row['y12_over_yt']:.3f}")


if __name__ == "__main__":
    main()
