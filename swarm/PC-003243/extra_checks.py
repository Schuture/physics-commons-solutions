#!/usr/bin/env python3
"""
extra_checks.py - Reproduces all auxiliary checks quoted in solution.md:
  1. Convergence table (eq_sweeps, tw/samp_sweeps, dgamma, n_clones) at N=128
  2. Reversibility table (rev_A_N128.dat, rev_B_N128.dat)
  3. Fixed-strain chi_AB(N), chi_tilde(N), ab_smax/N, ab_pspan across N=64..2048
  4. Real-space correlation lengths xi_AB(gamma), xi_na(gamma) at N=1024, 2048
  5. Normalized cluster-size density n(s) collapse + power-law-cutoff fit
  6. smax_010(N) power-law vs log(N) test and |Psi_6| ~ N^{-1/2} exponent
"""
import argparse
import glob
import os
import re
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", default="runs")
    args = ap.parse_args()
    R = args.runs

    print("=== 1. CONVERGENCE SUITE (N=128, phi_g=0.820 -> phi=0.820) ===")
    tags = ["CONV_tw1250", "A_0820_0820", "CONV_tw7500", "CONV_tw15000",
            "CONV_dg016", "CONV_dg004", "CONV_eq10k", "CONV_eq160k", "CONV_nc12"]
    rows = []
    for t in tags:
        fs = sorted(glob.glob(os.path.join(R, f"{t}_N128_*.sum")))
        if not fs:
            continue
        f = fs[0]
        hdr = open(f).readline()
        get = lambda k: re.search(rf"{k}=([0-9.eE+-]+)", hdr).group(1)
        df = pd.read_csv(f, sep=r"\s+", comment="#")
        g = df["gamma"].values
        ratio = df["Delta_ab"].values / np.maximum(df["Delta_intra"].values, 1e-30)
        gG125 = np.nan
        for i in range(len(ratio) - 1):
            if ratio[i] < 1.25 <= ratio[i + 1]:
                gG125 = g[i] + (1.25 - ratio[i]) / (ratio[i + 1] - ratio[i]) * (g[i + 1] - g[i])
                break
        rows.append(dict(
            tag=t, ns=int(get("n_samples")), nc=int(get("n_clones")),
            eq=int(get("eq_sweeps")), dg=float(get("dgamma")),
            tw=int(get("tw_sweeps")), samp=int(get("samp_sweeps")),
            eq_Z=float(get("eq_Z")), eq_Csig=float(get("eq_Csig")), eq_MSD=float(get("eq_MSD")),
            gY=round(float(g[np.argmax(df["stress"].values)]), 4),
            gG125=round(float(gG125), 4) if np.isfinite(gG125) else np.nan,
            gGchi=round(float(g[np.argmax(df["chi_ab"].values)]), 4),
            chi_max=round(float(df["chi_ab"].max()), 2),
            chit_max=round(float(df["chi_tilde"].max()), 2),
            chib_max=round(float(df["chi_bar"].max()), 2),
            skew_max=round(float(df["skew_ab"].max()), 2),
            smax010=round(float(df["smax_010"].max()), 2),
            pspan010=round(float(df["pspan_010"].max()), 3),
            Dintra_0=round(float(df["Delta_intra"].iloc[0]), 6),
            Dab_0=round(float(df["Delta_ab"].iloc[0]), 6),
        ))
    print(pd.DataFrame(rows).to_string(index=False))

    print("\n=== 2. REVERSIBILITY (N=128) ===")
    for nm in ["rev_A_N128.dat", "rev_B_N128.dat"]:
        p = os.path.join(R, nm)
        if not os.path.exists(p):
            continue
        print(f"-- {nm} --")
        dr = pd.read_csv(p, sep=r"\s+", comment="#")
        print(dr.groupby("gamma0")[["Delta_rev", "Delta_rev_max", "f_rev_010", "span_rev_010", "Delta_rev_half", "Z0", "Z_end"]].mean().round(5).to_string())

    print("\n=== 3. FIXED-STRAIN chi_AB, chi_tilde, ab_smax/N, ab_pspan (N=64..2048) ===")
    for camp, gs in [("A_0820_0820", [0.000, 0.048, 0.056, 0.080, 0.112]),
                     ("B_0820_0835", [0.000, 0.048, 0.064, 0.088, 0.120])]:
        print(f"-- {camp} --")
        for g in gs:
            cs, cts, absr, sp = [], [], [], []
            for N in [64, 128, 256, 512, 1024, 2048]:
                fs = glob.glob(os.path.join(R, f"{camp}_N{N}_*.sum"))
                if not fs:
                    continue
                df = pd.read_csv(fs[0], sep=r"\s+", comment="#")
                r = df[np.isclose(df["gamma"], g)].iloc[0]
                cs.append(round(float(r["chi_ab"]), 2))
                cts.append(round(float(r["chi_tilde"]), 2))
                absr.append(round(float(r["ab_smax_010"] / N), 3))
                sp.append(round(float(r["ab_pspan_010"]), 3))
            print(f"  g={g:.3f}: chi={cs} | chit={cts} | ab_smax/N={absr} | ab_pspan={sp}")

    print("\n=== 4. REAL-SPACE CORRELATION LENGTHS xi_AB, xi_na (N=1024, 2048) ===")
    for camp in ["A_0820_0820", "B_0820_0835"]:
        for N in [1024, 2048]:
            fs = glob.glob(os.path.join(R, f"{camp}_N{N}_*.corr"))
            if not fs:
                continue
            dc = pd.read_csv(fs[0], sep=r"\s+")
            print(f"-- {camp} N={N} --")
            for ig, sub in dc.groupby("ig"):
                r = sub["r"].values
                xis = {}
                for col in ["C_ab", "C_na"]:
                    c = sub[col].values
                    m = (r >= 1.0) & (c > 0.015)
                    xis[col] = round(float(-1.0 / np.polyfit(r[m], np.log(c[m]), 1)[0]), 2) if m.sum() >= 3 else np.nan
                print(f"  ig={ig:2d} g={sub['gamma'].iloc[0]:.3f}: xi_ab={xis['C_ab']} xi_na={xis['C_na']}")

    print("\n=== 5. NORMALIZED n(s) FIT A*s^{-tau}*exp(-s/s_c) (A_0820_0820, dc=0.10) ===")
    ns_map = {64: 20 * 8, 128: 16 * 8, 256: 12 * 6, 512: 10 * 6, 1024: 6 * 6, 2048: 4 * 4}
    for ig, g in [(4, 0.032), (7, 0.056), (10, 0.080), (14, 0.112)]:
        print(f"-- A g={g:.3f} --")
        for N in [128, 256, 512, 1024, 2048]:
            fs = glob.glob(os.path.join(R, f"A_0820_0820_N{N}_*.chist"))
            if not fs:
                continue
            dh = pd.read_csv(fs[0], sep=r"\s+")
            sub = dh[(dh["ig"] == ig) & (dh["count_010"] >= 3)]
            if len(sub) < 3:
                continue
            smid = np.sqrt(sub["s_lo"].values * sub["s_hi"].values)
            bw = sub["s_hi"].values - sub["s_lo"].values + 1.0
            cnt = sub["count_010"].values
            dens = cnt / (ns_map[N] * N * bw)
            try:
                p, cov = curve_fit(lambda s, lA, tau, sc: lA - tau * np.log(s) - s / sc,
                                   smid, np.log(dens), p0=[np.log(dens[0]), 1.3, 15.0],
                                   sigma=1.0 / np.sqrt(cnt), bounds=([-20, 0.2, 0.5], [10, 4.0, 5000.0]), maxfev=10000)
                print(f"  N={N:4d}: tau={p[1]:.2f}+/-{np.sqrt(cov[1,1]):.2f} s_c={p[2]:.1f}+/-{np.sqrt(cov[2,2]):.1f}")
            except Exception as e:
                print(f"  N={N:4d}: fit failed {e}")

    print("\n=== 6. smax_010 POWER-LAW VS LOG(N) AND |Psi_6| SCALING ===")
    for camp, g in [("A_0820_0820", 0.032), ("A_0820_0820", 0.056), ("A_0820_0820", 0.080), ("A_0820_0820", 0.112),
                    ("B_0820_0835", 0.048), ("B_0820_0835", 0.080)]:
        Ns = np.array([64, 128, 256, 512, 1024, 2048], dtype=float)
        ys = np.array([pd.read_csv(glob.glob(os.path.join(R, f"{camp}_N{int(N)}_*.sum"))[0], sep=r"\s+", comment="#").query(f"abs(gamma-{g})<1e-4")["smax_010"].iloc[0] for N in Ns])
        b, a = np.polyfit(np.log(Ns), np.log(ys), 1)
        r2_pow = 1.0 - np.sum((ys - np.exp(a) * Ns ** b) ** 2) / np.sum((ys - ys.mean()) ** 2)
        d, c = np.polyfit(np.log(Ns), ys, 1)
        r2_log = 1.0 - np.sum((ys - (c + d * np.log(Ns))) ** 2) / np.sum((ys - ys.mean()) ** 2)
        print(f"  {camp} g={g:.3f}: pow b={b:.2f} (R2={r2_pow:.3f}) | log d={d:.2f} (R2={r2_log:.3f})")

    for camp in ["A_0820_0820", "B_0820_0835", "C_0805_0818"]:
        fs = sorted(glob.glob(os.path.join(R, f"{camp}_N*.sum")))
        Ns, ps = [], []
        for f in fs:
            N = int(os.path.basename(f).split("_N")[1].split("_")[0])
            Ns.append(N)
            ps.append(pd.read_csv(f, sep=r"\s+", comment="#")["psi6"].mean())
        order = np.argsort(Ns)
        Ns = np.array(Ns)[order]; ps = np.array(ps)[order]
        b, _ = np.polyfit(np.log(Ns), np.log(ps), 1)
        print(f"  |Psi_6| {camp}: Ns={Ns.tolist()} psi6={np.round(ps,4).tolist()} slope={b:.3f} (disorder=-0.500)")


if __name__ == "__main__":
    main()
