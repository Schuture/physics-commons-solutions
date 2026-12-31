#!/usr/bin/env python3
"""
extra_checks.py - Reproduces all auxiliary checks quoted in solution.md:
  1. Convergence table (eq_sweeps, tw/samp_sweeps, dgamma, n_clones) at N=128
  2. Reversibility table (rev_A_N128.dat, rev_B_N128.dat)
  3. Fixed-strain chi_AB(N), chi_tilde(N), ab_smax/N, ab_pspan across N=64..2048
  4. Real-space correlation lengths xi_AB(gamma), xi_na(gamma) at N=1024, 2048
  5. Normalized cluster-size density n(s) collapse + power-law-cutoff fit
  6. smax_010(N) power-law vs log(N) test and |Psi_6| ~ N^{-1/2} exponent
  7. Bessel-corrected (ddof=1) chib_ub_max and P_span(0.10/0.15) audit
  8. Fixed-strain bootstrap power-law fits (N=64..1024, holdout N=2048)
  9. Yielding-only Campaign B gamma_Y WLS fit (N=512, 1024, 2048)
 10. Real-space correlation length xi cutoff sensitivity (C > 0.01, 0.015, 0.03)
 11. Waiting-time x system-size bootstrap matrix (Campaigns A & B, N=128..1024, tw=1250..15000)
 12. Peak skewness Gamma_AB^max(N) WLS power-law trend audit (Campaigns A, B, C)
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

    print("\n=== 7. BESSEL-CORRECTED (ddof=1) chib_ub_max AND P_span(0.10 / 0.15) AUDIT ===")
    for camp, Ns in [("A_0820_0820", [64, 128, 256, 512, 1024, 2048]),
                     ("B_0820_0835", [64, 128, 256, 512, 1024, 2048]),
                     ("C_0805_0818", [64, 128, 256, 512])]:
        chib_ub, ps10_max, ps15_max, ps10_056 = [], [], [], []
        for N in Ns:
            fs = glob.glob(os.path.join(R, f"{camp}_N{N}_*.sum"))
            if not fs:
                continue
            hdr = open(fs[0]).readline()
            ns = int(re.search(r"n_samples=(\d+)", hdr).group(1))
            df = pd.read_csv(fs[0], sep=r"\s+", comment="#")
            chib_ub.append(round(float(df["chi_bar"].max() * ns / max(ns - 1, 1)), 2))
            ps10_max.append(round(float(df["pspan_010"].max()), 4))
            ps15_max.append(round(float(df["pspan_015"].max()), 4))
            sub056 = df[np.isclose(df["gamma"], 0.056)]
            ps10_056.append(round(float(sub056["pspan_010"].iloc[0]), 4) if len(sub056) else np.nan)
        print(f"  {camp}: chib_ub_max={chib_ub}")
        print(f"    pspan_010_max={ps10_max} | pspan_010(g=0.056)={ps10_056} | pspan_015_max={ps15_max}")

    print("\n=== 8. FIXED-STRAIN BOOTSTRAP POWER-LAW FITS (N=64..1024, holdout N=2048) ===")
    for camp, gs in [("A_0820_0820", [0.056, 0.080, 0.112]),
                     ("B_0820_0835", [0.048, 0.088, 0.120])]:
        print(f"-- {camp} --")
        Ns_all = [64, 128, 256, 512, 1024, 2048]
        for g in gs:
            chi_v, chi_se, chit_v, chit_se = [], [], [], []
            for N in Ns_all:
                sf = glob.glob(os.path.join(R, f"{camp}_N{N}_*.sum"))[0]
                pf = sf[:-4] + ".pairs"
                df = pd.read_csv(sf, sep=r"\s+", comment="#")
                dp = pd.read_csv(pf, sep=r"\s+")
                row = df[np.isclose(df["gamma"], g)].iloc[0]
                ig = int(row["ig"])
                c_pt = float(row["chi_ab"])
                ct_pt = float(row["chi_tilde"])
                subp = dp[dp["ig"] == ig]
                sids = sorted(subp["sample"].unique())
                ns = len(sids)
                by_s = [subp[subp["sample"] == sid]["Dab"].values for sid in sids]
                allp = np.concatenate(by_s)
                c0 = N * np.var(allp) / c_pt if c_pt > 1e-12 else 1e-30
                rng = np.random.default_rng(123 + N)
                bc, bct = [], []
                for _ in range(1000):
                    idx = rng.integers(0, ns, size=ns)
                    pb = [by_s[k] for k in idx]
                    ap = np.concatenate(pb)
                    sm = np.array([x.mean() for x in pb])
                    mu = ap.mean()
                    v2 = np.mean((ap - mu) ** 2)
                    vs = np.mean((sm - mu) ** 2)
                    bc.append(N * v2 / c0 if c0 > 1e-29 else 0.0)
                    bct.append(N * max(v2 - vs, 0.0) / c0 if c0 > 1e-29 else 0.0)
                chi_v.append(c_pt); chi_se.append(float(np.std(bc, ddof=1)))
                chit_v.append(ct_pt); chit_se.append(float(np.std(bct, ddof=1)))
            Nf = np.array(Ns_all[:5], dtype=float)
            p_c, cov_c = curve_fit(lambda x, A, a: A * (x ** a), Nf, chi_v[:5], p0=[1.0, 0.1], sigma=chi_se[:5], absolute_sigma=True, maxfev=10000)
            p_ct, cov_ct = curve_fit(lambda x, A, a: A * (x ** a), Nf, chit_v[:5], p0=[1.0, 0.1], sigma=chit_se[:5], absolute_sigma=True, maxfev=10000)
            print(f"  g={g:.3f}: chi_ab alpha={p_c[1]:+.3f}+/-{np.sqrt(cov_c[1,1]):.3f} (N2048={chi_v[5]:.2f}+/-{chi_se[5]:.2f})"
                  f" | chi_tilde alpha={p_ct[1]:+.3f}+/-{np.sqrt(cov_ct[1,1]):.3f} (N2048={chit_v[5]:.2f}+/-{chit_se[5]:.2f})")

    print("\n=== 9. YIELDING-ONLY CAMPAIGN B gamma_Y WLS FIT (N=512, 1024, 2048) ===")
    import analyze as an
    merged_B = an.load_campaign(R, "B_0820_0835")
    Ns_y, gY_y, gY_se_y = [], [], []
    for N in [512, 1024, 2048]:
        if N in merged_B:
            m = an.bootstrap_metrics(merged_B[N], N, n_boot=1000, seed=42 + N)
            Ns_y.append(N); gY_y.append(m["gamma_Y"]); gY_se_y.append(m["gamma_Y_se"])
    if len(Ns_y) >= 3:
        p_y, cov_y = curve_fit(lambda x, A, a: A * (x ** a), np.array(Ns_y, dtype=float), np.array(gY_y),
                               p0=[0.5, -0.2], sigma=np.array(gY_se_y), absolute_sigma=True, maxfev=10000)
        print(f"  B yielding-only N={Ns_y}: gamma_Y={[round(v,4) for v in gY_y]} SE={[round(v,4) for v in gY_se_y]}")
        print(f"  WLS power-law slope: alpha={p_y[1]:+.3f}+/-{np.sqrt(cov_y[1,1]):.3f}")

    print("\n=== 10. CORRELATION LENGTH xi CUTOFF SENSITIVITY (C > 0.01, 0.015, 0.03) ===")
    for camp in ["A_0820_0820", "B_0820_0835"]:
        for N in [1024, 2048]:
            fs = glob.glob(os.path.join(R, f"{camp}_N{N}_*.corr"))
            if not fs:
                continue
            dc = pd.read_csv(fs[0], sep=r"\s+")
            parts = []
            for thr in [0.01, 0.015, 0.03]:
                xab, xna = [], []
                for ig, sub in dc.groupby("ig"):
                    if ig == 0:
                        continue
                    r = sub["r"].values
                    for col, lst in [("C_ab", xab), ("C_na", xna)]:
                        c = sub[col].values
                        m = (r >= 1.0) & (c > thr)
                        if m.sum() >= 3:
                            sl = np.polyfit(r[m], np.log(c[m]), 1)[0]
                            if sl < -1e-4:
                                lst.append(float(-1.0 / sl))
                ab_rng = f"{min(xab):.2f}-{max(xab):.2f}" if xab else "nan"
                na_rng = f"{min(xna):.2f}-{max(xna):.2f}" if xna else "nan"
                parts.append(f"C>{thr}: xi_ab={ab_rng}, xi_na={na_rng}")
            print(f"  {camp} N={N}: " + " | ".join(parts))

    print("\n=== 11. WAITING-TIME x SYSTEM-SIZE BOOTSTRAP MATRIX (N=128, 256, 512, 1024) ===")
    tw_specs = [
        ("A (phi=0.820)", [
            ("CONV_tw1250", 128), ("CONV_tw2500", 128), ("A_0820_0820", 128),
            ("CONV_tw7500", 128), ("CONV_tw15000_s1000", 128), ("CONV_tw15000", 128),
            ("A_0820_0820", 256), ("CONV_tw7500", 256), ("CONV_tw15000", 256),
            ("A_0820_0820", 512), ("CONV_tw7500", 512), ("CONV_tw15000", 512),
            ("A_0820_0820", 1024), ("CONV_tw7500", 1024),
        ]),
        ("B (phi=0.835)", [
            ("CONVB_tw1250", 128), ("B_0820_0835", 128), ("CONVB_tw7500", 128), ("CONVB_tw15000", 128),
            ("B_0820_0835", 256), ("CONVB_tw7500", 256), ("CONVB_tw15000", 256),
            ("B_0820_0835", 512), ("CONVB_tw7500", 512), ("CONVB_tw15000", 512),
            ("B_0820_0835", 1024), ("CONVB_tw7500", 1024),
        ]),
    ]
    for title, specs in tw_specs:
        print(f"-- {title} --")
        for tag, N in specs:
            merged = an.load_campaign(R, tag)
            if N not in merged:
                continue
            d = merged[N]
            b = an.bootstrap_metrics(d, N, n_boot=1000, seed=42 + N)
            df = d["sum"]
            sp056 = float(df[np.isclose(df["gamma"], 0.056)]["pspan_010"].iloc[0])
            sp15 = float(df["pspan_015"].max())
            tw = d["meta"]["tw_sweeps"]
            samp = d["meta"]["samp_sweeps"]
            print(
                f"  {tag:18s} N={N:3d} tw={tw:5d} samp={samp:4d} ns={b['n_samples']:2d} nc={b['n_clones']} | "
                f"gY={b['gamma_Y']:.4f}({b['gamma_Y_se']:.4f}) "
                f"gG125={b['gamma_G_split125']:.4f}({b['gamma_G_split125_se']:.4f}) "
                f"gGchi={b['gamma_G_chi']:.4f} | "
                f"chi={b['chi_max']:.2f}({b['chi_max_se']:.2f}) chit={b['chit_max']:.2f}({b['chit_max_se']:.2f}) | "
                f"p10(056)={sp056:.3f} p10max={b['pspan010_max']:.3f} p15max={sp15:.3f} g_av10={b['gamma_aval_span010']:.4f}"
            )
    print("-- Single-batch s4001 vs s4002 comparison at N=128 (phi=0.820) --")
    for fn in ["CONV_tw7500_N128_s4001", "CONV_tw7500_N128_s4002", "CONV_tw15000_N128_s4001", "CONV_tw15000_N128_s4002"]:
        sf = os.path.join(R, fn + ".sum")
        if not os.path.exists(sf):
            continue
        meta = an.parse_header(sf)
        d = {
            "meta": meta,
            "sum": pd.read_csv(sf, sep=r"\s+", comment="#"),
            "samp": pd.read_csv(sf[:-4] + ".samp", sep=r"\s+"),
            "pairs": pd.read_csv(sf[:-4] + ".pairs", sep=r"\s+"),
            "corr": pd.read_csv(sf[:-4] + ".corr", sep=r"\s+"),
            "chist": None,
        }
        b = an.bootstrap_metrics(d, 128, n_boot=1000, seed=42 + 128)
        print(
            f"  {fn:24s} ns={b['n_samples']:2d} nc={b['n_clones']} | "
            f"gY={b['gamma_Y']:.4f}({b['gamma_Y_se']:.4f}) "
            f"gG125={b['gamma_G_split125']:.4f}({b['gamma_G_split125_se']:.4f}) "
            f"p10max={b['pspan010_max']:.3f} g_av10={b['gamma_aval_span010']:.4f}"
        )
    print("-- Real-space correlation lengths xi (C>0.015) at N=512, 1024 for long tw --")
    for fn in ["CONV_tw7500_N512_s4301", "CONV_tw15000_N512_s4302", "CONV_tw7500_N1024_s4401",
               "CONVB_tw7500_N512_s4311", "CONVB_tw15000_N512_s4312", "CONVB_tw7500_N1024_s4411"]:
        cf = os.path.join(R, fn + ".corr")
        if not os.path.exists(cf):
            continue
        dc = pd.read_csv(cf, sep=r"\s+")
        xab, xna = [], []
        for ig, sub in dc.groupby("ig"):
            if ig < 8:
                continue
            r = sub["r"].values
            for col, lst in [("C_ab", xab), ("C_na", xna)]:
                c = sub[col].values
                mk = (r >= 1.0) & (c > 0.015)
                if mk.sum() >= 3:
                    sl = np.polyfit(r[mk], np.log(c[mk]), 1)[0]
                    if sl < -1e-4:
                        lst.append(float(-1.0 / sl))
        ab_s = f"{min(xab):.2f}-{max(xab):.2f}" if xab else "nan"
        na_s = f"{min(xna):.2f}-{max(xna):.2f}" if xna else "nan"
        print(f"  {fn:24s} (gamma>=0.064): xi_ab={ab_s}, xi_na={na_s}")

    print("\n=== 12. PEAK SKEWNESS Gamma_AB^max(N) WLS POWER-LAW TREND AUDIT ===")
    for camp in ["A_0820_0820", "B_0820_0835", "C_0805_0818"]:
        merged = an.load_campaign(R, camp)
        Ns, sks, ses = [], [], []
        for N, d in sorted(merged.items()):
            b = an.bootstrap_metrics(d, N, n_boot=1000, seed=42 + N)
            Ns.append(N); sks.append(b["skew_max"]); ses.append(b["skew_max_se"])
        Ns_a, sk_a, se_a = np.array(Ns, dtype=float), np.array(sks), np.array(ses)
        p, cov = curve_fit(lambda x, A, a: A * (x ** a), Ns_a, sk_a, p0=[10.0, -0.3], sigma=se_a, absolute_sigma=True, maxfev=10000)
        chi2 = float(np.sum(((sk_a - p[0] * Ns_a ** p[1]) / se_a) ** 2))
        print(f"  {camp}: Gamma_AB^max={[round(v,2) for v in sks]} SE={[round(v,2) for v in ses]} | WLS alpha={p[1]:+.3f}+/-{np.sqrt(cov[1,1]):.3f} (chi2={chi2:.2f}/{len(Ns)-2})")


if __name__ == "__main__":
    main()
