#!/usr/bin/env python3
"""Pairwise difference table & z-scores across kinetic rules, controls, FSS, and dist (PC-009294)."""
import argparse
import numpy as np
import pandas as pd


def get_row(df, N, dist, fR, fP, mmsd, tstar, col="log10_tau_star"):
    sub = df[
        (df["N"] == N) & (df["dist"] == dist)
        & (np.abs(df["f_R"] - fR) < 0.01)
        & (np.abs(df["f_P"] - fP) < 0.01)
        & (df["mmsd"] == mmsd)
        & (np.abs(df[col] - tstar) < 0.01)
    ]
    return sub.iloc[0] if len(sub) else None


def fmt_diff(a, b, metric, se_metric):
    if a is None or b is None:
        return "N/A"
    va, vb = float(a[metric]), float(b[metric])
    sa, sb = float(a[se_metric]), float(b[se_metric])
    if not (np.isfinite(va) and np.isfinite(vb)):
        return "N/A"
    d = va - vb
    se = np.sqrt(sa * sa + sb * sb) if (np.isfinite(sa) and np.isfinite(sb)) else np.nan
    pct = 100.0 * d / vb if abs(vb) > 1e-12 else np.nan
    z = d / se if (np.isfinite(se) and se > 0) else np.nan
    return f"{va:.2f} vs {vb:.2f} (d={d:+.2f}±{se:.2f}, {pct:+.1f}%, z={z:+.2f})"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", default="submission/PC-009294/data/summary")
    args = ap.parse_args()
    fdf = pd.read_csv(args.prefix + "_fragility.csv")
    rdf = pd.read_csv(args.prefix + "_fragility_rel.csv")
    pts = pd.read_csv(args.prefix + "_points.csv")

    pairs = [
        ("Planar 50% vs Unrest (fR=0)", (512,"power3",0.0,0.5,0), (512,"power3",0.0,0.0,0)),
        ("Planar 80% vs Unrest (fR=0)", (512,"power3",0.0,0.8,0), (512,"power3",0.0,0.0,0)),
        ("Normal+Planar vs Normal (fR=1)", (512,"power3",1.0,0.5,0), (512,"power3",1.0,0.0,0)),
        ("Planar 50% vs Matched-phi_g (0.63,0)", (512,"power3",0.0,0.5,0), (512,"power3",0.63,0.0,0)),
        ("Planar 50% vs Normal (1,0) [same phi_g!]", (512,"power3",0.0,0.5,0), (512,"power3",1.0,0.0,0)),
        ("Normal (1,0) vs Unrest (0,0)", (512,"power3",1.0,0.0,0), (512,"power3",0.0,0.0,0)),
        ("Swap-rest (0.63,0) vs Unrest (0,0)", (512,"power3",0.63,0.0,0), (512,"power3",0.0,0.0,0)),
        ("Matched-MSD planar vs Literal (0,0.5)", (512,"power3",0.0,0.5,1), (512,"power3",0.0,0.5,0)),
        ("Uniform (0,0.5) vs Uniform (0,0)", (512,"uniform",0.0,0.5,0), (512,"uniform",0.0,0.0,0)),
        ("FSS N=1000 vs N=512 (0,0)", (1000,"power3",0.0,0.0,0), (512,"power3",0.0,0.0,0)),
        ("FSS N=1000 vs N=512 (0,0.5)", (1000,"power3",0.0,0.5,0), (512,"power3",0.0,0.5,0)),
        ("FSS N=256 vs N=512 (0,0)", (256,"power3",0.0,0.0,0), (512,"power3",0.0,0.0,0)),
        ("FSS N=256 vs N=512 (0,0.5)", (256,"power3",0.0,0.5,0), (512,"power3",0.0,0.5,0)),
    ]

    for tstar in [4.5, 5.0, 5.3, 5.5, 5.7]:
        print(f"\n================ log10(tau_alpha*) = {tstar} ================")
        for name, A, B in pairs:
            ra = get_row(fdf, *A, tstar)
            rb = get_row(fdf, *B, tstar)
            if ra is None or rb is None:
                continue
            print(f"  {name}:")
            print(f"    phi_g : {ra['phi_g']:.4f} vs {rb['phi_g']:.4f} (d={ra['phi_g']-rb['phi_g']:+.4f})")
            print(f"    m_phi : {fmt_diff(ra, rb, 'm_phi_quad', 'm_phi_se')}")
            print(f"    m_p1e : {fmt_diff(ra, rb, 'm_phi_1e', 'm_phi_1e_se')}")
            print(f"    m_Z   : {fmt_diff(ra, rb, 'm_Z_quad', 'm_Z_se')}")
            print(f"    m_Z1e : {fmt_diff(ra, rb, 'm_Z_1e', 'm_Z_1e_se')}")
            print(f"    m_Zb  : {fmt_diff(ra, rb, 'm_Zb_quad', 'm_Zb_se')}")
            print(f"    chi4* : {ra['chi4_at_g']:.2f} vs {rb['chi4_at_g']:.2f} | beta: {ra['beta1_at_g']:.3f} vs {rb['beta1_at_g']:.3f}")

    for rstar in [1.6, 1.9, 2.1]:
        print(f"\n================ CLOCK-NORM log10(tau/tau_0)* = {rstar} ================")
        for name, A, B in pairs[:9]:
            ra = get_row(rdf, *A, rstar, col="log10_rel_star")
            rb = get_row(rdf, *B, rstar, col="log10_rel_star")
            if ra is None or rb is None:
                continue
            print(f"  {name}:")
            print(f"    m_phi_rel: {fmt_diff(ra, rb, 'm_phi_rel_quad', 'm_phi_rel_se')}")
            print(f"    m_Z_rel  : {fmt_diff(ra, rb, 'm_Z_rel_quad', 'm_Z_rel_se')}")

    # Also print exact phi_g and equilibrium EOS invariance check across rules at phi=0.55
    print("\n=== EQUILIBRIUM INVARIANCE AT phi=0.55 (N=512, power3) ===")
    s55 = pts[(pts["N"] == 512) & (pts["dist"] == "power3") & (np.abs(pts["phi"] - 0.55) < 0.001)]
    if len(s55):
        print(s55[["f_R", "f_P", "mmsd", "Z_exp", "Z_BMCSL", "sk_peak_k", "sk_peak_v", "log10_tau1", "beta1", "planar_free_ratio"]].to_string(index=False))


if __name__ == "__main__":
    main()
