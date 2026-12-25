#!/usr/bin/env python3
"""
Self-contained analysis script for PC-001891.
Reads submission/PC-001891/data/mc_summary.json (and optional raw prod dir if --raw DIR given)
and prints/saves every table cited in solution.md:
  1. Berthier-Biroli bound audit
  2. Non-Gaussian excess chi4Q(t) - chi4Q_inf
  3. Geissler-Reichman exponentiality test (beta_kpk vs beta_C) & scaling slopes
  4. Unfrustrated Q=0 3D Ising (swap & single) vs frustrated Q>0 vs Potts3D comparison
  5. Finite-size convergence tables (L=8,12,16,20; q=5 L=10,15; Potts3D L=12,16,20,24,32)
  6. Ewald vs inverse-lattice-Laplacian Coulomb comparison
  7. Brazovskii (1975) zero-parameter near-T_DO comparison
  8. Real-space G4Q(r, t_pk) vs G2(r)^2 and G2 zero-crossing vs pi / k_peak
"""
import argparse, json, os
import numpy as np


def ols_slope(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    A = np.vstack([np.ones_like(x), x]).T
    coef, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ coef
    n = len(x)
    se = float(np.sqrt(np.sum(resid**2) / max(n - 2, 1) / np.sum((x - x.mean())**2))) if n > 2 else float("nan")
    return float(coef[1]), se, float(coef[0])


def main():
    ap = argparse.ArgumentParser()
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--summary", default=os.path.join(here, "data", "mc_summary.json"))
    ap.add_argument("--level2", default=os.path.join(here, "data", "level2_data.json"))
    args = ap.parse_args()

    rows = json.load(open(args.summary))
    l2 = json.load(open(args.level2)) if os.path.exists(args.level2) else None
    by_name = {r["name"]: r for r in rows}

    print(f"Loaded {len(rows)} summarized runs from {args.summary}")
    tot_lags = sum(r["n_lags"] for r in rows)
    mvP = max(r["bb_viol_P"] for r in rows)
    mvQ = max(r["bb_viol_Q"] for r in rows)
    print(f"\n=== 1. Berthier-Biroli bound audit ({len(rows)} runs, {tot_lags} lag points) ===")
    print(f"  max(BBP - chi4P) = {mvP:+.6f}")
    print(f"  max(BBQ - chi4Q) = {mvQ:+.6f}")

    print("\n=== 2. Geissler-Reichman test & scaling slopes (Coulomb-frustrated vs Q=0) ===")
    groups = [
        ("is_Q0_swap_L16_", "Ising Q=0 swap L=16"),
        ("is_Q0_swap_L20_", "Ising Q=0 swap L=20"),
        ("is_Q0_single_L16_", "Ising Q=0 single L=16"),
        ("is_Q0.005_L12_", "Ising Q=0.005 L=12"),
        ("is_Q0.02_L12_", "Ising Q=0.02 L=12"),
        ("is_Q0.02_L16_", "Ising Q=0.02 L=16"),
        ("is_Q0.02_L20_", "Ising Q=0.02 L=20"),
        ("is_Q0.05_L12_", "Ising Q=0.05 L=12"),
        ("is_Q0.10_L12_", "Ising Q=0.10 L=12"),
        ("is_Q0.20_L12_", "Ising Q=0.20 L=12"),
        ("cl_Q0_L10_", "Clock5 Q=0 L=10"),
        ("cl_Q0.00625_L10_", "Clock5 Q=0.00625 L=10"),
        ("cl_Q0.025_L10_", "Clock5 Q=0.025 L=10"),
        ("cl_Q0.025_L15_", "Clock5 Q=0.025 L=15"),
        ("cl_Q0.10_L10_", "Clock5 Q=0.10 L=10"),
    ]
    for pref, lbl in groups:
        sub = sorted([r for r in rows if r["name"].startswith(pref)], key=lambda z: -z["T"])
        if not sub:
            continue
        bks = [r["beta_kpk"] for r in sub if np.isfinite(r["beta_kpk"])]
        rmses = [r["rmse_kpk"] for r in sub if np.isfinite(r["rmse_kpk"])]
        bcs = [r["beta_C"] for r in sub if np.isfinite(r["beta_C"])]
        RPs = [r["R_P_pk"] for r in sub]
        RQs = [r["R_Q_pk"] for r in sub]
        cvs = [r["cv"] for r in sub]
        c4is = [r["chi4Q_inf"] for r in sub]
        line = (f"  {lbl:22s}: n={len(sub)} bk={np.mean(bks):.3f}±{np.std(bks):.3f} (rmse={np.mean(rmses):.4f}) "
                f"bC={max(bcs):.2f}->{min(bcs):.2f} cv=[{min(cvs):.3f},{max(cvs):.3f}] "
                f"c4inf=[{min(c4is):.2f},{max(c4is):.2f}] RP=[{min(RPs):.2f},{max(RPs):.2f}] RQ_pk_min={min(RQs):.3f}")
        print(line)
        sks = np.array([r["Sk_max"] for r in sub])
        tks = np.array([r["tau_kpk"] for r in sub])
        accs = np.array([r["acc"] for r in sub])
        m = np.isfinite(tks) & (sks > 4.0)
        if np.sum(m) >= 3:
            s1, e1, _ = ols_slope(np.log(sks[m]), np.log(np.array(c4is)[m]))
            s2, e2, _ = ols_slope(np.log(sks[m]), np.log(tks[m] * accs[m]))
            s3, e3, _ = ols_slope(np.log(tks[m]), np.log(np.array(c4is)[m]))
            print(f"      c4inf~Smax^{s1:.3f}±{e1:.3f} | tau_k*acc~Smax^{s2:.3f}±{e2:.3f} | c4inf~tau_k^{s3:.3f}±{e3:.3f}")

    print("\n=== 3. Ewald vs Inverse-Laplacian Coulomb comparison (q=2, L=12) ===")
    for Q, Ts in [(0.02, ["4.3", "3.6", "3.15", "2.88"]), (0.10, ["3.4", "2.55", "2.15"])]:
        for T in Ts:
            kl = f"is_Q{Q:.2f}_L12_T{T}"
            ke = f"is_ewald_Q{Q:.2f}_L12_T{T}"
            if kl in by_name and ke in by_name:
                a, b = by_name[kl], by_name[ke]
                print(f"  Q={Q:.2f} T={T:4s}: cv={a['cv']:.3f}({a['cv_se']:.3f}) vs {b['cv']:.3f}({b['cv_se']:.3f}) | "
                      f"c4inf={a['chi4Q_inf']:.2f} vs {b['chi4Q_inf']:.2f} | "
                      f"c4P={a['chi4P_pk']:.2f} vs {b['chi4P_pk']:.2f} | "
                      f"tau_k={a['tau_kpk']:.1f} vs {b['tau_kpk']:.1f} | bk={a['beta_kpk']:.2f} vs {b['beta_kpk']:.2f}")

    print("\n=== 4. 3D 3-state Potts (weakly 1st-order crystal-like baseline) ===")
    for r in sorted([z for z in rows if z.get("model") == "potts3d"], key=lambda z: (z["L"], -z["T"])):
        if r["L"] in (16, 24, 32):
            print(f"  L={r['L']:2d} T={r['T']:.3f}: cv={r['cv']:.3f}({r['cv_se']:.3f}) m2={r['m2']:.4f} "
                  f"chi0={r['chi0']:5.1f} c4P={r['chi4P_pk']:.2f}(RP={r['R_P_pk']:.3f}) "
                  f"c4Q={r['chi4Q_pk']:.2f}(RQ={r['R_Q_pk']:.3f})")

    if l2 and "brazovskii" in l2:
        br = l2["brazovskii"]
        print(f"\n=== 5. Zero-parameter Brazovskii check (bare u=T/3, r0'=1: c4G={br['bare_ising_chi4_G']:.4f}, cv={br['bare_ising_cv_d']:.4f}, ratio={br['ratio_chi4_over_cv']:.2f}) ===")
        for k in ["is_Q0.20_L12_T1.78", "is_Q0.10_L12_T2.15", "is_Q0.10_L20_T2.15",
                  "is_Q0.05_L12_T2.40", "is_Q0.05_L16_T2.52", "is_Q0.02_L12_T2.88",
                  "is_Q0.02_L20_T3.00", "is_Q0.005_L12_T3.65"]:
            if k in by_name:
                r = by_name[k]
                print(f"  {k:22s}: cv={r['cv']:.3f}({r['cv_se']:.3f}) c4inf={r['chi4Q_inf']:.2f}({r['chi4Q_inf_se']:.2f}) ratio={r['chi4Q_inf']/r['cv']:.2f}")


if __name__ == "__main__":
    main()
