#!/usr/bin/env python3
"""Reanalyse the archived Monte Carlo summary and the nine saved lag curves.

Fits across temperature series use the archived observables. The full curves
allow direct checks of peaks, bounds, and the peak-mode fits for a subset.
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares


def ols_slope(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    A = np.vstack([np.ones_like(x), x]).T
    coef, _, _, _ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ coef
    n = len(x)
    se = float(np.sqrt(np.sum(resid**2) / max(n - 2, 1) / np.sum((x - x.mean())**2))) if n > 2 else float("nan")
    return float(coef[1]), se, float(coef[0])


def finite_size_diagnostics(rows):
    print("\n=== 6. Finite sizes, equilibrium flags and excess overlap variance ===")
    selected = []
    for r in rows:
        if r["model"] == "potts3d":
            if r["T"] in (1.840, 1.825):
                print(f"  {r['name']:27s} cv={r['cv']:.3f}({r['cv_se']:.3f}) "
                      f"chi0={r['chi0']:.1f} m2={r['m2']:.5f} "
                      f"pkQ={r['chi4Q_pk']:.2f} RQ={r['R_Q_pk']:.3f} "
                      f"pkP={r['chi4P_pk']:.2f} RP={r['R_P_pk']:.3f}")
            continue
        if r["pot"] == "lap" and (r["Q"], r["T"]) in (
                (0.02, 3.60), (0.02, 3.15), (0.02, 3.00), (0.02, 2.88),
                (0.10, 2.15), (0.025, 1.70), (0., 4.55)):
            selected.append(r)
    for r in selected:
        print(f"  {r['name']:27s} k={r['k_peak']:.3f} cv={r['cv']:.4f}({r['cv_se']:.4f}) "
              f"S={r['Sk_max']:.1f} tau={r['tau_kpk']:.1f} beta={r['beta_kpk']:.2f} "
              f"plateau(nonzero k)={r['chi4Q_inf']:.2f}({r['chi4Q_inf_se']:.2f}) "
              f"pkQ={r['chi4Q_pk']:.2f} RQ={r['R_Q_pk']:.5f} "
              f"pkP={r['chi4P_pk']:.2f} RP={r['R_P_pk']:.3f}")
    ising = [r for r in rows if r.get("q") == 2 and r["Q"] > 0]
    for r in ising:
        ratio = r["Mord2_max"] / r["Sk_max"]
        frac = r["Sk_max"] / r["N"]
        if max(ratio, frac) > 0.04:
            print(f"  flag {r['name']:27s} Mord2/S={ratio:.5f} S/N={frac:.5f}")
    for q in (2, 5):
        sub = [r for r in rows if r.get("q") == q and r["Q"] > 0]
        beta = [r["beta_kpk"] for r in sub]
        print(f"  q={q} Q>0 individual beta_kpk={min(beta):.3f}..{max(beta):.3f}")
        for L, pot in sorted(set((r["L"], r["pot"]) for r in sub)):
            series = [r for r in sub if r["L"] == L and r["pot"] == pot]
            m = max(series, key=lambda r: r["max_exc_c4Q"])
            print(f"  q={q} {pot} L={L}: largest excess={m['max_exc_c4Q']:+.6f} "
                  f"at {m['name']}")


def refit_peak_mode(data):
    """Unweighted exponential and stretched exponential fits on stored shell 1."""
    c = np.asarray(data["Ck"][1])
    keep = c > 0.05
    lags = np.asarray(data["lags"])[keep]
    c = c[keep]
    opts = dict(ftol=1.e-13, xtol=1.e-13, gtol=1.e-13)
    init = np.log(lags[np.argmin(abs(c - np.exp(-1)))])
    fit = least_squares(lambda v: np.exp(-lags / np.exp(v[0])) - c, [init], **opts)
    stretch = least_squares(lambda v: np.exp(-(lags / np.exp(v[0]))**v[1]) - c,
                            [fit.x[0], 1.0], **opts)
    return np.exp(fit.x[0]), stretch.x[1], np.sqrt(np.mean(fit.fun**2))


def audit_curves(folder, by_name):
    """Recompute quantities for the subset with full lag data."""
    print("\n=== 7. Checks against the saved curves ===")
    files = sorted(Path(folder).glob("*.json"))
    if not files:
        raise FileNotFoundError(f"No saved lag curves in {folder}")
    n_lags = 0
    max_bound_error = 0.
    for path in files:
        row = by_name[path.stem]
        data = json.loads(path.read_text())
        n_lags += len(data["lags"])
        if row["n_lags"] != len(data["lags"]):
            raise ValueError(path.name)
        for ch in ("P", "Q"):
            chi = np.asarray(data["chi4" + ch])
            bb = np.asarray(data["BB" + ch])
            # The same block-averaged static response and c_v are also
            # archived, but rounded separately from the reported bound.
            reconstructed = (data["T"] * np.asarray(data["chiTs" + ch]))**2 / data["cv"]
            if not np.allclose(bb, reconstructed, rtol=2.e-6, atol=1.e-13):
                raise ValueError(f"{path.name}: energy bound for {ch}")
            max_bound_error = max(max_bound_error, float(np.max(np.abs(bb - reconstructed))))
            i = int(np.argmax(chi))
            checks = {"chi4" + ch + "_pk": chi[i],
                      "chi4" + ch + "_pk_se": data["chi4" + ch + "_se"][i],
                      "t_pk_" + ch: data["lags"][i],
                      "BB" + ch + "_pk": bb[i],
                      "R_" + ch + "_pk": bb[i] / chi[i],
                      "bb_viol_" + ch: np.max(bb - chi)}
            for field, val in checks.items():
                if not np.isclose(row[field], val, rtol=1.e-8, atol=1.e-10):
                    raise ValueError(f"{path.name}: {field}")
        if "Ck" not in data:
            print(f"  {path.stem} checked peaks, fractions and bounds")
            continue
        excess = max(q - data["chi4Q_inf"] for c, q in zip(data["C"], data["chi4Q"])
                     if c >= 0.03)
        tau, beta, rmse = refit_peak_mode(data)
        for field, val in [("tau_kpk", tau), ("beta_kpk", beta), ("rmse_kpk", rmse),
                           ("max_exc_c4Q", excess)]:
            if not np.isclose(row[field], val, rtol=2.e-6, atol=1.e-9):
                raise ValueError(f"{path.name}: {field} refit {val} vs {row[field]}")
        G2 = np.asarray(data["G2_axis"])
        G4 = np.asarray(data["G4Q_pk"])
        kappa = 1.0 if data["q"] == 2 else 0.5
        static = kappa * G2**2
        d = np.flatnonzero(G2[1:] < 0)
        cross = d[0] + G2[d[0]] / (G2[d[0]] - G2[d[0]+1]) if d.size else None
        # The stored sum excludes k=0 also in the free-magnetization run.
        full = data["chi4Q_inf"] + kappa * data["Sk0"]**2 / data["N"]
        print(f"  {path.stem}: tau={tau:.4f} beta={beta:.5f} exp_RMSE={rmse:.5f} "
              f"excess over nonzero modes={excess:+.6f} plateau(all k)={full:.5f} "
              f"G4 lag={data['G4Q_pk_lag']} max|G4-kappa*G2^2|[d<=4]={max(abs(G4[:5]-static[:5])):.6f} "
              f"first zero={cross} pi/k={np.pi/data['k_peak']:.3f}")
    print(f"  Recomputed {2*n_lags} bounds, maximum absolute rounding difference "
          f"{max_bound_error:.3e}")
    print(f"  Rechecked {len(files)} saved curves ({n_lags} lags).")


def main():
    ap = argparse.ArgumentParser()
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--summary", default=os.path.join(here, "data", "mc_summary.json"))
    ap.add_argument("--level2", default=os.path.join(here, "data", "level2_data.json"))
    ap.add_argument("--curves", help="saved curves, default is curves/ beside the summary")
    args = ap.parse_args()

    rows = json.loads(Path(args.summary).read_text())
    l2 = json.loads(Path(args.level2).read_text()) if os.path.exists(args.level2) else None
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
        bcs = [r["beta_C"] for r in sub if r["beta_C"] is not None and np.isfinite(r["beta_C"])]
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

    print("\n=== 4. 3D 3-state Potts (weakly first-order unfrustrated baseline) ===")
    for r in sorted([z for z in rows if z.get("model") == "potts3d"], key=lambda z: (z["L"], -z["T"])):
        if r["L"] in (16, 24, 32):
            print(f"  L={r['L']:2d} T={r['T']:.3f}: cv={r['cv']:.3f}({r['cv_se']:.3f}) m2={r['m2']:.4f} "
                  f"chi0={r['chi0']:5.1f} c4P={r['chi4P_pk']:.2f}(RP={r['R_P_pk']:.3f}) "
                  f"c4Q={r['chi4Q_pk']:.2f}(RQ={r['R_Q_pk']:.3f})")

    if l2 and "brazovskii" in l2:
        br = l2["brazovskii"]
        print(f"\n=== 5. Bare Brazovskii comparison (bare u=T/3, r0'=1: c4G={br['bare_ising_chi4_G']:.4f}, cv={br['bare_ising_cv_d']:.4f}, ratio={br['ratio_chi4_over_cv']:.2f}) ===")
        for k in ["is_Q0.20_L12_T1.78", "is_Q0.10_L12_T2.15", "is_Q0.10_L20_T2.15",
                  "is_Q0.05_L12_T2.40", "is_Q0.05_L16_T2.52", "is_Q0.02_L12_T2.88",
                  "is_Q0.02_L20_T3.00", "is_Q0.005_L12_T3.65"]:
            if k in by_name:
                r = by_name[k]
                print(f"  {k:22s}: cv={r['cv']:.3f}({r['cv_se']:.3f}) c4inf={r['chi4Q_inf']:.2f}({r['chi4Q_inf_se']:.2f}) ratio={r['chi4Q_inf']/r['cv']:.2f}")


    finite_size_diagnostics(rows)
    audit_curves(args.curves or Path(args.summary).with_name("curves"), by_name)


if __name__ == "__main__":
    main()
