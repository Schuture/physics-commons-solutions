#!/usr/bin/env python3
"""Quantitative statistical fits for PC-006800 production MC data."""
import json
import math
import os
import numpy as np

D = "submission/PC-006800/data"


def load_jsonl(name):
    with open(os.path.join(D, name)) as f:
        return [json.loads(line) for line in f if line.strip().startswith("{")]


def main():
    bench = load_jsonl("benchmarks.jsonl")
    dscan = load_jsonl("density_scan.jsonl")
    fss = load_jsonl("fss.jsonl")
    eff = load_jsonl("effective_compare.jsonl")
    torus = load_jsonl("torus_ewald.jsonl")

    print("=== 1. BENCHMARK: DH beta=0.1, N=100 (l=1..6) ===")
    dh_row = bench[0]
    chi2 = 0.0
    for l in range(1, 7):
        ex = l * (l + 1) / (l * (l + 1) + 5.0)
        v, e = dh_row[f"eps{l}"], dh_row[f"eps{l}_err"]
        z = (v - ex) / e
        chi2 += z * z
        print(f"  l={l}: exact={ex:.5f}, MC={v:.5f}±{e:.5f}, z={z:+.2f}")
    print(f"  chi2/dof = {chi2:.2f}/6")

    print("\n=== 2. CONVERGENCE: eps_inv(k) = c2 * (k^2/n) / (1 + c2 * (k^2/n)) vs constant (insulating) ===")
    # Note: DH form eps_inv(x) = x / (x + kappa^2/n) = c2 * x / (1 + c2 * x) where x = k^2/n.
    # For overscreened dense fluids (c2 < 0), fit linear eps_inv(x) = c2 * x on small x (|x| <= 1.0).
    for gas in ["1", "2"]:
        for na2 in [1e-6, 1e-4, 1e-2, 0.1, 0.4]:
            sub = [r for r in fss if r["gas"] == gas and abs(r["na2"] - na2) < 1e-12]
            xs, ys, es = [], [], []
            for r in sub:
                for l in range(1, 7):
                    x = 4.0 * math.pi * l * (l + 1) / r["N"]
                    if na2 <= 0.01 and x <= 2.5:
                        xs.append(x); ys.append(r[f"eps{l}"]); es.append(r[f"eps{l}_err"])
                    elif na2 >= 0.1 and x <= 1.5:
                        xs.append(x); ys.append(r[f"eps{l}"]); es.append(r[f"eps{l}_err"])
            xs, ys, es = np.array(xs), np.array(ys), np.array(es)
            w = 1.0 / (es * es)
            # Fit 1: linear conducting model y = c2 * x (for small x)
            c2_lin = float(np.sum(w * xs * ys) / np.sum(w * xs * xs))
            c2_lin_err = float(1.0 / np.sqrt(np.sum(w * xs * xs)))
            chi2_lin = float(np.sum(w * (ys - c2_lin * xs) ** 2))
            # Fit 2: constant insulating model y = const
            c0 = float(np.sum(w * ys) / np.sum(w))
            c0_err = float(1.0 / np.sqrt(np.sum(w)))
            chi2_const = float(np.sum(w * (ys - c0) ** 2))
            # Fit 3: Padé/DH conducting model y = x / (x + k2) on ALL points with x <= 6.0 (dilute)
            extra = ""
            if na2 <= 0.01:
                xa, ya, ea = [], [], []
                for r in sub:
                    for l in range(1, 7):
                        x = 4.0 * math.pi * l * (l + 1) / r["N"]
                        if x <= 6.0:
                            xa.append(x); ya.append(r[f"eps{l}"]); ea.append(r[f"eps{l}_err"])
                xa, ya, ea = np.array(xa), np.array(ya), np.array(ea)
                wa = 1.0 / (ea * ea)
                grid = np.linspace(1.0, 20.0, 1901)
                losses = [np.sum(wa * (ya - xa / (xa + k2)) ** 2) for k2 in grid]
                best = int(np.argmin(losses))
                k2_fit = grid[best]
                chi2_dh = losses[best]
                # 1-sigma from Delta chi2 = 1
                ok = grid[np.array(losses) <= chi2_dh + 1.0]
                k2_err = 0.5 * (ok[-1] - ok[0])
                extra = f" | DH-fit k^2/n={k2_fit:.2f}±{k2_err:.2f} (chi2={chi2_dh:.1f}/{len(xa)-1})"
            # Also report N=max eps1 and eps3
            rmax = max(sub, key=lambda r: r["N"])
            print(f"  Gas {gas} na2={na2:7.1g} (n_pts={len(xs):2d}): lin c2={c2_lin:+.4f}±{c2_lin_err:.4f} (chi2={chi2_lin:5.1f}/{len(xs)-1}) "
                  f"| const={c0:+.4f}±{c0_err:.4f} (chi2={chi2_const:6.1f}/{len(xs)-1}){extra} "
                  f"| Nmax={rmax['N']} e1={rmax['eps1']:+.4f}±{rmax['eps1_err']:.4f}")

    print("\n=== 3. DIRECT FULL vs EFFECTIVE PLASMA COMPARISON (na2=1e-6) ===")
    pairs = [
        ("Gas 1", "1", 100, "asym", 60),
        ("Gas 1", "1", 200, "asym", 120),
        ("Gas 1", "1", 400, "asym", 240),
        ("Gas 2", "2", 90, "sym", 60),
        ("Gas 2", "2", 180, "sym", 120),
        ("Gas 2", "2", 360, "sym", 240),
    ]
    for label, g_full, Nf, g_eff, Ne in pairs:
        rf = [r for r in fss if r["gas"] == g_full and r["N"] == Nf and abs(r["na2"] - 1e-6) < 1e-12][0]
        re = [r for r in eff if r["gas"] == g_eff and r["N"] == Ne and abs(r["na2"] - 1e-6) < 1e-12][0]
        zs = [(rf[f"eps{l}"] - re[f"eps{l}"]) / math.hypot(rf[f"eps{l}_err"], re[f"eps{l}_err"]) for l in range(1, 7)]
        chi2 = sum(z * z for z in zs)
        print(f"  {label} N={Nf:3d} vs Eff N={Ne:3d}: eps1=({rf['eps1']:+.4f} vs {re['eps1']:+.4f}) "
              f"eps3=({rf['eps3']:+.4f} vs {re['eps3']:+.4f}) eps6=({rf['eps6']:+.4f} vs {re['eps6']:+.4f}) "
              f"z={[round(z,2) for z in zs]} chi2/6={chi2:.2f}/6")

    print("\n=== 4. EXACT ENERGY DECOMPOSITION (FULL - (pair + EFFECTIVE), na2=1e-8, 1e-6, 1e-4) ===")
    for label, g_full, N1, N2, c1, c2, g_eff, Ne1, Ne2, ce1, ce2 in [
        ("Gas 1", "1", 40, 60, math.sqrt(27/5), -2/3*math.sqrt(27/5), "asym", 40, 20, math.sqrt(0.6), -2*math.sqrt(0.6)),
        ("Gas 2", "2", 60, 30, -math.sqrt(5/3), 2*math.sqrt(5/3), "sym", 30, 30, -math.sqrt(5/3), math.sqrt(5/3)),
    ]:
        N = N1 + N2; Ne = Ne1 + Ne2; Nmin = min(N1, N2); alpha = -0.5 * c1 * c2
        shift_full = 0.25 * (N1 * c1**2 + N2 * c2**2) * math.log(N / (2 * math.pi))
        shift_eff = 0.25 * (Ne1 * ce1**2 + Ne2 * ce2**2) * math.log(Ne / (2 * math.pi))
        # Also note shift from r0=ell_full to r0=ell_eff cancels in global neutrality! Wait: check!
        # E_eff_raw(unit sphere) = Ne * e_eff - shift_eff.
        for na2 in [1e-8, 1e-6, 1e-4]:
            rf = [r for r in dscan if r["gas"] == g_full and abs(r["na2"] - na2) < 1e-13][0]
            re = [r for r in eff if r["gas"] == g_eff and r["N"] == Ne and abs(r["na2"] - na2) < 1e-13][0]
            u_min = 2 * math.pi * na2 / N
            E_int = Nmin * alpha * (math.log(u_min) + 1.0 / (alpha - 1.0))
            E_eff_raw = Ne * re["e_per_n"] - shift_eff
            e_pred = (E_int + E_eff_raw + shift_full) / N
            e_pred_err = (Ne / N) * re["e_per_n_err"]
            diff = rf["e_per_n"] - e_pred
            d_err = math.hypot(rf["e_per_n_err"], e_pred_err)
            print(f"  {label} na2={na2:.0e}: meas={rf['e_per_n']:.4f}±{rf['e_per_n_err']:.4f}, pred={e_pred:.4f}±{e_pred_err:.4f}, diff={diff:+.4f}±{d_err:.4f}")

    print("\n=== 5. TIGHT TRIMER FRACTION POWER-LAW FIT (na2 in [1e-8, 1e-3]) ===")
    for gas, ex_th in [("1", 0.4), ("2", 1.0 / 6.0)]:
        sub = [r for r in dscan if r["gas"] == gas and 1e-8 <= r["na2"] <= 1e-3]
        lx = np.log([r["na2"] for r in sub])
        ly = np.log([r["f_tri_4a"] for r in sub])
        sy = np.array([max(r["f_tri_4a_err"] / r["f_tri_4a"], 0.01) for r in sub])
        w = 1.0 / (sy * sy)
        # Fit slope on [1e-8, 3e-4] (truly dilute)
        A = np.vstack([np.ones_like(lx), lx]).T
        Aw = A * w[:, None]
        cov = np.linalg.inv(A.T @ Aw)
        b0, slope = cov @ (Aw.T @ ly)
        slope_err = math.sqrt(cov[1, 1])
        print(f"  Gas {gas}: measured slope = {slope:.4f}±{slope_err:.4f} (theory {ex_th:.4f})")
        for r in sub:
            print(f"    na2={r['na2']:.0e}: f_tri_4a={r['f_tri_4a']:.5f}±{r['f_tri_4a_err']:.5f}, f_tri_4a/(na2)^{ex_th:.3f} = {r['f_tri_4a']/(r['na2']**ex_th):.3f}")

    print("\n=== 6. PAIR SEPARATION LAW vs THEORY (na2=1e-8, 1e-6) ===")
    for gas, alpha0 in [("1", 3.6), ("2", 10.0 / 3.0)]:
        for na2 in [1e-8, 1e-6]:
            r = [x for x in dscan if x["gas"] == gas and abs(x["na2"] - na2) < 1e-13][0]
            print(f"  Gas {gas} na2={na2:.0e}: <s/a>={r['mean_nn_a']:.3f} (inf {(alpha0-2)/(alpha0-3):.3f}), "
                  f"P<2a={r['f_lt2a']:.4f} (th {1-2**(2-alpha0):.4f}), P<4a={r['f_lt4a']:.4f} (th {1-4**(2-alpha0):.4f}), "
                  f"P<10a={r['f_lt10a']:.4f} (th {1-10**(2-alpha0):.4f})")

    print("\n=== 7. TORUS EWALD vs SPHERE (at matching k^2/n) ===")
    for r in torus:
        k10 = 4 * math.pi**2 / r["N"]
        k11 = 8 * math.pi**2 / r["N"]
        k20 = 16 * math.pi**2 / r["N"]
        print(f"  gas={r['gas']:4s} N={r['N']:3d} na2={r['na2']:8.5g}: "
              f"k10^2/n={k10:.3f} e10={r['eps_10']:+.4f}±{r['eps_10_err']:.4f} | "
              f"k11^2/n={k11:.3f} e11={r['eps_11']:+.4f}±{r['eps_11_err']:.4f} | "
              f"k20^2/n={k20:.3f} e20={r['eps_20']:+.4f}±{r['eps_20_err']:.4f}")

    print("\n=== 8. INSULATING CONTROL (Herland 2012, sym Q2^2=6.0 vs 3.0, eta=2e-3) ===")
    for r in bench:
        if r["gas"] == "sym" and abs(r["na2"] - 0.00254648) < 1e-6:
            print(f"  N={r['N']:3d} e/N={r['e_per_n']:+.4f} eps1={r['eps1']:.4f}±{r['eps1_err']:.4f} "
                  f"eps3={r['eps3']:.4f}±{r['eps3_err']:.4f} eps6={r['eps6']:.4f}±{r['eps6_err']:.4f}")

    print("\n=== 9. ULTRA-DENSE CHECK & S_nn(l=1) (no phase separation anywhere) ===")
    for gas in ["1", "2"]:
        sub = [r for r in dscan if r["gas"] == gas]
        print(f"  Gas {gas}: max S_nn(1) = {max(r['snn1'] for r in sub):.3f} (at na2={max(sub, key=lambda r:r['snn1'])['na2']}), "
              f"min S_nn(1) = {min(r['snn1'] for r in sub):.3f} (at na2={min(sub, key=lambda r:r['snn1'])['na2']})")


if __name__ == "__main__":
    main()
