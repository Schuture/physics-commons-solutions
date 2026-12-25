#!/usr/bin/env python3
"""Summarize and plot PC-013944 results from benchmarks_2512.json, results_scan.json,
results_dynamical.json, and results_convergence.json.
"""
import json, math, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = os.path.dirname(os.path.abspath(__file__))


def load(name):
    p = os.path.join(D, name)
    return json.load(open(p)) if os.path.exists(p) else None


def main():
    scan = load("results_scan.json")
    dyn = load("results_dynamical.json")
    conv = load("results_convergence.json")
    bm = load("benchmarks_2512.json")

    if scan is None:
        print("results_scan.json not found yet.")
        return

    ns = scan["ns"]
    print("=== SUMMARY: Max Tc vs n (gapped single-flavor QM, D0 in [0.2..1.5] V/nm, ne in [0.15..2.1]e12) ===")
    print(f"{'n':>3} | {'T1(g0)':>9} {'Bk2':>5} {'L':>2} | {'T1(sN)':>8} | {'T1(4g/n)':>8} | {'T1(g/n)':>8} | {'T2(g0)':>9} {'(sngl)':>8} | {'T2(4g/n)':>8} | {'T2(g/n)':>8} | {'maxRho':>6} {'Bk2s':>5}")
    for n in ns:
        o = scan["per_n_opt"][str(n)]
        t1c = o["tier1_const_g0_all"]
        t1s = o["tier1_sqrt_n_all"]
        t1i4 = o["tier1_inv_n_norm4_all"]
        t1i = o["tier1_inv_n_all"]
        t2c = o["tier2_const_g0_all"]
        t2sg = o["tier2_const_g0_single"]
        t2i4 = o["tier2_inv_n_norm4_all"]
        t2i = o["tier2_inv_n_all"]
        mr = o["max_rho_sp_gapped"]
        bs = o["max_Bk2_single"]
        # Retrieve best_L for t1c
        match = [r for r in scan["rows"] if r["n"] == n and r["D0_V_nm"] == t1c["D0"] and r["ne_1e12"] == t1c["ne"]]
        bL = match[0]["tier1"]["const_g0"]["best_L"] if match else None
        print(f"{n:3d} | {t1c['val']:9.1f} {t1c['Bk2_sp']:5.2f} {str(bL):>2} | {t1s['val']:8.1f} | {t1i4['val']:8.1f} | {t1i['val']:8.1f} | "
              f"{t2c['val']:9.1f} {(t2sg['val'] if t2sg else 0):8.1f} | {t2i4['val']:8.1f} | {t2i['val']:8.1f} | "
              f"{mr['val']:6.2f} {(bs['val'] if bs else 0):5.2f}")

    # Plot 1: Tc_max(n) across models & g(n) scalings + B*k_F^2 saturation
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.4), dpi=150)

    ax = axes[0]
    ax.plot(ns, [scan["per_n_opt"][str(n)]["tier1_const_g0_all"]["val"] for n in ns], "o-", label="Tier 1: const $g_0$ (no $Z$)")
    ax.plot(ns, [scan["per_n_opt"][str(n)]["tier1_sqrt_n_all"]["val"] for n in ns], "s--", label="Tier 1: $g_0(4/n)^{1/2}$")
    ax.plot(ns, [scan["per_n_opt"][str(n)]["tier1_inv_n_norm4_all"]["val"] for n in ns], "^:", label="Tier 1: $g_0(4/n)$")
    ax.plot(ns, [scan["per_n_opt"][str(n)]["tier1_inv_n_all"]["val"] for n in ns], "v:", label="Tier 1: $g_0/n$")
    if dyn and dyn.get("Z_effect"):
        zn = [r["n"] for r in dyn["Z_effect"]]
        ax.plot(zn, [max(r["const_g0"]["Tc_mK"], 1.0) for r in dyn["Z_effect"]], "D-", lw=1.6, label="Tier 1: const $g_0$ + full $Z$")
    ax.set_yscale("log")
    ax.set_ylim(1, 1e4)
    ax.set_xlabel("Layer number $n$")
    ax.set_ylabel(r"$\max_{n_e, D} T_c$ (mK)")
    ax.set_title("Circular-FS phonon LGE (Tier 1)")
    ax.legend(fontsize=7.5)
    ax.grid(True, alpha=0.3)

    ax = axes[1]
    ax.plot(ns, [scan["per_n_opt"][str(n)]["tier2_const_g0_all"]["val"] for n in ns], "o-", label="Tier 2: const $g_0$ (all gapped)")
    ax.plot(ns, [max(scan["per_n_opt"][str(n)]["tier2_const_g0_single"]["val"], 1e-3) if scan["per_n_opt"][str(n)]["tier2_const_g0_single"] else 1e-3 for n in ns], "o--", label="Tier 2: const $g_0$ (single FS)")
    ax.plot(ns, [max(scan["per_n_opt"][str(n)]["tier2_sqrt_n_all"]["val"], 1e-3) for n in ns], "s--", label="Tier 2: $g_0(4/n)^{1/2}$")
    ax.plot(ns, [max(scan["per_n_opt"][str(n)]["tier2_inv_n_norm4_all"]["val"], 1e-3) for n in ns], "^:", label="Tier 2: $g_0(4/n)$")
    ax.set_yscale("log")
    ax.set_ylim(1e-1, 1e5)
    ax.set_xlabel("Layer number $n$")
    ax.set_ylabel(r"$\max_{n_e, D} T_c$ (mK)")
    ax.set_title("SWMc + Bloch + TW pair-breaking (Tier 2)")
    ax.legend(fontsize=7.5)
    ax.grid(True, alpha=0.3)

    ax = axes[2]
    if dyn and dyn.get("fixed_D0_ne_limit"):
        for grp in dyn["fixed_D0_ne_limit"]:
            seq = grp["seq"]
            ax.plot([s["n"] for s in seq], [s["avg_Bk2"] for s in seq], "o-",
                    label=f"$D_0={grp['D0']}, n_e={grp['ne_1e12']}$")
            ax.axhline(grp["chiral_inf_Bk2"], ls="--", alpha=0.45, color="gray")
    ax.axhline(2.5, ls=":", color="red", alpha=0.6, label=r"$L=1\to 3$ ($\mathcal{B}k_F^2\approx 2.5$)")
    ax.set_xlabel("Layer number $n$")
    ax.set_ylabel(r"$\overline{\mathcal{B}k^2}$ (pair FS)")
    ax.set_title(r"Saturation of $\overline{\mathcal{B}k^2}$ at fixed $(D_0, n_e)$")
    ax.legend(fontsize=7.5)
    ax.grid(True, alpha=0.3)

    plt.tight_layout()
    out_png = os.path.join(D, "summary_PC013944.png")
    plt.savefig(out_png)
    print(f"\nSaved plot: {out_png}")

    if dyn and dyn.get("rpa_kl"):
        print("\n=== Tier 4 Static RPA Kohn-Luttinger cross-check ===")
        for r in dyn["rpa_kl"]:
            print(f"  n={r['n']:2d} ({r['D0']},{r['ne']},{r['topo']}): lam_KL={r['lambda_best']:.4f} (m={r['best_irrep']})")

    if conv:
        print("\n=== Convergence checks ===")
        for k in ("hartree", "fs_mesh", "dyn_cutoff", "surface_conv"):
            if conv.get(k):
                print(f"  [{k}]: {len(conv[k])} rows")


if __name__ == "__main__":
    main()
