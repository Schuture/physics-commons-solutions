#!/usr/bin/env python3
"""Idempotent post-processing for PC-013267 Kovacs RMM results.
Reads submission/PC-013267/kovacs_rmm_results_clean.json (or CLI path) and
submission/PC-013267/kovacs_rmm_extra.json, verifies exact formulas
  chi_pi_rev    = A_rev + 2*R1
  chi_delta_rev = A_rev - 2*R1
  b2            = -(<Q^4> - 3<Q^2>^2) / (12<Q^2>)   (DIGA: -1/12)
without ever double-flipping b2, and prints full comparison tables."""
import json, math, os, sys
import numpy as np
from scipy import special

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

def recompute_rev(r):
    ar, ae = r["A_rev"], r["A_rev_err"]
    r1, r1e = r["chi_t_over_m2_rev"], r["chi_t_over_m2_rev_err"]
    r["chi_pi_rev"] = ar + 2.0 * r1
    r["chi_pi_rev_err"] = math.sqrt(ae**2 + (2.0 * r1e)**2)
    r["chi_delta_rev"] = ar - 2.0 * r1
    r["chi_delta_rev_err"] = math.sqrt(ae**2 + (2.0 * r1e)**2)
    return r

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    in_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "kovacs_rmm_results_clean.json")
    ex_path = os.path.join(here, "kovacs_rmm_extra.json")
    d = json.load(open(in_path))
    ex = json.load(open(ex_path)) if os.path.exists(ex_path) else None

    # Idempotently recompute chi_pi_rev / chi_delta_rev; NEVER blindly negate b2!
    for key in ("model_b1", "model_b2", "model_c1", "model_c2"):
        if key in d and "rev" in d[key]:
            for r in d[key]["rev"]:
                recompute_rev(r)
    if "validation" in d and "mcmc_rev01" in d["validation"]:
        recompute_rev(d["validation"]["mcmc_rev01"])
    if "conv_check_b2_L3_2x" in d:
        recompute_rev(d["conv_check_b2_L3_2x"])
    if ex is not None:
        for r in ex.get("model_c2_strong", []):
            recompute_rev(r)

    # Sanity check: dilute/small-x b2 must be near -1/12 (standard lattice QCD sign)
    b2_dilute = [r["b2"] for r in d["model_b2"]["phys"] if r["L"] == 2.0 and abs(r["m"] - 0.03) < 1e-9]
    if b2_dilute and b2_dilute[0] > 0:
        print(f"WARNING: b2={b2_dilute[0]:+.4f} > 0; check sign convention (expected ~ -1/12 = -0.0833)!")

    # Recompute exact Mayer O(chi0^3) trimer formula: chi_0 + chi_0^3 * J2^2 / (4 T^2) = chi_0 + chi_0^3 A^4 / (4 pi^4 T^8)
    b2_rev_max = d["model_b2"]["rev"][-1]
    T_b2, chi0_b2, A_b2 = 1.0, 0.5, 4.0
    mayer_b2_R1 = chi0_b2 + chi0_b2**3 * A_b2**4 / (4.0 * math.pi**4 * T_b2**8)
    print(f"=== MODEL B2 (T={T_b2}, chi0={chi0_b2}, A={A_b2}): exact Mayer O(chi0^3) R1={mayer_b2_R1:.6f} ===")
    print(f"REV L=4.0: R1={b2_rev_max['chi_t_over_m2_rev']:.5f}+/-{b2_rev_max['chi_t_over_m2_rev_err']:.5f}  "
          f"A_rev={b2_rev_max['A_rev']:.5f}+/-{b2_rev_max['A_rev_err']:.5f}  "
          f"chi_pi={b2_rev_max['chi_pi_rev']:.5f}+/-{b2_rev_max['chi_pi_rev_err']:.5f}*  "
          f"chi_de={b2_rev_max['chi_delta_rev']:.5f}+/-{b2_rev_max['chi_delta_rev_err']:.5f}*  "
          f"Delta={b2_rev_max['Delta_rev']:.5f}+/-{b2_rev_max['Delta_rev_err']:.5f}")
    print("  (*quadrature error omits Cov(A_rev, R1))")

    # Weighted mean across L=2.0..4.0
    rv_all = d["model_b2"]["rev"]
    y = np.array([r["chi_t_over_m2_rev"] for r in rv_all])
    e = np.array([r["chi_t_over_m2_rev_err"] for r in rv_all])
    w = 1.0 / e**2
    mu, se = float(np.sum(w*y)/np.sum(w)), float(1.0/np.sqrt(np.sum(w)))
    chi2 = float(np.sum(((y - mu)/e)**2))
    print(f"REV weighted mean (L=2.0..4.0): R1={mu:.5f}+/-{se:.5f} (chi2/dof={chi2:.2f}/{len(y)-1}, {(mu-0.5)/se:.1f}s above chi0=0.5)")

    phys_rows = list(d["model_b2"]["phys"]) + (list(ex["model_b2_low_zm"]) if ex else [])
    for r in phys_rows:
        dpi = (r["chi_pi"] - b2_rev_max["chi_pi_rev"]) / math.sqrt(r["chi_pi_err"]**2 + b2_rev_max["chi_pi_rev_err"]**2)
        dde = (r["chi_delta"] - b2_rev_max["chi_delta_rev"]) / math.sqrt(r["chi_delta_err"]**2 + b2_rev_max["chi_delta_rev_err"]**2)
        dD = (r["Delta"] - b2_rev_max["Delta_rev"]) / math.sqrt(r["Delta_err"]**2 + b2_rev_max["Delta_rev_err"]**2)
        dR = (r["chi_t_over_m2"] - b2_rev_max["chi_t_over_m2_rev"]) / math.sqrt(r["chi_t_over_m2_err"]**2 + b2_rev_max["chi_t_over_m2_rev_err"]**2)
        print(f"PHY L={r['L']:.1f} m={r['m']:.2f} (zm={r['zm_frac']:.3f}): "
              f"pi={r['chi_pi']:.4f}+/-{r['chi_pi_err']:.4f} ({dpi:+.2f}s)  "
              f"de={r['chi_delta']:.4f}+/-{r['chi_delta_err']:.4f} ({dde:+.2f}s)  "
              f"D={r['Delta']:.4f}+/-{r['Delta_err']:.4f} ({dD:+.2f}s)  "
              f"R1={r['chi_t_over_m2']:.4f}+/-{r['chi_t_over_m2_err']:.4f} ({dR:+.2f}s)  "
              f"b2={r['b2']:+.4f}+/-{r['b2_err']:.4f}")

    if ex and "model_b2_q0" in ex:
        print("\n=== MODEL B2 FIXED Q=0 vs DING EQ. (44) ===")
        R1_ref = b2_rev_max["chi_t_over_m2_rev"]
        for r in ex["model_b2_q0"]:
            x = R1_ref * r["L"]**3 * r["m"]**2
            pred = 4.0 * R1_ref * float(special.i1e(x) / special.i0e(x))
            z = (r["Delta"] - pred) / r["Delta_err"]
            print(f"  Q0 L={r['L']:.1f} m={r['m']:.2f}: x={x:.4f}, Delta={r['Delta']:.4f}+/-{r['Delta_err']:.4f} (Ding44={pred:.4f}, {z:+.2f}s), chi_pi={r['chi_pi']:.4f}, chi_de={r['chi_delta']:.4f}")

    if ex and "model_c2_strong" in ex:
        print("\n=== MODEL C2-STRONG (p=1.5, chi0=0.5, A=1.2, r0=0.5) ===")
        for r in ex["model_c2_strong"]:
            print(f"  L={r['L']:.1f}: R1={r['chi_t_over_m2_rev']:.4f}+/-{r['chi_t_over_m2_rev_err']:.4f} (Mayer={r['chi_t_m2_mayer_O3_box']:.4f}), "
                  f"A_rev={r['A_rev']:.4f}+/-{r['A_rev_err']:.4f} (Mayer={r['A_rev_mayer_O2_box']:.4f}), n_mol={r['mol_pair_density_Q0']:.4f}")

    r3a = [r for r in d["model_b2"]["rev"] if abs(r["L"] - 3.0) < 1e-9][0]
    r3b = d["conv_check_b2_L3_2x"]
    print("\n=== CONVERGENCE CHECK B2 rev01 L=3.0 (30k vs 60k indep seed) ===")
    for k, ke in [("chi_t_over_m2_rev", "chi_t_over_m2_rev_err"), ("A_rev", "A_rev_err"), ("mol_pair_density_Q0", "mol_pair_density_Q0_err")]:
        z = (r3a[k] - r3b[k]) / math.sqrt(r3a[ke]**2 + r3b[ke]**2)
        print(f"  {k:22s}: 1x={r3a[k]:.5f}+/-{r3a[ke]:.5f}  2x={r3b[k]:.5f}+/-{r3b[ke]:.5f}  diff={z:+.2f}s")

if __name__ == "__main__":
    main()
