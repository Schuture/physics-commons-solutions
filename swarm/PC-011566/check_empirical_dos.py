#!/usr/bin/env python3
"""Direct nonparametric D_L(omega_0) check of Ji Eq. (9) without the A4*omega^4 assumption.

At N=500, fitting A4*omega^4 up to w_fit > w_T1 underestimates the empirical density
of localized harmonic modes at lower omega_0 because hybridization near w_T1 pushes
participation ratios above 0.12. Because Ji Eq. (9) holds for any D_L(omega_0), this
script evaluates D_L^emp directly from the counted localized harmonic modes inside
each matched bin's [omega_0(E_hi), omega_0(E_lo)] frequency interval.
"""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad

BASE = Path(__file__).resolve().parent


def run_empirical_dos(root: Path = BASE):
    data = root / "data"
    with (data / "scaled_modes.csv").open(newline="", encoding="utf-8") as f:
        modes = list(csv.DictReader(f))
    with (data / "scaled_comparison.csv").open(newline="", encoding="utf-8") as f:
        comp = list(csv.DictReader(f))

    ens_order = [
        "ipl12_Tp0.70", "ipl12_Tp0.35", "ipl12_Tp0.18",
        "ipl6_Tp0.35", "ipl6_Tp0.09",
        "tlj_Tp0.70", "tlj_Tp0.18",
    ]
    ens_map = {lbl: json.loads((data / f"scaled_ens_{lbl}.json").read_text()) for lbl in ens_order}
    ws_by_lbl = {
        lbl: np.array([float(m["omega_h"]) for m in modes if m["label"] == lbl])
        for lbl in ens_order
    }

    # Check empirical power-law exponent alpha_MLE below w_T1
    alpha_audit = []
    for lbl in ens_order:
        e = ens_map[lbl]
        wT1, wfit, wD, N, ncfg = e["w_T1"], e["w_fit_hi"], e["w_D"], e["N"], e["n_cfg"]
        ws = ws_by_lbl[lbl]
        rec = dict(label=lbl, w_T1=wT1, w_fit_hi=wfit)
        for tag, cut in (("w_fit", wfit), ("0.85_wT1", 0.85 * wT1), ("0.75_wT1", 0.75 * wT1)):
            sub = ws[ws <= cut]
            rec[f"n_{tag}"] = int(len(sub))
            rec[f"A4_wD5_{tag}"] = float((5.0 * len(sub) / (3.0 * N * ncfg * (cut ** 5))) * (wD ** 5))
            rec[f"alpha_{tag}"] = float(1.0 / np.mean(np.log(cut / sub)) - 1.0) if len(sub) > 2 else None
        alpha_audit.append(rec)

    # Evaluate exact Ji Eq. (9) using direct nonparametric D_L_emp across primary dmin = 1e-4 W
    out_rows = []
    for r in comp:
        if r["dmin_frac"] != "1e-04":
            continue
        lbl = r["label"]
        e = ens_map[lbl]
        lam = float(r["Lambda"])
        W = float(r["W"])
        E_lo, E_hi = float(r["E_lo"]), float(r["E_hi"])
        dmin = 1e-4 * W
        u_lo, u_hi = float(r["u0_lo"]), float(r["u0_hi"])
        wD, N, ncfg, rho = e["w_D"], e["N"], e["n_cfg"], e["rho"]
        w_lo, w_hi = u_lo * wD, u_hi * wD
        ws = ws_by_lbl[lbl]
        n_h_in_u0 = int(np.sum((ws >= w_lo) & (ws <= w_hi)))
        dl_emp = n_h_in_u0 / (3.0 * N * ncfg * (w_hi - w_lo))
        # Exact bin integral of Ji Eq. (9) with constant bin-averaged D_L_emp over [w_lo, w_hi]
        f_slope = float(r["f_slope"])
        wbar = (lam * e["chi_c_med"] / 2.0) ** (1.0 / 3.0)

        def integrand(E):
            lwe = math.log(W / E)
            w0 = wbar * (lwe ** (1.0 / 3.0))
            u0 = w0 / wD
            c0 = rho * math.log(2.0 * E / dmin) / (6.0 * lam * lwe * lwe)
            return c0 * dl_emp * (f_slope * u0)

        n0_emp = quad(integrand, E_lo, E_hi, epsabs=1e-14, epsrel=1e-10)[0] / (E_hi - E_lo)
        n0_a4 = float(r["n0_band"])
        dl_a4_mean = e["A4_dof"] * (w_hi ** 5 - w_lo ** 5) / (5.0 * (w_hi - w_lo))
        K = int(r["K_1b"])
        exp = float(r["exposure"])
        n_dir = float(r["n0_direct_1b"])
        out_rows.append(dict(
            label=lbl, Lambda=lam, bin=r["bin"], in_support=r["in_support"],
            u0_lo=u_lo, u0_hi=u_hi, n_h_in_u0=n_h_in_u0,
            DL_emp=dl_emp, DL_A4_mean=dl_a4_mean, DL_emp_over_A4=(dl_emp / dl_a4_mean if dl_a4_mean > 0 else None),
            n0_Ji_A4=n0_a4, n0_Ji_emp=n0_emp,
            K_1b=K, exposure=exp, n0_direct_1b=n_dir,
            mu_Ji_A4=n0_a4 * exp, mu_Ji_emp=n0_emp * exp,
            ratio_A4=(n_dir / n0_a4 if n0_a4 > 0 else None),
            ratio_emp=(n_dir / n0_emp if n0_emp > 0 else None),
        ))

    with (data / "scaled_empirical_dos.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)
    (data / "scaled_alpha_audit.json").write_text(json.dumps(alpha_audit, indent=2) + "\n", encoding="utf-8")

    for bname, lam in (("W_0.05_0.70", 0.0156), ("W_0.10_0.50", 0.025), ("W_0.05_0.70", 0.025), ("W_0.05_0.70", 0.040)):
        sub = [x for x in out_rows if x["bin"] == bname and abs(x["Lambda"] - lam) < 1e-6]
        tk = sum(x["K_1b"] for x in sub)
        ta = sum(x["mu_Ji_A4"] for x in sub)
        te = sum(x["mu_Ji_emp"] for x in sub)
        print(f"{bname:11s} L={lam:.4f}: K={tk:2d} | mu_A4={ta:5.2f} (K/mu={tk/ta:.3f}) | mu_emp={te:5.2f} (K/mu={tk/te:.3f})")


if __name__ == "__main__":
    run_empirical_dos()
