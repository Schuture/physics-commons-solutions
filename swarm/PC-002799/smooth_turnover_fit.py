#!/usr/bin/env python3
"""Smooth 1/T degree-4 polynomial fit to ln Gamma(T) on [32, 80] GeV for the
fine xSM turnover scan (removes ~1-unit path-deformation ripple in B_eff(T))
and re-solve coupled Friedmann + JMAK ODEs across a2 in [1.020, 1.038]."""
import csv
import json
import math
import numpy as np

from xsm_3deft import sm_xsm_msbar_at_MZ
from run_xsm_sweep import F_3d_phase, eos_thermo, f_rad_xsm
from friedmann_jmak import solve_friedmann_jmak


def main(v_w=0.6):
    with open("submission/PC-002799/data/xsm_fine_turnover.json") as f:
        data = json.load(f)
    rows = []
    for r in data:
        a2 = r["a2"]
        bc = [x for x in r["bounce_curve"] if 32.0 <= x["T"] <= 80.0 and math.isfinite(x["ln_gamma_exact"]) and x["B_eff"] > -50]
        Ts = np.array([x["T"] for x in bc])
        lgs = np.array([x["ln_gamma_exact"] for x in bc])
        u = 50.0 / Ts
        coef = np.polyfit(u, lgs, 4)
        fit = np.polyval(coef, u)
        rmse = float(np.sqrt(np.mean((lgs - fit) ** 2)))
        pMZ = sm_xsm_msbar_at_MZ(125.0, a2, 1.0, one_loop_bsm=True)

        def eos_fn(phase):
            def _e(T):
                fn = lambda tt: F_3d_phase(phase, tt, pMZ, "NNLO", xi=0.0)
                h = 2e-4 * T
                pts = [fn(T + k * h) for k in (-2, -1, 0, 1, 2)]
                if any(x is None for x in pts):
                    fr = f_rad_xsm(T)
                    return -fr, -3.0 * fr
                fm2, fm1, f0, fp1, fp2 = pts
                df = (-fp2 + 8 * fp1 - 8 * fm1 + fm2) / (12 * h)
                return -f0, f0 - T * df
            return _e

        fj = solve_friedmann_jmak(
            r["Tc_NNLO"], max(float(Ts[0]) * 0.99, 25.0), eos_fn("+"), eos_fn("-"),
            lambda T, _c=coef, _t0=float(Ts[0]), _t1=float(Ts[-1]): float(np.polyval(_c, 50.0 / T)) if _t0 <= T <= _t1 else -1e30,
            v_w=v_w, rtol=1e-8, atol=1e-10, n_out=5000,
        )
        th = eos_thermo(lambda t: F_3d_phase("+", t, pMZ, "NNLO"), lambda t: F_3d_phase("-", t, pMZ, "NNLO"), fj["T_p"]) if fj.get("T_p") else {}
        raw_fj = r["fj_exact"]
        rows.append({
            "a2": a2, "fit_rmse_lnG": round(rmse, 4), "completed": fj["completed"], "h_final": fj["h_final"],
            "T_n": fj.get("T_n"), "T_p": fj.get("T_p"), "T_f": fj.get("T_f"), "w_min": fj.get("w_min"),
            "alpha_theta_Tp": th.get("alpha_theta"), "alpha_bartheta_Tp": th.get("alpha_bartheta"),
            "alpha_L_Tp": th.get("alpha_L"),
            "beta1_n_Hp": fj.get("beta1_n_over_Hp"), "beta1_p_Hp": fj.get("beta1_p_over_Hp"),
            "beta2_p_Hp": fj.get("beta2_p_over_Hp"), "beta_eff_Hp": fj.get("beta_eff_over_Hp"),
            "beta_nu_Hp": fj.get("beta_nu_over_Hp"), "beta_nu_over_beta1p": fj.get("beta_nu_over_beta1p"),
            "width_rel_err": fj.get("width_rel_err"),
            "raw_beta1_p_Hp": raw_fj.get("beta1_p_over_Hp"), "raw_beta_nu_Hp": raw_fj.get("beta_nu_over_Hp"),
            "min_B_eff": r["min_B_eff"], "T_min_B_eff": r["T_min_B_eff"],
        })
        print(f"a2={a2:.3f} rmse={rmse:.2f} comp={fj['completed']} Tn={fj.get('T_n')} Tp={fj.get('T_p')} "
              f"b1p={fj.get('beta1_p_over_Hp')} b2p={fj.get('beta2_p_over_Hp')} bnu={fj.get('beta_nu_over_Hp')} werr={fj.get('width_rel_err')}", flush=True)

    out_path = "submission/PC-002799/data/xsm_fine_turnover_smooth.csv"
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
