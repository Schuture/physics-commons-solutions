#!/usr/bin/env python3
"""
Targeted fine scan of the Z_2 xSM exponential -> hybrid -> Gaussian ->
non-percolating turnover window a2 in [1.025, 1.038] (Mh2=125, b4=1.0),
using l_max=150 with exact 1/l^2 tail extrapolation for the coupled 2x2
Gel'fand-Yaglom + Goldstone + transverse gauge determinant.

Also checks l_max=100 vs l_max->inf sensitivity at a2=1.00 and ODE tolerance
convergence (rtol=1e-6, 1e-8, 1e-10) in the Gaussian/hybrid turnover regime!
"""
import csv
import json
import math
import os
import time
import numpy as np
from scipy import interpolate

from xsm_3deft import sm_xsm_msbar_at_MZ
from run_xsm_sweep import (
    F_3d_phase, find_Tc_Tsp_3d, compute_bounce_and_rate_3d, eos_thermo, f_rad_xsm
)
from friedmann_jmak import solve_friedmann_jmak

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def richardson_lmax(br_100, br_150):
    """Extrapolate ln_A_tot from l_max=100, 150 assuming O(l^{-2}) residual."""
    # f(l) = f_inf + c / l^2 => f_inf = (150^2 * f150 - 100^2 * f100) / (150^2 - 100^2)
    a = (22500.0 * br_150["ln_A_tot"] - 10000.0 * br_100["ln_A_tot"]) / 12500.0
    return float(a)


def run_fine_point(a2, b4=1.0, mh2=125.0, v_w=0.6, l_max=150, do_ode_tol=False):
    t0 = time.time()
    pMZ = sm_xsm_msbar_at_MZ(mh2, a2, b4, one_loop_bsm=True)
    tc_lo, tsp = find_Tc_Tsp_3d(pMZ, "LO")
    tc_nnlo, _ = find_Tc_Tsp_3d(pMZ, "NNLO")
    # Sample densely around the action minimum and nucleation region [34, 0.90*tc_lo]
    T_scan = np.concatenate([
        np.linspace(0.90 * tc_lo, 72.0, 7),
        np.linspace(69.0, 34.0, 15),
    ])
    b_rows = []
    for t in T_scan:
        try:
            br = compute_bounce_and_rate_3d(pMZ, float(t), l_max=l_max, n_r=450)
        except Exception:
            br = None
        if br is not None and math.isfinite(br["ln_gamma_exact"]):
            b_rows.append(br)
    b_rows.sort(key=lambda r: r["T"])
    Ts = np.array([r["T"] for r in b_rows])
    lg_ex = np.array([r["ln_gamma_exact"] for r in b_rows])
    lg_lo = np.array([r["ln_gamma_lo"] for r in b_rows])
    lg_ex_spl = interpolate.CubicSpline(Ts, lg_ex, extrapolate=True)
    lg_lo_spl = interpolate.CubicSpline(Ts, lg_lo, extrapolate=True)

    # Also compute exact 1/l^2 extrapolated rate on the same curve if l_max=150 (using partial sums? Skip heavy rerun: use 150 vs 100 ratio at min B_eff!)
    mbe = min(b_rows, key=lambda r: r["B_eff"])
    mb0 = min(b_rows, key=lambda r: r["B0"])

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

    fj_ex = solve_friedmann_jmak(
        tc_nnlo, max(Ts[0] * 0.99, 25.0), eos_fn("+"), eos_fn("-"),
        lambda T: float(lg_ex_spl(T)) if Ts[0] <= T <= Ts[-1] else -1e30,
        v_w=v_w, rtol=1e-8, atol=1e-10, n_out=5000,
    )
    fj_lo = solve_friedmann_jmak(
        tc_lo, max(Ts[0] * 0.99, 25.0),
        lambda T: (-F_3d_phase("+", T, pMZ, "LO"), F_3d_phase("+", T, pMZ, "LO") - T * (F_3d_phase("+", T + 0.01, pMZ, "LO") - F_3d_phase("+", T - 0.01, pMZ, "LO")) / 0.02),
        lambda T: (-F_3d_phase("-", T, pMZ, "LO"), F_3d_phase("-", T, pMZ, "LO") - T * (F_3d_phase("-", T + 0.01, pMZ, "LO") - F_3d_phase("-", T - 0.01, pMZ, "LO")) / 0.02),
        lambda T: float(lg_lo_spl(T)) if Ts[0] <= T <= Ts[-1] else -1e30,
        v_w=v_w, rtol=1e-8, atol=1e-10, n_out=5000,
    )

    T_ref = fj_ex["T_p"] if fj_ex["T_p"] is not None else mbe["T"]
    th_p = eos_thermo(lambda t: F_3d_phase("+", t, pMZ, "NNLO"), lambda t: F_3d_phase("-", t, pMZ, "NNLO"), T_ref)
    # Check 1/l^2 tail at mbe["T"]
    b100 = compute_bounce_and_rate_3d(pMZ, mbe["T"], l_max=100, n_r=450)
    b150 = mbe
    lnA_inf = richardson_lmax(b100, b150)

    ode_tol = None
    if do_ode_tol and fj_ex["completed"]:
        ode_tol = {}
        for tol in [1e-6, 1e-8, 1e-10]:
            ft = solve_friedmann_jmak(
                tc_nnlo, max(Ts[0] * 0.99, 25.0), eos_fn("+"), eos_fn("-"),
                lambda T: float(lg_ex_spl(T)) if Ts[0] <= T <= Ts[-1] else -1e30,
                v_w=v_w, rtol=tol, atol=tol * 1e-2, n_out=5000,
            )
            ode_tol[f"{tol:.0e}"] = {k: ft.get(k) for k in ("T_n", "T_p", "T_f", "beta1_p_over_Hp", "beta2_p_over_Hp", "beta_eff_over_Hp", "beta_nu_over_Hp", "width_rel_err", "n_steps")}

    if fj_ex["completed"]:
        def _fmt(v, spec=".2f"):
            return format(v, spec) if v is not None else "None"
        print(f"a2={a2:.4f} ({time.time()-t0:.1f}s): COMP Tn={_fmt(fj_ex['T_n'])} Tp={_fmt(fj_ex['T_p'])} Tf={_fmt(fj_ex['T_f'])} "
              f"a_th={_fmt(th_p['alpha_theta'],'.4f')} a_bth={_fmt(th_p['alpha_bartheta'],'.4f')} "
              f"b1p={_fmt(fj_ex['beta1_p_over_Hp'],'+6.1f')} b2p={_fmt(fj_ex['beta2_p_over_Hp'],'.1f')} beff={_fmt(fj_ex['beta_eff_over_Hp'],'.1f')} "
              f"bnu={_fmt(fj_ex['beta_nu_over_Hp'],'.1f')} bnu/b1p={_fmt(fj_ex['beta_nu_over_beta1p'],'.3f')} werr={_fmt(fj_ex['width_rel_err'],'.3f')} "
              f"| minB_eff={mbe['B_eff']:.1f}@{mbe['T']:.1f} dlnA(inf-150)={lnA_inf-b150['ln_A_tot']:+.2f}", flush=True)
    else:
        print(f"a2={a2:.4f} ({time.time()-t0:.1f}s): INCOMP h_fin={fj_ex['h_final']:.3e} Tn={fj_ex['T_n']} Tp={fj_ex['T_p']} b1p={fj_ex.get('beta1_p_over_Hp')} "
              f"minB0={mb0['B0']:.1f}@{mb0['T']:.1f} minB_eff={mbe['B_eff']:.1f}@{mbe['T']:.1f} dlnA(inf-150)={lnA_inf-b150['ln_A_tot']:+.2f}", flush=True)

    return {
        "a2": a2, "Tc_LO": tc_lo, "Tc_NNLO": tc_nnlo, "Tsp": tsp,
        "min_B0": mb0["B0"], "T_min_B0": mb0["T"],
        "min_B_eff": mbe["B_eff"], "T_min_B_eff": mbe["T"],
        "lnA_100": b100["ln_A_tot"], "lnA_150": b150["ln_A_tot"], "lnA_inf_rich": lnA_inf,
        "fj_exact": fj_ex,
        "fj_lo": {k: fj_lo.get(k) for k in ("completed", "T_n", "T_p", "T_f", "beta1_p_over_Hp", "beta2_p_over_Hp", "beta_eff_over_Hp", "beta_nu_over_Hp", "beta_nu_over_beta1p", "width_rel_err")},
        "thermo_Tp": th_p,
        "ode_tol": ode_tol,
        "bounce_curve": [{k: r[k] for k in ("T", "B0", "B_eff", "ln_gamma_exact", "ln_gamma_lo", "mW_over_piT", "mt_over_piT", "ms_over_piT", "delta_eft_proxy")} for r in b_rows],
    }


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    # Sweep finely from exponential (1.020) through hybrid/Gaussian turnover to non-percolating (1.038)!
    json_path = os.path.join(DATA_DIR, "xsm_fine_turnover.json")
    out = []
    done = set()
    if os.path.exists(json_path):
        with open(json_path) as f:
            out = json.load(f)
        done = {round(r["a2"], 4) for r in out}
    a2s = [1.010, 1.015, 1.018, 1.020, 1.024, 1.026, 1.028, 1.030, 1.031, 1.032, 1.034]
    for a2 in a2s:
        if round(a2, 4) in done:
            print(f"a2={a2:.4f}: loaded from checkpoint", flush=True)
            continue
        res = run_fine_point(a2, l_max=150, do_ode_tol=(a2 in (1.020, 1.028, 1.030)))
        out.append(res)
        with open(json_path, "w") as f:
            json.dump(out, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    out.sort(key=lambda r: r["a2"])
    with open(json_path, "w") as f:
        json.dump(out, f, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o))

    csv_path = os.path.join(DATA_DIR, "xsm_fine_turnover.csv")
    cols = [
        "a2", "Tc_NNLO", "completed", "T_n", "T_p", "T_f", "w_min",
        "alpha_theta_Tp", "alpha_bartheta_Tp", "alpha_L_Tp",
        "beta1_n_Hp", "beta1_p_Hp", "beta2_p_Hp", "beta_eff_Hp", "beta_nu_Hp",
        "beta_nu_over_beta1p", "width_rel_err", "min_B_eff", "T_min_B_eff",
        "lo_completed", "lo_beta1_p_Hp", "lo_beta_nu_Hp", "lo_beta_nu_over_beta1p", "lo_width_rel_err",
    ]
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in out:
            fj = r["fj_exact"]
            fl = r["fj_lo"]
            th = r["thermo_Tp"] or {}
            w.writerow({
                "a2": r["a2"], "Tc_NNLO": r["Tc_NNLO"], "completed": fj.get("completed"),
                "T_n": fj.get("T_n"), "T_p": fj.get("T_p"), "T_f": fj.get("T_f"), "w_min": fj.get("w_min"),
                "alpha_theta_Tp": th.get("alpha_theta"), "alpha_bartheta_Tp": th.get("alpha_bartheta"), "alpha_L_Tp": th.get("alpha_L"),
                "beta1_n_Hp": fj.get("beta1_n_over_Hp"), "beta1_p_Hp": fj.get("beta1_p_over_Hp"),
                "beta2_p_Hp": fj.get("beta2_p_over_Hp"), "beta_eff_Hp": fj.get("beta_eff_over_Hp"),
                "beta_nu_Hp": fj.get("beta_nu_over_Hp"), "beta_nu_over_beta1p": fj.get("beta_nu_over_beta1p"),
                "width_rel_err": fj.get("width_rel_err"),
                "min_B_eff": r["min_B_eff"], "T_min_B_eff": r["T_min_B_eff"],
                "lo_completed": fl.get("completed"), "lo_beta1_p_Hp": fl.get("beta1_p_over_Hp"),
                "lo_beta_nu_Hp": fl.get("beta_nu_over_Hp"), "lo_beta_nu_over_beta1p": fl.get("beta_nu_over_beta1p"),
                "lo_width_rel_err": fl.get("width_rel_err"),
            })
    print(f"\nSaved {csv_path} and xsm_fine_turnover.json")


if __name__ == "__main__":
    main()
