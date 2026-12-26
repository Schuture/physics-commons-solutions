#!/usr/bin/env python3
"""
Extra checks for PC-001261:
1. Working forward-in-time 2-ODE M5b trajectory reaching modern Earth
   (T_p ~ 1623 K, W ~ 0.50 OM, Q ~ 38 TW) from a hotter, drier Archean mantle
   and quantifying dynamic tracking error |W(t) - W_eq(T_p(t))|.
2. M4 grain-damage sensitivity to fixed vs evolving lithospheric T_l.
3. N=4000 MC check on M1, M2, M3, M4, M5b (confirming <=0.015 SE).
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mantle_thermal_models as mm


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))

    # 1. Forward 2-ODE M5b search/check hitting modern T_p~1623 K, Q~38 TW, W~0.50 OM
    # Use A_regas_K = 15000 K (Ea_eff = 300 - 1.5*8.314*15 = 113 kJ/mol -> b0 ~ +2.0!)
    tf, Tf, Wf, Qf = mm.run_water_coupled_forward(
        T_p_init=1900.0, w_init_om=0.10, Ea_kJ=300.0, r_water=1.5, A_regas_K=15000.0,
        x_w_0=0.50, tau_w_gyr=0.4, ur_conv=0.30, qc_now=7.0e12, dt_myr=5.0
    )
    W_eq = np.array([0.50 * mm.Q_M5_water_qss(float(T), 300.0, 1.5, 15000.0)[1] for T in Tf])
    # Also try a higher-initial-T or longer-cycling check with A_regas=14000
    tf2, Tf2, Wf2, Qf2 = mm.run_water_coupled_forward(
        T_p_init=2000.0, w_init_om=0.05, Ea_kJ=300.0, r_water=1.5, A_regas_K=14000.0,
        x_w_0=0.50, tau_w_gyr=0.4, ur_conv=0.30, qc_now=7.0e12, dt_myr=5.0
    )
    fwd = {
        "A15000_tau0p4": {
            "T_p_init": 1900.0, "W_init_om": 0.10, "T_p_2p5Ga": float(np.interp(2.0, tf, Tf)),
            "T_p_now": float(Tf[-1]), "W_2p5Ga_om": float(np.interp(2.0, tf, Wf)),
            "W_now_om": float(Wf[-1]), "W_eq_now_om": float(W_eq[-1]),
            "Q_now_TW": float(Qf[-1] / 1e12),
            "W_3p5_over_now": float(np.interp(1.0, tf, Wf) / Wf[-1]),
            "max_rel_tracking_err_last3Gyr": float(np.max(np.abs(Wf[300:] - W_eq[300:]) / np.maximum(W_eq[300:], 1e-6))),
            "med_rel_tracking_err_last3Gyr": float(np.median(np.abs(Wf[300:] - W_eq[300:]) / np.maximum(W_eq[300:], 1e-6))),
        },
        "A14000_tau0p4": {
            "T_p_init": 2000.0, "W_init_om": 0.05, "T_p_2p5Ga": float(np.interp(2.0, tf2, Tf2)),
            "T_p_now": float(Tf2[-1]), "W_now_om": float(Wf2[-1]),
            "Q_now_TW": float(Qf2[-1] / 1e12),
            "W_3p5_over_now": float(np.interp(1.0, tf2, Wf2) / Wf2[-1]),
        },
    }

    # 2. M4 grain-damage fixed vs avg T_l sensitivity
    m4_tl = []
    for mp in ["m2p4", "m3p4", "m3p5"]:
        for tl in ["avg", "fixed"]:
            fn = lambda T, m=mp, t=tl: mm.Q_M4_grain_damage(T, m, 300.0, 500.0, t)
            t_a, T_a, Q_a, div = mm.backward_integrate_1d(lambda t, T, f=fn: f(T), 0.30, 7.0e12, dt_myr=5.0)
            ev = mm.eval_constraints(t_a, T_a, Q_a, div)
            b0, _ = mm.local_beta_eff(fn, mm.T_P0)
            m4_tl.append({"mp": mp, "tl_mode": tl, "beta_0": round(b0, 3),
                          "T_2p5": round(ev["T_2p5"], 1), "T_3p5": round(ev["T_3p5"], 1),
                          "pass_H10": ev["pass_H10"], "diverged": ev["diverged"]})

    # 3. N=4000 stability check on M5b & M2 & M3 (check MC sampling noise <= 0.01)
    rng = np.random.default_rng(99999)
    n4k = {}
    for mech in ["M1_arrhenius", "M2_yield", "M3_dehyd_bend", "M4_grain_damage", "M4_gd_fixTl", "M5b_water_var"]:
        nh = 0
        for _ in range(4000):
            ur = rng.uniform(0.20, 0.42); q0 = rng.uniform(35.0, 41.0) * 1e12; qc = rng.uniform(4.0, 12.0) * 1e12
            if mech == "M1_arrhenius":
                Ea = rng.uniform(150.0, 450.0); bn = rng.uniform(0.25, 1.0/3.0)
                fn = lambda T, e=Ea, b=bn, qq=q0: mm.Q_M1_arrhenius(T, e, b, qq)
            elif mech == "M2_yield":
                Ea = rng.uniform(150.0, 450.0); by = rng.uniform(0.05, 0.20)
                fn = lambda T, e=Ea, b=by, qq=q0: mm.Q_M2_yield_stress(T, e, b, qq)
            elif mech == "M3_dehyd_bend":
                Ea = rng.uniform(200.0, 400.0); chi = rng.uniform(0.25, 0.95)
                h0 = rng.uniform(40.0, 80.0); dz = rng.uniform(0.22, 0.45); pb = rng.uniform(2.0, 3.5)
                fn = lambda T, e=Ea, c=chi, hh=h0, d=dz, p=pb, qq=q0: mm.Q_M3_dehydration_bending(T, e, c, hh, d, p, 1.0/3.0, qq)
            elif mech == "M4_grain_damage":
                mp = str(rng.choice(["m2p4", "m3p4", "m3p5"])); Ev = rng.uniform(240.0, 360.0); Eh = rng.uniform(350.0, 600.0)
                fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: mm.Q_M4_grain_damage(T, m, ev, eh, "avg", qq)
            elif mech == "M4_gd_fixTl":
                mp = str(rng.choice(["m2p4", "m3p4", "m3p5"])); Ev = rng.uniform(240.0, 360.0); Eh = rng.uniform(350.0, 600.0)
                fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: mm.Q_M4_grain_damage(T, m, ev, eh, "fixed", qq)
            else:
                Ea = rng.uniform(200.0, 400.0); rw = rng.uniform(1.0, 2.0); dz = rng.uniform(0.22, 0.45); Ar = rng.uniform(5000.0, 35000.0)
                fn = lambda T, e=Ea, r=rw, ar=Ar, d=dz, qq=q0: mm.Q_M5_water_qss(T, e, r, ar, 60.0, d, 1.0/3.0, 5.0, 0.01, qq)[0]
            t_a, T_a, Q_a, div = mm.backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
            if mm.eval_constraints(t_a, T_a, Q_a, div)["pass_H10"]:
                nh += 1
        n4k[mech] = nh / 4000.0

    # 4. Present-day cooling rate & S25 exact condition (Q_R + Q_c)/Q_0
    s25_check = {
        "dTdt_now_Ur0p30_Qc7_K_Gyr": float(-(38e12 - 0.30*38e12 - 7e12) * mm.SEC_PER_GYR / mm.C_M),
        "dT_1p5Gyr_min_linear_K": float(1.5 * (38e12 - 0.30*38e12 - 7e12) * mm.SEC_PER_GYR / mm.C_M),
        "Ur_eff_needed_for_50K_in_1p5Gyr": float(1.0 - (50.0 / 1.5 * mm.C_M / mm.SEC_PER_GYR) / 38e12),
    }

    out = {"M5b_forward_2ODE": fwd, "M4_tl_mode": m4_tl, "indep_N4000_H10": n4k, "S25_energy_bound": s25_check}
    with open(os.path.join(out_dir, "extra_checks.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
