#!/usr/bin/env python3
"""
Extra diagnostic and verification checks for PC-001261:
1. Working forward-in-time 2-ODE M5b trajectories reaching modern-like Earth
   conditions from a hotter, drier Archean mantle and quantifying QSS tracking error.
2. M4 grain-damage sensitivity to avg vs fixed T_l, exact proof that fixing T_l
   eliminates the E_h healing term completely, and dedicated N=2000 per-(m,p) row
   survival checks for both Foley & Bercovici (2014) avg-T_l and fixed-T_l variant.
3. Exact proof that M2_weak_beta uses the identical formula to M1_arrhenius,
   control run with M1's exponent range [0.25, 1/3], and continuous beta_Ra sweep
   connecting directly to Seales & Lenardic (2020, arXiv:1910.13654).
4. Independent N=4000 (seed 99999) MC stability check across H10, H10_25cap, and H10_wide.
5. Present-day cooling-rate energy bound for the flat Proterozoic S25 envelope.
"""
import csv
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mantle_thermal_models as mm


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))

    # 1. Forward 2-ODE M5b check
    tf, Tf, Wf, Qf = mm.run_water_coupled_forward(
        T_p_init=1900.0, w_init_om=0.10, Ea_kJ=300.0, r_water=1.5, A_regas_K=15000.0,
        x_w_0=0.50, tau_w_gyr=0.4, ur_conv=0.30, qc_now=7.0e12, dt_myr=5.0
    )
    W_eq = np.array([0.50 * mm.Q_M5_water_qss(float(T), 300.0, 1.5, 15000.0)[1] for T in Tf])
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

    # 1b. Exact modern-Earth forward 2-ODE shooting vs backward QSS at A_regas=15000 K
    Ar_s = 15000.0
    fn_qss = lambda T: mm.Q_M5_water_qss(T, 300.0, 1.5, Ar_s)[0]
    tq, Tq, Qq, _ = mm.backward_integrate_1d(lambda t, T: fn_qss(T), 0.30, 7.0e12, dt_myr=5.0)
    evq = mm.eval_constraints(tq, Tq, Qq, False)
    fwd_shoot = {
        "backward_QSS_A15000": {
            "T_init_4p5Ga": round(float(Tq[0]), 2),
            "T_2p5Ga": round(evq["T_2p5"], 2),
            "T_3p5Ga": round(evq["T_3p5"], 2),
            "pass_H10": evq["pass_H10"],
        },
        "forward_2ODE_by_tau_w": {},
    }
    for tau_w in [0.10, 0.25, 0.40]:
        lo, hi = 1700.0, 2100.0
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            w0_init = 0.50 * mm.Q_M5_water_qss(mid, 300.0, 1.5, Ar_s)[1]
            _, Tf_s, _, _ = mm.run_water_coupled_forward(
                T_p_init=mid, w_init_om=w0_init, Ea_kJ=300.0, r_water=1.5, A_regas_K=Ar_s,
                x_w_0=0.50, tau_w_gyr=tau_w, ur_conv=0.30, qc_now=7.0e12, dt_myr=5.0
            )
            if Tf_s[-1] > mm.T_P0:
                hi = mid
            else:
                lo = mid
        mid = 0.5 * (lo + hi)
        w0_init = 0.50 * mm.Q_M5_water_qss(mid, 300.0, 1.5, Ar_s)[1]
        tf_s, Tf_s, Wf_s, Qf_s = mm.run_water_coupled_forward(
            T_p_init=mid, w_init_om=w0_init, Ea_kJ=300.0, r_water=1.5, A_regas_K=Ar_s,
            x_w_0=0.50, tau_w_gyr=tau_w, ur_conv=0.30, qc_now=7.0e12, dt_myr=5.0
        )
        W_eq_s = np.array([0.50 * mm.Q_M5_water_qss(float(T), 300.0, 1.5, Ar_s)[1] for T in Tf_s])
        evf = mm.eval_constraints(tf_s, Tf_s, Qf_s, False)
        fwd_shoot["forward_2ODE_by_tau_w"][f"tau_{tau_w:.2f}Gyr"] = {
            "T_init_4p5Ga": round(mid, 2),
            "T_now_K": round(float(Tf_s[-1]), 3),
            "Q_now_TW": round(float(Qf_s[-1] / 1e12), 2),
            "W_now_om": round(float(Wf_s[-1]), 4),
            "W_eq_now_om": 0.50,
            "T_2p5Ga": round(evf["T_2p5"], 2),
            "T_3p5Ga": round(evf["T_3p5"], 2),
            "pass_H10": evf["pass_H10"],
            "max_T_diff_vs_QSS_K": round(float(np.max(np.abs(Tf_s - Tq))), 2),
            "med_rel_W_tracking_err_last3Gyr": round(float(np.median(np.abs(Wf_s[300:] - W_eq_s[300:]) / W_eq_s[300:])), 4),
        }

    # 2. M4 grain-damage avg vs fixed T_l checks, E_h invariance proof, and per-(m,p) N=2000 MC
    m4_tl = []
    for mp in ["m2p4", "m3p4", "m3p5"]:
        for tl in ["avg", "fixed"]:
            fn = lambda T, m=mp, t=tl: mm.Q_M4_grain_damage(T, m, 300.0, 500.0, t)
            t_a, T_a, Q_a, div = mm.backward_integrate_1d(lambda t, T, f=fn: f(T), 0.30, 7.0e12, dt_myr=5.0)
            ev = mm.eval_constraints(t_a, T_a, Q_a, div)
            b0, _ = mm.local_beta_eff(fn, mm.T_P0)
            m4_tl.append({
                "mp": mp, "tl_mode": tl, "beta_0": round(b0, 3),
                "T_2p5": round(ev["T_2p5"], 1), "T_3p5": round(ev["T_3p5"], 1),
                "pass_H10": ev["pass_H10"], "pass_H10_25cap": ev["pass_H10_25cap"],
                "pass_H10_wide": ev["pass_H10_wide"], "diverged": ev["diverged"],
            })

    # Exact proof that fixing T_l removes E_h completely
    max_eh_diff = 0.0
    for mp in ["m2p4", "m3p4", "m3p5"]:
        for T in np.linspace(1500.0, 2200.0, 29):
            q_lo = mm.Q_M4_grain_damage(float(T), mp, 300.0, 350.0, "fixed")
            q_hi = mm.Q_M4_grain_damage(float(T), mp, 300.0, 600.0, "fixed")
            max_eh_diff = max(max_eh_diff, abs(q_lo - q_hi))

    # Dedicated N=2000 per-(m,p) row MC for both avg (FB14) and fixed-T_l variant
    rng_mp = np.random.default_rng(77777)
    m4_per_mp_mc = {"avg_FB14": {}, "fixed_Tl_variant": {}}
    for label, tl_mode in [("avg_FB14", "avg"), ("fixed_Tl_variant", "fixed")]:
        for mp in ["m2p4", "m3p4", "m3p5"]:
            cnt = {k: 0 for k in ["H10", "H10_25cap", "H10_wide", "GF17", "no_cat"]}
            eh_surv_H10 = []
            for _ in range(2000):
                ur = rng_mp.uniform(0.20, 0.42)
                q0 = rng_mp.uniform(35.0, 41.0) * 1e12
                qc = rng_mp.uniform(4.0, 12.0) * 1e12
                Ev = rng_mp.uniform(240.0, 360.0)
                Eh = rng_mp.uniform(350.0, 600.0)
                fn = lambda T, m=mp, ev=Ev, eh=Eh, tlm=tl_mode, qq=q0: mm.Q_M4_grain_damage(T, m, ev, eh, tlm, qq)
                t_a, T_a, Q_a, div = mm.backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                ev = mm.eval_constraints(t_a, T_a, Q_a, div, q0=q0)
                for k in ["H10", "H10_25cap", "H10_wide", "GF17"]:
                    if ev[f"pass_{k}"]:
                        cnt[k] += 1
                if ev["pass_H10"]:
                    eh_surv_H10.append(Eh)
                if ev["no_cat"]:
                    cnt["no_cat"] += 1
            m4_per_mp_mc[label][mp] = {
                "N": 2000,
                **{f"frac_{k}": cnt[k] / 2000.0 for k in cnt},
                "Eh_H10_min_max": [round(min(eh_surv_H10), 1), round(max(eh_surv_H10), 1)] if eh_surv_H10 else None,
            }

    # 2b. Foley & Bercovici (2014) avg-T_l right at nominal E_h = 500 kJ/mol (N=2000/row)
    rng_eh5 = np.random.default_rng(27182)
    m4_fb14_eh500 = {}
    for mp in ["m2p4", "m3p4", "m3p5"]:
        nh, ngf = 0, 0
        for _ in range(2000):
            ur = rng_eh5.uniform(0.20, 0.42); q0 = rng_eh5.uniform(35.0, 41.0) * 1e12; qc = rng_eh5.uniform(4.0, 12.0) * 1e12
            Ev = rng_eh5.uniform(240.0, 360.0)
            t_a, T_a, Q_a, div = mm.backward_integrate_1d(
                lambda t, T, m=mp, ev=Ev, qq=q0: mm.Q_M4_grain_damage(T, m, ev, 500.0, "avg", qq),
                ur, qc, q0, dt_myr=20.0
            )
            ev = mm.eval_constraints(t_a, T_a, Q_a, div, q0=q0)
            if ev["pass_H10"]: nh += 1
            if ev["pass_GF17"]: ngf += 1
        m4_fb14_eh500[mp] = {"N": 2000, "frac_H10": nh / 2000.0, "frac_GF17": ngf / 2000.0}

    # 3. Exact M2 vs M1 formula identity & continuous beta_Ra sweep (connecting to Seales & Lenardic 2020)
    max_m2_m1_diff = 0.0
    for Ea in [150.0, 300.0, 450.0]:
        for b in [0.05, 0.15, 0.25, 1.0 / 3.0]:
            for T in np.linspace(1500.0, 2200.0, 29):
                max_m2_m1_diff = max(max_m2_m1_diff, abs(mm.Q_M2_weak_beta(float(T), Ea, b) - mm.Q_M1_arrhenius(float(T), Ea, b)))

    rng_b = np.random.default_rng(88888)
    # Control run: M2 formula using M1's exponent range [0.25, 1/3]
    ctrl_cnt = {k: 0 for k in ["H10", "H10_25cap", "H10_wide", "GF17"]}
    for _ in range(2000):
        ur = rng_b.uniform(0.20, 0.42); q0 = rng_b.uniform(35.0, 41.0) * 1e12; qc = rng_b.uniform(4.0, 12.0) * 1e12
        Ea = rng_b.uniform(150.0, 450.0); b = rng_b.uniform(0.25, 1.0 / 3.0)
        t_a, T_a, Q_a, div = mm.backward_integrate_1d(lambda t, T, e=Ea, bb=b, qq=q0: mm.Q_M2_weak_beta(T, e, bb, qq), ur, qc, q0, dt_myr=20.0)
        ev = mm.eval_constraints(t_a, T_a, Q_a, div, q0=q0)
        for k in ctrl_cnt:
            if ev[f"pass_{k}"]:
                ctrl_cnt[k] += 1

    # Continuous beta_Ra sweep at fixed beta_Ra values (N=1000 each)
    beta_ra_sweep = []
    for b_fix in [0.00, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 1.0 / 3.0]:
        sc = {k: 0 for k in ["H10", "H10_25cap", "H10_wide", "GF17", "no_cat"]}
        for _ in range(1000):
            ur = rng_b.uniform(0.20, 0.42); q0 = rng_b.uniform(35.0, 41.0) * 1e12; qc = rng_b.uniform(4.0, 12.0) * 1e12
            Ea = rng_b.uniform(150.0, 450.0)
            t_a, T_a, Q_a, div = mm.backward_integrate_1d(lambda t, T, e=Ea, bb=b_fix, qq=q0: mm.Q_M1_arrhenius(T, e, bb, qq), ur, qc, q0, dt_myr=20.0)
            ev = mm.eval_constraints(t_a, T_a, Q_a, div, q0=q0)
            for k in ["H10", "H10_25cap", "H10_wide", "GF17"]:
                if ev[f"pass_{k}"]:
                    sc[k] += 1
            if ev["no_cat"]:
                sc["no_cat"] += 1
        b_eff_nom, _ = mm.local_beta_eff(lambda T, bb=b_fix: mm.Q_M1_arrhenius(T, 300.0, bb), mm.T_P0)
        beta_ra_sweep.append({
            "beta_Ra": round(b_fix, 4),
            "beta_eff_Ea300": round(b_eff_nom, 3),
            **{f"frac_{k}": sc[k] / 1000.0 for k in sc},
        })

    # 4. Independent N=4000 (seed 99999) MC stability check across envelopes
    rng = np.random.default_rng(99999)
    n4k = {}
    for mech in ["M1_arrhenius", "M2_weak_beta", "M3_dehyd_bend", "M4_grain_damage", "M4_gd_fixTl", "M5a_water_const", "M5b_water_var"]:
        cnt = {"H10": 0, "H10_25cap": 0, "H10_wide": 0}
        for _ in range(4000):
            ur = rng.uniform(0.20, 0.42); q0 = rng.uniform(35.0, 41.0) * 1e12; qc = rng.uniform(4.0, 12.0) * 1e12
            if mech == "M1_arrhenius":
                Ea = rng.uniform(150.0, 450.0); bn = rng.uniform(0.25, 1.0 / 3.0)
                fn = lambda T, e=Ea, b=bn, qq=q0: mm.Q_M1_arrhenius(T, e, b, qq)
            elif mech == "M2_weak_beta":
                Ea = rng.uniform(150.0, 450.0); by = rng.uniform(0.05, 0.20)
                fn = lambda T, e=Ea, b=by, qq=q0: mm.Q_M2_weak_beta(T, e, b, qq)
            elif mech == "M3_dehyd_bend":
                Ea = rng.uniform(200.0, 400.0); chi = rng.uniform(0.25, 0.95)
                h0 = rng.uniform(40.0, 80.0); dz = rng.uniform(0.22, 0.45); pb = rng.uniform(2.0, 3.5)
                fn = lambda T, e=Ea, c=chi, hh=h0, d=dz, p=pb, qq=q0: mm.Q_M3_dehydration_bending(T, e, c, hh, d, p, 1.0 / 3.0, qq)
            elif mech == "M4_grain_damage":
                mp = str(rng.choice(["m2p4", "m3p4", "m3p5"])); Ev = rng.uniform(240.0, 360.0); Eh = rng.uniform(350.0, 600.0)
                fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: mm.Q_M4_grain_damage(T, m, ev, eh, "avg", qq)
            elif mech == "M4_gd_fixTl":
                mp = str(rng.choice(["m2p4", "m3p4", "m3p5"])); Ev = rng.uniform(240.0, 360.0); Eh = rng.uniform(350.0, 600.0)
                fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: mm.Q_M4_grain_damage(T, m, ev, eh, "fixed", qq)
            elif mech == "M5a_water_const":
                Ea = rng.uniform(200.0, 400.0); rw = rng.uniform(1.0, 2.0); dz = rng.uniform(0.22, 0.45)
                fn = lambda T, e=Ea, r=rw, d=dz, qq=q0: mm.Q_M5_water_qss(T, e, r, 0.0, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0]
            else:
                Ea = rng.uniform(200.0, 400.0); rw = rng.uniform(1.0, 2.0); dz = rng.uniform(0.22, 0.45); Ar = rng.uniform(5000.0, 35000.0)
                fn = lambda T, e=Ea, r=rw, ar=Ar, d=dz, qq=q0: mm.Q_M5_water_qss(T, e, r, ar, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0]
            t_a, T_a, Q_a, div = mm.backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
            ev = mm.eval_constraints(t_a, T_a, Q_a, div, q0=q0)
            for k in cnt:
                if ev[f"pass_{k}"]:
                    cnt[k] += 1
        n4k[mech] = {k: cnt[k] / 4000.0 for k in cnt}

    # 5. MC dt=20 Myr vs dt=5 Myr convergence check (N=500 across 6 steepest models)
    mc_dt_check = {}
    for mech in ["M1_arrhenius", "M2_weak_beta", "M3_dehyd_bend", "M5a_water_const", "M5b_water_var", "M8_stag_mob_M1"]:
        c20_h, c5_h, c20_w, c5_w = 0, 0, 0, 0
        max_dT25 = 0.0
        rng_dt = np.random.default_rng(12345)
        for _ in range(500):
            ur = rng_dt.uniform(0.20, 0.42); q0 = rng_dt.uniform(35.0, 41.0) * 1e12; qc = rng_dt.uniform(4.0, 12.0) * 1e12
            if mech == "M1_arrhenius":
                Ea = rng_dt.uniform(150.0, 450.0); bn = rng_dt.uniform(0.25, 1.0 / 3.0)
                qfn = lambda t, T, e=Ea, b=bn, qq=q0: mm.Q_M1_arrhenius(T, e, b, qq)
            elif mech == "M2_weak_beta":
                Ea = rng_dt.uniform(150.0, 450.0); by = rng_dt.uniform(0.05, 0.20)
                qfn = lambda t, T, e=Ea, b=by, qq=q0: mm.Q_M2_weak_beta(T, e, b, qq)
            elif mech == "M3_dehyd_bend":
                Ea = rng_dt.uniform(200.0, 400.0); chi = rng_dt.uniform(0.25, 0.95)
                h0 = rng_dt.uniform(40.0, 80.0); dz = rng_dt.uniform(0.22, 0.45); pb = rng_dt.uniform(2.0, 3.5)
                qfn = lambda t, T, e=Ea, c=chi, hh=h0, d=dz, p=pb, qq=q0: mm.Q_M3_dehydration_bending(T, e, c, hh, d, p, 1.0 / 3.0, qq)
            elif mech == "M5a_water_const":
                Ea = rng_dt.uniform(200.0, 400.0); rw = rng_dt.uniform(1.0, 2.0); dz = rng_dt.uniform(0.22, 0.45)
                qfn = lambda t, T, e=Ea, r=rw, d=dz, qq=q0: mm.Q_M5_water_qss(T, e, r, 0.0, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0]
            elif mech == "M5b_water_var":
                Ea = rng_dt.uniform(200.0, 400.0); rw = rng_dt.uniform(1.0, 2.0); dz = rng_dt.uniform(0.22, 0.45); Ar = rng_dt.uniform(5000.0, 35000.0)
                qfn = lambda t, T, e=Ea, r=rw, ar=Ar, d=dz, qq=q0: mm.Q_M5_water_qss(T, e, r, ar, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0]
            else:
                Ea = rng_dt.uniform(150.0, 450.0); ton = rng_dt.uniform(2.0, 4.0); fs = rng_dt.uniform(0.10, 0.35)
                qfn = lambda t, T, e=Ea, to=ton, fss=fs, qq=q0: mm.lid_transition_factor(t, to, 0.25, fss) * mm.Q_M1_arrhenius(T, e, 1.0 / 3.0, qq)
            t20, T20, Q20, d20 = mm.backward_integrate_1d(qfn, ur, qc, q0, dt_myr=20.0)
            t5, T5, Q5, d5 = mm.backward_integrate_1d(qfn, ur, qc, q0, dt_myr=5.0)
            e20 = mm.eval_constraints(t20, T20, Q20, d20, q0=q0)
            e5 = mm.eval_constraints(t5, T5, Q5, d5, q0=q0)
            if e20["pass_H10"]: c20_h += 1
            if e5["pass_H10"]: c5_h += 1
            if e20["pass_H10_wide"]: c20_w += 1
            if e5["pass_H10_wide"]: c5_w += 1
            if (not d20) and (not d5):
                max_dT25 = max(max_dT25, abs(e20["T_2p5"] - e5["T_2p5"]))
        mc_dt_check[mech] = {
            "H10_dt20": c20_h / 500.0, "H10_dt5": c5_h / 500.0,
            "wide_dt20": c20_w / 500.0, "wide_dt5": c5_w / 500.0,
            "max_abs_dT2p5_K": round(max_dT25, 6),
        }

    # 6. Core heat-flux decay timescale sensitivity (tau_c = 3 Gyr, 5 Gyr, const; N=1000 each)
    tau_c_sens = {}
    for label, tau_c in [("tau_3Gyr", 3.0), ("tau_5Gyr", 5.0), ("const_Qc", 1.0e6)]:
        rng_tc = np.random.default_rng(54321)
        row_tc = {}
        for mech in ["M1_arrhenius", "M2_weak_beta", "M3_dehyd_bend", "M4_grain_damage", "M4_gd_fixTl", "M5a_water_const", "M5b_water_var"]:
            nh = 0
            for _ in range(1000):
                ur = rng_tc.uniform(0.20, 0.42); q0 = rng_tc.uniform(35.0, 41.0) * 1e12; qc = rng_tc.uniform(4.0, 12.0) * 1e12
                if mech == "M1_arrhenius":
                    Ea = rng_tc.uniform(150.0, 450.0); bn = rng_tc.uniform(0.25, 1.0 / 3.0)
                    fn = lambda T, e=Ea, b=bn, qq=q0: mm.Q_M1_arrhenius(T, e, b, qq)
                elif mech == "M2_weak_beta":
                    Ea = rng_tc.uniform(150.0, 450.0); by = rng_tc.uniform(0.05, 0.20)
                    fn = lambda T, e=Ea, b=by, qq=q0: mm.Q_M2_weak_beta(T, e, b, qq)
                elif mech == "M3_dehyd_bend":
                    Ea = rng_tc.uniform(200.0, 400.0); chi = rng_tc.uniform(0.25, 0.95)
                    h0 = rng_tc.uniform(40.0, 80.0); dz = rng_tc.uniform(0.22, 0.45); pb = rng_tc.uniform(2.0, 3.5)
                    fn = lambda T, e=Ea, c=chi, hh=h0, d=dz, p=pb, qq=q0: mm.Q_M3_dehydration_bending(T, e, c, hh, d, p, 1.0 / 3.0, qq)
                elif mech == "M4_grain_damage":
                    mp = str(rng_tc.choice(["m2p4", "m3p4", "m3p5"])); Ev = rng_tc.uniform(240.0, 360.0); Eh = rng_tc.uniform(350.0, 600.0)
                    fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: mm.Q_M4_grain_damage(T, m, ev, eh, "avg", qq)
                elif mech == "M4_gd_fixTl":
                    mp = str(rng_tc.choice(["m2p4", "m3p4", "m3p5"])); Ev = rng_tc.uniform(240.0, 360.0); Eh = rng_tc.uniform(350.0, 600.0)
                    fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: mm.Q_M4_grain_damage(T, m, ev, eh, "fixed", qq)
                elif mech == "M5a_water_const":
                    Ea = rng_tc.uniform(200.0, 400.0); rw = rng_tc.uniform(1.0, 2.0); dz = rng_tc.uniform(0.22, 0.45)
                    fn = lambda T, e=Ea, r=rw, d=dz, qq=q0: mm.Q_M5_water_qss(T, e, r, 0.0, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0]
                else:
                    Ea = rng_tc.uniform(200.0, 400.0); rw = rng_tc.uniform(1.0, 2.0); dz = rng_tc.uniform(0.22, 0.45); Ar = rng_tc.uniform(5000.0, 35000.0)
                    fn = lambda T, e=Ea, r=rw, ar=Ar, d=dz, qq=q0: mm.Q_M5_water_qss(T, e, r, ar, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0]
                t_a, T_a, Q_a, div = mm.backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0, tau_c_gyr=tau_c)
                if mm.eval_constraints(t_a, T_a, Q_a, div, q0=q0)["pass_H10"]:
                    nh += 1
            row_tc[mech] = nh / 1000.0
        tau_c_sens[label] = row_tc

    # 6b. Modern T_p0 +/- 25 K sensitivity (1598-1648 K, N=1000 each) & M5b surviving Ea_eff
    rng_tp0 = np.random.default_rng(31415)
    tp0_sens = {}
    m5b_ea_eff_surv = []
    m5b_ar_surv = []
    for mech in ["M1_arrhenius", "M2_weak_beta", "M3_dehyd_bend", "M4_grain_damage", "M4_gd_fixTl", "M5a_water_const", "M5b_water_var"]:
        nh_fix, nh_var = 0, 0
        for _ in range(1000):
            ur = rng_tp0.uniform(0.20, 0.42); q0 = rng_tp0.uniform(35.0, 41.0) * 1e12; qc = rng_tp0.uniform(4.0, 12.0) * 1e12
            tp0_draw = rng_tp0.uniform(1598.0, 1648.0)
            if mech == "M1_arrhenius":
                Ea = rng_tp0.uniform(150.0, 450.0); bn = rng_tp0.uniform(0.25, 1.0 / 3.0)
                mk_fn = lambda e=Ea, b=bn, qq=q0: (lambda T: mm.Q_M1_arrhenius(T, e, b, qq))
            elif mech == "M2_weak_beta":
                Ea = rng_tp0.uniform(150.0, 450.0); by = rng_tp0.uniform(0.05, 0.20)
                mk_fn = lambda e=Ea, b=by, qq=q0: (lambda T: mm.Q_M2_weak_beta(T, e, b, qq))
            elif mech == "M3_dehyd_bend":
                Ea = rng_tp0.uniform(200.0, 400.0); chi = rng_tp0.uniform(0.25, 0.95)
                h0 = rng_tp0.uniform(40.0, 80.0); dz = rng_tp0.uniform(0.22, 0.45); pb = rng_tp0.uniform(2.0, 3.5)
                mk_fn = lambda e=Ea, c=chi, hh=h0, d=dz, p=pb, qq=q0: (lambda T: mm.Q_M3_dehydration_bending(T, e, c, hh, d, p, 1.0 / 3.0, qq))
            elif mech == "M4_grain_damage":
                mp = str(rng_tp0.choice(["m2p4", "m3p4", "m3p5"])); Ev = rng_tp0.uniform(240.0, 360.0); Eh = rng_tp0.uniform(350.0, 600.0)
                mk_fn = lambda m=mp, ev=Ev, eh=Eh, qq=q0: (lambda T: mm.Q_M4_grain_damage(T, m, ev, eh, "avg", qq))
            elif mech == "M4_gd_fixTl":
                mp = str(rng_tp0.choice(["m2p4", "m3p4", "m3p5"])); Ev = rng_tp0.uniform(240.0, 360.0); Eh = rng_tp0.uniform(350.0, 600.0)
                mk_fn = lambda m=mp, ev=Ev, eh=Eh, qq=q0: (lambda T: mm.Q_M4_grain_damage(T, m, ev, eh, "fixed", qq))
            elif mech == "M5a_water_const":
                Ea = rng_tp0.uniform(200.0, 400.0); rw = rng_tp0.uniform(1.0, 2.0); dz = rng_tp0.uniform(0.22, 0.45)
                mk_fn = lambda e=Ea, r=rw, d=dz, qq=q0: (lambda T: mm.Q_M5_water_qss(T, e, r, 0.0, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0])
            else:
                Ea = rng_tp0.uniform(200.0, 400.0); rw = rng_tp0.uniform(1.0, 2.0); dz = rng_tp0.uniform(0.22, 0.45); Ar = rng_tp0.uniform(5000.0, 35000.0)
                mk_fn = lambda e=Ea, r=rw, ar=Ar, d=dz, qq=q0: (lambda T: mm.Q_M5_water_qss(T, e, r, ar, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0])
            fn = mk_fn()
            t_a, T_a, Q_a, div = mm.backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
            if mm.eval_constraints(t_a, T_a, Q_a, div, q0=q0)["pass_H10"]:
                nh_fix += 1
                if mech == "M5b_water_var":
                    m5b_ea_eff_surv.append(Ea - rw * mm.R_GAS * Ar / 1.0e3)
                    m5b_ar_surv.append(Ar)
            old_tp0, old_dt0 = mm.T_P0, mm.DT_0
            try:
                mm.T_P0 = tp0_draw
                mm.DT_0 = tp0_draw - mm.T_SURF
                fn_v = mk_fn()
                t_b, T_b, Q_b, div_b = mm.backward_integrate_1d(lambda t, T, f=fn_v: f(T), ur, qc, q0, dt_myr=20.0)
                if mm.eval_constraints(t_b, T_b, Q_b, div_b, q0=q0)["pass_H10"]:
                    nh_var += 1
            finally:
                mm.T_P0, mm.DT_0 = old_tp0, old_dt0
        tp0_sens[mech] = {"fixed_Tp0_1623": nh_fix / 1000.0, "Tp0_1598_1648": nh_var / 1000.0}

    m5b_ea_eff_summary = {
        "n_H10_of_1000": len(m5b_ea_eff_surv),
        "Ea_eff_kJ_q16_50_84": [round(float(x), 1) for x in np.percentile(m5b_ea_eff_surv, [16, 50, 84])] if m5b_ea_eff_surv else None,
        "A_regas_K_q16_50_84": [round(float(x), 0) for x in np.percentile(m5b_ar_surv, [16, 50, 84])] if m5b_ar_surv else None,
    }

    # 6c. Mantle heat-capacity C_m sensitivity (5.5e27, 6.35e27, 7.0e27 J/K; N=1000 each)
    cm_sens = {}
    old_cm = mm.C_M
    try:
        for label, cm_val in [("Cm_5p50e27", 5.5e27), ("Cm_6p35e27", 6.35e27), ("Cm_7p00e27", 7.0e27)]:
            mm.C_M = cm_val
            bc0 = mm.solve_beta_crit(0.30, 0.0, 1873.0, 2.5)
            bc7 = mm.solve_beta_crit(0.30, 7.0e12, 1873.0, 2.5)
            ur_s25 = 1.0 - (50.0 / 1.5 * cm_val / mm.SEC_PER_GYR) / 38e12
            rng_cm = np.random.default_rng(24680)
            row_cm = {
                "beta_crit_Ur0p30_Qc0_1873": round(bc0, 4),
                "beta_crit_Ur0p30_Qc7_1873": round(bc7, 4),
                "Ur_eff_S25_min": round(ur_s25, 4),
            }
            for mech in ["M1_arrhenius", "M2_weak_beta", "M3_dehyd_bend", "M4_grain_damage", "M4_gd_fixTl", "M5a_water_const", "M5b_water_var"]:
                nh = 0
                for _ in range(1000):
                    ur = rng_cm.uniform(0.20, 0.42); q0 = rng_cm.uniform(35.0, 41.0) * 1e12; qc = rng_cm.uniform(4.0, 12.0) * 1e12
                    if mech == "M1_arrhenius":
                        Ea = rng_cm.uniform(150.0, 450.0); bn = rng_cm.uniform(0.25, 1.0 / 3.0)
                        fn = lambda T, e=Ea, b=bn, qq=q0: mm.Q_M1_arrhenius(T, e, b, qq)
                    elif mech == "M2_weak_beta":
                        Ea = rng_cm.uniform(150.0, 450.0); by = rng_cm.uniform(0.05, 0.20)
                        fn = lambda T, e=Ea, b=by, qq=q0: mm.Q_M2_weak_beta(T, e, b, qq)
                    elif mech == "M3_dehyd_bend":
                        Ea = rng_cm.uniform(200.0, 400.0); chi = rng_cm.uniform(0.25, 0.95)
                        h0 = rng_cm.uniform(40.0, 80.0); dz = rng_cm.uniform(0.22, 0.45); pb = rng_cm.uniform(2.0, 3.5)
                        fn = lambda T, e=Ea, c=chi, hh=h0, d=dz, p=pb, qq=q0: mm.Q_M3_dehydration_bending(T, e, c, hh, d, p, 1.0 / 3.0, qq)
                    elif mech == "M4_grain_damage":
                        mp = str(rng_cm.choice(["m2p4", "m3p4", "m3p5"])); Ev = rng_cm.uniform(240.0, 360.0); Eh = rng_cm.uniform(350.0, 600.0)
                        fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: mm.Q_M4_grain_damage(T, m, ev, eh, "avg", qq)
                    elif mech == "M4_gd_fixTl":
                        mp = str(rng_cm.choice(["m2p4", "m3p4", "m3p5"])); Ev = rng_cm.uniform(240.0, 360.0); Eh = rng_cm.uniform(350.0, 600.0)
                        fn = lambda T, m=mp, ev=Ev, eh=Eh, qq=q0: mm.Q_M4_grain_damage(T, m, ev, eh, "fixed", qq)
                    elif mech == "M5a_water_const":
                        Ea = rng_cm.uniform(200.0, 400.0); rw = rng_cm.uniform(1.0, 2.0); dz = rng_cm.uniform(0.22, 0.45)
                        fn = lambda T, e=Ea, r=rw, d=dz, qq=q0: mm.Q_M5_water_qss(T, e, r, 0.0, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0]
                    else:
                        Ea = rng_cm.uniform(200.0, 400.0); rw = rng_cm.uniform(1.0, 2.0); dz = rng_cm.uniform(0.22, 0.45); Ar = rng_cm.uniform(5000.0, 35000.0)
                        fn = lambda T, e=Ea, r=rw, ar=Ar, d=dz, qq=q0: mm.Q_M5_water_qss(T, e, r, ar, 60.0, d, 1.0 / 3.0, 5.0, 0.01, qq)[0]
                    t_a, T_a, Q_a, div = mm.backward_integrate_1d(lambda t, T, f=fn: f(T), ur, qc, q0, dt_myr=20.0)
                    if mm.eval_constraints(t_a, T_a, Q_a, div, q0=q0)["pass_H10"]:
                        nh += 1
                row_cm[mech] = nh / 1000.0
            cm_sens[label] = row_cm
    finally:
        mm.C_M = old_cm

    # 7. Present-day cooling rate & S25 exact energy bound (nominal AND best prior corner)
    q0_min, ur_max, qc_max = 35.0e12, 0.42, 12.0e12
    net_min = q0_min - ur_max * q0_min - qc_max
    s25_check = {
        "dTdt_now_Ur0p30_Qc7_K_Gyr": float(-(38e12 - 0.30 * 38e12 - 7e12) * mm.SEC_PER_GYR / mm.C_M),
        "dT_1p5Gyr_min_linear_K": float(1.5 * (38e12 - 0.30 * 38e12 - 7e12) * mm.SEC_PER_GYR / mm.C_M),
        "Ur_eff_needed_for_50K_in_1p5Gyr": float(1.0 - (50.0 / 1.5 * mm.C_M / mm.SEC_PER_GYR) / 38e12),
        "best_prior_corner_Q35_Ur0p42_Qc12": {
            "net_heat_loss_TW": round(net_min / 1e12, 3),
            "dTdt_now_K_Gyr": round(float(-net_min * mm.SEC_PER_GYR / mm.C_M), 2),
            "dT_1p5Gyr_linear_K": round(float(1.5 * net_min * mm.SEC_PER_GYR / mm.C_M), 2),
            "Ur_eff_corner": round(float((ur_max * q0_min + qc_max) / q0_min), 4),
            "Ur_eff_needed_at_35TW": round(float(1.0 - (50.0 / 1.5 * mm.C_M / mm.SEC_PER_GYR) / q0_min), 4),
        },
    }

    # 8. Discriminant separability summary on H10 survivors (from survivors_H10.csv)
    disc_sep = {}
    surv_csv = os.path.join(out_dir, "survivors_H10.csv")
    if os.path.isfile(surv_csv):
        by_m = {}
        with open(surv_csv) as f:
            for r in csv.DictReader(f):
                by_m.setdefault(r["mech"], []).append(r)
        for mech, sub in sorted(by_m.items()):
            vs = np.array([float(r["v_rel_3p5"]) for r in sub])
            t25 = np.array([float(r["T_2p5"]) for r in sub])
            t35 = np.array([float(r["T_3p5"]) for r in sub])
            disc_sep[mech] = {
                "n": len(sub),
                "frac_v35_lt_v0": round(float(np.mean(vs < 1.0)), 4),
                "T2p5_q16_50_84": [round(float(x), 1) for x in np.percentile(t25, [16, 50, 84])],
                "T3p5_q16_50_84": [round(float(x), 1) for x in np.percentile(t35, [16, 50, 84])],
            }

    out = {
        "M5b_forward_2ODE": fwd,
        "M5b_forward_shoot_modern": fwd_shoot,
        "M4_tl_mode": m4_tl,
        "M4_fixed_Tl_max_Eh_diff_W": max_eh_diff,
        "M4_per_mp_N2000": m4_per_mp_mc,
        "M4_FB14_nominal_Eh500_N2000": m4_fb14_eh500,
        "M2_vs_M1_max_diff_W": max_m2_m1_diff,
        "M2_with_M1_beta_range_N2000": {k: ctrl_cnt[k] / 2000.0 for k in ctrl_cnt},
        "Arrhenius_beta_Ra_sweep_N1000": beta_ra_sweep,
        "indep_N4000": n4k,
        "MC_dt20_vs_dt5_N500": mc_dt_check,
        "tau_c_sensitivity_H10_N1000": tau_c_sens,
        "Tp0_pm25K_sensitivity_H10_N1000": tp0_sens,
        "Cm_sensitivity_H10_N1000": cm_sens,
        "M5b_H10_Ea_eff_summary": m5b_ea_eff_summary,
        "H10_discriminant_separability": disc_sep,
        "S25_energy_bound": s25_check,
    }
    with open(os.path.join(out_dir, "extra_checks.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
