#!/usr/bin/env python3
"""
Master self-contained reproduction script for PC-005617:
  Reconciling terapascal ramp-compression persistence of diamond with the
  shock-inferred diamond-BC8-liquid triple point in carbon.

Run command (single-threaded, < 4.5 GB RAM, ~8.5-9 min wall time):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 submission/PC-005617/run_all.py

Outputs:
  - Prints all benchmark, experimental reconciliation, sensitivity, and convergence tables
  - Saves machine-readable results to submission/PC-005617/summary_results.json
"""

import json
import os
import sys
import time
import numpy as np
from scipy import optimize

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from carbon_eos import (
    build_benedict_eos, phase_boundary_P, phase_boundary_T,
    V_to_rho, KB_EV, EV_A3_TO_GPA, GPA_TO_EV_A3
)
from kinetics import build_eos_family, CarbonKineticsModel
from synthetic_xrd import verify_bc8_geometry, compute_detection_limits
from hydro_ramp_5tpa import (
    build_ramp_phase_tables, run_1d_lagrangian_ramp,
    invert_insitu_gauges, analyze_plateau_visibility
)


def swift_G_Hill(P_gpa, rho_gcc, rho0=3.515):
    G0, Al, Ah, Mh, alpha, eta_c = 552.5, 0.443e-2, -0.520, 1.368, 0.574, 0.420
    eta = rho_gcc / rho0
    f = 1.0 / (1.0 + np.exp(alpha * (eta - eta_c)))
    return G0 * (f * (1.0 + Al * P_gpa * (eta**(-1.0 / 3.0))) + (1.0 - f) * (Ah + Mh * eta))


def diamond_flow_stress(P_gpa, rho_gcc, T, model="swift_smith", Tm_ref=7000.0):
    if model == "zero":
        return 0.0
    soft = max(0.02, 1.0 - (T / max(Tm_ref, 2500.0))**2)
    if model == "bradley70":
        return 70.0 * soft
    G = swift_G_Hill(P_gpa, rho_gcc)
    if model == "swift_smith":
        f_eps = np.clip(0.12 + 0.05 * (rho_gcc - 3.5) / 6.5, 0.10, 0.20)
        return f_eps * G * soft
    elif model == "swift_lower":
        f_eps = np.clip(0.10 - 0.03 * (rho_gcc - 3.5) / 6.5, 0.06, 0.11)
        return f_eps * G * soft
    raise ValueError(model)


def compute_ramp_PT(eos, P_max, f_TQ=0.5, Y_model="bradley70", P_foot=100.0, n_steps=400):
    ph = eos["diamond"]
    _, V0, _, E0 = ph.G_V_S_E_of_PT(0.0, 300.0)
    if P_foot > 1.0:
        def hug_res(T):
            _, V, _, E = ph.G_V_S_E_of_PT(P_foot, T)
            return (E - E0) - 0.5 * P_foot * GPA_TO_EV_A3 * (V0 - V)
        T_start = optimize.brentq(hug_res, 300.0, 5000.0)
        V_start = ph.V_of_PT(P_foot, T_start)
    else:
        T_start, V_start = 300.0, V0

    V_end = ph.V_of_PT(P_max * 1.03, max(T_start, 3500.0))
    dV = (V_end - V_start) / n_steps

    def rhs(V, T):
        _, P, _, _ = ph.F_P_S_E(V, T)
        dVf, dTf = 1e-5 * V, 1e-4 * T
        _, _, Sp, _ = ph.F_P_S_E(V + dVf, T)
        _, _, Sm, _ = ph.F_P_S_E(V - dVf, T)
        dS_dV = (Sp - Sm) / (2.0 * dVf) * KB_EV
        _, _, STp, _ = ph.F_P_S_E(V, T + dTf)
        _, _, STm, _ = ph.F_P_S_E(V, T - dTf)
        C_V = T * (STp - STm) / (2.0 * dTf) * KB_EV
        Tm_ref = max(2500.0, 8100.0 - 1.9 * max(0.0, float(P) - 500.0))
        Y = diamond_flow_stress(float(P), V_to_rho(V), T, model=Y_model, Tm_ref=Tm_ref)
        dW_dV = -f_TQ * (2.0 / 3.0) * Y * GPA_TO_EV_A3
        return (dW_dV - T * dS_dV) / C_V

    Vs, Ts, Ps, Ys = [V_start], [T_start], [P_foot], [diamond_flow_stress(P_foot, V_to_rho(V_start), T_start, Y_model)]
    V, T = V_start, T_start
    for _ in range(int(n_steps * 1.4)):
        k1 = rhs(V, T)
        k2 = rhs(V + 0.5 * dV, T + 0.5 * dV * k1)
        k3 = rhs(V + 0.5 * dV, T + 0.5 * dV * k2)
        k4 = rhs(V + dV, T + dV * k3)
        V_n = V + dV
        T_n = max(300.0, T + (dV / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4))
        _, P_n, _, _ = ph.F_P_S_E(V_n, T_n)
        Tm_ref = max(2500.0, 8100.0 - 1.9 * max(0.0, float(P_n) - 500.0))
        Y_n = diamond_flow_stress(float(P_n), V_to_rho(V_n), T_n, model=Y_model, Tm_ref=Tm_ref)
        Vs.append(V_n); Ts.append(T_n); Ps.append(float(P_n)); Ys.append(Y_n)
        V, T = V_n, T_n
        if P_n >= P_max:
            break
    Ps, Ts, rhos, Ys = np.array(Ps), np.array(Ts), V_to_rho(Vs), np.array(Ys)
    return dict(P=Ps, T=Ts, rho=rhos, Y=Ys, sigma_x=Ps + (2.0 / 3.0) * Ys)


def main():
    t0_all = time.time()
    out = {}

    print("=" * 80)
    print("PC-005617 MASTER REPRODUCTION SUITE")
    print("=" * 80)

    # ------------------------------------------------------------------
    # 1. EOS Family, Thermodynamic Consistency & Benedict (2014) Benchmarks
    # ------------------------------------------------------------------
    fam = build_eos_family()
    eos_B = fam["EOS-B"][0]

    max_err_P, max_err_S, max_err_mw = 0.0, 0.0, 0.0
    for name, pts in {
        "diamond": [(5.571, 300.0), (4.0, 2000.0), (2.8, 5000.0), (1.8, 4000.0)],
        "bc8":     [(3.0, 300.0), (2.5, 4000.0), (1.8, 6000.0)],
        "sc":      [(2.0, 300.0), (1.5, 4000.0)],
        "sh":      [(1.4, 300.0), (1.1, 6000.0)],
        "liquid":  [(4.0, 8000.0), (2.8, 7500.0), (2.0, 9000.0), (1.3, 12000.0)],
    }.items():
        ph = eos_B[name]
        for V, T in pts:
            F0, P0, S0, _ = ph.F_P_S_E(V, T)
            dV, dT = 1e-6 * V, 1e-5 * T
            Fp, _, Sp, _ = ph.F_P_S_E(V + dV, T)
            Fm, _, Sm, _ = ph.F_P_S_E(V - dV, T)
            P_num = -(Fp - Fm) / (2 * dV) * EV_A3_TO_GPA
            dS_dV = (Sp - Sm) / (2 * dV) * KB_EV * EV_A3_TO_GPA
            FTp, PTp, _, _ = ph.F_P_S_E(V, T + dT)
            FTm, PTm, _, _ = ph.F_P_S_E(V, T - dT)
            S_num = -(FTp - FTm) / (2 * dT) / KB_EV
            dP_dT = (PTp - PTm) / (2 * dT)
            max_err_P = max(max_err_P, abs(P0 - P_num) / max(abs(P0), 1.0))
            max_err_S = max(max_err_S, abs(S0 - S_num) / max(abs(S0), 1.0))
            max_err_mw = max(max_err_mw, abs(dP_dT - dS_dV) / max(abs(dP_dT), 1e-6))

    print(f"\n[1] Thermodynamic Consistency: err_P={max_err_P:.2e}, err_S={max_err_S:.2e}, err_Maxwell={max_err_mw:.2e}")
    out["thermo_consistency"] = dict(err_P=max_err_P, err_S=max_err_S, err_Maxwell=max_err_mw)

    eos_summary = {}
    for ename, (eos, shifts) in fam.items():
        P_dB = phase_boundary_P(eos["diamond"], eos["bc8"], 300.0, (500.0, 2200.0))
        P_bS = phase_boundary_P(eos["bc8"], eos["sc"], 300.0, (1500.0, 4500.0))
        sol = optimize.root(
            lambda x: [eos["bc8"].G_V_S_E_of_PT(x[0], x[1])[0] - eos["diamond"].G_V_S_E_of_PT(x[0], x[1])[0],
                       eos["liquid"].G_V_S_E_of_PT(x[0], x[1])[0] - eos["diamond"].G_V_S_E_of_PT(x[0], x[1])[0]],
            [900.0, 7500.0]
        )
        Ptp, Ttp = float(sol.x[0]), float(sol.x[1])
        _, Vd, Sd, _ = eos["diamond"].G_V_S_E_of_PT(Ptp, Ttp)
        _, Vb, Sb, _ = eos["bc8"].G_V_S_E_of_PT(Ptp, Ttp)
        _, Vl, Sl, _ = eos["liquid"].G_V_S_E_of_PT(Ptp, Ttp)
        eos_summary[ename] = dict(
            dphi_bc8=float(shifts[0]), dphi_liq=float(shifts[1]),
            P_dia_bc8_300K=float(P_dB), P_bc8_sc_300K=float(P_bS),
            P_tp=Ptp, T_tp=Ttp,
            dS_melt_dia=float(Sl - Sd), dS_melt_bc8=float(Sl - Sb),
        )
        print(f"  {ename:7s}: P_d-BC8(300K)={P_dB:6.1f} GPa, P_BC8-SC(300K)={P_bS:6.1f} GPa, "
              f"TP=({Ptp:6.1f} GPa, {Ttp:6.1f} K), dS_melt={Sl-Sd:.3f} kB/at")
    out["eos_family"] = eos_summary

    # Metastable diamond melt line up to 4.5 TPa (EOS-B)
    meta_melt = {}
    for P in [500, 800, 1000, 1500, 2000, 2500, 3000, 3500, 4000, 4500]:
        Tm_d = phase_boundary_T(eos_B["diamond"], eos_B["liquid"], float(P), (500.0, 14000.0))
        Tm_b = phase_boundary_T(eos_B["bc8"], eos_B["liquid"], float(P), (500.0, 14000.0))
        Tm_sc = phase_boundary_T(eos_B["sc"], eos_B["liquid"], float(P), (500.0, 14000.0))
        meta_melt[str(P)] = dict(Tm_dia_meta=float(Tm_d), Tm_bc8=float(Tm_b), Tm_sc=float(Tm_sc))
    out["melting_curves_EOS_B"] = meta_melt

    # ------------------------------------------------------------------
    # 2. CNT Calibration Benchmarks (2401.08884 & 2509.00423) & Spline Check
    # ------------------------------------------------------------------
    km_fam = {ename: CarbonKineticsModel(fam[ename][0]) for ename in ["EOS-B", "EOS-S", "EOS-Sun", "EOS-R"]}
    km_B = km_fam["EOS-B"]

    rng = np.random.default_rng(42)
    Ps_chk, Ts_chk = rng.uniform(150.0, 5000.0, 40), rng.uniform(400.0, 11000.0, 40)
    max_dG_spl, max_dV_spl = 0.0, 0.0
    for nm in ["diamond", "bc8", "sc", "liquid"]:
        for P, T in zip(Ps_chk, Ts_chk):
            try:
                G_ex, V_ex, _, _ = eos_B[nm].G_V_S_E_of_PT(float(P), float(T))
            except ValueError:
                continue
            G_sp, V_sp = km_B.GV(nm, float(P), float(T))
            max_dG_spl = max(max_dG_spl, abs(G_sp - G_ex))
            max_dV_spl = max(max_dV_spl, abs(V_sp - V_ex) / V_ex)

    Tm_b12, _, _ = km_B.melting_T_and_latent("bc8", 1200.0)
    c40 = km_B.cnt_single_step("liquid", "bc8", 1200.0, Tm_b12 * (1.0 - 1.0 / 40.0))
    c70 = km_B.cnt_single_step("liquid", "bc8", 1200.0, 7000.0)
    Tmax_12 = optimize.brentq(
        lambda T: (np.log10((1e18 / max(km_B.cnt_single_step("liquid", "bc8", 1200.0, T)["N_c"], 1.0))
                            * km_B.cnt_single_step("liquid", "bc8", 1200.0, T)["Z"])
                   - km_B.cnt_single_step("liquid", "bc8", 1200.0, T)["dG_star"] / (KB_EV * T * np.log(10.0)) - 1.0),
        4800.0, Tm_b12 - 50.0
    )
    Tm_d10, _, _ = km_B.melting_T_and_latent("diamond", 1000.0)
    Tsh_10 = optimize.brentq(
        lambda T: (-10.0 if km_B.cnt_single_step("diamond", "liquid", 1000.0, T)["I_rate"] <= 0
                   else np.log10(km_B.cnt_single_step("diamond", "liquid", 1000.0, T)["I_rate"] * 2.5e6)),
        Tm_d10 + 30.0, Tm_d10 * 1.6
    )
    cs_15_40 = km_B.core_shell_barrier("bc8", 1500.0, 4000.0)
    print(f"\n[2] CNT & Spline Benchmarks (EOS-B):")
    print(f"  Spline accuracy (160 pts): max |dG|={max_dG_spl:.2e} eV/at, max |dV|/V={max_dV_spl:.2e}")
    print(f"  2401.08884 @ 1200 GPa: R_c(40)={c40['R_c']:.1f} A (ref ~36 A), dG*(7000K)={c70['dG_star']:.1f} eV (ref ~90 eV), "
          f"T_max={Tmax_12:.0f} K (ref ~6180-6300 K)")
    print(f"  2401.08884 superheating @ 1000 GPa: +{100*(Tsh_10-Tm_d10)/Tm_d10:.1f}% (ref +15-20%)")
    print(f"  2509.00423 core-shell @ (1.5 TPa, 4000 K): dG*={cs_15_40['dG_star']:.1f} eV (ref ~500 eV)")
    out["cnt_benchmarks"] = dict(
        spline_max_dG=max_dG_spl, spline_max_rel_dV=max_dV_spl,
        Rc_40_A=float(c40["R_c"]), dG_7000K_eV=float(c70["dG_star"]),
        Tmax_1200GPa_K=float(Tmax_12),
        superheat_1000GPa_pct=float(100 * (Tsh_10 - Tm_d10) / Tm_d10),
        martonak_1p5TPa_4000K_eV=float(cs_15_40["dG_star"]),
    )

    # ------------------------------------------------------------------
    # 3. Shock, Double-Shock & Decaying-Shock Reconciliation
    # ------------------------------------------------------------------
    print("\n[3] Single-Shock, Double-Shock & Decaying-Shock BC8 Crystallization:")
    ds_results = []
    for ename in ["EOS-B", "EOS-S", "EOS-Sun", "EOS-R"]:
        km = km_fam[ename]
        Tm_b, _, _ = km.melting_T_and_latent("bc8", 1150.0)
        Tm_d, _, _ = km.melting_T_and_latent("diamond", 1150.0)
        Tm_ref = max(Tm_b, Tm_d)
        t_g = np.linspace(0.0, 2.0, 1200)
        P_g = 1300.0 * (600.0 / 1300.0)**(t_g / 2.0)
        T_ext = Tm_ref + 5.2 * (P_g - 1150.0)
        for f_het in [1.0, 0.25, 0.10]:
            Xh, Th = km.integrate_kjma_path(
                t_g, P_g, T_ext, X0=(0.0, 1.0, 0.0, 0.0),
                microstructure="single_crystal", f_het_liq_to_solid=f_het,
                latent_heat_coupling=True
            )
            Xb = Xh[:, 2]
            idx = np.where(Xb >= 0.05)[0]
            if len(idx) > 0:
                i0 = idx[0]
                Pon, Ton = float(P_g[i0]), float(Th[i0])
                Tm_on, _, _ = km.melting_T_and_latent("bc8", Pon)
                dTuc = Tm_on - Ton
                Tar = float(np.max(Th[i0:min(len(Th), i0 + 150)]))
            else:
                Pon, Ton, Tm_on, dTuc, Tar = [None] * 5
            rec = dict(eos=ename, f_het=f_het, X_bc8_max=float(np.max(Xb)),
                       P_onset=Pon, T_onset=Ton, Tm_eq=Tm_on, dT_uc=dTuc, T_arrest=Tar)
            ds_results.append(rec)
            print(f"  {ename:7s} f_het={f_het:.2f}: X_BC8_max={rec['X_bc8_max']:.4f} | "
                  f"P_on={Pon}, T_on={Ton}, dT_uc={dTuc}, T_arrest={Tar}")
    out["decaying_shock"] = ds_results

    # Single-shock & double-shock benchmark points (EOS-B)
    ss_ds = {}
    for P_sh, T_sh in [(850.0, 7894.0), (950.0, 7912.0), (1200.0, 12240.0)]:
        t_g = np.linspace(0.0, 2.0, 400)
        X0 = (0.5, 0.5, 0.0, 0.0) if P_sh < 1100 else (0.0, 1.0, 0.0, 0.0)
        Xh, _ = km_B.integrate_kjma_path(t_g, np.full_like(t_g, P_sh), np.full_like(t_g, T_sh),
                                         X0=X0, microstructure="ncd", grain_size_nm=10.0)
        ss_ds[f"single_shock_{int(P_sh)}GPa"] = dict(X_dia=float(Xh[-1, 0]), X_liq=float(Xh[-1, 1]), X_bc8=float(Xh[-1, 2]))
    for T2 in [5400.0, 5800.0, 6200.0, 6600.0]:
        t_g = np.linspace(0.0, 5.0, 500)
        Xh, _ = km_B.integrate_kjma_path(t_g, np.full_like(t_g, 1200.0), np.full_like(t_g, T2),
                                         X0=(0.0, 1.0, 0.0, 0.0), microstructure="ncd", grain_size_nm=5.0)
        ss_ds[f"double_shock_1200GPa_{int(T2)}K"] = dict(X_liq=float(Xh[-1, 1]), X_bc8=float(Xh[-1, 2]))
    out["single_and_double_shock"] = ss_ds

    # ------------------------------------------------------------------
    # 4. 2 TPa & 5 TPa Ramp Persistence Bounds f_TQ^max & Transition Widths
    # ------------------------------------------------------------------
    print("\n[4] Exact 2 TPa (Lazicki) & 5 TPa (Smith) Ramp Persistence Bounds f_TQ^max (X_post < 10%):")
    ramp_bounds = []
    for ename in ["EOS-B", "EOS-S"]:
        km = km_fam[ename]
        for P_max, tau_r, tau_h, label in [(2000.0, 25.0, 5.0, "2TPa_Lazicki"), (5000.0, 15.0, 1.0, "5TPa_Smith")]:
            for Y_mod in ["bradley70", "swift_lower", "swift_smith"]:
                for micro, dg in [("single_crystal", 2000.0), ("ncd", 10.0)]:
                    def eval_f(f):
                        tr = compute_ramp_PT(km.eos, P_max, f_TQ=f, Y_model=Y_mod, P_foot=100.0, n_steps=250)
                        t_g = np.linspace(0.0, tau_r + tau_h, 500)
                        P_g = np.minimum(P_max, 100.0 + (P_max - 100.0) * (t_g / tau_r))
                        T_g = np.interp(P_g, tr["P"], tr["T"])
                        Xh, _ = km.integrate_kjma_path(t_g, P_g, T_g, X0=(1.0, 0.0, 0.0, 0.0),
                                                       microstructure=micro, grain_size_nm=dg)
                        return float(1.0 - Xh[-1, 0]), float(T_g[-1])
                    x1, T1 = eval_f(1.0)
                    if x1 < 0.10:
                        f_max, T_max = 1.01, T1
                    else:
                        lo, hi = 0.0, 1.0
                        for _ in range(10):
                            mid = 0.5 * (lo + hi)
                            xm, _ = eval_f(mid)
                            if xm < 0.10:
                                lo = mid
                            else:
                                hi = mid
                        f_max = 0.5 * (lo + hi)
                        _, T_max = eval_f(f_max)
                    rec = dict(eos=ename, exp=label, Y_model=Y_mod, micro=micro, f_TQ_max=f_max, T_peak_K=T_max)
                    ramp_bounds.append(rec)
                    f_str = ">1.00" if f_max > 1.0 else f"{f_max:.3f}"
                    print(f"  {ename} {label:12s} {Y_mod:11s} {micro:14s}: f_TQ^max={f_str:>6s} (T_peak={T_max:5.0f} K)")
    out["ramp_persistence_bounds"] = ramp_bounds

    # 5 TPa kinetic transition widths Delta_t(10%->90%) on EOS-B
    widths_5 = []
    for Y_mod, f_TQ, micro in [
        ("bradley70", 0.50, "ncd"), ("swift_lower", 0.35, "ncd"),
        ("swift_smith", 0.25, "ncd"), ("swift_smith", 0.35, "ncd"),
        ("swift_smith", 0.25, "single_crystal"),
    ]:
        tr = compute_ramp_PT(eos_B, 5000.0, f_TQ=f_TQ, Y_model=Y_mod, P_foot=100.0, n_steps=300)
        t_g = np.linspace(0.0, 16.0, 1000)
        P_g = np.minimum(5000.0, 100.0 + 4900.0 * (t_g / 15.0))
        T_g = np.interp(P_g, tr["P"], tr["T"])
        Xh, _ = km_B.integrate_kjma_path(t_g, P_g, T_g, X0=(1.0, 0.0, 0.0, 0.0), microstructure=micro, grain_size_nm=10.0)
        Xp = 1.0 - Xh[:, 0]
        i10, i90 = np.where(Xp >= 0.10)[0][0], np.where(Xp >= 0.90)[0][0]
        widths_5.append(dict(
            Y_model=Y_mod, f_TQ=f_TQ, micro=micro,
            P10_GPa=float(P_g[i10]), P90_GPa=float(P_g[i90]),
            dt_10_90_ns=float(t_g[i90] - t_g[i10]),
            X_bc8_end=float(Xh[-1, 2]), X_sc_end=float(Xh[-1, 3]),
        ))
    out["ramp_5tpa_transition_widths"] = widths_5

    # ------------------------------------------------------------------
    # 5. Synthetic NIF TARDIS XRD Sensitivity (Lazicki 2021)
    # ------------------------------------------------------------------
    print("\n[5] Synthetic NIF TARDIS XRD Detection Limits (Lazicki 2021):")
    d6 = verify_bc8_geometry(0.1510)
    xrd_res = compute_detection_limits(eos_B)
    for r in xrd_res:
        print(f"  {r['shot']} ({r['P_gpa']:4.0f} GPa, T={r['T']:4.0f} K): "
              f"X_BC8_min: MF={100*r['X_bc8_min_mf']:4.1f}%, iso={100*r['X_bc8_min_iso']:4.1f}%, "
              f"2xTex={100*r['X_bc8_min_tex']:4.1f}% | SC1={100*r['X_sc_min_iso']:4.1f}%")
    out["synthetic_xrd"] = dict(bc8_bond_ratio=float(d6[1] / d6[0]), shots=xrd_res)

    # ------------------------------------------------------------------
    # 6. 1D Lagrangian Hydrodynamics + Exact Sound-Speed Inversion (5 TPa)
    # ------------------------------------------------------------------
    print("\n[6] 1D Lagrangian Hydrodynamics & Plateau Visibility (0 -> 5 TPa, N_cells=600):")
    tab_h = build_ramp_phase_tables(eos_B, T_ref=2500.0)
    ref_P, ref_rho, ref_CL = tab_h["P_tab"], V_to_rho(tab_h["V_tabs"]["diamond"]), tab_h["CL_dia"]
    H_SLAB, GAUGES = 180.0, [40.0, 60.0]

    hydro_2step = []
    for tau_k in [0.01, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0]:
        run = run_1d_lagrangian_ramp(H_SLAB, tab_h, gauge_depths_um=GAUGES, n_cells=600,
                                     transition_mode="equilibrium_2step", tau_kin_ns=tau_k)
        inv = invert_insitu_gauges(run)
        m = analyze_plateau_visibility(inv, ref_P, ref_rho, ref_CL)
        m["tau_kin_ns"] = tau_k
        hydro_2step.append(m)
        print(f"  2-step tau={tau_k:4.2f} ns: C_L dip(1TPa)={100*m['CL_dip_1TPa']:5.1f}%, (3TPa)={100*m['CL_dip_3TPa']:5.1f}% | "
              f"comp(1TPa)={m['comp_spike_1TPa']:.2f}x, (3TPa)={m['comp_spike_3TPa']:.2f}x | "
              f"drho@4TPa={100*m['drho_4TPa']:+.2f}%")

    hydro_delayed = []
    for tau_k in [0.02, 0.25, 0.5, 1.0, 2.0, 5.0]:
        run = run_1d_lagrangian_ramp(H_SLAB, tab_h, gauge_depths_um=GAUGES, n_cells=600,
                                     transition_mode="delayed_sc_only", tau_kin_ns=tau_k, P_onset_delayed=2800.0)
        inv = invert_insitu_gauges(run)
        m = analyze_plateau_visibility(inv, ref_P, ref_rho, ref_CL)
        m["tau_kin_ns"] = tau_k
        hydro_delayed.append(m)
        print(f"  delay-SC tau={tau_k:4.2f} ns: C_L dip(3TPa)={100*m['CL_dip_3TPa']:5.1f}% | "
              f"comp(3TPa)={m['comp_spike_3TPa']:.2f}x | drho@4TPa={100*m['drho_4TPa']:+.2f}%")
    out["hydro_sweeps"] = dict(two_step=hydro_2step, delayed_sc=hydro_delayed)

    # ------------------------------------------------------------------
    # 7. Convergence Tables (ODE Time-Step + 1D Hydro Mesh, +1 step beyond)
    # ------------------------------------------------------------------
    print("\n[7] Strict Convergence Tables (+1 finer level beyond baseline):")
    conv_ode = []
    Tm_ref_B, _, _ = km_B.melting_T_and_latent("bc8", 1150.0)
    for n_t in [400, 800, 1600, 3200, 6400]:
        t_ds = np.linspace(0.0, 2.0, n_t)
        P_ds = 1300.0 * (600.0 / 1300.0)**(t_ds / 2.0)
        T_ext = Tm_ref_B + 5.2 * (P_ds - 1150.0)
        Xh, Th = km_B.integrate_kjma_path(t_ds, P_ds, T_ext, X0=(0.0, 1.0, 0.0, 0.0),
                                          f_het_liq_to_solid=0.25, latent_heat_coupling=True)
        i0 = np.where(Xh[:, 2] >= 0.05)[0][0]
        rec = dict(N_t=n_t, T_onset_K=float(Th[i0]), P_onset_GPa=float(P_ds[i0]), X_bc8_max=float(np.max(Xh[:, 2])))
        conv_ode.append(rec)
        print(f"  ODE N_t={n_t:4d}: T_onset={rec['T_onset_K']:7.2f} K, P_onset={rec['P_onset_GPa']:6.2f} GPa, X_BC8_max={rec['X_bc8_max']:.6f}")

    conv_mesh = []
    for nc in [150, 300, 600, 1200, 1800]:
        r_eq = run_1d_lagrangian_ramp(H_SLAB, tab_h, gauge_depths_um=GAUGES, n_cells=nc,
                                      transition_mode="equilibrium_2step", tau_kin_ns=0.5)
        m_eq = analyze_plateau_visibility(invert_insitu_gauges(r_eq), ref_P, ref_rho, ref_CL)
        r_fr = run_1d_lagrangian_ramp(H_SLAB, tab_h, gauge_depths_um=GAUGES, n_cells=nc,
                                      transition_mode="frozen_diamond")
        inv_fr = invert_insitu_gauges(r_fr)
        rho_e = np.interp(inv_fr["sigma_x"], ref_P, ref_rho)
        mc = (inv_fr["sigma_x"] >= 300.0) & (inv_fr["sigma_x"] <= 4600.0)
        err_fr = float(np.max(np.abs(inv_fr["rho"][mc] - rho_e[mc]) / rho_e[mc]))
        rec = dict(N_cells=nc, CL_dip_1TPa_pct=100 * m_eq["CL_dip_1TPa"],
                   CL_dip_3TPa_pct=100 * m_eq["CL_dip_3TPa"],
                   drho_4TPa_pct=100 * m_eq["drho_4TPa"],
                   frozen_dia_max_rho_err_pct=100 * err_fr)
        conv_mesh.append(rec)
        print(f"  Hydro N_cells={nc:4d}: C_L dip(1TPa)={rec['CL_dip_1TPa_pct']:5.2f}%, (3TPa)={rec['CL_dip_3TPa_pct']:5.2f}%, "
              f"drho(4TPa)={rec['drho_4TPa_pct']:+5.3f}%, frozen_dia_err={rec['frozen_dia_max_rho_err_pct']:.3f}%")

    out["convergence"] = dict(ode_timestep=conv_ode, hydro_mesh=conv_mesh)
    out["wall_time_sec"] = round(time.time() - t0_all, 2)

    out_path = os.path.join(HERE, "summary_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved all results to {out_path} in {out['wall_time_sec']:.1f} s.")


if __name__ == "__main__":
    main()
