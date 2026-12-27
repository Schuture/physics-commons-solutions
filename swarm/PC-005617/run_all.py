#!/usr/bin/env python3
"""
Master self-contained reproduction script for PC-005617:
  Reconciling terapascal ramp-compression persistence of diamond with the
  shock-inferred diamond-BC8-liquid triple point in carbon.

Run command (single-threaded, < 500 MB RAM, ~14.5 min wall time):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
      python3 run_all.py

Outputs:
  - Prints all benchmark, experimental comparison, sensitivity, and convergence tables
  - Saves machine-readable results to summary_results.json in the same directory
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
    build_ramp_phase_tables, make_shockfree_ramp_drive, run_1d_lagrangian_ramp,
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

    # All three solid-liquid triple points of EOS-B and dS_melt without liquid F_elec
    tp_B = {}
    for label, p1, p2, guess in [
        ("dia_bc8_liq", "diamond", "bc8", [800.0, 7800.0]),
        ("bc8_sc_liq", "bc8", "sc", [2750.0, 5950.0]),
        ("sc_sh_liq", "sc", "sh", [5100.0, 7000.0]),
    ]:
        sol_tp = optimize.root(
            lambda x: [eos_B[p2].G_V_S_E_of_PT(x[0], x[1])[0] - eos_B[p1].G_V_S_E_of_PT(x[0], x[1])[0],
                       eos_B["liquid"].G_V_S_E_of_PT(x[0], x[1])[0] - eos_B[p1].G_V_S_E_of_PT(x[0], x[1])[0]],
            guess
        )
        Ptp, Ttp = float(sol_tp.x[0]), float(sol_tp.x[1])
        _, V1, S1, _ = eos_B[p1].G_V_S_E_of_PT(Ptp, Ttp)
        _, V2, S2, _ = eos_B[p2].G_V_S_E_of_PT(Ptp, Ttp)
        _, Vl, Sl, _ = eos_B["liquid"].G_V_S_E_of_PT(Ptp, Ttp)
        tp_B[label] = dict(
            P_tp=Ptp, T_tp=Ttp,
            rho_1=float(V_to_rho(V1)), rho_2=float(V_to_rho(V2)), rho_liq=float(V_to_rho(Vl)),
            dS_melt_1=float(Sl - S1),
        )
        print(f"  EOS-B TP {label:11s}: ({Ptp:6.1f} GPa, {Ttp:6.1f} K), rhos=({V_to_rho(V1):.3f}, {V_to_rho(V2):.3f}, {V_to_rho(Vl):.3f}) g/cc")
    out["eos_B_triple_points"] = tp_B

    eos_noel = build_benedict_eos(elec_scale_liq=0.0)
    sol_ne = optimize.root(
        lambda x: [eos_noel["bc8"].G_V_S_E_of_PT(x[0], x[1])[0] - eos_noel["diamond"].G_V_S_E_of_PT(x[0], x[1])[0],
                   eos_noel["liquid"].G_V_S_E_of_PT(x[0], x[1])[0] - eos_noel["diamond"].G_V_S_E_of_PT(x[0], x[1])[0]],
        [800.0, 8000.0]
    )
    _, _, Sd_ne, _ = eos_noel["diamond"].G_V_S_E_of_PT(float(sol_ne.x[0]), float(sol_ne.x[1]))
    _, _, Sl_ne, _ = eos_noel["liquid"].G_V_S_E_of_PT(float(sol_ne.x[0]), float(sol_ne.x[1]))
    out["dS_melt_no_elec"] = dict(P_tp=float(sol_ne.x[0]), T_tp=float(sol_ne.x[1]), dS_melt_dia=float(Sl_ne - Sd_ne))
    print(f"  EOS-B no F_elec_liq: TP=({sol_ne.x[0]:.1f} GPa, {sol_ne.x[1]:.1f} K), dS_melt={Sl_ne-Sd_ne:.3f} kB/at")

    # Metastable diamond melt line & 2500 K densities up to 5.0 TPa (EOS-B)
    meta_melt = {}
    for P in [500, 800, 935, 1000, 1500, 2000, 2500, 2836, 3000, 3500, 4000, 4500, 5000]:
        try:
            Tm_d = float(phase_boundary_T(eos_B["diamond"], eos_B["liquid"], float(P), (500.0, 14000.0)))
        except ValueError:
            Tm_d = None
        Tm_b = float(phase_boundary_T(eos_B["bc8"], eos_B["liquid"], float(P), (500.0, 14000.0)))
        Tm_sc = float(phase_boundary_T(eos_B["sc"], eos_B["liquid"], float(P), (500.0, 14000.0)))
        meta_melt[str(P)] = dict(Tm_dia_meta=Tm_d, Tm_bc8=Tm_b, Tm_sc=Tm_sc)
    out["melting_curves_EOS_B"] = meta_melt
    Tm_dia_2000_S = float(phase_boundary_T(fam["EOS-S"][0]["diamond"], fam["EOS-S"][0]["liquid"], 2000.0, (500.0, 14000.0)))
    out["Tm_dia_meta_2000GPa_EOS_S"] = Tm_dia_2000_S
    tr_foot = compute_ramp_PT(eos_B, 200.0, f_TQ=0.0, Y_model="zero", P_foot=100.0, n_steps=20)
    out["T_foot_100GPa_K"] = float(tr_foot["T"][0])
    print(f"  EOS-S Tm_dia_meta(2000 GPa)={Tm_dia_2000_S:.1f} K | EOS-B 100 GPa Hugoniot T_foot={tr_foot['T'][0]:.1f} K")

    dens_2500 = {}
    for P in [935, 1500, 2000, 2836, 3500, 4000, 5000]:
        rd = float(V_to_rho(eos_B["diamond"].V_of_PT(float(P), 2500.0)))
        rb = float(V_to_rho(eos_B["bc8"].V_of_PT(float(P), 2500.0)))
        rs = float(V_to_rho(eos_B["sc"].V_of_PT(float(P), 2500.0)))
        dens_2500[str(P)] = dict(
            rho_dia=rd, rho_bc8=rb, rho_sc=rs,
            drho_bc8_pct=100.0 * (rb - rd) / rd,
            drho_sc_pct=100.0 * (rs - rd) / rd,
        )
    out["densities_2500K_EOS_B"] = dens_2500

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
                i_min = int(np.argmin(Th[:i0 + 5]))
                Pmin, Tmin = float(P_g[i_min]), float(Th[i_min])
                Tm_min, _, _ = km.melting_T_and_latent("bc8", Pmin)
                dTuc_pk = Tm_min - Tmin
                rebound = Ton - Tmin
            else:
                Pon, Ton, Tm_on, dTuc, Tar = [None] * 5
                Pmin, Tmin, dTuc_pk, rebound = [None] * 4
            rec = dict(eos=ename, f_het=f_het, X_bc8_max=float(np.max(Xb)),
                       P_onset=Pon, T_onset=Ton, Tm_eq=Tm_on, dT_uc=dTuc, T_arrest=Tar,
                       P_min=Pmin, T_min=Tmin, dT_uc_peak=dTuc_pk, rebound_to_onset=rebound)
            ds_results.append(rec)
            print(f"  {ename:7s} f_het={f_het:.2f}: X_BC8_max={rec['X_bc8_max']:.4f} | "
                  f"P_on={Pon}, T_on={Ton}, dT_uc={dTuc}, dT_pk={dTuc_pk}, T_arrest={Tar}")
    out["decaying_shock"] = ds_results

    # Homogeneous decaying-shock scan over tau_decay = 1, 2, 4 ns
    ds_hom_scan = []
    for ename in ["EOS-B", "EOS-S", "EOS-Sun", "EOS-R"]:
        km = km_fam[ename]
        Tm_b, _, _ = km.melting_T_and_latent("bc8", 1150.0)
        Tm_d, _, _ = km.melting_T_and_latent("diamond", 1150.0)
        Tm_ref = max(Tm_b, Tm_d)
        for tau_d in [1.0, 2.0, 4.0]:
            t_h = np.linspace(0.0, tau_d, 1200)
            P_h = 1300.0 * (600.0 / 1300.0)**(t_h / tau_d)
            T_h = Tm_ref + 5.2 * (P_h - 1150.0)
            Xh, _ = km.integrate_kjma_path(
                t_h, P_h, T_h, X0=(0.0, 1.0, 0.0, 0.0),
                microstructure="single_crystal", f_het_liq_to_solid=1.0,
                latent_heat_coupling=True
            )
            ds_hom_scan.append(dict(eos=ename, tau_decay_ns=tau_d, X_bc8_max=float(np.max(Xh[:, 2]))))
    out["decaying_shock_hom_tau_scan"] = ds_hom_scan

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
                        return float(1.0 - Xh[-1, 0]), float(T_g[-1]), float(np.max(Xh[:, 1]))
                    x1, T1, xl1 = eval_f(1.0)
                    if x1 < 0.10:
                        f_max, T_max, xl_max = 1.01, T1, xl1
                    else:
                        lo, hi = 0.0, 1.0
                        for _ in range(10):
                            mid = 0.5 * (lo + hi)
                            xm, _, _ = eval_f(mid)
                            if xm < 0.10:
                                lo = mid
                            else:
                                hi = mid
                        f_max = 0.5 * (lo + hi)
                        _, T_max, xl_max = eval_f(f_max)
                    rec = dict(eos=ename, exp=label, Y_model=Y_mod, micro=micro,
                               f_TQ_max=f_max, T_peak_K=T_max, max_X_liq=xl_max)
                    ramp_bounds.append(rec)
                    f_str = ">1.00" if f_max > 1.0 else f"{f_max:.3f}"
                    print(f"  {ename} {label:12s} {Y_mod:11s} {micro:14s}: f_TQ^max={f_str:>6s} (T_peak={T_max:5.0f} K, max_Xliq={xl_max:.2e})")
    out["ramp_persistence_bounds"] = ramp_bounds

    # 4b. VFT diffusivity-arrest slope scan dT_0/dP in [0.08, 0.16, 0.24] K/GPa at 5 TPa (EOS-B)
    print("\n[4b] VFT Diffusivity-Arrest Slope Scan dT_0/dP in [0.08, 0.16, 0.24] K/GPa (EOS-B, 5 TPa):")
    vft_scan = []
    base_5tpa_B = {(r["Y_model"], r["micro"]): r for r in ramp_bounds if r["eos"] == "EOS-B" and r["exp"] == "5TPa_Smith"}
    for slope in [0.08, 0.16, 0.24]:
        km_vft = km_B if slope == 0.16 else CarbonKineticsModel(eos_B, dT0_dP=slope, fast_table=km_B.tab)
        for Y_mod in ["bradley70", "swift_lower", "swift_smith"]:
            for micro, dg in [("single_crystal", 2000.0), ("ncd", 10.0)]:
                if slope == 0.16:
                    rb = base_5tpa_B[(Y_mod, micro)]
                    f_max, T_max = rb["f_TQ_max"], rb["T_peak_K"]
                else:
                    def eval_vft(f):
                        tr = compute_ramp_PT(eos_B, 5000.0, f_TQ=f, Y_model=Y_mod, P_foot=100.0, n_steps=250)
                        t_g = np.linspace(0.0, 16.0, 500)
                        P_g = np.minimum(5000.0, 100.0 + 4900.0 * (t_g / 15.0))
                        T_g = np.interp(P_g, tr["P"], tr["T"])
                        Xh, _ = km_vft.integrate_kjma_path(t_g, P_g, T_g, X0=(1.0, 0.0, 0.0, 0.0),
                                                           microstructure=micro, grain_size_nm=dg)
                        return float(1.0 - Xh[-1, 0]), float(T_g[-1])
                    lo, hi = 0.0, 1.0
                    for _ in range(10):
                        mid = 0.5 * (lo + hi)
                        if eval_vft(mid)[0] < 0.10:
                            lo = mid
                        else:
                            hi = mid
                    f_max = 0.5 * (lo + hi)
                    _, T_max = eval_vft(f_max)
                T0_5TPa = 2100.0 + slope * 5000.0
                rec = dict(dT0_dP=slope, T0_5TPa_K=T0_5TPa, Y_model=Y_mod, micro=micro,
                           f_TQ_max=f_max, T_peak_K=T_max, T_peak_minus_T0=T_max - T0_5TPa)
                vft_scan.append(rec)
                print(f"  dT0/dP={slope:.2f} (T0@5TPa={T0_5TPa:.0f} K) {Y_mod:11s} {micro:14s}: "
                      f"f_TQ^max={f_max:.3f}, T_peak={T_max:.1f} K (T0+{T_max-T0_5TPa:.0f} K)")
    out["vft_slope_scan"] = vft_scan

    # 4b2. Arrhenius-vs-VFT diffusivity comparison (same MD calibration at 5000 K & 10000 K, no T_0 arrest)
    print("\n[4b2] Arrhenius-vs-VFT Diffusivity Comparison (EOS-B, no T_0(P) arrest):")
    km_arr = CarbonKineticsModel(eos_B, fast_table=km_B.tab)
    def _D_arrhenius(P_gpa, T):
        _, Vl = km_arr.GV("liquid", P_gpa, max(T, 3000.0))
        return 30.6 * (Vl / 2.8)**1.5 * np.exp(-20880.0 / max(T, 300.0))
    km_arr.liquid_diffusivity = _D_arrhenius
    arr_vs_vft = []
    for P_max, tau_r, tau_h, Y_mod, micro, dg, exp_lbl in [
        (2000.0, 25.0, 5.0, "swift_smith", "ncd", 10.0, "2TPa_Lazicki"),
        (5000.0, 15.0, 1.0, "swift_smith", "ncd", 10.0, "5TPa_Smith"),
        (5000.0, 15.0, 1.0, "bradley70", "ncd", 10.0, "5TPa_Smith"),
    ]:
        def eval_arr(f):
            tr = compute_ramp_PT(eos_B, P_max, f_TQ=f, Y_model=Y_mod, P_foot=100.0, n_steps=250)
            t_g = np.linspace(0.0, tau_r + tau_h, 500)
            P_g = np.minimum(P_max, 100.0 + (P_max - 100.0) * (t_g / tau_r))
            T_g = np.interp(P_g, tr["P"], tr["T"])
            Xh, _ = km_arr.integrate_kjma_path(t_g, P_g, T_g, X0=(1.0, 0.0, 0.0, 0.0),
                                               microstructure=micro, grain_size_nm=dg)
            return float(1.0 - Xh[-1, 0]), float(T_g[-1])
        lo, hi = 0.0, 1.0
        for _ in range(10):
            mid = 0.5 * (lo + hi)
            if eval_arr(mid)[0] < 0.10:
                lo = mid
            else:
                hi = mid
        f_arr = 0.5 * (lo + hi)
        _, T_arr = eval_arr(f_arr)
        rec = dict(exp=exp_lbl, Y_model=Y_mod, micro=micro,
                   f_TQ_max_arrhenius=f_arr, T_peak_arrhenius_K=T_arr)
        arr_vs_vft.append(rec)
        print(f"  Arrhenius (no T_0) {exp_lbl:12s} {Y_mod:11s} {micro}: f_TQ^max={f_arr:.4f}, T_peak={T_arr:.1f} K")
    out["arrhenius_vs_vft_check"] = arr_vs_vft

    # 4c. Turnbull interfacial-energy coefficient variation alpha_T +-10% (EOS-B)
    print("\n[4c] Turnbull Coefficient Variation alpha_T +-10% (EOS-B):")
    turnbull_res = []
    Tm_b1150, _, _ = km_B.melting_T_and_latent("bc8", 1150.0)
    t_ds2 = np.linspace(0.0, 2.0, 1200)
    P_ds2 = 1300.0 * (600.0 / 1300.0)**(t_ds2 / 2.0)
    T_ds2 = Tm_b1150 + 5.2 * (P_ds2 - 1150.0)
    for scale in [0.9, 1.0, 1.1]:
        km_t = km_B if scale == 1.0 else CarbonKineticsModel(
            eos_B, alpha_T_bc8=0.325 * scale, alpha_T_dia=0.285 * scale,
            alpha_T_sc=0.260 * scale, fast_table=km_B.tab
        )
        # 2 TPa NCD swift_smith ceiling
        if scale == 1.0:
            rb2 = [r for r in ramp_bounds if r["eos"] == "EOS-B" and r["exp"] == "2TPa_Lazicki"
                   and r["Y_model"] == "swift_smith" and r["micro"] == "ncd"][0]
            f_2tpa, T_2tpa = rb2["f_TQ_max"], rb2["T_peak_K"]
        else:
            def eval_tb(f):
                tr = compute_ramp_PT(eos_B, 2000.0, f_TQ=f, Y_model="swift_smith", P_foot=100.0, n_steps=250)
                t_g = np.linspace(0.0, 30.0, 500)
                P_g = np.minimum(2000.0, 100.0 + 1900.0 * (t_g / 25.0))
                T_g = np.interp(P_g, tr["P"], tr["T"])
                Xh, _ = km_t.integrate_kjma_path(t_g, P_g, T_g, X0=(1.0, 0.0, 0.0, 0.0),
                                                 microstructure="ncd", grain_size_nm=10.0)
                return float(1.0 - Xh[-1, 0]), float(T_g[-1])
            lo, hi = 0.0, 1.0
            for _ in range(10):
                mid = 0.5 * (lo + hi)
                if eval_tb(mid)[0] < 0.10:
                    lo = mid
                else:
                    hi = mid
            f_2tpa = 0.5 * (lo + hi)
            _, T_2tpa = eval_tb(f_2tpa)
        # Decaying shock f_het = 0.25
        Xh, Th = km_t.integrate_kjma_path(t_ds2, P_ds2, T_ds2, X0=(0.0, 1.0, 0.0, 0.0),
                                          microstructure="single_crystal", f_het_liq_to_solid=0.25,
                                          latent_heat_coupling=True)
        idx_b = np.where(Xh[:, 2] >= 0.05)[0]
        i0_b = idx_b[0]
        Pon_b, Ton_b = float(P_ds2[i0_b]), float(Th[i0_b])
        Tm_on_b, _, _ = km_t.melting_T_and_latent("bc8", Pon_b)
        idx_d = np.where(Xh[:, 0] >= 0.05)[0]
        Pon_d = float(P_ds2[idx_d[0]]) if len(idx_d) > 0 else None
        rec = dict(
            alpha_scale=scale, alpha_T_bc8=0.325 * scale, alpha_T_dia=0.285 * scale,
            f_TQ_max_2TPa_NCD_swift_smith=f_2tpa, T_peak_2TPa_K=T_2tpa,
            ds_X_bc8_max=float(np.max(Xh[:, 2])), ds_X_dia_max=float(np.max(Xh[:, 0])),
            ds_P_onset_bc8_GPa=Pon_b, ds_dT_uc_K=float(Tm_on_b - Ton_b),
            ds_P_onset_dia_5pct_GPa=Pon_d,
        )
        turnbull_res.append(rec)
        print(f"  alpha x{scale:.1f}: 2TPa NCD f_TQ^max={f_2tpa:.3f} | DS(f_het=0.25): "
              f"X_BC8={rec['ds_X_bc8_max']:.4f}, X_dia={rec['ds_X_dia_max']:.4f} (P_dia={Pon_d}), dT_uc={rec['ds_dT_uc_K']:.1f} K")
    out["turnbull_sensitivity"] = turnbull_res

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
    tab_h = build_ramp_phase_tables(eos_B, T_ref=2500.0, include_liquid=True, T_liq=3500.0)
    ref_P, ref_rho, ref_CL = tab_h["P_tab"], V_to_rho(tab_h["V_tabs"]["diamond"]), tab_h["CL_dia"]
    H_SLAB, GAUGES = 180.0, [40.0, 60.0]

    # Concave shock-free ideal ramp KJMA transition widths (direct comparison with 1D hydro drive)
    t_drv, P_drv, tau_ramp_cc = make_shockfree_ramp_drive(tab_h, P_max=5000.0, h_focus_um=110.0, t_pad_ns=1.5)
    dP_dt_cc = np.gradient(P_drv, t_drv)
    m28_cc = P_drv >= 2800.0
    i28_cc = int(np.searchsorted(P_drv, 2800.0))
    m100_cc = P_drv >= 100.0
    t_cc = np.linspace(float(t_drv[m100_cc][0]), tau_ramp_cc, 1000)
    P_cc = np.interp(t_cc, t_drv, P_drv)
    concave_cases = []
    concave_profiles = {}
    print(f"\n[6a] Concave Ideal Shock-Free Ramp KJMA Widths (tau_ramp={tau_ramp_cc:.2f} ns, "
          f"dt(2.8->5.0)={tau_ramp_cc-float(t_drv[i28_cc]):.2f} ns, "
          f"dP/dt={float(np.min(dP_dt_cc[m28_cc])):.0f}-{float(np.max(dP_dt_cc[m28_cc])):.0f} GPa/ns):")
    for Y_mod, f_TQ, micro in [
        ("bradley70", 0.50, "ncd"), ("swift_lower", 0.35, "ncd"),
        ("swift_smith", 0.25, "ncd"), ("swift_smith", 0.35, "ncd"),
        ("swift_smith", 0.25, "single_crystal"),
    ]:
        tr = compute_ramp_PT(eos_B, 5000.0, f_TQ=f_TQ, Y_model=Y_mod, P_foot=100.0, n_steps=300)
        T_cc = np.interp(P_cc, tr["P"], tr["T"])
        Xh, _ = km_B.integrate_kjma_path(t_cc, P_cc, T_cc, X0=(1.0, 0.0, 0.0, 0.0), microstructure=micro, grain_size_nm=10.0)
        Xp = 1.0 - Xh[:, 0]
        i10 = np.where(Xp >= 0.10)[0]
        i90 = np.where(Xp >= 0.90)[0]
        P10, P90 = float(P_cc[i10[0]]), float(P_cc[i90[0]])
        dt_tr = float(t_cc[i90[0]] - t_cc[i10[0]])
        i10_sc = np.where(Xh[:, 3] >= 0.10)[0]
        i90_sc = np.where(Xh[:, 3] >= 0.90)[0]
        P10_sc = float(P_cc[i10_sc[0]]) if len(i10_sc) else None
        P90_sc = float(P_cc[i90_sc[0]]) if len(i90_sc) else None
        dP_sc = (P90_sc - P10_sc) if (P10_sc is not None and P90_sc is not None) else None
        rec = dict(
            Y_model=Y_mod, f_TQ=f_TQ, micro=micro,
            P10_GPa=P10, P90_GPa=P90, dP_10_90_GPa=P90 - P10, dt_10_90_ns=dt_tr,
            P10_sc_GPa=P10_sc, P90_sc_GPa=P90_sc, dP_sc_10_90_GPa=dP_sc,
            max_X_liq=float(np.max(Xh[:, 1])), X_bc8_end=float(Xh[-1, 2]), X_sc_end=float(Xh[-1, 3]),
        )
        concave_cases.append(rec)
        concave_profiles[(Y_mod, f_TQ, micro)] = (P_cc.copy(), Xh[:, 1].copy(), Xh[:, 2].copy(), Xh[:, 3].copy())
        print(f"  {Y_mod:11s} f={f_TQ:.2f} {micro:14s}: 1-Xd [{P10:.0f}->{P90:.0f}] dP={P90-P10:.0f} GPa (dt={dt_tr:.3f} ns) | "
              f"X_sc_end={Xh[-1,3]:.3f}, max_Xliq={np.max(Xh[:,1]):.3f}")
    out["ramp_5tpa_concave_widths"] = dict(
        tau_ramp_ns=tau_ramp_cc,
        t_2p8TPa_ns=float(t_drv[i28_cc]),
        dt_2p8_to_5p0_ns=tau_ramp_cc - float(t_drv[i28_cc]),
        dP_dt_2p8_5p0_min_GPa_ns=float(np.min(dP_dt_cc[m28_cc])),
        dP_dt_2p8_5p0_max_GPa_ns=float(np.max(dP_dt_cc[m28_cc])),
        cases=concave_cases,
    )

    hydro_2step = []
    eq_density_bench = {}
    for tau_k in [0.01, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0]:
        run = run_1d_lagrangian_ramp(H_SLAB, tab_h, gauge_depths_um=GAUGES, n_cells=600,
                                     transition_mode="equilibrium_2step", tau_kin_ns=tau_k)
        inv = invert_insitu_gauges(run)
        m = analyze_plateau_visibility(inv, ref_P, ref_rho, ref_CL)
        m["tau_kin_ns"] = tau_k
        hydro_2step.append(m)
        if tau_k == 0.01:
            for P_chk, ph_name in [(1500.0, "bc8"), (3500.0, "sc"), (4000.0, "sc")]:
                rho_inv = float(np.interp(P_chk, inv["sigma_x"], inv["rho"]))
                rho_ex = float(V_to_rho(eos_B[ph_name].V_of_PT(P_chk, 2500.0)))
                eq_density_bench[f"{int(P_chk)}GPa_{ph_name}"] = dict(
                    rho_inv=rho_inv, rho_exact=rho_ex, rel_err_pct=100.0 * abs(rho_inv - rho_ex) / rho_ex
                )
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

    # Y = 100 GPa deviatoric strength case
    print("\n[6b] 1D Lagrangian Hydrodynamics with Y = 100 GPa Strength (2-step, N_cells=600):")
    hydro_Y100 = []
    for tau_k in [0.01, 0.5, 1.0, 1.5]:
        run = run_1d_lagrangian_ramp(H_SLAB, tab_h, gauge_depths_um=GAUGES, n_cells=600,
                                     transition_mode="equilibrium_2step", tau_kin_ns=tau_k, Y_strength_gpa=100.0)
        inv = invert_insitu_gauges(run)
        m = analyze_plateau_visibility(inv, ref_P, ref_rho, ref_CL)
        m["tau_kin_ns"] = tau_k
        m["Y_strength_gpa"] = 100.0
        hydro_Y100.append(m)
        print(f"  2-step Y=100 GPa tau={tau_k:4.2f} ns: C_L dip(1TPa)={100*m['CL_dip_1TPa']:5.1f}%, (3TPa)={100*m['CL_dip_3TPa']:5.1f}%")

    # Smooth pressure-width diamond->SC scan & direct concave-ramp 4-phase KJMA hydro check
    print("\n[6c] Smooth Pressure-Width SC Scan & Direct Concave-Ramp KJMA Hydro Check (N_cells=600):")
    hydro_smooth_dP = []
    for dP_tr in [200.0, 400.0, 600.0, 800.0, 1000.0]:
        run = run_1d_lagrangian_ramp(H_SLAB, tab_h, gauge_depths_um=GAUGES, n_cells=600,
                                     transition_mode="smooth_sc_width", P_onset_delayed=3200.0, dP_trans_10_90=dP_tr)
        inv = invert_insitu_gauges(run)
        m = analyze_plateau_visibility(inv, ref_P, ref_rho, ref_CL)
        m["dP_trans_10_90_GPa"] = dP_tr
        hydro_smooth_dP.append(m)
        print(f"  smooth-SC dP_10_90={dP_tr:6.0f} GPa: C_L dip(3TPa)={100*m['CL_dip_3TPa']:5.1f}%, "
              f"comp(3TPa)={m['comp_spike_3TPa']:.2f}x, drho@4TPa={100*m['drho_4TPa']:+.2f}%")

    hydro_concave_kjma = []
    for key in [("bradley70", 0.50, "ncd"), ("swift_lower", 0.35, "ncd"), ("swift_smith", 0.25, "ncd")]:
        P_k, Xl_k, Xb_k, Xsc_k = concave_profiles[key]
        run_4 = run_1d_lagrangian_ramp(H_SLAB, tab_h, gauge_depths_um=GAUGES, n_cells=600,
                                       transition_mode="tabulated_kjma", kjma_profile=(P_k, Xl_k, Xb_k, Xsc_k))
        m4 = analyze_plateau_visibility(invert_insitu_gauges(run_4), ref_P, ref_rho, ref_CL)
        run_c = run_1d_lagrangian_ramp(H_SLAB, tab_h, gauge_depths_um=GAUGES, n_cells=600,
                                       transition_mode="tabulated_kjma", kjma_profile=(P_k, np.zeros_like(Xl_k), Xb_k, Xsc_k))
        mc = analyze_plateau_visibility(invert_insitu_gauges(run_c), ref_P, ref_rho, ref_CL)
        rec = dict(
            Y_model=key[0], f_TQ=key[1], micro=key[2],
            CL_dip_3TPa_4phase=m4["CL_dip_3TPa"], comp_spike_3TPa_4phase=m4["comp_spike_3TPa"],
            CL_dip_3TPa_cryst_only=mc["CL_dip_3TPa"], comp_spike_3TPa_cryst_only=mc["comp_spike_3TPa"],
        )
        hydro_concave_kjma.append(rec)
        print(f"  concave-KJMA {key[0]:11s} f={key[1]:.2f}: 4-phase dip={100*m4['CL_dip_3TPa']:5.1f}% "
              f"(comp {m4['comp_spike_3TPa']:.2f}x) | cryst-only dip={100*mc['CL_dip_3TPa']:5.1f}% (comp {mc['comp_spike_3TPa']:.2f}x)")

    out["hydro_eq_density_benchmark"] = eq_density_bench
    out["hydro_phase_boundaries_2500K"] = dict(P_dB_GPa=float(tab_h["P_dB"]), P_bS_GPa=float(tab_h["P_bS"]))
    out["hydro_sweeps"] = dict(
        two_step=hydro_2step,
        delayed_sc=hydro_delayed,
        two_step_Y100=hydro_Y100,
        smooth_sc_width=hydro_smooth_dP,
        concave_kjma_4phase=hydro_concave_kjma,
    )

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
