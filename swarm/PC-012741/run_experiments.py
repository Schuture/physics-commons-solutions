"""Master experiment, validation, Pareto, and convergence driver for PC-012741.

Produces JSON and CSV datasets in submission/PC-012741/data/ with zero circular fitting.
Run single-threaded:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=.tmp \
  python3 submission/PC-012741/run_experiments.py
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path

import numpy as np

import membrane_params as mp
import pde_solver as ps
import analytic_theory as at

OUT_DIR = Path(__file__).resolve().parent / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def save_json(name: str, obj) -> None:
    with open(OUT_DIR / name, "w") as f:
        json.dump(obj, f, indent=2)


def exp1_validation() -> dict:
    """Zero-fit validation against PMC8433790, PMC9453797, PMC12811668, and exact theorems."""
    # 1a. PMC8433790 Tables 2-3 conductivities (DI water, c_ext -> 0)
    benchmarks_8433790 = [
        ("Selemion_AMVN", "HCO3-", 0.22, 1.02, 1.50, 1.50, 4.10),
        ("Selemion_AMVN", "Cl-",   0.15, 1.01, 1.50, 1.50, 7.00),
        ("PEGDA_APTA_A8", "HCO3-", 0.49, 1.25, 0.125, 0.35, 0.90),
        ("PEGDA_APTA_A8", "Cl-",   0.46, 1.24, 0.125, 0.35, 1.00),
        ("PEGDA_APTA_A12","HCO3-", 0.50, 1.22, 0.190, 0.45, 0.80),
        ("PEGDA_APTA_A12","Cl-",   0.46, 1.21, 0.190, 0.45, 1.20),
    ]
    modes = ["mm_strict", "mm_eff", "perc_2p5", "bruggeman"]
    cond_rows = []
    mre_by_mode = {m: [] for m in modes}
    mre_by_mode_man = {m: [] for m in modes}
    for name, ion, phi_w, rho_p, iec, xi, meas in benchmarks_8433790:
        c_fix = iec * rho_p * (1.0 - phi_w) / phi_w
        row = {"membrane": name, "ion": ion, "phi_w": phi_w, "c_fix_M": round(c_fix, 4), "meas_mScm": meas}
        for mode in modes:
            p0 = mp.predict_conductivity_sm(c_fix, 1e-5, phi_w, mp.D0_WATER[ion], mp.D0_WATER["K+"], 0.0, 0.0, model=mode)
            pm = mp.predict_conductivity_sm(c_fix, 1e-5, phi_w, mp.D0_WATER[ion], mp.D0_WATER["K+"], xi, 0.0, model=mode)
            pm_mob = mp.predict_conductivity_sm(c_fix, 1e-5, phi_w, mp.D0_WATER[ion], mp.D0_WATER["K+"], xi, 1.0, model=mode)
            row[f"{mode}_noMan"] = round(p0["sigma_mScm"], 4)
            row[f"{mode}_Man_f0"] = round(pm["sigma_mScm"], 4)
            row[f"{mode}_Man_f1"] = round(pm_mob["sigma_mScm"], 4)
            mre_by_mode[mode].append(abs(p0["sigma_mScm"] - meas) / meas)
            mre_by_mode_man[mode].append(abs(pm_mob["sigma_mScm"] - meas) / meas)
        cond_rows.append(row)

    # phi_w gravimetric identity check against PMC8433790 Table 2
    phi_checks = []
    for name, omega, rho, phi_meas in [
        ("PEGDA_A0", 68.0, 1.22, 0.45),
        ("PEGDA_APTA_A8_HCO3", 77.0, 1.25, 0.49),
        ("PEGDA_APTA_A12_HCO3", 83.0, 1.22, 0.50),
        ("Selemion_AMVN_HCO3", 27.0, 1.02, 0.22),
        ("Selemion_AMVN_Cl", 18.0, 1.01, 0.15),
    ]:
        phi_c = mp.phi_w_from_uptake(omega, rho)
        phi_checks.append({"membrane": name, "phi_w_meas": phi_meas, "phi_w_calc": round(phi_c, 4), "abs_err": round(abs(phi_c - phi_meas), 4)})

    # 1b. Nafion 117 / commercial AEM literature sanity check (not fitted)
    lit_checks = []
    for mname, mode_list in [("Nafion117_H", modes), ("Nafion117_K", modes), ("Sustainion_X37", modes), ("PiperION_A50", modes)]:
        spec = mp.MEMBRANES[mname]
        pH = 1.0 if mname == "Nafion117_H" else (13.0 if "OH-" in spec.name else 8.0)
        entry = {"membrane": mname, "phi_w": spec.phi_w, "c_fix_M": round(spec.c_fix_molL, 3)}
        for mode in mode_list:
            pr = mp.species_membrane_props(spec, "MeOH", c_ext_supp=1.0, pH_ext=pH, obstruction_mode=mode)
            entry[f"sigma_{mode}_mScm"] = round(pr["sigma_mScm"], 2)
            entry[f"ASR_{mode}_ohm_cm2"] = round(pr["ASR_ohm_cm2"], 3)
            if mname in ("Nafion117_H", "Nafion117_K") and mode == "mm_eff":
                entry["P_MeOH_yasuda_cm2s"] = float(f"{pr['P']*1e4:.3e}")
        lit_checks.append(entry)

    # 1c. Exact PMC9453797 Manning limit & Manning (1969 II) 0.866 check
    xi_test = 1.83  # CR-61 in PMC9453797
    gc, gs, gpm = mp.manning_gamma_pair(xi_test, 1e8)
    manning_limit_err = abs(gc * gs - 1.0 / (np.e * xi_test)) / (1.0 / (np.e * xi_test))
    A_crit = mp.manning_A(1.0, np.inf, M=100)
    f_crit = 1.0 - A_crit / 3.0

    # 1d. Exact Jensen convexity proof check for g(Pe) = Pe / (1 - exp(-Pe))
    # Analytical: g''(p) = e^{-p} [(p-2)e^p + (p+2)] / (1 - e^{-p})^3 = [(p-2) + (p+2)e^{-p}] / (1 - e^{-p})^3
    p_grid = np.concatenate([np.linspace(-30.0, -0.05, 300), np.linspace(0.05, 30.0, 300)])
    em = np.exp(-p_grid)
    gpp_exact = np.where(
        p_grid > 0,
        ((p_grid - 2.0) + (p_grid + 2.0) * em) / ((-np.expm1(-p_grid)) ** 3),
        ((p_grid - 2.0) * np.exp(p_grid) + (p_grid + 2.0)) * np.exp(-p_grid) / ((-np.expm1(-p_grid)) ** 3),
    )
    # Near 0: g''(0) = 1/6; safe check with log-stable formulation for p < 0:
    # g''(-q) = [(q+2)e^q - (q-2)] * e^{-2q}? Actually g(-p) = g(p) - p => g''(-p) = g''(p) EXACTLY!!
    p_pos = np.linspace(0.02, 40.0, 400)
    em_pos = np.exp(-p_pos)
    gpp_pos = em_pos * ((p_pos - 2.0) + (p_pos + 2.0) * em_pos) / ((-np.expm1(-p_pos)) ** 3)
    # Wait: check (p-2)e^p + (p+2) times e^{-p} = (p-2) + (p+2)e^{-p}! So g''(p) = [(p-2) + (p+2)e^{-p}] / (1-e^{-p})^3 * e^{-p}!
    min_gpp = float(min(1.0 / 6.0, float(np.min(gpp_pos))))
    # Also verify symmetry g(-p) = g(p) - p (implies g''(-p) == g''(p))
    g_sym_err = float(np.max(np.abs((at.g_peclet(-p_pos) - (at.g_peclet(p_pos) - p_pos)))))

    # 1e. Exact migration Peclet identity Pe_mig = -z * F * dV_ohm / (R T)
    pe_mig_checks = []
    for mname in ["Nafion117_K", "Selemion_AMVN", "PiperION_A50", "Sustainion_X37"]:
        spec = mp.MEMBRANES[mname]
        pH = 13.0 if "OH-" in spec.name else 8.0
        pr = mp.species_membrane_props(spec, "formate", c_ext_supp=1.0, pH_ext=pH, obstruction_mode="mm_eff")
        I = 1000.0  # 100 mA/cm^2
        dV_ohm = I * spec.L_wet / pr["sigma_Sm"]
        pe_mig_theory = mp.F_CONST * dV_ohm / (mp.R_CONST * mp.T_REF)
        # Note: pr["u_mig_per_I"] is f_A_m * u_mig_A_per_I; at pH >= 8, f_A_m ~ 1
        # Compare using pure anion D_A_m (f_A_m = 1)
        pr_pureA = mp.species_membrane_props(spec, "formate", c_ext_supp=1.0, pH_ext=11.0, obstruction_mode="mm_eff")
        pe_mig_num = pr_pureA["u_mig_per_I"] * I * spec.L_wet / pr_pureA["D_m"]
        pe_mig_checks.append({
            "membrane": mname, "dV_ohm_V": round(dV_ohm, 4),
            "Pe_mig_theory": round(pe_mig_theory, 4),
            "Pe_mig_model": round(pe_mig_num, 4),
            "rel_err": float(f"{abs(pe_mig_num - pe_mig_theory)/pe_mig_theory:.2e}"),
        })

    # 1f. Exact 1 h PMC12811668 benchmark (100 mA/cm^2, 50 um AEM / 50 um CEM / 50+50 um FB-BPM, ethanol!)
    # Compare 1 h cumulative crossover fraction for ethanol (Fe_EtOH = 0.42 for AEM, 0.67 for CEM, 0.82 for FB-BPM per PMC12811668)
    # Using a realistic accumulating/flowing catholyte cell matching 1 h COR test (c_cat ~ 0.5 M EtOH equivalent, h_tank = 2 mm)
    I_bench = 1000.0  # 100 mA/cm^2
    t_1h = 3600.0
    h_bench = 0.002  # 2 mm effective liquid gap/channel volume per area (2 mL / 10 cm^2)
    q_bench = 0.0    # batch 1 h accumulation (no exit liquid drain -> direct comparison to 1 h anolyte/(catholyte+anolyte)!)
    bench_1h = []
    for label, mname, fe_liq, meas_cross in [
        ("AEM (PiperION 50um)", "PiperION_A50", 0.42, "80-90%"),
        ("AEM (Sustainion 50um)", "Sustainion_X37", 0.42, "80-90%"),
        ("CEM (Nafion 212 51um)", "Nafion212_K", 0.67, "25%"),
    ]:
        spec = mp.MEMBRANES[mname]
        pH = 13.0 if "OH-" in spec.name else 8.0
        pr = mp.species_membrane_props(spec, "EtOH", c_ext_supp=1.0, pH_ext=pH, obstruction_mode="mm_eff")
        j_gen = fe_liq * I_bench / (12.0 * mp.F_CONST)  # EtOH 12 e-
        u_on = pr["u_eff_per_I"] * I_bench
        tg = np.linspace(0.0, t_1h, 721)
        sol = ps.solve_single_layer_with_tank(
            60, spec.L_wet, tg,
            lambda t, d=pr["D_m"]: d,
            lambda t, u=u_on: u,
            lambda t, k=pr["K"]: k,
            lambda t, j=j_gen: j,
            h_tank=h_bench, q_flush_fn=lambda t: q_bench,
        )
        cross_frac = sol["cum_loss"] / sol["cum_gen"]
        # Also acetate (8 e-) in same cell!
        pr_ac = mp.species_membrane_props(spec, "acetate", c_ext_supp=1.0, pH_ext=pH, obstruction_mode="mm_eff")
        j_gen_ac = fe_liq * I_bench / (8.0 * mp.F_CONST)
        sol_ac = ps.solve_single_layer_with_tank(
            60, spec.L_wet, tg,
            lambda t, d=pr_ac["D_m"]: d,
            lambda t, u=pr_ac["u_eff_per_I"]*I_bench: u,
            lambda t, k=pr_ac["K"]: k,
            lambda t, j=j_gen_ac: j,
            h_tank=h_bench, q_flush_fn=lambda t: q_bench,
        )
        cross_ac = sol_ac["cum_loss"] / sol_ac["cum_gen"]
        bench_1h.append({
            "system": label, "measured_crossover": meas_cross,
            "ASR_ohm_cm2": round(pr["ASR_ohm_cm2"], 3),
            "Pe_EtOH_100": round(pr["Pe_100mAcm2"], 3),
            "Pe_OAc_100": round(pr_ac["Pe_100mAcm2"], 3),
            "model_EtOH_1h_crossover_pct": round(100.0 * cross_frac, 2),
            "model_OAc_1h_crossover_pct": round(100.0 * cross_ac, 2),
            "mass_err_EtOH": float(f"{sol['mass_balance_rel_err']:.2e}"),
        })

    # FB-BPM 1 h benchmark (50 um PiperION AEL + 50 um Nafion 212 CEL, Model J1 converging EO)
    # Apples-to-apples cum_gen basis (h_tank = 2 mm, FE_liq = 0.82 per PMC12811668!) via implicit coupling
    # approximated by self-consistent tank step (explicit operator split with dt=1s vs exact fixed-c_cat check).
    sA = mp.MEMBRANES["PiperION_A50"]
    sC = mp.MEMBRANES["Nafion212_K"]
    pA_et = mp.species_membrane_props(sA, "EtOH", c_ext_supp=1.0, pH_ext=13.0, obstruction_mode="mm_eff")
    pC_et = mp.species_membrane_props(sC, "EtOH", c_ext_supp=1.0, pH_ext=8.0, obstruction_mode="mm_eff")
    pA_ac = mp.species_membrane_props(sA, "acetate", c_ext_supp=1.0, pH_ext=13.0, obstruction_mode="mm_eff")
    pC_ac = mp.species_membrane_props(sC, "acetate", c_ext_supp=1.0, pH_ext=8.0, obstruction_mode="mm_eff")
    tg_fb = np.linspace(0.0, t_1h, 721)
    from scipy.sparse import diags as sp_diags
    from scipy.sparse.linalg import splu as sp_splu

    def run_fb_with_tank(pA, pC, fe_liq, ne_e, delta_J_m):
        NA, NC = 30, 30
        dt = float(tg_fb[1] - tg_fb[0])
        j_gen = fe_liq * I_bench / (ne_e * mp.F_CONST)
        A_fb, bc_fb, ba_fb, fc_fb = ps._fb_bpm_operator(
            NA, NC, sA.L_wet, sC.L_wet, pA["D_m"], pC["D_m"], pA["K"], pC["K"],
            pA["u_eff_per_I"] * I_bench, pC["u_eff_per_I"] * I_bench, delta_J_m, 1.0, 0.0,
        )
        # Augment state [c_cat, C_A..., c_J, C_C...]
        n_fb = NA + 1 + NC
        M = np.zeros((n_fb + 1, n_fb + 1), dtype=float)
        M[1:, 1:] = A_fb.toarray()
        M[1:, 0] = bc_fb
        M[0, 0] = -(fc_fb["lAb"] * pA["K"]) / h_bench
        M[0, 1] = +(fc_fb["rAb"]) / h_bench
        lu = sp_splu(sp_diags([np.ones(n_fb + 1)], [0], format="csc") - dt * M)
        st = np.zeros(n_fb + 1)
        rhs_g = np.zeros(n_fb + 1)
        rhs_g[0] = dt * j_gen / h_bench
        cum_out = 0.0
        for _ in range(len(tg_fb) - 1):
            st = lu.solve(st + rhs_g)
            ja = fc_fb["lCb"] * st[-1]
            cum_out += dt * ja
        m_gen = j_gen * t_1h
        m_A = float(np.sum(st[1:1 + NA]) * (sA.L_wet / NA))
        m_J = float(st[1 + NA] * delta_J_m)
        m_C = float(np.sum(st[2 + NA:]) * (sC.L_wet / NC))
        m_tank = float(st[0] * h_bench)
        err = abs((m_tank + m_A + m_J + m_C + cum_out) - m_gen) / m_gen
        return {
            "loss_pct_of_gen": round(100.0 * cum_out / m_gen, 2),
            "trapped_mem_plus_J_pct_of_gen": round(100.0 * (m_A + m_J + m_C) / m_gen, 2),
            "trapped_J_pct_of_gen": round(100.0 * m_J / m_gen, 2),
            "catholyte_pct_of_gen": round(100.0 * m_tank / m_gen, 2),
            "mass_err": float(f"{err:.2e}"),
        }

    fb_et_t10 = run_fb_with_tank(pA_et, pC_et, 0.82, 12.0, 10e-6)
    fb_ac_t10 = run_fb_with_tank(pA_ac, pC_ac, 0.82, 8.0, 10e-6)
    fb_et_t50 = run_fb_with_tank(pA_et, pC_et, 0.82, 12.0, 50e-6)
    fb_ac_t50 = run_fb_with_tank(pA_ac, pC_ac, 0.82, 8.0, 50e-6)
    asr_fb = pA_et["ASR_ohm_cm2"] + pC_et["ASR_ohm_cm2"]
    bench_1h.append({
        "system": "FB-BPM (PiperION+Nafion212, J1 trap, tank=2mm)",
        "measured_crossover": "<10% (~20% trapped)",
        "ASR_ohm_cm2": round(asr_fb, 3),
        "measured_ASR_PMC12811668": 1.5,
        "Pe_A_EtOH_100": round(pA_et["Pe_100mAcm2"], 3),
        "Pe_C_EtOH_100": round(pC_et["Pe_100mAcm2"], 3),
        "EtOH_deltaJ10um": fb_et_t10,
        "OAc_deltaJ10um": fb_ac_t10,
        "EtOH_deltaJ50um": fb_et_t50,
        "OAc_deltaJ50um": fb_ac_t50,
    })

    # 1g. Check internal-pH vs external-pH equivalence for Donnan weak acid
    pKa_f = mp.PKA["HCOOH"]
    pH_ext_t = 5.0
    dpsi_t = 1.8
    # Ideal Donnan: K_A = phi * e^{-dpsi} (CEM), pH_m = pH_ext - dpsi/ln10
    phi_t = 0.25
    a_HA_ext = mp.acid_base_alpha_neutral(pH_ext_t, pKa_f)
    a_A_ext = 1.0 - a_HA_ext
    c_A_m_via_ext = a_A_ext * phi_t * np.exp(-dpsi_t)
    c_HA_m = a_HA_ext * phi_t
    pH_m_t = pH_ext_t - dpsi_t / np.log(10.0)
    ratio_int = (c_A_m_via_ext / c_HA_m)
    ratio_hh = 10.0 ** (pH_m_t - pKa_f)
    spec_equiv_err = abs(ratio_int - ratio_hh) / ratio_hh

    res = {
        "PMC8433790_conductivity_rows": cond_rows,
        "PMC8433790_MRE_noManning": {k: round(float(np.mean(v)), 4) for k, v in mre_by_mode.items()},
        "PMC8433790_MRE_Manning_f1": {k: round(float(np.mean(v)), 4) for k, v in mre_by_mode_man.items()},
        "PMC8433790_phi_w_checks": phi_checks,
        "commercial_lit_checks": lit_checks,
        "PMC9453797_manning_limit_rel_err": float(f"{manning_limit_err:.2e}"),
        "Manning1969_crit_1_minus_A_over_3": round(f_crit, 6),
        "Jensen_g_double_prime_min_exact": float(f"{min_gpp:.3e}"),
        "Jensen_g_symmetry_max_err": float(f"{g_sym_err:.2e}"),
        "Pe_mig_theorem_checks": pe_mig_checks,
        "PMC12811668_1h_benchmark": bench_1h,
        "weak_acid_internal_external_pH_equiv_err": float(f"{spec_equiv_err:.2e}"),
    }
    save_json("exp1_validation.json", res)
    return res


def exp2_diurnal_regimes() -> dict:
    """Dimensionless phase maps, Jensen penalty, dawn surge, waveforms, and tank-flush regimes."""
    # 2a. Exact Floquet PSS sweep over (Fo_cyc, Pe_avg, D) at FIXED daily charge I_avg
    N = 60
    L = 100e-6
    D_m = 1.0e-10
    K = 0.3
    tau_D = L**2 / D_m
    c_cat = 1000.0
    fo_list = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0]
    pe_avg_list = [-6.0, -3.0, -1.5, -0.5, 0.5, 1.5, 3.0, 6.0]
    duty_list = [0.25, 0.5, 0.75]

    floquet_map = []
    for D_duty in duty_list:
        for pe_avg in pe_avg_list:
            j_ss = at.steady_state_flux_single(K * D_m, L, pe_avg, c_cat)
            jensen_qs = at.jensen_ratio_diurnal_qs(pe_avg, D_duty)
            pe_on = pe_avg / D_duty
            u_on = pe_on * D_m / L
            row = {"duty": D_duty, "Pe_avg": pe_avg, "Pe_on": round(pe_on, 4), "Jensen_QS_limit": round(jensen_qs, 5), "ratios_vs_Fo": {}}
            for fo in fo_list:
                T_cyc = fo * tau_D
                pss = at.floquet_pss_square_wave(N, L, D_m, u_on, K, D_m, 0.0, K, D_duty * T_cyc, (1.0 - D_duty) * T_cyc, c_cat, c_cat)
                row["ratios_vs_Fo"][str(fo)] = {
                    "J_cyc_over_J_ss": round(pss["J_an_avg"] / j_ss, 5),
                    "dark_share": round(pss["dark_share_of_loss"], 5),
                }
            floquet_map.append(row)

    # 2b. Exact Reciprocal Theorem & stored-inventory nocturnal dump vs Pe
    pe_inv = np.linspace(-10.0, 10.0, 41)
    inv_rows = []
    for p in pe_inv:
        iv = at.steady_stored_inventory_and_night_loss(1.0, 1.0, float(p), 1.0)
        inv_rows.append({"Pe": float(p), **iv})

    # 2c. Concrete 24 h diurnal waveforms across membranes (MeOH & formate, c_cat = 1.0 M fixed reservoir)
    T_day = 86400.0
    duty = 0.5
    I_peak = 2000.0  # 200 mA/cm^2 peak (1-sun)
    I_avg = duty * I_peak  # 100 mA/cm^2 average
    c_res = 1000.0  # 1 M

    def wf_square(t):
        return I_peak if (t % T_day) < duty * T_day else 0.0

    def wf_halfsine(t):
        # Same daily charge as square(duty=0.5): int_0^{T/2} A sin(2*pi*t/T) dt = A * T / pi = I_avg * T -> A = pi * I_avg
        ph = (t % T_day) / T_day
        return (np.pi * I_avg * np.sin(2.0 * np.pi * ph)) if ph < 0.5 else 0.0

    # Pre-normalize cloud waveform to EXACTLY match I_avg * T_day!
    _t_norm = np.linspace(0.0, 0.5 * T_day, 8641)
    _raw_cloud = np.pi * I_avg * np.sin(2.0 * np.pi * _t_norm / T_day) * (0.6 + 0.4 * np.sign(np.sin(2.0 * np.pi * _t_norm / 1200.0)))
    _cloud_scale = (I_avg * T_day) / float(np.trapezoid(np.maximum(0.0, _raw_cloud), _t_norm))

    def wf_cloud(t):
        ph = (t % T_day) / T_day
        if ph >= 0.5:
            return 0.0
        base = np.pi * I_avg * np.sin(2.0 * np.pi * ph)
        cloud = 0.6 + 0.4 * np.sign(np.sin(2.0 * np.pi * (t % T_day) / 1200.0))
        return max(0.0, _cloud_scale * base * cloud)

    def wf_rev_night(t):
        # Nocturnal reverse current (-5% of peak, simulating H2/O2/redox discharge per fenrg.2024.1483914)
        return I_peak if (t % T_day) < duty * T_day else -0.05 * I_peak

    mem_comp = []
    # Representative profiles saved for plotting (24 h on final periodic cycle)
    sample_profiles = {}
    for mname in ["Nafion117_K", "Nafion212_K", "Nafion117_H", "Selemion_AMVN", "Sustainion_X37", "PiperION_A50", "PEGDA_A0"]:
        spec = mp.MEMBRANES[mname]
        pH = 2.0 if mname == "Nafion117_H" else (13.0 if "OH-" in spec.name else 8.0)
        for prod in ["MeOH", "EtOH", "formate", "acetate"]:
            pr = mp.species_membrane_props(spec, prod, c_ext_supp=1.0, pH_ext=pH, obstruction_mode="mm_eff")
            D_p, K_p, u_per_I = pr["D_m"], pr["K"], pr["u_eff_per_I"]
            ne = mp.NE_PROD[prod]
            pe_peak = u_per_I * I_peak * spec.L_wet / D_p
            pe_avg = u_per_I * I_avg * spec.L_wet / D_p
            fo_off = (0.5 * T_day) * D_p / (spec.L_wet**2)
            # Continuous at I_avg (equal daily charge!)
            j_cont_avg = at.steady_state_flux_single(pr["P"], spec.L_wet, pe_avg, c_res)
            # Continuous at I_peak (reference steady 1-sun)
            j_cont_peak = at.steady_state_flux_single(pr["P"], spec.L_wet, pe_peak, c_res)
            # Square diurnal exact Floquet PSS
            pss = at.floquet_pss_square_wave(
                60, spec.L_wet,
                D_p, u_per_I * I_peak, K_p,
                D_p, 0.0, K_p,
                0.5 * T_day, 0.5 * T_day,
                c_res, c_res,
            )
            # Compare against generation flux (FE = 0.60 illustrative reference)
            j_gen_avg = 0.60 * I_avg / (ne * mp.F_CONST)
            X_cont_avg = j_cont_avg / j_gen_avg
            X_cyc_sq = pss["J_an_avg"] / j_gen_avg
            X_cont_peak = j_cont_peak / (0.60 * I_peak / (ne * mp.F_CONST))

            # Time-domain dawn surge + waveform checks for MeOH & formate on key membranes
            wf_stats = {}
            if prod in ("MeOH", "formate") and mname in ("Nafion117_K", "Nafion212_K", "Sustainion_X37", "PiperION_A50", "Selemion_AMVN"):
                n_cyc = 3
                nt_c = 720
                tg = np.linspace(0.0, n_cyc * T_day, n_cyc * nt_c + 1)
                for wname, wfn in [("square", wf_square), ("halfsine", wf_halfsine), ("cloud", wf_cloud), ("rev_night", wf_rev_night)]:
                    sol = ps.solve_single_layer(
                        50, spec.L_wet, tg,
                        lambda t, d=D_p: d,
                        lambda t, u=u_per_I, f=wfn: u * f(t),
                        lambda t, k=K_p: k,
                        lambda t: c_res,
                        scheme="trbdf2",
                    )
                    j_last = sol["J_an"][-nt_c - 1:]
                    t_last = tg[-nt_c - 1:] - tg[-nt_c - 1]
                    q_last = float(np.trapezoid(j_last, t_last))
                    j_avg_wf = q_last / T_day
                    wf_stats[wname] = {
                        "J_avg_ratio_vs_cont_avg": round(j_avg_wf / max(j_cont_avg, 1e-30), 4),
                        "J_peak_over_J_avg": round(float(np.max(j_last)) / max(j_avg_wf, 1e-30), 3),
                        "mass_err": float(f"{sol['mass_balance_rel_err']:.2e}"),
                    }
                    if wname in ("square", "halfsine", "rev_night") and mname in ("Nafion117_K", "Sustainion_X37", "Selemion_AMVN"):
                        # Downsample to 145 points (every 10 min) for compact JSON plotting
                        step = nt_c // 144
                        sample_profiles[f"{mname}__{prod}__{wname}"] = {
                            "t_hr": [round(float(x / 3600.0), 3) for x in t_last[::step]],
                            "J_an_norm_diff": [round(float(y / (pr["P"] * c_res / spec.L_wet)), 4) for y in j_last[::step]],
                            "I_mAcm2": [round(float(wfn(x) / 10.0), 2) for x in t_last[::step]],
                        }

            mem_comp.append({
                "membrane": mname, "product": prod, "pH_ext": pH,
                "sigma_mScm": round(pr["sigma_mScm"], 2),
                "dV_ohm_peak_V": round(pr["dV_ohm_200mAcm2_V"], 3),
                "dV_ohm_avg_V": round(pr["dV_ohm_100mAcm2_V"], 3),
                "Pe_peak": round(pe_peak, 3),
                "Pe_avg": round(pe_avg, 3),
                "Fo_off_12h": round(fo_off, 2),
                "tau_D_min": round(pr["tau_D_min"], 2),
                "K": round(K_p, 4),
                "P_m2s": float(f"{pr['P']:.3e}"),
                "J_ss_avg_mol_m2s": float(f"{j_cont_avg:.3e}"),
                "J_cyc_sq_avg_mol_m2s": float(f"{pss['J_an_avg']:.3e}"),
                "J_cyc_over_J_cont_avg": round(pss["J_an_avg"] / max(j_cont_avg, 1e-30), 4),
                "J_cyc_over_J_cont_peak": round(pss["J_an_avg"] / max(j_cont_peak, 1e-30), 4),
                "dark_share_of_loss": round(pss["dark_share_of_loss"], 4),
                "X_loss_cont_peak_FE60": round(X_cont_peak, 4),
                "X_loss_cont_avg_FE60": round(X_cont_avg, 4),
                "X_loss_cyc_sq_FE60": round(X_cyc_sq, 4),
                "waveforms": wf_stats,
            })

    # 2d. Regime II: Finite catholyte tank wipeout & dusk-flush protocol!
    tank_rows = []
    for mname, prod, pH in [
        ("Nafion117_K", "MeOH", 8.0),
        ("Nafion212_K", "MeOH", 8.0),
        ("Sustainion_X37", "EtOH", 13.0),
        ("PiperION_A50", "formate", 13.0),
        ("Nafion117_K", "formate", 8.0),
    ]:
        spec = mp.MEMBRANES[mname]
        pr = mp.species_membrane_props(spec, prod, c_ext_supp=1.0, pH_ext=pH, obstruction_mode="mm_eff")
        j_gen_on = 0.60 * I_peak / (mp.NE_PROD[prod] * mp.F_CONST)
        h_tank = 0.005  # 5 mm catholyte thickness (5 mL / 10 cm^2)
        fo_tank = (pr["P"] * 0.5 * T_day) / (spec.L_wet * h_tank)
        t_end = 5.0 * T_day
        tg = np.linspace(0.0, t_end, 5 * 288 + 1)
        for protocol in ["static_batch", "cont_flush", "dusk_flush"]:
            if protocol == "static_batch":
                qfn = lambda t: 0.0
            elif protocol == "cont_flush":
                qfn = lambda t: 1.0e-6  # ~1 mL/h per cm^2? Wait: 1e-6 m/s * 1e-4 m^2 = 1e-10 m^3/s = 0.36 mL/h/cm^2
            else:
                # Rapid 30-min harvest flush right at dusk (11.5-12.0 h), off otherwise!
                def qfn(t):
                    hr = (t % T_day) / 3600.0
                    return 2.0e-5 if 11.5 <= hr < 12.0 else 0.0
            sol = ps.solve_single_layer_with_tank(
                40, spec.L_wet, tg,
                lambda t, d=pr["D_m"]: d,
                lambda t, u=pr["u_eff_per_I"]*I_peak: u if (t % T_day) < 0.5 * T_day else 0.0,
                lambda t, k=pr["K"]: k,
                lambda t, j=j_gen_on: j if (t % T_day) < 0.5 * T_day else 0.0,
                h_tank=h_tank, q_flush_fn=qfn,
            )
            # Final cycle stats
            sl = slice(-289, None)
            gen_c = float(np.trapezoid(sol["J_gen"][sl], tg[sl]))
            loss_c = float(np.trapezoid(sol["J_an"][sl], tg[sl]))
            rec_c = float(np.trapezoid(sol["J_rec"][sl], tg[sl]))
            tank_rows.append({
                "membrane": mname, "product": prod, "protocol": protocol,
                "Fo_tank_12h": round(fo_tank, 4),
                "cum_loss_over_gen_5d": round(sol["cum_loss"] / sol["cum_gen"], 4),
                "cyc5_loss_over_gen": round(loss_c / max(gen_c, 1e-30), 4),
                "cyc5_rec_over_gen": round(rec_c / max(gen_c, 1e-30), 4),
                "c_cat_max_M": round(float(np.max(sol["c_cat"][sl]) / 1000.0), 3),
                "c_cat_dawn_M": round(float(sol["c_cat"][-289] / 1000.0), 3),
                "mass_err": float(f"{sol['mass_balance_rel_err']:.2e}"),
            })

    # 2e. Dawn-surge peak vs Fo_cyc for CEM (opposing Pe_on = -5) and AEM (forward Pe_on = +5)
    dawn_rows = []
    for fo in [0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0]:
        for pe_on in [-5.0, -2.0, +2.0, +5.0]:
            Tc = fo * tau_D
            pss = at.floquet_pss_square_wave(60, L, D_m, pe_on * D_m / L, K, D_m, 0.0, K, 0.5 * Tc, 0.5 * Tc, c_cat, c_cat)
            tg = np.linspace(0.0, Tc, 401)
            sol = ps.solve_single_layer(
                60, L, tg, lambda t: D_m,
                lambda t, u=pe_on*D_m/L, tt=Tc: u if t < 0.5 * tt else 0.0,
                lambda t: K, lambda t: c_cat, C0=pss["C_dawn"], scheme="trbdf2",
            )
            j_an = sol["J_an"]
            j_diff = K * D_m * c_cat / L
            dawn_rows.append({
                "Fo_cyc": fo, "Pe_on": pe_on,
                "J_max_over_J_diff": round(float(np.max(j_an) / j_diff), 4),
                "J_min_over_J_diff": round(float(np.min(j_an) / j_diff), 4),
                "J_avg_over_J_diff": round(float(pss["J_an_avg"] / j_diff), 4),
                "peak_to_avg": round(float(np.max(j_an) / max(pss["J_an_avg"], 1e-30)), 3),
                "dark_share": round(pss["dark_share_of_loss"], 4),
            })

    # 2f. Fixed peak 1-sun I_peak = 200 mA/cm^2 duty-cycle sweep (seasonal latitude effect!)
    fixed_peak_duty = []
    for mname, prod, pH in [("Nafion117_K", "MeOH", 8.0), ("Nafion212_K", "MeOH", 8.0), ("Nafion117_K", "formate", 8.0), ("PiperION_A50", "formate", 13.0)]:
        spec = mp.MEMBRANES[mname]
        pr = mp.species_membrane_props(spec, prod, c_ext_supp=1.0, pH_ext=pH, obstruction_mode="mm_eff")
        ne = mp.NE_PROD[prod]
        j_gen_on = 0.60 * I_peak / (ne * mp.F_CONST)
        row = {"membrane": mname, "product": prod, "by_duty": {}}
        for D_val in [0.15, 0.25, 0.35, 0.50, 0.65, 0.80, 1.0]:
            if D_val == 1.0:
                pe_pk = pr["u_eff_per_I"] * I_peak * spec.L_wet / pr["D_m"]
                j_avg = at.steady_state_flux_single(pr["P"], spec.L_wet, pe_pk, c_res)
                dk = 0.0
            else:
                pss_d = at.floquet_pss_square_wave(
                    50, spec.L_wet, pr["D_m"], pr["u_eff_per_I"] * I_peak, pr["K"],
                    pr["D_m"], 0.0, pr["K"], D_val * T_day, (1.0 - D_val) * T_day, c_res, c_res,
                )
                j_avg = pss_d["J_an_avg"]
                dk = pss_d["dark_share_of_loss"]
            row["by_duty"][str(D_val)] = {"X_loss_FE60": round(j_avg / (D_val * j_gen_on), 4), "dark_share": round(dk, 4)}
        fixed_peak_duty.append(row)

    res = {
        "floquet_jensen_map": floquet_map,
        "stored_inventory_reciprocal": inv_rows,
        "diurnal_24h_matrix": mem_comp,
        "sample_24h_waveforms": sample_profiles,
        "regime_II_tank_protocols": tank_rows,
        "dawn_surge_sweep": dawn_rows,
        "fixed_peak_duty_sweep": fixed_peak_duty,
    }
    save_json("exp2_diurnal_regimes.json", res)
    return res


def exp3_speciation_and_cotransport() -> dict:
    """Acid-base speciation gate (pH vs pKa) + dynamic swelling/dielectric alcohol coupling."""
    # 3a. Steady & diurnal pH-swing speciation gate for formate (pKa 3.75) and acetate (pKa 4.76)
    pH_vals = np.linspace(1.0, 12.0, 45)
    I_on = 2000.0
    spec_sweep = []
    for mname in ["Nafion117_K", "Nafion117_H", "PiperION_A50", "PEGDA_A0"]:
        spec = mp.MEMBRANES[mname]
        for prod in ["formate", "acetate"]:
            rows = []
            for pH in pH_vals:
                pr = mp.species_membrane_props(spec, prod, c_ext_supp=1.0, pH_ext=float(pH), obstruction_mode="mm_eff")
                pe_on = pr["u_eff_per_I"] * I_on * spec.L_wet / pr["D_m"]
                j_ss = at.steady_state_flux_single(pr["P"], spec.L_wet, pe_on, 1000.0)
                pss = at.floquet_pss_square_wave(
                    50, spec.L_wet, pr["D_m"], pr["u_eff_per_I"] * I_on, pr["K"],
                    pr["D_m"], 0.0, pr["K"], 43200.0, 43200.0, 1000.0, 1000.0,
                )
                rows.append({
                    "pH": round(float(pH), 3),
                    "alpha_HA": round(pr["alpha_HA_ext"], 5),
                    "f_HA_m": round(pr["f_HA_m"], 5),
                    "K": round(pr["K"], 5),
                    "P_m2s": float(f"{pr['P']:.3e}"),
                    "Pe_on": round(pe_on, 3),
                    "J_ss_mol_m2s": float(f"{j_ss:.3e}"),
                    "J_cyc_mol_m2s": float(f"{pss['J_an_avg']:.3e}"),
                })
            spec_sweep.append({"membrane": mname, "product": prod, "curve": rows})

    # 3b. Diurnal pH-swing simulation: daytime cathode alkaline (pH_day = 9.0) vs nighttime relaxation to pH_night
    ph_swing_rows = []
    T_day = 86400.0
    for mname in ["Nafion117_K", "Nafion212_K", "PiperION_A50"]:
        spec = mp.MEMBRANES[mname]
        for prod in ["formate", "acetate"]:
            pr_day = mp.species_membrane_props(spec, prod, c_ext_supp=1.0, pH_ext=9.0, obstruction_mode="mm_eff")
            for pH_night in [9.0, 6.8, 4.5, 3.0, 2.0]:
                pr_night = mp.species_membrane_props(spec, prod, c_ext_supp=1.0, pH_ext=pH_night, obstruction_mode="mm_eff")
                # Exact time-domain PDE (note K switches at dusk/dawn -> use external-equivalent u=C/K or pass K(t)!)
                # IMPORTANT: Check exact boundary jumps when K changes! Using constant K_day=K_night
                # ignores expulsion; here let's solve with continuous external-equivalent c_ext=1 M via Floquet PSS
                # where C_dawn_new = (K_on/K_off)*C_night_end? Better: keep c_tot constant with explicit K(t) jump
                # preserving mass C(t+) = C(t-)! Floquet already uses C(t+) = C(t-) (mass-conserving)!
                pss = at.floquet_pss_square_wave(
                    50, spec.L_wet,
                    pr_day["D_m"], pr_day["u_eff_per_I"] * I_on, pr_day["K"],
                    pr_night["D_m"], 0.0, pr_night["K"],
                    43200.0, 43200.0, 1000.0, 1000.0,
                )
                # Compare to fixed pH=9.0 reference
                pss_ref = at.floquet_pss_square_wave(
                    50, spec.L_wet,
                    pr_day["D_m"], pr_day["u_eff_per_I"] * I_on, pr_day["K"],
                    pr_day["D_m"], 0.0, pr_day["K"],
                    43200.0, 43200.0, 1000.0, 1000.0,
                )
                ph_swing_rows.append({
                    "membrane": mname, "product": prod, "pH_day": 9.0, "pH_night": pH_night,
                    "P_night_over_P_day": round(pr_night["P"] / max(pr_day["P"], 1e-30), 3),
                    "J_cyc_mol_m2s": float(f"{pss['J_an_avg']:.3e}"),
                    "ratio_vs_buffered_pH9": round(pss["J_an_avg"] / max(pss_ref["J_an_avg"], 1e-30), 3),
                    "dark_share": round(pss["dark_share_of_loss"], 4),
                    "mass_err": float(f"{pss['mass_closure_err']:.2e}"),
                })

    # 3c. Alcohol-induced dielectric screening (eps_r drops -> Manning xi rises!) & swelling/deswelling
    # Qualitative mechanism matching PMC8433790 (alcohol enhances co-ion transport in CEM, suppresses counter-ion
    # carboxylate transport in AEM!) and PMC9862150 (swelling in 1 M alcohol, deswelling in 1 M carboxylate salt!)
    cotrans_rows = []
    for mname, prod_a in [("Nafion117_K", "formate"), ("Nafion117_K", "acetate"), ("Selemion_AMVN", "formate"), ("PiperION_A50", "formate")]:
        spec = mp.MEMBRANES[mname]
        pH = 11.0 if spec.charge_sign == +1 else 8.0
        pr_base = mp.species_membrane_props(spec, prod_a, c_ext_supp=1.0, pH_ext=pH, eps_r_pore=mp.EPS_WATER, phi_w_override=spec.phi_w, obstruction_mode="mm_eff")
        # 2 M MeOH in pore water (phi_alc ~ 0.08 -> linear mix eps_r ~ 74.7; 5 M MeOH ~ 0.20 -> eps_r ~ 69.2)
        for c_meoh_M, dphi_alc in [(0.0, 0.0), (1.0, +0.02), (2.0, +0.04), (5.0, +0.08)]:
            v_frac_alc = min(0.45, c_meoh_M * 40.7e-3)  # V_m(MeOH) = 40.7 cm^3/mol
            eps_mix = mp.EPS_WATER * (1.0 - v_frac_alc) + mp.EPS_MEOH * v_frac_alc
            pr_dielec_only = mp.species_membrane_props(spec, prod_a, c_ext_supp=1.0, pH_ext=pH, eps_r_pore=eps_mix, phi_w_override=spec.phi_w, obstruction_mode="mm_eff")
            pr_both = mp.species_membrane_props(spec, prod_a, c_ext_supp=1.0, pH_ext=pH, eps_r_pore=eps_mix, phi_w_override=spec.phi_w + dphi_alc, obstruction_mode="mm_eff")
            cotrans_rows.append({
                "membrane": mname, "arch": spec.arch, "product": prod_a,
                "c_MeOH_M": c_meoh_M, "eps_r_pore": round(eps_mix, 2),
                "xi_eff": round(pr_dielec_only["xi"], 3),
                "phi_w_swollen": round(spec.phi_w + dphi_alc, 3),
                "P_ratio_dielec_only": round(pr_dielec_only["P"] / pr_base["P"], 4),
                "D_ratio_dielec_only": round(pr_dielec_only["D_m"] / pr_base["D_m"], 4),
                "K_ratio_dielec_only": round(pr_dielec_only["K"] / pr_base["K"], 4),
                "P_ratio_dielec_plus_swell": round(pr_both["P"] / pr_base["P"], 4),
                "sigma_ratio_dielec_plus_swell": round(pr_both["sigma_mScm"] / pr_base["sigma_mScm"], 4),
            })

    # Dynamic salt osmotic deswelling test (PMC9862150 Sec 3.3: -5% delta_phi_w during daytime salt accumulation)
    osmo_rows = []
    for mname in ["PEGDA_A0", "Nafion117_K", "Sustainion_X37"]:
        spec = mp.MEMBRANES[mname]
        pH = 13.0 if "OH-" in spec.name else 8.0
        pr_ref = mp.species_membrane_props(spec, "formate", c_ext_supp=1.0, pH_ext=pH, obstruction_mode="mm_eff")
        pr_deswell = mp.species_membrane_props(spec, "formate", c_ext_supp=1.0, pH_ext=pH, phi_w_override=spec.phi_w - 0.04, obstruction_mode="mm_eff")
        pr_swell = mp.species_membrane_props(spec, "formate", c_ext_supp=1.0, pH_ext=pH, phi_w_override=spec.phi_w + 0.04, obstruction_mode="mm_eff")
        osmo_rows.append({
            "membrane": mname, "phi_w_base": spec.phi_w,
            "P_deswell_m0p04_ratio": round(pr_deswell["P"] / pr_ref["P"], 4),
            "sigma_deswell_m0p04_ratio": round(pr_deswell["sigma_mScm"] / pr_ref["sigma_mScm"], 4),
            "P_swell_p0p04_ratio": round(pr_swell["P"] / pr_ref["P"], 4),
            "sigma_swell_p0p04_ratio": round(pr_swell["sigma_mScm"] / pr_ref["sigma_mScm"], 4),
        })

    res = {
        "pH_speciation_sweep": spec_sweep,
        "diurnal_pH_swing": ph_swing_rows,
        "alcohol_dielectric_swelling_cotransport": cotrans_rows,
        "osmotic_swelling_deswelling_sensitivity": osmo_rows,
    }
    save_json("exp3_speciation_cotransport.json", res)
    return res


def exp4_fb_bpm_cycling() -> dict:
    """FB-BPM diurnal cycling: Model J1 (interfacial trap discharge) & Model J2 (hydraulic balance)."""
    sA = mp.MEMBRANES["PiperION_A50"]
    sC_base = mp.MEMBRANES["Nafion212_K"]
    I_peak = 2000.0  # 200 mA/cm^2
    T_day = 86400.0
    c_cat = 1000.0
    delta_J = 10e-6  # 10 um hydrated junction micro-layer

    # 4a. Asymmetric thickness sweep (fixed total L = 100 um: LA + LC = 100 um, Model J1)
    asym_rows = []
    for prod in ["MeOH", "EtOH", "formate", "acetate"]:
        pA = mp.species_membrane_props(sA, prod, c_ext_supp=1.0, pH_ext=13.0, obstruction_mode="mm_eff")
        pC = mp.species_membrane_props(sC_base, prod, c_ext_supp=1.0, pH_ext=8.0, obstruction_mode="mm_eff")
        ne = mp.NE_PROD[prod]
        j_gen_avg = 0.60 * (0.5 * I_peak) / (ne * mp.F_CONST)
        for LA_um in [20.0, 35.0, 50.0, 65.0, 80.0]:
            LA = LA_um * 1e-6
            LC = (100.0 - LA_um) * 1e-6
            uA_on = pA["u_eff_per_I"] * I_peak
            uC_on = pC["u_eff_per_I"] * I_peak
            # Steady-state (continuous at I_avg = 0.5*I_peak)
            ss = at.fb_bpm_steady_flux_no_trap(LA, LC, pA["D_m"], pC["D_m"], pA["K"], pC["K"], 0.5*uA_on, 0.5*uC_on, c_cat)
            wJ_exact = at.fb_bpm_trap_discharge_exact(pA["P"], LA, pC["P"], LC)
            asr = (LA / pA["sigma_Sm"] + LC / pC["sigma_Sm"]) * 1e4
            # 3 diurnal cycles (24 h each), backward Euler
            n_cyc = 3
            nt_c = 288
            tg = np.linspace(0.0, n_cyc * T_day, n_cyc * nt_c + 1)
            sol = ps.solve_fb_bpm(
                25, 25, LA, LC, tg,
                lambda t, da=pA["D_m"], dc=pC["D_m"], ka=pA["K"], kc=pC["K"], ua=uA_on, uc=uC_on:
                    (da, dc, ka, kc, ua, uc, 0.0) if (t % T_day) < 0.5 * T_day else (da, dc, ka, kc, 0.0, 0.0, 0.0),
                lambda t: c_cat, delta_J=delta_J, K_J=1.0,
            )
            sl = slice(-nt_c - 1, None)
            t_last = tg[sl] - tg[-nt_c - 1]
            j_an_last = sol["J_an"][sl]
            j_an_day = float(np.trapezoid(j_an_last[:nt_c//2+1], t_last[:nt_c//2+1]))
            j_an_night = float(np.trapezoid(j_an_last[nt_c//2:], t_last[nt_c//2:]))
            j_an_tot = j_an_day + j_an_night
            j_avg_cyc = j_an_tot / T_day
            # Check exact Reciprocal Theorem on nocturnal decay of sunset state!
            st_dusk = sol["state_final"]
            # Actually pull dusk state from a dedicated 0.5*T_day run starting from dawn state
            asym_rows.append({
                "product": prod, "LA_um": LA_um, "LC_um": 100.0 - LA_um,
                "ASR_ohm_cm2": round(asr, 3), "dV_ohm_peak_V": round(asr * 0.2, 3),
                "w_J_exact_anode_escape": round(wJ_exact, 4),
                "PeA_on": round(uA_on * LA / pA["D_m"], 3),
                "PeC_on": round(uC_on * LC / pC["D_m"], 3),
                "J_ss_avg_mol_m2s": float(f"{ss['J_ss']:.3e}"),
                "J_cyc_avg_mol_m2s": float(f"{j_avg_cyc:.3e}"),
                "J_cyc_over_J_ss_avg": round(j_avg_cyc / max(ss["J_ss"], 1e-30), 4),
                "dark_share_of_loss": round(j_an_night / max(j_an_tot, 1e-30), 4),
                "M_J_dusk_max_mmol_m2": round(float(np.max(sol["M_J"][sl]) * 1e3), 3),
                "X_loss_cyc_FE60": round(j_avg_cyc / j_gen_avg, 4),
                "mass_err": float(f"{sol['mass_balance_rel_err']:.2e}"),
            })

    # 4b. Model J2: Sealed-edge hydraulic balance & delamination blistering pressure Delta_P_J
    # Sweep permeability ratio k_h_A / k_h_C and thickness ratio L_A / L_C (fixed L_A + L_C = 100 um)
    j2_rows = []
    v_EO_A = abs(mp.species_membrane_props(sA, "EtOH", c_ext_supp=1.0, pH_ext=13.0, obstruction_mode="mm_eff")["u_EO_per_I"]) * I_peak * sA.phi_w
    v_EO_C = -abs(mp.species_membrane_props(sC_base, "EtOH", c_ext_supp=1.0, pH_ext=8.0, obstruction_mode="mm_eff")["u_EO_per_I"]) * I_peak * sC_base.phi_w
    # Reference baseline (symmetric k_h = 1, L_A = L_C = 50 um)
    ref_j2 = at.fb_bpm_sealed_hydraulic_balance(50e-6, 50e-6, 1.0, 1.0, v_EO_A, v_EO_C)
    for k_ratio in [0.25, 0.5, 1.0, 2.0, 4.0]:  # k_h_A / k_h_C
        for LA_um in [20.0, 35.0, 50.0, 65.0, 80.0]:
            LA = LA_um * 1e-6
            LC = (100.0 - LA_um) * 1e-6
            hb = at.fb_bpm_sealed_hydraulic_balance(LA, LC, k_ratio, 1.0, v_EO_A, v_EO_C)
            # Recompute EtOH crossover using net hydraulic velocity v_net!
            pA = mp.species_membrane_props(sA, "EtOH", c_ext_supp=1.0, pH_ext=13.0, obstruction_mode="mm_eff")
            pC = mp.species_membrane_props(sC_base, "EtOH", c_ext_supp=1.0, pH_ext=8.0, obstruction_mode="mm_eff")
            ss_j2 = at.fb_bpm_steady_flux_no_trap(LA, LC, pA["D_m"], pC["D_m"], pA["K"], pC["K"], hb["v_net"]/sA.phi_w, hb["v_net"]/sC_base.phi_w, c_cat)
            ss_diff = at.fb_bpm_steady_flux_no_trap(LA, LC, pA["D_m"], pC["D_m"], pA["K"], pC["K"], 0.0, 0.0, c_cat)
            j2_rows.append({
                "khA_over_khC": k_ratio, "LA_um": LA_um, "LC_um": 100.0 - LA_um,
                "v_net_um_s": round(hb["v_net"] * 1e6, 4),
                "v_net_dir": "to_cathode" if hb["v_net"] < 0 else "to_anode",
                "Delta_P_J_over_sym": round(hb["Delta_P_J"] / ref_j2["Delta_P_J"], 4),
                "J_EtOH_J2_over_pure_diff": round(ss_j2["J_ss"] / ss_diff["J_ss"], 4),
            })

    # 4c. Periodic short anti-blister pause on asymmetric FB-BPM (LA=35 um, LC=65 um, denser CEL)
    # Test whether brief pauses relieve trapped M_J & recover to cathode vs continuous operation
    pause_rows = []
    pA_et = mp.species_membrane_props(sA, "EtOH", c_ext_supp=1.0, pH_ext=13.0, obstruction_mode="mm_eff")
    pC_et = mp.species_membrane_props(sC_base, "EtOH", c_ext_supp=1.0, pH_ext=8.0, obstruction_mode="mm_eff")
    LA, LC = 35e-6, 65e-6
    for t_pause_s in [0.0, 30.0, 120.0, 300.0, 600.0]:
        T_p = 3600.0
        t_on_p = T_p - t_pause_s
        n_c = 5
        nt_c = 240
        tg = np.linspace(0.0, n_c * T_p, n_c * nt_c + 1)
        I_p = (T_p / t_on_p) * 1000.0  # fixed average 100 mA/cm^2!
        sol = ps.solve_fb_bpm(
            25, 25, LA, LC, tg,
            lambda t, da=pA_et["D_m"], dc=pC_et["D_m"], ka=pA_et["K"], kc=pC_et["K"], ua=pA_et["u_eff_per_I"]*I_p, uc=pC_et["u_eff_per_I"]*I_p:
                (da, dc, ka, kc, ua, uc, 0.0) if (t % T_p) < t_on_p else (da, dc, ka, kc, 0.0, 0.0, 0.0),
            lambda t: c_cat, delta_J=20e-6, K_J=1.0,
        )
        sl = slice(-nt_c - 1, None)
        j_avg = float(np.trapezoid(sol["J_an"][sl], tg[sl]) / T_p)
        pause_rows.append({
            "t_pause_s_per_hr": t_pause_s,
            "I_on_mAcm2": round(I_p / 10.0, 2),
            "M_J_peak_mmol_m2": round(float(np.max(sol["M_J"][sl]) * 1e3), 3),
            "M_J_min_mmol_m2": round(float(np.min(sol["M_J"][sl]) * 1e3), 3),
            "J_an_avg_mol_m2s": float(f"{j_avg:.3e}"),
            "mass_err": float(f"{sol['mass_balance_rel_err']:.2e}"),
        })

    # Normalize pause rows vs t_pause=0
    j0 = pause_rows[0]["J_an_avg_mol_m2s"]
    m0 = pause_rows[0]["M_J_peak_mmol_m2"]
    for r in pause_rows:
        r["J_over_cont"] = round(r["J_an_avg_mol_m2s"] / j0, 4)
        r["MJ_peak_over_cont"] = round(r["M_J_peak_mmol_m2"] / m0, 4)

    res = {
        "fb_bpm_J1_asymmetry": asym_rows,
        "fb_bpm_J2_hydraulic_balance": j2_rows,
        "fb_bpm_antiblister_pauses": pause_rows,
    }
    save_json("exp4_fb_bpm_cycling.json", res)
    return res


def exp5_pareto_and_aging() -> dict:
    """Polymer-structure Pareto frontier (dV_ohm vs diurnal retention R_cyc) & aging envelope."""
    I_peak = 2000.0  # 200 mA/cm^2
    duty = 0.5
    c_cat = 1000.0   # 1 M
    fe_ref = 0.60
    T_day = 86400.0

    phi_grid = np.linspace(0.14, 0.56, 12)
    iec_grid = np.array([0.2, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
    L_um_grid = np.array([25.0, 50.0, 100.0, 180.0])

    # 5a. Compute master selectivity S = sigma/P and Pareto frontier for CEM & AEM across (MeOH, formate)
    # Also compute exact required minimum S_req for dV_ohm <= 0.10 V and R_cyc >= 0.90 (i.e. X_loss <= 0.10)!
    S_req = {}
    for prod in ["MeOH", "EtOH", "formate", "acetate"]:
        ne = mp.NE_PROD[prod]
        # Pure-diffusion baseline (g=1) + night (1-D)/D = 1.0 -> factor = 2.0!
        s_val = (ne * mp.F_CONST * c_cat) / (fe_ref * 0.10 * 0.10) * (1.0 + (1.0 - duty) / duty)
        S_req[prod] = float(f"{s_val:.3e}")

    pareto_cloud = []
    best_designs = {}
    for arch, charge, carrier, co_ion, n_d, pH in [
        ("CEM_K", -1, "K+", "HCO3-", -3.0, 8.0),
        ("CEM_H", -1, "H+", "HCO3-", -2.0, 2.0),
        ("AEM_OH", +1, "OH-", "K+", +2.5, 13.0),
        ("AEM_HCO3", +1, "HCO3-", "K+", +5.0, 8.0),
    ]:
        for prod in ["MeOH", "EtOH", "formate", "acetate"]:
            pts = []
            for phi in phi_grid:
                for iec in iec_grid:
                    # Physical Manning xi scales mildly with IEC (approximate polymer backbone spacing)
                    xi = 0.5 + 0.65 * iec
                    spec = mp.MembraneSpec(
                        name=f"{arch}_phi{phi:.2f}_iec{iec:.1f}",
                        arch=arch.split("_")[0], charge_sign=charge,
                        L_dry=50e-6, L_wet=50e-6, IEC=float(iec),
                        omega_w_pct=100.0 * phi / (1.0 - phi), rho_p=1.20,
                        phi_w=float(phi), xi=float(xi), B_yasuda_alc=0.55,
                        n_d_water=n_d, carrier_ion=carrier, co_ion_carrier=co_ion,
                    )
                    pr = mp.species_membrane_props(spec, prod, c_ext_supp=1.0, pH_ext=pH, obstruction_mode="mm_eff")
                    ne = mp.NE_PROD[prod]
                    j_gen_avg = fe_ref * (duty * I_peak) / (ne * mp.F_CONST)
                    for L_um in L_um_grid:
                        L_m = L_um * 1e-6
                        dV_peak = I_peak * L_m / pr["sigma_Sm"]
                        pe_peak = pr["u_eff_per_I"] * I_peak * L_m / pr["D_m"]
                        pss = at.floquet_pss_square_wave(
                            30, L_m, pr["D_m"], pr["u_eff_per_I"] * I_peak, pr["K"],
                            pr["D_m"], 0.0, pr["K"], 0.5 * T_day, 0.5 * T_day, c_cat, c_cat,
                        )
                        X_loss = pss["J_an_avg"] / j_gen_avg
                        R_cyc = 1.0 - X_loss
                        pts.append({
                            "phi_w": round(float(phi), 3), "IEC": float(iec), "L_um": float(L_um),
                            "sigma_mScm": round(pr["sigma_mScm"], 2),
                            "S_Ss_m3": float(f"{pr['selectivity_S']:.3e}"),
                            "dV_ohm_peak_V": round(dV_peak, 4),
                            "R_cyc": round(R_cyc, 4),
                            "Pe_peak": round(pe_peak, 3),
                        })
            # Extract Pareto non-dominated frontier: minimize dV_ohm_peak_V, maximize R_cyc
            pts_sorted = sorted(pts, key=lambda d: (d["dV_ohm_peak_V"], -d["R_cyc"]))
            frontier = []
            max_r = -1e9
            for pt in pts_sorted:
                if pt["dV_ohm_peak_V"] <= 1.0 and pt["R_cyc"] > max_r:
                    frontier.append(pt)
                    max_r = pt["R_cyc"]
            # Best feasible point with dV <= 0.10 V (and separately dV <= 0.20 V)
            feas_010 = [pt for pt in pts if pt["dV_ohm_peak_V"] <= 0.10]
            feas_020 = [pt for pt in pts if pt["dV_ohm_peak_V"] <= 0.20]
            best_010 = max(feas_010, key=lambda d: d["R_cyc"]) if feas_010 else None
            best_020 = max(feas_020, key=lambda d: d["R_cyc"]) if feas_020 else None
            key = f"{arch}__{prod}"
            best_designs[key] = {"best_dV_le_0p10V": best_010, "best_dV_le_0p20V": best_020}
            pareto_cloud.append({"key": key, "arch": arch, "product": prod, "frontier": frontier[::max(1, len(frontier)//25)]})

    # 5b. Obstruction-model sensitivity envelope on 24 h diurnal R_cyc & dV_ohm
    sens_rows = []
    for mname, prod, pH in [
        ("Nafion117_K", "MeOH", 8.0),
        ("Nafion117_K", "formate", 8.0),
        ("Nafion212_K", "MeOH", 8.0),
        ("PiperION_A50", "formate", 13.0),
        ("Sustainion_X37", "EtOH", 13.0),
        ("Selemion_AMVN", "formate", 8.0),
    ]:
        spec = mp.MEMBRANES[mname]
        j_gen_avg = fe_ref * (duty * I_peak) / (mp.NE_PROD[prod] * mp.F_CONST)
        for mode in ["mm_strict", "mm_eff", "perc_2p5", "bruggeman"]:
            pr = mp.species_membrane_props(spec, prod, c_ext_supp=1.0, pH_ext=pH, obstruction_mode=mode)
            pss = at.floquet_pss_square_wave(
                40, spec.L_wet, pr["D_m"], pr["u_eff_per_I"] * I_peak, pr["K"],
                pr["D_m"], 0.0, pr["K"], 0.5 * T_day, 0.5 * T_day, c_cat, c_cat,
            )
            sens_rows.append({
                "membrane": mname, "product": prod, "mode": mode,
                "sigma_mScm": round(pr["sigma_mScm"], 2),
                "dV_ohm_peak_V": round(pr["dV_ohm_200mAcm2_V"], 3),
                "Pe_peak": round(pr["u_eff_per_I"] * I_peak * spec.L_wet / pr["D_m"], 2),
                "R_cyc": round(1.0 - pss["J_an_avg"] / j_gen_avg, 4),
            })

    # 5a-extra: Conservative CEM_H check (same mm_eff obstruction for H+ and MeOH, phi_w >= 0.20)
    cem_h_cons = []
    for phi_c in [0.20, 0.25, 0.33, 0.40]:
        for iec_c in [0.91, 1.5, 2.0]:
            spec_c = mp.MembraneSpec(
                name=f"CEM_H_cons_p{phi_c}_i{iec_c}", arch="CEM", charge_sign=-1,
                L_dry=50e-6, L_wet=50e-6, IEC=iec_c, omega_w_pct=100*phi_c/(1-phi_c),
                rho_p=1.98, phi_w=phi_c, xi=0.5+0.65*iec_c, B_yasuda_alc=0.55,
                n_d_water=-2.0, carrier_ion="H+", co_ion_carrier="HCO3-",
            )
            pr_y = mp.species_membrane_props(spec_c, "MeOH", c_ext_supp=1.0, pH_ext=2.0, use_yasuda_for_neutral=True, obstruction_mode="mm_eff")
            pr_m = mp.species_membrane_props(spec_c, "MeOH", c_ext_supp=1.0, pH_ext=2.0, use_yasuda_for_neutral=False, obstruction_mode="mm_eff")
            j_gen_avg = fe_ref * (duty * I_peak) / (6.0 * mp.F_CONST)
            pss_y = at.floquet_pss_square_wave(30, 50e-6, pr_y["D_m"], pr_y["u_eff_per_I"]*I_peak, pr_y["K"], pr_y["D_m"], 0.0, pr_y["K"], 43200.0, 43200.0, c_cat, c_cat)
            pss_m = at.floquet_pss_square_wave(30, 50e-6, pr_m["D_m"], pr_m["u_eff_per_I"]*I_peak, pr_m["K"], pr_m["D_m"], 0.0, pr_m["K"], 43200.0, 43200.0, c_cat, c_cat)
            cem_h_cons.append({
                "phi_w": phi_c, "IEC": iec_c, "L_um": 50.0,
                "dV_ohm_peak_V": round(pr_y["dV_ohm_200mAcm2_V"], 3),
                "R_cyc_MeOH_yasuda": round(1.0 - pss_y["J_an_avg"]/j_gen_avg, 4),
                "R_cyc_MeOH_same_mm_eff": round(1.0 - pss_m["J_an_avg"]/j_gen_avg, 4),
            })

    # 5c. Phenomenological degradation/aging cycle-life envelope (NOT fitted first-principles!)
    # Three realistic systems starting at R_cyc > 0.90!
    aging_cases = [
        ("PiperION_A50_formate_0p05M", mp.MEMBRANES["PiperION_A50"], "formate", 13.0, 50.0, 0.15, 0.85),
        ("HighIEC_CEM_K_formate_1p0M", mp.MembraneSpec(
            name="HighIEC_CEM_K", arch="CEM", charge_sign=-1, L_dry=35e-6, L_wet=40e-6,
            IEC=2.2, omega_w_pct=30.0, rho_p=1.50, phi_w=0.25, xi=1.5, B_yasuda_alc=0.55,
            n_d_water=-3.0, carrier_ion="K+", co_ion_carrier="HCO3-",
        ), "formate", 8.0, 1000.0, 0.15, 0.85),
    ]
    aging_rows = []
    for clbl, sp0, prod_a, pH_a, c_cat_a, dv_lim, r_lim in aging_cases:
        j_gen_avg = fe_ref * (duty * I_peak) / (mp.NE_PROD[prod_a] * mp.F_CONST)
        pr0 = mp.species_membrane_props(sp0, prod_a, c_ext_supp=1.0, pH_ext=pH_a, obstruction_mode="mm_eff")
        pss0 = at.floquet_pss_square_wave(25, sp0.L_wet, pr0["D_m"], pr0["u_eff_per_I"]*I_peak, pr0["K"], pr0["D_m"], 0.0, pr0["K"], 43200.0, 43200.0, c_cat_a, c_cat_a)
        R0 = 1.0 - pss0["J_an_avg"] / j_gen_avg
        dV0 = I_peak * sp0.L_wet / pr0["sigma_Sm"]
        for k_d_per_day in [0.001, 0.003, 0.01, 0.03]:
            for dphi_per_100d in [0.0, 0.05, 0.10]:
                fail_dv = None
                fail_r = None
                for N_d in range(1, 1001):
                    iec_n = sp0.IEC * np.exp(-k_d_per_day * N_d)
                    phi_n = min(0.80, sp0.phi_w + dphi_per_100d * (N_d / 100.0))
                    sn = mp.MembraneSpec(**{**sp0.__dict__, "IEC": float(iec_n), "phi_w": float(phi_n)})
                    pr = mp.species_membrane_props(sn, prod_a, c_ext_supp=1.0, pH_ext=pH_a, obstruction_mode="mm_eff")
                    dV_pk = I_peak * sn.L_wet / pr["sigma_Sm"]
                    pss = at.floquet_pss_square_wave(25, sn.L_wet, pr["D_m"], pr["u_eff_per_I"]*I_peak, pr["K"], pr["D_m"], 0.0, pr["K"], 43200.0, 43200.0, c_cat_a, c_cat_a)
                    R_c = 1.0 - pss["J_an_avg"] / j_gen_avg
                    if fail_dv is None and dV_pk > dv_lim:
                        fail_dv = N_d
                    if fail_r is None and R_c < r_lim:
                        fail_r = N_d
                    if fail_dv is not None and fail_r is not None:
                        break
                aging_rows.append({
                    "case": clbl, "dV0_V": round(dV0, 4), "R0": round(R0, 4),
                    "k_d_per_day": k_d_per_day, "dphi_per_100d": dphi_per_100d,
                    "cycles_to_dV_gt_0p15V": fail_dv, "cycles_to_R_lt_0p85": fail_r,
                })

    res = {
        "S_req_dV0p10V_R0p90_1M_FE60_D0p5": S_req,
        "best_feasible_designs": best_designs,
        "pareto_frontiers": pareto_cloud,
        "cem_h_conservative_check": cem_h_cons,
        "obstruction_sensitivity": sens_rows,
        "aging_envelope": aging_rows,
    }
    save_json("exp5_pareto_aging.json", res)
    return res


def exp6_convergence() -> dict:
    """Spatial, temporal (BE vs TR-BDF2), and cycle-to-cycle convergence + 1 refinement beyond."""
    L = 100e-6
    D_m = 2.0e-10
    K = 0.30
    c_cat = 1000.0
    Pe_on = -5.0
    u_on = Pe_on * D_m / L
    t_on, t_off = 50.0, 50.0  # Tc = 100 s -> Fo_cyc = 100*2e-10/1e-8 = 2.0 (challenging transient!)
    Tc = t_on + t_off

    # 6a. Spatial convergence (N = 25, 50, 100, 200, 400; reference = 800!) using exact Floquet PSS
    N_list = [25, 50, 100, 200, 400]
    ref_sp = at.floquet_pss_square_wave(800, L, D_m, u_on, K, D_m, 0.0, K, t_on, t_off, c_cat, c_cat)
    sp_rows = []
    prev_e = None
    for N in N_list:
        r = at.floquet_pss_square_wave(N, L, D_m, u_on, K, D_m, 0.0, K, t_on, t_off, c_cat, c_cat)
        e = abs(r["Q_an_tot"] - ref_sp["Q_an_tot"]) / ref_sp["Q_an_tot"]
        order = np.log2(prev_e / e) if (prev_e is not None and e > 0) else None
        sp_rows.append({
            "N_x": N, "Q_an_tot": float(f"{r['Q_an_tot']:.10e}"),
            "rel_err_vs_N800": float(f"{e:.3e}"),
            "obs_order": round(float(order), 3) if order is not None else None,
            "mass_closure_err": float(f"{r['mass_closure_err']:.2e}"),
        })
        prev_e = e

    # 6b. Temporal convergence (N_t = 200, 400, 800, 1600, 3200 per cycle) for BE & TR-BDF2 vs exact Floquet
    N_fix = 80
    pss_fix = at.floquet_pss_square_wave(N_fix, L, D_m, u_on, K, D_m, 0.0, K, t_on, t_off, c_cat, c_cat)
    nt_list = [200, 400, 800, 1600, 3200]
    tm_rows = []
    for scheme in ["be", "trbdf2"]:
        prev_e = None
        for nt in nt_list:
            tg = np.linspace(0.0, Tc, nt + 1)
            sol = ps.solve_single_layer(
                N_fix, L, tg, lambda t: D_m,
                lambda t: u_on if t < t_on else 0.0,
                lambda t: K, lambda t: c_cat,
                C0=pss_fix["C_dawn"], scheme=scheme,
            )
            e = abs(sol["cum_out"] - pss_fix["Q_an_tot"]) / pss_fix["Q_an_tot"]
            order = np.log2(prev_e / e) if (prev_e is not None and e > 0) else None
            tm_rows.append({
                "scheme": scheme, "N_t": nt, "dt_s": round(Tc / nt, 5),
                "cum_out": float(f"{sol['cum_out']:.10e}"),
                "rel_err_vs_Floquet": float(f"{e:.3e}"),
                "obs_order": round(float(order), 3) if order is not None else None,
                "mass_balance_rel_err": float(f"{sol['mass_balance_rel_err']:.2e}"),
            })
            prev_e = e

    # 6c. Cycle-to-cycle convergence to exact Floquet PSS (Fo_cyc = 0.1, 1.0, 10.0)
    cyc_rows = []
    tau_D = L**2 / D_m
    for fo in [0.1, 1.0, 10.0]:
        Tc_f = fo * tau_D
        pss_f = at.floquet_pss_square_wave(60, L, D_m, u_on, K, D_m, 0.0, K, 0.5 * Tc_f, 0.5 * Tc_f, c_cat, c_cat)
        n_max = 40
        nt_c = 200
        tg = np.linspace(0.0, n_max * Tc_f, n_max * nt_c + 1)
        sol = ps.solve_single_layer(
            60, L, tg, lambda t: D_m,
            lambda t, tf=Tc_f: u_on if (t % tf) < 0.5 * tf else 0.0,
            lambda t: K, lambda t: c_cat, C0=np.zeros(60), scheme="trbdf2",
        )
        errs = {}
        for nc in [1, 2, 5, 10, 20, 40]:
            i0 = (nc - 1) * nt_c
            im = i0 + nt_c // 2
            i1 = nc * nt_c
            # Integrate ON and OFF halves separately to avoid trapezoid error across dusk discontinuity
            q_on = float(np.trapezoid(sol["J_an"][i0:im + 1], tg[i0:im + 1]))
            q_off = float(np.trapezoid(sol["J_an"][im:i1 + 1], tg[im:i1 + 1]))
            q_nc = q_on + q_off
            errs[str(nc)] = float(f"{abs(q_nc - pss_f['Q_an_tot'])/pss_f['Q_an_tot']:.3e}")
        cyc_rows.append({"Fo_cyc": fo, "rel_err_by_cycle": errs, "mass_err": float(f"{sol['mass_balance_rel_err']:.2e}")})

    # 6d. FB-BPM spatial convergence (NA = NC = 20, 40, 80, 160, 320 vs exact Reciprocal Theorem on nocturnal trap!)
    fb_conv = []
    LA, LC, DA, DC, KA, KC = 50e-6, 50e-6, 2e-10, 1e-10, 0.4, 0.1
    exact_loss = 1000.0 * 10e-6 * at.fb_bpm_trap_discharge_exact(KA * DA, LA, KC * DC, LC)
    for n_per in [20, 40, 80, 160]:
        tg = np.concatenate([np.linspace(0, 50, 101), np.linspace(50, 50 * LC**2 / DC, 301)[1:]])
        C0 = np.zeros(2 * n_per + 1)
        C0[n_per] = 1000.0
        sol = ps.solve_fb_bpm(n_per, n_per, LA, LC, tg, lambda t: (DA, DC, KA, KC, 0.0, 0.0, 0.0), lambda t: 0.0, delta_J=10e-6, K_J=1.0, C0=C0)
        fb_conv.append({
            "NA_eq_NC": n_per,
            "cum_out_rel_err_vs_reciprocal": float(f"{abs(sol['cum_out']-exact_loss)/exact_loss:.3e}"),
            "mass_balance_rel_err": float(f"{sol['mass_balance_rel_err']:.2e}"),
        })

    res = {
        "spatial_convergence_single": sp_rows,
        "temporal_convergence_single": tm_rows,
        "cycle_convergence_to_floquet": cyc_rows,
        "fb_bpm_reciprocal_convergence": fb_conv,
    }
    save_json("exp6_convergence.json", res)
    return res


def main() -> None:
    t0 = time.time()
    print("Running Exp 1: Validation & exact theorems...")
    e1 = exp1_validation()
    print("  MRE noMan:", e1["PMC8433790_MRE_noManning"], "| MRE Man(f=1):", e1["PMC8433790_MRE_Manning_f1"])
    print("  Manning limit err:", e1["PMC9453797_manning_limit_rel_err"], "| crit 1-A/3:", e1["Manning1969_crit_1_minus_A_over_3"])
    print("  min g''(p) exact:", e1["Jensen_g_double_prime_min_exact"], "| g sym err:", e1["Jensen_g_symmetry_max_err"], "| weak acid pH equiv err:", e1["weak_acid_internal_external_pH_equiv_err"])
    print(f"  done in {time.time()-t0:.2f}s")

    t1 = time.time()
    print("Running Exp 2: Diurnal regimes, Jensen penalty, waveforms, tank protocols...")
    e2 = exp2_diurnal_regimes()
    print(f"  {len(e2['diurnal_24h_matrix'])} mem-prod rows, {len(e2['regime_II_tank_protocols'])} tank rows | done in {time.time()-t1:.2f}s")

    t2 = time.time()
    print("Running Exp 3: Acid-base speciation & alcohol co-transport/swelling...")
    e3 = exp3_speciation_and_cotransport()
    print(f"  {len(e3['diurnal_pH_swing'])} pH-swing rows | done in {time.time()-t2:.2f}s")

    t3 = time.time()
    print("Running Exp 4: FB-BPM Model J1/J2 asymmetry & anti-blister pauses...")
    e4 = exp4_fb_bpm_cycling()
    print(f"  {len(e4['fb_bpm_J1_asymmetry'])} J1 rows, {len(e4['fb_bpm_J2_hydraulic_balance'])} J2 rows | done in {time.time()-t3:.2f}s")

    t4 = time.time()
    print("Running Exp 5: Polymer-structure Pareto frontier & aging envelope...")
    e5 = exp5_pareto_and_aging()
    print(f"  S_req={e5['S_req_dV0p10V_R0p90_1M_FE60_D0p5']} | done in {time.time()-t4:.2f}s")

    t5 = time.time()
    print("Running Exp 6: Grid / dt / cycle convergence + 1 refinement beyond...")
    e6 = exp6_convergence()
    print(f"  done in {time.time()-t5:.2f}s | TOTAL: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
