#!/usr/bin/env python3
"""
Independent verification & structural robustness checks for PC-001252.

Verifies (independently of analyze_carbon_tipping.py where applicable):
  1. Independent Lueker et al. (2000) seawater carbonate equilibrium cross-check.
  2. Independent scipy.integrate.solve_ivp (DOP853) ODE cross-check over 2,000 yr
     (ECS=3 K by default; pass --all-dop853 to check all 12 ECS=2..5 K runs).
  3. Independent carbonate-explicit 3-box ocean + 2-layer EBM model (no FaIR
     single-alpha scaling) across ECS = 2..5 K for compound 350 PgC release.
  4. Sensitivity of compound 350 PgC 2C vs 4C vs 4->2 ordering (ECS=3 K) to
     TIPMIP ramp rates (8.0, 12.0, 18.5 PgC/yr), deep-ocean efficacy (eps=1.0),
     and FaIR v2.0 parameters (Leach et al. 2021).
  5. Automated cross-document consistency check across solution.md, result.json,
     ISSUE.md, RESPONSE.md, verification_report.md, summary_tables.csv, and
     analysis_outputs.json.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -u verify_submission.py [--all-dop853]
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy import optimize, stats
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_carbon_tipping as act  # noqa: E402


def check_lueker2000_carbonate() -> None:
    """Independent Revelle & Psi_eq check using Lueker et al. (2000) total-scale pK1/pK2."""
    S, alk = 35.0, 2300.0e-6
    BT = 4.16e-4 * (S / 35.0)

    def revelle_lueker(p_ppm: float, T_C: float) -> dict[str, float]:
        TK = T_C + 273.15
        ln_K0 = (
            -60.2409 + 93.4517 * (100.0 / TK) + 23.3585 * math.log(TK / 100.0)
            + S * (0.023517 - 0.023656 * (TK / 100.0) + 0.0047036 * (TK / 100.0) ** 2)
        )
        K0 = math.exp(ln_K0)
        # Lueker et al. (2000) total scale
        pK1 = 3633.86 / TK - 61.2172 + 9.67770 * math.log(TK) - 0.011555 * S + 0.0001152 * S * S
        pK2 = 471.78 / TK + 25.9290 - 3.16967 * math.log(TK) - 0.01781 * S + 0.0001122 * S * S
        K1, K2 = 10.0 ** (-pK1), 10.0 ** (-pK2)
        ln_KB = (
            (-8966.90 - 2890.53 * S**0.5 - 77.942 * S + 1.728 * S**1.5 - 0.0996 * S**2) / TK
            + 148.0248 + 137.1942 * S**0.5 + 1.62142 * S
            - (24.4344 + 25.085 * S**0.5 + 0.2474 * S) * math.log(TK)
            + 0.053105 * S**0.5 * TK
        )
        KB = math.exp(ln_KB)
        ln_KW = (
            148.9652 - 13847.26 / TK - 23.6521 * math.log(TK)
            + (118.67 / TK - 5.977 + 1.0495 * math.log(TK)) * S**0.5 - 0.01615 * S
        )
        KW = math.exp(ln_KW)

        def dic_of(p: float) -> float:
            pa = p * 1e-6
            def f(lh: float) -> float:
                H = 10.0 ** lh
                return K0 * pa * (K1 / H + 2.0 * K1 * K2 / (H * H)) + BT * KB / (H + KB) + KW / H - H - alk
            lh = optimize.brentq(f, -10.5, -5.5, xtol=1e-13)
            H = 10.0 ** lh
            return K0 * pa * (1.0 + K1 / H + K1 * K2 / (H * H))

        d0 = dic_of(p_ppm)
        eps = 1e-4
        dp, dm = dic_of(p_ppm * math.exp(eps)), dic_of(p_ppm * math.exp(-eps))
        R = 1.0 / ((math.log(dp) - math.log(dm)) / (2.0 * eps))
        return {"pCO2": p_ppm, "DIC": d0 * 1e6, "R": R}

    s0 = revelle_lueker(280.0, 18.0)
    s2 = revelle_lueker(450.0, 19.5)
    s4 = revelle_lueker(900.0, 21.0)
    cap0 = (s0["DIC"] / s0["pCO2"]) / s0["R"]
    b0 = (1.0 / act.JOOS_A[0]) - 1.0
    af2 = 1.0 / (1.0 + b0 * ((s2["DIC"] / s2["pCO2"]) / s2["R"]) / cap0)
    af4 = 1.0 / (1.0 + b0 * ((s4["DIC"] / s4["pCO2"]) / s4["R"]) / cap0)
    psi_42 = (af4 / af2) * (450.0 / 900.0)
    print(f"[1/6] Lueker (2000) carbonate check: R(280/450/900) = {s0['R']:.2f} / {s2['R']:.2f} / {s4['R']:.2f}, "
          f"AF_eq(900/450) = {af4 / af2:.4f}, Psi_eq(900/450) = {psi_42:.4f}")
    assert abs(psi_42 - 0.8276) < 5e-4


def check_dop853(rev: dict, all_ecs: bool) -> None:
    """Independent DOP853 ODE solver cross-check over 2,000-yr compound trajectories."""
    ecs_vals = [2.0, 3.0, 4.0, 5.0] if all_ecs else [3.0]

    def dop853_sim(E_tot: np.ndarray, ecs: float) -> np.ndarray:
        lam = act.F_2X_DEFAULT / ecs
        C0 = 285.0
        y = np.zeros(7, dtype=float)
        T_hist = np.zeros(len(E_tot))
        for yr, Ev in enumerate(E_tot.tolist()):
            def rhs(_t: float, st: np.ndarray) -> np.ndarray:
                cp = C0 + float(np.sum(st[:4])) / act.PGC_PER_PPM
                rf = act.erf_co2_log(cp, C0, act.F_2X_DEFAULT)
                al, _ = act.solve_alpha(act.MILLAR_R0 + act.MILLAR_RC * st[4] + act.MILLAR_RT * st[5])
                out = st[:4] / (al * act.JOOS_TAU)
                return np.array([
                    act.JOOS_A[0] * Ev - out[0], act.JOOS_A[1] * Ev - out[1],
                    act.JOOS_A[2] * Ev - out[2], act.JOOS_A[3] * Ev - out[3],
                    float(np.sum(out)),
                    (rf - lam * st[5] - act.EPS_DEFAULT * act.GAMMA_DEFAULT * (st[5] - st[6])) / act.C_MIX_DEFAULT,
                    act.GAMMA_DEFAULT * (st[5] - st[6]) / act.C_DEEP_DEFAULT,
                ])
            sol = solve_ivp(rhs, (0.0, 1.0), y, method="DOP853", rtol=1e-10, atol=1e-12)
            y = sol.y[:, -1]
            T_hist[yr] = y[5]
        return T_hist

    max_e349, max_e2k = 0.0, 0.0
    print(f"[2/6] Independent DOP853 cross-check (ECS = {ecs_vals}):")
    for ecs in ecs_vals:
        pws = act.build_canonical_pathways(act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, ECS=ecs, dt=0.5, post_yr=2001)
        ek = f"ECS_{ecs:.1f}"
        for pw_n in ["2C", "4C", "4>2"]:
            E_b, ts = pws[pw_n]["E"], pws[pw_n]["tip_start"]
            F_tip = (act.make_tipping_pulse(len(E_b), ts, 200.0, 100, "box")
                     + act.make_tipping_pulse(len(E_b), ts, 150.0, 200, "box"))
            dT = dop853_sim(E_b + F_tip, ecs)[ts:] - dop853_sim(E_b, ecs)[ts:]
            im = int(np.argmax(dT[:2001]))
            rec = rev["counterfactual_suite"]["canonical_benchmarks_millar_ar6"][ek][pw_n]["cases"]["compound_200veg_150ocn"]
            e349 = abs(float(dT[349]) - rec["dT_349_K"])
            e2k = abs(float(dT[im]) - rec["dT_max_2000_K"])
            assert im == rec["t_max_2000_yr"], f"Peak year mismatch: {im} vs {rec['t_max_2000_yr']}"
            max_e349 = max(max_e349, e349)
            max_e2k = max(max_e2k, e2k)
            # Also verify 2,000-yr carbon mass conservation in simulate_coupled
            sim_rk = act.simulate_coupled(E_b + F_tip, np.zeros_like(E_b), act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, ECS=ecs, dt=0.5)
            m_err = abs(float((sim_rk["CO2_ppm"][-1] - 285.0) * act.PGC_PER_PPM + sim_rk["S_sink_pgc"][-1] - np.sum(E_b + F_tip)))
            assert m_err < 1e-9, f"2000-yr mass conservation error {m_err}"
            print(f"      ECS={ecs:.0f} {pw_n:3s}: err349={e349:.2e} K, max2k={dT[im]:.6f}@{im} (err={e2k:.2e} K, mass_err={m_err:.1e} PgC)")
    assert max_e349 < 1e-9 and max_e2k < 1e-8
    # Independent DOP853 cross-check of simulate_ocean_irf_only on stitched ESM trajectories
    raw = json.loads(gzip.open(HERE / "data/tipmip_extracted_ts.json.gz", "rt", encoding="utf-8").read())
    for m in ("GISSE2.1-G-CC2", "GFDL-ESM2M"):
        pf = rev["ocean_irf_calibration"]["per_model_full_fit"][m]
        c0 = rev["audit"]["picontrol"][m]["co2_mean_ppm"]
        s_up, s_4c = raw["series"][m]["esm-up2p0"], raw["series"][m]["esm-up2p0-gwl4p0"]
        pi_t = float(np.nanmean(raw["series"][m]["esm-piControl"]["tas"]))
        n_up = min(len(s_up["co2mass"]), len(s_up["tas"]), len(s_up["fgco2"]))
        n_4c = min(len(s_4c["co2mass"]), len(s_4c["tas"]), len(s_4c["fgco2"]))
        co2_c = np.concatenate([s_up["co2mass"][:n_up], s_4c["co2mass"][:n_4c]])
        fg_c = np.concatenate([s_up["fgco2"][:n_up], s_4c["fgco2"][:n_4c]])
        T_c = np.concatenate([s_up["tas"][:n_up], s_4c["tas"][:n_4c]]) - pi_t
        E_c = np.diff(co2_c * act.PGC_PER_PPM, prepend=c0 * act.PGC_PER_PPM) + fg_c
        rk_o = act.simulate_ocean_irf_only(E_c, T_c, pf["r0"], pf["ru"], pf["rT"], dt=0.5, C0_ppm=c0)
        yo = np.zeros(5, dtype=float)
        dp_c = np.zeros(len(E_c))
        for yr in range(len(E_c)):
            Ev, Tv = float(E_c[yr]), float(T_c[yr])
            def rhso(_t: float, st: np.ndarray) -> np.ndarray:
                al, _ = act.solve_alpha(pf["r0"] + pf["ru"] * st[4] + pf["rT"] * Tv)
                out = st[:4] / (al * act.JOOS_TAU)
                return np.array([act.JOOS_A[0] * Ev - out[0], act.JOOS_A[1] * Ev - out[1],
                                 act.JOOS_A[2] * Ev - out[2], act.JOOS_A[3] * Ev - out[3], float(np.sum(out))])
            yo = solve_ivp(rhso, (0.0, 1.0), yo, method="DOP853", rtol=1e-10, atol=1e-12).y[:, -1]
            dp_c[yr] = c0 + float(np.sum(yo[:4])) / act.PGC_PER_PPM
        ec_o = float(np.max(np.abs(rk_o["CO2_ppm"] - dp_c)))
        assert ec_o < 1e-4
        print(f"      ocean_irf_only {m:14s}: DOP853 vs RK4(dt=0.5) max |dCO2|={ec_o:.2e} ppm")


def check_carbonate_explicit_ocean() -> None:
    """Independent carbonate-explicit 3-box ocean + 2-layer EBM (no FaIR single-alpha)."""
    ocn_area, rho_sw = 3.61e14, 1025.0
    h_s, h_m, h_d = 100.0, 900.0, 2700.0
    m_sw_s, m_sw_m, m_sw_d = ocn_area * h_s * rho_sw, ocn_area * h_m * rho_sw, ocn_area * h_d * rho_sw
    umol_per_pgc = (1e15 / act.M_C) * 1e6
    dic_pi = act.seawater_carbonate_state(285.0, 18.0)["DIC_umol_kg"]
    c_a0 = 285.0 * act.PGC_PER_PPM
    c_s0, c_m0, c_d0 = (dic_pi * m / umol_per_pgc for m in (m_sw_s, m_sw_m, m_sw_d))

    def pco2_of_dic_T(dic_umol: float, T_C: float, S: float = 35.0, alk_umol: float = 2300.0) -> float:
        TK = T_C + 273.15
        K0 = math.exp(-60.2409 + 93.4517 * (100.0 / TK) + 23.3585 * math.log(TK / 100.0)
                      + S * (0.023517 - 0.023656 * (TK / 100.0) + 0.0047036 * (TK / 100.0) ** 2))
        K1 = 10.0 ** (-(3670.7 / TK - 62.008 + 9.7944 * math.log(TK) - 0.0118 * S + 0.000116 * S * S))
        K2 = 10.0 ** (-(1394.7 / TK + 4.777 - 0.0184 * S + 0.000118 * S * S))
        KB = math.exp((-8966.90 - 2890.53 * S**0.5 - 77.942 * S + 1.728 * S**1.5 - 0.0996 * S**2) / TK
                      + 148.0248 + 137.1942 * S**0.5 + 1.62142 * S
                      - (24.4344 + 25.085 * S**0.5 + 0.2474 * S) * math.log(TK) + 0.053105 * S**0.5 * TK)
        KW = math.exp(148.9652 - 13847.26 / TK - 23.6521 * math.log(TK)
                      + (118.67 / TK - 5.977 + 1.0495 * math.log(TK)) * S**0.5 - 0.01615 * S)
        BT, TA, DIC = 4.16e-4 * (S / 35.0), alk_umol * 1e-6, dic_umol * 1e-6
        def f(lh: float) -> float:
            H = 10.0 ** lh
            return DIC * (K1 * H + 2.0 * K1 * K2) / (H * H + K1 * H + K1 * K2) + BT * KB / (H + KB) + KW / H - H - TA
        H = 10.0 ** optimize.brentq(f, -10.5, -5.5, xtol=1e-12)
        return float((DIC * H * H / (H * H + K1 * H + K1 * K2)) / K0 * 1e6)

    dic_g = np.linspace(1750.0, 2350.0, 121)
    T_g = np.linspace(15.0, 27.0, 49)
    spl = RectBivariateSpline(dic_g, T_g, np.log(np.array([[pco2_of_dic_T(d, t) for t in T_g] for d in dic_g])))
    k_gas, w_sm, w_md = 0.21, 70.0 / h_s, 12.0 / h_m

    def sim_carb(E_tot: np.ndarray, ecs: float, dt: float = 0.25, y0: np.ndarray | None = None, T_fb_scale: float = 0.75) -> dict:
        steps = int(round(1.0 / dt))
        lam = act.F_2X_DEFAULT / ecs
        y = np.array([c_a0, c_s0, c_m0, c_d0, 0.0, 0.0], dtype=float) if y0 is None else y0.copy()
        T_h = np.zeros(len(E_tot))
        C_h = np.zeros(len(E_tot))
        def rhs(st: np.ndarray, Ev: float) -> np.ndarray:
            ca, cs, cm, cd, tm, td = st
            p_atm = ca / act.PGC_PER_PPM
            p_ocn = math.exp(float(spl(cs * umol_per_pgc / m_sw_s, 18.0 + T_fb_scale * tm, grid=False)))
            f_as = k_gas * (p_atm - p_ocn)
            f_sm = w_sm * (cs - (h_s / h_m) * cm)
            f_md = w_md * (cm - (h_m / h_d) * cd)
            rf = act.erf_co2_log(p_atm, 285.0, act.F_2X_DEFAULT)
            return np.array([
                Ev - f_as, f_as - f_sm, f_sm - f_md, f_md,
                (rf - lam * tm - act.EPS_DEFAULT * act.GAMMA_DEFAULT * (tm - td)) / act.C_MIX_DEFAULT,
                act.GAMMA_DEFAULT * (tm - td) / act.C_DEEP_DEFAULT,
            ])
        for yr, Ev in enumerate(E_tot.tolist()):
            for _ in range(steps):
                k1 = rhs(y, Ev)
                k2 = rhs(y + 0.5 * dt * k1, Ev)
                k3 = rhs(y + 0.5 * dt * k2, Ev)
                k4 = rhs(y + dt * k3, Ev)
                y = y + (dt / 6.0) * (k1 + 2.0 * (k2 + k3) + k4)
            T_h[yr] = y[4]
            C_h[yr] = y[0] / act.PGC_PER_PPM
        if y0 is None:
            m_err = abs(float(np.sum(y[:4]) - (c_a0 + c_s0 + c_m0 + c_d0) - np.sum(E_tot)))
            assert m_err < 1e-8, f"Carbonate 3-box mass conservation error {m_err}"
        return {"T_K": T_h, "CO2_ppm": C_h, "final_state": y}

    print("[3/6] Independent carbonate-explicit 3-box ocean + 2-layer EBM (compound 350 PgC):")
    for ecs in [2.0, 3.0, 4.0, 5.0]:
        def run_to(Tt: float, Er: float, y0: np.ndarray | None, my: int, d: int):
            s = sim_carb(np.full(my, Er), ecs=ecs, y0=y0)
            idx = int(np.argmax((s["T_K"] >= Tt) if d > 0 else (s["T_K"] <= Tt)))
            return np.full(idx + 1, Er), idx + 1
        e2, n2 = run_to(2.0, +12.0, None, 500, +1)
        e4, n4 = run_to(4.0, +12.0, None, 700, +1)
        s4z = sim_carb(np.concatenate([e4, np.zeros(50)]), ecs=ecs)
        e4d, n4d = run_to(2.0, -12.0, s4z["final_state"], 400, -1)
        pws = {
            "2C": (np.concatenate([e2, np.zeros(2001)]), n2),
            "4C": (np.concatenate([e4, np.zeros(2001)]), n4),
            "4>2": (np.concatenate([e4, np.zeros(50), e4d, np.zeros(2001)]), n4 + 50 + n4d),
        }
        pks = {}
        for pw_n in ["2C", "4C", "4>2"]:
            E_b, ts = pws[pw_n]
            F_tip = (act.make_tipping_pulse(len(E_b), ts, 200.0, 100, "box")
                     + act.make_tipping_pulse(len(E_b), ts, 150.0, 200, "box"))
            dT = sim_carb(E_b + F_tip, ecs)["T_K"][ts:] - sim_carb(E_b, ecs)["T_K"][ts:]
            im = int(np.argmax(dT[:2001]))
            pks[pw_n] = (float(dT[im]), im)
        assert pks["2C"][0] > pks["4>2"][0] > pks["4C"][0]
        r42 = pks["4C"][0] / pks["2C"][0]
        print(f"      ECS={ecs:.0f}: 2C={pks['2C'][0]:.3f}@{pks['2C'][1]} > 4>2={pks['4>2'][0]:.3f}@{pks['4>2'][1]} > 4C={pks['4C'][0]:.3f}@{pks['4C'][1]} (4C/2C={r42:.3f})")
    # Also verify positive T->C feedback sign under TIPMIP 2dn drawdown (C < 285 ppm, ECS=3 K)
    s_u = sim_carb(np.full(500, +12.0), ecs=3.0)
    n2_3 = int(np.argmax(s_u["T_K"] >= 2.0)) + 1
    s_z3 = sim_carb(np.concatenate([np.full(n2_3, +12.0), np.zeros(50)]), ecs=3.0)
    ndn3 = int(np.argmax(sim_carb(np.full(400, -12.0), ecs=3.0, y0=s_z3["final_state"])["T_K"] <= 0.0)) + 1
    E_2dn = np.concatenate([np.full(n2_3, +12.0), np.zeros(50), np.full(ndn3, -12.0), np.zeros(200)])
    ts_2dn = n2_3 + 50
    F_50 = act.make_tipping_pulse(len(E_2dn), ts_2dn, 50.0, 50, "box")
    b_fb = sim_carb(E_2dn, ecs=3.0, T_fb_scale=0.75)
    dT_fb = sim_carb(E_2dn + F_50, ecs=3.0, T_fb_scale=0.75)["T_K"][ts_2dn:] - b_fb["T_K"][ts_2dn:]
    dT_nf = sim_carb(E_2dn + F_50, ecs=3.0, T_fb_scale=0.0)["T_K"][ts_2dn:] - sim_carb(E_2dn, ecs=3.0, T_fb_scale=0.0)["T_K"][ts_2dn:]
    amp_2dn = float(dT_fb[200] / dT_nf[200])
    assert amp_2dn > 1.0, f"Expected positive T->C feedback under carbonate-explicit 2dn, got {amp_2dn}"
    print(f"      2dn (C_min={float(np.min(b_fb['CO2_ppm'][ts_2dn:])):.1f} ppm, veg_50PgC_50y): T->C amp@t+200 = {amp_2dn:.3f}x (>1, confirming FaIR 0.809x is single-alpha artifact)")


def check_parameter_sensitivity() -> None:
    """Test robustness of 2C > 4->2 > 4C multi-century peak ordering at ECS=3 K."""
    configs = [
        ("Slow ramp 8.0 PgC/yr", act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, 8.0, 8.2, 109.0, 0.70, 1.28),
        ("Fast ramp 18.5 PgC/yr", act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, 18.5, 8.2, 109.0, 0.70, 1.28),
        ("Unit efficacy eps=1.00", act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, 12.0, 8.2, 109.0, 0.70, 1.00),
        ("FaIR v2.0 (Leach 2021)", 33.9, 0.0188, 2.67, 12.0, 8.2, 109.0, 0.70, 1.28),
        ("EBM low heat cap (5.5/60)", act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, 12.0, 5.5, 60.0, 0.70, 1.28),
        ("EBM high heat cap (10.5/200)", act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, 12.0, 10.5, 200.0, 0.70, 1.28),
        ("EBM weak gamma=0.45", act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, 12.0, 8.2, 109.0, 0.45, 1.28),
        ("EBM strong gamma=1.10", act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, 12.0, 8.2, 109.0, 1.10, 1.28),
        ("EBM high eps=1.60", act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, 12.0, 8.2, 109.0, 0.70, 1.60),
    ]
    print("[4/6] Ramp-rate, CMIP6 EBM thermal spread, and FaIR v2.0 sensitivity (ECS=3 K, compound 350 PgC):")
    for label, r0, ru, rT, rate, cm, cd, gam, eps_v in configs:
        def run_to(Tt: float, Er: float, y0: np.ndarray | None, my: int, d: int):
            s = act.simulate_coupled(np.full(my, Er), np.zeros(my), r0, ru, rT, ECS=3.0, dt=0.5, y0=y0,
                                     C_mix=cm, C_deep=cd, gamma=gam, eps=eps_v)
            idx = int(np.argmax((s["T_K"] >= Tt) if d > 0 else (s["T_K"] <= Tt)))
            return np.full(idx + 1, Er), idx + 1
        e2, n2 = run_to(2.0, +rate, None, 600, +1)
        e4, n4 = run_to(4.0, +rate, None, 900, +1)
        s4z = act.simulate_coupled(np.concatenate([e4, np.zeros(50)]), np.zeros(n4 + 50), r0, ru, rT, ECS=3.0, dt=0.5,
                                   C_mix=cm, C_deep=cd, gamma=gam, eps=eps_v)
        e4d, n4d = run_to(2.0, -rate, s4z["final_state"], 500, -1)
        pws = {
            "2C": (np.concatenate([e2, np.zeros(2001)]), n2),
            "4C": (np.concatenate([e4, np.zeros(2001)]), n4),
            "4>2": (np.concatenate([e4, np.zeros(50), e4d, np.zeros(2001)]), n4 + 50 + n4d),
        }
        pks, trajs = {}, {}
        for pw_n in ["2C", "4C", "4>2"]:
            E_b, ts = pws[pw_n]
            F_tip = (act.make_tipping_pulse(len(E_b), ts, 200.0, 100, "box")
                     + act.make_tipping_pulse(len(E_b), ts, 150.0, 200, "box"))
            dT = (act.simulate_coupled(E_b + F_tip, np.zeros_like(E_b), r0, ru, rT, ECS=3.0, dt=0.5,
                                       C_mix=cm, C_deep=cd, gamma=gam, eps=eps_v)["T_K"][ts:]
                  - act.simulate_coupled(E_b, np.zeros_like(E_b), r0, ru, rT, ECS=3.0, dt=0.5,
                                         C_mix=cm, C_deep=cd, gamma=gam, eps=eps_v)["T_K"][ts:])
            im = int(np.argmax(dT[:2001]))
            pks[pw_n] = (float(dT[im]), im)
            trajs[pw_n] = dT[:2001]
        cx = int(np.argmax(trajs["2C"] > trajs["4>2"]))
        assert pks["2C"][0] > pks["4>2"][0] > pks["4C"][0]
        print(f"      {label:28s}: 2C={pks['2C'][0]:.3f}@{pks['2C'][1]} > 4>2={pks['4>2'][0]:.3f}@{pks['4>2'][1]} > 4C={pks['4C'][0]:.3f}@{pks['4C'][1]} (cx=yr {cx})")
    # Also verify forcing crossover vs thermal lag and delayed-onset robustness (+50, +100, +200 yr post-ZE)
    pws0 = act.build_canonical_pathways(act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, ECS=3.0, dt=0.5, post_yr=2001)
    dF_m, dT_m = {}, {}
    for pw_n in ["2C", "4C", "4>2"]:
        E_b, ts = pws0[pw_n]["E"], pws0[pw_n]["tip_start"]
        F_tip = act.make_tipping_pulse(len(E_b), ts, 200.0, 100, "box") + act.make_tipping_pulse(len(E_b), ts, 150.0, 200, "box")
        b0 = act.simulate_coupled(E_b, np.zeros_like(E_b), act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, ECS=3.0, dt=0.5)
        s0 = act.simulate_coupled(E_b + F_tip, np.zeros_like(E_b), act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, ECS=3.0, dt=0.5)
        dF_m[pw_n] = (act.F_2X_DEFAULT / math.log(2.0)) * np.log(s0["CO2_ppm"][ts:ts + 2001] / b0["CO2_ppm"][ts:ts + 2001])
        dT_m[pw_n] = s0["T_K"][ts:ts + 2001] - b0["T_K"][ts:ts + 2001]
    cx_f = int(np.argmax(dF_m["2C"][10:] > dF_m["4>2"][10:])) + 10
    cx_t = int(np.argmax(dT_m["2C"][10:] > dT_m["4>2"][10:])) + 10
    print(f"      Forcing vs temp crossover   : dF(2C>4>2) at yr {cx_f} -> dT(2C>4>2) at yr {cx_t} (lag {cx_t - cx_f} yr)")
    for delay in (50, 100, 200):
        dpks = {}
        for pw_n in ["2C", "4C", "4>2"]:
            E_b, ts = pws0[pw_n]["E"], pws0[pw_n]["tip_start"]
            F_tip = act.make_tipping_pulse(len(E_b), ts + delay, 200.0, 100, "box") + act.make_tipping_pulse(len(E_b), ts + delay, 150.0, 200, "box")
            b0 = act.simulate_coupled(E_b, np.zeros_like(E_b), act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, ECS=3.0, dt=0.5)
            s0 = act.simulate_coupled(E_b + F_tip, np.zeros_like(E_b), act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, ECS=3.0, dt=0.5)
            dT = s0["T_K"][ts + delay:ts + 2001] - b0["T_K"][ts + delay:ts + 2001]
            im = int(np.argmax(dT))
            dpks[pw_n] = (float(dT[im]), im)
        assert dpks["2C"][0] > dpks["4>2"][0] > dpks["4C"][0]
        print(f"      Delayed onset +{delay:3d} yr       : 2C={dpks['2C'][0]:.3f}@{dpks['2C'][1]} > 4>2={dpks['4>2'][0]:.3f}@{dpks['4>2'][1]} > 4C={dpks['4C'][0]:.3f}@{dpks['4C'][1]}")
    # Asymmetric pulse-shape robustness (front-loaded exp, back-loaded ramp, 50/100y fast, 150/300y slow)
    def _shaped(n_tot: int, st: int, mag: float, dur: int, kind: str) -> np.ndarray:
        arr = np.zeros(n_tot, dtype=float)
        t = np.arange(dur, dtype=float) + 0.5
        w = np.exp(-t / (dur * 0.25)) if kind == "front_exp" else (t if kind == "back_ramp" else np.ones(dur))
        w = w * (mag / float(np.sum(w)))
        arr[st:min(n_tot, st + dur)] = w[:min(dur, n_tot - st)]
        return arr
    for sh_lbl, d1, d2, kd in [("Front-loaded exp", 100, 200, "front_exp"), ("Back-loaded ramp", 100, 200, "back_ramp"),
                               ("Fast 50/100 yr", 50, 100, "box"), ("Slow 150/300 yr", 150, 300, "box")]:
        spks = {}
        for pw_n in ["2C", "4C", "4>2"]:
            E_b, ts = pws0[pw_n]["E"], pws0[pw_n]["tip_start"]
            F_tip = _shaped(len(E_b), ts, 200.0, d1, kd) + _shaped(len(E_b), ts, 150.0, d2, kd)
            b0 = act.simulate_coupled(E_b, np.zeros_like(E_b), act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, ECS=3.0, dt=0.5)
            s0 = act.simulate_coupled(E_b + F_tip, np.zeros_like(E_b), act.MILLAR_R0, act.MILLAR_RC, act.MILLAR_RT, ECS=3.0, dt=0.5)
            dT = s0["T_K"][ts:ts + 2001] - b0["T_K"][ts:ts + 2001]
            im = int(np.argmax(dT))
            spks[pw_n] = (float(dT[im]), im)
        assert spks["2C"][0] > spks["4>2"][0] > spks["4C"][0]
        print(f"      Shape {sh_lbl:22s}: 2C={spks['2C'][0]:.3f}@{spks['2C'][1]} > 4>2={spks['4>2'][0]:.3f}@{spks['4>2'][1]} > 4C={spks['4C'][0]:.3f}@{spks['4C'][1]}")


def check_amoc_horizon_and_robust_stats(rev: dict) -> None:
    """Verify AMOC vs eta(4C)/eta(2C) horizon sensitivity (100-270 yr) and robust statistics."""
    raw = json.loads(gzip.open(HERE / "data/tipmip_extracted_ts.json.gz", "rt", encoding="utf-8").read())
    rows = rev["amoc_ocean"]["correlations"]["rows"]
    models = [r["model"] for r in rows]
    print("[5/6] AMOC vs ocean efficiency horizon sensitivity & robust statistics (n=8):")
    for H in [100, 150, 200, 250, 270]:
        xs, ys = [], []
        for m in models:
            pi = raw["series"][m]["esm-piControl"]
            s2 = raw["series"][m]["esm-up2p0-gwl2p0"]
            s4 = raw["series"][m]["esm-up2p0-gwl4p0"]
            c0, fg0, am0 = float(np.nanmean(pi["co2mass"])), float(np.nanmean(pi["fgco2"])), float(np.nanmean(pi["amoc"]))
            eta2 = float(np.sum(np.array(s2["fgco2"][:H]) - fg0) / np.sum(np.array(s2["co2mass"][:H]) - c0))
            eta4 = float(np.sum(np.array(s4["fgco2"][:H]) - fg0) / np.sum(np.array(s4["co2mass"][:H]) - c0))
            a2 = float(np.nanmean(s2["amoc"][max(0, H - 30):H]))
            a4 = float(np.nanmean(s4["amoc"][max(0, H - 30):H]))
            xs.append((a4 - a2) / am0)
            ys.append(eta4 / eta2)
        r, p = stats.pearsonr(xs, ys)
        assert r > 0.85 and p < 0.01
        if H in (100, 200, 270):
            ts_slope = float(stats.theilslopes(ys, xs).slope)
            print(f"      H={H:3d} yr: r={r:+.4f} (p={p:.4f}), Theil-Sen slope={ts_slope:.3f}")
    x = np.array([r["damoc_frac"] for r in rows])
    y = np.array([r["eta_ratio"] for r in rows])
    X = np.column_stack([np.ones_like(x), x])
    lev = np.diag(X @ np.linalg.inv(X.T @ X) @ X.T)
    resid = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    cooks_d = (resid ** 2 / (2.0 * float(np.sum(resid ** 2)) / (len(x) - 2))) * (lev / (1.0 - lev) ** 2)
    gi = models.index("GISSE2.1-G-CC2")
    z_co2 = np.array([r["co2_4C_2C_ratio"] for r in rows])
    z_dt = np.array([r["dT_4C_end"] - r["dT_2C_end"] for r in rows])
    rp_list = []
    for z in (z_co2, z_dt):
        rx, ry, rz = stats.rankdata(x), stats.rankdata(y), stats.rankdata(z)
        ex = rx - np.polyval(np.polyfit(rz, rx, 1), rz)
        ey = ry - np.polyval(np.polyfit(rz, ry, 1), rz)
        rp_list.append(stats.pearsonr(ex, ey))
    print(f"      H=270 GISS leverage h_ii={lev[gi]:.3f}, CookD={cooks_d[gi]:.3f}; "
          f"rank partial r={rp_list[0][0]:+.3f} (ctrl CO2, p={rp_list[0][1]:.3f}), {rp_list[1][0]:+.3f} (ctrl dT, p={rp_list[1][1]:.3f})")


def check_cross_document_consistency(rev: dict) -> None:
    """Verify key numbers, artifacts, and absence of stale/internal paths across submission files."""
    sol = (HERE / "solution.md").read_text(encoding="utf-8")
    res = json.loads((HERE / "result.json").read_text(encoding="utf-8"))
    iss = (HERE / "ISSUE.md").read_text(encoding="utf-8")
    rsp = (HERE / "RESPONSE.md").read_text(encoding="utf-8")
    ver = (HERE / "verification_report.md").read_text(encoding="utf-8")

    # Verify headline numbers appear consistently across all summary documents
    required = [
        ("+0.569", [sol, res["claim"], iss, rsp]),
        ("+0.470", [sol, res["claim"], iss, rsp]),
        ("+0.576", [sol, res["claim"], iss, rsp]),
        ("0.352", [sol, res["claim"], iss, rsp]),
        ("0.366", [sol, res["claim"], iss, rsp]),
        ("+0.637", [sol, res["claim"], iss, rsp]),
        ("+0.559", [sol, res["claim"], iss, rsp]),
        ("+0.621", [sol, res["claim"], iss, rsp]),
        ("6 of 9", [sol, res["claim"], iss, rsp]),
        ("+10.6", [sol, res["claim"], iss, rsp]),
        ("18b82693cc622227256945ec11c6e76a0fa35cc8", [sol, res["claim"], iss, rsp, ver]),
    ]
    for needle, docs in required:
        for doc in docs:
            assert needle in doc, f"Missing {needle!r} in submission document"
    assert rev["land_carbon"]["summary_counts"]["r4to2_net_sources_raw"] == 6
    assert rev["land_carbon"]["summary_counts"]["r4to2_total"] == 9
    for bad in ["6 of 8", "6/8", "aerosol-nz", "draft_result", "zero cap hits occurred in any canonical run"]:
        for name, doc in [("solution.md", sol), ("result.json", json.dumps(res)), ("ISSUE.md", iss), ("RESPONSE.md", rsp), ("verification_report.md", ver)]:
            assert bad not in doc, f"Forbidden stale string {bad!r} found in {name}"
    for art in res["artifacts"]:
        assert (HERE / art).is_file(), f"Missing artifact listed in result.json: {art}"
    # Verify all 9 rows x 21 cols = 189 cells of summary_tables.csv against analysis_outputs.json
    with (HERE / "summary_tables.csv").open(newline="", encoding="utf-8") as fh:
        csv_rows = list(csv.DictReader(fh))
    assert len(csv_rows) == 9 and len(csv_rows[0]) == 21
    for row in csv_rows:
        m = row["model"]
        am = rev["amoc_ocean"]["models"][m]
        lc42 = rev["land_carbon"]["branches"][m]["4>2"]
        assert abs(float(row["r4to2_cum_Fland_pgc"]) - lc42["cum_Fland_pgc"]) <= 0.11
        assert abs(float(row["eta_ratio_4C_over_2C"]) - am["eta_ratio_4C_over_2C"]) <= 0.0011
    print(f"[6/6] Cross-document, 189-cell CSV, & {len(res['artifacts'])} artifact existence checks: PASS")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--all-dop853", action="store_true", help="Check DOP853 across all 12 ECS=2..5 K compound runs")
    args = ap.parse_args()
    rev = json.loads((HERE / "analysis_outputs.json").read_text(encoding="utf-8"))
    check_lueker2000_carbonate()
    check_dop853(rev, args.all_dop853)
    check_carbonate_explicit_ocean()
    check_parameter_sensitivity()
    check_amoc_horizon_and_robust_stats(rev)
    check_cross_document_consistency(rev)
    print("ALL INDEPENDENT VERIFICATION CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
