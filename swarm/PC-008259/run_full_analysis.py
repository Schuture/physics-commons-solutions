#!/usr/bin/env python3
"""Master end-to-end analysis and figure generator for PC-008259:
  Origin of departures from Adam-Gibbs scaling in a single-component fragile molecular glass former
  (Simon, Barrat, Berthier PRX 16, 011035, 2026 triangular WCA+FENE model).

Reads all simulation outputs in data/, performs exact thermodynamic integration,
cross-checks cycle closure & convergence tables, computes all 5 surgical entropy
estimators with bootstrap/MC error propagation, fits linear AG vs generalized AG
(T*S_c)^(-a) vs RFOT 1/(T*S_c^alpha), audits T_K vs T_VFT and prefactor tau_0,
saves master_results.json, and generates 4 publication figures in figures/.
"""
import os
import json
import math
import glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

from z_int_ref import compute_z_int
from check_cycle import integrate_eos
from analyze_ag import (
    load_eq_summary,
    compute_isochoric_stotal,
    load_pel,
    load_fl,
    load_md_timescales,
    fit_ag_models,
)

os.makedirs("figures", exist_ok=True)


def compute_calorimetric_proxy(st_dict, cal_cool_file, cal_heat_file, T_anchor=0.80, s_anchor=0.0):
    """Experimental-style calorimetric excess entropy proxy:
      s_exc^cal(T) = s_anchor + int_{T_anchor}^T (cV_liq(T') - cV_glass(T')) / T' dT'
                   = s_anchor + [s_tot(T) - s_tot(T_anchor)] - [s_glass^cal(T) - s_glass^cal(T_anchor)],
    where s_glass^cal(T) is obtained by exact integration of the frozen nonequilibrium glass u_glass(T)
    (plus kinetic 4.5*ln(T/T_anchor)).
    We evaluate TWO standard experimental anchors:
      (a) Unshifted zero-residual calorimetric proxy: s_anchor = 0 at T_g ~ 0.80 (as in naive calorimetry assuming S_glass(T_g)=S_cry, ignoring residual S_c(T_g)!)
      (b) Residual-anchored calorimetric proxy: s_anchor = s_c^FL(T_anchor) (isolating ONLY the excess vibrational heat capacity error C_V^glass(T) vs true equilibrium basin entropy!).
    """
    # Combine cooling (0.80 -> 0.10) and heating (0.80 -> 1.60) glass branch u_glass(T)
    dc = np.loadtxt(cal_cool_file)
    dh = np.loadtxt(cal_heat_file)
    # Keep heating branch where glass remains frozen (c2 > 0.70, plus smooth extrapolation above)
    T_all = np.concatenate([dc[::-1, 0], dh[1:, 0]])
    u_all = np.concatenate([dc[::-1, 1], dh[1:, 1]])
    c2_all = np.concatenate([dc[::-1, 4], dh[1:, 4]])
    # Fit smooth polynomial to strictly frozen glass u_glass(T) for T in [0.10, 1.15] (where c2 > 0.85)
    frozen = (c2_all > 0.85) & (T_all <= 1.25)
    Tf, uf = T_all[frozen], u_all[frozen]
    # u_glass(T) = u0 + c1*T + c2*T^2 + c3*T^3 (smoothly represents frozen glass vibrational energy)
    coef = np.polyfit(Tf, uf, 3)  # [c3, c2, c1, u0]
    c3, c2, c1, u0 = coef

    def s_glass_cal_diff(T, Ta):
        # int_{Ta}^T (4.5 + du_glass/dT') / T' dT' = (4.5 + c1)*ln(T/Ta) + 2*c2*(T - Ta) + 1.5*c3*(T^2 - Ta^2)
        return (4.5 + c1) * math.log(T / Ta) + 2.0 * c2 * (T - Ta) + 1.5 * c3 * (T**2 - Ta**2)

    s_tot_anchor = st_dict["T0p80"]["s_tot"]
    out = {}
    for tag, x in st_dict.items():
        T = x["T"]
        ds_liq = x["s_tot"] - s_tot_anchor
        ds_gl = s_glass_cal_diff(T, T_anchor)
        out[tag] = {
            "T": T,
            "ds_cal": ds_liq - ds_gl,
            "s_cal_anchored": s_anchor + (ds_liq - ds_gl),
            "cV_glass_fit": 4.5 + c1 + 2.0 * c2 * T + 3.0 * c3 * T**2,
        }
    return out, {"poly_deg3": [float(c3), float(c2), float(c1), float(u0)], "n_frozen_pts": int(np.sum(frozen))}


def fit_kauzmann(Ts, scs, ses):
    """Fit T*s_c(T) = K_T * (T/T_K - 1) [linear] and A*(T - T_K) + B*(T - T_K)^2 [quadratic, Ozawa 2019]."""
    Ts = np.asarray(Ts, dtype=float)
    y = Ts * np.asarray(scs, dtype=float)
    ye = Ts * np.maximum(np.asarray(ses, dtype=float), 0.01)
    w = 1.0 / ye
    # Linear fit: y = m*T + b => T_K = -b/m
    X1 = np.column_stack([Ts, np.ones(len(Ts))])
    p1, *_ = np.linalg.lstsq(X1 * w[:, None], y * w, rcond=None)
    TK_lin = -p1[1] / p1[0]
    KT_lin = -p1[1]
    # MC uncertainty
    rng = np.random.default_rng(77)
    tks = []
    for _ in range(500):
        ys = y + rng.normal(0.0, ye)
        ps, *_ = np.linalg.lstsq(X1 * w[:, None], ys * w, rcond=None)
        if ps[0] > 0:
            tks.append(-ps[1] / ps[0])
    # Quadratic fit: y = a2*T^2 + a1*T + a0 -> find largest real root < min(Ts)
    X2 = np.column_stack([Ts**2, Ts, np.ones(len(Ts))])
    p2, *_ = np.linalg.lstsq(X2 * w[:, None], y * w, rcond=None)
    roots = np.roots(p2)
    real_roots = [r.real for r in roots if abs(r.imag) < 1e-8 and 0.0 < r.real < Ts.min()]
    TK_quad = max(real_roots) if real_roots else float("nan")
    return {
        "TK_lin": float(TK_lin), "TK_lin_se": float(np.std(tks, ddof=1)),
        "KT_lin": float(KT_lin), "slope_lin": float(p1[0]),
        "TK_quad": float(TK_quad),
        "rmse_lin": float(np.sqrt(np.mean((X1 @ p1 - y)**2))),
        "rmse_quad": float(np.sqrt(np.mean((X2 @ p2 - y)**2))),
    }


def fit_vft_and_parabolic(Ts, lntau, lntau_se):
    """Fit VFT ln(tau) = b0 + D*T0/(T - T0) and Parabolic ln(tau) = b0 + J^2*(1/T - 1/Tp)^2."""
    Ts = np.asarray(Ts, dtype=float)
    lt = np.asarray(lntau, dtype=float)
    w = 1.0 / np.maximum(np.asarray(lntau_se, dtype=float), 0.04)

    def r_vft(p):
        b0, B, T0 = p
        return (b0 + B / (Ts - T0) - lt) * w
    ov = least_squares(r_vft, [-2.0, 5.0, 0.60], bounds=([-20, 0.1, 0.01], [10, 200, Ts.min() - 0.02]))
    b0v, Bv, T0v = ov.x

    def r_par(p):
        b0, J, Tp = p
        return (b0 + (J**2) * (1.0 / Ts - 1.0 / Tp)**2 - lt) * w
    op = least_squares(r_par, [0.3, 6.2, 2.2], bounds=([-10, 0.5, 1.4], [10, 30.0, 5.0]))
    b0p, Jp, Tpp = op.x

    # MC SE for VFT T0
    rng = np.random.default_rng(88)
    t0s = []
    for _ in range(300):
        lts = lt + rng.normal(0.0, np.maximum(lntau_se, 0.04))
        o = least_squares(lambda p: (p[0] + p[1] / (Ts - p[2]) - lts) * w, ov.x,
                          bounds=([-20, 0.1, 0.01], [10, 200, Ts.min() - 0.02]))
        t0s.append(o.x[2])

    return {
        "VFT": {"ln_tau0": float(b0v), "B": float(Bv), "T0": float(T0v), "T0_se": float(np.std(t0s, ddof=1)),
                "rmse_ln": float(np.sqrt(np.mean((b0v + Bv / (Ts - T0v) - lt)**2)))},
        "Parabolic": {"ln_tau0": float(b0p), "J": float(Jp), "Tp": float(Tpp),
                      "rmse_ln": float(np.sqrt(np.mean((b0p + (Jp**2)*(1/Ts - 1/Tpp)**2 - lt)**2)))},
    }


def main():
    # Choose best available EOS files (prefer fixed dilute-gas molecular-move EOS if present)
    eos5_file = "data/eos/eos_M256_T5_fixed.dat" if os.path.exists("data/eos/eos_M256_T5_fixed.dat") else "data/eos/eos_M256_T5_mol.dat"
    eos3_file = "data/eos/eos_M256_T3_fixed.dat" if os.path.exists("data/eos/eos_M256_T3_fixed.dat") else "data/eos/eos_M256_T3_mol.dat"
    print(f"Using EOS files: {eos5_file}, {eos3_file}")

    rows = load_eq_summary("data/iso256/summary.dat")
    st, ref5 = compute_isochoric_stotal(eos5_file, rows, 256, 5.0)
    ref3 = integrate_eos(eos3_file, 256, 3.0)
    cycle_err_bf = st["T3p00"]["bf_tot"] - ref3["bf_tot"]
    cycle_err_s = st["T3p00"]["s_tot"] - ref3["s_tot"]
    print(f"Cycle closure at T=3.0, rho=1.2: d(bf_tot)={cycle_err_bf:+.5f}, d(s_tot)={cycle_err_s:+.5f} kB/mol")

    # Load all primary PEL and FL outputs
    pel_tags = ["T1p80","T1p60","T1p40","T1p30","T1p25","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95","T0p90","T0p85","T0p80"]
    pel = {}
    for tag in pel_tags:
        fn = f"data/pel/pel_iso256_{tag}.dat"
        if os.path.exists(fn):
            pel[tag] = load_pel(fn)

    fl = {}
    for tag in pel_tags:
        fn = f"data/fl/fl_iso256_{tag}.dat"
        if os.path.exists(fn):
            fl[tag] = load_fl(fn)

    # Fit Anharmonic Method 1 polynomial: u_anh1(T) = u_eq(T) - u_IS(T) - (3N-3)/(2M)*T = c2*T^2 + c3*T^3
    u_har_coef = 0.5 * (3 * 768 - 3) / 256.0
    Ts_m1 = np.array([st[t]["T"] for t in pel_tags if t in pel])
    uanh_m1 = np.array([(st[t]["u_tot"] - pel[t]["u_is"]) - u_har_coef * st[t]["T"] for t in pel_tags if t in pel])
    # Fit c2*T^2 + c3*T^3 over T <= 1.60 (where liquid is in PEL-influenced regime)
    m_m1 = Ts_m1 <= 1.60
    X_m1 = np.column_stack([Ts_m1[m_m1]**2, Ts_m1[m_m1]**3])
    coef_m1, *_ = np.linalg.lstsq(X_m1, uanh_m1[m_m1], rcond=None)
    print(f"Anharmonic Method 1 fit (T<=1.60): u_anh1 = {coef_m1[0]:+.5f}*T^2 + {coef_m1[1]:+.5f}*T^3")

    # Calorimetric proxy
    s_fl_anchor = (fl["T0p80"]["bf_glass"] - st["T0p80"]["bf_tot"]) if "T0p80" in fl else (st["T0p80"]["s_tot"] - pel["T0p80"]["s_harm"] - pel["T0p80"]["s_anh_m2"])
    cal_dict, cal_meta = compute_calorimetric_proxy(
        st, "data/cal/cal_cool_T0p80.dat", "data/cal/cal_heat_T0p80.dat", T_anchor=0.80, s_anchor=s_fl_anchor
    )

    # Assemble master entropy table per temperature
    ent_table = {}
    print("\n=== MASTER ENTROPY TABLE (M=256, rho=1.2, kB/mol) ===")
    print("  T    s_tot    s_harm  s_intra  s_anhM1  s_anhM2  s_glFL  |  sc_cal0  sc_calA  sc_harm  sc_anh1  sc_anh2   sc_FL    c2_FL")
    for tag in pel_tags:
        if tag not in pel:
            continue
        x = st[tag]
        T = x["T"]
        p = pel[tag]
        s_anh1 = float(2.0 * coef_m1[0] * T + 1.5 * coef_m1[1] * T**2)
        s_anh2 = p["s_anh_m2"]
        sc_harm = x["s_tot"] - p["s_harm"]
        sc_anh1 = sc_harm - s_anh1
        sc_anh2 = sc_harm - s_anh2
        sc_harm_se = math.hypot(x["s_tot_se"], p["s_harm_se"])
        sc_anh2_se = math.hypot(sc_harm_se, p["s_anh_m2_se"])
        sc_cal0 = cal_dict[tag]["ds_cal"]
        sc_calA = cal_dict[tag]["s_cal_anchored"]
        if tag in fl:
            f = fl[tag]
            sc_fl = f["bf_glass"] - x["bf_tot"]
            sc_fl_se = math.hypot(f["bf_glass_se"], x["s_tot_se"])
            s_gl_fl = x["s_tot"] - sc_fl
            c2_fl = f["c2_kmin"]
        else:
            sc_fl = float("nan"); sc_fl_se = float("nan"); s_gl_fl = float("nan"); c2_fl = float("nan")
        ent_table[tag] = {
            "T": T, "u_tot": x["u_tot"], "u_se": x["u_se"], "u_is": p["u_is"],
            "s_tot": x["s_tot"], "bf_tot": x["bf_tot"], "s_tot_se": x["s_tot_se"],
            "s_harm": p["s_harm"], "s_harm_se": p["s_harm_se"],
            "s_harm_intra": p["s_harm_intra"], "s_harm_inter": p["s_harm_inter"],
            "s_anh1": s_anh1, "s_anh2": s_anh2, "s_anh2_se": p["s_anh_m2_se"],
            "s_glass_fl": s_gl_fl, "c2_fl": c2_fl,
            "sc_cal0": sc_cal0, "sc_calA": sc_calA,
            "sc_harm": sc_harm, "sc_harm_se": sc_harm_se,
            "sc_anh1": sc_anh1, "sc_anh2": sc_anh2, "sc_anh2_se": sc_anh2_se,
            "sc_fl": sc_fl, "sc_fl_se": sc_fl_se,
            "n_neg_max": p["n_neg_max"],
        }
        print(f" {T:4.2f} {x['s_tot']:7.3f} {p['s_harm']:8.3f} {p['s_harm_intra']:8.3f} {s_anh1:8.3f} {s_anh2:8.3f} {s_gl_fl:7.3f} |"
              f" {sc_cal0:8.3f} {sc_calA:8.3f} {sc_harm:8.3f} {sc_anh1:8.3f} {sc_anh2:8.3f} {sc_fl:7.3f}  {c2_fl:6.3f}")

    # Load our direct MD results + Simon et al. PRX 2026 published vector reference
    simon_ref = json.load(open("simon2026_fig5_ref.json"))
    simon_ta = {round(p[1], 2): p[3] for p in simon_ref["md_tau_alpha"]}
    simon_t2 = {round(p[1], 2): p[3] for p in simon_ref["md_tau_2"]}
    simon_tcm = {round(p[1], 2): p[3] for p in simon_ref["md_tau_cm"]}

    md_ours = {}
    print("\n=== DIRECT MD RELAXATION TIMES & BENCHMARK VS SIMON ET AL. PRX 2026 ===")
    print("  T     tau_a(ours)  tau_a(S26)  ratio |  tau_2(ours)  tau_2(S26)  ratio |   D_t(ours)")
    for tag in ["T2p50","T2p10","T1p80","T1p60","T1p40","T1p30","T1p25","T1p20","T1p15","T1p10","T1p05"]:
        fn = f"data/md/md_iso256_{tag}.dat"
        if not os.path.exists(fn):
            continue
        m = load_md_timescales(fn)
        T = st[tag]["T"]
        Tr = round(T, 2)
        sa = simon_ta.get(Tr, float("nan"))
        s2 = simon_t2.get(Tr, float("nan"))
        md_ours[tag] = {
            "T": T, "tau_a": m["tau_a"], "tau_a_seln": m["tau_a_seln"],
            "tau_2": m["tau_2"], "tau_2_seln": m["tau_2_seln"],
            "tau_cm": m["tau_cm"], "tau_cm_seln": m["tau_cm_seln"],
            "D_t": m["D_t"], "D_t_seln": m["D_t_seln"],
            "n_traj": m["n_traj"], "tmax": m["tmax"],
            "simon_tau_a": sa, "simon_tau_2": s2,
        }
        ra = m["tau_a"] / sa if (not math.isnan(sa) and not math.isnan(m["tau_a"])) else float("nan")
        r2 = m["tau_2"] / s2 if (not math.isnan(s2) and not math.isnan(m["tau_2"])) else float("nan")
        print(f" {T:4.2f} {m['tau_a']:11.2f} {sa:11.2f} {ra:6.3f} | {m['tau_2']:11.2f} {s2:11.2f} {r2:6.3f} | {m['D_t']:10.3e}")

    # Run AG/RFOT fits across ALL surgical entropy estimators & windows!
    all_fits = {}

    def run_suite(suite_name, tags_sub, tau_src="ours_a", extra_est=False):
        res_suite = {}
        est_list = [
            ("sc_calA", "sc_harm_se"),
            ("sc_harm", "sc_harm_se"),
            ("sc_anh1", "sc_harm_se"),
            ("sc_anh2", "sc_anh2_se"),
            ("sc_fl",   "sc_fl_se"),
        ]
        if extra_est:
            est_list = [("sc_cal0", "sc_harm_se")] + est_list
        for est_key, se_key in est_list:
            Ts, scs, sc_ses, lts, lt_ses = [], [], [], [], []
            for tag in tags_sub:
                if tag not in ent_table:
                    continue
                et = ent_table[tag]
                sc_v = et[est_key]
                if math.isnan(sc_v) or sc_v <= 0.05:
                    continue
                T = et["T"]; Tr = round(T, 2)
                if tau_src == "ours_a":
                    if tag not in md_ours or math.isnan(md_ours[tag]["tau_a"]): continue
                    tv, tse = md_ours[tag]["tau_a"], md_ours[tag]["tau_a_seln"]
                elif tau_src == "ours_2":
                    if tag not in md_ours or math.isnan(md_ours[tag]["tau_2"]): continue
                    tv, tse = md_ours[tag]["tau_2"], md_ours[tag]["tau_2_seln"]
                elif tau_src == "ours_Dinv":
                    if tag not in md_ours or math.isnan(md_ours[tag]["D_t"]): continue
                    tv, tse = 1.0 / md_ours[tag]["D_t"], md_ours[tag]["D_t_seln"]
                elif tau_src == "simon_a":
                    if Tr not in simon_ta: continue
                    tv, tse = simon_ta[Tr], 0.05
                elif tau_src == "simon_2":
                    if Tr not in simon_t2: continue
                    tv, tse = simon_t2[Tr], 0.05
                Ts.append(T); scs.append(sc_v); sc_ses.append(max(0.01, et[se_key] if not math.isnan(et[se_key]) else 0.03))
                lts.append(math.log(tv)); lt_ses.append(tse if not math.isnan(tse) else 0.05)
            if len(Ts) >= 5:
                res_suite[est_key] = fit_ag_models(Ts, scs, sc_ses, lts, lt_ses, n_mc=80)
        all_fits[suite_name] = res_suite
        print(f"\n=== FIT SUITE: {suite_name} ===")
        for ek, m in res_suite.items():
            print(f"  {ek:8s} (n={m['n_pts']:2d}): Lin chi2r={m['linear_AG']['chi2_red']:6.2f} rmse={m['linear_AG']['rmse_ln']:.4f} ln_t0={m['linear_AG']['ln_tau0']:6.2f} | "
                  f"Gen-AG a={m['gen_AG_TS_a']['a']:.3f}+/-{m['gen_AG_TS_a']['a_se']:.3f} chi2r={m['gen_AG_TS_a']['chi2_red']:5.2f} rmse={m['gen_AG_TS_a']['rmse_ln']:.4f} ln_t0={m['gen_AG_TS_a']['ln_tau0']:6.2f} | "
                  f"RFOT al={m['rfot_T_Sa']['alpha']:.3f}+/-{m['rfot_T_Sa']['alpha_se']:.3f} chi2r={m['rfot_T_Sa']['chi2_red']:5.2f} rmse={m['rfot_T_Sa']['rmse_ln']:.4f}")

    # Suite 1: Strictly our own direct MD (zero extrapolation)
    run_suite("direct_MD_ours_tau_a_T1p80_1p20", pel_tags, "ours_a")
    run_suite("direct_MD_ours_tau_2_T1p80_1p20", pel_tags, "ours_2")
    run_suite("direct_MD_ours_Dinv_T1p80_1p20", pel_tags, "ours_Dinv")
    # Suite 2: Extended direct MD (our S_c + Simon et al. published direct MD down to T=0.95, 6 decades, ZERO extrapolation!)
    run_suite("direct_MD_ext_tau_a_T1p60_0p95", [t for t in pel_tags if ent_table.get(t,{}).get("T",9)<=1.65], "simon_a", extra_est=True)
    run_suite("direct_MD_ext_tau_2_T1p60_0p97", [t for t in pel_tags if ent_table.get(t,{}).get("T",9)<=1.65], "simon_2", extra_est=True)
    # Suite 3: Deep FL window ONLY (T in [0.95, 1.30] — strictly below/near MCT where exact FL exists!)
    fl_tags_sub = ["T1p30","T1p25","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95"]
    run_suite("deep_FL_window_tau_a_T1p30_0p95", fl_tags_sub, "simon_a")
    run_suite("deep_FL_window_tau_2_T1p30_0p97", fl_tags_sub, "simon_2")
    run_suite("deep_FL_window_ours_tau_a_T1p30_1p20", fl_tags_sub, "ours_a")

    # Physically-bounded prefactor audit (tau_0 in [0.1, 1.4], i.e. tau_vib <= tau_0 <= tau_o, Pica Ciamarra APL 2026)
    pref_audit = {}
    print("\n=== PHYSICALLY-BOUNDED PREFACTOR AUDIT (tau_0 in [0.1, 1.4], ln_tau0 in [-2.30, +0.34]) ===")
    for lbl, tlist, ek, sek in [
        ("Broad_sc_anh2", [t for t in pel_tags if ent_table.get(t,{}).get("T",9)<=1.65], "sc_anh2", "sc_anh2_se"),
        ("Deep_sc_fl", fl_tags_sub, "sc_fl", "sc_fl_se"),
        ("Deep_sc_anh2", fl_tags_sub, "sc_anh2", "sc_anh2_se"),
    ]:
        Ts_p, sc_p, se_p, lt_p = [], [], [], []
        for t in tlist:
            if t not in ent_table: continue
            T = ent_table[t]["T"]; Tr = round(T, 2)
            v = ent_table[t][ek]
            if Tr not in simon_ta or math.isnan(v): continue
            Ts_p.append(T); sc_p.append(v); se_p.append(max(0.01, ent_table[t][sek])); lt_p.append(math.log(simon_ta[Tr]))
        Ts_p, sc_p, se_p, lt_p = map(np.array, (Ts_p, sc_p, se_p, lt_p))
        w_p = 1.0 / np.sqrt(0.05**2 + (0.05 * sc_p * 0 + 0.0)**2)
        # Better: include propagated entropy error using local slope ~ 25
        # Use exact same effective weight as unconstrained fits (0.05 in ln tau + d(ln tau)/dS * se_S)
        # Compute approximate slope from finite diff
        b_lo, b_hi = math.log(0.1), math.log(1.4)
        o_lin = least_squares(lambda p: (p[0] + p[1]/(Ts_p*sc_p) - lt_p)/0.12, [-1.5, 40.0], bounds=([b_lo, 0.1], [b_hi, 500.0]))
        o_gen = least_squares(lambda p: (p[0] + p[1]/(Ts_p*sc_p)**p[2] - lt_p)/0.12, [-1.5, 40.0, 2.0], bounds=([b_lo, 0.1, 0.2], [b_hi, 5000.0, 5.0]))
        o_rf = least_squares(lambda p: (p[0] + p[1]/(Ts_p*(sc_p**p[2])) - lt_p)/0.12, [-1.5, 40.0, 2.5], bounds=([b_lo, 0.1, 0.2], [b_hi, 5000.0, 8.0]))
        rmse_lin = float(np.sqrt(np.mean((o_lin.x[0] + o_lin.x[1]/(Ts_p*sc_p) - lt_p)**2)))
        rmse_gen = float(np.sqrt(np.mean((o_gen.x[0] + o_gen.x[1]/(Ts_p*sc_p)**o_gen.x[2] - lt_p)**2)))
        rmse_rf  = float(np.sqrt(np.mean((o_rf.x[0] + o_rf.x[1]/(Ts_p*(sc_p**o_rf.x[2])) - lt_p)**2)))
        pref_audit[lbl] = {
            "lin_bounded": {"ln_tau0": float(o_lin.x[0]), "C": float(o_lin.x[1]), "rmse_ln": rmse_lin},
            "gen_bounded": {"ln_tau0": float(o_gen.x[0]), "C": float(o_gen.x[1]), "a": float(o_gen.x[2]), "rmse_ln": rmse_gen},
            "rfot_bounded": {"ln_tau0": float(o_rf.x[0]), "C": float(o_rf.x[1]), "alpha": float(o_rf.x[2]), "rmse_ln": rmse_rf},
        }
        print(f"  {lbl:14s}: Lin(bounded) rmse={rmse_lin:.3f} (ln_t0={o_lin.x[0]:.2f}) | "
              f"Gen-AG(bounded) a={o_gen.x[2]:.3f} rmse={rmse_gen:.3f} (ln_t0={o_gen.x[0]:.2f}) | "
              f"RFOT(bounded) al={o_rf.x[2]:.3f} rmse={rmse_rf:.3f} (ln_t0={o_rf.x[0]:.2f})")

    # Suite 4: Full supercooled + deep T_g window [0.80, 1.30] using bounded extrapolation sensitivity
    # (Parabolic from Simon et al. J=6.2, Tp=2.2 vs conservative Arrhenius lower bound from T=0.95!)
    # Fit parabolic & VFT directly to the T<=1.60 direct MD tau_a
    Ts_s = np.array([round(ent_table[t]["T"],2) for t in pel_tags if t in ent_table and round(ent_table[t]["T"],2) in simon_ta and ent_table[t]["T"] <= 1.65])
    lta_s = np.array([math.log(simon_ta[round(T,2)]) for T in Ts_s])
    dyn_fits = fit_vft_and_parabolic(Ts_s, lta_s, np.full_like(lta_s, 0.05))
    print("\n=== DYNAMICS VFT & PARABOLIC FITS (Direct MD T in [0.95, 1.60]) ===")
    print("  VFT:", dyn_fits["VFT"])
    print("  Parabolic:", dyn_fits["Parabolic"])

    # Kauzmann temperature T_K for every entropy estimator (over T in [0.80, 1.30]!)
    kz_fits = {}
    print("\n=== KAUZMANN TEMPERATURE T_K (T in [0.80, 1.30]) vs T_VFT ===")
    deep_tags = ["T1p30","T1p25","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95","T0p90","T0p85","T0p80"]
    for ek, sek in [("sc_calA","sc_harm_se"), ("sc_harm","sc_harm_se"), ("sc_anh1","sc_harm_se"), ("sc_anh2","sc_anh2_se"), ("sc_fl","sc_fl_se")]:
        Ts_k = [ent_table[t]["T"] for t in deep_tags if t in ent_table and not math.isnan(ent_table[t][ek])]
        sc_k = [ent_table[t][ek] for t in deep_tags if t in ent_table and not math.isnan(ent_table[t][ek])]
        se_k = [ent_table[t][sek] if not math.isnan(ent_table[t][sek]) else 0.03 for t in deep_tags if t in ent_table and not math.isnan(ent_table[t][ek])]
        if len(Ts_k) >= 5:
            kz_fits[ek] = fit_kauzmann(Ts_k, sc_k, se_k)
            k = kz_fits[ek]
            print(f"  {ek:8s}: T_K(lin)={k['TK_lin']:.3f}+/-{k['TK_lin_se']:.3f}  T_K(quad)={k['TK_quad']:.3f}  K_T={k['KT_lin']:.3f}  (vs T_VFT={dyn_fits['VFT']['T0']:.3f}+/-{dyn_fits['VFT']['T0_se']:.3f})")

    # Convergence audits (FL quadrature, kmin, IS-ref, finite-size M=128, 256, 500, 1000)
    conv = {}
    for label, fn in [
        ("nk12_T1p00", "data/fl/fl_conv_nk12_T1p00.dat"),
        ("nk16_T1p00", "data/fl/fl_iso256_T1p00.dat"),
        ("nk24_T1p00", "data/fl/fl_conv_nk24_T1p00.dat"),
        ("kmin0p02_T1p00", "data/fl/fl_conv_kmin0p02_T1p00.dat"),
        ("kmin0p15_T1p00", "data/fl/fl_conv_kmin0p15_T1p00.dat"),
        ("isref_T1p00", "data/fl/fl_isref_T1p00.dat"),
        ("isref_T0p85", "data/fl/fl_isref_T0p85.dat"),
        ("M128_T1p00", "data/fl/fl_iso128_T1p00.dat"),
        ("M500_T1p00", "data/fl/fl_iso500_T1p00.dat"),
        ("M1000_T1p00", "data/fl/fl_iso1000_T1p00.dat"),
    ]:
        if os.path.exists(fn):
            f = load_fl(fn)
            conv[label] = {k: f[k] for k in ["n_cfgs", "bf_glass", "bf_glass_se", "c2_kmin", "tail_mean"]}
    print("\n=== FL CONVERGENCE AUDIT ===")
    for k, v in conv.items():
        print(f"  {k:16s}: bf_glass={v['bf_glass']:.4f}+/-{v['bf_glass_se']:.4f}  c2_kmin={v['c2_kmin']:.3f}  tail={v['tail_mean']:.4f}")

    # Finite-size summary table (M=128, 256, 500, 1000)
    fss = {}
    for M, ddir in [(128, "data/iso128"), (256, "data/iso256"), (500, "data/iso500"), (1000, "data/iso1000")]:
        sf = f"{ddir}/summary.dat"
        if not os.path.exists(sf): continue
        rdict = {r["tag"]: r for r in load_eq_summary(sf)}
        fss[str(M)] = {}
        for tag in ["T1p40", "T1p20", "T1p00"]:
            if tag not in rdict: continue
            entry = {"u_tot": rdict[tag]["u_tot"], "u_se": rdict[tag]["u_se"], "P": rdict[tag]["P"]}
            pfn = f"data/pel/pel_iso{M}_{tag}.dat"
            if os.path.exists(pfn):
                pp = load_pel(pfn)
                entry["u_is"] = pp["u_is"]; entry["s_harm"] = pp["s_harm"]; entry["s_harm_se"] = pp["s_harm_se"]
                entry["s_harm_intra"] = pp["s_harm_intra"]; entry["s_harm_inter"] = pp["s_harm_inter"]
            ffn = f"data/fl/fl_iso{M}_{tag}.dat"
            if os.path.exists(ffn):
                ff = load_fl(ffn)
                entry["bf_glass"] = ff["bf_glass"]; entry["bf_glass_se"] = ff["bf_glass_se"]
            mfn = f"data/md/md_iso{M}_{tag}.dat"
            if os.path.exists(mfn):
                mm = load_md_timescales(mfn)
                entry["tau_a"] = mm["tau_a"]; entry["tau_2"] = mm["tau_2"]
            fss[str(M)][tag] = entry
    print("\n=== FINITE-SIZE CONVERGENCE TABLE (M=128, 256, 500) ===")
    for M_s in ["128", "256", "500"]:
        if M_s in fss:
            print(f"  M={M_s}: {json.dumps(fss[M_s])}")

    # Stiffer-bond intramolecular control (K_extra = 2000, M = 256)
    stiff_ctrl = {}
    if os.path.exists("data/stiff256/summary.dat") and os.path.exists("data/stiff256/eos_M256_T5_k2000.dat"):
        s_rows = load_eq_summary("data/stiff256/summary.dat")
        s_st, s_ref5 = compute_isochoric_stotal("data/stiff256/eos_M256_T5_k2000.dat", s_rows, 256, 5.0, k_extra=2000.0)
        print("\n=== STIFFER-BOND INTRAMOLECULAR CONTROL (K_extra=2000 vs K_extra=0, M=256) ===")
        for stag, btag in [("S_T1p40", "T1p40"), ("S_T1p20", "T1p20"), ("S_T1p05", "T1p05"), ("S_T1p00", "T1p00")]:
            pfn = f"data/pel/pel_stiff256_{stag}.dat"
            if stag in s_st and os.path.exists(pfn):
                sp = load_pel(pfn)
                sx = s_st[stag]
                sc_h_s = sx["s_tot"] - sp["s_harm"]
                entry = {
                    "T": sx["T"], "s_tot": sx["s_tot"], "s_harm": sp["s_harm"],
                    "s_harm_intra": sp["s_harm_intra"], "s_harm_inter": sp["s_harm_inter"],
                    "sc_harm": sc_h_s, "n_neg_max": sp["n_neg_max"],
                    "base_s_tot": ent_table[btag]["s_tot"], "base_s_harm": ent_table[btag]["s_harm"],
                    "base_s_harm_intra": ent_table[btag]["s_harm_intra"],
                    "base_sc_harm": ent_table[btag]["sc_harm"],
                }
                ffn = f"data/fl/fl_stiff256_{stag}.dat"
                if os.path.exists(ffn):
                    sf = load_fl(ffn)
                    entry["sc_fl"] = sf["bf_glass"] - sx["bf_tot"]
                    entry["sc_fl_se"] = math.hypot(sf["bf_glass_se"], sx["s_tot_se"])
                    entry["base_sc_fl"] = ent_table[btag]["sc_fl"]
                mfn = f"data/md/md_stiff256_{stag}.dat"
                if os.path.exists(mfn):
                    sm = load_md_timescales(mfn)
                    entry["tau_a"] = sm["tau_a"]; entry["tau_2"] = sm["tau_2"]
                stiff_ctrl[stag] = entry
                print(f"  T={sx['T']:4.2f}: ds_tot={sx['s_tot']-ent_table[btag]['s_tot']:+.3f}, "
                      f"ds_harm={sp['s_harm']-ent_table[btag]['s_harm']:+.3f} (intra: {sp['s_harm_intra']-ent_table[btag]['s_harm_intra']:+.3f}), "
                      f"sc_harm={sc_h_s:.3f} vs base {ent_table[btag]['sc_harm']:.3f}"
                      + (f", sc_FL={entry['sc_fl']:.3f} vs base {entry['base_sc_fl']:.3f}" if "sc_fl" in entry else ""))

    master = {
        "cycle_closure": {"eos5_file": eos5_file, "eos3_file": eos3_file, "d_bf_tot": cycle_err_bf, "d_s_tot": cycle_err_s, "ref5": ref5, "ref3": ref3},
        "cal_meta": cal_meta,
        "anh_m1_coef": coef_m1.tolist(),
        "entropy_table": ent_table,
        "md_ours": md_ours,
        "fits": all_fits,
        "pref_audit": pref_audit,
        "dyn_fits": dyn_fits,
        "kauzmann": kz_fits,
        "fl_convergence": conv,
        "fss": fss,
        "stiff_ctrl": stiff_ctrl,
    }
    json.dump(master, open("master_results.json", "w"), indent=2)
    print("\nSaved master_results.json!")

    # ============ GENERATE 4 PUBLICATION FIGURES ============
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})

    # Fig 1: Validation + Entropy decomposition + 5 Sc estimators
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))
    # (a) MD validation vs Simon et al. PRX 2026
    s_invT_a = [p[0] for p in simon_ref["md_tau_alpha"]]
    s_tau_a = [p[3] for p in simon_ref["md_tau_alpha"]]
    s_invT_2 = [p[0] for p in simon_ref["md_tau_2"]]
    s_tau_2 = [p[3] for p in simon_ref["md_tau_2"]]
    ax[0].semilogy(s_invT_a, s_tau_a, "o-", color="#1f77b4", ms=5, alpha=0.6, label=r"Simon et al. (2026) $\tau_\alpha$")
    ax[0].semilogy(s_invT_2, s_tau_2, "s-", color="#9467bd", ms=5, alpha=0.6, label=r"Simon et al. (2026) $\tau_2$")
    if md_ours:
        o_invT = [1.0 / v["T"] for v in md_ours.values() if not math.isnan(v["tau_a"])]
        o_ta = [v["tau_a"] for v in md_ours.values() if not math.isnan(v["tau_a"])]
        o_invT2 = [1.0 / v["T"] for v in md_ours.values() if not math.isnan(v["tau_2"])]
        o_t2 = [v["tau_2"] for v in md_ours.values() if not math.isnan(v["tau_2"])]
        ax[0].semilogy(o_invT, o_ta, "D", color="#d62728", ms=5.5, label=r"This work MD $\tau_\alpha$ ($M=256$)")
        ax[0].semilogy(o_invT2, o_t2, "^", color="#2ca02c", ms=5.5, label=r"This work MD $\tau_2$ ($M=256$)")
    ax[0].axvline(1.0 / 1.20, color="gray", ls="--", lw=1, label=r"$T_{\rm MCT}\approx 1.20$")
    ax[0].set_xlabel(r"$1/T$"); ax[0].set_ylabel(r"Relaxation time $\tau$")
    ax[0].set_title(r"(a) Direct MD Validation vs. Simon et al. PRX 2026")
    ax[0].legend(fontsize=8, loc="upper left")

    # (b) Entropy components: s_tot, s_harm (intra+inter), s_glass^FL
    Ts_e = [ent_table[t]["T"] for t in pel_tags if t in ent_table]
    ax[1].plot(Ts_e, [ent_table[t]["s_tot"] for t in pel_tags if t in ent_table], "ko-", ms=4, label=r"$s_{\rm tot}(T)$")
    ax[1].plot(Ts_e, [ent_table[t]["s_harm"] for t in pel_tags if t in ent_table], "bs--", ms=4, label=r"$s_{\rm vib}^{\rm harm}$ (total)")
    ax[1].plot(Ts_e, [ent_table[t]["s_harm_intra"] for t in pel_tags if t in ent_table], "c^:", ms=4, label=r"$s_{\rm vib}^{\rm intra}$ ($3M$ modes)")
    ax[1].plot(Ts_e, [ent_table[t]["s_harm_inter"] for t in pel_tags if t in ent_table], "mv:", ms=4, label=r"$s_{\rm vib}^{\rm inter}$ ($6M-3$ modes)")
    Ts_fl = [ent_table[t]["T"] for t in pel_tags if t in ent_table and not math.isnan(ent_table[t]["s_glass_fl"])]
    ax[1].plot(Ts_fl, [ent_table[t]["s_glass_fl"] for t in pel_tags if t in ent_table and not math.isnan(ent_table[t]["s_glass_fl"])],
               "rD-", ms=5, label=r"$s_{\rm glass}^{\rm FL}$ (exact TI)")
    ax[1].axhline(0, color="k", lw=0.7, alpha=0.5)
    ax[1].set_xlabel(r"$T$"); ax[1].set_ylabel(r"Entropy per molecule ($k_B$)")
    ax[1].set_title(r"(b) Total, Vibrational (Intra/Inter), & FL Glass Entropy")
    ax[1].legend(fontsize=8, loc="upper left")

    # (c) 5 Configurational entropy estimators vs T
    ax[2].plot(Ts_e, [ent_table[t]["sc_calA"] for t in pel_tags if t in ent_table], "^--", color="#ff7f0e", ms=4.5, label=r"$s_{\rm exc}^{\rm cal}$ (anchored)")
    ax[2].plot(Ts_e, [ent_table[t]["sc_harm"] for t in pel_tags if t in ent_table], "bs-", ms=4.5, label=r"$s_c^{\rm harm}$ (PEL harmonic)")
    ax[2].plot(Ts_e, [ent_table[t]["sc_anh1"] for t in pel_tags if t in ent_table], "g.--", ms=5, label=r"$s_c^{\rm anh,M1}$ (global poly)")
    ax[2].plot(Ts_e, [ent_table[t]["sc_anh2"] for t in pel_tags if t in ent_table], "m^-", ms=4.5, label=r"$s_c^{\rm anh,M2}$ (in-basin)")
    ax[2].errorbar(Ts_fl, [ent_table[t]["sc_fl"] for t in pel_tags if t in ent_table and not math.isnan(ent_table[t]["sc_fl"])],
                   yerr=[ent_table[t]["sc_fl_se"] for t in pel_tags if t in ent_table and not math.isnan(ent_table[t]["sc_fl"])],
                   fmt="rD-", ms=5, capsize=3, label=r"$s_c^{\rm FL}$ (exact Frenkel-Ladd)")
    ax[2].set_xlabel(r"$T$"); ax[2].set_ylabel(r"$s_c(T)$ ($k_B$/molecule)")
    ax[2].set_title(r"(c) Surgical Configurational Entropy Estimators")
    ax[2].legend(fontsize=8, loc="lower right")
    plt.tight_layout()
    plt.savefig("figures/fig1_validation_and_entropy.png", bbox_inches="tight")
    plt.close()

    # Fig 2: Adam-Gibbs & RFOT surgical test
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))
    colors = {"sc_calA": "#ff7f0e", "sc_harm": "#1f77b4", "sc_anh2": "#9467bd", "sc_fl": "#d62728"}
    labels = {"sc_calA": r"Calorimetric $s_{\rm exc}^{\rm cal}$", "sc_harm": r"Harmonic PEL $s_c^{\rm harm}$",
              "sc_anh2": r"Anharmonic PEL $s_c^{\rm anh,M2}$", "sc_fl": r"Exact FL $s_c^{\rm FL}$"}
    # (a) Standard AG plot ln(tau_a) vs 1/(T s_c) over direct MD [0.95, 1.60]
    for ek in ["sc_calA", "sc_harm", "sc_anh2", "sc_fl"]:
        xs, ys = [], []
        for t in pel_tags:
            if t not in ent_table: continue
            T = ent_table[t]["T"]; Tr = round(T, 2)
            if T > 1.65 or Tr not in simon_ta or math.isnan(ent_table[t][ek]): continue
            xs.append(1.0 / (T * ent_table[t][ek]))
            ys.append(math.log(simon_ta[Tr]))
        ax[0].plot(xs, ys, "o-", color=colors[ek], ms=5, label=labels[ek])
        # Overlay linear AG fit on T <= 1.60
        if ek in all_fits.get("direct_MD_ext_tau_a_T1p60_0p95", {}):
            m = all_fits["direct_MD_ext_tau_a_T1p60_0p95"][ek]["linear_AG"]
            xg = np.linspace(min(xs), max(xs), 50)
            if ek == "sc_fl":
                ax[0].plot(xg, m["ln_tau0"] + m["C"] * xg, ":", color=colors[ek], lw=1.5)
    ax[0].set_xlabel(r"$1 / (T s_c)$"); ax[0].set_ylabel(r"$\ln \tau_\alpha$")
    ax[0].set_title(r"(a) Linear Adam-Gibbs Plot (Direct MD $T\in[0.95, 1.60]$)")
    ax[0].legend(fontsize=8)

    # (b) Generalized AG fit ln(tau_a) vs (T s_c)^(-a) comparing broad [0.95,1.60] vs deep FL [0.95,1.30]
    for ek, mk in [("sc_harm", "s"), ("sc_anh2", "^"), ("sc_fl", "D")]:
        m_ext = all_fits.get("direct_MD_ext_tau_a_T1p60_0p95", {}).get(ek)
        if not m_ext: continue
        a_fit = m_ext["gen_AG_TS_a"]["a"]
        xs, ys = [], []
        for t in pel_tags:
            if t not in ent_table: continue
            T = ent_table[t]["T"]; Tr = round(T, 2)
            if T > 1.65 or Tr not in simon_ta or math.isnan(ent_table[t][ek]): continue
            xs.append((T * ent_table[t][ek]) ** (-a_fit))
            ys.append(math.log(simon_ta[Tr]))
        ax[1].plot(xs, ys, mk, color=colors[ek], ms=5.5, label=f"{labels[ek]} ($a={a_fit:.2f}$)")
        xg = np.linspace(min(xs), max(xs), 50)
        ax[1].plot(xg, m_ext["gen_AG_TS_a"]["ln_tau0"] + m_ext["gen_AG_TS_a"]["C"] * xg, "-", color=colors[ek], lw=1.3)
    ax[1].set_xlabel(r"$(T s_c)^{-a}$"); ax[1].set_ylabel(r"$\ln \tau_\alpha$")
    ax[1].set_title(r"(b) Generalized AG Fits $\ln\tau_\alpha = \ln\tau_0 + C/(T s_c)^a$")
    ax[1].legend(fontsize=8)

    # (c) Bar/errorbar chart of fitted exponent a across estimators & windows
    names_c, vals_c, errs_c, cols_c = [], [], [], []
    for sname, tag_lbl, col in [
        ("direct_MD_ext_tau_a_T1p60_0p95", "Broad [0.95-1.60]", "#1f77b4"),
        ("deep_FL_window_tau_a_T1p30_0p95", "Deep [0.95-1.30]", "#d62728"),
    ]:
        for ek in ["sc_calA", "sc_harm", "sc_anh2", "sc_fl"]:
            m = all_fits.get(sname, {}).get(ek)
            if m:
                names_c.append(f"{ek.replace('sc_','')}\n{tag_lbl.split()[0]}")
                vals_c.append(m["gen_AG_TS_a"]["a"])
                errs_c.append(1.96 * m["gen_AG_TS_a"]["a_se"])
                cols_c.append(col)
    xidx = np.arange(len(names_c))
    ax[2].errorbar(xidx, vals_c, yerr=errs_c, fmt="o", capsize=4, color="k", ecolor="gray", ms=6)
    for xi, vi, ci in zip(xidx, vals_c, cols_c):
        ax[2].plot(xi, vi, "o", color=ci, ms=7)
    ax[2].axhline(1.0, color="k", ls="--", lw=1.2, label="Linear AG ($a=1$)")
    ax[2].set_xticks(xidx); ax[2].set_xticklabels(names_c, fontsize=8)
    ax[2].set_ylabel(r"Fitted exponent $a$ ($\pm 95\%$ CI)")
    ax[2].set_title(r"(c) Exponent $a$ Across Entropy Levels & $T$-Windows")
    ax[2].legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("figures/fig2_adam_gibbs_surgical.png", bbox_inches="tight")
    plt.close()

    # Fig 3: Kauzmann T_K vs T_VFT + Prefactor tau_0 audit + Extrapolation down to T=0.80
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))
    # (a) T*s_c vs T down to T=0.80
    for ek in ["sc_calA", "sc_harm", "sc_anh2", "sc_fl"]:
        Ts_k = [ent_table[t]["T"] for t in deep_tags if t in ent_table and not math.isnan(ent_table[t][ek])]
        ys_k = [ent_table[t]["T"] * ent_table[t][ek] for t in deep_tags if t in ent_table and not math.isnan(ent_table[t][ek])]
        ax[0].plot(Ts_k, ys_k, "o-", color=colors[ek], ms=5, label=f"{labels[ek]} ($T_K={kz_fits[ek]['TK_lin']:.2f}$)")
        Tg = np.linspace(kz_fits[ek]["TK_lin"], 1.35, 50)
        ax[0].plot(Tg, kz_fits[ek]["slope_lin"] * (Tg - kz_fits[ek]["TK_lin"]), "--", color=colors[ek], lw=1.1, alpha=0.7)
    ax[0].axvline(dyn_fits["VFT"]["T0"], color="k", ls=":", lw=1.6, label=rf"$T_{{\rm VFT}} = {dyn_fits['VFT']['T0']:.2f}\pm{dyn_fits['VFT']['T0_se']:.2f}$")
    ax[0].axhline(0, color="k", lw=0.8)
    ax[0].set_xlim(0.2, 1.35); ax[0].set_ylim(-0.2, 5.5)
    ax[0].set_xlabel(r"$T$"); ax[0].set_ylabel(r"$T s_c(T)$")
    ax[0].set_title(r"(a) Kauzmann Extrapolation $T_K$ vs. Dynamic $T_{\rm VFT}$")
    ax[0].legend(fontsize=7.5, loc="upper left")

    # (b) Deep-T AG plot extending down to T=0.80 with Parabolic vs Arrhenius lower bound
    Ts_deep_fl = np.array([ent_table[t]["T"] for t in deep_tags if t in ent_table and not math.isnan(ent_table[t]["sc_fl"])])
    x_fl = np.array([1.0 / (ent_table[t]["T"] * ent_table[t]["sc_fl"]) for t in deep_tags if t in ent_table and not math.isnan(ent_table[t]["sc_fl"])])
    # Direct MD points
    m_dir = np.array([round(T, 2) in simon_ta for T in Ts_deep_fl])
    ax[1].plot(x_fl[m_dir], [math.log(simon_ta[round(T, 2)]) for T in Ts_deep_fl[m_dir]], "ro-", ms=6, label=r"Direct MD $\tau_\alpha$ ($T \geq 0.95$)")
    # Parabolic & Arrhenius lower bound for T < 0.95
    bp = dyn_fits["Parabolic"]
    l_para = bp["ln_tau0"] + (bp["J"]**2) * (1.0 / Ts_deep_fl - 1.0 / bp["Tp"])**2
    # Conservative Arrhenius lower bound from T=0.95 using local E_app(0.95)
    E_arr = (math.log(simon_ta[0.95]) - math.log(simon_ta[1.00])) / (1.0/0.95 - 1.0/1.00)
    l_arr = math.log(simon_ta[0.95]) + E_arr * (1.0 / Ts_deep_fl - 1.0 / 0.95)
    m_ext_t = Ts_deep_fl < 0.95
    ax[1].plot(x_fl[m_ext_t], l_para[m_ext_t], "b^--", ms=6, label=r"Parabolic ext. ($T\in[0.80,0.90]$)")
    ax[1].plot(x_fl[m_ext_t], l_arr[m_ext_t], "gv:", ms=6, label=r"Arrhenius lower bound ($T\in[0.80,0.90]$)")
    # Linear AG line fitted on direct [0.95, 1.30]
    m_lin_fl = all_fits.get("deep_FL_window_tau_a_T1p30_0p95", {}).get("sc_fl", {}).get("linear_AG")
    if m_lin_fl:
        xg = np.linspace(x_fl.min(), x_fl.max(), 50)
        ax[1].plot(xg, m_lin_fl["ln_tau0"] + m_lin_fl["C"] * xg, "k--", lw=1.2, label=r"Linear AG fit on $[0.95, 1.30]$")
    ax[1].set_xlabel(r"$1 / (T s_c^{\rm FL})$"); ax[1].set_ylabel(r"$\ln \tau_\alpha$")
    ax[1].set_title(r"(b) Deep-$T$ Trajectory to $T=0.80\approx T_g$ (Exact $s_c^{\rm FL}$)")
    ax[1].legend(fontsize=7.5, loc="upper left")

    # (c) Extrapolated prefactor ln(tau_0) audit across models
    pf_names, pf_vals = [], []
    for sname, ek, pref in [
        ("direct_MD_ext_tau_a_T1p60_0p95", "sc_anh2", "Broad\n[0.95-1.60]\ns_c^anh2"),
        ("deep_FL_window_tau_a_T1p30_0p95", "sc_fl", "Deep\n[0.95-1.30]\ns_c^FL"),
    ]:
        m = all_fits.get(sname, {}).get(ek)
        if m:
            pf_names += [f"Lin AG\n({pref.splitlines()[0]})", f"Gen-AG\n({pref.splitlines()[0]})", f"RFOT\n({pref.splitlines()[0]})"]
            pf_vals += [m["linear_AG"]["ln_tau0"], m["gen_AG_TS_a"]["ln_tau0"], m["rfot_T_Sa"]["ln_tau0"]]
    ax[2].bar(np.arange(len(pf_names)), pf_vals, color=["#7f7f7f", "#d62728", "#1f77b4"] * 2, alpha=0.8)
    ax[2].axhspan(math.log(0.1), math.log(1.4), color="green", alpha=0.22, label=r"Physical $\tau_{\rm vib}$ to $\tau_o$ $[0.1, 1.4]$")
    ax[2].axhline(0, color="k", lw=0.7, alpha=0.5)
    ax[2].set_xticks(np.arange(len(pf_names))); ax[2].set_xticklabels(pf_names, fontsize=8)
    ax[2].set_ylabel(r"Extrapolated $\ln \tau_0$")
    ax[2].set_title(r"(c) Prefactor $\tau_0$ Audit ($s_c^{\rm anh,M2}$ Broad vs $s_c^{\rm FL}$ Deep)")
    ax[2].legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("figures/fig3_kauzmann_vft_prefactor.png", bbox_inches="tight")
    plt.close()

    # Fig 4: Convergence & Diagnostics (FL integrand kappa*Delta(kappa), FL convergence, Finite-size)
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))
    for tag, col in [("T1p30", "#ff7f0e"), ("T1p15", "#2ca02c"), ("T1p00", "#1f77b4"), ("T0p90", "#9467bd"), ("T0p80", "#d62728")]:
        if tag in fl:
            kps = fl[tag]["kps"]
            ax[0].semilogx([k["kappa"] for k in kps], [k["kD"] for k in kps], "o-", color=col, ms=4, label=f"$T={ent_table[tag]['T']:.2f}$ ($C_2={fl[tag]['c2_kmin']:.2f}$)")
    ax[0].set_xlabel(r"Tether spring constant $\kappa$"); ax[0].set_ylabel(r"$\kappa \Delta(\kappa)$")
    ax[0].set_title(r"(a) Frenkel-Ladd Integrand & $\kappa\to 0$ Plateau")
    ax[0].legend(fontsize=8)

    # (b) FL convergence checks at T=1.00
    ck_keys = [k for k in ["nk12_T1p00", "nk16_T1p00", "nk24_T1p00", "kmin0p02_T1p00", "kmin0p15_T1p00", "isref_T1p00"] if k in conv]
    if ck_keys:
        yv = [conv[k]["bf_glass"] - st["T1p00"]["bf_tot"] for k in ck_keys]
        ye = [conv[k]["bf_glass_se"] for k in ck_keys]
        ax[1].errorbar(np.arange(len(ck_keys)), yv, yerr=ye, fmt="s", color="#1f77b4", capsize=4, ms=6)
        ax[1].axhline(yv[1] if len(yv)>1 else yv[0], color="r", ls="--", lw=1)
        ax[1].set_xticks(np.arange(len(ck_keys)))
        ax[1].set_xticklabels([k.replace("_T1p00", "") for k in ck_keys], rotation=20, fontsize=8)
        ax[1].set_ylabel(r"$s_c^{\rm FL}(T=1.00)$ ($k_B$/mol)")
        ax[1].set_title(r"(b) FL Quadrature, $k_{\min}$, & IS-Ref Convergence")

    # (c) System-size convergence (M=128, 256, 500, 1000)
    Ms_p = [int(m) for m in ["128", "256", "500", "1000"] if m in fss and "T1p00" in fss[m]]
    if Ms_p:
        u_vals = [fss[str(m)]["T1p00"]["u_tot"] for m in Ms_p]
        u_errs = [fss[str(m)]["T1p00"]["u_se"] for m in Ms_p]
        ax[2].errorbar(Ms_p, u_vals, yerr=u_errs, fmt="ko-", capsize=4, label=r"$u_{\rm eq}(T=1.00)$")
        sh_Ms = [m for m in Ms_p if "s_harm" in fss[str(m)]["T1p00"]]
        if sh_Ms:
            ax2r = ax[2].twinx()
            ax2r.errorbar(sh_Ms, [fss[str(m)]["T1p00"]["s_harm"] for m in sh_Ms],
                          yerr=[fss[str(m)]["T1p00"]["s_harm_se"] for m in sh_Ms],
                          fmt="b^--", capsize=4, label=r"$s_{\rm harm}(T=1.00)$")
            ax2r.set_ylabel(r"$s_{\rm harm}(T=1.00)$ ($k_B$/mol)", color="b")
        ax[2].set_xscale("log")
        ax[2].set_xlabel(r"Number of molecules $M$"); ax[2].set_ylabel(r"$u_{\rm eq}(T=1.00)$ ($\epsilon$/mol)")
        ax[2].set_title(r"(c) System-Size Convergence ($M=128$ to $500$)")
    plt.tight_layout()
    plt.savefig("figures/fig4_convergence_audit.png", bbox_inches="tight")
    plt.close()
    print("Generated all 4 figures in figures/!")


if __name__ == "__main__":
    main()
