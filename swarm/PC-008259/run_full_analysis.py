#!/usr/bin/env python3
"""Master end-to-end analysis and figure generator for PC-008259:
  Origin of departures from Adam-Gibbs scaling in a single-component fragile molecular glass former
  (Simon, Barrat, Berthier PRX 16, 011035, 2026 triangular WCA+FENE model).

Reads all simulation outputs in data/, performs exact thermodynamic integration,
cross-checks cycle closure & convergence tables, computes the physical configurational
entropy estimators (residual-anchored frozen-glass heat-capacity proxy, harmonic PEL,
anharmonic PEL M1 & M2, and exact Frenkel-Ladd TI) with bootstrap/MC error propagation,
fits linear AG vs generalized AG (T*S_c)^(-a) vs RFOT 1/(T*S_c^alpha) across multiple
temperature windows and relaxation observables (tau_alpha, tau_2, tau_cm, and
translational diffusion D_t), audits prefactor lower-bound sensitivity, 2D (ln tau_0, a)
profile chi^2, empirical MCT power-law determination and window sensitivity, Mossa et al.
(2002) rigid LW-OTP comparison, and T_K vs T_VFT, saves master_results.json, and
generates 6 publication figures in figures/.
"""
import os
import json
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import least_squares

from check_cycle import integrate_eos
from analyze_ag import (
    load_eq_summary,
    compute_isochoric_stotal,
    load_pel,
    load_fl,
    load_md_timescales,
    fit_ag_models,
    prefactor_bound_sweep,
    profile_chi2_ln_tau0,
    fit_mossa2002_isochores,
    elastic_and_entropic_rfot_diagnostics,
    mct_window_sensitivity,
)


def compute_calorimetric_proxy(st_dict, cal_cool_file, cal_heat_file, T_anchor=0.80, s_anchor=0.0):
    """Residual-anchored frozen-glass heat-capacity proxy:
      s_exc^cal(T) = s_anchor + int_{T_anchor}^T (cV_liq(T') - cV_glass(T')) / T' dT'
                   = s_anchor + [s_tot(T) - s_tot(T_anchor)] - [s_glass^cal(T) - s_glass^cal(T_anchor)],
    where s_glass^cal(T) is obtained by integrating the frozen nonequilibrium glass u_glass(T)
    (plus kinetic 4.5*ln(T/T_anchor)), anchored to the independently measured residual entropy
    s_anchor = s_c^FL(T_anchor). This isolates the effect of replacing equilibrium basin vibrational
    entropy with a fixed frozen-glass heat capacity; because no crystal phase is known for this
    model, we do not construct a liquid-minus-crystal excess entropy or an unshifted zero-at-T_g proxy.
    """
    dc = np.loadtxt(cal_cool_file)
    dh = np.loadtxt(cal_heat_file)
    T_all = np.concatenate([dc[::-1, 0], dh[1:, 0]])
    u_all = np.concatenate([dc[::-1, 1], dh[1:, 1]])
    c2_all = np.concatenate([dc[::-1, 4], dh[1:, 4]])
    frozen = (c2_all > 0.85) & (T_all <= 1.25)
    Tf, uf = T_all[frozen], u_all[frozen]
    coef = np.polyfit(Tf, uf, 3)  # [c3, c2, c1, u0]
    c3, c2, c1, u0 = coef

    def s_glass_cal_diff(T, Ta):
        return (4.5 + c1) * math.log(T / Ta) + 2.0 * c2 * (T - Ta) + 1.5 * c3 * (T**2 - Ta**2)

    s_tot_anchor = st_dict["T0p80"]["s_tot"]
    out = {}
    for tag, x in st_dict.items():
        T = x["T"]
        ds_liq = x["s_tot"] - s_tot_anchor
        ds_gl = s_glass_cal_diff(T, T_anchor)
        out[tag] = {
            "T": T,
            "s_cal": s_anchor + (ds_liq - ds_gl),
            "cV_glass_fit": 4.5 + c1 + 2.0 * c2 * T + 3.0 * c3 * T**2,
        }
    return out, {"poly_deg3": [float(c3), float(c2), float(c1), float(u0)], "n_frozen_pts": int(np.sum(frozen))}


def fit_kauzmann(Ts, scs, ses):
    """Fit T*s_c(T) = K_T * (T/T_K - 1) [linear] and A*(T - T_K) + B*(T - T_K)^2 [quadratic, Ozawa 2019]."""
    Ts = np.asarray(Ts, dtype=float)
    y = Ts * np.asarray(scs, dtype=float)
    ye = Ts * np.maximum(np.asarray(ses, dtype=float), 0.01)
    w = 1.0 / ye
    X1 = np.column_stack([Ts, np.ones(len(Ts))])
    p1, *_ = np.linalg.lstsq(X1 * w[:, None], y * w, rcond=None)
    TK_lin = -p1[1] / p1[0]
    KT_lin = -p1[1]
    rng = np.random.default_rng(77)
    tks = []
    for _ in range(500):
        ys = y + rng.normal(0.0, ye)
        ps, *_ = np.linalg.lstsq(X1 * w[:, None], ys * w, rcond=None)
        if ps[0] > 0:
            tks.append(-ps[1] / ps[0])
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
    """Fit VFT ln(tau) = b0 + B/(T - T0) and Parabolic ln(tau) = b0 + J^2*(1/T - 1/Tp)^2."""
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
    eos5_file = "data/eos/eos_M256_T5_fixed.dat"
    eos3_file = "data/eos/eos_M256_T3_fixed.dat"
    print(f"Using EOS files: {eos5_file}, {eos3_file}")

    rows = load_eq_summary("data/iso256/summary.dat")
    st, ref5 = compute_isochoric_stotal(eos5_file, rows, 256, 5.0)
    ref3 = integrate_eos(eos3_file, 256, 3.0)
    cycle_err_bf = st["T3p00"]["bf_tot"] - ref3["bf_tot"]
    cycle_err_s = st["T3p00"]["s_tot"] - ref3["s_tot"]
    print(f"Cycle closure at T=3.0, rho=1.2: d(bf_tot)={cycle_err_bf:+.5f}, d(s_tot)={cycle_err_s:+.5f} kB/mol")

    pel_tags = ["T1p80","T1p60","T1p40","T1p30","T1p25","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95","T0p90","T0p85","T0p80"]
    pel = {tag: load_pel(f"data/pel/pel_iso256_{tag}.dat") for tag in pel_tags if os.path.exists(f"data/pel/pel_iso256_{tag}.dat")}
    fl = {tag: load_fl(f"data/fl/fl_iso256_{tag}.dat") for tag in pel_tags if os.path.exists(f"data/fl/fl_iso256_{tag}.dat")}

    # Fit Anharmonic Method 1 polynomial: u_anh1(T) = u_eq(T) - u_IS(T) - (3N-3)/(2M)*T = c2*T^2 + c3*T^3
    u_har_coef = 0.5 * (3 * 768 - 3) / 256.0
    Ts_m1 = np.array([st[t]["T"] for t in pel_tags if t in pel])
    uanh_m1 = np.array([(st[t]["u_tot"] - pel[t]["u_is"]) - u_har_coef * st[t]["T"] for t in pel_tags if t in pel])
    m_m1 = Ts_m1 <= 1.60
    X_m1 = np.column_stack([Ts_m1[m_m1]**2, Ts_m1[m_m1]**3])
    coef_m1, *_ = np.linalg.lstsq(X_m1, uanh_m1[m_m1], rcond=None)
    print(f"Anharmonic Method 1 fit (T<=1.60): u_anh1 = {coef_m1[0]:+.5f}*T^2 + {coef_m1[1]:+.5f}*T^3")

    # Residual-anchored frozen-glass calorimetric proxy
    s_fl_anchor = fl["T0p80"]["bf_glass"] - st["T0p80"]["bf_tot"]
    cal_dict, cal_meta = compute_calorimetric_proxy(
        st, "data/cal/cal_cool_T0p80.dat", "data/cal/cal_heat_T0p80.dat", T_anchor=0.80, s_anchor=s_fl_anchor
    )

    # Assemble master entropy table per temperature
    ent_table = {}
    print("\n=== MASTER ENTROPY TABLE (M=256, rho=1.2, kB/mol) ===")
    print("  T    s_tot    s_harm  s_intra  s_anhM1  s_anhM2  s_glFL  |  sc_cal   sc_harm  sc_anh1  sc_anh2   sc_FL    se_FL   c2_FL")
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
        sc_cal = cal_dict[tag]["s_cal"]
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
            "sc_cal": sc_cal,
            "sc_harm": sc_harm, "sc_harm_se": sc_harm_se,
            "sc_anh1": sc_anh1, "sc_anh2": sc_anh2, "sc_anh2_se": sc_anh2_se,
            "sc_fl": sc_fl, "sc_fl_se": sc_fl_se,
            "n_neg_max": p["n_neg_max"],
        }
        print(f" {T:4.2f} {x['s_tot']:7.3f} {p['s_harm']:8.3f} {p['s_harm_intra']:8.3f} {s_anh1:8.3f} {s_anh2:8.3f} {s_gl_fl:7.3f} |"
              f" {sc_cal:8.3f} {sc_harm:8.3f} {sc_anh1:8.3f} {sc_anh2:8.3f} {sc_fl:7.3f}  {sc_fl_se:6.3f}  {c2_fl:6.3f}")

    # Direct MD validation & Stokes-Einstein products
    simon_ref = json.load(open("simon2026_fig5_ref.json"))
    simon_ta = {round(p[1], 2): p[3] for p in simon_ref["md_tau_alpha"]}
    simon_t2 = {round(p[1], 2): p[3] for p in simon_ref["md_tau_2"]}
    simon_tcm = {round(p[1], 2): p[3] for p in simon_ref["md_tau_cm"]}

    md_ours = {}
    print("\n=== DIRECT MD RELAXATION TIMES & BENCHMARK VS SIMON ET AL. PRX 2026 ===")
    print("  Tag        T     tau_a(ours)  tau_a(S26)  ratio |  tau_2(ours)  tau_2(S26)  ratio |   D_t(ours)   D_t*tau_2")
    md_specs = [
        ("T2p50", 2.50, "data/md/md_iso256_T2p50.dat"),
        ("T2p10", 2.10, "data/md/md_iso256_T2p10.dat"),
        ("T1p80", 1.80, "data/md/md_iso256_T1p80.dat"),
        ("T1p60", 1.60, "data/md/md_iso256_T1p60.dat"),
        ("T1p60_n12", 1.60, "data/md/md_iso256_T1p60_n12.dat"),
        ("T1p50", 1.50, "data/md/md_iso256_T1p50.dat"),
        ("T1p40", 1.40, "data/md/md_iso256_T1p40.dat"),
        ("T1p30", 1.30, "data/md/md_iso256_T1p30.dat"),
        ("T1p25", 1.25, "data/md/md_iso256_T1p25.dat"),
        ("T1p20", 1.20, "data/md/md_iso256_T1p20.dat"),
    ]
    for tag, T, fn in md_specs:
        if not os.path.exists(fn):
            continue
        m = load_md_timescales(fn)
        Tr = round(T, 2)
        sa = simon_ta.get(Tr, float("nan"))
        s2 = simon_t2.get(Tr, float("nan"))
        md_ours[tag] = {
            "T": T, "tau_a": m["tau_a"], "tau_a_seln": m["tau_a_seln"],
            "tau_2": m["tau_2"], "tau_2_seln": m["tau_2_seln"],
            "tau_cm": m["tau_cm"], "tau_cm_seln": m["tau_cm_seln"],
            "D_t": m["D_t"], "D_t_seln": m["D_t_seln"],
            "D_tau_a": m["D_t"] * m["tau_a"] if (not math.isnan(m["D_t"]) and not math.isnan(m["tau_a"])) else float("nan"),
            "D_tau_2": m["D_t"] * m["tau_2"] if (not math.isnan(m["D_t"]) and not math.isnan(m["tau_2"])) else float("nan"),
            "n_traj": m["n_traj"], "tmax": m["tmax"],
            "simon_tau_a": sa, "simon_tau_2": s2,
        }
        ra = m["tau_a"] / sa if (not math.isnan(sa) and not math.isnan(m["tau_a"])) else float("nan")
        r2 = m["tau_2"] / s2 if (not math.isnan(s2) and not math.isnan(m["tau_2"])) else float("nan")
        print(f" {tag:9s} {T:4.2f} {m['tau_a']:11.2f} {sa:11.2f} {ra:6.3f} | {m['tau_2']:11.2f} {s2:11.2f} {r2:6.3f} | {m['D_t']:10.3e}  {md_ours[tag]['D_tau_2']:9.4f}")

    # Helper to extract (T, sc, sc_se, ln_tau)
    def get_xy(tags_sub, ek, sek, tau_map):
        Ts, scs, ses, lts = [], [], [], []
        for tag in tags_sub:
            if tag not in ent_table: continue
            et = ent_table[tag]
            v = et[ek]
            T = et["T"]; Tr = round(T, 2)
            if Tr not in tau_map or math.isnan(v) or v <= 0.05: continue
            Ts.append(T); scs.append(v)
            ses.append(max(0.01, et[sek] if not math.isnan(et[sek]) else 0.03))
            lts.append(math.log(tau_map[Tr]))
        return np.array(Ts), np.array(scs), np.array(ses), np.array(lts)

    # Fit suites (n_mc=250 for well-converged error bars)
    broad_tags = ["T1p60","T1p40","T1p30","T1p25","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95"]
    fl_tags = ["T1p30","T1p25","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95"]
    est_broad = [("sc_cal","sc_harm_se"), ("sc_harm","sc_harm_se"), ("sc_anh1","sc_harm_se"), ("sc_anh2","sc_anh2_se")]
    est_deep = est_broad + [("sc_fl","sc_fl_se")]

    all_fits = {}
    def run_suite(suite_name, tags_sub, tau_map, est_list, n_mc=150):
        res_suite = {}
        for ek, sek in est_list:
            Ts, scs, ses, lts = get_xy(tags_sub, ek, sek, tau_map)
            if len(Ts) >= 5:
                res_suite[ek] = fit_ag_models(Ts, scs, ses, lts, np.full_like(lts, 0.05), n_mc=n_mc)
        all_fits[suite_name] = res_suite
        print(f"\n=== FIT SUITE: {suite_name} ===")
        for ek, m in res_suite.items():
            print(f"  {ek:8s} (n={m['n_pts']:2d}): Lin c2r={m['linear_AG']['chi2_red']:6.2f} rmse={m['linear_AG']['rmse_ln']:.3f} lnt0={m['linear_AG']['ln_tau0']:6.2f} AICc={m['linear_AG']['AICc']:6.2f} | "
                  f"Gen a={m['gen_AG_TS_a']['a']:.2f}+/-{m['gen_AG_TS_a']['a_se']:.2f} c2r={m['gen_AG_TS_a']['chi2_red']:5.2f} rmse={m['gen_AG_TS_a']['rmse_ln']:.3f} lnt0={m['gen_AG_TS_a']['ln_tau0']:6.2f} AICc={m['gen_AG_TS_a']['AICc']:5.2f} (F={m['F_gen_vs_lin']:5.2f}, p={m['p_gen_vs_lin']:.4f}) | "
                  f"RFOT al={m['rfot_T_Sa']['alpha']:.2f}+/-{m['rfot_T_Sa']['alpha_se']:.2f} c2r={m['rfot_T_Sa']['chi2_red']:5.2f}")

    run_suite("broad_tau_a_T1p60_0p95", broad_tags, simon_ta, est_broad)
    run_suite("broad_tau_2_T1p60_1p00", broad_tags, simon_t2, est_broad)
    run_suite("broad_tau_cm_T1p60_1p00", broad_tags, simon_tcm, est_broad)
    run_suite("deep_FL_tau_a_T1p30_0p95", fl_tags, simon_ta, est_deep)
    run_suite("deep_FL_tau_2_T1p30_1p00", fl_tags, simon_t2, est_deep)
    run_suite("deep_FL_tau_cm_T1p30_1p00", fl_tags, simon_tcm, est_deep)

    # Direct translational self-diffusion D_t(T) test using exact Simon et al. (2026) Fig. 8 SE ratios
    # calibrated to our high-T direct MD (D_t * tau_2)^high over T in [1.60, 2.50] (zero interpolation!)
    simon8_ref = json.load(open("simon2026_fig8_se_ref.json"))
    Dtau2_hi = float(np.mean([md_ours[t]["D_tau_2"] for t in ["T2p50", "T2p10", "T1p80", "T1p60"]]))
    invD_map = {round(p["T"], 2): p["tau_2"] / (Dtau2_hi * p["se_ratio"]) for p in simon8_ref["points"]}
    diffusion_fits = {"Dtau2_high_MD": Dtau2_hi, "suites": {}}
    print(f"\n=== DIRECT TRANSLATIONAL DIFFUSION D_t^-1 FITS (Simon Fig. 8 exact points, (D_t*tau_2)^high={Dtau2_hi:.5f}) ===")
    for sname, tlist, est_list in [
        ("broad_invD_T1p60_0p95", ["T1p60","T1p40","T1p30","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95"], est_broad),
        ("broad_invD_T1p60_1p00", ["T1p60","T1p40","T1p30","T1p20","T1p15","T1p10","T1p05","T1p00"], est_broad),
        ("deep_FL_invD_T1p30_0p95", ["T1p30","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95"], est_deep),
        ("deep_FL_invD_T1p30_1p00", ["T1p30","T1p20","T1p15","T1p10","T1p05","T1p00"], est_deep),
    ]:
        sub = {}
        for ek, sek in est_list:
            Ts, scs, ses, lts = get_xy(tlist, ek, sek, invD_map)
            m = fit_ag_models(Ts, scs, ses, lts, np.full_like(lts, 0.06), n_mc=150)
            m["decades"] = float((lts[-1] - lts[0]) / math.log(10.0))
            m["linear_AG"]["D0"] = math.exp(-m["linear_AG"]["ln_tau0"])
            m["gen_AG_TS_a"]["D0"] = math.exp(-m["gen_AG_TS_a"]["ln_tau0"])
            sub[ek] = m
        diffusion_fits["suites"][sname] = sub
        print(f"  [{sname}]")
        for ek, m in sub.items():
            lin = m["linear_AG"]; gen = m["gen_AG_TS_a"]
            print(f"    {ek:7s} (n={m['n_pts']}, {m['decades']:.2f} dec): Lin c2r={lin['chi2_red']:5.2f} rmse={lin['rmse_ln']:.3f} D0={lin['D0']:.2e} | "
                  f"Gen a={gen['a']:.2f}+/-{gen['a_se']:.2f} c2r={gen['chi2_red']:4.2f} rmse={gen['rmse_ln']:.3f} D0={gen['D0']:.2e} (p={m['p_gen_vs_lin']:.4f})")

    # Comparative refit of Mossa et al. (PRE 65, 041205, 2002) Fig. 15 across all 5 rigid LW-OTP isochores
    mossa_ref = json.load(open("mossa2002_fig15_ref.json"))
    mossa_comp = fit_mossa2002_isochores(mossa_ref)
    print("\n=== MOSSA ET AL. (PRE 65, 041205, 2002) FIG. 15 COMPARATIVE REFIT (5 LW-OTP ISOCHORES) ===")
    for k, v in mossa_comp.items():
        ap = v["all_points"]; dh = v["drop_high_T"]; mc_c = v["mct_cutoff_check"]
        print(f"  {k} (rho={v['rho_g_cm3']:.3f}, Tmin/Tc={v['T_min_over_Tc']:.3f}, {ap['decades']:.2f} dec): "
              f"Lin rms={ap['lin_rmse_dec']:.3f} dec D0={ap['lin_D0_cm2_s']:.2e} cm2/s | "
              f"Gen a={ap['gen_a']:.2f} (drop hi-T: {dh['gen_a']:.2f}) rms={ap['gen_rmse_dec']:.3f} dec (p={ap['p_gen_vs_lin']:.4f}) | "
              f"MCT shift(all pts)={mc_c['all_points']['shift_from_pub_K']:+.1f} K (Tmin/Tc->{mc_c['all_points']['T_min_over_Tc']:.2f})")

    # Profile chi^2(ln tau_0) ridge comparison: Deep FL [0.95, 1.30] vs Broad anh2 [0.95, 1.60]
    profile_chi2 = {}
    ln_grid = np.linspace(-14.0, math.log(1.4), 75)
    for key, tlist, ek, sek in [
        ("deep_sc_fl", fl_tags, "sc_fl", "sc_fl_se"),
        ("broad_sc_anh2", broad_tags, "sc_anh2", "sc_anh2_se"),
    ]:
        Ts, scs, ses, lts = get_xy(tlist, ek, sek, simon_ta)
        profile_chi2[key] = profile_chi2_ln_tau0(Ts, scs, ses, lts, lntau_se=0.05, ln_tau0_grid=ln_grid)
    print("\n=== PROFILE CHI^2(ln tau_0) SUMMARY ===")
    for key, pr in profile_chi2.items():
        print(f"  {key}: chi2_min={pr['chi2_min']:.2f} at a={pr['best_a']:.3f}, ln_tau0={pr['best_ln_tau0']:.2f} (tau0={pr['best_tau0']:.2e})")
        for target_t0 in [3.4e-6, 1e-4, 1e-3, 1e-2, 0.1, 0.23, 0.5, 1.0, 1.4]:
            pt = min(pr["points"], key=lambda p: abs(p["ln_tau0"] - math.log(target_t0)))
            print(f"    tau0~{pt['tau0']:8.2e}: a_opt={pt['a_opt']:.2f}, dchi2_gen={pt['dchi2_gen']:+6.2f}, dchi2_lin={pt['dchi2_lin']:+8.2f}")

    # Temperature-window sensitivity sweep & local slope d(ln tau_a)/d(1/(T s_c))
    window_sweep = {}
    print("\n=== TEMPERATURE-WINDOW SENSITIVITY SWEEP (tau_alpha, unconstrained weighted) ===")
    for wname, tlist, elist in [
        ("T0p95_1p60", broad_tags, [("sc_harm","sc_harm_se"), ("sc_anh2","sc_anh2_se")]),
        ("T0p95_1p40", broad_tags[1:], [("sc_harm","sc_harm_se"), ("sc_anh2","sc_anh2_se")]),
        ("T0p95_1p30", fl_tags, [("sc_harm","sc_harm_se"), ("sc_anh2","sc_anh2_se"), ("sc_fl","sc_fl_se")]),
        ("T0p95_1p25", fl_tags[1:], [("sc_harm","sc_harm_se"), ("sc_anh2","sc_anh2_se"), ("sc_fl","sc_fl_se")]),
        ("T0p95_1p20", fl_tags[2:], [("sc_harm","sc_harm_se"), ("sc_anh2","sc_anh2_se"), ("sc_fl","sc_fl_se")]),
        ("T0p95_1p15", fl_tags[3:], [("sc_harm","sc_harm_se"), ("sc_anh2","sc_anh2_se"), ("sc_fl","sc_fl_se")]),
        ("T1p10_1p60", ["T1p60","T1p40","T1p30","T1p25","T1p20","T1p15","T1p10"], [("sc_harm","sc_harm_se"), ("sc_anh2","sc_anh2_se")]),
        ("T1p20_1p60", ["T1p60","T1p40","T1p30","T1p25","T1p20"], [("sc_harm","sc_harm_se"), ("sc_anh2","sc_anh2_se")]),
    ]:
        window_sweep[wname] = {}
        for ek, sek in elist:
            Ts, scs, ses, lts = get_xy(tlist, ek, sek, simon_ta)
            m = fit_ag_models(Ts, scs, ses, lts, np.full_like(lts, 0.05), n_mc=150)
            window_sweep[wname][ek] = m
            print(f"  {wname:10s} {ek:7s} (n={m['n_pts']}): Lin c2r={m['linear_AG']['chi2_red']:5.2f} lnt0={m['linear_AG']['ln_tau0']:6.2f} AICc={m['linear_AG']['AICc']:6.2f} | "
                  f"Gen a={m['gen_AG_TS_a']['a']:.2f}+/-{m['gen_AG_TS_a']['a_se']:.2f} c2r={m['gen_AG_TS_a']['chi2_red']:5.2f} lnt0={m['gen_AG_TS_a']['ln_tau0']:6.2f} AICc={m['gen_AG_TS_a']['AICc']:5.2f} (p={m['p_gen_vs_lin']:.4f})")

    local_slopes = {}
    for ek, sek, tlist in [("sc_anh2","sc_anh2_se",broad_tags), ("sc_fl","sc_fl_se",fl_tags)]:
        Ts, scs, _, lts = get_xy(tlist, ek, sek, simon_ta)
        xs = 1.0 / (Ts * scs)
        invT = 1.0 / Ts
        seg_list = []
        for i in range(len(Ts) - 1):
            db = invT[i+1] - invT[i]
            e_app = (lts[i+1] - lts[i]) / db
            t_fac = (xs[i+1] - xs[i]) / db
            seg_list.append({
                "T_hi": float(Ts[i]), "T_lo": float(Ts[i+1]),
                "x_mid": float(0.5*(xs[i]+xs[i+1])),
                "E_app": float(e_app),
                "thermo_fac": float(t_fac),
                "slope": float((lts[i+1]-lts[i])/(xs[i+1]-xs[i])),
            })
        local_slopes[ek] = seg_list
        if ek == "sc_anh2" and len(Ts) >= 8:
            e_hi = float(np.polyfit(invT[:4], lts[:4], 1)[0])
            e_lo = float(np.polyfit(invT[-4:], lts[-4:], 1)[0])
            tf_hi = float(np.polyfit(invT[:4], xs[:4], 1)[0])
            tf_lo = float(np.polyfit(invT[-4:], xs[-4:], 1)[0])
            ag_hi = float(np.polyfit(xs[:4], lts[:4], 1)[0])
            ag_lo = float(np.polyfit(xs[-4:], lts[-4:], 1)[0])
            local_slopes["kinetic_vs_thermo_tau_a"] = {
                "E_hi": e_hi, "E_lo": e_lo, "E_ratio": e_lo / e_hi,
                "tf_hi": tf_hi, "tf_lo": tf_lo, "tf_ratio": tf_lo / tf_hi,
                "ag_hi": ag_hi, "ag_lo": ag_lo, "ag_ratio": ag_lo / ag_hi,
            }
            print(f"\n=== KINETIC vs THERMODYNAMIC DECOMPOSITION (tau_a, sc_anh2 [0.95, 1.60]) ===")
            print(f"  4-pt hi->lo: E_app {e_hi:.1f}->{e_lo:.1f} ({e_lo/e_hi:.2f}x) | d[1/(T s_c)]/d(1/T) {tf_hi:.3f}->{tf_lo:.3f} ({tf_lo/tf_hi:.2f}x) | AG_slope {ag_hi:.1f}->{ag_lo:.1f} ({ag_lo/ag_hi:.2f}x)")

    # Systematic prefactor lower-bound sensitivity audit (weighted & unweighted)
    pref_sensitivity = {}
    grid_ta = (None, 1e-5, 1e-4, 1e-3, 1e-2, 0.03, 0.05, 0.1, 0.2, 0.5)
    grid_t2 = (None, 1e-3, 1e-2, 0.1, 0.5, 1.0)
    grid_invD = (None, 0.01, 0.1, 1.0, 10.0, 50.0)
    fl_d_tags = ["T1p30","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95"]
    print("\n=== PREFACTOR LOWER-BOUND SENSITIVITY AUDIT (tau_0 >= tau0_min; D_0 <= 1/tau0_min) ===")
    for key, tlist, ek, sek, tmap, wflag, grid, tmax in [
        ("deep_sc_fl_weighted", fl_tags, "sc_fl", "sc_fl_se", simon_ta, True, grid_ta, 1.4),
        ("deep_sc_fl_unweighted", fl_tags, "sc_fl", "sc_fl_se", simon_ta, False, grid_ta, 1.4),
        ("deep_sc_anh2_weighted", fl_tags, "sc_anh2", "sc_anh2_se", simon_ta, True, grid_ta, 1.4),
        ("deep_sc_anh2_unweighted", fl_tags, "sc_anh2", "sc_anh2_se", simon_ta, False, grid_ta, 1.4),
        ("broad_sc_anh2_weighted", broad_tags, "sc_anh2", "sc_anh2_se", simon_ta, True, grid_ta, 1.4),
        ("broad_sc_anh2_unweighted", broad_tags, "sc_anh2", "sc_anh2_se", simon_ta, False, grid_ta, 1.4),
        ("deep_tau2_sc_fl_weighted", fl_tags, "sc_fl", "sc_fl_se", simon_t2, True, grid_t2, 10.0),
        ("deep_tau2_sc_anh2_weighted", fl_tags, "sc_anh2", "sc_anh2_se", simon_t2, True, grid_t2, 10.0),
        ("deep_invD_sc_fl_weighted", fl_d_tags, "sc_fl", "sc_fl_se", invD_map, True, grid_invD, 1e4),
        ("below_Tc_T0p95_1p20_sc_fl_weighted", fl_tags[2:], "sc_fl", "sc_fl_se", simon_ta, True, grid_ta, 1.4),
        ("below_Tc_T0p95_1p15_sc_fl_weighted", fl_tags[3:], "sc_fl", "sc_fl_se", simon_ta, True, grid_ta, 1.4),
    ]:
        Ts, scs, ses, lts = get_xy(tlist, ek, sek, tmap)
        se_y = 0.06 if "invD" in key else 0.05
        sw = prefactor_bound_sweep(Ts, scs, ses, lts, lntau_se=se_y, tau0_mins=grid, tau0_max=tmax, weighted=wflag)
        pref_sensitivity[key] = sw
        print(f"  [{key}]")
        for r in sw:
            if r["tau0_min"] in (None, 1e-4, 1e-3, 1e-2, 0.1, 0.2, 1.0, 10.0, 50.0):
                t0s = "free " if r["tau0_min"] is None else f"{r['tau0_min']:.0e}"
                c2l = f"{r['lin']['chi2_red']:6.2f}" if r["lin"]["chi2_red"] is not None else "   -- "
                c2g = f"{r['gen']['chi2_red']:5.2f}" if r["gen"]["chi2_red"] is not None else "  -- "
                print(f"    t0_min={t0s} | Lin lnt0={r['lin']['ln_tau0']:6.2f} c2r={c2l} rmse={r['lin']['rmse_ln']:.3f} | "
                      f"Gen lnt0={r['gen']['ln_tau0']:6.2f} a={r['gen']['a']:.3f} c2r={c2g} rmse={r['gen']['rmse_ln']:.3f} (at_bnd={r['gen']['at_bound']})")

    # Complementary diagnostics: FL thermal cage stiffness G_cage = T / Delta_cage, Elastic-AG, Shoving, & Entropic-RFOT
    cage_table = {}
    for t in ["T1p30","T1p25","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95","T0p90","T0p85","T0p80"]:
        if t in fl:
            kps3 = fl[t]["kps"][:3]
            d_mean = float(np.mean([kp["Delta"] for kp in kps3]))
            d_se = float(np.sqrt(np.mean([kp["Delta_se"] ** 2 for kp in kps3])) / math.sqrt(3.0))
            T_val = ent_table[t]["T"]
            cage_table[t] = {"T": T_val, "Delta_cage": d_mean, "Delta_se": d_se, "G_cage": T_val / d_mean}
    Ts_eb, sc_eb, se_eb, lt_eb = get_xy(broad_tags, "sc_anh2", "sc_anh2_se", simon_ta)
    Ts_ed, sc_ed, se_ed, lt_ed = get_xy(fl_tags, "sc_fl", "sc_fl_se", simon_ta)
    dc_ed = np.array([cage_table[t]["Delta_cage"] for t in fl_tags])
    dc_se_ed = np.array([cage_table[t]["Delta_se"] for t in fl_tags])
    elastic_rfot = elastic_and_entropic_rfot_diagnostics(
        Ts_eb, sc_eb, se_eb, lt_eb, Ts_ed, sc_ed, se_ed, dc_ed, dc_se_ed, lt_ed
    )
    elastic_rfot["cage_stiffness_table"] = cage_table
    print("\n=== COMPLEMENTARY DIAGNOSTICS: ENTROPIC-RFOT & FL CAGE STIFFNESS (G_cage = T/Delta_cage) ===")
    print(f"  G_cage(T=1.30 -> 0.95 -> 0.80) = {cage_table['T1p30']['G_cage']:.2f} -> {cage_table['T0p95']['G_cage']:.2f} (+{(cage_table['T0p95']['G_cage']/cage_table['T1p30']['G_cage']-1)*100:.1f}%) -> {cage_table['T0p80']['G_cage']:.2f} (+{(cage_table['T0p80']['G_cage']/cage_table['T1p30']['G_cage']-1)*100:.1f}%)")
    for dk in ["entropic_rfot_broad_anh2", "entropic_rfot_deep_fl", "shoving_deep_free", "shoving_deep_t0_0p1", "elastic_ag_deep_free", "elastic_ag_deep_t0_0p1"]:
        dv = elastic_rfot[dk]
        print(f"  {dk:26s}: ln_t0={dv['ln_tau0']:6.2f} (t0={dv['tau0']:8.2e}) c2r={dv['chi2_red']:5.2f} rmse={dv['rmse_ln']:.3f} AICc={dv['AICc']:5.1f}")

    # Dynamics VFT & Parabolic fits (direct MD T in [0.95, 1.60] and [0.95, 1.30])
    Ts_s = np.array([ent_table[t]["T"] for t in broad_tags])
    lta_s = np.array([math.log(simon_ta[round(T, 2)]) for T in Ts_s])
    dyn_fits = fit_vft_and_parabolic(Ts_s, lta_s, np.full_like(lta_s, 0.05))
    Ts_sd = np.array([ent_table[t]["T"] for t in fl_tags])
    lta_sd = np.array([math.log(simon_ta[round(T, 2)]) for T in Ts_sd])
    dyn_fits["deep_T0p95_1p30"] = fit_vft_and_parabolic(Ts_sd, lta_sd, np.full_like(lta_sd, 0.05))
    print("\n=== DYNAMICS VFT & PARABOLIC FITS (Direct MD T in [0.95, 1.60] & [0.95, 1.30]) ===")
    print("  VFT [0.95, 1.60]:", dyn_fits["VFT"])
    print("  VFT [0.95, 1.30]:", dyn_fits["deep_T0p95_1p30"]["VFT"])
    print("  Parabolic [0.95, 1.60]:", dyn_fits["Parabolic"])

    # Kauzmann temperature T_K over directly equilibrated T in [0.80, 1.30]
    kz_fits = {}
    print("\n=== KAUZMANN TEMPERATURE T_K (T in [0.80, 1.30]) vs T_VFT ===")
    deep_tags = ["T1p30","T1p25","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95","T0p90","T0p85","T0p80"]
    for ek, sek in [("sc_cal","sc_harm_se"), ("sc_harm","sc_harm_se"), ("sc_anh1","sc_harm_se"), ("sc_anh2","sc_anh2_se"), ("sc_fl","sc_fl_se")]:
        Ts_k = [ent_table[t]["T"] for t in deep_tags if t in ent_table and not math.isnan(ent_table[t][ek])]
        sc_k = [ent_table[t][ek] for t in deep_tags if t in ent_table and not math.isnan(ent_table[t][ek])]
        se_k = [ent_table[t][sek] if not math.isnan(ent_table[t][sek]) else 0.03 for t in deep_tags if t in ent_table and not math.isnan(ent_table[t][ek])]
        kz_fits[ek] = fit_kauzmann(Ts_k, sc_k, se_k)
        k = kz_fits[ek]
        print(f"  {ek:8s}: T_K(lin)={k['TK_lin']:.3f}+/-{k['TK_lin_se']:.3f}  T_K(quad)={k['TK_quad']:.3f}  K_T={k['KT_lin']:.3f}  (vs T_VFT={dyn_fits['VFT']['T0']:.3f}+/-{dyn_fits['VFT']['T0_se']:.3f})")

    # Convergence audits (FL quadrature, kmin, IS-ref, finite-size M=128, 256, 500)
    conv = {}
    for label, fn in [
        ("nk12_T1p00", "data/fl/fl_conv_nk12_T1p00.dat"),
        ("nk16_T1p00", "data/fl/fl_iso256_T1p00.dat"),
        ("nk24_T1p00", "data/fl/fl_conv_nk24_T1p00.dat"),
        ("kmin0p02_T1p00", "data/fl/fl_conv_kmin0p02_T1p00.dat"),
        ("kmin0p15_T1p00", "data/fl/fl_conv_kmin0p15_T1p00.dat"),
        ("isref_T1p00", "data/fl/fl_isref_T1p00.dat"),
        ("M128_T1p00", "data/fl/fl_iso128_T1p00.dat"),
        ("M500_T1p00", "data/fl/fl_iso500_T1p00.dat"),
    ]:
        if os.path.exists(fn):
            f = load_fl(fn)
            sc_v = f["bf_glass"] - st["T1p00"]["bf_tot"]
            conv[label] = {
                "n_cfgs": f["n_cfgs"], "bf_glass": f["bf_glass"], "bf_glass_se": f["bf_glass_se"],
                "sc_fl_T1": sc_v, "sc_fl_T1_se": math.hypot(f["bf_glass_se"], st["T1p00"]["s_tot_se"]),
                "c2_kmin": f["c2_kmin"], "tail_mean": f["tail_mean"],
            }
    print("\n=== FL CONVERGENCE AUDIT (T=1.00) ===")
    for k, v in conv.items():
        print(f"  {k:16s}: bf_glass={v['bf_glass']:.4f}+/-{v['bf_glass_se']:.4f}  sc_fl={v['sc_fl_T1']:.3f}+/-{v['sc_fl_T1_se']:.3f}  c2_kmin={v['c2_kmin']:.3f}  tail={v['tail_mean']:.4f}")

    # Finite-size summary table (M=128, 256, 500)
    fss = {}
    for M, ddir in [(128, "data/iso128"), (256, "data/iso256"), (500, "data/iso500")]:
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
                entry.update({"u_is": pp["u_is"], "s_harm": pp["s_harm"], "s_harm_se": pp["s_harm_se"],
                              "s_harm_intra": pp["s_harm_intra"], "s_harm_inter": pp["s_harm_inter"]})
            ffn = f"data/fl/fl_iso{M}_{tag}.dat"
            if os.path.exists(ffn):
                ff = load_fl(ffn)
                entry.update({"bf_glass": ff["bf_glass"], "bf_glass_se": ff["bf_glass_se"],
                              "s_glass_lowk": ff["s_glass_lowk"]})
            mfn = f"data/md/md_iso{M}_{tag}.dat"
            if os.path.exists(mfn):
                mm = load_md_timescales(mfn)
                entry.update({"tau_a": mm["tau_a"], "tau_2": mm["tau_2"]})
            fss[str(M)][tag] = entry

    # Empirical MCT power-law determination & fit-window sensitivity (Simon et al. PRX 2026 did not report T_c)
    mct_analysis = mct_window_sensitivity(simon_ref, simon8_ref, md_ours=md_ours)
    print("\n=== EMPIRICAL MCT POWER-LAW DETERMINATION & FIT-WINDOW SENSITIVITY ===")
    s_ta_full = mct_analysis["summary"]["tau_alpha_full_Tmin_1p05_1p40"]
    s_ta_int = mct_analysis["summary"]["tau_alpha_intermediate_Tmin_1p20_1p30_Tmax_1p60_2p10"]
    s_dt_int = mct_analysis["summary"]["D_t_intermediate_Tmin_1p20_1p30_Tmax_1p60_2p00"]
    print(f"  tau_alpha full sensitivity (T_min in [1.05, 1.40], T_max in [1.60, 2.50]): "
          f"T_c in [{s_ta_full['Tc_min']:.3f}, {s_ta_full['Tc_max']:.3f}], "
          f"0.95/T_c in [{s_ta_full['ratio_0p95_min']:.3f}, {s_ta_full['ratio_0p95_max']:.3f}]")
    print(f"  tau_alpha intermediate power-law regime (T_min in [1.20, 1.30], T_max in [1.60, 2.10]): "
          f"T_c in [{s_ta_int['Tc_min']:.3f}, {s_ta_int['Tc_max']:.3f}], "
          f"gamma in [{s_ta_int['gamma_min']:.2f}, {s_ta_int['gamma_max']:.2f}], "
          f"max rmse_ln={s_ta_int['rmse_ln_max']:.4f}, "
          f"0.95/T_c in [{s_ta_int['ratio_0p95_min']:.3f}, {s_ta_int['ratio_0p95_max']:.3f}]")
    print(f"  D_t intermediate power-law regime (T_min in [1.20, 1.30], T_max in [1.60, 2.00]): "
          f"T_c in [{s_dt_int['Tc_min']:.3f}, {s_dt_int['Tc_max']:.3f}], "
          f"gamma in [{s_dt_int['gamma_min']:.2f}, {s_dt_int['gamma_max']:.2f}], "
          f"0.95/T_c in [{s_dt_int['ratio_0p95_min']:.3f}, {s_dt_int['ratio_0p95_max']:.3f}]")
    for tk in ("Tmax_1.60", "Tmax_1.75", "Tmax_2.10", "Tmax_2.50"):
        for r in mct_analysis["grid"]["tau_alpha"][tk]:
            if r["T_min_cut"] in (1.05, 1.15, 1.20, 1.25, 1.30, 1.40):
                print(f"    tau_a [{r['T_min_cut']:.2f},{r['T_max_cut']:.2f}] (n={r['n_pts']:2d}, {r['decades']:.2f}d): "
                      f"Tc={r['Tc']:.3f}+/-{r['Tc_se_res']:.3f} (mc+/-{r['Tc_se_mc']:.3f}) "
                      f"gam={r['gamma']:.2f}+/-{r['gamma_se_res']:.2f} rmse={r['rmse_ln']:.4f} 0.95/Tc={r['ratio_0p95_over_Tc']:.3f}")
    gz = mct_analysis["gotze_exponent_check"]
    print(f"  Gotze ideal-MCT bound: gamma_min={gz['gamma_min_ideal_mct']:.3f} (lambda=0.5); b=0.67 -> gamma={gz['b_to_gamma']['b_0.67']['gamma']:.3f}")
    print("  Own direct-MD MCT cross-check:")
    for oname, d_o in mct_analysis["own_md_crosscheck"].items():
        for wk, r in d_o.items():
            print(f"    own {oname:9s} {wk} (n={r['n_pts']}): Tc={r['Tc']:.3f}+/-{r['Tc_se_res']:.3f}, gam={r['gamma']:.2f}+/-{r['gamma_se_res']:.2f}, rmse={r['rmse_ln']:.4f}")

    master = {
        "cycle_closure": {"eos5_file": eos5_file, "eos3_file": eos3_file, "d_bf_tot": cycle_err_bf, "d_s_tot": cycle_err_s, "ref5": ref5, "ref3": ref3},
        "cal_meta": cal_meta,
        "anh_m1_coef": coef_m1.tolist(),
        "entropy_table": ent_table,
        "md_ours": md_ours,
        "mct_analysis": mct_analysis,
        "fits": all_fits,
        "window_sweep": window_sweep,
        "local_slopes": local_slopes,
        "pref_sensitivity": pref_sensitivity,
        "diffusion_fits": diffusion_fits,
        "mossa2002_comparison": mossa_comp,
        "profile_chi2_tau0": profile_chi2,
        "elastic_rfot_diagnostics": elastic_rfot,
        "dyn_fits": dyn_fits,
        "kauzmann": kz_fits,
        "fl_convergence": conv,
        "fss": fss,
    }
    json.dump(master, open("master_results.json", "w"), indent=2)
    print("\nSaved master_results.json!")

    # ============ GENERATE 6 PUBLICATION FIGURES ============
    os.makedirs("figures", exist_ok=True)
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25, "figure.dpi": 150})
    colors = {"sc_cal": "#ff7f0e", "sc_harm": "#1f77b4", "sc_anh2": "#9467bd", "sc_fl": "#d62728"}
    labels = {
        "sc_cal": r"Anchored glass $s_{\rm exc}^{\rm cal}$",
        "sc_harm": r"Harmonic PEL $s_c^{\rm harm}$",
        "sc_anh2": r"Anharmonic PEL $s_c^{\rm anh,M2}$",
        "sc_fl": r"Exact FL $s_c^{\rm FL}$",
    }

    # Fig 1: Validation + Entropy decomposition + Physical Sc estimators
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))
    ax[0].semilogy([p[0] for p in simon_ref["md_tau_alpha"]], [p[3] for p in simon_ref["md_tau_alpha"]], "o-", color="#1f77b4", ms=5, alpha=0.65, label=r"Simon et al. (2026) $\tau_\alpha$")
    ax[0].semilogy([p[0] for p in simon_ref["md_tau_2"]], [p[3] for p in simon_ref["md_tau_2"]], "s-", color="#9467bd", ms=5, alpha=0.65, label=r"Simon et al. (2026) $\tau_2$")
    # Prefer 12-traj T=1.60 if available when plotting direct MD validation points (with 1-sigma bootstrap error bars)
    plot_md_tags = [t for t in ("T2p50", "T2p10", "T1p80", "T1p60_n12", "T1p50", "T1p40", "T1p30", "T1p25", "T1p20") if t in md_ours]
    o_invT = [1.0 / md_ours[t]["T"] for t in plot_md_tags if not math.isnan(md_ours[t]["tau_a"])]
    o_ta = np.array([md_ours[t]["tau_a"] for t in plot_md_tags if not math.isnan(md_ours[t]["tau_a"])])
    o_ta_se = np.array([md_ours[t]["tau_a_seln"] for t in plot_md_tags if not math.isnan(md_ours[t]["tau_a"])])
    o_invT2 = [1.0 / md_ours[t]["T"] for t in plot_md_tags if not math.isnan(md_ours[t]["tau_2"])]
    o_t2 = np.array([md_ours[t]["tau_2"] for t in plot_md_tags if not math.isnan(md_ours[t]["tau_2"])])
    o_t2_se = np.array([md_ours[t]["tau_2_seln"] for t in plot_md_tags if not math.isnan(md_ours[t]["tau_2"])])
    ax[0].errorbar(o_invT, o_ta, yerr=[o_ta * (1.0 - np.exp(-o_ta_se)), o_ta * (np.exp(o_ta_se) - 1.0)],
                   fmt="D", color="#d62728", ms=5.0, capsize=2.5, elinewidth=1.0, zorder=5,
                   label=r"This work MD $\tau_\alpha$ ($M=256$)")
    ax[0].errorbar(o_invT2, o_t2, yerr=[o_t2 * (1.0 - np.exp(-o_t2_se)), o_t2 * (np.exp(o_t2_se) - 1.0)],
                   fmt="^", color="#2ca02c", ms=5.0, capsize=2.5, elinewidth=1.0, zorder=5,
                   label=r"This work MD $\tau_2$ ($M=256$)")
    # Overlay our MCT power-law fit on [1.20, 1.60] and shaded intermediate Tc range [1.09, 1.16]
    mct_120_160 = next(r for r in mct_analysis["grid"]["tau_alpha"]["Tmax_1.60"] if abs(r["T_min_cut"] - 1.20) < 1e-6)
    Tg_mct = np.linspace(1.16, 1.70, 60)
    tau_mct = np.exp(mct_120_160["lnA"] - mct_120_160["gamma"] * np.log(Tg_mct - mct_120_160["Tc"]))
    ax[0].semilogy(1.0 / Tg_mct, tau_mct, "k--", lw=1.2, alpha=0.85,
                   label=rf"MCT fit $[1.20,1.60]$ ($T_c={mct_120_160['Tc']:.2f}$, $\gamma={mct_120_160['gamma']:.2f}$)")
    ax[0].axvspan(1.0 / s_ta_int["Tc_max"], 1.0 / s_ta_int["Tc_min"], color="gray", alpha=0.20,
                  label=rf"Our MCT $T_c\in[{s_ta_int['Tc_min']:.2f},{s_ta_int['Tc_max']:.2f}]$")
    ax[0].axvline(1.0 / 2.10, color="gray", ls=":", lw=1.0, label=r"Onset $T_o\approx 2.1$ (S26)")
    ax[0].set_ylim(0.5, 4e6)
    ax[0].set_xlabel(r"$1/T$"); ax[0].set_ylabel(r"Relaxation time $\tau$")
    ax[0].set_title(r"(a) Direct MD Validation vs. Simon et al. PRX 2026")
    ax[0].legend(fontsize=7.2, loc="upper left", framealpha=0.92)

    Ts_e = [ent_table[t]["T"] for t in pel_tags if t in ent_table]
    Ts_fl = [ent_table[t]["T"] for t in pel_tags if t in ent_table and not math.isnan(ent_table[t]["s_glass_fl"])]
    ax[1].plot(Ts_e, [ent_table[t]["s_tot"] for t in pel_tags], "ko-", ms=4, label=r"$s_{\rm tot}(T)$")
    ax[1].plot(Ts_e, [ent_table[t]["s_harm"] for t in pel_tags], "bs--", ms=4, label=r"$s_{\rm vib}^{\rm harm}$ (total)")
    ax[1].plot(Ts_e, [ent_table[t]["s_harm_intra"] for t in pel_tags], "c^:", ms=4, label=r"$s_{\rm vib}^{\rm intra}$ ($3M$ modes)")
    ax[1].plot(Ts_e, [ent_table[t]["s_harm_inter"] for t in pel_tags], "mv:", ms=4, label=r"$s_{\rm vib}^{\rm inter}$ ($6M-3$ modes)")
    ax[1].plot(Ts_fl, [ent_table[t]["s_glass_fl"] for t in pel_tags if not math.isnan(ent_table[t]["s_glass_fl"])], "rD-", ms=5, label=r"$s_{\rm glass}^{\rm FL}$ (exact TI)")
    ax[1].axhline(0, color="k", lw=0.7, alpha=0.5)
    ax[1].set_xlabel(r"$T$"); ax[1].set_ylabel(r"Entropy per molecule ($k_B$)")
    ax[1].set_title(r"(b) Total, Vibrational (Intra/Inter), & FL Glass Entropy")
    ax[1].legend(fontsize=8, loc="upper left")

    ax[2].plot(Ts_e, [ent_table[t]["sc_cal"] for t in pel_tags], "^--", color="#ff7f0e", ms=4.5, label=r"$s_{\rm exc}^{\rm cal}$ (residual-anchored)")
    ax[2].plot(Ts_e, [ent_table[t]["sc_harm"] for t in pel_tags], "bs-", ms=4.5, label=r"$s_c^{\rm harm}$ (PEL harmonic)")
    ax[2].plot(Ts_e, [ent_table[t]["sc_anh1"] for t in pel_tags], "g.--", ms=5, label=r"$s_c^{\rm anh,M1}$ (global poly)")
    ax[2].plot(Ts_e, [ent_table[t]["sc_anh2"] for t in pel_tags], "m^-", ms=4.5, label=r"$s_c^{\rm anh,M2}$ (in-basin)")
    ax[2].errorbar(Ts_fl, [ent_table[t]["sc_fl"] for t in pel_tags if not math.isnan(ent_table[t]["sc_fl"])],
                   yerr=[ent_table[t]["sc_fl_se"] for t in pel_tags if not math.isnan(ent_table[t]["sc_fl"])],
                   fmt="rD-", ms=5, capsize=3, label=r"$s_c^{\rm FL}$ (exact Frenkel-Ladd)")
    ax[2].set_xlabel(r"$T$"); ax[2].set_ylabel(r"$s_c(T)$ ($k_B$/molecule)")
    ax[2].set_title(r"(c) Configurational Entropy Estimators")
    ax[2].legend(fontsize=8, loc="lower right")
    plt.tight_layout()
    plt.savefig("figures/fig1_validation_and_entropy.png", bbox_inches="tight")
    plt.close()

    # Fig 2: Adam-Gibbs & Window Dependence
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))
    for ek in ["sc_cal", "sc_harm", "sc_anh2", "sc_fl"]:
        tlist = fl_tags if ek == "sc_fl" else broad_tags
        Ts, scs, _, lts = get_xy(tlist, ek, "sc_fl_se" if ek=="sc_fl" else "sc_harm_se", simon_ta)
        xs = 1.0 / (Ts * scs)
        ax[0].plot(xs, lts, "o-", color=colors[ek], ms=5, label=labels[ek])
        if ek == "sc_fl":
            m = all_fits["deep_FL_tau_a_T1p30_0p95"]["sc_fl"]["linear_AG"]
            xg = np.linspace(xs.min(), xs.max(), 50)
            ax[0].plot(xg, m["ln_tau0"] + m["C"] * xg, "k--", lw=1.3, label=r"Free Lin-AG on $s_c^{\rm FL}$ $[0.95,1.30]$")
    # Map our fitted intermediate MCT range Tc in [1.09, 1.16] onto 1/(T s_c^{anh,M2}) and mark FL upper limit T=1.30
    Ts_interp = np.array([ent_table[t]["T"] for t in pel_tags if t in ent_table])[::-1]
    sc_interp = np.array([ent_table[t]["sc_anh2"] for t in pel_tags if t in ent_table])[::-1]
    x_tc_lo = 1.0 / (s_ta_int["Tc_max"] * float(np.interp(s_ta_int["Tc_max"], Ts_interp, sc_interp)))
    x_tc_hi = 1.0 / (s_ta_int["Tc_min"] * float(np.interp(s_ta_int["Tc_min"], Ts_interp, sc_interp)))
    x_fl_max = 1.0 / (1.30 * ent_table["T1p30"]["sc_fl"])
    ax[0].axvspan(x_tc_lo, x_tc_hi, color="gray", alpha=0.20,
                  label=rf"Our MCT $T_c\in[{s_ta_int['Tc_min']:.2f},{s_ta_int['Tc_max']:.2f}]$ ($s_c^{{\rm anh,M2}}$)")
    ax[0].axvline(x_fl_max, color="#d62728", ls=":", lw=1.1, alpha=0.75, label=r"FL upper limit $T=1.30$ ($s_c^{\rm FL}$)")
    ax[0].set_xlabel(r"$1 / (T s_c)$"); ax[0].set_ylabel(r"$\ln \tau_\alpha$")
    ax[0].set_title(r"(a) Linear AG Plot (Direct MD $T\in[0.95, 1.60]$)")
    ax[0].legend(fontsize=7.2, loc="upper left", framealpha=0.92)

    for ek, mk, sname, tlist, tag_txt in [
        ("sc_harm", "s", "broad_tau_a_T1p60_0p95", broad_tags, "Broad"),
        ("sc_anh2", "^", "broad_tau_a_T1p60_0p95", broad_tags, "Broad"),
        ("sc_fl", "D", "deep_FL_tau_a_T1p30_0p95", fl_tags, "Deep"),
    ]:
        m_fit = all_fits[sname][ek]["gen_AG_TS_a"]
        a_fit = m_fit["a"]
        Ts, scs, _, lts = get_xy(tlist, ek, "sc_fl_se" if ek=="sc_fl" else "sc_harm_se", simon_ta)
        xs = (Ts * scs) ** (-a_fit)
        ax[1].plot(xs, lts, mk, color=colors[ek], ms=5.5, label=f"{labels[ek]} ({tag_txt}, $a={a_fit:.2f}$)")
        xg = np.linspace(xs.min(), xs.max(), 50)
        ax[1].plot(xg, m_fit["ln_tau0"] + m_fit["C"] * xg, "-", color=colors[ek], lw=1.3)
    ax[1].set_xlabel(r"$(T s_c)^{-a}$"); ax[1].set_ylabel(r"$\ln \tau_\alpha$")
    ax[1].set_title(r"(b) Unconstrained Gen-AG $\ln\tau_\alpha = \ln\tau_0 + C/(T s_c)^a$")
    ax[1].legend(fontsize=7.5, loc="lower right")

    # (c) Window dependence of unconstrained exponent a (no duplicate bars!)
    w_defs = [
        ("T0p95_1p60", "[0.95, 1.60]"),
        ("T0p95_1p40", "[0.95, 1.40]"),
        ("T0p95_1p30", "[0.95, 1.30]"),
        ("T0p95_1p25", "[0.95, 1.25]"),
        ("T0p95_1p20", "[0.95, 1.20]"),
    ]
    x_pos = np.arange(len(w_defs))
    offsets = {"sc_harm": -0.18, "sc_anh2": 0.0, "sc_fl": +0.18}
    for ek, mk in [("sc_harm", "s"), ("sc_anh2", "^"), ("sc_fl", "D")]:
        xp, yv, ye = [], [], []
        for idx, (wk, _) in enumerate(w_defs):
            if ek in window_sweep[wk]:
                g = window_sweep[wk][ek]["gen_AG_TS_a"]
                xp.append(idx + offsets[ek])
                yv.append(g["a"])
                ye.append(1.96 * g["a_se"])
        ax[2].errorbar(xp, yv, yerr=ye, fmt=mk, color=colors[ek], capsize=3.5, ms=6.0, label=labels[ek])
    ax[2].axhline(1.0, color="k", ls="--", lw=1.2, label="Linear AG ($a=1$)")
    ax[2].set_ylim(-0.55, 2.55)
    ax[2].set_xticks(x_pos); ax[2].set_xticklabels([w[1] for w in w_defs], fontsize=8.3)
    ax[2].set_xlabel(r"Fitted $T$ window"); ax[2].set_ylabel(r"Unconstrained exponent $a$ ($\pm 95\%$ CI)")
    ax[2].set_title(r"(c) Window Dependence of Unconstrained $a$")
    ax[2].legend(fontsize=7.5, loc="lower left")
    plt.tight_layout()
    plt.savefig("figures/fig2_adam_gibbs_surgical.png", bbox_inches="tight")
    plt.close()

    # Fig 3: Kauzmann T_K vs T_VFT + Prefactor Lower-Bound Sensitivity (a and RMSE)
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))
    for ek in ["sc_cal", "sc_harm", "sc_anh2", "sc_fl"]:
        Ts_k = [ent_table[t]["T"] for t in deep_tags if not math.isnan(ent_table[t][ek])]
        ys_k = [ent_table[t]["T"] * ent_table[t][ek] for t in deep_tags if not math.isnan(ent_table[t][ek])]
        ax[0].plot(Ts_k, ys_k, "o-", color=colors[ek], ms=5, label=f"{labels[ek]} ($T_K={kz_fits[ek]['TK_lin']:.2f}$)")
        Tg = np.linspace(kz_fits[ek]["TK_lin"], 1.35, 50)
        ax[0].plot(Tg, kz_fits[ek]["slope_lin"] * (Tg - kz_fits[ek]["TK_lin"]), "--", color=colors[ek], lw=1.1, alpha=0.7)
    ax[0].axvline(dyn_fits["VFT"]["T0"], color="k", ls=":", lw=1.6, label=rf"$T_{{\rm VFT}} = {dyn_fits['VFT']['T0']:.2f}\pm{dyn_fits['VFT']['T0_se']:.2f}$")
    ax[0].axhline(0, color="k", lw=0.8)
    ax[0].set_xlim(0.2, 1.35); ax[0].set_ylim(-0.2, 5.5)
    ax[0].set_xlabel(r"$T$"); ax[0].set_ylabel(r"$T s_c(T)$")
    ax[0].set_title(r"(a) Kauzmann $T_K$ ($T\in[0.80,1.30]$) vs. $T_{\rm VFT}$")
    ax[0].legend(fontsize=7.5, loc="upper left")

    # (b) Exponent a vs imposed lower bound tau0_min
    for key, col, sty, lbl in [
        ("deep_sc_fl_weighted", "#d62728", "D-", r"Deep $s_c^{\rm FL}$ $[0.95,1.30]$ (weighted)"),
        ("deep_sc_fl_unweighted", "#ff7f0e", "o--", r"Deep $s_c^{\rm FL}$ $[0.95,1.30]$ (unweighted)"),
        ("deep_sc_anh2_weighted", "#9467bd", "^-", r"Deep $s_c^{\rm anh,M2}$ $[0.95,1.30]$ (weighted)"),
        ("broad_sc_anh2_weighted", "#1f77b4", "s-", r"Broad $s_c^{\rm anh,M2}$ $[0.95,1.60]$ (weighted)"),
    ]:
        pts = [r for r in pref_sensitivity[key] if r["tau0_min"] is not None]
        ax[1].semilogx([r["tau0_min"] for r in pts], [r["gen"]["a"] for r in pts], sty, color=col, ms=5, label=lbl)
    ax[1].axvspan(0.1, 0.5, color="green", alpha=0.14, label=r"Microscopic $\tau_{\rm vib}$ scale ($\geq 0.1$)")
    ax[1].axhline(1.0, color="k", ls="--", lw=1.0)
    ax[1].set_ylim(0.92, 2.85)
    ax[1].set_xlabel(r"Imposed lower bound $\tau_{0,\min}$"); ax[1].set_ylabel(r"Fitted Gen-AG exponent $a$")
    ax[1].set_title(r"(b) Sensitivity of $a$ to Prefactor Bound $\tau_0 \geq \tau_{0,\min}$")
    ax[1].legend(fontsize=7.3, loc="upper left")

    # (c) RMSE_ln vs tau0_min for Linear AG vs Gen-AG
    for key, col, lbl in [
        ("deep_sc_fl_weighted", "#d62728", r"Deep $s_c^{\rm FL}$ $[0.95,1.30]$"),
        ("broad_sc_anh2_weighted", "#1f77b4", r"Broad $s_c^{\rm anh,M2}$ $[0.95,1.60]$"),
    ]:
        pts = [r for r in pref_sensitivity[key] if r["tau0_min"] is not None]
        xs = [r["tau0_min"] for r in pts]
        ax[2].semilogx(xs, [r["lin"]["rmse_ln"] for r in pts], "o--", color=col, ms=4.5, alpha=0.75, label=f"Lin AG: {lbl}")
        ax[2].semilogx(xs, [r["gen"]["rmse_ln"] for r in pts], "s-", color=col, ms=5.0, label=f"Gen-AG: {lbl}")
    ax[2].axvspan(0.1, 0.5, color="green", alpha=0.14, label=r"$\tau_{0,\min} \geq 0.1$")
    ax[2].set_xlabel(r"Imposed lower bound $\tau_{0,\min}$"); ax[2].set_ylabel(r"Fit $\mathrm{RMSE}_{\ln\tau_\alpha}$")
    ax[2].set_title(r"(c) Linear AG vs. Gen-AG Residual Under $\tau_0 \geq \tau_{0,\min}$")
    ax[2].legend(fontsize=7.3, loc="upper left")
    plt.tight_layout()
    plt.savefig("figures/fig3_kauzmann_vft_prefactor.png", bbox_inches="tight")
    plt.close()

    # Fig 4: Convergence & Diagnostics
    fig, ax = plt.subplots(1, 3, figsize=(15.5, 4.6))
    for tag, col in [("T1p30", "#ff7f0e"), ("T1p15", "#2ca02c"), ("T1p00", "#1f77b4"), ("T0p90", "#9467bd"), ("T0p80", "#d62728")]:
        if tag in fl:
            kps = fl[tag]["kps"]
            ax[0].semilogx([k["kappa"] for k in kps], [k["kD"] for k in kps], "o-", color=col, ms=4, label=f"$T={ent_table[tag]['T']:.2f}$ ($C_2={fl[tag]['c2_kmin']:.2f}$)")
    ax[0].set_xlabel(r"Tether spring constant $\kappa$"); ax[0].set_ylabel(r"$\kappa \Delta(\kappa)$")
    ax[0].set_title(r"(a) Frenkel-Ladd Integrand & $\kappa\to 0$ Plateau")
    ax[0].legend(fontsize=8)

    ck_keys = [k for k in ["nk12_T1p00", "nk16_T1p00", "nk24_T1p00", "kmin0p02_T1p00", "kmin0p15_T1p00", "isref_T1p00"] if k in conv]
    yv = [conv[k]["sc_fl_T1"] for k in ck_keys]
    ye = [conv[k]["bf_glass_se"] for k in ck_keys]
    ax[1].errorbar(np.arange(len(ck_keys)), yv, yerr=ye, fmt="s", color="#1f77b4", capsize=4, ms=6)
    ax[1].axhline(yv[1], color="r", ls="--", lw=1)
    ax[1].set_xticks(np.arange(len(ck_keys)))
    ax[1].set_xticklabels([k.replace("_T1p00", "") for k in ck_keys], rotation=20, fontsize=8)
    ax[1].set_ylabel(r"$s_c^{\rm FL}(T=1.00)$ ($k_B$/mol)")
    ax[1].set_title(r"(b) FL Quadrature, $\kappa_{\min}$, & IS-Ref Convergence")

    Ms_p = [int(m) for m in ["128", "256", "500"] if m in fss and "T1p00" in fss[m]]
    u_vals = [fss[str(m)]["T1p00"]["u_tot"] for m in Ms_p]
    u_errs = [fss[str(m)]["T1p00"]["u_se"] for m in Ms_p]
    ax[2].errorbar(Ms_p, u_vals, yerr=u_errs, fmt="ko-", capsize=4, label=r"$u_{\rm eq}(T=1.00)$")
    ax2r = ax[2].twinx()
    ax2r.errorbar(Ms_p, [fss[str(m)]["T1p00"]["s_harm"] for m in Ms_p],
                  yerr=[fss[str(m)]["T1p00"]["s_harm_se"] for m in Ms_p],
                  fmt="b^--", capsize=4, label=r"$s_{\rm harm}(T=1.00)$")
    ax2r.set_ylabel(r"$s_{\rm harm}(T=1.00)$ ($k_B$/mol)", color="b")
    ax[2].set_xscale("log")
    ax[2].set_xlabel(r"Number of molecules $M$"); ax[2].set_ylabel(r"$u_{\rm eq}(T=1.00)$ ($\epsilon$/mol)")
    ax[2].set_title(r"(c) System-Size Convergence ($M=128$ to $500$)")
    plt.tight_layout()
    plt.savefig("figures/fig4_convergence_audit.png", bbox_inches="tight")
    plt.close()

    # Fig 5: Direct D_t^-1 Test + Mossa et al. (2002) LW-OTP Comparison + Profile Delta-chi^2(ln tau_0)
    fig, ax = plt.subplots(1, 3, figsize=(15.8, 4.7))

    # (a) Direct diffusion D_t^-1 Adam-Gibbs test in this triatomic liquid
    for ek, tlist, col, mk, lbl in [
        ("sc_anh2", ["T1p60","T1p40","T1p30","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95"], "#9467bd", "^", r"$s_c^{\rm anh,M2}$ $[0.95,1.60]$"),
        ("sc_fl",   ["T1p30","T1p20","T1p15","T1p10","T1p05","T1p00","T0p95"], "#d62728", "D", r"$s_c^{\rm FL}$ $[0.95,1.30]$"),
    ]:
        Ts, scs, _, lts = get_xy(tlist, ek, "sc_fl_se" if ek=="sc_fl" else "sc_anh2_se", invD_map)
        xs = 1.0 / (Ts * scs)
        ax[0].plot(xs, lts, mk, color=col, ms=5.5, label=lbl)
        xg = np.linspace(xs.min(), xs.max(), 80)
        if ek == "sc_anh2":
            gm = diffusion_fits["suites"]["broad_invD_T1p60_0p95"]["sc_anh2"]["gen_AG_TS_a"]
            lm = diffusion_fits["suites"]["broad_invD_T1p60_0p95"]["sc_anh2"]["linear_AG"]
            ax[0].plot(xg, gm["ln_tau0"] + gm["C"] * (xg ** gm["a"]), "-", color=col, lw=1.5,
                       label=rf"Gen-AG $a={gm['a']:.2f}\pm{gm['a_se']:.2f}$ ($\chi^2_r={gm['chi2_red']:.2f}$)")
            ax[0].plot(xg, lm["ln_tau0"] + lm["C"] * xg, ":", color=col, lw=1.2,
                       label=rf"Lin AG ($\chi^2_r={lm['chi2_red']:.1f}$)")
        else:
            lm = diffusion_fits["suites"]["deep_FL_invD_T1p30_0p95"]["sc_fl"]["linear_AG"]
            ax[0].plot(xg, lm["ln_tau0"] + lm["C"] * xg, "--", color="k", lw=1.3,
                       label=rf"Deep FL Lin ($\chi^2_r={lm['chi2_red']:.2f}$, $D_0={lm['D0']:.0f}$)")
    ax[0].set_xlabel(r"$1 / (T s_c)$"); ax[0].set_ylabel(r"$\ln(1/D_t)$ [MD units]")
    ax[0].set_title(r"(a) Direct Diffusion $D_t(T)$ AG Test (Simon Fig. 8)")
    ax[0].legend(fontsize=7.2, loc="upper left")

    # (b) Mossa et al. (PRE 65, 041205, 2002) Fig. 15 isochores with Linear vs Gen-AG refits
    m_cols = {"rho_1": "#1f77b4", "rho_2": "#ff7f0e", "rho_3": "#2ca02c", "rho_4": "#d62728", "rho_5": "#9467bd"}
    m_mks = {"rho_1": "s", "rho_2": "^", "rho_3": "D", "rho_4": "o", "rho_5": "v"}
    for k, iso in mossa_ref["isochores"].items():
        pts = iso["points"]
        xs = np.array([p["x_1e5_over_TSc"] for p in pts])
        ys = np.array([p["log10_D_cm2_s"] for p in pts])
        mc = mossa_comp[k]["all_points"]
        xg = np.linspace(xs.min(), xs.max(), 60)
        y_lin = -(math.log(1.0 / mc["lin_D0_cm2_s"]) + mc["lin_C"] * xg) / math.log(10.0)
        y_gen = -(math.log(1.0 / mc["gen_D0_cm2_s"]) + mc["gen_C"] * (xg ** mc["gen_a"])) / math.log(10.0)
        ax[1].plot(xs, ys, m_mks[k], color=m_cols[k], ms=4.8,
                   label=rf"$\rho_{k[-1]}$ ($a={mc['gen_a']:.2f}$, rms={mc['lin_rmse_dec']:.3f})")
        ax[1].plot(xg, y_lin, "--", color=m_cols[k], lw=1.0, alpha=0.65)
        ax[1].plot(xg, y_gen, "-", color=m_cols[k], lw=1.3, alpha=0.9)
    ax[1].set_xlabel(r"$10^5 / (T S_c)$ [mol / J]"); ax[1].set_ylabel(r"$\log_{10} D$ [cm$^2$/s]")
    ax[1].set_title(r"(b) Rigid LW-OTP Refit (Mossa et al. 2002 Fig. 15)")
    ax[1].legend(fontsize=7.3, loc="upper right", framealpha=0.92)

    # (c) Profile Delta-chi^2(ln tau_0) ridge: Deep FL [0.95, 1.30] vs Broad anh2 [0.95, 1.60]
    for key, col, sty, lbl in [
        ("deep_sc_fl", "#d62728", "-", r"Deep $s_c^{\rm FL}$ $[0.95,1.30]$ (Gen-AG)"),
        ("broad_sc_anh2", "#1f77b4", "-", r"Broad $s_c^{\rm anh,M2}$ $[0.95,1.60]$ (Gen-AG)"),
    ]:
        pts = profile_chi2[key]["points"]
        t0s = [p["tau0"] for p in pts]
        dc2 = [p["dchi2_gen"] for p in pts]
        ax[2].semilogx(t0s, dc2, sty, color=col, lw=2.0, label=lbl)
    pts_fl = profile_chi2["deep_sc_fl"]["points"]
    ax[2].semilogx([p["tau0"] for p in pts_fl], [p["dchi2_lin"] for p in pts_fl],
                   "--", color="#d62728", lw=1.3, alpha=0.75, label=r"Deep $s_c^{\rm FL}$ fixed $a=1$ (Lin AG)")
    # Annotate optimal a(tau_0) along the flat Deep FL valley
    for t_ann, off_xy in [(3.4e-6, (0, 8)), (1e-3, (0, 8)), (1e-2, (-2, 8)), (0.1, (-22, 8))]:
        pt = min(pts_fl, key=lambda p: abs(p["ln_tau0"] - math.log(t_ann)))
        ax[2].plot(pt["tau0"], pt["dchi2_gen"], "o", color="#d62728", ms=4.0)
        ax[2].annotate(rf"$a={pt['a_opt']:.2f}$", (pt["tau0"], pt["dchi2_gen"]),
                       xytext=off_xy, textcoords="offset points", ha="center",
                       fontsize=7.2, color="#990000")
    ax[2].axhline(1.0, color="gray", ls=":", lw=1.0, label=r"$\Delta\chi^2=1$ ($1\sigma$) / $3.84$ ($95\%$)")
    ax[2].axhline(3.84, color="gray", ls="-.", lw=1.0)
    ax[2].axvspan(0.1, 1.4, color="green", alpha=0.12, label=r"Microscopic $\tau_0 \in [0.1, 1.4]$")
    ax[2].set_xlim(1e-6, 1.6); ax[2].set_ylim(-0.6, 26.0)
    ax[2].set_xlabel(r"Fixed prefactor $\tau_0$"); ax[2].set_ylabel(r"Profile $\Delta\chi^2 = \chi^2(\tau_0) - \chi^2_{\min}$")
    ax[2].set_title(r"(c) Profile $\Delta\chi^2(\tau_0)$: Flat Valley vs. Sharp Well")
    ax[2].legend(fontsize=7.0, loc="upper left", bbox_to_anchor=(0.01, 0.99), framealpha=0.92)

    plt.tight_layout()
    plt.savefig("figures/fig5_diffusion_mossa_profile.png", bbox_inches="tight")
    plt.close()

    # Fig 6: Empirical MCT Power-Law Determination & Fit-Window Sensitivity
    fig, ax = plt.subplots(1, 3, figsize=(15.8, 4.7))

    # (a) Rectified MCT power-law plots tau_alpha^(-1/gamma) vs T for [1.20, 1.60] and [1.20, 2.10]
    Ts_ta = np.array([p[1] for p in simon_ref["md_tau_alpha"]], dtype=float)
    ys_ta = np.array([p[3] for p in simon_ref["md_tau_alpha"]], dtype=float)
    mct_120_210 = next(r for r in mct_analysis["grid"]["tau_alpha"]["Tmax_2.10"] if abs(r["T_min_cut"] - 1.20) < 1e-6)
    for fit_obj, col, mk, lbl in [
        (mct_120_160, "#1f77b4", "o", rf"$[1.20,1.60]$: $T_c={mct_120_160['Tc']:.3f}$, $\gamma={mct_120_160['gamma']:.2f}$"),
        (mct_120_210, "#d62728", "s", rf"$[1.20,2.10]$: $T_c={mct_120_210['Tc']:.3f}$, $\gamma={mct_120_210['gamma']:.2f}$"),
    ]:
        g_f = fit_obj["gamma"]; tc_f = fit_obj["Tc"]; lnA_f = fit_obj["lnA"]
        m_sub = (Ts_ta >= 0.95) & (Ts_ta <= 2.15)
        y_rect = ys_ta[m_sub] ** (-1.0 / g_f)
        ax[0].plot(Ts_ta[m_sub], y_rect, mk, color=col, ms=4.8, alpha=0.85, label=lbl)
        Tg = np.linspace(tc_f, fit_obj["T_max_cut"] + 0.05, 60)
        ax[0].plot(Tg, np.exp(-lnA_f / g_f) * (Tg - tc_f), "-", color=col, lw=1.4)
    ax[0].axhline(0.0, color="k", lw=0.8)
    ax[0].axvspan(s_ta_int["Tc_min"], s_ta_int["Tc_max"], color="gray", alpha=0.18,
                  label=rf"Intermediate $T_c\in[{s_ta_int['Tc_min']:.2f},{s_ta_int['Tc_max']:.2f}]$")
    ax[0].axvline(1.20, color="k", ls=":", lw=1.0, alpha=0.7, label=r"Hopping onset $T\approx 1.20$")
    ax[0].set_xlim(0.92, 2.18); ax[0].set_ylim(-0.04, 1.05)
    ax[0].set_xlabel(r"$T$"); ax[0].set_ylabel(r"$\tau_\alpha^{-1/\gamma}$")
    ax[0].set_title(r"(a) Rectified Ideal-MCT Power-Law Fits ($\tau_\alpha$)")
    ax[0].legend(fontsize=7.3, loc="upper left", framealpha=0.92)

    # (b) Fit-window sensitivity Tc(T_min) across T_max and observables + RMSE_ln on twin axis
    ax1r = ax[1].twinx()
    for oname, tk, col, sty, lbl in [
        ("tau_alpha", "Tmax_2.50", "#1f77b4", "o-", r"$\tau_\alpha$, $T_{\max}=2.50$"),
        ("tau_alpha", "Tmax_2.10", "#2ca02c", "s-", r"$\tau_\alpha$, $T_{\max}=2.10$ ($T_o$)"),
        ("tau_alpha", "Tmax_1.75", "#9467bd", "^-", r"$\tau_\alpha$, $T_{\max}=1.75$"),
        ("tau_alpha", "Tmax_1.60", "#d62728", "D-", r"$\tau_\alpha$, $T_{\max}=1.60$"),
        ("D_t",       "Tmax_2.00", "#ff7f0e", "v--", r"$D_t$, $T_{\max}=2.00$"),
    ]:
        pts = [r for r in mct_analysis["grid"][oname][tk] if 1.05 - 1e-6 <= r["T_min_cut"] <= 1.40 + 1e-6]
        tmins = [r["T_min_cut"] for r in pts]
        tcs = [r["Tc"] for r in pts]
        errs = [r["Tc_se_res"] for r in pts]
        ax[1].errorbar(tmins, tcs, yerr=errs, fmt=sty, color=col, ms=4.8, capsize=2.5, lw=1.3, label=lbl)
        if oname == "tau_alpha" and tk in ("Tmax_1.60", "Tmax_2.10"):
            ax1r.plot(tmins, [r["rmse_ln"] for r in pts], ":", color=col, lw=1.2, alpha=0.8)
    ax[1].axhspan(s_dt_int["Tc_min"], s_ta_int["Tc_max"], color="gray", alpha=0.15, label=r"Well-fitted $T_c\in[1.07,1.16]$")
    ax[1].axvline(1.20, color="k", ls=":", lw=1.0, alpha=0.7)
    ax[1].set_xlim(1.02, 1.43); ax[1].set_ylim(0.93, 1.28)
    ax1r.set_ylim(0.0, 0.42)
    ax[1].set_xlabel(r"Lower fit cutoff $T_{\min}^{\rm fit}$")
    ax[1].set_ylabel(r"Fitted $T_c$ ($\pm$ residual SE)")
    ax1r.set_ylabel(r"Dotted: $\mathrm{RMSE}_{\ln\tau}$ ($T_{\max}=1.60,2.10$)", color="#555555", fontsize=8.5)
    ax[1].set_title(r"(b) Window Sensitivity of $T_c$ ($T_{\min}^{\rm fit}\in[1.05,1.40]$)")
    ax[1].legend(fontsize=7.0, loc="upper left", framealpha=0.94)

    # (c) Derivative diagnostic Y_MCT(T) = (-d ln tau / dT)^(-1) = (T - Tc)/gamma
    for oname, col, mk, lbl in [
        ("tau_alpha", "#1f77b4", "o-", r"$\tau_\alpha$"),
        ("tau_2",     "#9467bd", "s-", r"$\tau_2$"),
        ("tau_cm",    "#2ca02c", "^-", r"$\tau_{\rm cm}$"),
    ]:
        pts = [p for p in mct_analysis["deriv_diag"][oname] if p["T_mid"] <= 2.10]
        ax[2].plot([p["T_mid"] for p in pts], [p["Y_mct"] for p in pts], mk, color=col, ms=4.3, lw=1.2, alpha=0.85, label=lbl)
    Tg_d = np.linspace(mct_120_160["Tc"], 1.65, 50)
    ax[2].plot(Tg_d, (Tg_d - mct_120_160["Tc"]) / mct_120_160["gamma"], "k--", lw=1.5,
               label=rf"$(T-{mct_120_160['Tc']:.2f})/{mct_120_160['gamma']:.2f}$ ($[1.20,1.60]$)")
    ax[2].axhline(0.0, color="k", lw=0.8)
    ax[2].axvspan(s_ta_int["Tc_min"], s_ta_int["Tc_max"], color="gray", alpha=0.18,
                  label=rf"Intermediate $T_c\in[{s_ta_int['Tc_min']:.2f},{s_ta_int['Tc_max']:.2f}]$")
    ax[2].set_xlim(0.93, 2.08); ax[2].set_ylim(-0.02, 0.52)
    ax[2].set_xlabel(r"$T_{\rm mid}$"); ax[2].set_ylabel(r"$Y_{\rm MCT}(T) = (-d\ln\tau/dT)^{-1}$")
    ax[2].set_title(r"(c) Derivative Test $Y_{\rm MCT}=(T-T_c)/\gamma$")
    ax[2].legend(fontsize=7.3, loc="upper left", framealpha=0.92)

    plt.tight_layout()
    plt.savefig("figures/fig6_mct_determination.png", bbox_inches="tight")
    plt.close()
    print("Generated all 6 updated figures in figures/!")


if __name__ == "__main__":
    main()
