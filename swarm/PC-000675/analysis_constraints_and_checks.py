#!/usr/bin/env python3
"""
Analysis 5 for PC-000675: Deep Physical Constraints & Adversarial Checks
  1. Scan a_c^- in [-0.065, -0.010] at fixed alpha_CB = -0.01515 for M1, M2, M3_scalefield
     (checking exact tradeoff between a_c^-, a_01, b_c^-, and chi^2, both on full dataset and HRT_quiet!).
  2. Check exact T_lambda shift (free delta_T_lam in nK) in M1 and M3_scalefield at alpha_CB = -0.01515!
  3. Check HRT_quiet + t < 1e-7 with and without the 6-bin 92 nK mode-switch anomaly [9e-9, 3.5e-8).
  4. Check GLS covariance sensitivity: step at t < 1e-6 vs archival < 13 uK sensitivity
     (constant step and linear drift covariance checks).
  5. Check exact amplitude of the nonlinear scaling-field correction u_t = t(1 + q1 t + q2 t^2)
     vs regular background c1 t + c2 t^2, and check 20vardev.eps t-range!
  6. Compute exact profile likelihood Delta_chi2(alpha) over alpha in [-0.0170, -0.0105]
     for all main models & subsets, and save structured summary JSON for figures & final report.
"""
import json
import math
import os
import sys
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
import numpy as np
from scipy.optimize import least_squares
from analysis_fits_and_leverage import (
    t_all, cp_all, sig_all, sig_pct_all, t_lo, cp_lo, sig_lo,
    t_hi, cp_hi, sig_hi, pa, pb
)
from analysis_synthesis_and_tests import (
    fit_wegner_exact, fit_gls, pts_to_arrays, pairs, singles,
    T_lam, Delta_MC, alpha_CB, t_null1, t_null2
)

tt_q_no, cc_q_no, ss_q_no = pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=False)
tt_q_all, cc_q_all, ss_q_all = pts_to_arrays([pq for pq, _ in pairs] + singles, include_lo=True)
tt_n_all, cc_n_all, ss_n_all = pts_to_arrays([pn for _, pn in pairs] + singles, include_lo=True)

# 1. Scan a_c^- at fixed alpha_CB = -0.01515 in M3_scalefield!
print("================================================================================")
print("1. CONSTRAINED a_c^- SCAN AT FIXED alpha_CB = -0.01515 (M3_scalefield)")
print("================================================================================")
# Model: C_p = (A-/al) t^(-al) [1 + ac*t^D + a01*t + bc*t^(2D)] + B-
# If BOTH alpha and a_c^- are fixed, it is STILL STRICTLY LINEAR in (A-, B-, A-*a01, A-*bc)!
def fit_fixed_alpha_ac(t, cp, sig, al, ac_fix, Delta=Delta_MC):
    u0 = (t ** (-al)) / al
    col0 = u0 * (1.0 + ac_fix * (t ** Delta))  # multiplies A-
    X = np.column_stack([col0, np.ones_like(t), u0 * t, u0 * (t ** (2.0 * Delta))])
    Xw = X / sig[:, None]
    yw = cp / sig
    th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    r = Xw @ th - yw
    Am, Bm = th[0], th[1]
    a01, bc = th[2] / Am, th[3] / Am
    return float(np.sum(r**2)), Am, Bm, a01, bc

for dlabel, tt, cc, ss, c2_ref in [
    ("Full (N=190)", t_all, cp_all, sig_all, 269.5),
    ("HRT_quiet t>=1e-7 (N=93)", tt_q_no, cc_q_no, ss_q_no, 102.8),
    ("t >= 1e-6 (N=132)", t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6], 136.8),
]:
    print(f"\n--- {dlabel} (ref free M3 chi2 = {c2_ref:.1f}) ---")
    print(f"  {'a_c^-':>8s} {'implied a_rho (3.4)':>20s} | {'chi2':>7s} {'Dchi2':>7s} | {'A-':>7s} {'B-':>7s} {'a_01':>8s} {'b_c^-':>8s} | {'q1=a01/6':>8s}")
    for ac_v in [-0.015, -0.020, -0.025, -0.030, -0.035, -0.040, -0.045, -0.050, -0.055, -0.060]:
        c2, Am, Bm, a01, bc = fit_fixed_alpha_ac(tt, cc, ss, alpha_CB, ac_v)
        a_rho_imp = ac_v / (3.4 * alpha_CB)
        print(f"  {ac_v:+8.4f} {a_rho_imp:+20.3f} | {c2:7.2f} {c2-c2_ref:+7.2f} | {Am:7.4f} {Bm:7.2f} {a01:+8.3f} {bc:+8.3f} | {a01/6.0:+8.3f}")

# 1b. Linear-term c1 assumption audit for a_c^- (c1=0 vs natural bounds/priors vs c1 unconstrained)
print("\n================================================================================")
print("1b. LINEAR-TERM c1 ASSUMPTION AUDIT FOR a_c^- (M3_scalefield vs M3_all3)")
print("================================================================================")
from scipy.optimize import lsq_linear, minimize_scalar
from analysis_synthesis_and_tests import alpha_LiuCB

def chi2_of_ac_c1(tt, cc, ss, al, ac_val, mode="no_c1", reg_c1=None, reg_a01=None, reg_bc=None, c1_bound=None, Delta=Delta_MC):
    u0 = (tt ** (-al)) / al
    col0 = u0 * (1.0 + ac_val * (tt ** Delta))
    if mode == "no_c1":
        X = np.column_stack([col0, np.ones_like(tt), u0 * tt, u0 * (tt ** (2.0 * Delta))])
        Xw = X / ss[:, None]; yw = cc / ss
        th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        c2 = float(np.sum((Xw @ th - yw) ** 2))
        return c2, c2, len(tt) - 5, {"Am": float(th[0]), "Bm": float(th[1]), "a01": float(th[2]/th[0]), "c1": 0.0, "bc": float(th[3]/th[0]), "cond": float(np.linalg.cond(Xw))}
    if mode == "no_a01":
        X = np.column_stack([col0, np.ones_like(tt), tt, u0 * (tt ** (2.0 * Delta))])
        Xw = X / ss[:, None]; yw = cc / ss
        th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        c2 = float(np.sum((Xw @ th - yw) ** 2))
        return c2, c2, len(tt) - 5, {"Am": float(th[0]), "Bm": float(th[1]), "a01": 0.0, "c1": float(th[2]), "bc": float(th[3]/th[0]), "cond": float(np.linalg.cond(Xw))}
    X = np.column_stack([col0, np.ones_like(tt), u0 * tt, tt, u0 * (tt ** (2.0 * Delta))])
    Xw = X / ss[:, None]; yw = cc / ss
    if mode == "bound_c1":
        res = lsq_linear(Xw, yw, bounds=([-np.inf, -np.inf, -np.inf, -c1_bound, -np.inf],
                                         [np.inf, np.inf, np.inf, c1_bound, np.inf]), lsmr_tol="auto")
        th = res.x
        c2 = float(np.sum((Xw @ th - yw) ** 2))
        return c2, c2, len(tt) - 6, {"Am": float(th[0]), "Bm": float(th[1]), "a01": float(th[2]/th[0]), "c1": float(th[3]), "bc": float(th[4]/th[0]), "cond": float(np.linalg.cond(Xw))}
    rows_r = []
    if reg_a01 is not None:
        r = np.zeros(5); r[2] = 1.0 / (5.8 * reg_a01); rows_r.append(r)
    if reg_c1 is not None:
        r = np.zeros(5); r[3] = 1.0 / reg_c1; rows_r.append(r)
    if reg_bc is not None:
        r = np.zeros(5); r[4] = 1.0 / (5.8 * reg_bc); rows_r.append(r)
    if rows_r:
        Xp = np.vstack([Xw] + rows_r); yp = np.concatenate([yw, np.zeros(len(rows_r))])
        th, _, _, _ = np.linalg.lstsq(Xp, yp, rcond=None)
        return float(np.sum((Xp @ th - yp) ** 2)), float(np.sum((Xw @ th - yw) ** 2)), len(tt) - 6, {"Am": float(th[0]), "Bm": float(th[1]), "a01": float(th[2]/th[0]), "c1": float(th[3]), "bc": float(th[4]/th[0]), "cond": float(np.linalg.cond(Xw))}
    th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
    c2 = float(np.sum((Xw @ th - yw) ** 2))
    return c2, c2, len(tt) - 6, {"Am": float(th[0]), "Bm": float(th[1]), "a01": float(th[2]/th[0]), "c1": float(th[3]), "bc": float(th[4]/th[0]), "cond": float(np.linalg.cond(Xw))}

def profile_ac_c1(tt, cc, ss, al, mode="no_c1", reg_c1=None, reg_a01=None, reg_bc=None, c1_bound=None, Delta=Delta_MC):
    res = minimize_scalar(lambda a: chi2_of_ac_c1(tt, cc, ss, al, a, mode, reg_c1, reg_a01, reg_bc, c1_bound, Delta)[0],
                          bounds=(-0.15, 0.05), method="bounded", options={"xatol": 1e-7})
    ac0 = float(res.x)
    c20, c2d0, dof, p0 = chi2_of_ac_c1(tt, cc, ss, al, ac0, mode, reg_c1, reg_a01, reg_bc, c1_bound, Delta)
    c2r = c2d0 / dof
    def _root(target, sign):
        lo, hi = 0.0, 0.001
        while chi2_of_ac_c1(tt, cc, ss, al, ac0 + sign * hi, mode, reg_c1, reg_a01, reg_bc, c1_bound, Delta)[0] - c20 < target and hi < 0.2:
            hi *= 2.0
        for _ in range(36):
            mid = 0.5 * (lo + hi)
            if chi2_of_ac_c1(tt, cc, ss, al, ac0 + sign * mid, mode, reg_c1, reg_a01, reg_bc, c1_bound, Delta)[0] - c20 < target:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)
    s_raw = 0.5 * (_root(1.0, +1) + _root(1.0, -1))
    s_sc = 0.5 * (_root(c2r, +1) + _root(c2r, -1))
    c2_25, c2d_25, _, p25 = chi2_of_ac_c1(tt, cc, ss, al, -0.025, mode, reg_c1, reg_a01, reg_bc, c1_bound, Delta)
    return {
        "ac": ac0, "err_raw": s_raw, "err_scaled": s_sc, "chi2": c20, "chi2_data": c2d0, "dof": dof,
        "dchi2_m025": c2_25 - c20, "dchi2_m025_data": c2d_25 - c2d0, "dchi2_m025_sc": (c2_25 - c20) / c2r,
        "params_mle": p0, "params_at_m025": p25
    }

ac_c1_summary = {"t_ge_1e6": [], "quiet_ge_1e7": [], "alpha_delta_prop": [], "profile_curves": {}}
tt_hi1e6, cc_hi1e6, ss_hi1e6 = t_all[t_all >= 1e-6], cp_all[t_all >= 1e-6], sig_all[t_all >= 1e-6]
c1_specs = [
    ("c1 = 0 (M3_scalefield, omitted)", "no_c1", None, None, None, None),
    ("a01 = 0, c1 FREE (M3_lin)", "no_a01", None, None, None, None),
    ("Gaussian prior sigma_c1 = 50", "free_c1", 50.0, None, None, None),
    ("Gaussian prior sigma_c1 = 100", "free_c1", 100.0, None, None, None),
    ("Gaussian prior sigma_c1 = 500", "free_c1", 500.0, None, None, None),
    ("Gaussian prior sigma_c1 = 2000", "free_c1", 2000.0, None, None, None),
    ("Hard bound |c1| <= 50", "bound_c1", None, None, None, 50.0),
    ("Hard bound |c1| <= 100", "bound_c1", None, None, None, 100.0),
    ("Hard bound |c1| <= 500", "bound_c1", None, None, None, 500.0),
    ("Hard bound |c1| <= 1000", "bound_c1", None, None, None, 1000.0),
    ("Joint natural (|c1|~50, |a01|,|bc|~5)", "free_c1", 50.0, 5.0, 5.0, None),
    ("c1 free, |a01|,|bc|~5 only", "free_c1", None, 5.0, 5.0, None),
    ("c1 FREE (M3_all3 unconstrained)", "free_c1", None, None, None, None),
]
for key_d, dnm_d, ttd, ccd, ssd in [
    ("t_ge_1e6", "t >= 1e-6 (N=132)", tt_hi1e6, cc_hi1e6, ss_hi1e6),
    ("quiet_ge_1e7", "Quieter t >= 1e-7 (N=93)", tt_q_no, cc_q_no, ss_q_no),
]:
    print(f"\n--- {dnm_d} at alpha = {alpha_CB} ---")
    for lbl, md, rc1, ra01, rbc, cb in c1_specs:
        st = profile_ac_c1(ttd, ccd, ssd, alpha_CB, md, rc1, ra01, rbc, cb)
        st["regime"] = lbl
        ac_c1_summary[key_d].append(st)
        p25 = st["params_at_m025"]
        print(f"  {lbl:38s}: ac={st['ac']:+.4f}±{st['err_scaled']:.4f}(sc)/±{st['err_raw']:.4f}(raw) | "
              f"Dc2(-0.025)={st['dchi2_m025']:6.2f} (sc {st['dchi2_m025_sc']:6.2f}) | "
              f"@-0.025: c1={p25['c1']:+8.1f}, a01={p25['a01']:+6.2f}, bc={p25['bc']:+6.2f}")

# Exact cancellation breakdown at t = 1e-2 for unconstrained c1 at a_c^- = -0.025
o25_u = ac_c1_summary["t_ge_1e6"][-1]["params_at_m025"]
t_ref_c1 = 0.01
u_ref_c1 = (t_ref_c1 ** (-alpha_CB)) / alpha_CB
term_a01_c1 = o25_u["Am"] * u_ref_c1 * o25_u["a01"] * t_ref_c1
term_c1_c1 = o25_u["c1"] * t_ref_c1
term_bc_c1 = o25_u["Am"] * u_ref_c1 * o25_u["bc"] * (t_ref_c1 ** (2.0 * Delta_MC))
net_lin_c1 = term_a01_c1 + term_c1_c1 + term_bc_c1
ac_c1_summary["cancellation_at_t1e2"] = {
    "term_a01_JmolK": term_a01_c1, "term_c1_JmolK": term_c1_c1, "term_bc_JmolK": term_bc_c1,
    "net_sum_JmolK": net_lin_c1, "cancel_ratio": abs(term_c1_c1) / max(abs(net_lin_c1), 1e-9),
    "q1_implied": o25_u["a01"] / 6.0
}
print(f"\nCancellation at t=1e-2 (Cp=38.7 J/(mol K)) for a_c^-=-0.025, c1 free:")
print(f"  a01 term={term_a01_c1:+.2f}, c1*t={term_c1_c1:+.2f}, bc term={term_bc_c1:+.2f} -> NET={net_lin_c1:+.2f} J/(mol K) (cancel ratio={abs(term_c1_c1)/abs(net_lin_c1):.1f}x, q1={o25_u['a01']/6.0:+.2f})")

# Propagation of alpha and Delta uncertainties onto a_c^-
for al_v, dl_v, note in [
    (-0.01515, 0.5300, "Hasenbusch 2025 central"),
    (-0.01508, 0.5300, "Hasenbusch +1s"),
    (-0.01522, 0.5300, "Hasenbusch -1s"),
    (-0.01525, 0.5300, "Chester CB central"),
    (-0.01495, 0.5300, "Chester CB +1s"),
    (-0.01555, 0.5300, "Chester CB -1s"),
    (-0.01515, 0.5273, "Delta -1s"),
    (-0.01515, 0.5327, "Delta +1s"),
]:
    s0 = profile_ac_c1(tt_hi1e6, cc_hi1e6, ss_hi1e6, al_v, "no_c1", Delta=dl_v)
    sf = profile_ac_c1(tt_hi1e6, cc_hi1e6, ss_hi1e6, al_v, "free_c1", Delta=dl_v)
    ac_c1_summary["alpha_delta_prop"].append({
        "note": note, "alpha": al_v, "Delta": dl_v,
        "ac_c1_0": s0["ac"], "err_sc_c1_0": s0["err_scaled"],
        "ac_c1_free": sf["ac"], "err_sc_c1_free": sf["err_scaled"], "dchi2_m025_free": sf["dchi2_m025"]
    })

# Save exact profile curves Delta_chi2(a_c^-) for plotting fig5
ac_grid_p = np.linspace(-0.085, -0.015, 71)
ac_c1_summary["profile_curves"]["ac_grid"] = ac_grid_p.tolist()
for cname, md, cb in [("c1_0", "no_c1", None), ("bound_100", "bound_c1", 100.0),
                      ("bound_500", "bound_c1", 500.0), ("c1_free", "free_c1", None)]:
    vals = np.array([chi2_of_ac_c1(tt_hi1e6, cc_hi1e6, ss_hi1e6, alpha_CB, float(a), md, c1_bound=cb)[0] for a in ac_grid_p])
    ac_c1_summary["profile_curves"][cname] = (vals - vals.min()).tolist()

# Exact critical |c1| <= C_max bounds where a_c^- = -0.025 crosses 10s, 5s, 3s, 2s + quadratic c2*t^2 check
def _z_at_c1_c2_bound(C1_max, add_c2=False, C2_max=None):
    def _c2_v(ac_v):
        u0 = (tt_hi1e6 ** (-alpha_CB)) / alpha_CB
        col0 = u0 * (1.0 + ac_v * (tt_hi1e6 ** Delta_MC))
        cols = [col0, np.ones_like(tt_hi1e6), u0 * tt_hi1e6]
        lb = [-np.inf, -np.inf, -np.inf]; ub = [np.inf, np.inf, np.inf]
        has_c1 = (C1_max is None or C1_max > 0.0)
        if has_c1:
            cols.append(tt_hi1e6)
            lb.append(-C1_max if C1_max is not None else -np.inf)
            ub.append(C1_max if C1_max is not None else np.inf)
        cols.append(u0 * (tt_hi1e6 ** (2.0 * Delta_MC)))
        lb.append(-np.inf); ub.append(np.inf)
        has_c2 = add_c2 and (C2_max is None or C2_max > 0.0)
        if has_c2:
            cols.append(tt_hi1e6 ** 2)
            lb.append(-C2_max if C2_max is not None else -np.inf)
            ub.append(C2_max if C2_max is not None else np.inf)
        Xw = np.column_stack(cols) / ss_hi1e6[:, None]; yw = cc_hi1e6 / ss_hi1e6
        if all(np.isinf(v) for v in lb):
            th, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        else:
            th = lsq_linear(Xw, yw, bounds=(lb, ub), lsmr_tol="auto").x
        return float(np.sum((Xw @ th - yw) ** 2)), th, len(cols) + 1
    r0 = minimize_scalar(lambda a: _c2_v(a)[0], bounds=(-0.15, 0.05), method="bounded", options={"xatol": 1e-7})
    c20, _, npar = _c2_v(r0.x)
    c2t, tht, _ = _c2_v(-0.025)
    c2r = c20 / (len(tt_hi1e6) - npar)
    return float(r0.x), c2t - c20, math.sqrt(max(0.0, (c2t - c20) / c2r)), tht

c1_thresholds = {}
print("\nExact critical |c1| <= C_max bounds for rejecting a_c^- = -0.025 (t >= 1e-6):")
for z_tgt in [10.0, 5.0, 3.0, 2.0]:
    lo, hi = 0.0, 16000.0
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        if _z_at_c1_c2_bound(mid)[2] > z_tgt: lo = mid
        else: hi = mid
    c_crit = 0.5 * (lo + hi)
    c1_thresholds[f"{int(z_tgt)}sigma"] = c_crit
    print(f"  z_sc(-0.025) >= {z_tgt:4.1f}s for all |c1| <= {c_crit:7.0f} J/(mol K) ({c_crit/2.0:.0f}x Lipa's ~2 J/(mol K))")
ac_c1_summary["c1_critical_bounds_JmolK"] = c1_thresholds

c2_checks = []
print("Quadratic regular background c2*t^2 checks at a_c^- = -0.025:")
for lbl_q, b1_q, b2_q in [
    ("|c1|<=100, |c2|<=100", 100.0, 100.0),
    ("|c1|<=500, |c2|<=500", 500.0, 500.0),
    ("c1=0, c2 free", 0.0, None),
    ("|c1|<=500, c2 free", 500.0, None),
    ("c1 free, c2 free", None, None),
]:
    ac_q, dc2_q, z_q, th_q = _z_at_c1_c2_bound(b1_q, add_c2=True, C2_max=b2_q)
    c2_val = float(th_q[-1])
    c2_checks.append({"regime": lbl_q, "ac_mle": ac_q, "dchi2_m025": dc2_q, "z_sc_m025": z_q, "c2_at_m025": c2_val})
    print(f"  {lbl_q:24s}: ac_MLE={ac_q:+.4f}, Dc2(-0.025)={dc2_q:6.2f} ({z_q:5.2f}s sc), c2={c2_val:+10.1f}")
ac_c1_summary["c2_quadratic_checks"] = c2_checks

# Upper-cutoff (t_max) stability audit of a_c^- under c1=0, |c1|<=500, and c1 free
tmax_stab = []
print("Upper-cutoff (t_max) stability of a_c^- (c1=0 vs |c1|<=500 vs c1 free):")
for tmax_s in [1e-2, 8e-3, 6e-3, 5e-3, 3e-3]:
    ms = (t_all >= 1e-6) & (t_all <= tmax_s)
    tts, ccs, sss = t_all[ms], cp_all[ms], sig_all[ms]
    def _f_tm(md, cb=None):
        def _c2s(ac_v):
            u0 = (tts ** (-alpha_CB)) / alpha_CB
            col0 = u0 * (1.0 + ac_v * (tts ** Delta_MC))
            if md == "no_c1":
                Xw = np.column_stack([col0, np.ones_like(tts), u0 * tts, u0 * (tts ** (2.0 * Delta_MC))]) / sss[:, None]
                th, _, _, _ = np.linalg.lstsq(Xw, ccs / sss, rcond=None)
                return float(np.sum((Xw @ th - ccs / sss) ** 2)), 0.0
            Xw = np.column_stack([col0, np.ones_like(tts), u0 * tts, tts, u0 * (tts ** (2.0 * Delta_MC))]) / sss[:, None]
            if md == "bound":
                th = lsq_linear(Xw, ccs / sss, bounds=([-np.inf, -np.inf, -np.inf, -cb, -np.inf], [np.inf, np.inf, np.inf, cb, np.inf])).x
            else:
                th, _, _, _ = np.linalg.lstsq(Xw, ccs / sss, rcond=None)
            return float(np.sum((Xw @ th - ccs / sss) ** 2)), float(th[3])
        r0 = minimize_scalar(lambda a: _c2s(a)[0], bounds=(-0.25, 0.10), method="bounded")
        c20, c1_0 = _c2s(r0.x); c2_25, c1_25 = _c2s(-0.025)
        return float(r0.x), c1_0, c2_25 - c20, c1_25
    a0, _, d0, _ = _f_tm("no_c1")
    ab, _, db, _ = _f_tm("bound", 500.0)
    af, c1f, df, c1f25 = _f_tm("free")
    tmax_stab.append({"t_max": tmax_s, "N": int(np.sum(ms)), "ac_c1_0": a0, "dchi2_c1_0": d0,
                      "ac_bound500": ab, "dchi2_bound500": db, "ac_free": af, "c1_mle_free": c1f, "dchi2_free": df, "c1_at_m025_free": c1f25})
    print(f"  t_max={tmax_s:.0e} (N={int(np.sum(ms)):3d}) | c1=0: ac={a0:+.4f} (Dc2={d0:5.1f}) | |c1|<=500: ac={ab:+.4f} (Dc2={db:5.1f}) | "
          f"c1 free: ac={af:+.4f} (c1_MLE={c1f:+9.1f}, Dc2={df:4.2f})")
ac_c1_summary["tmax_stability"] = tmax_stab

# Higher-order subleading RG operator audit (t^Delta2, t^(1+Delta), t^(3*Delta)), decade breakdown, & low-power check on a_c^-
rg_ho_rows = []
print("\nHigher-order subleading RG operators on a_c^- (t >= 1e-6, c1=0 and |c1|<=500):")
for lbl_ho, ex_p, c1b_ho in [
    ("c1=0 + t^Delta2 (1.21)", 1.21, 0.0),
    ("|c1|<=500 + t^Delta2 (1.21)", 1.21, 500.0),
    ("c1=0 + t^(1+Delta) (1.53)", 1.0 + Delta_MC, 0.0),
    ("|c1|<=500 + t^(1+Delta) (1.53)", 1.0 + Delta_MC, 500.0),
    ("c1=0 + t^(3*Delta) (1.59)", 3.0 * Delta_MC, 0.0),
    ("|c1|<=500 + t^(3*Delta) (1.59)", 3.0 * Delta_MC, 500.0),
]:
    def _c2_ho(ac_v):
        u0 = (tt_hi1e6 ** (-alpha_CB)) / alpha_CB
        col0 = u0 * (1.0 + ac_v * (tt_hi1e6 ** Delta_MC))
        cols = [col0, np.ones_like(tt_hi1e6), u0 * tt_hi1e6]
        lb = [-np.inf, -np.inf, -np.inf]; ub = [np.inf, np.inf, np.inf]
        has_c1 = c1b_ho > 0.0
        if has_c1:
            cols.append(tt_hi1e6); lb.append(-c1b_ho); ub.append(c1b_ho)
        cols.extend([u0 * (tt_hi1e6 ** (2.0 * Delta_MC)), u0 * (tt_hi1e6 ** ex_p)])
        lb.extend([-np.inf, -np.inf]); ub.extend([np.inf, np.inf])
        Xw = np.column_stack(cols) / ss_hi1e6[:, None]; yw = cc_hi1e6 / ss_hi1e6
        th = np.linalg.lstsq(Xw, yw, rcond=None)[0] if not has_c1 else lsq_linear(Xw, yw, bounds=(lb, ub), lsmr_tol="auto").x
        Am = float(th[0]); a01 = float(th[2] / Am); idx = 3
        c1v = float(th[idx]) if has_c1 else 0.0
        if has_c1: idx += 1
        bcv = float(th[idx] / Am); exv = float(th[idx + 1] / Am)
        return float(np.sum((Xw @ th - yw) ** 2)), len(cols) + 1, {"a01": a01, "c1": c1v, "bc": bcv, "extra": exv}
    r0_ho = minimize_scalar(lambda a: _c2_ho(a)[0], bounds=(-0.15, 0.05), method="bounded", options={"xatol": 1e-7})
    c20_ho, np_ho, _ = _c2_ho(r0_ho.x)
    c2_25_ho, _, p25_ho = _c2_ho(-0.025)
    c2r_ho = c20_ho / (len(tt_hi1e6) - np_ho)
    def _rt_ho(sgn):
        lo, hi = 0.0, 0.001
        while _c2_ho(r0_ho.x + sgn * hi)[0] - c20_ho < c2r_ho and hi < 0.2: hi *= 2.0
        for _ in range(30):
            m = 0.5 * (lo + hi)
            if _c2_ho(r0_ho.x + sgn * m)[0] - c20_ho < c2r_ho: lo = m
            else: hi = m
        return 0.5 * (lo + hi)
    err_ho = 0.5 * (_rt_ho(+1) + _rt_ho(-1))
    dc2_ho = c2_25_ho - c20_ho; z_ho = math.sqrt(max(0.0, dc2_ho / c2r_ho))
    rg_ho_rows.append({"regime": lbl_ho, "ac": float(r0_ho.x), "err_scaled": err_ho, "dchi2_m025": dc2_ho,
                       "z_sc_m025": z_ho, "params_at_m025": p25_ho})
    print(f"  {lbl_ho:30s}: ac={r0_ho.x:+.4f}±{err_ho:.4f}(sc) | Dc2(-0.025)={dc2_ho:5.2f} ({z_ho:.2f}s sc) | "
          f"@-0.025: a01={p25_ho['a01']:+.2f}, bc={p25_ho['bc']:+.2f}, extra={p25_ho['extra']:+.2f}")
ac_c1_summary["higher_order_rg_ac_checks"] = rg_ho_rows

# Decade-by-decade breakdown of Delta_chi2(-0.025) on t >= 1e-6 (c1=0) + low-power subset check
def _res_sq_m3sf(ac_v):
    u0 = (tt_hi1e6 ** (-alpha_CB)) / alpha_CB
    Xw = np.column_stack([u0 * (1.0 + ac_v * (tt_hi1e6 ** Delta_MC)), np.ones_like(tt_hi1e6), u0 * tt_hi1e6, u0 * (tt_hi1e6 ** (2.0 * Delta_MC))]) / ss_hi1e6[:, None]
    th, _, _, _ = np.linalg.lstsq(Xw, cc_hi1e6 / ss_hi1e6, rcond=None)
    return (Xw @ th - cc_hi1e6 / ss_hi1e6) ** 2
rsq_0 = _res_sq_m3sf(ac_c1_summary["t_ge_1e6"][0]["ac"]); rsq_25 = _res_sq_m3sf(-0.025)
dec_rows = []
for lo_d, hi_d in [(1e-6, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1.1e-2)]:
    mb_d = (tt_hi1e6 >= lo_d) & (tt_hi1e6 < hi_d)
    dec_rows.append({"decade": f"[{lo_d:.0e},{hi_d:.0e})", "n": int(np.sum(mb_d)),
                     "chi2_mle": float(rsq_0[mb_d].sum()), "chi2_m025": float(rsq_25[mb_d].sum()),
                     "dchi2": float(rsq_25[mb_d].sum() - rsq_0[mb_d].sum())})
ac_c1_summary["decade_breakdown_m025"] = dec_rows
m_lp_ac = (t_all >= 1e-6) & (~((t_all > 2.5e-3) & (sig_all / cp_all < 1.2e-4)))
lp_rows = []
for lbl_lp, md_lp, cb_lp in [("c1=0", "no_c1", None), ("|c1|<=500", "bound_c1", 500.0), ("c1 free", "free_c1", None)]:
    st_lp = profile_ac_c1(t_all[m_lp_ac], cp_all[m_lp_ac], sig_all[m_lp_ac], alpha_CB, md_lp, c1_bound=cb_lp)
    lp_rows.append({"regime": lbl_lp, "N": int(np.sum(m_lp_ac)), "ac": st_lp["ac"],
                    "err_scaled": st_lp["err_scaled"], "dchi2_m025": st_lp["dchi2_m025"], "dchi2_m025_sc": st_lp["dchi2_m025_sc"]})
ac_c1_summary["low_power_subset_ac"] = lp_rows

# Check pair-correlated (r=0.58) robustness of the a_c^- c1 dichotomy on t >= 1e-6
from refit_raw_epaps import whiten_2x2 as _whiten_2x2_ac
from scipy.special import logsumexp
rows_hi_c = [(pq["t"], pq["cp"], pq["sigma_cp"], pid_i, "q") for pid_i, (pq, _) in enumerate(pairs) if pq["t"] >= 1e-6]
rows_hi_c += [(pn["t"], pn["cp"], pn["sigma_cp"], pid_i, "n") for pid_i, (_, pn) in enumerate(pairs) if pn["t"] >= 1e-6]
rows_hi_c += [(p["t"], p["cp"], p["sigma_cp"], -1, "s") for p in singles if p["t"] >= 1e-6]
rows_hi_c.sort(key=lambda r: r[0])
tt_hc = np.array([r[0] for r in rows_hi_c]); cc_hc = np.array([r[1] for r in rows_hi_c]); ss_hc = np.array([r[2] for r in rows_hi_c])
_bp_hc = {}
for idx_c, r_c in enumerate(rows_hi_c):
    if r_c[3] >= 0: _bp_hc.setdefault(r_c[3], []).append(idx_c)
cp_hc = [(v[0], v[1]) for v in _bp_hc.values() if len(v) == 2]
yw_hc = _whiten_2x2_ac(cc_hc, ss_hc, cp_hc, 0.58)
pair_corr_r58_out = []
print("\nPair-correlated (r=0.58) a_c^- check on t >= 1e-6:")
for lbl_hc, md_hc, cb_hc in [("c1=0", "no_c1", None), ("|c1|<=500", "bound_c1", 500.0), ("c1 free", "free_c1", None)]:
    def _c2_hc(ac_v):
        u0 = (tt_hc ** (-alpha_CB)) / alpha_CB
        col0 = u0 * (1.0 + ac_v * (tt_hc ** Delta_MC))
        X = np.column_stack([col0, np.ones_like(tt_hc), u0 * tt_hc, u0 * (tt_hc ** (2.0 * Delta_MC))]) if md_hc == "no_c1" else \
            np.column_stack([col0, np.ones_like(tt_hc), u0 * tt_hc, tt_hc, u0 * (tt_hc ** (2.0 * Delta_MC))])
        Xw = _whiten_2x2_ac(X, ss_hc, cp_hc, 0.58)
        if md_hc == "bound_c1":
            th = lsq_linear(Xw, yw_hc, bounds=([-np.inf, -np.inf, -np.inf, -cb_hc, -np.inf], [np.inf, np.inf, np.inf, cb_hc, np.inf])).x
        else:
            th, _, _, _ = np.linalg.lstsq(Xw, yw_hc, rcond=None)
        return float(np.sum((Xw @ th - yw_hc) ** 2))
    r_hc = minimize_scalar(_c2_hc, bounds=(-0.15, 0.05), method="bounded")
    c20_hc = _c2_hc(r_hc.x); c2_25_hc = _c2_hc(-0.025)
    c2r_hc = c20_hc / (len(tt_hc) - (5 if md_hc == "no_c1" else 6))
    def _rt_hc(sgn):
        lo, hi = 0.0, 0.001
        while _c2_hc(r_hc.x + sgn * hi) - c20_hc < c2r_hc and hi < 0.2: hi *= 2.0
        for _ in range(30):
            m = 0.5 * (lo + hi)
            if _c2_hc(r_hc.x + sgn * m) - c20_hc < c2r_hc: lo = m
            else: hi = m
        return 0.5 * (lo + hi)
    err_hc = 0.5 * (_rt_hc(+1) + _rt_hc(-1))
    pair_corr_r58_out.append({"regime": lbl_hc, "ac": float(r_hc.x), "err_scaled": err_hc,
                              "dchi2_m025": c2_25_hc - c20_hc, "dchi2_m025_sc": (c2_25_hc - c20_hc) / c2r_hc})
    print(f"  r=0.58, {lbl_hc:9s}: ac={r_hc.x:+.4f}±{err_hc:.4f}(sc) | Dc2(-0.025)={c2_25_hc-c20_hc:6.2f} (sc {(c2_25_hc-c20_hc)/c2r_hc:5.2f})")
ac_c1_summary["pair_corr_r58"] = pair_corr_r58_out

# Exact Bayesian Student-t marginal posterior of a_c^- over (theta, s^2, alpha, Delta)
# Analytically integrates over linear parameters and unknown variance scale s^2 (Jeffreys p(s^2)~1/s^2),
# and numerically integrates over theoretical (alpha, Delta) Gaussian priors via 7x5 Gauss-Hermite quadrature.
ac_bgrid = np.linspace(-0.12, 0.02, 141)
gh_x7, gh_w7 = np.polynomial.hermite.hermgauss(7)
gh_x5, gh_w5 = np.polynomial.hermite.hermgauss(5)
bayes_rows = []
print("\nExact Bayesian Student-t marginal posterior of a_c^- on t >= 1e-6 (marginalizing theta, s^2, alpha, Delta):")
for r_b in (0.0, 0.58):
    cp_b = cp_hc if r_b > 0 else ()
    yw_b = _whiten_2x2_ac(cc_hc, ss_hc, cp_b, r_b)
    N_hb = len(tt_hc)
    for p_lbl, amu, asd in [("Hasenbusch25", -0.015154, 0.000068), ("ChesterCB20", -0.01526, 0.00030)]:
        al_pts = amu + math.sqrt(2.0) * asd * gh_x7; al_lw = np.log(gh_w7 / math.sqrt(math.pi))
        dl_pts = 0.5300 + math.sqrt(2.0) * 0.0027 * gh_x5; dl_lw = np.log(gh_w5 / math.sqrt(math.pi))
        for c_lbl, cm, csd in [("c1=0", "zero", None), ("sig_c1=100", "gauss", 100.0),
                               ("sig_c1=500", "gauss", 500.0), ("c1_flat", "flat", None)]:
            p_lin = 4 if cm == "zero" else 5
            nu_eff = (N_hb - p_lin) if csd is None else (N_hb - (p_lin - 1))
            log_post = np.full(len(ac_bgrid), -np.inf)
            for ia, al_v in enumerate(al_pts):
                for idl, dl_v in enumerate(dl_pts):
                    u0 = (tt_hc ** (-al_v)) / al_v
                    w_u0 = _whiten_2x2_ac(u0, ss_hc, cp_b, r_b)
                    w_u0d = _whiten_2x2_ac(u0 * (tt_hc ** dl_v), ss_hc, cp_b, r_b)
                    w_1 = _whiten_2x2_ac(np.ones_like(tt_hc), ss_hc, cp_b, r_b)
                    w_u0t = _whiten_2x2_ac(u0 * tt_hc, ss_hc, cp_b, r_b)
                    w_u02d = _whiten_2x2_ac(u0 * (tt_hc ** (2.0 * dl_v)), ss_hc, cp_b, r_b)
                    w_t = _whiten_2x2_ac(tt_hc, ss_hc, cp_b, r_b) if cm != "zero" else None
                    l_ad = al_lw[ia] + dl_lw[idl]
                    for k, ac_v in enumerate(ac_bgrid):
                        col0 = w_u0 + ac_v * w_u0d
                        if cm == "zero":
                            Xw = np.column_stack([col0, w_1, w_u0t, w_u02d]); yp = yw_b
                        elif csd is None:
                            Xw = np.column_stack([col0, w_1, w_u0t, w_t, w_u02d]); yp = yw_b
                        else:
                            prow = np.zeros((1, 5)); prow[0, 3] = 1.0 / csd
                            Xw = np.vstack([np.column_stack([col0, w_1, w_u0t, w_t, w_u02d]), prow])
                            yp = np.concatenate([yw_b, [0.0]])
                        th, _, _, _ = np.linalg.lstsq(Xw, yp, rcond=None)
                        rss = float(np.sum((Xw @ th - yp) ** 2))
                        sv = np.linalg.svd(Xw, compute_uv=False)
                        ld_prec = 2.0 * float(np.sum(np.log(np.maximum(sv, 1e-30))))
                        log_post[k] = np.logaddexp(log_post[k], l_ad - 0.5 * nu_eff * math.log(rss) - 0.5 * ld_prec)
            log_post -= logsumexp(log_post)
            post = np.exp(log_post)
            mu_b = float(np.sum(post * ac_bgrid))
            sd_b = math.sqrt(float(np.sum(post * ((ac_bgrid - mu_b) ** 2))))
            ptail_b = float(np.sum(post[ac_bgrid >= -0.025]))
            bayes_rows.append({"r": r_b, "theory_prior": p_lbl, "c1_prior": c_lbl,
                               "mean": mu_b, "sd": sd_b, "p_ge_m025": ptail_b})
            print(f"  r={r_b:.2f} | {p_lbl:12s} | {c_lbl:10s}: a_c^- = {mu_b:+.4f} ± {sd_b:.4f} | P(a_c^- >= -0.025) = {ptail_b:.2e}")
ac_c1_summary["bayesian_marginal_posterior"] = bayes_rows

with open(os.path.join(BASE_DIR, "ac_c1_audit.json"), "w") as f:
    json.dump(ac_c1_summary, f, indent=2)
print("Saved ac_c1_audit.json")

# 2. Check free T_lambda shift (delta_T_lam in nK) at fixed alpha_CB = -0.01515!
print("\n================================================================================")
print("2. EFFECT OF A CONSTANT T_lambda SHIFT (delta_T_lam in nK) AT alpha_CB = -0.01515")
print("================================================================================")
for dT_nK in [-5.0, -3.0, -2.0, -1.0, 0.0, +1.0, +2.0, +3.0, +5.0]:
    t_sh = t_all + (dT_nK * 1e-9) / T_lam
    if np.any(t_sh <= 0):
        m = t_sh > 1e-10
    else:
        m = np.ones_like(t_sh, dtype=bool)
    o1 = fit_wegner_exact(t_sh[m], cp_all[m], sig_all[m], mode="M1_eq9")
    o3 = fit_wegner_exact(t_sh[m], cp_all[m], sig_all[m], mode="M3_scalefield")
    o3c = fit_wegner_exact(t_sh[m], cp_all[m], sig_all[m], mode="M3_scalefield", fixed_alpha=alpha_CB)
    print(f"  dT_lam={dT_nK:+4.1f} nK (N={np.sum(m):3d}): M1 alpha={o1['alpha']:+.5f} (chi2={o1['chi2']:6.1f}) | "
          f"M3 alpha={o3['alpha']:+.5f} (chi2={o3['chi2']:6.1f}, @CB chi2={o3c['chi2']:6.1f}, Dchi2={o3c['chi2']-o3['chi2']:5.1f})")

# Profiled delta_T_lam within the physical boundary (not crossing closest EPS bin t_min = 1.73 nK)
from refit_raw_epaps import fit_profile as fit_prof_tlam, ALPHA_CB as ALPHA_LIU
dT_grid = np.linspace(-1.7, 1.5, 65)
print("  Profiled delta_T_lam in [-1.7, +1.5] nK (without crossing closest 1.73 nK EPS bin; cf. Liu 2026: 3.8s):")
for mode_t, kw_t, lbl_t in [
    ("M3_scalefield", {}, "M3_scalefield"),
    ("M3_all3", {"reg_c1": 50.0, "reg_a01": 5.0, "reg_bc": 5.0}, "M3_all3 (nat priors)"),
    ("M3_all3", {}, "M3_all3 (unconst)"),
]:
    bf = (1e9, 0.0, 0.0, 1.0); bcb = (1e9, 0.0); bxy = (1e9, 0.0)
    for dTv in dT_grid:
        ts_v = t_all + (dTv * 1e-9) / T_lam
        of = fit_prof_tlam(ts_v, cp_all, sig_all, mode=mode_t, **kw_t)
        oc = fit_prof_tlam(ts_v, cp_all, sig_all, mode=mode_t, fixed_alpha=ALPHA_LIU, **kw_t)
        ox = fit_prof_tlam(ts_v, cp_all, sig_all, mode=mode_t, fixed_alpha=alpha_CB, **kw_t)
        if of["chi2"] < bf[0]: bf = (of["chi2"], float(dTv), of["alpha"], of["chi2_data"] / (of["dof"] - 1))
        if oc["chi2"] < bcb[0]: bcb = (oc["chi2"], float(dTv))
        if ox["chi2"] < bxy[0]: bxy = (ox["chi2"], float(dTv))
    z_cb_t = math.sqrt((bcb[0] - bf[0]) / bf[3])
    z_xy_t = math.sqrt((bxy[0] - bf[0]) / bf[3])
    print(f"    {lbl_t:22s}: free dT={bf[1]:+.2f} nK (a={bf[2]:+.5f}, c2={bf[0]:.2f}) | "
          f"@-0.01525: dT={bcb[1]:+.2f} nK, z={z_cb_t:.2f}s | @-0.01515: dT={bxy[1]:+.2f} nK, z={z_xy_t:.2f}s")

# 3. Check HRT_quiet + t < 1e-7 with vs without the 6-bin 92 nK mode-switch bump [9e-9, 3.5e-8)!
print("\n================================================================================")
print("3. HRT_quiet FULL 8-DECADE FIT WITH / WITHOUT 92 nK MODE-SWITCH BUMP [9e-9, 3.5e-8)")
print("================================================================================")
m_no92 = ~((tt_q_all >= 9e-9) & (tt_q_all < 3.5e-8))
for name, tt, cc, ss in [
    ("HRT_quiet + all t<1e-7 (N=115)", tt_q_all, cc_q_all, ss_q_all),
    ("HRT_quiet + t<1e-7 excl [9e-9,3.5e-8) (N=109)", tt_q_all[m_no92], cc_q_all[m_no92], ss_q_all[m_no92]),
    ("Full dataset excl [9e-9,3.5e-8) (N=184)", t_all[~((t_all>=9e-9)&(t_all<3.5e-8))],
                                                cp_all[~((t_all>=9e-9)&(t_all<3.5e-8))],
                                                sig_all[~((t_all>=9e-9)&(t_all<3.5e-8))]),
]:
    o1 = fit_wegner_exact(tt, cc, ss, mode="M1_eq9")
    o1c = fit_wegner_exact(tt, cc, ss, mode="M1_eq9", fixed_alpha=alpha_CB)
    o3 = fit_wegner_exact(tt, cc, ss, mode="M3_scalefield")
    o3c = fit_wegner_exact(tt, cc, ss, mode="M3_scalefield", fixed_alpha=alpha_CB)
    z3 = math.sqrt(max(0, (o3c["chi2"] - o3["chi2"]) / (o3["chi2"] / o3["dof"])))
    print(f"  {name:48s}: M1={o1['alpha']:+.5f}±{o1['err_scaled']:.5f} (Dchi2={o1c['chi2']-o1['chi2']:5.1f}) | "
          f"M3={o3['alpha']:+.5f}±{o3['err_scaled']:.5f} (chi2={o3['chi2']:.1f}/{o3['dof']}, Dchi2={o3c['chi2']-o3['chi2']:4.2f}, {z3:.2f}s)")

# 4. GLS SENSITIVITY CHECK: STEP AT t < 1e-6 vs ARCHIVAL SEG-3 (< 13 uK) COVARIANCE
print("\n================================================================================")
print("4. GLS COVARIANCE SENSITIVITY: t < 1e-6 STEP vs ARCHIVAL < 13 uK SENSITIVITY")
print("================================================================================")
def build_full_gls_cov(t, cp, sig, s_seg2_pct, s_seg3_const_pct, s_seg3_lin_pct, pair_r=0.3770, t_cut=None):
    N = len(t)
    C = np.diag(sig ** 2)
    if pair_r > 0:
        for i in range(N - 1):
            if t[i] >= 1e-7 and abs(t[i+1] - t[i]) / t[i] < 0.003:
                cov_ij = pair_r * sig[i] * sig[i+1]
                C[i, i+1] = cov_ij; C[i+1, i] = cov_ij
    if t_cut is None:
        t_cut = t_null2
    v2 = ((t > t_null2) & (t <= t_null1)).astype(float) * cp
    C += ((s_seg2_pct / 100.0) ** 2) * np.outer(v2, v2)
    v30 = (t <= t_cut).astype(float) * cp
    v31 = np.where(t <= t_cut, (1.0 - t / t_cut) * cp, 0.0)
    C += ((s_seg3_const_pct / 100.0) ** 2) * np.outer(v30, v30)
    C += ((s_seg3_lin_pct / 100.0) ** 2) * np.outer(v31, v31)
    return C

for label, s2, s3c, s3l, tc in [
    ("Lipa claimed xcal (0.0075%, 0.0075%, 0%)", 0.0075, 0.0075, 0.0, t_null2),
    ("Step prior t < 1e-6 (0.0075%, 0.06%, 0%)", 0.0075, 0.06, 0.0, 1e-6),
    ("Step prior t < 1e-6 (0.0075%, 0.12%, 0%)", 0.0075, 0.12, 0.0, 1e-6),
    ("Archival <13 uK (0.01%, 0.06%, 0.12%)", 0.01, 0.06, 0.12, t_null2),
]:
    C = build_full_gls_cov(t_all, cp_all, sig_all, s2, s3c, s3l, pair_r=0.3770, t_cut=tc)
    o1 = fit_gls(t_all, cp_all, C, "M1_eq9")
    o1c = fit_gls(t_all, cp_all, C, "M1_eq9", fixed_alpha=alpha_CB)
    o3 = fit_gls(t_all, cp_all, C, "M3_scalefield")
    o3c = fit_gls(t_all, cp_all, C, "M3_scalefield", fixed_alpha=alpha_CB)
    z1 = math.sqrt(max(0, (o1c["chi2"] - o1["chi2"]) / (o1["chi2"] / o1["dof"])))
    z3 = math.sqrt(max(0, (o3c["chi2"] - o3["chi2"]) / (o3["chi2"] / o3["dof"])))
    print(f"  {label:46s} | M1: {o1['alpha']:+.5f}±{o1['err_scaled']:.5f} (D={o1c['chi2']-o1['chi2']:5.1f}, {z1:.1f}s) | "
          f"M3: {o3['alpha']:+.5f}±{o3['err_scaled']:.5f} (D={o3c['chi2']-o3['chi2']:4.1f}, {z3:.1f}s)")

# 5. Compute exact profile likelihood curves Delta_chi2(alpha) for plotting & summary JSON!
print("\n================================================================================")
print("5. COMPUTING EXACT PROFILE LIKELIHOOD CURVES Delta_chi2(alpha) FOR ALL MODELS")
print("================================================================================")
al_grid = np.linspace(-0.0170, -0.0105, 131)
profiles = {"alpha_grid": al_grid.tolist()}

def compute_profile(tt, cc, ss, mode, C=None):
    c2s = []
    for a in al_grid:
        if C is None:
            c2s.append(fit_wegner_exact(tt, cc, ss, mode=mode, fixed_alpha=float(a))["chi2"])
        else:
            c2s.append(fit_gls(tt, cc, C, mode=mode, fixed_alpha=float(a))["chi2"])
    c2s = np.array(c2s)
    return (c2s - c2s.min()).tolist(), float(c2s.min())

profiles["M1_full"], _ = compute_profile(t_all, cp_all, sig_all, "M1_eq9")
profiles["M2_full"], _ = compute_profile(t_all, cp_all, sig_all, "M2_scalefield")
profiles["M3_full"], _ = compute_profile(t_all, cp_all, sig_all, "M3_scalefield")
profiles["M3_t_ge_1e6"], _ = compute_profile(t_all[t_all>=1e-6], cp_all[t_all>=1e-6], sig_all[t_all>=1e-6], "M3_scalefield")
profiles["M3_quiet_ge1e7"], _ = compute_profile(tt_q_no, cc_q_no, ss_q_no, "M3_scalefield")
profiles["M3_quiet_all"], _ = compute_profile(tt_q_all, cc_q_all, ss_q_all, "M3_scalefield")
profiles["M3_noisy_all"], _ = compute_profile(tt_n_all, cc_n_all, ss_n_all, "M3_scalefield")
C_step1e6 = build_full_gls_cov(t_all, cp_all, sig_all, 0.0075, 0.12, 0.0, pair_r=0.3770, t_cut=1e-6)
profiles["M3_GLS_step1e6"], _ = compute_profile(t_all, cp_all, sig_all, "M3_scalefield", C=C_step1e6)

with open(os.path.join(BASE_DIR, "profile_likelihoods.json"), "w") as f:
    json.dump(profiles, f, indent=1)
print("Saved profile_likelihoods.json")

# 6. Direct vector-EPS extraction of Fig. 20 (20vardev.eps) historical ground datasets at t >= 5e-3
eps20_path = os.path.join(BASE_DIR, "raw_eps", "20vardev.eps")
if os.path.exists(eps20_path):
    import re
    print("\n================================================================================")
    print("6. FIG. 20 (20vardev.eps) HISTORICAL GROUND-DATA SPREAD AT t >= 5e-3")
    print("================================================================================")
    txt20 = open(eps20_path, "r", errors="ignore").read()
    pat20 = re.compile(r'(\d+)\s+(\d+)\s+M\s+((?:-?\d+\s+-?\d+\s+R\s+)+)F')
    pts20 = []
    for m20 in pat20.finditer(txt20):
        x0, y0 = int(m20.group(1)), int(m20.group(2))
        st = [int(v) for v in re.findall(r'-?\d+', m20.group(3))]
        xs, ys = [x0], [y0]; cx, cy = x0, y0
        for k in range(0, len(st), 2):
            cx += st[k]; cy += st[k + 1]; xs.append(cx); ys.append(cy)
        pts20.append((0.5 * (min(xs) + max(xs)), 0.5 * (min(ys) + max(ys))))
    for pname, y0, ymid, y1 in [
        ("a: Fairbank 1957", 15736, 17313, 18891),
        ("b: Ahlers 1971", 12369, 13894, 15419),
        ("c: Gasparini & Moldover 1975", 9003, 10528, 12052),
    ]:
        sub20 = [(x, y) for x, y in pts20 if y0 <= y <= y1]
        xs = np.array([p[0] for p in sub20]); ys = np.array([p[1] for p in sub20])
        ts20 = 10.0 ** (-8.0 + (xs - 2664.0) / ((12824.0 - 2664.0) / 6.0))
        dv20 = 10.0 * (ys - ymid) / (y1 - ymid)
        mh = ts20 >= 5e-3
        print(f"  {pname:28s} (t>=5e-3, n={int(np.sum(mh)):2d}, t_max={ts20.max():.3e}): "
              f"mean={dv20[mh].mean():+.2f}%, range=[{dv20[mh].min():+.2f}%, {dv20[mh].max():+.2f}%], std={dv20[mh].std():.2f}%")