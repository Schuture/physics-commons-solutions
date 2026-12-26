"""Sub-question 1 for PC-012791:
Multi-EOS competing-timescale model mapping stellar black-hole birth channels
(Ch 1 BHSN, Ch 2 fallback, Ch 3 aborted, Ch 4 silent, NS) across Skyrme s_M
(m*/m_n in [0.55, 0.95]), s_P (P_SNM^(4) in [100, 150] MeV fm^-3), and 12
literature EOSs (LS180, LS220, SFHo, SRO, DD2, BHB_Lphi, FSU_Gold, H_Shen,
H_Shen_Lambda, Togashi, APR, LS375).

Protocol (strict separation of calibration vs blind tests):
  1. Fit ONLY the failed-SN accretion exponent beta (and optional xi-slope) to
     da Silva Schneider+2020 (2001.10434) failed-SN t_BH anchors (Eq. 9 baseline
     SRO + s40WH07 4 EOSs + u75WHW02 s_M/s_P + s50WH07 s_M/s_P).
  2. Verify exact failed-SN limit (eta_acc=1, t_rev->inf) and grid convergence.
  3. Blind out-of-sample tests on:
     - Eggenberger Andersen+2026 (2605.01405, 23 2D FLASH SFHo models)
     - Burrows+2025 (2412.07831 Table 1, 21 3D Fornax SFHo models)
     - SRO 0.95 stripped 39 Msun (xi_2.5=0.75, t_BH^2D=0.62s, t_BH^3D~1.0s)
     - Leave-one-suite-out calibration of post-revival accretion factor eta_acc.
  4. Quantify EOS-driven shifts (Delta xi_2.5, Delta M_CO) for:
     - Ch 3 / Ch 1 (high entropy s ~ 4.5-5.0; dominated by m* in s_M!)
     - Ch 1 / NS-or-Ch2 (intermediate entropy s ~ 2.6-3.8; both s_M and s_P!)
     - Ch 2 / NS cold fallback mass M_grav^max(s=0) (dominated by P_SNM in s_P!)
  5. Full parameter sensitivity sweep over (t_rev, dt_abort, eta_acc, t_max, M_0, f_hot).
"""
from __future__ import annotations
import json
import os
import numpy as np
from scipy.optimize import brentq, minimize

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def load_inputs():
    eos = json.load(open(os.path.join(OUT_DIR, "eos_clean.json")))
    cat = json.load(open(os.path.join(OUT_DIR, "catalog_outcomes.json")))
    return eos, cat


def build_eos_library(eos_data):
    lib = {}
    for grp, prefix in (("sM", "sM_"), ("sP", "sP_"), ("literature_EOS", "")):
        for k, d in eos_data[grp].items():
            lib[prefix + k] = {
                "group": grp,
                "name": k,
                "poly": np.array(d["poly"], dtype=float),
                "s_range": d["s_range"],
                "rms_Msun": d["rms_Msun"],
            }
            if grp in ("sM", "sP"):
                lib[prefix + k]["poly_env_lo"] = np.array(d["poly_env_lo"], dtype=float)
                lib[prefix + k]["poly_env_hi"] = np.array(d["poly_env_hi"], dtype=float)
    return lib


def build_track_interpolator(eos_data):
    """Strictly monotonic log-xi interpolation of the 5 clean Schneider+2020 Fig. 13 tracks
    (s50WH07, s25WH07, z25WHW02, s40WH07, u75WHW02; u40WHW02 had only 11 crossing-perturbed
    points and is excluded to prevent non-monotonic slope inversion).
    """
    names = ["s50WH07", "s25WH07", "z25WHW02", "s40WH07", "u75WHW02"]
    xis, m_pts, s_pts = [], [], []
    # Fit a clean linear-in-M slope per track on its reliable M range [1.85, 2.68]
    track_lines = []  # (log_xi, s_at_24, slope_ds_dM)
    for nm in names:
        t = eos_data["progenitor_tracks"][nm]
        lo = max(1.90, t["M_range"][0])
        hi = min(2.68, t["M_range"][1])
        mg = np.linspace(lo, hi, 25)
        sg = np.polyval(t["s_of_M_poly"], mg)
        # Fit straight line s(M) = s24 + slope*(M - 2.4) (enforce slope < -0.5 for cooling)
        sl, ic = np.polyfit(mg - 2.4, sg, 1)
        sl = min(float(sl), -0.8)
        track_lines.append((float(np.log(t["xi_25"])), float(ic), sl, nm, float(t["xi_25"])))
        xis.extend([t["xi_25"]] * len(mg))
        m_pts.extend(mg.tolist())
        s_pts.extend(sg.tolist())
    track_lines.sort(key=lambda r: r[0])
    lxs = np.array([r[0] for r in track_lines])
    s24s = np.array([r[1] for r in track_lines])
    sls = np.array([r[2] for r in track_lines])

    def _interp_extrap(x, xp, yp):
        if x <= xp[0]:
            m = (yp[1] - yp[0]) / (xp[1] - xp[0])
            return float(yp[0] + m * (x - xp[0]))
        if x >= xp[-1]:
            m = (yp[-1] - yp[-2]) / (xp[-1] - xp[-2])
            return float(yp[-1] + m * (x - xp[-1]))
        return float(np.interp(x, xp, yp))

    def s_of_M_xi(M: float, xi_25: float) -> float:
        lxi = float(np.log(np.clip(xi_25, 0.08, 1.8)))
        s24 = _interp_extrap(lxi, lxs, s24s)
        sl = float(np.interp(lxi, lxs, sls))  # clamp slope safely at edges
        return float(s24 + sl * (M - 2.4))

    # Fit RMS & LOPO RMS across the 5 clean tracks
    ms_a, xs_a, ss_a = np.array(m_pts), np.array(xis), np.array(s_pts)
    preds = np.array([s_of_M_xi(m, x) for m, x in zip(ms_a, xs_a)])
    fit_rms = float(np.sqrt(np.mean((ss_a - preds) ** 2)))
    lopo_rms = []
    for i, r in enumerate(track_lines):
        sub_lx = np.delete(lxs, i); sub_s24 = np.delete(s24s, i); sub_sl = np.delete(sls, i)
        mk = np.abs(xs_a - r[4]) < 1e-6
        pk = np.array([_interp_extrap(np.log(r[4]), sub_lx, sub_s24) + float(np.interp(np.log(r[4]), sub_lx, sub_sl)) * (m - 2.4) for m in ms_a[mk]])
        lopo_rms.append((r[3], round(float(np.sqrt(np.mean((ss_a[mk] - pk) ** 2))), 4)))

    return s_of_M_xi, {"valid_tracks": names, "excluded": ["u40WHW02 (11 pts, non-monotonic)"], "fit_rms_s": round(fit_rms, 4), "lopo_rms_s": lopo_rms}


def eval_eos_poly(poly: np.ndarray, s: float, s_hi: float = 5.0, dpoly: np.ndarray | None = None) -> float:
    """Evaluate EOS M_max(s) polynomial with linear-tangent continuation above s_hi."""
    sc = float(np.clip(s, 0.0, 6.5))
    if sc <= s_hi:
        return float(np.polyval(poly, sc))
    y0 = float(np.polyval(poly, s_hi))
    dp = np.polyder(poly) if dpoly is None else dpoly
    sl = max(0.0, float(np.polyval(dp, s_hi)))
    return y0 + sl * (sc - s_hi)


def solve_crossing(eos_poly, s_of_M_xi, xi_25: float, f_hot: float = 1.0,
                   m_lo: float = 1.70, m_hi: float = 3.60, n_scan: int = 240,
                   s_hi: float = 4.95):
    """Find (s_cross, M_cross) where f_hot * M_max(s; EOS) == M on progenitor track s(M; xi_25)."""
    dpoly = np.polyder(eos_poly)
    mg = np.linspace(m_lo, m_hi, n_scan)
    def f(m):
        return f_hot * eval_eos_poly(eos_poly, s_of_M_xi(m, xi_25), s_hi=s_hi, dpoly=dpoly) - m
    diff = np.array([f(float(m)) for m in mg])
    idx = np.where((diff[:-1] >= 0.0) & (diff[1:] < 0.0))[0]
    if len(idx) == 0:
        mc = m_lo if diff[0] < 0 else m_hi
        return float(np.clip(s_of_M_xi(mc, xi_25), 0.0, 6.5)), float(mc)
    i = int(idx[0])
    mc = brentq(f, float(mg[i]), float(mg[i + 1]), xtol=1e-6)
    sc = float(np.clip(s_of_M_xi(mc, xi_25), 0.0, 6.5))
    return sc, float(mc)


def main():
    eos_data, cat = load_inputs()
    lib = build_eos_library(eos_data)
    s_of_M_xi, trk_diag = build_track_interpolator(eos_data)
    print("Track surface fit:", trk_diag)

    # Check crossings on baseline SRO for the 6 Schneider+2020 progenitors
    sro_poly = lib["SRO"]["poly"]
    print("\n=== [1] SRO crossing check (s_cross, M_cross) for 6 Schneider+2020 progs ===")
    for nm, t in eos_data["progenitor_tracks"].items():
        sc, mc = solve_crossing(sro_poly, s_of_M_xi, t["xi_25"])
        print(f"  {nm:10s} (xi={t['xi_25']:.3f}): s_cross={sc:.3f}, M_cross={mc:.3f} Msun")

    # Exact Eq. (9) baseline SRO failed-SN time (45 Sukhbold+2018 & 6 WH)
    A_s18, b_s18 = 0.361, 1.643
    A_wh6, b_wh6 = 0.332, 1.728

    def t_sro(xi, use_wh6=False):
        return (A_wh6 * xi ** (-b_wh6)) if use_wh6 else (A_s18 * xi ** (-b_s18))

    # Calibrate 1-parameter accretion exponent beta (and test 2-param beta(xi)) strictly to 2001.10434 anchors!
    anchors_def = [
        # (xi_25, eos_key, poly_field, t_obs_s, use_wh6, label)
        (0.544, "LS180", "poly", 0.40, True, "s40WH07_LS180"),
        (0.544, "SFHo",  "poly", 0.58, True, "s40WH07_SFHo"),
        (0.544, "SRO",   "poly", 0.81, True, "s40WH07_SRO"),
        (0.544, "DD2",   "poly", 1.03, True, "s40WH07_DD2"),
        # u75WHW02 extremes (2001.10434 text: s_M [0.240, 0.592]s, s_P [0.412, 0.478]s)
        (0.879, "sM_m0.95", "poly_env_lo", 0.240, True, "u75_sM_softest"),
        (0.879, "sM_m0.55", "poly_env_hi", 0.592, True, "u75_sM_stiffest"),
        (0.879, "sP_P100.0", "poly_env_lo", 0.412, True, "u75_sP_softest"),
        (0.879, "sP_P150.0", "poly_env_hi", 0.478, True, "u75_sP_stiffest"),
        # s50WH07 extremes (2001.10434 text: s_M [3.4, 4.7]s, s_P [3.5, 5.2]s)
        (0.221, "sM_m0.95", "poly_env_lo", 3.4, True, "s50_sM_softest"),
        (0.221, "sM_m0.55", "poly_env_hi", 4.7, True, "s50_sM_stiffest"),
        (0.221, "sP_P100.0", "poly_env_lo", 3.5, True, "s50_sP_softest"),
        (0.221, "sP_P150.0", "poly_env_hi", 5.2, True, "s50_sP_stiffest"),
    ]
    # Note: poly_env_lo is min M (softest EOS) and poly_env_hi is max M (stiffest EOS)
    # Precompute crossings for all 12 anchors (using each EOS's valid upper s_range!)
    anc_cross = []
    for xi, ek, pf, tobs, wh, lbl in anchors_def:
        p = lib[ek][pf]
        s_hi_e = min(float(lib[ek]["s_range"][1]), 4.95)
        sc, mc = solve_crossing(p, s_of_M_xi, xi, s_hi=s_hi_e)
        ssro, msro = solve_crossing(sro_poly, s_of_M_xi, xi, s_hi=min(float(lib["SRO"]["s_range"][1]), 4.95))
        anc_cross.append((xi, ek, lbl, tobs, t_sro(xi, wh), sc, mc, ssro, msro))

    M0_BASE = 1.40

    def pred_tbh(mc, msro, tsro, beta, m0=M0_BASE):
        return tsro * (max(mc - m0, 0.05) / max(msro - m0, 0.05)) ** (1.0 / beta)

    # Fit 1-parameter global beta (minimizing sum of squared log-residuals across all 12 anchors)
    def loss_1p(x):
        beta = float(x[0])
        if beta <= 0.05 or beta >= 2.0:
            return 1e9
        return sum((np.log(pred_tbh(mc, msro, tsro, beta)) - np.log(tobs)) ** 2
                   for _, _, _, tobs, tsro, _, mc, _, msro in anc_cross)

    res_1p = minimize(loss_1p, [0.35], method="Nelder-Mead")
    beta_1p = float(res_1p.x[0])

    # Also test 2-parameter beta(xi) = b0 + b1 * ln(xi / 0.5) (physically: low-xi cools slower/decelerates)
    def loss_2p(x):
        b0, b1 = float(x[0]), float(x[1])
        tot = 0.0
        for xi, _, _, tobs, tsro, _, mc, _, msro in anc_cross:
            bt = b0 + b1 * np.log(xi / 0.5)
            if bt <= 0.08 or bt >= 2.0:
                return 1e9
            tot += (np.log(pred_tbh(mc, msro, tsro, bt)) - np.log(tobs)) ** 2
        return tot

    res_2p = minimize(loss_2p, [beta_1p, 0.0], method="Nelder-Mead")
    b0_2p, b1_2p = float(res_2p.x[0]), float(res_2p.x[1])

    # Also test EOS-crossing-only relative scaling anchored to s40WH07 exact t_BH = 0.81 s!
    print(f"\n=== [2] Calibration to 12 Schneider+2020 anchors (1-param beta={beta_1p:.3f}; 2-param b0={b0_2p:.3f}, b1={b1_2p:.3f}) ===")
    cal_rows = []
    rel_1p, rel_2p = [], []
    for xi, ek, lbl, tobs, tsro, sc, mc, ssro, msro in anc_cross:
        p1 = pred_tbh(mc, msro, tsro, beta_1p)
        p2 = pred_tbh(mc, msro, tsro, b0_2p + b1_2p * np.log(xi / 0.5))
        e1 = (p1 - tobs) / tobs
        e2 = (p2 - tobs) / tobs
        rel_1p.append(abs(e1)); rel_2p.append(abs(e2))
        cal_rows.append({
            "label": lbl, "xi_25": xi, "eos": ek, "s_cross": round(sc, 3), "M_cross": round(mc, 3),
            "t_obs": tobs, "t_pred_1p": round(p1, 3), "rel_err_1p": round(e1, 4),
            "t_pred_2p": round(p2, 3), "rel_err_2p": round(e2, 4),
        })
        print(f"  {lbl:17s} (xi={xi:.3f}, s={sc:.2f}, M={mc:.3f}): obs={tobs:5.3f}s | 1p={p1:5.3f}s ({e1*100:+5.1f}%) | 2p={p2:5.3f}s ({e2*100:+5.1f}%)")
    print(f"  Median/Max |rel err|: 1-param={np.median(rel_1p)*100:.1f}% / {np.max(rel_1p)*100:.1f}% | 2-param={np.median(rel_2p)*100:.1f}% / {np.max(rel_2p)*100:.1f}%")

    # Also test median-poly (no env_lo/hi) calibration on the same 12 anchors
    anc_med = []
    for xi, ek, pf, tobs, wh, lbl in anchors_def:
        p = lib[ek]["poly"]
        s_hi_e = min(float(lib[ek]["s_range"][1]), 4.95)
        sc_m, mc_m = solve_crossing(p, s_of_M_xi, xi, s_hi=s_hi_e)
        _, msro_m = solve_crossing(sro_poly, s_of_M_xi, xi, s_hi=min(float(lib["SRO"]["s_range"][1]), 4.95))
        anc_med.append((tobs, t_sro(xi, wh), mc_m, msro_m))
    res_med = minimize(lambda x: sum((np.log(pred_tbh(mc, ms, ts, float(x[0]))) - np.log(to)) ** 2 for to, ts, mc, ms in anc_med) if 0.05 < x[0] < 2.0 else 1e9, [0.40], method="Nelder-Mead")
    beta_med_poly = float(res_med.x[0])
    rel_med_poly = [abs((pred_tbh(mc, ms, ts, beta_med_poly) - to) / to) for to, ts, mc, ms in anc_med]
    print(f"  [Check] Median-poly (no env_lo/hi): beta={beta_med_poly:.4f}, med={np.median(rel_med_poly)*100:.2f}%, max={np.max(rel_med_poly)*100:.2f}%")

    # Helper: failed-SN collapse time t_BH^fail(xi, eos) using 1-param beta (and check 2-param in sensitivity!)
    def t_bh_fail(xi: float, eos_key: str, beta: float = beta_1p, m0: float = M0_BASE,
                  f_hot: float = 1.0, use_wh6: bool = False, poly_field: str = "poly"):
        s_hi_e = min(float(lib[eos_key]["s_range"][1]), 4.95)
        sc, mc = solve_crossing(lib[eos_key][poly_field], s_of_M_xi, xi, f_hot=f_hot, s_hi=s_hi_e)
        _, msro = solve_crossing(sro_poly, s_of_M_xi, xi, f_hot=f_hot, s_hi=min(float(lib["SRO"]["s_range"][1]), 4.95))
        return pred_tbh(mc, msro, t_sro(xi, use_wh6), beta, m0), sc, mc

    # --- [3] Blind out-of-sample tests on SFHo (EA26 23 2D, Burrows25 21 3D, SRO 0.95 2D/3D) ---
    print("\n=== [3] Blind Out-of-Sample Tests (NO retuning of EOS or beta!) ===")
    # (a) SRO 0.95 stripped 39 Msun (xi_2.5 = 0.75, SRO EOS, 2605.01405 p. 16)
    t_sro95_s18 = t_sro(0.75, use_wh6=False)
    t_sro95_wh6 = t_sro(0.75, use_wh6=True)
    print(f"  SRO 0.95 (xi=0.75, SRO): fail-SN pred = {t_sro95_s18:.3f}s (S18) / {t_sro95_wh6:.3f}s (WH6) vs 2D=0.62s (0.50s 2x res), 3D~1.0s")

    # (b) Eggenberger Andersen+2026 (23 2D FLASH SFHo models)
    ea_rows = cat["eggenberger_andersen_2026"]["models_23"]
    ea_tbh_pts = [p[0] for p in cat["eggenberger_andersen_2026"]["fig5_bh_endpoints"]]
    ea_eval = []
    for r in ea_rows:
        tf, sc, mc = t_bh_fail(r["xi_25"], "SFHo")
        ea_eval.append({**r, "t_fail_SFHo_pred": round(tf, 3), "s_cross": round(sc, 3), "M_cross": round(mc, 3)})
    bh_tf = [r["t_fail_SFHo_pred"] for r in ea_eval if r["outcome"] == "BHSN_Ch1"]
    nb_tf = [r["t_fail_SFHo_pred"] for r in ea_eval if r["outcome"] != "BHSN_Ch1"]
    print(f"  EA26 23 SFHo models:")
    print(f"    18 BHSNe: xi=[{min(r['xi_25'] for r in ea_eval if r['outcome']=='BHSN_Ch1'):.3f}, {max(r['xi_25'] for r in ea_eval if r['outcome']=='BHSN_Ch1'):.3f}], t_fail_SFHo=[{min(bh_tf):.3f}, {max(bh_tf):.3f}]s vs actual EA26 t_BH=[{min(ea_tbh_pts):.2f}, {max(ea_tbh_pts):.2f}]s")
    print(f"    5 non-BH (2s): xi={[r['xi_25'] for r in ea_eval if r['outcome']!='BHSN_Ch1']}, t_fail_SFHo={[round(x,2) for x in nb_tf]}s")
    # Effective post-revival accretion slowing factor eta_acc = t_fail / t_BH (fastest and median!)
    # Match sorted predicted t_fail (ascending) with sorted EA26 Fig 5 t_BH (15 distinct points)
    bh_tf_sorted = sorted(bh_tf)
    eta_fast = bh_tf_sorted[0] / ea_tbh_pts[0]
    eta_slow = bh_tf_sorted[-1] / ea_tbh_pts[-1]
    print(f"    Implied post-revival slowing t_fail(SFHo)/t_BH_EA26: fastest={eta_fast:.2f}, slowest={eta_slow:.2f}")

    # (c) Burrows+2025 (21 3D Fornax SFHo models)
    bv_rows = cat["burrows_2025_table1"]
    bv_eval = []
    for r in bv_rows:
        xi = r["xi_25"]
        if xi >= 0.08:
            tf, sc, mc = t_bh_fail(xi, "SFHo")
        else:
            tf, sc, mc = float("inf"), 0.0, float(np.polyval(lib["SFHo"]["poly"], 0.1))
        bv_eval.append({**r, "t_fail_SFHo_pred": (round(tf, 3) if np.isfinite(tf) else None), "s_cross": round(sc, 3)})
    print("  Burrows+2025 3D Fornax SFHo (6 BH + highest-xi NS):")
    for r in bv_eval:
        if r["channel"] != "NS" or r["xi_25"] >= 0.25:
            print(f"    m={r['model']:6s} xi={r['xi_25']:6.3f} {r['channel']:15s} t_obs={r['t_bh_or_max_s']:5.3f}s | t_fail_SFHo={str(r['t_fail_SFHo_pred']):>7s}s | s={r['s_cross']:.2f}")

    # Direct competing-timescale classification accuracy on EA26 + Burrows25 using simple post-revival law:
    #   t_BH^BHSN(xi, EOS) = t_rev + (t_fail(xi, EOS) - t_rev) / eta_acc   (for t_fail > t_rev)
    #   Ch 3 (aborted): t_fail <= t_rev + dt_abort
    #   Ch 1 (BHSN):    t_fail > t_rev + dt_abort  AND  t_BH^BHSN <= t_max
    #   NS/Ch2:         t_BH^BHSN > t_max (Ch 2 vs NS decided by M_fallback > M_max(s=0))
    #   Note: Ch 4 (silent, xi <= 0.12) is explicitly outside the high-xi PNS-TOV mechanism!
    def classify_high_xi(xi, eos_key, t_rev=0.30, dt_abort=0.25, eta_acc=0.35, t_max=5.0,
                         beta=beta_1p, m0=M0_BASE, f_hot=1.0):
        tf, sc, mc = t_bh_fail(xi, eos_key, beta=beta, m0=m0, f_hot=f_hot)
        if tf <= t_rev + dt_abort:
            return "Ch3", tf, sc, mc
        t_bhsn = t_rev + (tf - t_rev) / max(eta_acc, 0.05)
        if t_bhsn <= t_max:
            return "Ch1", t_bhsn, sc, mc
        return "NS_or_Ch2", t_bhsn, sc, mc

    # Check Burrows+2025 implied eta_acc for m40 (1.76s) and m19.56 (3.89s) and m100 (0.442s Ch3!)
    tf_100, _, _ = t_bh_fail(0.81, "SFHo")
    tf_40, _, _ = t_bh_fail(0.54, "SFHo")
    tf_1956, _, _ = t_bh_fail(0.45, "SFHo")
    eta_b40 = (tf_40 - 0.30) / (1.760 - 0.30)
    eta_b19 = (tf_1956 - 0.30) / (3.890 - 0.30)
    print(f"  Burrows+2025 exact implied eta_acc (t_rev=0.30s): m40={eta_b40:.3f}, m19.56={eta_b19:.3f}; m100 t_fail={tf_100:.3f}s (obs Ch3 0.442s, err={(tf_100-0.442)/0.442*100:+.1f}%!)")

    # Leave-one-suite-out check: calibrate eta_acc on Burrows25 (mean of m40, m19.56) -> test on EA26, and vice versa!
    eta_from_b25 = 0.5 * (eta_b40 + eta_b19)
    eta_from_ea_fast_slow = 0.5 * ((bh_tf_sorted[0] - 0.30) / (ea_tbh_pts[0] - 0.30) + (bh_tf_sorted[-1] - 0.30) / (ea_tbh_pts[-1] - 0.30))
    def eval_eta_on_b25(eta, t_max=5.0):
        # Exclude Ch 4 (12.25, 14) and evaluate binary BH(Ch1+Ch3) vs non-(Ch1+Ch3)
        tp = fp = tn = fn = 0
        for r in bv_rows:
            if r["channel"] == "BH_Ch4_silent":
                continue
            truth_bh = r["channel"] in ("BH_Ch1_BHSN", "BH_Ch3_aborted")
            if r["xi_25"] < 0.08:
                pred = False
            else:
                ch, _, _, _ = classify_high_xi(r["xi_25"], "SFHo", eta_acc=eta, t_max=t_max)
                pred = ch in ("Ch1", "Ch3")
            if pred and truth_bh: tp += 1
            elif pred and not truth_bh: fp += 1
            elif (not pred) and (not truth_bh): tn += 1
            else: fn += 1
        return {"correct": tp + tn, "total": tp + fp + tn + fn, "TP": tp, "FP": fp, "TN": tn, "FN": fn,
                "maj_baseline": max(tp + fn, fp + tn)}

    def eval_eta_on_ea26(eta, t_max=5.0):
        tp = fp = tn = fn = 0
        for r in ea_rows:
            if r["outcome"] == "evolving_2s":
                continue
            truth_bh = (r["outcome"] == "BHSN_Ch1")
            ch, _, _, _ = classify_high_xi(r["xi_25"], "SFHo", eta_acc=eta, t_max=t_max)
            pred = ch in ("Ch1", "Ch3")
            if pred and truth_bh: tp += 1
            elif pred and not truth_bh: fp += 1
            elif (not pred) and (not truth_bh): tn += 1
            else: fn += 1
        return {"correct": tp + tn, "total": tp + fp + tn + fn, "TP": tp, "FP": fp, "TN": tn, "FN": fn,
                "maj_baseline": max(tp + fn, fp + tn)}

    l_ea5 = eval_eta_on_ea26(eta_from_b25, 5.0)
    l_ea2 = eval_eta_on_ea26(eta_from_b25, 2.0)
    l_b25 = eval_eta_on_b25(eta_from_ea_fast_slow, 5.0)
    print(f"  LOSO eta_acc: B25->{eta_from_b25:.3f} gives EA26(t_max=5s)={l_ea5}, EA26(t_max=2s)={l_ea2}; EA26->{eta_from_ea_fast_slow:.3f} gives B25={l_b25}")

    # Verify EXACT failed-SN limit (eta_acc=1.0, t_rev=0.0, t_max=1e6): every xi gives t_BH == t_fail!
    lim_errs = []
    for xi in (0.25, 0.40, 0.544, 0.70, 0.879):
        tf, _, _ = t_bh_fail(xi, "SRO")
        _, tb, _, _ = classify_high_xi(xi, "SRO", t_rev=0.0, dt_abort=0.0, eta_acc=1.0, t_max=1e6)
        lim_errs.append(abs(tb - tf) / tf)
    print(f"  Failed-SN limit check (eta=1, t_rev=0): max rel diff = {max(lim_errs):.2e}")

    # --- [4] Empirical xi_2.5 <-> M_CO mapping (solar-Z EA26 + Maltsev+2025) ---
    m_co_x, m_co_y = [], []
    for r in ea_rows:
        if r["M_CO"] is not None:
            m_co_x.append(r["xi_25"]); m_co_y.append(r["M_CO"])
    for r in cat["maltsev_2025"]["models_3d_29"]:
        if r["model"].startswith("s") and r["xi_25"] is not None and r["xi_25"] >= 0.20:
            m_co_x.append(r["xi_25"]); m_co_y.append(r["M_CO"])
    mc_x = np.array(m_co_x); mc_y = np.array(m_co_y)
    # Fit linear M_CO(xi_2.5) and report R^2 and residual scatter (honest!)
    mco_c = np.polyfit(mc_x, mc_y, 1)
    mco_res = mc_y - np.polyval(mco_c, mc_x)
    mco_r2 = float(1.0 - np.var(mco_res) / np.var(mc_y))
    mco_rms = float(np.sqrt(np.mean(mco_res ** 2)))
    print(f"\n=== [4] Solar-Z M_CO(xi_2.5) fit (n={len(mc_x)}): M_CO = {mco_c[0]:.2f}*xi + {mco_c[1]:.2f}, R^2={mco_r2:.3f}, RMS={mco_rms:.2f} Msun ===")

    # --- [5] Multi-EOS boundary shifts (xi_crit^Ch3, xi_crit^Ch1, M_max(0)^Ch2) ---
    def find_xi_crit(eos_key: str, t_target_fail: float, beta=beta_1p, m0=M0_BASE, f_hot=1.0,
                     xi_lo=0.15, xi_hi=1.40):
        def g(xi):
            return t_bh_fail(xi, eos_key, beta=beta, m0=m0, f_hot=f_hot)[0] - t_target_fail
        glo, ghi = g(xi_lo), g(xi_hi)
        if glo <= 0:
            return xi_lo
        if ghi >= 0:
            return xi_hi
        return float(brentq(g, xi_lo, xi_hi, xtol=1e-5))

    # Baseline thresholds:
    #   Ch 3 / Ch 1: t_fail = t_rev + dt_abort = 0.30 + 0.25 = 0.55 s
    #   Ch 1 / NS-Ch2: t_BHSN = t_max = 5.0 s with eta_acc = 0.23 (median of B25 m40/m19.56 & EA26!)
    #                  -> t_fail = 0.30 + 0.23*(5.0-0.30) = 1.381 s (xi_Ch1(SFHo) ~ 0.35!)
    T_CH3_BASE = 0.55
    ETA_BASE = 0.23
    T_REV_BASE = 0.30
    T_MAX_BASE = 5.0
    T_CH1_BASE = T_REV_BASE + ETA_BASE * (T_MAX_BASE - T_REV_BASE)  # 1.381 s

    eos_order = [
        "sM_m0.55", "sM_m0.65", "sM_m0.75", "sM_m0.85", "sM_m0.95",
        "sP_P100.0", "sP_P112.5", "sP_P125.0", "sP_P137.5", "sP_P150.0",
        "LS180", "LS220", "SFHo", "SRO", "DD2", "BHB_Lphi", "FSU_Gold",
        "H_Shen", "H_Shen_Lambda", "Togashi", "APR", "LS375",
    ]
    print(f"\n=== [5] Multi-EOS Boundary Shifts (relative to SFHo; baseline t_Ch3={T_CH3_BASE:.2f}s, t_Ch1={T_CH1_BASE:.2f}s) ===")
    xi_ch3_sfho = find_xi_crit("SFHo", T_CH3_BASE)
    xi_ch1_sfho = find_xi_crit("SFHo", T_CH1_BASE)
    m0_sfho = float(np.polyval(lib["SFHo"]["poly"], 0.05))
    shift_rows = []
    for ek in eos_order:
        xc3 = find_xi_crit(ek, T_CH3_BASE)
        xc1 = find_xi_crit(ek, T_CH1_BASE)
        m_cold = float(np.polyval(lib[ek]["poly"], 0.05))
        s3, m3 = solve_crossing(lib[ek]["poly"], s_of_M_xi, xc3)
        s1, m1 = solve_crossing(lib[ek]["poly"], s_of_M_xi, xc1)
        row = {
            "eos": ek, "group": lib[ek]["group"],
            "xi_Ch3": round(xc3, 4), "dxi_Ch3_vs_SFHo": round(xc3 - xi_ch3_sfho, 4),
            "dMCO_Ch3_vs_SFHo": round(float(mco_c[0] * (xc3 - xi_ch3_sfho)), 2), "s_Ch3": round(s3, 2),
            "xi_Ch1": round(xc1, 4), "dxi_Ch1_vs_SFHo": round(xc1 - xi_ch1_sfho, 4),
            "dMCO_Ch1_vs_SFHo": round(float(mco_c[0] * (xc1 - xi_ch1_sfho)), 2), "s_Ch1": round(s1, 2),
            "M_cold_Ch2": round(m_cold, 3), "dM_cold_vs_SFHo": round(m_cold - m0_sfho, 3),
        }
        shift_rows.append(row)
        print(f"  {ek:14s} | Ch3: xi={xc3:.3f} ({row['dxi_Ch3_vs_SFHo']:+.3f}, s={s3:.2f}) | Ch1: xi={xc1:.3f} ({row['dxi_Ch1_vs_SFHo']:+.3f}, s={s1:.2f}) | Ch2 M(0)={m_cold:.3f} ({row['dM_cold_vs_SFHo']:+.3f})")

    # --- [6] Sensitivity sweep over (t_rev, dt_abort, eta_acc, t_max, M_0, f_hot, beta) ---
    print("\n=== [6] Parameter Sensitivity Sweep on Key EOS Shifts ===")
    def span(e1, e2, t_tgt, beta=beta_1p, m0=M0_BASE, f_hot=1.0):
        return find_xi_crit(e1, t_tgt, beta=beta, m0=m0, f_hot=f_hot) - find_xi_crit(e2, t_tgt, beta=beta, m0=m0, f_hot=f_hot)

    sweeps = {
        "sM_span_m0.55_minus_m0.95": {},
        "sP_span_P150_minus_P100": {},
        "DD2_minus_LS220": {},
        "DD2_minus_LS180": {},
        "SRO_minus_SFHo": {},
    }
    pairs = [
        ("sM_span_m0.55_minus_m0.95", "sM_m0.55", "sM_m0.95"),
        ("sP_span_P150_minus_P100", "sP_P150.0", "sP_P100.0"),
        ("DD2_minus_LS220", "DD2", "LS220"),
        ("DD2_minus_LS180", "DD2", "LS180"),
        ("SRO_minus_SFHo", "SRO", "SFHo"),
    ]
    cases = [
        ("baseline",        0.55, 1.381, beta_1p, 1.40, 1.00),
        ("tCh3_0.35s",      0.35, 1.381, beta_1p, 1.40, 1.00),
        ("tCh3_0.80s",      0.80, 1.381, beta_1p, 1.40, 1.00),
        ("eta_0.15_tmax5",  0.55, 1.005, beta_1p, 1.40, 1.00),
        ("eta_0.35_tmax5",  0.55, 1.945, beta_1p, 1.40, 1.00),
        ("eta_0.55_tmax5",  0.55, 2.885, beta_1p, 1.40, 1.00),
        ("tmax_2s_eta0.23", 0.55, 0.691, beta_1p, 1.40, 1.00),
        ("tmax_10s_eta0.23",0.55, 2.531, beta_1p, 1.40, 1.00),
        ("beta_0.30",       0.55, 1.381, 0.30,    1.40, 1.00),
        ("beta_0.65",       0.55, 1.381, 0.65,    1.40, 1.00),
        ("M0_1.25",         0.55, 1.381, beta_1p, 1.25, 1.00),
        ("M0_1.55",         0.55, 1.381, beta_1p, 1.55, 1.00),
        ("fhot_0.99",       0.55, 1.381, beta_1p, 1.40, 0.99),
    ]
    for pname, e1, e2 in pairs:
        ch3_vals, ch1_vals = [], []
        for cname, tc3, tc1, bt, m0v, fh in cases:
            v3 = span(e1, e2, tc3, beta=bt, m0=m0v, f_hot=fh)
            v1 = span(e1, e2, tc1, beta=bt, m0=m0v, f_hot=fh)
            sweeps[pname][cname] = {"dxi_Ch3": round(v3, 4), "dxi_Ch1": round(v1, 4)}
            ch3_vals.append(v3); ch1_vals.append(v1)
        print(f"  {pname:26s} | Ch3 dxi: base={ch3_vals[0]:+.3f}, range=[{min(ch3_vals):+.3f}, {max(ch3_vals):+.3f}] | Ch1 dxi: base={ch1_vals[0]:+.3f}, range=[{min(ch1_vals):+.3f}, {max(ch1_vals):+.3f}]")

    # Root-finder grid convergence check (n_scan = 120, 240, 480, 960)
    grid_conv = []
    for ns in (120, 240, 480, 960):
        sc_g, mc_g = solve_crossing(lib["SFHo"]["poly"], s_of_M_xi, 0.544, n_scan=ns)
        grid_conv.append({"n_scan": ns, "s_cross": round(sc_g, 7), "M_cross": round(mc_g, 7)})
    print("\nGrid convergence (SFHo, xi=0.544):", grid_conv)

    # Compute exact s_M vs s_P dominance ratios at Ch3, Ch1, late fallback (s~2.6), Ch2, and env_hi/env_lo
    def find_xi_crit_pf(eos_key: str, t_target_fail: float, poly_field: str):
        def g(xi):
            return t_bh_fail(xi, eos_key, poly_field=poly_field)[0] - t_target_fail
        if g(0.10) <= 0: return 0.10
        if g(1.40) >= 0: return 1.40
        return float(brentq(g, 0.10, 1.40, xtol=1e-5))

    sm_ch3 = sweeps["sM_span_m0.55_minus_m0.95"]["baseline"]["dxi_Ch3"]
    sp_ch3 = sweeps["sP_span_P150_minus_P100"]["baseline"]["dxi_Ch3"]
    sm_ch1 = sweeps["sM_span_m0.55_minus_m0.95"]["baseline"]["dxi_Ch1"]
    sp_ch1 = sweeps["sP_span_P150_minus_P100"]["baseline"]["dxi_Ch1"]
    # Low-entropy s50WH07-like fallback (t_fail = 4.0 s, s ~ 2.6)
    sm_s26 = find_xi_crit("sM_m0.55", 4.0, xi_lo=0.10) - find_xi_crit("sM_m0.95", 4.0, xi_lo=0.10)
    sp_s26 = find_xi_crit("sP_P150.0", 4.0, xi_lo=0.10) - find_xi_crit("sP_P100.0", 4.0, xi_lo=0.10)
    # Full envelope spans (Delta m* in [-0.10,+0.30], P_PNM in [160,240])
    sm_ch3_env = find_xi_crit_pf("sM_m0.55", 0.55, "poly_env_hi") - find_xi_crit_pf("sM_m0.95", 0.55, "poly_env_lo")
    sp_ch3_env = find_xi_crit_pf("sP_P150.0", 0.55, "poly_env_hi") - find_xi_crit_pf("sP_P100.0", 0.55, "poly_env_lo")
    sm_ch1_env = find_xi_crit_pf("sM_m0.55", 1.381, "poly_env_hi") - find_xi_crit_pf("sM_m0.95", 1.381, "poly_env_lo")
    sp_ch1_env = find_xi_crit_pf("sP_P150.0", 1.381, "poly_env_hi") - find_xi_crit_pf("sP_P100.0", 1.381, "poly_env_lo")
    sm_s26_env = find_xi_crit_pf("sM_m0.55", 4.0, "poly_env_hi") - find_xi_crit_pf("sM_m0.95", 4.0, "poly_env_lo")
    sp_s26_env = find_xi_crit_pf("sP_P150.0", 4.0, "poly_env_hi") - find_xi_crit_pf("sP_P100.0", 4.0, "poly_env_lo")
    dm0_sm = float(np.polyval(lib["sM_m0.55"]["poly"], 0.0) - np.polyval(lib["sM_m0.95"]["poly"], 0.0))
    dm0_sp = float(np.polyval(lib["sP_P150.0"]["poly"], 0.0) - np.polyval(lib["sP_P100.0"]["poly"], 0.0))
    dm0_sp_env = float(np.polyval(lib["sP_P150.0"]["poly_env_hi"], 0.0) - np.polyval(lib["sP_P100.0"]["poly_env_lo"], 0.0))
    print(f"\n=== [7] Orthogonality of s_M (m*) vs s_P (P_SNM) across channels ===")
    print(f"  Ch 3 (early, s~4.4):   dxi(s_M)={sm_ch3:+.3f} vs dxi(s_P)={sp_ch3:+.3f} ({abs(sm_ch3)/max(abs(sp_ch3),1e-6):.1f}x) | env: {sm_ch3_env:+.3f} vs {sp_ch3_env:+.3f} ({abs(sm_ch3_env)/max(abs(sp_ch3_env),1e-6):.1f}x)")
    print(f"  Ch 1 (mid,   s~3.65):  dxi(s_M)={sm_ch1:+.3f} vs dxi(s_P)={sp_ch1:+.3f} ({abs(sm_ch1)/max(abs(sp_ch1),1e-6):.1f}x) | env: {sm_ch1_env:+.3f} vs {sp_ch1_env:+.3f} ({abs(sm_ch1_env)/max(abs(sp_ch1_env),1e-6):.1f}x)")
    print(f"  Late (4.0s,  s~2.6):   dxi(s_M)={sm_s26:+.3f} vs dxi(s_P)={sp_s26:+.3f} ({abs(sm_s26)/max(abs(sp_s26),1e-6):.1f}x) | env: {sm_s26_env:+.3f} vs {sp_s26_env:+.3f} ({abs(sm_s26_env)/max(abs(sp_s26_env),1e-6):.1f}x)")
    print(f"  Ch 2 (cold,  s->0):    dM0(s_M)={dm0_sm:+.3f} vs dM0(s_P)={dm0_sp:+.3f} Msun (env s_P={dm0_sp_env:+.3f})")

    out = {
        "track_surface_fit": trk_diag,
        "calibration": {
            "beta_1p": round(beta_1p, 4),
            "beta_2p": [round(b0_2p, 4), round(b1_2p, 4)],
            "M0_Msun": M0_BASE,
            "med_abs_rel_err_1p": round(float(np.median(rel_1p)), 4),
            "max_abs_rel_err_1p": round(float(np.max(rel_1p)), 4),
            "med_abs_rel_err_2p": round(float(np.median(rel_2p)), 4),
            "max_abs_rel_err_2p": round(float(np.max(rel_2p)), 4),
            "beta_med_poly_check": round(beta_med_poly, 4),
            "med_abs_rel_err_med_poly": round(float(np.median(rel_med_poly)), 4),
            "rows": cal_rows,
        },
        "blind_tests": {
            "SRO_095": {
                "xi_25": 0.75, "pred_fail_s18_s": round(t_sro95_s18, 3),
                "pred_fail_wh6_s": round(t_sro95_wh6, 3),
                "obs_2D_s": 0.62, "obs_2D_2xres_s": 0.50, "obs_3D_s": 1.0,
            },
            "EA26_23": ea_eval,
            "EA26_fig5_tbh_s": ea_tbh_pts,
            "Burrows25_21": bv_eval,
            "eta_acc_implied": {
                "EA26_fastest": round(eta_fast, 3),
                "EA26_slowest": round(eta_slow, 3),
                "B25_m40": round(eta_b40, 3),
                "B25_m19.56": round(eta_b19, 3),
                "B25_m100_fail_pred_s": round(tf_100, 3),
                "B25_m100_obs_s": 0.442,
            },
            "LOSO_accuracy": {
                "eta_from_B25_on_EA26_tmax5": {"eta": round(eta_from_b25, 3), **l_ea5},
                "eta_from_B25_on_EA26_tmax2": {"eta": round(eta_from_b25, 3), **l_ea2},
                "eta_from_EA26_on_B25_tmax5": {"eta": round(eta_from_ea_fast_slow, 3), **l_b25},
            },
            "failed_sn_limit_max_rel_err": float(max(lim_errs)),
        },
        "mco_xi_fit_solarZ": {"slope": round(float(mco_c[0]), 3), "intercept": round(float(mco_c[1]), 3), "R2": round(mco_r2, 4), "rms_Msun": round(mco_rms, 3), "n": int(len(mc_x))},
        "eos_boundary_shifts": shift_rows,
        "sensitivity_sweeps": sweeps,
        "orthogonality_sM_vs_sP": {
            "Ch3_dxi_sM": sm_ch3, "Ch3_dxi_sP": sp_ch3,
            "Ch3_env_sM": round(sm_ch3_env, 4), "Ch3_env_sP": round(sp_ch3_env, 4),
            "Ch1_dxi_sM": sm_ch1, "Ch1_dxi_sP": sp_ch1,
            "Ch1_env_sM": round(sm_ch1_env, 4), "Ch1_env_sP": round(sp_ch1_env, 4),
            "Late4s_s26_dxi_sM": round(sm_s26, 4), "Late4s_s26_dxi_sP": round(sp_s26, 4),
            "Late4s_s26_env_sM": round(sm_s26_env, 4), "Late4s_s26_env_sP": round(sp_s26_env, 4),
            "Ch2_dM0_sM": round(dm0_sm, 3), "Ch2_dM0_sP": round(dm0_sp, 3), "Ch2_dM0_sP_env": round(dm0_sp_env, 3),
        },
        "grid_convergence": grid_conv,
        "baseline_params": {"t_rev_s": T_REV_BASE, "t_Ch3_s": T_CH3_BASE, "eta_acc": ETA_BASE, "t_max_s": T_MAX_BASE, "t_Ch1_s": T_CH1_BASE},
    }
    with open(os.path.join(OUT_DIR, "channel_model_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved work/PC-012791/channel_model_results.json")


if __name__ == "__main__":
    main()
