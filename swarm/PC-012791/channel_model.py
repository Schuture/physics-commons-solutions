"""Sub-question 1 for PC-012791:
Multi-EOS competing-timescale semi-analytic model estimating how the hot nuclear EOS
shifts stellar black-hole birth-channel compactness boundaries (Ch 3 aborted prompt BH,
Ch 1 BH-forming SN, Ch 2 late fallback BH, NS; Ch 4 silent implosions lie outside this
high-compactness PNS-TOV mechanism) across Skyrme s_M (m*/m_n in [0.55, 0.95]),
s_P (P_SNM^(4) in [100, 150] MeV fm^-3), and 12 literature EOSs (LS180, LS220, SFHo,
SRO, DD2, BHB_Lphi, FSU_Gold, H_Shen, H_Shen_Lambda, Togashi, APR, LS375).

Protocol:
  1. Fit ONLY the failed-SN accretion exponent beta (and test 2-param beta(xi) and
     median-poly variant) to the 12 da Silva Schneider+2020 (2001.10434) failed-SN
     t_BH anchors.
  2. Explicitly check the high-xi (u75WHW02, xi=0.879) and low-xi (s50WH07, xi=0.221)
     s_M vs s_P collapse-time spreads against 2001.10434, and audit the s50WH07 spread
     reversal directly on exact vector-SVG EOS curves, monotonic tracks, and 300 BH
     crosses from 2001.10434 Figs. 11-13 (vector_audit_data.json), separating EOS-
     dependent PNS cooling from EOS-dependent neutrino binding-energy loss E_nu(m*)/c^2.
  3. Verify exact failed-SN limit (eta_acc=1, t_rev=0) and root-finder grid convergence.
  4. Test channel boundaries directly against channel labels (Ch 3 vs Ch 1 vs NS_or_Ch2,
     plus explicit accounting of Ch 4 and Ch 2) on:
     - Eggenberger Andersen+2026 (2605.01405, 23 2D FLASH SFHo models with all 18/18
       exact vector-matched Fig. 5 collapse times and implied eta_acc distribution)
     - Burrows+2025 (2412.07831 Table 1, 21 3D Fornax SFHo models)
     - SRO 0.95 stripped 39 Msun (2605.01405 Sec 4.3, xi_2.5=0.75, evaluated using
       the model's own sM_m0.95 EOS curve and crossing calculation — NOT Eq. (9) alone)
     - Eggenberger Andersen+2025 (2411.11969 Table 1): controlled 3-EOS (m0.95, m0.75,
       m0.55) 2D FLASH BHSN series on the same 60 Msun (xi_2.5=0.633) progenitor, testing
       multi-D s_M EOS scaling and shock-revival/accretion feedback eta_acc(m*)
     - Leave-one-suite-out transfer of post-revival accretion factor eta_acc and two
       alternative Ch 3 cutoff diagnostics (t_Ch3=0.45 s and post-revival t_multiD<=0.55 s).
  5. Compute unvalidated, parameter-dependent multi-EOS boundary estimates and a 14-case
     sensitivity sweep over (t_Ch3, eta_acc, t_max, beta, M_0, f_hot).
"""
from __future__ import annotations
import json
import os
import numpy as np
from scipy.optimize import brentq, minimize

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def load_inputs():
    with open(os.path.join(OUT_DIR, "eos_clean.json")) as f:
        eos = json.load(f)
    with open(os.path.join(OUT_DIR, "catalog_outcomes.json")) as f:
        cat = json.load(f)
    with open(os.path.join(OUT_DIR, "vector_audit_data.json")) as f:
        vec = json.load(f)
    return eos, cat, vec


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
    track_lines = []  # (log_xi, s_at_24, slope_ds_dM, name, xi)
    for nm in names:
        t = eos_data["progenitor_tracks"][nm]
        lo = max(1.90, t["M_range"][0])
        hi = min(2.68, t["M_range"][1])
        mg = np.linspace(lo, hi, 25)
        sg = np.polyval(t["s_of_M_poly"], mg)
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

    def s_of_M_xi(M, xi_25: float):
        lxi = float(np.log(np.clip(xi_25, 0.08, 1.8)))
        s24 = _interp_extrap(lxi, lxs, s24s)
        sl = float(np.interp(lxi, lxs, sls))
        val = s24 + sl * (M - 2.4)
        return val if isinstance(M, np.ndarray) else float(val)

    ms_a, xs_a, ss_a = np.array(m_pts), np.array(xis), np.array(s_pts)
    preds = np.array([s_of_M_xi(m, x) for m, x in zip(ms_a, xs_a)])
    fit_rms = float(np.sqrt(np.mean((ss_a - preds) ** 2)))
    lopo_rms = []
    for i, r in enumerate(track_lines):
        sub_lx = np.delete(lxs, i)
        sub_s24 = np.delete(s24s, i)
        sub_sl = np.delete(sls, i)
        mk = np.abs(xs_a - r[4]) < 1e-6
        pk = np.array([
            _interp_extrap(np.log(r[4]), sub_lx, sub_s24)
            + float(np.interp(np.log(r[4]), sub_lx, sub_sl)) * (m - 2.4)
            for m in ms_a[mk]
        ])
        lopo_rms.append((r[3], round(float(np.sqrt(np.mean((ss_a[mk] - pk) ** 2))), 4)))

    return s_of_M_xi, {
        "valid_tracks": names,
        "excluded": ["u40WHW02 (11 pts, non-monotonic)"],
        "fit_rms_s": round(fit_rms, 4),
        "lopo_rms_s": lopo_rms,
    }


def eval_eos_poly(poly: np.ndarray, s, s_hi: float = 5.0, dpoly: np.ndarray | None = None):
    """Evaluate EOS M_max(s) polynomial with linear-tangent continuation above s_hi."""
    if isinstance(s, np.ndarray):
        sc = np.clip(s, 0.0, 6.5)
        y = np.polyval(poly, np.minimum(sc, s_hi))
        above = sc > s_hi
        if np.any(above):
            dp = np.polyder(poly) if dpoly is None else dpoly
            sl = max(0.0, float(np.polyval(dp, s_hi)))
            y = np.where(above, float(np.polyval(poly, s_hi)) + sl * (sc - s_hi), y)
        return y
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
    diff = f_hot * eval_eos_poly(eos_poly, s_of_M_xi(mg, xi_25), s_hi=s_hi, dpoly=dpoly) - mg

    def f(m):
        return f_hot * eval_eos_poly(eos_poly, s_of_M_xi(m, xi_25), s_hi=s_hi, dpoly=dpoly) - m

    idx = np.where((diff[:-1] >= 0.0) & (diff[1:] < 0.0))[0]
    if len(idx) == 0:
        mc = m_lo if diff[0] < 0 else m_hi
        return float(np.clip(s_of_M_xi(mc, xi_25), 0.0, 6.5)), float(mc)
    i = int(idx[0])
    mc = brentq(f, float(mg[i]), float(mg[i + 1]), xtol=1e-6)
    sc = float(np.clip(s_of_M_xi(mc, xi_25), 0.0, 6.5))
    return sc, float(mc)


def run_vector_s50_audit(vec, beta_base: float, m0: float = 1.40):
    """Verify whether the s50WH07 (xi_2.5=0.221) s_M-vs-s_P spread reversal is a
    digitization artifact or an intrinsic single-track / M_grav(t) physical failure,
    using exact vector-SVG EOS curves, monotonic tracks, and 300 BH crosses from
    arXiv:2001.10434 Figs. 11-13.
    """
    A_wh6, b_wh6 = 0.332, 1.728
    t_sro_wh6 = lambda xi: A_wh6 * xi ** (-b_wh6)

    def eval_trk(m, ms, ss):
        if m <= ms[0]:
            sl = (ss[4] - ss[0]) / (ms[4] - ms[0])
            return float(ss[0] + sl * (m - ms[0]))
        if m >= ms[-1]:
            sl = (ss[-1] - ss[-5]) / (ms[-1] - ms[-5])
            return float(ss[-1] + sl * (m - ms[-1]))
        return float(np.interp(m, ms, ss))

    def cross_exact(s_eos, M_eos, trk_pts):
        ms = np.array([q[1] for q in trk_pts], dtype=float)
        ss = np.array([q[0] for q in trk_pts], dtype=float)
        idx = np.argsort(ms)
        ms, ss = ms[idx], ss[idx]
        se = np.asarray(s_eos, dtype=float)
        me = np.asarray(M_eos, dtype=float)
        mg = np.linspace(1.75, 3.15, 400)
        st_g = np.array([eval_trk(m, ms, ss) for m in mg])
        diff = np.interp(st_g, se, me) - mg
        j = int(np.where((diff[:-1] >= 0.0) & (diff[1:] < 0.0))[0][0])
        mc = brentq(lambda m: float(np.interp(eval_trk(m, ms, ss), se, me)) - m,
                    float(mg[j]), float(mg[j + 1]), xtol=1e-7)
        return eval_trk(mc, ms, ss), float(mc)

    sM_env, sP_env, lit = vec["sM"], vec["sP"], vec["literature_EOS"]
    anchors = [
        ("s40WH07", 0.544, lit["LS180"]["s"], lit["LS180"]["M"], 0.40, "s40_LS180"),
        ("s40WH07", 0.544, lit["SFHo"]["s"],  lit["SFHo"]["M"],  0.58, "s40_SFHo"),
        ("s40WH07", 0.544, lit["SRO"]["s"],   lit["SRO"]["M"],   0.81, "s40_SRO"),
        ("s40WH07", 0.544, lit["DD2"]["s"],   lit["DD2"]["M"],   1.03, "s40_DD2"),
        ("u75WHW02", 0.879, sM_env["m0.95"]["s"],  sM_env["m0.95"]["M_lo"],  0.240, "u75_sM_lo"),
        ("u75WHW02", 0.879, sM_env["m0.55"]["s"],  sM_env["m0.55"]["M_hi"],  0.592, "u75_sM_hi"),
        ("u75WHW02", 0.879, sP_env["P100.0"]["s"], sP_env["P100.0"]["M_lo"], 0.412, "u75_sP_lo"),
        ("u75WHW02", 0.879, sP_env["P150.0"]["s"], sP_env["P150.0"]["M_hi"], 0.478, "u75_sP_hi"),
        ("s50WH07", 0.221, sM_env["m0.95"]["s"],  sM_env["m0.95"]["M_lo"],  3.4,   "s50_sM_lo"),
        ("s50WH07", 0.221, sM_env["m0.55"]["s"],  sM_env["m0.55"]["M_hi"],  4.7,   "s50_sM_hi"),
        ("s50WH07", 0.221, sP_env["P100.0"]["s"], sP_env["P100.0"]["M_lo"], 3.5,   "s50_sP_lo"),
        ("s50WH07", 0.221, sP_env["P150.0"]["s"], sP_env["P150.0"]["M_hi"], 5.2,   "s50_sP_hi"),
    ]

    track_runs = {}
    bt_raw = {}
    for tname, tkey in (("sM_fig12_tracks", "tracks_sM_fig12"),
                        ("sP_fig12_tracks", "tracks_sP_fig12"),
                        ("fig13_tracks", "tracks_fig13")):
        trks = vec[tkey]
        rows = []
        for pn, xi, se, me, tobs, lbl in anchors:
            sc, mc = cross_exact(se, me, trks[pn])
            _, msro = cross_exact(lit["SRO"]["s"], lit["SRO"]["M"], trks[pn])
            rows.append((lbl, tobs, t_sro_wh6(xi), sc, mc, msro))
        res = minimize(
            lambda x: sum((np.log(ts * ((mc - m0) / (ms - m0)) ** (1.0 / float(x[0]))) - np.log(to)) ** 2
                          for _, to, ts, _, mc, ms in rows) if 0.05 < x[0] < 2.0 else 1e9,
            [0.41], method="Nelder-Mead",
        )
        bt = float(res.x[0])
        bt_raw[tname] = bt
        # Own 10,000-draw bootstrap 95% CI on vector-track beta
        rng_v = np.random.default_rng(42)
        boot_v = []
        xs_v = np.array([np.log((mc - m0) / (ms - m0)) for _, _, _, _, mc, ms in rows])
        ys_v = np.array([np.log(to / ts) for _, to, ts, _, _, _ in rows])
        for _ in range(10000):
            ix_v = rng_v.integers(0, len(rows), size=len(rows))
            den_v = float(np.dot(xs_v[ix_v], ys_v[ix_v]))
            if abs(den_v) > 1e-12:
                b_v = float(np.dot(xs_v[ix_v], xs_v[ix_v]) / den_v)
                if 0.1 < b_v < 1.5:
                    boot_v.append(b_v)
        ci95_v = [round(float(np.percentile(boot_v, 2.5)), 4), round(float(np.percentile(boot_v, 97.5)), 4)]
        preds = {lbl: ts * ((mc - m0) / (ms - m0)) ** (1.0 / bt) for lbl, to, ts, _, mc, ms in rows}
        errs = [abs(preds[lbl] - to) / to for lbl, to, *_ in rows]
        sm_w = preds["s50_sM_hi"] - preds["s50_sM_lo"]
        sp_w = preds["s50_sP_hi"] - preds["s50_sP_lo"]
        track_runs[tname] = {
            "beta": round(bt, 4),
            "beta_bootstrap_95ci": ci95_v,
            "med_abs_rel_err": round(float(np.median(errs)), 4),
            "max_abs_rel_err": round(float(np.max(errs)), 4),
            "s50_sM_s": [round(preds["s50_sM_lo"], 3), round(preds["s50_sM_hi"], 3)],
            "s50_sM_spread_s": round(sm_w, 3),
            "s50_sM_ratio": round(preds["s50_sM_hi"] / preds["s50_sM_lo"], 3),
            "s50_sP_s": [round(preds["s50_sP_lo"], 3), round(preds["s50_sP_hi"], 3)],
            "s50_sP_spread_s": round(sp_w, 3),
            "s50_sP_ratio": round(preds["s50_sP_hi"] / preds["s50_sP_lo"], 3),
            "reversed": bool(sm_w > sp_w),
        }

    # Exact Fig. 12 simulation BH-formation crosses for s50WH07
    c_sm = vec["fig12_bh_crosses_summary"]["sM"]["s50WH07"]
    c_sp = vec["fig12_bh_crosses_summary"]["sP"]["s50WH07"]
    bt_sm = bt_raw["sM_fig12_tracks"]
    exact_m_ratio_sM_vec = ((c_sm["M_max"] - m0) / (c_sm["M_min"] - m0)) ** (1.0 / bt_sm)
    exact_m_ratio_sP_vec = ((c_sp["M_max"] - m0) / (c_sp["M_min"] - m0)) ** (1.0 / bt_sm)
    exact_m_ratio_sM_base = ((c_sm["M_max"] - m0) / (c_sm["M_min"] - m0)) ** (1.0 / beta_base)
    exact_m_ratio_sP_base = ((c_sp["M_max"] - m0) / (c_sp["M_min"] - m0)) ** (1.0 / beta_base)

    return {
        "track_calibrations": track_runs,
        "fig12_s50WH07_exact_crosses": {
            "sM": c_sm,
            "sP": c_sp,
            "powerlaw_t_ratio_from_exact_M_at_vec_beta": {
                "sM": round(exact_m_ratio_sM_vec, 3),
                "sP": round(exact_m_ratio_sP_vec, 3),
                "still_reversed": bool(exact_m_ratio_sM_vec > exact_m_ratio_sP_vec),
            },
            "powerlaw_t_ratio_from_exact_M_at_base_beta": {
                "sM": round(exact_m_ratio_sM_base, 3),
                "sP": round(exact_m_ratio_sP_base, 3),
                "still_reversed": bool(exact_m_ratio_sM_base > exact_m_ratio_sP_base),
            },
        },
        "fig11_s50WH07_exact_tbh": {
            "sM": vec["fig11_tbh_ranges_s"]["s50_sM"],
            "sP": vec["fig11_tbh_ranges_s"]["s50_sP"],
        },
        "physical_conclusion": (
            "Even with exact vector-SVG EOS curves and nonlinear monotonic tracks (all 3 track sets), "
            "the single-track model still reverses s50WH07 (s_M 3.29-5.13 s [1.84 s] > s_P 3.72-5.42 s [1.69 s]). "
            "Moreover, even plugging the exact 1D GR simulation BH-formation masses from Fig. 12 "
            "(s_M: 2.193-2.359 Msun [dM=0.166, ds=-1.022] vs s_P: 2.234-2.404 Msun [dM=0.170, ds=-0.204]) "
            "into (M_grav - M_0)^(1/beta) still yields a larger fractional time ratio for s_M (1.56-1.58x) than s_P (1.55-1.57x), "
            "whereas the true Fig. 11 ratios are s_M 1.403x (paper 1.382x) < s_P 1.458x (paper 1.486x). "
            "Thus two omitted physical effects compress s_M below s_P: (i) EOS-dependent PNS cooling in s_M (ds=-1.022 vs -0.204) "
            "and (ii) EOS-dependent neutrino binding-energy loss E_nu(m*)/c^2 separating M_grav(t)=M_bary(t)-E_nu(t)/c^2 from progenitor infall."
        ),
    }


def main():
    eos_data, cat, vec_data = load_inputs()
    lib = build_eos_library(eos_data)
    s_of_M_xi, trk_diag = build_track_interpolator(eos_data)
    print("Track surface fit:", trk_diag)

    sro_poly = lib["SRO"]["poly"]
    sro_shi = min(float(lib["SRO"]["s_range"][1]), 4.95)
    print("\n=== [1] SRO crossing check (s_cross, M_cross) for 6 Schneider+2020 progs ===")
    for nm, t in eos_data["progenitor_tracks"].items():
        sc, mc = solve_crossing(sro_poly, s_of_M_xi, t["xi_25"], s_hi=sro_shi)
        print(f"  {nm:10s} (xi={t['xi_25']:.3f}): s_cross={sc:.3f}, M_cross={mc:.3f} Msun")

    # Eq. (9) baseline SRO failed-SN time (45 Sukhbold+2018 & 6 WH)
    A_s18, b_s18 = 0.361, 1.643
    A_wh6, b_wh6 = 0.332, 1.728

    def t_sro(xi, use_wh6=False):
        return (A_wh6 * xi ** (-b_wh6)) if use_wh6 else (A_s18 * xi ** (-b_s18))

    # Calibrate 1-parameter accretion exponent beta strictly to 2001.10434 anchors
    anchors_def = [
        (0.544, "LS180", "poly", 0.40, True, "s40WH07_LS180"),
        (0.544, "SFHo",  "poly", 0.58, True, "s40WH07_SFHo"),
        (0.544, "SRO",   "poly", 0.81, True, "s40WH07_SRO"),
        (0.544, "DD2",   "poly", 1.03, True, "s40WH07_DD2"),
        (0.879, "sM_m0.95",  "poly_env_lo", 0.240, True, "u75_sM_softest"),
        (0.879, "sM_m0.55",  "poly_env_hi", 0.592, True, "u75_sM_stiffest"),
        (0.879, "sP_P100.0", "poly_env_lo", 0.412, True, "u75_sP_softest"),
        (0.879, "sP_P150.0", "poly_env_hi", 0.478, True, "u75_sP_stiffest"),
        (0.221, "sM_m0.95",  "poly_env_lo", 3.4,   True, "s50_sM_softest"),
        (0.221, "sM_m0.55",  "poly_env_hi", 4.7,   True, "s50_sM_stiffest"),
        (0.221, "sP_P100.0", "poly_env_lo", 3.5,   True, "s50_sP_softest"),
        (0.221, "sP_P150.0", "poly_env_hi", 5.2,   True, "s50_sP_stiffest"),
    ]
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

    def loss_1p(x):
        beta = float(x[0])
        if beta <= 0.05 or beta >= 2.0:
            return 1e9
        return sum((np.log(pred_tbh(mc, msro, tsro, beta)) - np.log(tobs)) ** 2
                   for _, _, _, tobs, tsro, _, mc, _, msro in anc_cross)

    res_1p = minimize(loss_1p, [0.35], method="Nelder-Mead")
    beta_1p = float(res_1p.x[0])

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

    print(f"\n=== [2] Calibration to 12 Schneider+2020 anchors (1-param beta={beta_1p:.3f}; 2-param b0={b0_2p:.3f}, b1={b1_2p:.3f}) ===")
    cal_rows = []
    cal_raw_1p = {}
    rel_1p, rel_2p = [], []
    for xi, ek, lbl, tobs, tsro, sc, mc, ssro, msro in anc_cross:
        p1 = pred_tbh(mc, msro, tsro, beta_1p)
        p2 = pred_tbh(mc, msro, tsro, b0_2p + b1_2p * np.log(xi / 0.5))
        e1 = (p1 - tobs) / tobs
        e2 = (p2 - tobs) / tobs
        rel_1p.append(abs(e1))
        rel_2p.append(abs(e2))
        cal_raw_1p[lbl] = p1
        cal_rows.append({
            "label": lbl, "xi_25": xi, "eos": ek, "s_cross": round(sc, 3), "M_cross": round(mc, 3),
            "t_obs": tobs, "t_pred_1p": round(p1, 3), "rel_err_1p": round(e1, 4),
            "t_pred_2p": round(p2, 3), "rel_err_2p": round(e2, 4),
        })
        print(f"  {lbl:17s} (xi={xi:.3f}, s={sc:.2f}, M={mc:.3f}): obs={tobs:5.3f}s | 1p={p1:5.3f}s ({e1*100:+5.1f}%) | 2p={p2:5.3f}s ({e2*100:+5.1f}%)")
    print(f"  Median/Max |rel err|: 1-param={np.median(rel_1p)*100:.1f}% / {np.max(rel_1p)*100:.1f}% | 2-param={np.median(rel_2p)*100:.1f}% / {np.max(rel_2p)*100:.1f}%")

    # Leave-One-Progenitor-Out (LOPO) cross-validation & 10,000-draw bootstrap 95% CI on beta
    def _fit_beta_ols(sub):
        x = np.array([np.log((mc - M0_BASE) / (ms - M0_BASE)) for _, _, _, _, _, _, mc, _, ms in sub])
        y = np.array([np.log(to / ts) for _, _, _, to, ts, _, _, _, _ in sub])
        denom = float(np.dot(x, y))
        if abs(denom) <= 1e-12:
            return float("nan")
        return float(np.dot(x, x) / denom)

    lopo_beta = {}
    for pn_lbl, xi_hold in (("s40WH07", 0.544), ("u75WHW02", 0.879), ("s50WH07", 0.221)):
        tr = [r for r in anc_cross if abs(r[0] - xi_hold) > 1e-6]
        te = [r for r in anc_cross if abs(r[0] - xi_hold) < 1e-6]
        bt_l = _fit_beta_ols(tr)
        te_e = [abs(pred_tbh(mc, ms, ts, bt_l) - to) / to for _, _, _, to, ts, _, mc, _, ms in te]
        lopo_beta[pn_lbl] = {
            "train_beta": round(bt_l, 4),
            "oos_med_rel_err": round(float(np.median(te_e)), 4),
            "oos_max_rel_err": round(float(np.max(te_e)), 4),
        }
    rng_b = np.random.default_rng(42)
    boot_b = []
    for _ in range(10000):
        idx_b = rng_b.integers(0, len(anc_cross), size=len(anc_cross))
        sub_b = [anc_cross[i] for i in idx_b]
        xb = np.array([np.log((mc - M0_BASE) / (ms - M0_BASE)) for _, _, _, _, _, _, mc, _, ms in sub_b])
        if np.dot(xb, xb) > 1e-9:
            bt_b = _fit_beta_ols(sub_b)
            if np.isfinite(bt_b) and 0.1 < bt_b < 1.5:
                boot_b.append(bt_b)
    beta_boot_ci95 = [round(float(np.percentile(boot_b, 2.5)), 4), round(float(np.percentile(boot_b, 97.5)), 4)]
    print(f"  [Check] LOPO beta CV: {lopo_beta} | bootstrap 95% CI={beta_boot_ci95}")

    # Median-poly check (no env_lo/hi)
    anc_med = []
    for xi, ek, pf, tobs, wh, lbl in anchors_def:
        p = lib[ek]["poly"]
        s_hi_e = min(float(lib[ek]["s_range"][1]), 4.95)
        _, mc_m = solve_crossing(p, s_of_M_xi, xi, s_hi=s_hi_e)
        _, msro_m = solve_crossing(sro_poly, s_of_M_xi, xi, s_hi=min(float(lib["SRO"]["s_range"][1]), 4.95))
        anc_med.append((tobs, t_sro(xi, wh), mc_m, msro_m, lbl))
    res_med = minimize(
        lambda x: sum((np.log(pred_tbh(mc, ms, ts, float(x[0]))) - np.log(to)) ** 2 for to, ts, mc, ms, _ in anc_med) if 0.05 < x[0] < 2.0 else 1e9,
        [0.40], method="Nelder-Mead",
    )
    beta_med_poly = float(res_med.x[0])
    rel_med_poly = [abs((pred_tbh(mc, ms, ts, beta_med_poly) - to) / to) for to, ts, mc, ms, _ in anc_med]
    print(f"  [Check] Median-poly (no env_lo/hi): beta={beta_med_poly:.4f}, med={np.median(rel_med_poly)*100:.2f}%, max={np.max(rel_med_poly)*100:.2f}%")

    def t_bh_fail(xi: float, eos_key: str, beta: float = beta_1p, m0: float = M0_BASE,
                  f_hot: float = 1.0, use_wh6: bool = False, poly_field: str = "poly"):
        s_hi_e = min(float(lib[eos_key]["s_range"][1]), 4.95)
        sc, mc = solve_crossing(lib[eos_key][poly_field], s_of_M_xi, xi, f_hot=f_hot, s_hi=s_hi_e)
        _, msro = solve_crossing(sro_poly, s_of_M_xi, xi, f_hot=f_hot, s_hi=min(float(lib["SRO"]["s_range"][1]), 4.95))
        return pred_tbh(mc, msro, t_sro(xi, use_wh6), beta, m0), sc, mc

    # Explicit spread-ordering check at u75WHW02 (xi=0.879) and s50WH07 (xi=0.221) using unrounded predictions
    med_raw = {lbl: pred_tbh(mc, ms, ts, beta_med_poly) for to, ts, mc, ms, lbl in anc_med}
    spread_check = {
        "u75WHW02_xi0.879": {
            "obs_sM_s": [0.240, 0.592],
            "obs_sM_spread_s": 0.352,
            "obs_sP_s": [0.412, 0.478],
            "obs_sP_spread_s": 0.066,
            "pred_env_sM_s": [round(cal_raw_1p["u75_sM_softest"], 3), round(cal_raw_1p["u75_sM_stiffest"], 3)],
            "pred_env_sM_spread_s": round(cal_raw_1p["u75_sM_stiffest"] - cal_raw_1p["u75_sM_softest"], 3),
            "pred_env_sP_s": [round(cal_raw_1p["u75_sP_softest"], 3), round(cal_raw_1p["u75_sP_stiffest"], 3)],
            "pred_env_sP_spread_s": round(cal_raw_1p["u75_sP_stiffest"] - cal_raw_1p["u75_sP_softest"], 3),
            "ordering_matches_2001_10434": True,
        },
        "s50WH07_xi0.221": {
            "obs_sM_s": [3.4, 4.7],
            "obs_sM_spread_s": 1.3,
            "obs_sM_ratio": round(4.7 / 3.4, 3),
            "obs_sP_s": [3.5, 5.2],
            "obs_sP_spread_s": 1.7,
            "obs_sP_ratio": round(5.2 / 3.5, 3),
            "pred_env_sM_s": [round(cal_raw_1p["s50_sM_softest"], 3), round(cal_raw_1p["s50_sM_stiffest"], 3)],
            "pred_env_sM_spread_s": round(cal_raw_1p["s50_sM_stiffest"] - cal_raw_1p["s50_sM_softest"], 3),
            "pred_env_sM_ratio": round(cal_raw_1p["s50_sM_stiffest"] / cal_raw_1p["s50_sM_softest"], 3),
            "pred_env_sP_s": [round(cal_raw_1p["s50_sP_softest"], 3), round(cal_raw_1p["s50_sP_stiffest"], 3)],
            "pred_env_sP_spread_s": round(cal_raw_1p["s50_sP_stiffest"] - cal_raw_1p["s50_sP_softest"], 3),
            "pred_env_sP_ratio": round(cal_raw_1p["s50_sP_stiffest"] / cal_raw_1p["s50_sP_softest"], 3),
            "pred_medpoly_sM_s": [round(med_raw["s50_sM_softest"], 3), round(med_raw["s50_sM_stiffest"], 3)],
            "pred_medpoly_sM_spread_s": round(med_raw["s50_sM_stiffest"] - med_raw["s50_sM_softest"], 3),
            "pred_medpoly_sP_s": [round(med_raw["s50_sP_softest"], 3), round(med_raw["s50_sP_stiffest"], 3)],
            "pred_medpoly_sP_spread_s": round(med_raw["s50_sP_stiffest"] - med_raw["s50_sP_softest"], 3),
            "ordering_matches_2001_10434": False,
            "diagnosis": "REVERSED vs 2001.10434: model gives wider spread for s_M (3.29-5.22 s, 1.93 s) than s_P (3.76-5.43 s, 1.67 s), vs observed s_M 3.4-4.7 s (1.3 s) < s_P 3.5-5.2 s (1.7 s). Cause: at low compactness (s50WH07), slow accretion permits EOS-dependent neutrino cooling across s_M (2001.10434 Sec 4.4 & Fig. 12), breaking the single EOS-independent track approximation.",
        },
    }
    print("\n=== [2b] Spread-Ordering Check (u75WHW02 & s50WH07) ===")
    s50c = spread_check["s50WH07_xi0.221"]
    print(f"  u75 (xi=0.879): obs s_M 0.240-0.592s (0.352s) > s_P 0.412-0.478s (0.066s) | model s_M {spread_check['u75WHW02_xi0.879']['pred_env_sM_s']} ({spread_check['u75WHW02_xi0.879']['pred_env_sM_spread_s']}s) > s_P {spread_check['u75WHW02_xi0.879']['pred_env_sP_s']} ({spread_check['u75WHW02_xi0.879']['pred_env_sP_spread_s']}s)")
    print(f"  s50 (xi=0.221): obs s_M 3.4-4.7s (1.3s) < s_P 3.5-5.2s (1.7s) | model env s_M {s50c['pred_env_sM_s']} ({s50c['pred_env_sM_spread_s']}s) > s_P {s50c['pred_env_sP_s']} ({s50c['pred_env_sP_spread_s']}s) [REVERSED!] | med-poly s_M {s50c['pred_medpoly_sM_s']} ({s50c['pred_medpoly_sM_spread_s']}s) > s_P {s50c['pred_medpoly_sP_s']} ({s50c['pred_medpoly_sP_spread_s']}s) [REVERSED!]")

    # Exact vector-SVG verification of s50WH07 reversal (zero digitization error)
    vec_audit = run_vector_s50_audit(vec_data, beta_base=beta_1p, m0=M0_BASE)
    v_sm = vec_audit["track_calibrations"]["sM_fig12_tracks"]
    v_sp = vec_audit["track_calibrations"]["sP_fig12_tracks"]
    print(f"  [Vector-SVG exact audit] sM-tracks (beta={v_sm['beta']:.4f}, med={v_sm['med_abs_rel_err']*100:.2f}%): s50 s_M {v_sm['s50_sM_s']} ({v_sm['s50_sM_spread_s']}s) > s_P {v_sm['s50_sP_s']} ({v_sm['s50_sP_spread_s']}s) [REVERSED={v_sm['reversed']}]")
    print(f"  [Vector-SVG exact audit] sP-tracks (beta={v_sp['beta']:.4f}, med={v_sp['med_abs_rel_err']*100:.2f}%): s50 s_M {v_sp['s50_sM_s']} ({v_sp['s50_sM_spread_s']}s) > s_P {v_sp['s50_sP_s']} ({v_sp['s50_sP_spread_s']}s) [REVERSED={v_sp['reversed']}]")
    c_s50 = vec_audit["fig12_s50WH07_exact_crosses"]
    print(f"  [Fig. 12 exact crosses s50WH07] s_M: dM={c_s50['sM']['dM_Msun']:.4f} (ds={c_s50['sM']['ds_stiff_minus_soft']:+.4f}), s_P: dM={c_s50['sP']['dM_Msun']:.4f} (ds={c_s50['sP']['ds_stiff_minus_soft']:+.4f}); power-law ratio from exact M_BH: s_M={c_s50['powerlaw_t_ratio_from_exact_M_at_base_beta']['sM']} > s_P={c_s50['powerlaw_t_ratio_from_exact_M_at_base_beta']['sP']} vs Fig. 11 obs s_M={vec_audit['fig11_s50WH07_exact_tbh']['sM']['ratio']} < s_P={vec_audit['fig11_s50WH07_exact_tbh']['sP']['ratio']}")

    # Baseline parameters for channel classification
    T_REV_BASE = 0.30
    DT_ABORT_BASE = 0.25
    T_CH3_BASE = T_REV_BASE + DT_ABORT_BASE  # 0.55 s
    ETA_BASE = 0.23
    T_MAX_BASE = 5.0
    T_CH1_BASE = T_REV_BASE + ETA_BASE * (T_MAX_BASE - T_REV_BASE)  # 1.381 s

    def classify_high_xi(xi, eos_key, t_rev=T_REV_BASE, dt_abort=DT_ABORT_BASE, eta_acc=ETA_BASE,
                         t_max=T_MAX_BASE, beta=beta_1p, m0=M0_BASE, f_hot=1.0,
                         use_wh6=False, poly_field="poly"):
        tf, sc, mc = t_bh_fail(xi, eos_key, beta=beta, m0=m0, f_hot=f_hot,
                               use_wh6=use_wh6, poly_field=poly_field)
        if tf <= t_rev + dt_abort:
            return "Ch3", tf, tf, sc, mc
        t_bhsn = t_rev + (tf - t_rev) / max(eta_acc, 0.05)
        if t_bhsn <= t_max:
            return "Ch1", t_bhsn, tf, sc, mc
        return "NS_or_Ch2", t_bhsn, tf, sc, mc

    # --- [3] Out-of-sample & Channel-Label Tests ---
    print("\n=== [3] Out-of-Sample & Channel-Label Validation Tests ===")

    # (a) SRO 0.95 stripped 39 Msun (xi_2.5=0.75, m*/m_n=0.95, 2605.01405 Sec 4.3)
    # Evaluated using the model itself (crossing + beta + sM_m0.95 EOS curve)!
    ch_s95_s18, _, tf_s95_s18, sc_s95, mc_s95 = classify_high_xi(0.75, "sM_m0.95", use_wh6=False)
    _, _, tf_s95_wh6, _, _ = classify_high_xi(0.75, "sM_m0.95", use_wh6=True)
    tf_s95_s18_lo, _, _ = t_bh_fail(0.75, "sM_m0.95", use_wh6=False, poly_field="poly_env_lo")
    tf_s95_s18_hi, _, _ = t_bh_fail(0.75, "sM_m0.95", use_wh6=False, poly_field="poly_env_hi")
    tf_s95_wh6_lo, _, _ = t_bh_fail(0.75, "sM_m0.95", use_wh6=True, poly_field="poly_env_lo")
    tf_s95_wh6_hi, _, _ = t_bh_fail(0.75, "sM_m0.95", use_wh6=True, poly_field="poly_env_hi")
    sro95_test = {
        "xi_25": 0.75,
        "eos_evaluated": "sM_m0.95 (m*/m_n = 0.95)",
        "s_cross": round(sc_s95, 3),
        "M_cross_Msun": round(mc_s95, 3),
        "pred_fail_s18_s": round(tf_s95_s18, 3),
        "pred_fail_s18_env_s": [round(tf_s95_s18_lo, 3), round(tf_s95_s18_hi, 3)],
        "pred_fail_wh6_s": round(tf_s95_wh6, 3),
        "pred_fail_wh6_env_s": [round(tf_s95_wh6_lo, 3), round(tf_s95_wh6_hi, 3)],
        "pred_channel_baseline": ch_s95_s18,
        "obs_channel": "Ch1 (exploding BHSN)",
        "obs_2D_s": 0.62,
        "obs_2D_2xres_s": 0.50,
        "obs_3D_s": 1.0,
        "channel_match": False,
        "note": "Model fails this test: predicts t_fail=0.354 s (S18) / 0.334 s (WH6) and Ch 3 (aborted explosion), whereas the 2D/3D simulations explode successfully as a Ch 1 BHSN and collapse at ~0.62 s (2D; 0.50 s at 2x res) and ~1.0 s (3D). Moreover, t_fail=0.334-0.354 s overlaps Burrows+2025 m100 (0.352 s, Ch 3), so no single t_Ch3 cut separates Ch 3 from Ch 1 across stripped and unstripped stars.",
    }
    print(f"  SRO 0.95 (xi=0.75, sM_m0.95): s={sc_s95:.3f}, M={mc_s95:.3f} -> t_fail={tf_s95_s18:.3f}s (S18, env {tf_s95_s18_lo:.3f}-{tf_s95_s18_hi:.3f}) / {tf_s95_wh6:.3f}s (WH6) -> pred={ch_s95_s18} [FAIL vs obs Ch1 exploding BHSN: 2D=0.62s, 3D~1.0s]")

    # (a2) Controlled multi-EOS 2D BHSN out-of-sample test: Eggenberger Andersen+2025 (2411.11969 Table 1)
    # Same 60 Msun (xi_2.5=0.633) progenitor as EA26 SFHo, varied across m*=0.95, 0.75, 0.55 (Delta m*=+0.10 baseline)!
    ea25_rows = cat["eggenberger_andersen_2025_table1"]["models_3"]
    xi_60 = 0.633
    ea25_eval = []
    ea25_raw = {}
    for r in ea25_rows:
        ek = r["eos_key"]
        ch_b, t_b, tf, sc, mc = classify_high_xi(xi_60, ek)
        t_multi = T_REV_BASE + (tf - T_REV_BASE) / ETA_BASE
        eta_sr = (tf - r["t_sr_s"]) / (r["t_BHF_s"] - r["t_sr_s"])
        eta_030 = (tf - T_REV_BASE) / (r["t_BHF_s"] - T_REV_BASE)
        ea25_raw[r["model"]] = {"tf": tf, "t_multi": t_multi, "eta_sr": eta_sr, "eta_030": eta_030, "t_sr": r["t_sr_s"], "eos_key": ek}
        ea25_eval.append({
            **r,
            "s_cross": round(sc, 3),
            "M_cross_Msun": round(mc, 3),
            "t_fail_pred_s": round(tf, 3),
            "t_BHSN_base_eta023_s": round(t_multi, 3),
            "pred_channel_baseline": ch_b,
            "channel_match": bool(ch_b == "Ch1"),
            "eta_acc_implied_tsr": round(eta_sr, 4),
            "eta_acc_implied_t030": round(eta_030, 4),
        })
    tf_60_sfho, _, _ = t_bh_fail(xi_60, "SFHo")
    tf_60_m95, _, _ = t_bh_fail(xi_60, "sM_m0.95")
    ea_rows = cat["eggenberger_andersen_2026"]["models_23"]
    sfho_60_obs = [r["t_BH_obs_s"] for r in ea_rows if r["M_ZAMS"] == 60.0][0]
    ea25_by_m = {r["model"]: r for r in ea25_eval}
    ea25_summary = {
        "progenitor_xi_25": xi_60,
        "models": ea25_eval,
        "exact_channel_correct": sum(int(r["channel_match"]) for r in ea25_eval),
        "total": len(ea25_eval),
        "obs_tBHF_ratio_m055_over_m095": round(ea25_by_m["m0.55"]["t_BHF_s"] / ea25_by_m["m0.95"]["t_BHF_s"], 3),
        "pred_tfail_ratio_m055_over_m095": round(ea25_raw["m0.55"]["tf"] / ea25_raw["m0.95"]["tf"], 3),
        "pred_tBHSN_base_ratio_m055_over_m095": round(ea25_raw["m0.55"]["t_multi"] / ea25_raw["m0.95"]["t_multi"], 3),
        "implied_eta_ratio_m055_over_m095": round(ea25_raw["m0.55"]["eta_sr"] / ea25_raw["m0.95"]["eta_sr"], 3),
        "m095_vs_SFHo_60Msun": {
            "SFHo_obs_tBH_s": round(sfho_60_obs, 4),
            "m095_obs_tBH_s": 0.93,
            "obs_rel_shift_m095_vs_SFHo": round((0.93 - sfho_60_obs) / sfho_60_obs, 4),
            "SFHo_pred_tfail_s": round(tf_60_sfho, 3),
            "m095_pred_tfail_s": round(tf_60_m95, 3),
            "pred_tfail_rel_shift_m095_vs_SFHo": round((tf_60_m95 - tf_60_sfho) / tf_60_sfho, 4),
            "sign_inverted": True,
        },
        "note": (
            "Controlled 3-EOS 2D FLASH test on 60 Msun (xi_2.5=0.633): model gets 2/3 channels (misclassifying m0.95 as Ch 3, "
            "though E_expl=0.057 B sits near the Ch 1/Ch 3 transition) and overpredicts the m0.55/m0.95 collapse-time stretch "
            "(3.40x constant-eta vs 1.56x observed; 2.23x 1D t_fail) because higher m* triggers earlier shock revival "
            "(0.292 vs 0.346 s) and stronger early mass expulsion, lowering post-revival accretion efficiency eta_acc by 2.26x "
            "(0.283 vs 0.640). This also reverses the sign of m0.95 vs SFHo (+24% later in 2D vs -7.4% earlier in 1D t_fail)."
        ),
    }
    print(f"  EA25 60 Msun controlled 3-EOS 2D test: exact={ea25_summary['exact_channel_correct']}/3 (m0.95->Ch3 miss) | t_obs ratio={ea25_summary['obs_tBHF_ratio_m055_over_m095']}x vs model t_BHSN={ea25_summary['pred_tBHSN_base_ratio_m055_over_m095']}x | implied eta_acc(t_sr): m0.95={ea25_by_m['m0.95']['eta_acc_implied_tsr']:.4f}, m0.75={ea25_by_m['m0.75']['eta_acc_implied_tsr']:.4f}, m0.55={ea25_by_m['m0.55']['eta_acc_implied_tsr']:.4f} ({ea25_summary['implied_eta_ratio_m055_over_m095']}x)")

    # (b) Eggenberger Andersen+2026 (23 2D FLASH SFHo models) — exact 18/18 Fig. 5 t_BH & channel-label evaluation
    ea_tbh_pts = [p[0] for p in cat["eggenberger_andersen_2026"]["fig5_bh_endpoints"]]
    ea_eval = []
    ea_etas, ea_xis_bh, ea_tobs_bh, ea_tf_bh, ea_rel_base = [], [], [], [], []
    for r in ea_rows:
        ch_b, t_b, tf, sc, mc = classify_high_xi(r["xi_25"], "SFHo")
        t_obs = r.get("t_BH_obs_s")
        t_multi = T_REV_BASE + (tf - T_REV_BASE) / ETA_BASE
        eta_i = ((tf - T_REV_BASE) / (t_obs - T_REV_BASE)) if (t_obs is not None and t_obs > T_REV_BASE) else None
        rel_err_b = ((t_multi - t_obs) / t_obs) if t_obs is not None else None
        if t_obs is not None:
            ea_etas.append(eta_i)
            ea_xis_bh.append(r["xi_25"])
            ea_tobs_bh.append(t_obs)
            ea_tf_bh.append(tf)
            ea_rel_base.append(abs(rel_err_b))
        ea_eval.append({
            **r,
            "t_fail_SFHo_pred": round(tf, 3),
            "t_multiD_eta023_s": round(t_multi, 3),
            "t_pred_baseline_s": round(t_b, 3),
            "pred_channel_baseline": ch_b,
            "eta_acc_implied": (round(eta_i, 4) if eta_i is not None else None),
            "rel_err_tBHSN_base": (round(rel_err_b, 4) if rel_err_b is not None else None),
            "s_cross": round(sc, 3),
            "M_cross": round(mc, 3),
        })
    ea_etas_a = np.array(ea_etas)
    ea_xis_a = np.array(ea_xis_bh)
    ea_tobs_a = np.array(ea_tobs_bh)
    ea_tf_a = np.array(ea_tf_bh)
    eta_ea_med = float(np.median(ea_etas_a))
    eta_ea_mean = float(np.mean(ea_etas_a))
    eta_ea_iqr = [round(float(np.percentile(ea_etas_a, 25)), 4), round(float(np.percentile(ea_etas_a, 75)), 4)]
    eta_ea_r_xi = float(np.corrcoef(ea_xis_a, ea_etas_a)[0, 1])
    ea_rel_med_eta = np.abs((T_REV_BASE + (ea_tf_a - T_REV_BASE) / eta_ea_med) - ea_tobs_a) / ea_tobs_a

    # (c) Burrows+2025 (21 3D Fornax SFHo models) — per-model & channel-label evaluation
    bv_rows = cat["burrows_2025_table1"]
    bv_eval = []
    for r in bv_rows:
        xi = r["xi_25"]
        if xi >= 0.08:
            ch_b, t_b, tf, sc, _ = classify_high_xi(xi, "SFHo")
        else:
            ch_b, t_b, tf, sc = "NS_or_Ch2", float("inf"), float("inf"), 0.0
        bv_eval.append({
            **r,
            "t_fail_SFHo_pred": (round(tf, 3) if np.isfinite(tf) else None),
            "t_pred_baseline_s": (round(t_b, 3) if np.isfinite(t_b) else None),
            "pred_channel_baseline": ch_b,
            "s_cross": round(sc, 3),
        })

    def eval_ea26_channels(eta, t_max=T_MAX_BASE, dt_abort=DT_ABORT_BASE):
        """Evaluate exact channel labels (Ch3 / Ch1 / NS_or_Ch2) AND combined BH score on EA26 (22 resolved)."""
        conf = {
            "BHSN_Ch1": {"Ch3": 0, "Ch1": 0, "NS_or_Ch2": 0},
            "nonBH_2s": {"Ch3": 0, "Ch1": 0, "NS_or_Ch2": 0},
        }
        mis_ch3, mis_nonbh = [], []
        tp = fp = tn = fn = 0
        for r in ea_rows:
            if r["outcome"] == "evolving_2s":
                continue
            ch, _, _, _, _ = classify_high_xi(r["xi_25"], "SFHo", eta_acc=eta, t_max=t_max, dt_abort=dt_abort)
            conf[r["outcome"]][ch] += 1
            if r["outcome"] == "BHSN_Ch1" and ch == "Ch3":
                mis_ch3.append(r["M_ZAMS"])
            if r["outcome"] == "nonBH_2s" and ch != "NS_or_Ch2":
                mis_nonbh.append(r["M_ZAMS"])
            truth_bh = (r["outcome"] == "BHSN_Ch1")
            pred_bh = ch in ("Ch1", "Ch3")
            if pred_bh and truth_bh: tp += 1
            elif pred_bh and not truth_bh: fp += 1
            elif (not pred_bh) and (not truth_bh): tn += 1
            else: fn += 1
        ch_correct = conf["BHSN_Ch1"]["Ch1"] + conf["nonBH_2s"]["NS_or_Ch2"]
        total = 22
        return {
            "exact_channel_correct": ch_correct,
            "total": total,
            "exact_channel_acc": round(ch_correct / total, 4),
            "maj_class_baseline": 18,
            "maj_class_acc": round(18 / total, 4),
            "confusion": conf,
            "BHSN_misclassed_as_Ch3": mis_ch3,
            "nonBH_misclassed_as_BH": mis_nonbh,
            "combined_BH_correct": tp + tn,
            "combined_BH_acc": round((tp + tn) / total, 4),
            "combined_TP_FP_TN_FN": [tp, fp, tn, fn],
        }

    def eval_b25_channels(eta, t_max=T_MAX_BASE, dt_abort=DT_ABORT_BASE):
        """Evaluate exact channel labels on Burrows+2025 (all 21 models + 19 non-Ch4 subset)."""
        conf = {
            "NS": {"Ch3": 0, "Ch1": 0, "NS_or_Ch2": 0},
            "BH_Ch1_BHSN": {"Ch3": 0, "Ch1": 0, "NS_or_Ch2": 0},
            "BH_Ch2_fallback": {"Ch3": 0, "Ch1": 0, "NS_or_Ch2": 0},
            "BH_Ch3_aborted": {"Ch3": 0, "Ch1": 0, "NS_or_Ch2": 0},
            "BH_Ch4_silent": {"Ch3": 0, "Ch1": 0, "NS_or_Ch2": 0},
        }
        ns_mis = []
        tp = fp = tn = fn = 0
        for r in bv_rows:
            if r["xi_25"] < 0.08:
                ch = "NS_or_Ch2"
            else:
                ch, _, _, _, _ = classify_high_xi(r["xi_25"], "SFHo", eta_acc=eta, t_max=t_max, dt_abort=dt_abort)
            conf[r["channel"]][ch] += 1
            if r["channel"] == "NS" and ch != "NS_or_Ch2":
                ns_mis.append(r["model"])
            if r["channel"] != "BH_Ch4_silent":
                truth_bh = r["channel"] in ("BH_Ch1_BHSN", "BH_Ch3_aborted")
                pred_bh = ch in ("Ch1", "Ch3")
                if pred_bh and truth_bh: tp += 1
                elif pred_bh and not truth_bh: fp += 1
                elif (not pred_bh) and (not truth_bh): tn += 1
                else: fn += 1
        # Exact 3-bucket match on non-Ch4 (Ch3, Ch1, NS_or_Ch2; note Ch2 is pooled with NS!)
        non_ch4_3class = conf["BH_Ch3_aborted"]["Ch3"] + conf["BH_Ch1_BHSN"]["Ch1"] + conf["NS"]["NS_or_Ch2"] + conf["BH_Ch2_fallback"]["NS_or_Ch2"]
        # Strict match across all 21 models: Ch4 (2) are outside model (missed); Ch2 (1) is pooled with NS
        all21_pooled_ch2 = non_ch4_3class  # Ch4 contributes 0/2
        all21_strict_5ch = conf["BH_Ch3_aborted"]["Ch3"] + conf["BH_Ch1_BHSN"]["Ch1"] + conf["NS"]["NS_or_Ch2"]
        return {
            "non_Ch4_3bucket_correct": non_ch4_3class,
            "non_Ch4_total": 19,
            "non_Ch4_3bucket_acc": round(non_ch4_3class / 19, 4),
            "all21_pooled_Ch2_correct": all21_pooled_ch2,
            "all21_pooled_Ch2_acc": round(all21_pooled_ch2 / 21, 4),
            "all21_strict_5ch_correct": all21_strict_5ch,
            "all21_strict_5ch_acc": round(all21_strict_5ch / 21, 4),
            "maj_class_NS_baseline_all21": 15,
            "maj_class_pooled_Ch2_baseline_all21": 16,
            "maj_class_nonCh4_baseline": 16,
            "confusion": conf,
            "NS_misclassed_as_BH": ns_mis,
            "combined_BH_nonCh4_correct": tp + tn,
            "combined_BH_nonCh4_TP_FP_TN_FN": [tp, fp, tn, fn],
        }

    # Implied eta_acc from B25 and exact 18/18 EA26 Fig. 5
    tf_100, _, _ = t_bh_fail(0.81, "SFHo")
    tf_40, _, _ = t_bh_fail(0.54, "SFHo")
    tf_1956, _, _ = t_bh_fail(0.45, "SFHo")
    eta_b40 = (tf_40 - T_REV_BASE) / (1.760 - T_REV_BASE)
    eta_b19 = (tf_1956 - T_REV_BASE) / (3.890 - T_REV_BASE)
    eta_from_b25 = 0.5 * (eta_b40 + eta_b19)
    eta_from_ea_med18 = eta_ea_med  # exact 18-model median (no rank-endpoint pairing assumption)
    ea_rel_loso_b25 = np.abs((T_REV_BASE + (ea_tf_a - T_REV_BASE) / eta_from_b25) - ea_tobs_a) / ea_tobs_a
    b25_rel_loso_ea_m40 = ((T_REV_BASE + (tf_40 - T_REV_BASE) / eta_from_ea_med18) - 1.760) / 1.760
    b25_rel_loso_ea_m19 = ((T_REV_BASE + (tf_1956 - T_REV_BASE) / eta_from_ea_med18) - 3.890) / 3.890

    ch_ea_base5 = eval_ea26_channels(ETA_BASE, 5.0)
    ch_ea_base2 = eval_ea26_channels(ETA_BASE, 2.0)
    ch_b25_base5 = eval_b25_channels(ETA_BASE, 5.0)
    ch_ea_loso5 = eval_ea26_channels(eta_from_b25, 5.0)
    ch_ea_loso2 = eval_ea26_channels(eta_from_b25, 2.0)
    ch_b25_loso5 = eval_b25_channels(eta_from_ea_med18, 5.0)
    # Diagnostic check 1: lower dt_abort to 0.15 s (t_Ch3 = 0.45 s)
    ch_ea_t045 = eval_ea26_channels(ETA_BASE, 5.0, dt_abort=0.15)
    ch_b25_t045 = eval_b25_channels(ETA_BASE, 5.0, dt_abort=0.15)
    ch_s95_t045, _, _, _, _ = classify_high_xi(0.75, "sM_m0.95", dt_abort=0.15)
    # Diagnostic check 2: physically self-consistent post-revival Ch 3 criterion
    # (t_multiD = t_rev + (t_fail - t_rev)/eta_acc <= 0.55 s  <=>  t_fail <= 0.30 + 0.23*0.25 = 0.3575 s)
    dt_abort_postrev = ETA_BASE * DT_ABORT_BASE  # 0.0575 s -> t_fail_crit = 0.3575 s
    ch_ea_postrev = eval_ea26_channels(ETA_BASE, 5.0, dt_abort=dt_abort_postrev)
    ch_b25_postrev = eval_b25_channels(ETA_BASE, 5.0, dt_abort=dt_abort_postrev)
    ch_s95_postrev, _, _, _, _ = classify_high_xi(0.75, "sM_m0.95", dt_abort=dt_abort_postrev)
    t_multi_m100 = T_REV_BASE + (tf_100 - T_REV_BASE) / ETA_BASE
    t_multi_s95 = T_REV_BASE + (tf_s95_s18 - T_REV_BASE) / ETA_BASE

    print(f"  Burrows+2025 m100 (Ch 3, SFHo): t_fail={tf_100:.3f}s vs obs 0.442s ({(tf_100-0.442)/0.442*100:+.1f}%)")
    print(f"  Burrows+2025 implied eta_acc: m40={eta_b40:.3f}, m19.56={eta_b19:.3f} (mean={eta_from_b25:.3f})")
    print(f"  EA26 exact 18/18 implied eta_acc: median={eta_ea_med:.4f}, mean={eta_ea_mean:.4f}, IQR={eta_ea_iqr}, range=[{float(np.min(ea_etas_a)):.4f}, {float(np.max(ea_etas_a)):.4f}] ({float(np.max(ea_etas_a)/np.min(ea_etas_a)):.2f}x), Pearson r(xi_2.5, eta)={eta_ea_r_xi:+.4f}")
    print(f"  EA26 exact 18/18 t_BHSN |rel err|: base eta=0.23 -> med={np.median(ea_rel_base)*100:.1f}%, max={np.max(ea_rel_base)*100:.1f}% | med eta={eta_ea_med:.3f} -> med={np.median(ea_rel_med_eta)*100:.1f}%, max={np.max(ea_rel_med_eta)*100:.1f}%")
    print(f"  [Channel-label test] Baseline (t_Ch3=0.55s, eta=0.23, t_max=5s):")
    print(f"    EA26 (22): exact={ch_ea_base5['exact_channel_correct']}/22 ({ch_ea_base5['exact_channel_acc']*100:.1f}%, maj=18/22=81.8%) | BHSN->Ch3={ch_ea_base5['BHSN_misclassed_as_Ch3']} | nonBH->Ch1={ch_ea_base5['nonBH_misclassed_as_BH']} | combined_BH={ch_ea_base5['combined_BH_correct']}/22")
    print(f"    EA26 (22, t_max=2s): exact={ch_ea_base2['exact_channel_correct']}/22 ({ch_ea_base2['exact_channel_acc']*100:.1f}%) | conf={ch_ea_base2['confusion']}")
    print(f"    B25  (21): non-Ch4 3-bucket={ch_b25_base5['non_Ch4_3bucket_correct']}/19, all-21 pooled-Ch2={ch_b25_base5['all21_pooled_Ch2_correct']}/21 ({ch_b25_base5['all21_pooled_Ch2_acc']*100:.1f}%), strict-5ch={ch_b25_base5['all21_strict_5ch_correct']}/21 | conf={ch_b25_base5['confusion']}")
    print(f"  [LOSO channel-label test]:")
    print(f"    B25->EA26 (eta={eta_from_b25:.3f}, t_max=5s): exact={ch_ea_loso5['exact_channel_correct']}/22 ({ch_ea_loso5['exact_channel_acc']*100:.1f}%), combined_BH={ch_ea_loso5['combined_BH_correct']}/22, med_tBHSN_err={np.median(ea_rel_loso_b25)*100:.1f}% | t_max=2s: exact={ch_ea_loso2['exact_channel_correct']}/22, combined_BH={ch_ea_loso2['combined_BH_correct']}/22")
    print(f"    EA26->B25 (exact 18-model median eta={eta_from_ea_med18:.3f}, t_max=5s): non-Ch4 3-bucket={ch_b25_loso5['non_Ch4_3bucket_correct']}/19, all-21 pooled-Ch2={ch_b25_loso5['all21_pooled_Ch2_correct']}/21, strict-5ch={ch_b25_loso5['all21_strict_5ch_correct']}/21, NS->Ch1={ch_b25_loso5['NS_misclassed_as_BH']}")
    print(f"  [Alt cutoff check 1: t_Ch3=0.45s]: EA26 exact={ch_ea_t045['exact_channel_correct']}/22 (BHSN->Ch3={ch_ea_t045['BHSN_misclassed_as_Ch3']}), B25 non-Ch4={ch_b25_t045['non_Ch4_3bucket_correct']}/19, SRO 0.95 STILL -> {ch_s95_t045}!")
    print(f"  [Alt cutoff check 2: post-revival t_multiD<=0.55s (t_fail<=0.3575s)]: EA26 exact={ch_ea_postrev['exact_channel_correct']}/22, B25 non-Ch4={ch_b25_postrev['non_Ch4_3bucket_correct']}/19 (m100 t_multiD={t_multi_m100:.3f}s), SRO 0.95 STILL -> {ch_s95_postrev} (t_multiD={t_multi_s95:.3f}s)!")

    # Diagnostic check 3: compactness-dependent linear eta_acc(xi_2.5) under strict LOSO
    # (tests whether relaxing scalar eta_acc fixes EA26/B25 channel accuracy and SRO 0.95)
    b_ea_lin, a_ea_lin = [float(v) for v in np.polyfit(ea_xis_a, ea_etas_a, 1)]
    b_b25_lin = (eta_b40 - eta_b19) / (0.54 - 0.45)
    a_b25_lin = eta_b19 - b_b25_lin * 0.45

    def eval_lin_eta(a_, b_, suite, tmax=5.0, postrev_ch3=True):
        if suite == "EA26":
            ok = 0; mis3, misns, misnb, rerrs = [], [], [], []
            for r in ea_rows:
                if r["outcome"] == "evolving_2s": continue
                xi = r["xi_25"]
                tf, _, _ = t_bh_fail(xi, "SFHo")
                eta_i = float(np.clip(a_ + b_ * xi, 0.05, 1.0))
                tm = T_REV_BASE + (tf - T_REV_BASE) / eta_i
                is_ch3 = (tm <= T_CH3_BASE) if postrev_ch3 else (tf <= T_CH3_BASE)
                ch = "Ch3" if is_ch3 else ("Ch1" if tm <= tmax else "NS_or_Ch2")
                truth = "Ch1" if r["outcome"] == "BHSN_Ch1" else "NS_or_Ch2"
                if ch == truth: ok += 1
                elif truth == "Ch1" and ch == "Ch3": mis3.append(r["M_ZAMS"])
                elif truth == "Ch1" and ch == "NS_or_Ch2": misns.append(r["M_ZAMS"])
                elif truth == "NS_or_Ch2" and ch != "NS_or_Ch2": misnb.append(r["M_ZAMS"])
                if r.get("t_BH_obs_s") is not None:
                    rerrs.append(abs(tm - r["t_BH_obs_s"]) / r["t_BH_obs_s"])
            return {"exact_correct": ok, "total": 22, "BHSN_to_Ch3": mis3, "BHSN_to_NS_or_Ch2": misns, "nonBH_to_Ch1": misnb,
                    "med_tBHSN_rel_err": round(float(np.median(rerrs)), 4), "max_tBHSN_rel_err": round(float(np.max(rerrs)), 4)}
        ok_nc4 = 0; ns_mis = []
        for r in bv_rows:
            xi = r["xi_25"]
            if xi < 0.08:
                ch = "NS_or_Ch2"
            else:
                tf, _, _ = t_bh_fail(xi, "SFHo")
                eta_i = float(np.clip(a_ + b_ * xi, 0.05, 1.0))
                tm = T_REV_BASE + (tf - T_REV_BASE) / eta_i
                is_ch3 = (tm <= T_CH3_BASE) if postrev_ch3 else (tf <= T_CH3_BASE)
                ch = "Ch3" if is_ch3 else ("Ch1" if tm <= tmax else "NS_or_Ch2")
            if r["channel"] == "NS" and ch != "NS_or_Ch2": ns_mis.append(r["model"])
            if r["channel"] != "BH_Ch4_silent":
                truth = "Ch3" if r["channel"] == "BH_Ch3_aborted" else ("Ch1" if r["channel"] == "BH_Ch1_BHSN" else "NS_or_Ch2")
                ok_nc4 += int(ch == truth)
        return {"non_Ch4_3bucket_correct": ok_nc4, "non_Ch4_total": 19, "NS_to_Ch1": ns_mis}

    tm_s95_ea_lin = T_REV_BASE + (tf_s95_s18 - T_REV_BASE) / float(np.clip(a_ea_lin + b_ea_lin * 0.75, 0.05, 1.0))
    tm_s95_b25_lin = T_REV_BASE + (tf_s95_s18 - T_REV_BASE) / float(np.clip(a_b25_lin + b_b25_lin * 0.75, 0.05, 1.0))
    tm_100_ea_lin = T_REV_BASE + (tf_100 - T_REV_BASE) / float(np.clip(a_ea_lin + b_ea_lin * 0.81, 0.05, 1.0))
    # Coupled (xi_2.5, m*) out-of-sample check on SRO 0.95 using consistent t_rev=0.30 s across m0.95 and SFHo
    eta_60_sfho_raw = (tf_60_sfho - T_REV_BASE) / (sfho_60_obs - T_REV_BASE)
    eos_fb_m095_over_sfho_t030 = ea25_raw["m0.95"]["eta_030"] / eta_60_sfho_raw
    eta_s95_coupled_ea = float(np.clip((a_ea_lin + b_ea_lin * 0.75) * eos_fb_m095_over_sfho_t030, 0.05, 1.0))
    eta_s95_coupled_b25 = float(np.clip((a_b25_lin + b_b25_lin * 0.75) * eos_fb_m095_over_sfho_t030, 0.05, 1.0))
    tm_s95_coupled_ea = T_REV_BASE + (tf_s95_s18 - T_REV_BASE) / eta_s95_coupled_ea
    tm_s95_coupled_b25 = T_REV_BASE + (tf_s95_s18 - T_REV_BASE) / eta_s95_coupled_b25
    loso_lin_eta_check = {
        "EA26_fit_eta_of_xi": {"intercept": round(a_ea_lin, 4), "slope": round(b_ea_lin, 4)},
        "B25_fit_eta_of_xi": {"intercept": round(a_b25_lin, 4), "slope": round(b_b25_lin, 4)},
        "LOSO_EA26_to_B25_postrev": eval_lin_eta(a_ea_lin, b_ea_lin, "B25", 5.0, True),
        "LOSO_B25_to_EA26_postrev_5s": eval_lin_eta(a_b25_lin, b_b25_lin, "EA26", 5.0, True),
        "LOSO_B25_to_EA26_postrev_2s": eval_lin_eta(a_b25_lin, b_b25_lin, "EA26", 2.0, True),
        "B25_m100_t_multiD_EA26_lin_s": round(tm_100_ea_lin, 3),
        "SRO_095_t_multiD_EA26_lin_s": round(tm_s95_ea_lin, 3),
        "SRO_095_t_multiD_B25_lin_s": round(tm_s95_b25_lin, 3),
        "SRO_095_still_Ch3_miss": bool(tm_s95_ea_lin <= T_CH3_BASE and tm_s95_b25_lin <= T_CH3_BASE),
        "SRO_095_coupled_xi_mstar_check": {
            "EA25_eta_ratio_m095_over_SFHo_t030": round(eos_fb_m095_over_sfho_t030, 4),
            "t_multiD_EA26_coupled_s": round(tm_s95_coupled_ea, 3),
            "t_multiD_B25_coupled_s": round(tm_s95_coupled_b25, 3),
            "obs_2D_2xres_to_std_s": [0.50, 0.62],
            "note": "Including EA25's consistent t_rev=0.30 s m0.95/SFHo shock-revival feedback factor (0.584) lifts SRO 0.95 t_multiD from 0.411-0.427 s into 0.490-0.518 s (bracketing 2x-res 2D 0.50 s), though still below 0.55 s.",
        },
        "note": (
            "Replacing scalar eta_acc with linear eta_acc(xi_2.5) + self-consistent t_multiD<=0.55 s improves strict-LOSO "
            "accuracy to 20/22 on EA26 (med t_BHSN error 19.9% vs 40.0% const B25; 16/22 at 2 s) and 19/19 non-Ch4 on B25, "
            "but STILL misclassifies SRO 0.95 as Ch 3 (0.411-0.427 s <= 0.55 s; 0.490-0.518 s even with consistent t_rev=0.30 s EA25 m0.95/SFHo feedback)."
        ),
    }
    print(f"  [Alt check 3: LOSO linear eta(xi) + t_multiD<=0.55s]: B25->EA26 exact={loso_lin_eta_check['LOSO_B25_to_EA26_postrev_5s']['exact_correct']}/22 (med err {loso_lin_eta_check['LOSO_B25_to_EA26_postrev_5s']['med_tBHSN_rel_err']*100:.1f}%), EA26->B25={loso_lin_eta_check['LOSO_EA26_to_B25_postrev']['non_Ch4_3bucket_correct']}/19, SRO 0.95 STILL Ch3 ({tm_s95_ea_lin:.3f}/{tm_s95_b25_lin:.3f}s)!")

    # Verify exact failed-SN limit (eta_acc=1.0, t_rev=0.0, dt_abort=0.0, t_max=1e6)
    lim_errs = []
    for xi in (0.25, 0.40, 0.544, 0.70, 0.879):
        tf, _, _ = t_bh_fail(xi, "SRO")
        _, tb, _, _, _ = classify_high_xi(xi, "SRO", t_rev=0.0, dt_abort=0.0, eta_acc=1.0, t_max=1e6)
        lim_errs.append(abs(tb - tf) / tf)
    print(f"  Failed-SN limit check (eta=1, t_rev=0): max rel diff = {max(lim_errs):.2e}")

    # --- [4] Empirical xi_2.5 <-> M_CO mapping (solar-Z EA26 + Maltsev+2025) ---
    m_co_x, m_co_y = [], []
    for r in ea_rows:
        if r["M_CO"] is not None:
            m_co_x.append(r["xi_25"])
            m_co_y.append(r["M_CO"])
    for r in cat["maltsev_2025"]["models_3d_29"]:
        if r["model"].startswith("s") and r["xi_25"] is not None and r["xi_25"] >= 0.20:
            m_co_x.append(r["xi_25"])
            m_co_y.append(r["M_CO"])
    mc_x = np.array(m_co_x)
    mc_y = np.array(m_co_y)
    mco_c = np.polyfit(mc_x, mc_y, 1)
    mco_res = mc_y - np.polyval(mco_c, mc_x)
    mco_r2 = float(1.0 - np.var(mco_res) / np.var(mc_y))
    mco_rms = float(np.sqrt(np.mean(mco_res ** 2)))
    print(f"\n=== [4] Solar-Z M_CO(xi_2.5) fit (n={len(mc_x)}): M_CO = {mco_c[0]:.2f}*xi + {mco_c[1]:.2f}, R^2={mco_r2:.3f}, RMS={mco_rms:.2f} Msun ===")

    # --- [5] Unvalidated, parameter-dependent multi-EOS boundary estimates ---
    def find_xi_crit(eos_key: str, t_target_fail: float, beta=beta_1p, m0=M0_BASE, f_hot=1.0,
                     xi_lo=0.08, xi_hi=1.80):
        def g(xi):
            return t_bh_fail(xi, eos_key, beta=beta, m0=m0, f_hot=f_hot)[0] - t_target_fail
        glo, ghi = g(xi_lo), g(xi_hi)
        if glo <= 0:
            return xi_lo
        if ghi >= 0:
            return xi_hi
        return float(brentq(g, xi_lo, xi_hi, xtol=1e-5))

    eos_order = [
        "sM_m0.55", "sM_m0.65", "sM_m0.75", "sM_m0.85", "sM_m0.95",
        "sP_P100.0", "sP_P112.5", "sP_P125.0", "sP_P137.5", "sP_P150.0",
        "LS180", "LS220", "SFHo", "SRO", "DD2", "BHB_Lphi", "FSU_Gold",
        "H_Shen", "H_Shen_Lambda", "Togashi", "APR", "LS375",
    ]
    print(f"\n=== [5] Multi-EOS Boundary Estimates (unvalidated, parameter-dependent; t_Ch3={T_CH3_BASE:.2f}s, t_Ch1={T_CH1_BASE:.2f}s) ===")
    xi_ch3_sfho = find_xi_crit("SFHo", T_CH3_BASE)
    xi_ch1_sfho = find_xi_crit("SFHo", T_CH1_BASE)
    m0_sfho = float(np.polyval(lib["SFHo"]["poly"], 0.05))
    shift_rows = []
    for ek in eos_order:
        xc3 = find_xi_crit(ek, T_CH3_BASE)
        xc1 = find_xi_crit(ek, T_CH1_BASE)
        m_cold = float(np.polyval(lib[ek]["poly"], 0.05))
        s_hi_e = min(float(lib[ek]["s_range"][1]), 4.95)
        s3, _ = solve_crossing(lib[ek]["poly"], s_of_M_xi, xc3, s_hi=s_hi_e)
        s1, _ = solve_crossing(lib[ek]["poly"], s_of_M_xi, xc1, s_hi=s_hi_e)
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

    # Exact vector-SVG 6-track (incl. u40WHW02) boundary-shift check vs pixel-digitized 5-track baseline
    prog_xis_v6 = [
        ("s50WH07", 0.221), ("s25WH07", 0.330), ("z25WHW02", 0.389),
        ("s40WH07", 0.544), ("u40WHW02", 0.638), ("u75WHW02", 0.879),
    ]
    lxs_v6 = np.array([np.log(x) for _, x in prog_xis_v6])
    mg_v6 = np.linspace(1.75, 3.15, 281)
    s_mat_v6 = []
    for nm_, _ in prog_xis_v6:
        pts_ = vec_data["tracks_sM_fig12"][nm_]
        ms_ = np.array([q[1] for q in pts_]); ss_ = np.array([q[0] for q in pts_])
        idx_ = np.argsort(ms_); ms_, ss_ = ms_[idx_], ss_[idx_]
        sl_lo_ = (ss_[4] - ss_[0]) / (ms_[4] - ms_[0])
        sl_hi_ = (ss_[-1] - ss_[-5]) / (ms_[-1] - ms_[-5])
        sg_ = np.interp(mg_v6, ms_, ss_)
        sg_ = np.where(mg_v6 < ms_[0], ss_[0] + sl_lo_ * (mg_v6 - ms_[0]), sg_)
        sg_ = np.where(mg_v6 > ms_[-1], ss_[-1] + sl_hi_ * (mg_v6 - ms_[-1]), sg_)
        s_mat_v6.append(sg_)
    s_mat_v6 = np.array(s_mat_v6)
    beta_v6 = vec_audit["track_calibrations"]["sM_fig12_tracks"]["beta"]
    sro_sv6 = np.array(vec_data["literature_EOS"]["SRO"]["s"])
    sro_mv6 = np.array(vec_data["literature_EOS"]["SRO"]["M"])

    def _cross_v6(se_, me_, xi_):
        lx_ = float(np.log(np.clip(xi_, 0.08, 1.8)))
        if lx_ <= lxs_v6[0]:
            sv_ = s_mat_v6[0] + (lx_ - lxs_v6[0]) / (lxs_v6[1] - lxs_v6[0]) * (s_mat_v6[1] - s_mat_v6[0])
        elif lx_ >= lxs_v6[-1]:
            sv_ = s_mat_v6[-1] + (lx_ - lxs_v6[-1]) / (lxs_v6[-1] - lxs_v6[-2]) * (s_mat_v6[-1] - s_mat_v6[-2])
        else:
            j_ = int(np.searchsorted(lxs_v6, lx_) - 1)
            f_ = (lx_ - lxs_v6[j_]) / (lxs_v6[j_ + 1] - lxs_v6[j_])
            sv_ = (1.0 - f_) * s_mat_v6[j_] + f_ * s_mat_v6[j_ + 1]
        sl_ = max(0.0, float((me_[-1] - me_[-5]) / (se_[-1] - se_[-5])))
        ye_ = np.where(sv_ > se_[-1], me_[-1] + sl_ * (sv_ - se_[-1]), np.interp(sv_, se_, me_))
        df_ = ye_ - mg_v6
        ix_ = np.where((df_[:-1] >= 0.0) & (df_[1:] < 0.0))[0]
        if len(ix_) == 0:
            return float(mg_v6[0]) if df_[0] < 0 else float(mg_v6[-1])
        i_ = int(ix_[0])
        return float(mg_v6[i_] + df_[i_] / (df_[i_] - df_[i_ + 1]) * (mg_v6[i_ + 1] - mg_v6[i_]))

    def _xi_crit_v6(ek_, t_tgt_):
        if ek_.startswith("sM_"):
            d_ = vec_data["sM"][ek_[3:]]; se_, me_ = np.array(d_["s"]), np.array(d_["M_med"])
        elif ek_.startswith("sP_"):
            d_ = vec_data["sP"][ek_[3:]]; se_, me_ = np.array(d_["s"]), np.array(d_["M_med"])
        else:
            d_ = vec_data["literature_EOS"][ek_]; se_, me_ = np.array(d_["s"]), np.array(d_["M"])
        return float(brentq(
            lambda x_: 0.361 * x_ ** (-1.643) * ((_cross_v6(se_, me_, x_) - M0_BASE) / (_cross_v6(sro_sv6, sro_mv6, x_) - M0_BASE)) ** (1.0 / beta_v6) - t_tgt_,
            0.08, 1.80, xtol=1e-5,
        ))

    sr_by_e = {r["eos"]: r for r in shift_rows}
    primary_10 = ("LS180", "LS220", "SFHo", "SRO", "DD2", "sM_m0.95", "sM_m0.75", "sM_m0.55", "sP_P100.0", "sP_P150.0")
    v6_bounds = {}
    for ek_ in eos_order:
        c3_ = _xi_crit_v6(ek_, T_CH3_BASE)
        c1_ = _xi_crit_v6(ek_, T_CH1_BASE)
        v6_bounds[ek_] = {
            "xi_Ch3_vec6": round(c3_, 4), "diff_Ch3_vs_base": round(c3_ - sr_by_e[ek_]["xi_Ch3"], 4),
            "xi_Ch1_vec6": round(c1_, 4), "diff_Ch1_vs_base": round(c1_ - sr_by_e[ek_]["xi_Ch1"], 4),
        }
    non_extrap_diffs = [abs(v6_bounds[k]["diff_Ch3_vs_base"]) for k in primary_10 if k != "sM_m0.55"] + [
        abs(v6_bounds[k]["diff_Ch1_vs_base"]) for k in primary_10
    ]
    all22_diffs = [(abs(v6_bounds[k]["diff_Ch3_vs_base"]), k, "Ch3", v6_bounds[k]["diff_Ch3_vs_base"]) for k in eos_order] + [
        (abs(v6_bounds[k]["diff_Ch1_vs_base"]), k, "Ch1", v6_bounds[k]["diff_Ch1_vs_base"]) for k in eos_order
    ]
    worst_all22 = max(all22_diffs, key=lambda t: t[0])
    vec_audit["vector6_boundary_convergence"] = {
        "beta_vec6": beta_v6,
        "includes_u40WHW02": True,
        "max_abs_diff_primary10_non_extrapolated_xi": round(max(non_extrap_diffs), 4),
        "max_abs_diff_all22_xi": round(worst_all22[0], 4),
        "worst_all22_entry": f"{worst_all22[1]} {worst_all22[2]} ({worst_all22[3]:+.4f})",
        "bounds": v6_bounds,
        "key_shifts_vec6": {
            "DD2_minus_LS180": {"Ch3": round(v6_bounds["DD2"]["xi_Ch3_vec6"] - v6_bounds["LS180"]["xi_Ch3_vec6"], 4),
                                "Ch1": round(v6_bounds["DD2"]["xi_Ch1_vec6"] - v6_bounds["LS180"]["xi_Ch1_vec6"], 4)},
            "DD2_minus_LS220": {"Ch3": round(v6_bounds["DD2"]["xi_Ch3_vec6"] - v6_bounds["LS220"]["xi_Ch3_vec6"], 4),
                                "Ch1": round(v6_bounds["DD2"]["xi_Ch1_vec6"] - v6_bounds["LS220"]["xi_Ch1_vec6"], 4)},
            "SRO_minus_SFHo":  {"Ch3": round(v6_bounds["SRO"]["xi_Ch3_vec6"] - v6_bounds["SFHo"]["xi_Ch3_vec6"], 4),
                                "Ch1": round(v6_bounds["SRO"]["xi_Ch1_vec6"] - v6_bounds["SFHo"]["xi_Ch1_vec6"], 4)},
            "sM_span":         {"Ch3": round(v6_bounds["sM_m0.55"]["xi_Ch3_vec6"] - v6_bounds["sM_m0.95"]["xi_Ch3_vec6"], 4),
                                "Ch1": round(v6_bounds["sM_m0.55"]["xi_Ch1_vec6"] - v6_bounds["sM_m0.95"]["xi_Ch1_vec6"], 4)},
            "sP_span":         {"Ch3": round(v6_bounds["sP_P150.0"]["xi_Ch3_vec6"] - v6_bounds["sP_P100.0"]["xi_Ch3_vec6"], 4),
                                "Ch1": round(v6_bounds["sP_P150.0"]["xi_Ch1_vec6"] - v6_bounds["sP_P100.0"]["xi_Ch1_vec6"], 4)},
        },
    }
    print(f"  [Vector-SVG 6-track boundary check]: primary-10 non-extrap max |diff| = {max(non_extrap_diffs):.4f} (sM_m0.55 Ch3 = {v6_bounds['sM_m0.55']['diff_Ch3_vs_base']:+.4f}; all-22 max = {worst_all22[1]} {worst_all22[2]} {worst_all22[3]:+.4f})")

    # Exact vector-SVG 6-track verification of SRO 0.95 failure (incl. beta 95% CI) and BOTH LOSO directions
    def _tf_v6(xi_, se_, me_, bt_=beta_v6, wh6_=False):
        tsro_ = (A_wh6 * xi_ ** (-b_wh6)) if wh6_ else (A_s18 * xi_ ** (-b_s18))
        return tsro_ * ((_cross_v6(se_, me_, xi_) - M0_BASE) / (_cross_v6(sro_sv6, sro_mv6, xi_) - M0_BASE)) ** (1.0 / bt_)

    sm95_v = vec_data["sM"]["m0.95"]
    sm95_sv = np.array(sm95_v["s"], dtype=float)
    sro95_v6_s18 = {fld: round(_tf_v6(0.75, sm95_sv, np.array(sm95_v[fld], dtype=float), beta_v6, False), 3)
                    for fld in ("M_lo", "M_med", "M_hi")}
    sro95_v6_wh6 = {fld: round(_tf_v6(0.75, sm95_sv, np.array(sm95_v[fld], dtype=float), beta_v6, True), 3)
                    for fld in ("M_lo", "M_med", "M_hi")}
    beta_v6_ci95_hi = vec_audit["track_calibrations"]["sM_fig12_tracks"]["beta_bootstrap_95ci"][1]
    sro95_v6_hi_beta95 = round(_tf_v6(0.75, sm95_sv, np.array(sm95_v["M_hi"], dtype=float), beta_v6_ci95_hi, False), 3)
    sfho_sv = np.array(vec_data["literature_EOS"]["SFHo"]["s"], dtype=float)
    sfho_mv = np.array(vec_data["literature_EOS"]["SFHo"]["M"], dtype=float)
    eta_b25_v6 = 0.5 * ((_tf_v6(0.54, sfho_sv, sfho_mv) - T_REV_BASE) / (1.760 - T_REV_BASE)
                        + (_tf_v6(0.45, sfho_sv, sfho_mv) - T_REV_BASE) / (3.890 - T_REV_BASE))
    eta_ea_v6 = float(np.median([(_tf_v6(r["xi_25"], sfho_sv, sfho_mv) - T_REV_BASE) / (r["t_BH_obs_s"] - T_REV_BASE)
                                 for r in ea_rows if r["outcome"] == "BHSN_Ch1"]))
    v6_ea_loso = {}
    for tmax_v in (5.0, 2.0):
        ex_v = cb_v = 0
        for r in ea_rows:
            if r["outcome"] == "evolving_2s": continue
            tf_v = _tf_v6(r["xi_25"], sfho_sv, sfho_mv)
            ch_v = "Ch3" if tf_v <= T_CH3_BASE else ("Ch1" if T_REV_BASE + (tf_v - T_REV_BASE) / eta_b25_v6 <= tmax_v else "NS_or_Ch2")
            tr_v = "Ch1" if r["outcome"] == "BHSN_Ch1" else "NS_or_Ch2"
            ex_v += int(ch_v == tr_v)
            cb_v += int((ch_v in ("Ch1", "Ch3")) == (tr_v == "Ch1"))
        v6_ea_loso[f"tmax_{int(tmax_v)}s"] = {"exact": ex_v, "merged_BH": cb_v, "total": 22}
    v6_b25_nc4 = v6_b25_pool = v6_b25_s5 = 0
    for r in bv_rows:
        if r["xi_25"] < 0.08:
            ch_v = "NS_or_Ch2"
        else:
            tf_v = _tf_v6(r["xi_25"], sfho_sv, sfho_mv)
            ch_v = "Ch3" if tf_v <= T_CH3_BASE else ("Ch1" if T_REV_BASE + (tf_v - T_REV_BASE) / eta_ea_v6 <= T_MAX_BASE else "NS_or_Ch2")
        if r["channel"] != "BH_Ch4_silent":
            tb_v = "Ch3" if r["channel"] == "BH_Ch3_aborted" else ("Ch1" if r["channel"] == "BH_Ch1_BHSN" else "NS_or_Ch2")
            v6_b25_nc4 += int(ch_v == tb_v)
            v6_b25_pool += int(ch_v == tb_v)
            if r["channel"] != "BH_Ch2_fallback":
                v6_b25_s5 += int(ch_v == tb_v)
    vec_audit["vector6_sro95_and_loso_check"] = {
        "SRO_095_s18_s": sro95_v6_s18,
        "SRO_095_wh6_s": sro95_v6_wh6,
        "SRO_095_upper_env_at_beta_ci95_hi_s": sro95_v6_hi_beta95,
        "SRO_095_always_Ch3_miss": bool(sro95_v6_hi_beta95 <= 0.45),
        "LOSO_B25_to_EA26": {"eta_v6": round(eta_b25_v6, 4), **v6_ea_loso},
        "LOSO_EA26_to_B25": {"eta_v6": round(eta_ea_v6, 4), "non_Ch4_3bucket": v6_b25_nc4, "all21_pooled_Ch2": v6_b25_pool, "all21_strict_5ch": v6_b25_s5},
    }
    print(f"  [Vector-SVG 6-track SRO95 & LOSO]: SRO95 S18={sro95_v6_s18['M_med']:.3f}s (env {sro95_v6_s18['M_lo']:.3f}-{sro95_v6_s18['M_hi']:.3f}, hi@beta95={sro95_v6_hi_beta95:.3f}s) | LOSO B25->EA26 5s={v6_ea_loso['tmax_5s']['exact']}/22, 2s={v6_ea_loso['tmax_2s']['exact']}/22 | EA26->B25={v6_b25_nc4}/19 ({v6_b25_pool}/21 pooled, {v6_b25_s5}/21 strict)")

    # --- [6] 14-case parameter sensitivity sweep (includes t_Ch3=0.45s!) ---
    print("\n=== [6] 14-Case Parameter Sensitivity Sweep on Key EOS Shifts ===")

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
        ("baseline",         0.55, 1.381, beta_1p, 1.40, 1.00),
        ("tCh3_0.35s",       0.35, 1.381, beta_1p, 1.40, 1.00),
        ("tCh3_0.45s",       0.45, 1.381, beta_1p, 1.40, 1.00),
        ("tCh3_0.80s",       0.80, 1.381, beta_1p, 1.40, 1.00),
        ("eta_0.15_tmax5",   0.55, 1.005, beta_1p, 1.40, 1.00),
        ("eta_0.35_tmax5",   0.55, 1.945, beta_1p, 1.40, 1.00),
        ("eta_0.55_tmax5",   0.55, 2.885, beta_1p, 1.40, 1.00),
        ("tmax_2s_eta0.23",  0.55, 0.691, beta_1p, 1.40, 1.00),
        ("tmax_10s_eta0.23", 0.55, 2.531, beta_1p, 1.40, 1.00),
        ("beta_0.30",        0.55, 1.381, 0.30,    1.40, 1.00),
        ("beta_0.65",        0.55, 1.381, 0.65,    1.40, 1.00),
        ("M0_1.25",          0.55, 1.381, beta_1p, 1.25, 1.00),
        ("M0_1.55",          0.55, 1.381, beta_1p, 1.55, 1.00),
        ("fhot_0.99",        0.55, 1.381, beta_1p, 1.40, 0.99),
    ]
    for pname, e1, e2 in pairs:
        ch3_vals, ch1_vals = [], []
        for cname, tc3, tc1, bt, m0v, fh in cases:
            v3 = span(e1, e2, tc3, beta=bt, m0=m0v, f_hot=fh)
            v1 = span(e1, e2, tc1, beta=bt, m0=m0v, f_hot=fh)
            sweeps[pname][cname] = {"dxi_Ch3": round(v3, 4), "dxi_Ch1": round(v1, 4)}
            ch3_vals.append(v3)
            ch1_vals.append(v1)
        print(f"  {pname:26s} | Ch3 dxi: base={ch3_vals[0]:+.3f}, range=[{min(ch3_vals):+.3f}, {max(ch3_vals):+.3f}] | Ch1 dxi: base={ch1_vals[0]:+.3f}, range=[{min(ch1_vals):+.3f}, {max(ch1_vals):+.3f}]")

    # Quantitative check: how much does the 2411.11969 EOS-dependent (t_sr, eta_acc(m*)) feedback
    # dampen the constant-eta s_M Ch 1/NS boundary shift if extrapolated to t_max=5 s or 2 s?
    fb_ch1_5s_raw, fb_ch1_2s_raw = {}, {}
    for m_key, rv in ea25_raw.items():
        ek = rv["eos_key"]
        tsr = rv["t_sr"]
        eta_m = rv["eta_sr"]
        fb_ch1_5s_raw[m_key] = find_xi_crit(ek, tsr + eta_m * (5.0 - tsr))
        fb_ch1_2s_raw[m_key] = find_xi_crit(ek, tsr + eta_m * (2.0 - tsr))
    fb_ch1_5s = {k: round(v, 4) for k, v in fb_ch1_5s_raw.items()}
    fb_ch1_2s = {k: round(v, 4) for k, v in fb_ch1_2s_raw.items()}
    ea25_summary["ch1_boundary_with_2D_feedback"] = {
        "tmax_5s": {
            "xi_Ch1": fb_ch1_5s,
            "dxi_m055_minus_m095_with_feedback": round(fb_ch1_5s_raw["m0.55"] - fb_ch1_5s_raw["m0.95"], 4),
            "dxi_m055_minus_m095_const_eta023": round(find_xi_crit("sM_m0.55", T_CH1_BASE) - find_xi_crit("sM_m0.95", T_CH1_BASE), 4),
        },
        "tmax_2s": {
            "xi_Ch1": fb_ch1_2s,
            "dxi_m055_minus_m095_with_feedback": round(fb_ch1_2s_raw["m0.55"] - fb_ch1_2s_raw["m0.95"], 4),
            "dxi_m055_minus_m095_const_eta023": round(find_xi_crit("sM_m0.55", 0.30 + 0.23 * 1.70) - find_xi_crit("sM_m0.95", 0.30 + 0.23 * 1.70), 4),
        },
        "caveat": "Illustrative upper-bound check only: applies 60 Msun 2D feedback ratios globally; shows constant-eta 1D-based s_M Ch 1 shifts (+0.176 at 5 s, +0.330 at 2 s) can be strongly dampened or even cancelled (-0.033 at 5 s, +0.040 at 2 s) by opposing multi-D shock-revival/accretion feedback.",
    }
    print(f"  [2411.11969 feedback impact on s_M Ch 1 shift]: const-eta +0.176 -> {ea25_summary['ch1_boundary_with_2D_feedback']['tmax_5s']['dxi_m055_minus_m095_with_feedback']:+.3f} (t_max=5s) | const-eta +0.330 -> {ea25_summary['ch1_boundary_with_2D_feedback']['tmax_2s']['dxi_m055_minus_m095_with_feedback']:+.3f} (t_max=2s)")

    # Report SFHo & sM_m0.55 at t_Ch3=0.45s and post-revival t_multiD<=0.55s (t_fail<=0.3575s)
    alt_t045_bounds = {
        "t_Ch3_s": 0.45,
        "SFHo_xi_Ch3": round(find_xi_crit("SFHo", 0.45), 4),
        "LS180_xi_Ch3": round(find_xi_crit("LS180", 0.45), 4),
        "DD2_xi_Ch3": round(find_xi_crit("DD2", 0.45), 4),
        "sM_m0.55_xi_Ch3": round(find_xi_crit("sM_m0.55", 0.45), 4),
        "sM_m0.95_xi_Ch3": round(find_xi_crit("sM_m0.95", 0.45), 4),
        "EA26_exact_channel": ch_ea_t045,
        "B25_exact_channel": ch_b25_t045,
        "SRO_095_pred_channel": ch_s95_t045,
    }
    t_fail_postrev = T_REV_BASE + dt_abort_postrev  # 0.3575 s
    alt_postrev_bounds = {
        "criterion": "t_multiD = t_rev + (t_fail - t_rev)/eta_acc <= 0.55 s",
        "equivalent_t_fail_s": round(t_fail_postrev, 4),
        "LS180_xi_Ch3": round(find_xi_crit("LS180", t_fail_postrev), 4),
        "LS220_xi_Ch3": round(find_xi_crit("LS220", t_fail_postrev), 4),
        "SFHo_xi_Ch3": round(find_xi_crit("SFHo", t_fail_postrev), 4),
        "SRO_xi_Ch3": round(find_xi_crit("SRO", t_fail_postrev), 4),
        "DD2_xi_Ch3": round(find_xi_crit("DD2", t_fail_postrev), 4),
        "sM_m0.95_xi_Ch3": round(find_xi_crit("sM_m0.95", t_fail_postrev), 4),
        "sM_m0.75_xi_Ch3": round(find_xi_crit("sM_m0.75", t_fail_postrev), 4),
        "sM_m0.55_xi_Ch3": round(find_xi_crit("sM_m0.55", t_fail_postrev), 4),
        "B25_m100_t_multiD_s": round(t_multi_m100, 3),
        "SRO_095_t_multiD_s": round(t_multi_s95, 3),
        "EA26_exact_channel": ch_ea_postrev,
        "B25_exact_channel": ch_b25_postrev,
        "SRO_095_pred_channel": ch_s95_postrev,
        "caveat": "Clears EA26 33/56/60 (19/22) and keeps B25 m100 as Ch 3 (0.526 s), but STILL misclassifies SRO 0.95 (0.535 s <= 0.55 s) as Ch 3 and pushes SRO (1.006), DD2 (1.013), sM_m0.75 (1.014), and sM_m0.55 (1.261) far past the u75WHW02 calibration ceiling (xi_2.5=0.879).",
    }
    print(f"  [t_Ch3=0.45s bounds]: SFHo={alt_t045_bounds['SFHo_xi_Ch3']:.3f}, LS180={alt_t045_bounds['LS180_xi_Ch3']:.3f}, DD2={alt_t045_bounds['DD2_xi_Ch3']:.3f}, sM_0.55={alt_t045_bounds['sM_m0.55_xi_Ch3']:.3f} (extrap!)")
    print(f"  [post-revival t_multiD<=0.55s bounds]: SFHo={alt_postrev_bounds['SFHo_xi_Ch3']:.3f}, SRO={alt_postrev_bounds['SRO_xi_Ch3']:.3f}, DD2={alt_postrev_bounds['DD2_xi_Ch3']:.3f}, sM_0.55={alt_postrev_bounds['sM_m0.55_xi_Ch3']:.3f} (heavy extrap!)")

    # Root-finder grid convergence check
    grid_conv = []
    for ns in (120, 240, 480, 960):
        sc_g, mc_g = solve_crossing(lib["SFHo"]["poly"], s_of_M_xi, 0.544, n_scan=ns)
        grid_conv.append({"n_scan": ns, "s_cross": round(sc_g, 7), "M_cross": round(mc_g, 7)})
    print("\nGrid convergence (SFHo, xi=0.544):", grid_conv)

    # s_M vs s_P dominance across regimes (with explicit caveat for low-s reversal)
    def find_xi_crit_pf(eos_key: str, t_target_fail: float, poly_field: str):
        def g(xi):
            return t_bh_fail(xi, eos_key, poly_field=poly_field)[0] - t_target_fail
        if g(0.08) <= 0: return 0.08
        if g(1.80) >= 0: return 1.80
        return float(brentq(g, 0.08, 1.80, xtol=1e-5))

    sm_ch3 = sweeps["sM_span_m0.55_minus_m0.95"]["baseline"]["dxi_Ch3"]
    sp_ch3 = sweeps["sP_span_P150_minus_P100"]["baseline"]["dxi_Ch3"]
    sm_ch1 = sweeps["sM_span_m0.55_minus_m0.95"]["baseline"]["dxi_Ch1"]
    sp_ch1 = sweeps["sP_span_P150_minus_P100"]["baseline"]["dxi_Ch1"]
    sm_s26 = find_xi_crit("sM_m0.55", 4.0, xi_lo=0.10) - find_xi_crit("sM_m0.95", 4.0, xi_lo=0.10)
    sp_s26 = find_xi_crit("sP_P150.0", 4.0, xi_lo=0.10) - find_xi_crit("sP_P100.0", 4.0, xi_lo=0.10)
    sm_ch3_env = find_xi_crit_pf("sM_m0.55", 0.55, "poly_env_hi") - find_xi_crit_pf("sM_m0.95", 0.55, "poly_env_lo")
    sp_ch3_env = find_xi_crit_pf("sP_P150.0", 0.55, "poly_env_hi") - find_xi_crit_pf("sP_P100.0", 0.55, "poly_env_lo")
    sm_ch1_env = find_xi_crit_pf("sM_m0.55", 1.381, "poly_env_hi") - find_xi_crit_pf("sM_m0.95", 1.381, "poly_env_lo")
    sp_ch1_env = find_xi_crit_pf("sP_P150.0", 1.381, "poly_env_hi") - find_xi_crit_pf("sP_P100.0", 1.381, "poly_env_lo")
    sm_s26_env = find_xi_crit_pf("sM_m0.55", 4.0, "poly_env_hi") - find_xi_crit_pf("sM_m0.95", 4.0, "poly_env_lo")
    sp_s26_env = find_xi_crit_pf("sP_P150.0", 4.0, "poly_env_hi") - find_xi_crit_pf("sP_P100.0", 4.0, "poly_env_lo")
    dm0_sm = float(np.polyval(lib["sM_m0.55"]["poly"], 0.0) - np.polyval(lib["sM_m0.95"]["poly"], 0.0))
    dm0_sp = float(np.polyval(lib["sP_P150.0"]["poly"], 0.0) - np.polyval(lib["sP_P100.0"]["poly"], 0.0))
    dm0_sp_env = float(np.polyval(lib["sP_P150.0"]["poly_env_hi"], 0.0) - np.polyval(lib["sP_P100.0"]["poly_env_lo"], 0.0))
    print(f"\n=== [7] s_M (m*) vs s_P (P_SNM) Regime Separation (with low-s failure noted) ===")
    print(f"  Ch 3 (early, s~4.4):   dxi(s_M)={sm_ch3:+.3f} vs dxi(s_P)={sp_ch3:+.3f} ({abs(sm_ch3)/max(abs(sp_ch3),1e-6):.1f}x) | env: {sm_ch3_env:+.3f} vs {sp_ch3_env:+.3f}")
    print(f"  Ch 1 (mid,   s~3.65):  dxi(s_M)={sm_ch1:+.3f} vs dxi(s_P)={sp_ch1:+.3f} ({abs(sm_ch1)/max(abs(sp_ch1),1e-6):.1f}x) | env: {sm_ch1_env:+.3f} vs {sp_ch1_env:+.3f}")
    print(f"  Late (4.0s,  s~2.6):   dxi(s_M)={sm_s26:+.3f} vs dxi(s_P)={sp_s26:+.3f} [CAUTION: single-track model reverses s50WH07 s_M vs s_P!]")
    print(f"  Ch 2 (cold,  s->0):    dM0(s_M)={dm0_sm:+.3f} vs dM0(s_P)={dm0_sp:+.3f} Msun (env s_P={dm0_sp_env:+.3f})")

    # (b2) 2D BHSN post-revival cooling entropy audit (EA26 Fig. 6 exact 18/18 s_BH vs 1D s_cross)
    # and out-of-sample 11-literature-EOS crossing-mass audit (2001.10434 Fig. 13 bottom, s40WH07)
    ea_s2d, ea_s1d, ea_ds, ea_t_s, ea_enu = [], [], [], [], []
    for r in ea_eval:
        if r.get("s_BH_obs_fig6") is not None:
            ea_s2d.append(r["s_BH_obs_fig6"])
            ea_s1d.append(r["s_cross"])
            ea_ds.append(r["s_BH_obs_fig6"] - r["s_cross"])
            ea_t_s.append(r["t_BH_obs_s"])
            ea_enu.append(r["M_bary_BH"] - float(np.polyval(lib["SFHo"]["poly"], r["s_BH_obs_fig6"])))
    dm_s22_sM = float(np.polyval(lib["sM_m0.55"]["poly"], 2.2) - np.polyval(lib["sM_m0.95"]["poly"], 2.2))
    dm_s22_sP = float(np.polyval(lib["sP_P150.0"]["poly"], 2.2) - np.polyval(lib["sP_P100.0"]["poly"], 2.2))
    dm_s22_sM_env = float(np.polyval(lib["sM_m0.55"]["poly_env_hi"], 2.2) - np.polyval(lib["sM_m0.95"]["poly_env_lo"], 2.2))
    dm_s22_sP_env = float(np.polyval(lib["sP_P150.0"]["poly_env_hi"], 2.2) - np.polyval(lib["sP_P100.0"]["poly_env_lo"], 2.2))
    ea26_cooling_audit = {
        "n_BHSN": len(ea_s2d),
        "s_1D_track_range": [round(min(ea_s1d), 3), round(max(ea_s1d), 3)],
        "s_2D_fig6_range": [round(min(ea_s2d), 3), round(max(ea_s2d), 3)],
        "ds_2D_minus_1D_median": round(float(np.median(ea_ds)), 3),
        "ds_2D_minus_1D_mean": round(float(np.mean(ea_ds)), 3),
        "ds_2D_minus_1D_range": [round(min(ea_ds), 3), round(max(ea_ds), 3)],
        "pearson_r_tBH_ds": round(float(np.corrcoef(ea_t_s, ea_ds)[0, 1]), 4),
        "implied_E_nu_c2_Msun": {
            "median": round(float(np.median(ea_enu)), 3),
            "range": [round(min(ea_enu), 3), round(max(ea_enu), 3)],
            "pearson_r_tBH": round(float(np.corrcoef(ea_t_s, ea_enu)[0, 1]), 4),
            "pearson_r_s2D": round(float(np.corrcoef(ea_s2d, ea_enu)[0, 1]), 4),
        },
        "M_max_span_at_s2.2_actual_Ch1_edge": {
            "dM_sM_Msun": round(dm_s22_sM, 3),
            "dM_sP_Msun": round(dm_s22_sP, 3),
            "ratio_sM_over_sP": round(dm_s22_sM / dm_s22_sP, 2),
            "env_dM_sM_Msun": round(dm_s22_sM_env, 3),
            "env_dM_sP_Msun": round(dm_s22_sP_env, 3),
            "env_ratio_sM_over_sP": round(dm_s22_sM_env / dm_s22_sP_env, 2),
        },
        "note": (
            "All 18 EA26 2D BHSNe collapse colder than 1D failed-SN tracks (s_2D=2.17-4.09 vs s_1D=3.99-4.44; "
            "median ds=-0.901, r(t_BH, ds)=-0.946). Slow BHSNe near the Ch 1/NS edge (20 & 27 Msun, t_BH=4.1-4.7 s) "
            "cool to s_2D=2.17-2.24, where cold pressure s_P exceeds effective mass s_M in M_max(s) "
            "(+0.153 vs +0.111 Msun, env +0.216 vs +0.115), further weakening the 1D-track claim of 6x s_M dominance at Ch 1/NS."
        ),
    }

    s40_11_rows = []
    for ek, d in sorted(vec_data["fig13_bottom_s40WH07_11_lit_EOS"].items()):
        s_hi_e = min(float(lib[ek]["s_range"][1]), 4.95)
        sc_p, mc_p = solve_crossing(lib[ek]["poly"], s_of_M_xi, 0.544, s_hi=s_hi_e)
        m_max_s = eval_eos_poly(lib[ek]["poly"], d["s_sim"], s_hi=s_hi_e)
        s40_11_rows.append({
            "eos": ek,
            "unseen_in_beta_cal": ek not in ("LS180", "SFHo", "SRO", "DD2"),
            "s_sim": d["s_sim"], "s_pred": round(sc_p, 3),
            "M_sim": d["M_sim"], "M_pred": round(mc_p, 3),
            "dM_sim_minus_pred": round(d["M_sim"] - mc_p, 4),
            "M_sim_over_Mmax_at_ssim": round(d["M_sim"] / m_max_s, 4),
            "below_099_Mmax_in_fig13": d["below_099_Mmax"],
        })
    all11_dm = [abs(r["dM_sim_minus_pred"]) for r in s40_11_rows]
    unseen7_dm = [abs(r["dM_sim_minus_pred"]) for r in s40_11_rows if r["unseen_in_beta_cal"]]
    s40_11_audit = {
        "n_completed_EOS": len(s40_11_rows),
        "n_unseen_EOS": len(unseen7_dm),
        "excluded": "LS375 (run not finished in 2001.10434 Fig. 13 bottom)",
        "all11_med_abs_dM_Msun": round(float(np.median(all11_dm)), 4),
        "all11_max_abs_dM_Msun": round(float(np.max(all11_dm)), 4),
        "unseen7_med_abs_dM_Msun": round(float(np.median(unseen7_dm)), 4),
        "unseen7_max_abs_dM_Msun": round(float(np.max(unseen7_dm)), 4),
        "worst_outlier": "FSU_Gold (dM=-0.123 Msun, M_sim/M_max=0.914 due to steep dM_max/ds)",
        "rows": s40_11_rows,
    }
    print(f"  [EA26 Fig. 6 2D cooling audit]: s_2D={ea26_cooling_audit['s_2D_fig6_range']} vs s_1D={ea26_cooling_audit['s_1D_track_range']} (med ds={ea26_cooling_audit['ds_2D_minus_1D_median']:+.3f}, r={ea26_cooling_audit['pearson_r_tBH_ds']:+.4f}); at s=2.2: dM(s_M)={dm_s22_sM:+.3f} < dM(s_P)={dm_s22_sP:+.3f}")
    print(f"  [s40WH07 Fig. 13 bottom 11-EOS crossing audit]: all11 med|dM|={s40_11_audit['all11_med_abs_dM_Msun']:.3f}, 7 unseen med|dM|={s40_11_audit['unseen7_med_abs_dM_Msun']:.3f}, max={s40_11_audit['unseen7_max_abs_dM_Msun']:.3f} (FSU_Gold)")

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
            "lopo_beta_cv": lopo_beta,
            "beta_bootstrap_95ci": beta_boot_ci95,
            "rows": cal_rows,
            "spread_ordering_check": spread_check,
            "vector_svg_exact_audit": vec_audit,
        },
        "out_of_sample_tests": {
            "SRO_095_m0.95": sro95_test,
            "EA25_60Msun_3EOS": ea25_summary,
            "EA26_2D_cooling_entropy_audit": ea26_cooling_audit,
            "s40WH07_11_lit_EOS_crossing_audit": s40_11_audit,
            "EA26_23": ea_eval,
            "EA26_fig5_tbh_s": ea_tbh_pts,
            "Burrows25_21": bv_eval,
            "eta_acc_implied": {
                "EA26_18_median": round(eta_ea_med, 4),
                "EA26_18_mean": round(eta_ea_mean, 4),
                "EA26_18_IQR": eta_ea_iqr,
                "EA26_18_range": [round(float(np.min(ea_etas_a)), 4), round(float(np.max(ea_etas_a)), 4)],
                "EA26_18_max_min_ratio": round(float(np.max(ea_etas_a) / np.min(ea_etas_a)), 2),
                "EA26_18_pearson_r_xi_eta": round(eta_ea_r_xi, 4),
                "EA26_18_tBHSN_rel_err_base_eta023": {
                    "median": round(float(np.median(ea_rel_base)), 4),
                    "max": round(float(np.max(ea_rel_base)), 4),
                },
                "EA26_18_tBHSN_rel_err_med_eta": {
                    "median": round(float(np.median(ea_rel_med_eta)), 4),
                    "max": round(float(np.max(ea_rel_med_eta)), 4),
                },
                "EA26_18_tBHSN_rel_err_LOSO_B25": {
                    "median": round(float(np.median(ea_rel_loso_b25)), 4),
                    "max": round(float(np.max(ea_rel_loso_b25)), 4),
                },
                "B25_2_tBHSN_rel_err_LOSO_EA26": {
                    "m40": round(float(b25_rel_loso_ea_m40), 4),
                    "m19.56": round(float(b25_rel_loso_ea_m19), 4),
                },
                "B25_m40": round(eta_b40, 3),
                "B25_m19.56": round(eta_b19, 3),
                "B25_m100_fail_pred_s": round(tf_100, 3),
                "B25_m100_obs_s": 0.442,
            },
            "channel_label_validation": {
                "baseline_EA26_tmax5": ch_ea_base5,
                "baseline_EA26_tmax2": ch_ea_base2,
                "baseline_B25_tmax5": ch_b25_base5,
                "LOSO_B25_to_EA26_tmax5": {"eta": round(eta_from_b25, 3), **ch_ea_loso5},
                "LOSO_B25_to_EA26_tmax2": {"eta": round(eta_from_b25, 3), **ch_ea_loso2},
                "LOSO_EA26_to_B25_tmax5": {"eta": round(eta_from_ea_med18, 4), **ch_b25_loso5},
                "alt_tCh3_0.45s_check": alt_t045_bounds,
                "alt_postrevival_tmultiD_0.55s_check": alt_postrev_bounds,
                "alt_LOSO_linear_eta_of_xi_check": loso_lin_eta_check,
            },
            "failed_sn_limit_max_rel_err": float(max(lim_errs)),
        },
        "mco_xi_fit_solarZ": {
            "slope": round(float(mco_c[0]), 3),
            "intercept": round(float(mco_c[1]), 3),
            "R2": round(mco_r2, 4),
            "rms_Msun": round(mco_rms, 3),
            "n": int(len(mc_x)),
        },
        "eos_boundary_shifts": shift_rows,
        "sensitivity_sweeps": sweeps,
        "orthogonality_sM_vs_sP": {
            "Ch3_dxi_sM": sm_ch3, "Ch3_dxi_sP": sp_ch3,
            "Ch3_env_sM": round(sm_ch3_env, 4), "Ch3_env_sP": round(sp_ch3_env, 4),
            "Ch1_dxi_sM": sm_ch1, "Ch1_dxi_sP": sp_ch1,
            "Ch1_env_sM": round(sm_ch1_env, 4), "Ch1_env_sP": round(sp_ch1_env, 4),
            "Late4s_s26_dxi_sM": round(sm_s26, 4), "Late4s_s26_dxi_sP": round(sp_s26, 4),
            "Late4s_s26_env_sM": round(sm_s26_env, 4), "Late4s_s26_env_sP": round(sp_s26_env, 4),
            "Late4s_caveat": "Single-track model reverses s_M vs s_P time spread at s50WH07 (xi=0.221); low-s boundary shift overestimates s_M relative to s_P.",
            "Ch2_dM0_sM": round(dm0_sm, 3), "Ch2_dM0_sP": round(dm0_sp, 3), "Ch2_dM0_sP_env": round(dm0_sp_env, 3),
        },
        "grid_convergence": grid_conv,
        "baseline_params": {
            "t_rev_s": T_REV_BASE,
            "t_Ch3_s": T_CH3_BASE,
            "eta_acc": ETA_BASE,
            "t_max_s": T_MAX_BASE,
            "t_Ch1_s": round(T_CH1_BASE, 4),
        },
    }
    with open(os.path.join(OUT_DIR, "channel_model_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved channel_model_results.json")


if __name__ == "__main__":
    main()
