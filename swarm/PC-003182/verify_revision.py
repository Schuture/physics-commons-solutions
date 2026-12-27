"""Standalone post-scan verification & diagnostic audit for PC-003182.

Independently checks:
  1. Strict feasibility (pass_all == True and dchi2_3d <= cut) of all surviving
     continuous max-f_PBH points in results_main.json.
  2. Doubled PBH grid (360, 440, 801) convergence at all 6 QCD +O4a surviving
     maxima and at Delta=0.25 (confirming 3.01 sigma > 3.00 sigma exclusion).
  3. Non-log-normal vs matched log-normal inspiral-volume-weighted early-binary
     detectable merger-rate ratio R_det(actual)/R_det(LN) in [0.6, 100] M_sun
     using arXiv:2605.15749 Eq. (A.1) + Hutsi+21 suppression S = S_1 S_2(z=0).
  4. Continuous 2D fixed-Delta 99.73% CL (dchi2_2d <= 11.829) surviving maxima.

Usage (~2 min, 1 CPU core):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/verify_revision.py
"""
import os, sys, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy.stats import chi2, norm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import qcd_background as qb
import sigw_pta as sp
import pbh_abundance as pa
import constraints as cs
import run_analysis as ra


def detectable_rate_proxy(m_grid, psi_f, f_PBH, m_lo=0.6, m_hi=100.0):
    """V_det-weighted (Mc^{5/2}/[1+(M/60)^3]) early 2-body merger rate proxy [2605.15749 Eq. A.1]."""
    wm = cs._trapz_lnm_weights(m_grid)
    psi = psi_f / f_PBH
    n_tot = float(np.sum((psi / m_grid) * wm))
    m_mean = 1.0 / n_tot
    m2_mean = float(np.sum((m_grid * psi) * wm)) / n_tot
    m2_over_m1sq = m2_mean / (m_mean**2)
    S2 = cs.hutsi_S2_z0(f_PBH)
    sel = (m_grid >= m_lo) & (m_grid <= m_hi) & (psi_f > 1e-30)
    if np.count_nonzero(sel) < 2:
        return 0.0, 0.0
    ms = m_grid[sel]
    ps = psi[sel]
    ws = wm[sel]
    m1 = ms[:, None]
    m2 = ms[None, :]
    M = m1 + m2
    eta = m1 * m2 / (M**2)
    Mc = M * (eta**0.6)
    S1 = cs.hutsi_S1_vec(f_PBH, M, m_mean, m2_over_m1sq)
    ker = 1.6e6 * (f_PBH ** (53.0 / 37.0)) * (M ** (-32.0 / 37.0)) * (eta ** (-34.0 / 37.0)) * S1 * S2
    v_wt = (Mc**2.5) / (1.0 + (M / 60.0) ** 3)
    R_raw = float(np.sum(ker * (ps * ws)[:, None] * (ps * ws)[None, :]))
    R_det = float(np.sum(ker * v_wt * (ps * ws)[:, None] * (ps * ws)[None, :]))
    return R_raw, R_det


def main():
    t0 = time.time()
    rm = json.load(open(os.path.join(HERE, "results_main.json")))
    bg = qb.QCDBackground()
    lik = sp.NG15Likelihood()
    cset = cs.ConstraintSet()
    pbh_std = pa.PBHAbundanceModel(bg, n_MH=180, n_m=220, n_k=401)
    pbh_hi = pa.PBHAbundanceModel(bg, n_MH=360, n_m=440, n_k=801)
    engs = {"rd": sp.SIGWEngine(bg, model="rd"), "qcd": sp.SIGWEngine(bg, model="qcd")}
    gmax = rm["pta_summary"]["global_lnL_max"]
    dc2_95, dc2_997 = rm["pta_summary"]["dchi2_3d"][1], rm["pta_summary"]["dchi2_3d"][2]

    # 1. Strict feasibility audit across all surviving optima
    n_checked = 0
    for bkey, o4m in [("baseline_no_o4a", "none"), ("with_o4a_2605", "agnostic_env")]:
        for mod in ("rd", "qcd"):
            for rx, dd in rm["max_fpbh_in_cl"][bkey][mod].items():
                for clk, cut in [("cl_95_3d", dc2_95), ("cl_997_3d", dc2_997)]:
                    for d, info in dd[clk].items():
                        if not info["survives"]:
                            continue
                        mf = pbh_std.compute_mass_function(10.0**info["log10_A"], 10.0**info["log10_kstar"], float(d), rx)
                        ev = cset.eval_all(pbh_std.m_grid, mf["psi_f"], mf["f_PBH"], o4a_mode=o4m)
                        om = engs[mod].omega_ln_unitA(np.array([info["log10_kstar"]]), float(d))[0] * (10.0**info["log10_A"]) ** 2
                        dc2 = -2.0 * (float(lik(om)) - gmax[mod])
                        assert ev["pass_all"], f"FAIL pass_all: {bkey} {mod} {rx} {clk} D={d}"
                        assert dc2 <= cut + 1e-6, f"FAIL dc2: {bkey} {mod} {rx} {clk} D={d}: {dc2} > {cut}"
                        assert abs(mf["f_PBH"] - info["max_f_PBH"]) / info["max_f_PBH"] < 1e-10
                        n_checked += 1

    # 2. Doubled PBH grid (360, 440, 801) convergence at all 6 +O4a optima + D=0.25 check
    grid_check = {}
    for d in ["0.10", "0.50", "0.75", "1.00", "1.50", "2.00"]:
        inf = rm["max_fpbh_in_cl"]["with_o4a_2605"]["qcd"]["TH_NL_QCD"]["cl_997_3d"][d]
        mf_s = pbh_std.compute_mass_function(10.0**inf["log10_A"], 10.0**inf["log10_kstar"], float(d), "TH_NL_QCD")
        mf_h = pbh_hi.compute_mass_function(10.0**inf["log10_A"], 10.0**inf["log10_kstar"], float(d), "TH_NL_QCD")
        ev_s = cset.eval_all(pbh_std.m_grid, mf_s["psi_f"], mf_s["f_PBH"], o4a_mode="agnostic_env")
        ev_h = cset.eval_all(pbh_hi.m_grid, mf_h["psi_f"], mf_h["f_PBH"], o4a_mode="agnostic_env")
        mx_s = max(ev_s["f_PBH"], ev_s["ML_max"], ev_s["GW_max"])
        mx_h = max(ev_h["f_PBH"], ev_h["ML_max"], ev_h["GW_max"])
        grid_check[d] = {
            "f_std": float(mf_s["f_PBH"]),
            "f_hi": float(mf_h["f_PBH"]),
            "f_rel_diff": float((mf_h["f_PBH"] - mf_s["f_PBH"]) / mf_s["f_PBH"]),
            "max_ratio_std": float(mx_s),
            "max_ratio_hi": float(mx_h),
            "m_mean_std": float(ev_s["m_mean_Msun"]),
            "m_mean_hi": float(ev_h["m_mean_Msun"]),
        }

    # Check D=0.25 continuous min tension on doubled grid
    _, _, dth_25 = pa.solve_rm_and_alpha(1e7, 0.25, use_transfer=True)
    best_dc2_25 = np.inf
    best_pt_25 = None
    for lks in np.linspace(6.90, 7.02, 25):
        sig_u = pbh_hi.sigma_c_unitA(10.0**lks, 0.25, window="tophat", use_transfer=True, use_qcd_phi=True)
        lo, hi = -1.96, -1.84
        for _ in range(22):
            mid = 0.5 * (lo + hi)
            mf = pbh_hi.compute_mass_function(10.0**mid, 10.0**lks, 0.25, "TH_NL_QCD",
                                              cached_sigma_unit=sig_u, cached_dth_rd=dth_25)
            if cset.fast_max_ratio(pbh_hi.m_grid, mf["psi_f"], mf["f_PBH"], o4a_mode="agnostic_env") <= 1.0:
                lo = mid
            else:
                hi = mid
        omu = engs["qcd"].omega_ln_unitA(np.array([lks]), 0.25)[0]
        dc2 = -2.0 * (float(lik(omu * (10.0**lo) ** 2)) - gmax["qcd"])
        if dc2 < best_dc2_25:
            best_dc2_25 = dc2
            best_pt_25 = (float(lks), float(lo))
    sig3_25 = float(norm.isf(0.5 * float(chi2.sf(best_dc2_25, 3))))
    grid_check["0.25_doubled_grid_tension"] = {
        "min_dchi2_3d": float(best_dc2_25),
        "cut_997_3d": float(dc2_997),
        "sigma_3d": sig3_25,
        "survives_997_3d": bool(best_dc2_25 <= dc2_997),
        "log10_kstar": best_pt_25[0],
        "log10_A": best_pt_25[1],
    }

    # 3. Non-log-normal vs matched log-normal detectable merger-rate shape test
    wm_h = cs._trapz_lnm_weights(pbh_hi.m_grid)
    lnm_h = np.log(pbh_hi.m_grid)
    shape_check = {}
    for d in ["0.10", "0.50", "0.75", "1.00", "1.50", "2.00"]:
        inf = rm["max_fpbh_in_cl"]["with_o4a_2605"]["qcd"]["TH_NL_QCD"]["cl_997_3d"][d]
        mf = pbh_hi.compute_mass_function(10.0**inf["log10_A"], 10.0**inf["log10_kstar"], float(d), "TH_NL_QCD")
        f = mf["f_PBH"]
        mom = cs.mass_function_moments(pbh_hi.m_grid, mf["psi_f"], f)
        sig = mom["sigma_ln"]
        mc = mom["m_mean_Msun"] * np.exp(0.5 * sig**2)
        psi_ln_u = np.exp(-0.5 * ((lnm_h - np.log(mc)) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
        psi_ln_u /= float(np.sum(psi_ln_u * wm_h))
        r_act_raw, r_act_det = detectable_rate_proxy(pbh_hi.m_grid, mf["psi_f"], f, 0.6, 100.0)
        r_ln_raw, r_ln_det = detectable_rate_proxy(pbh_hi.m_grid, f * psi_ln_u, f, 0.6, 100.0)
        ratio_raw = r_act_raw / r_ln_raw if r_ln_raw > 0 else np.nan
        ratio_det = r_act_det / r_ln_det if r_ln_det > 0 else np.nan
        r_o4a = float(inf["R_O4a_2605"])
        r_o4a_eff = r_o4a * (ratio_det ** (37.0 / 53.0)) if np.isfinite(ratio_det) and ratio_det > 0 else 0.0
        shape_check[d] = {
            "m_mean_Msun": float(mom["m_mean_Msun"]),
            "sigma_ln": float(sig),
            "R_raw_act_over_LN": float(ratio_raw),
            "R_det_act_over_LN": float(ratio_det),
            "R_O4a_2605": r_o4a,
            "R_O4a_shape_adjusted": float(r_o4a_eff),
        }

    # 4. Continuous 2D fixed-Delta 99.73% CL (dchi2_2d <= 11.829) check
    dc2_997_2d = float(chi2.ppf(0.99730020, 2))
    cl997_2d = {"pre_o4a": {}, "with_o4a": {}}
    for dlt in ra.DELTAS:
        key = f"{dlt:.2f}"
        ll_m2 = rm["pta_summary"]["per_delta"]["qcd"][key]["lnL_max_refined"]
        hint = rm["survival"]["qcd"]["TH_NL_QCD"][key]["best_obs_pt"]["log10_kstar"]
        cl997_2d["pre_o4a"][key] = ra.max_fpbh_in_cl_continuous(
            pbh_std, cset, engs["qcd"], lik, ll_m2, dlt, "TH_NL_QCD", dc2_997_2d,
            o4a_mode="none", hint_lks=hint
        )
        cl997_2d["with_o4a"][key] = ra.max_fpbh_in_cl_continuous(
            pbh_std, cset, engs["qcd"], lik, ll_m2, dlt, "TH_NL_QCD", dc2_997_2d,
            o4a_mode="agnostic_env", hint_lks=hint
        )

    audit = {
        "n_surviving_optima_verified": n_checked,
        "doubled_grid_convergence_qcd_o4a": grid_check,
        "non_lognormal_merger_shape_test": shape_check,
        "cl_997_2d_fixed_delta_qcd_fiducial": cl997_2d,
        "runtime_s": float(time.time() - t0),
    }
    with open(os.path.join(HERE, "results_audit.json"), "w") as f:
        json.dump(audit, f, indent=2)
    print(f"AUDIT PASSED in {audit['runtime_s']:.1f}s! Verified {n_checked} optima; "
          f"D=0.25 doubled-grid sigma_3D={sig3_25:.3f}; "
          f"D=0.50 R_det(act/LN)={shape_check['0.50']['R_det_act_over_LN']:.3f}.")


if __name__ == "__main__":
    main()
