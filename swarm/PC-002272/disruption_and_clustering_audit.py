#!/usr/bin/env python3
"""
Isolation of accretion-enhanced late-time cluster disruption S2(t, f_z)
(grown f_z vs frozen initial f_i vs no S2) and initial spatial-correlation
kernel sensitivity (dizon_fit vs biv_gauss at xi0=1) for PC-002272.

Outputs:
  results/disruption_and_clustering_audit.json
"""
from __future__ import annotations
import json, math, time, sys
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import pbh_coupled_solver as S

OUT = BASE / "results"


def expected_detections_custom_s2_corr(evo: dict, vt_pack, s2_mode: str = "evolved",
                                       xi0: float = 0.0, corr_mode: str = "dizon_fit",
                                       torque_on: bool = True):
    """Evaluate expected detections with configurable S2(t, f) disruption mode
    ('evolved', 'initial_fi', 'none') and spatial correlation kernel ('dizon_fit', 'biv_gauss')."""
    lm_tab, z_vt, dz_vt, vt_z, _, (lm0, inv_dlm, n_tab) = vt_pack
    z_grid = evo["z_grid"]; w_N = evo["w_N"]; m_i = evo["m_i"]; f_i = evo["f_i"]
    cohorts_dF = evo["cohorts_dF"]; cohorts_m = evo["cohorts_m"]; cohorts_z = evo["cohorts_z"]
    torque_exp = evo["torque_exp"] if torque_on else 0.0

    G_i = S.corr_G_matrix(m_i, m_i, xi0=xi0, mode=corr_mode)
    pair_w = w_N[:, None] * w_N[None, :]
    m1_i = m_i[:, None]; m2_i = m_i[None, :]
    M_i = m1_i + m2_i
    eta_i = (m1_i * m2_i) / (M_i * M_i)
    m_mean_i = float(evo["m_mean_i"]); m2_mean_i = float(evo["m2_mean_i"])
    psi_w_i = pair_w * (m1_i * m2_i) / (m_mean_i**2)
    s1_i = S.S1_matrix(M_i, m_mean_i, m2_mean_i, f_i, G_i)
    base_e2_w = 1.6e6 * (f_i**(53.0 / 37.0)) * (M_i**(-32.0 / 37.0)) * (eta_i**(-34.0 / 37.0)) * s1_i * psi_w_i
    exp_M3 = 179.0 / 259.0 - 2122.0 / 333.0
    Fbar_i = S.compute_Fbar_matrix(m_i, m_mean_i, evo["sigma"], evo["M_cN"])
    K3_pref = 7.9e4 * 4.0 * (9.0 / 19.0)
    base_e3_w = (
        K3_pref * (f_i**(144.0 / 259.0 + 47.0 / 37.0)) * (m_mean_i**(-27.0 / 37.0))
        * ((M_i / (2.0 * m_mean_i))**exp_M3) * ((4.0 * eta_i)**(-10.0 / 7.0)) * Fbar_i * psi_w_i
    )
    t_vt = S.t_cosmic(z_vt)
    idx_vt = np.array([int(np.argmin(np.abs(z_grid - zv))) for zv in z_vt])
    N_e2 = N_e3 = 0.0
    for iz, zv in enumerate(z_vt):
        tv = float(t_vt[iz]); idx = int(idx_vt[iz])
        f_z_global = min(float(evo["f_pbh"][idx]), 1.0)
        m_field_zv = evo["m_field_hist"][idx]
        if s2_mode == "none":
            s2_z = 1.0
        elif s2_mode == "initial_fi":
            s2_z = S.S2_of_tf(tv, min(f_i, 1.0))
        else:
            s2_z = S.S2_of_tf(tv, f_z_global)
        groups = []
        dF_field_zv = 0.0
        for ic in range(len(cohorts_z)):
            dF = float(cohorts_dF[ic])
            if dF <= 1e-10:
                continue
            if cohorts_z[ic] >= zv:
                groups.append((True, dF, cohorts_m[ic]))
            else:
                dF_field_zv += dF
        if dF_field_zv > 1e-10:
            groups.append((False, dF_field_zv, m_field_zv))
        merged = []
        for is_col, dF, mv in groups:
            if merged and merged[-1][0] == is_col and np.allclose(mv, merged[-1][2], rtol=1e-4, atol=1e-8):
                merged[-1] = (is_col, merged[-1][1] + dF, merged[-1][2])
            else:
                merged.append((is_col, dF, mv))
        t2 = (tv / S.T_UNIV_0)**(-34.0 / 37.0)
        t3 = (tv / S.T_UNIV_0)**(-6.0 / 7.0)
        dzi = float(dz_vt[iz])
        for _, dF, m_eff in merged:
            if torque_on:
                r_vec = m_eff / m_i
                r_eff = np.minimum(np.sqrt(r_vec[:, None] * r_vec[None, :]), 100.0)
                h2 = r_eff ** (3.0 / 37.0 * torque_exp)
                h3 = r_eff ** (torque_exp / 7.0)
            else:
                h2 = h3 = 1.0
            vt_mat = S._bilinear_vt_sym(vt_z[iz], np.log10(m_eff), lm0, inv_dlm, n_tab)
            N_e2 += float(np.sum(base_e2_w * (t2 * s2_z * dF) * h2 * vt_mat)) * dzi
            N_e3 += float(np.sum(base_e3_w * (t3 * dF) * h3 * vt_mat)) * dzi
    return {"N_exp_tot": N_e2 + N_e3, "N_exp_e2": N_e2, "N_exp_e3": N_e3}


def bisect_custom(mc, sg, vt_pack, ad_cache, accretion, edd_cap, n_z,
                  s2_mode="evolved", xi0=0.0, corr_mode="dizon_fit"):
    lo, hi = -6.0, 0.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        ev = S.evolve_population(
            mc, sg, 10.0**mid, model_mode="C", accretion=accretion, edd_cap=edd_cap,
            cs_in_kms=(23.0 if accretion == "PR" else None),
            torque_mode="jeans", include_poisson=True, poisson_mode="evol",
            n_m=31, n_z=n_z, n_v=24, n_Mh=80, ad_cache=ad_cache,
        )
        rt = expected_detections_custom_s2_corr(ev, vt_pack, s2_mode=s2_mode, xi0=xi0, corr_mode=corr_mode, torque_on=True)
        if rt["N_exp_tot"] > 3.0:
            hi = mid
        else:
            lo = mid
    fb = 10.0**(0.5 * (lo + hi))
    ev = S.evolve_population(
        mc, sg, fb, model_mode="C", accretion=accretion, edd_cap=edd_cap,
        cs_in_kms=(23.0 if accretion == "PR" else None),
        torque_mode="jeans", include_poisson=True, poisson_mode="evol",
        n_m=31, n_z=n_z, n_v=24, n_Mh=80, ad_cache=ad_cache,
    )
    rt = expected_detections_custom_s2_corr(ev, vt_pack, s2_mode=s2_mode, xi0=xi0, corr_mode=corr_mode, torque_on=True)
    return fb, ev, rt


def main():
    t0 = time.time()
    print("=== PC-002272 S2 Disruption Feedback & Clustering Kernel Audit ===")
    ad_cache = S.build_ad_variance_interp()
    sel = S.build_lvk_selection(S.PSD_DIR)
    cal = json.loads((OUT / "selection_calibration.json").read_text())["c_cal"]
    vt_pack = S.build_vt_interp(sel, cal_factor=cal, snr_thr=8.0)

    # 1. Isolate S2(t, f_z) cluster-disruption feedback
    print("\n[1] Isolating S2(t, f_z) cluster-disruption feedback (evolved f_z vs frozen f_i vs S2=1):")
    s2_rows = []
    for acc_lbl, edd_v, nz_u in [("BHL_edd01", 0.1, 160), ("BHL_edd1", 1.0, 220)]:
        for mc, sg in [(1.0, 0.0), (10.0, 0.6), (30.0, 0.6), (100.0, 0.0)]:
            f_ev, ev_ev, rt_ev = bisect_custom(mc, sg, vt_pack, ad_cache, "BHL", edd_v, nz_u, s2_mode="evolved")
            f_fi, _, rt_fi = bisect_custom(mc, sg, vt_pack, ad_cache, "BHL", edd_v, nz_u, s2_mode="initial_fi")
            f_no, _, _ = bisect_custom(mc, sg, vt_pack, ad_cache, "BHL", edd_v, nz_u, s2_mode="none")
            s2_z0_ev = S.S2_of_tf(S.T_UNIV_0, min(ev_ev["f_z0"], 1.0))
            s2_z0_fi = S.S2_of_tf(S.T_UNIV_0, min(f_ev, 1.0))
            row = {
                "acc_mode": acc_lbl, "M_cN": mc, "sigma": sg,
                "fC_S2_evolved": f_ev, "fC_S2_initial_fi": f_fi, "fC_S2_none": f_no,
                "ratio_evolved_over_initfi": f_ev / f_fi,
                "ratio_evolved_over_none": f_ev / f_no,
                "S2_z0_at_f_z0": s2_z0_ev, "S2_z0_at_fi": s2_z0_fi,
                "e3_share_evolved": rt_ev["N_exp_e3"] / max(rt_ev["N_exp_tot"], 1e-30),
                "e3_share_initfi": rt_fi["N_exp_e3"] / max(rt_fi["N_exp_tot"], 1e-30),
            }
            s2_rows.append(row)
            print(
                f"  {acc_lbl:9s} ({mc:5.1f},{sg:.1f}): S2_evol={f_ev:.2e} (S2(0)={s2_z0_ev:.3f}) | "
                f"S2_fi={f_fi:.2e} (S2(0)={s2_z0_fi:.3f}) | S2=1:{f_no:.2e} | "
                f"evol/fi={f_ev/f_fi:.3f}x, e3:{row['e3_share_evolved']*100:.1f}%->{row['e3_share_initfi']*100:.1f}%"
            )

    # 2. Initial spatial correlation kernel sensitivity: dizon_fit vs biv_gauss at xi0=1
    print("\n[2] Initial Spatial Correlation Kernel Audit (xi0=0 vs dizon_fit vs biv_gauss at xi0=1):")
    corr_rows = []
    for acc_lbl, acc_m, edd_v, nz_u in [("PR_23", "PR", 1.0, 55), ("BHL_edd01", "BHL", 0.1, 160)]:
        for mc, sg in [(1.0, 0.6), (1.0, 1.5), (10.0, 0.6), (30.0, 0.6)]:
            f0, _, _ = bisect_custom(mc, sg, vt_pack, ad_cache, acc_m, edd_v, nz_u, xi0=0.0, corr_mode="dizon_fit")
            fd, _, _ = bisect_custom(mc, sg, vt_pack, ad_cache, acc_m, edd_v, nz_u, xi0=1.0, corr_mode="dizon_fit")
            fb, _, _ = bisect_custom(mc, sg, vt_pack, ad_cache, acc_m, edd_v, nz_u, xi0=1.0, corr_mode="biv_gauss")
            row = {
                "acc_mode": acc_lbl, "M_cN": mc, "sigma": sg,
                "fC_xi0": f0, "fC_dizon_xi1": fd, "fC_bivgauss_xi1": fb,
                "shift_dizon_pct": (fd - f0) / f0 * 100.0,
                "shift_bivgauss_pct": (fb - f0) / f0 * 100.0,
            }
            corr_rows.append(row)
            print(
                f"  {acc_lbl:9s} ({mc:4.1f},{sg:.1f}): xi0={f0:.3e} | "
                f"dizon_xi1={fd:.3e} ({row['shift_dizon_pct']:+.2f}%) | "
                f"bivgauss_xi1={fb:.3e} ({row['shift_bivgauss_pct']:+.2f}%)"
            )

    (OUT / "disruption_and_clustering_audit.json").write_text(json.dumps({
        "s2_disruption_isolation": s2_rows,
        "clustering_kernel_comparison": corr_rows,
    }, indent=2))
    print(f"\nDONE in {time.time() - t0:.1f} s! Saved disruption_and_clustering_audit.json")


if __name__ == "__main__":
    main()
