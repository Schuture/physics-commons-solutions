#!/usr/bin/env python3
"""
Catalog-aware 6-bin GWTC-4.0 mass-binned 95% CL bounds and ROM08 vs SPIK20
IGM thermal-profile sensitivity check for PC-002272.

Outputs:
  results/catalog_and_igm_audit.json
"""
from __future__ import annotations
import json, math, time, sys
from pathlib import Path
import numpy as np
from scipy.stats import chi2

BASE = Path(__file__).resolve().parent
sys.path.insert(0, str(BASE))
import pbh_coupled_solver as S

OUT = BASE / "results"
DATA = BASE / "data"


def binned_expected_detections(evo: dict, vt_pack, bin_edges: list[tuple[float, float, str]],
                               torque_on: bool = True) -> dict:
    """Compute expected O1-O4a detections N_exp inside each disjoint both-in-bin (m1, m2) mass bin."""
    lm_tab, z_vt, dz_vt, vt_z, _, (lm0, inv_dlm, n_tab) = vt_pack
    z_grid = evo["z_grid"]; w_N = evo["w_N"]; m_i = evo["m_i"]; f_i = evo["f_i"]
    cohorts_dF = evo["cohorts_dF"]; cohorts_m = evo["cohorts_m"]; cohorts_z = evo["cohorts_z"]
    torque_exp = evo["torque_exp"] if torque_on else 0.0

    G_i = np.ones((len(m_i), len(m_i)), dtype=float)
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

    N_bins = {bname: 0.0 for _, _, bname in bin_edges}
    N_tot = 0.0
    for iz, zv in enumerate(z_vt):
        tv = float(t_vt[iz]); idx = int(idx_vt[iz])
        f_z_global = min(float(evo["f_pbh"][idx]), 1.0)
        m_field_zv = evo["m_field_hist"][idx]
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
            n_mat = (base_e2_w * (t2 * s2_z * dF) * h2 + base_e3_w * (t3 * dF) * h3) * vt_mat * dzi
            N_tot += float(np.sum(n_mat))
            for lo_m, hi_m, bname in bin_edges:
                in_b = (m_eff >= lo_m) & (m_eff < hi_m)
                if np.any(in_b):
                    N_bins[bname] += float(np.sum(n_mat[np.ix_(in_b, in_b)]))
    return {"N_tot": N_tot, "N_bins": N_bins}


def solve_binned_gwtc4_bound(mc, sg, vt_pack, ad_cache, bin_edges, n95_map,
                             model_mode="C", accretion="BHL", edd_cap=0.1,
                             z_cut_sep=7.0, torque_on=True, include_poisson=True, n_z=160):
    """Find max f_i such that N_exp_b(f_i) <= N_95,b simultaneously across all 6 GWTC-4.0 mass bins
    (i.e. max_b [N_exp_b / N_95,b] = 1, conservative per-bin Poisson 95% CL without astrophysical modeling)."""
    def eval_ratio(f_val):
        ev = S.evolve_population(
            mc, sg, f_val, model_mode=model_mode, accretion=accretion, edd_cap=edd_cap,
            z_cut_sep=z_cut_sep, enforce_baryon_budget=True, torque_mode="jeans",
            include_poisson=include_poisson, poisson_mode="evol",
            n_m=31, n_z=n_z, n_v=24, n_Mh=80, ad_cache=ad_cache,
        )
        res = binned_expected_detections(ev, vt_pack, bin_edges, torque_on=torque_on)
        ratios = {b: res["N_bins"][b] / n95_map[b] for b in n95_map}
        dom_b = max(ratios, key=ratios.get)
        return ratios[dom_b], dom_b, ev, res

    r_hi, dom_hi, ev_hi, res_hi = eval_ratio(1.0)
    if r_hi <= 1.0:
        return 1.0, dom_hi, ev_hi, res_hi
    lo, hi = -6.0, 0.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        rm, _, _, _ = eval_ratio(10.0**mid)
        if rm > 1.0:
            hi = mid
        else:
            lo = mid
    fb = 10.0**(0.5 * (lo + hi))
    _, dom_b, ev_b, res_b = eval_ratio(fb)
    return fb, dom_b, ev_b, res_b


def main():
    t0 = time.time()
    print("=== PC-002272 Catalog-Aware GWTC-4.0 Binned Bounds & IGM Profile Audit ===")
    ad_cache = S.build_ad_variance_interp()
    sel = S.build_lvk_selection(S.PSD_DIR)
    cal = json.loads((OUT / "selection_calibration.json").read_text())["c_cal"]
    vt_pack = S.build_vt_interp(sel, cal_factor=cal, snr_thr=8.0)

    # 1. Compute GWTC-4.0 6-bin Garwood N_95 limits
    gwtc4 = json.loads((DATA / "gwtc4_86_summary.json").read_text())
    m1c = np.array([e["m1"] for e in gwtc4])
    m2c = np.array([e["m2"] for e in gwtc4])
    bin_edges = [
        (0.1, 1.0, "sub-solar"), (1.0, 3.0, "NS-mass"), (3.0, 5.0, "lower-gap"),
        (5.0, 50.0, "stellar"), (50.0, 120.0, "PISN-gap"), (120.0, 300.0, "IMBH"),
    ]
    n95_map = {}
    for lo_m, hi_m, bname in bin_edges:
        nb = int(np.sum((m1c >= lo_m) & (m1c < hi_m) & (m2c >= lo_m) & (m2c < hi_m)))
        n95_map[bname] = 0.5 * float(chi2.ppf(0.95, 2 * (nb + 1)))
    print("  GWTC-4.0 per-bin N_95(both):", {k: round(v, 2) for k, v in n95_map.items()})

    # Compare 6-bin GWTC-4.0 bounds for Model A (fixed), Bm7 (BHL_edd01), and C (BHL_edd01) along sigma=0.6!
    print("\n[1] 6-Bin GWTC-4.0 Mass-Binned 95% CL Bounds (sigma=0.6, xi0=0, baryon-viable BHL_edd01 vs Model A):")
    binned_rows = []
    for mc in [1.0, 3.0, 10.0, 30.0, 100.0]:
        fA_b, domA, _, _ = solve_binned_gwtc4_bound(
            mc, 0.6, vt_pack, ad_cache, bin_edges, n95_map,
            model_mode="A", accretion="none", edd_cap=None, torque_on=False, include_poisson=True, n_z=55,
        )
        fBm7_b, domBm7, evBm7, _ = solve_binned_gwtc4_bound(
            mc, 0.6, vt_pack, ad_cache, bin_edges, n95_map,
            model_mode="B", accretion="BHL", edd_cap=0.1, z_cut_sep=7.0, torque_on=True, include_poisson=False, n_z=160,
        )
        fC_b, domC, evC, _ = solve_binned_gwtc4_bound(
            mc, 0.6, vt_pack, ad_cache, bin_edges, n95_map,
            model_mode="C", accretion="BHL", edd_cap=0.1, torque_on=True, include_poisson=True, n_z=160,
        )
        row = {
            "M_cN": mc, "sigma": 0.6,
            "fA_binned": fA_b, "dom_bin_A": domA,
            "fBm7_binned": fBm7_b, "dom_bin_Bm7": domBm7,
            "fC_binned": fC_b, "dom_bin_C": domC,
            "C_over_A_binned": fC_b / fA_b,
            "C_over_Bm7_binned": fC_b / fBm7_b,
            "bar_frac_C_binned": evC["baryon_frac_used"],
            "bar_frac_Bm7_binned": evBm7["baryon_frac_used"],
        }
        binned_rows.append(row)
        print(
            f"  Mc={mc:5.1f}: A={fA_b:.2e}[{domA:9s}] | Bm7={fBm7_b:.2e}[{domBm7:8s}] | "
            f"C={fC_b:.2e}[{domC:8s}] | C/A={fC_b/fA_b:.3f} C/Bm7={fC_b/fBm7_b:.3f} barC={evC['baryon_frac_used']*100:.2f}%"
        )

    # 2. ROM08 vs SPIK20 IGM profile sensitivity on BHL_edd01 (viable) and BHL_edd1 (sens.)
    print("\n[2] IGM Profile Sensitivity (ROM08 vs SPIK20 [2607.06737 Eq. 34]):")
    igm_rows = []
    for acc_lbl, edd_v, nz_u in [("BHL_edd01", 0.1, 160), ("BHL_edd1", 1.0, 220)]:
        for mc, sg in [(1.0, 0.0), (10.0, 0.6), (30.0, 0.6), (100.0, 0.0)]:
            f_rom, d_rom = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=edd_v,
                profile="ROM08", xi0=0.0, torque_on=True, torque_mode="jeans",
                include_poisson=True, poisson_mode="evol", n_m=31, n_z=nz_u, n_v=24, n_Mh=80,
            )
            f_spk, d_spk = S.solve_fmax_bound(
                mc, sg, vt_pack, ad_cache, model_mode="C", accretion="BHL", edd_cap=edd_v,
                profile="SPIK20", xi0=0.0, torque_on=True, torque_mode="jeans",
                include_poisson=True, poisson_mode="evol", n_m=31, n_z=nz_u, n_v=24, n_Mh=80,
            )
            rel_pct = (f_spk - f_rom) / f_rom * 100.0
            row = {
                "acc_mode": acc_lbl, "M_cN": mc, "sigma": sg,
                "fC_ROM08": f_rom, "fC_SPIK20": f_spk,
                "rel_diff_pct": rel_pct,
                "bar_ROM08": d_rom["evo"]["baryon_frac_used"],
                "bar_SPIK20": d_spk["evo"]["baryon_frac_used"],
            }
            igm_rows.append(row)
            print(f"  {acc_lbl:9s} ({mc:5.1f},{sg:.1f}): ROM08={f_rom:.3e}, SPIK20={f_spk:.3e}, diff={rel_pct:+.2f}%, bar_SPIK={d_spk['evo']['baryon_frac_used']*100:.2f}%")

    (OUT / "catalog_and_igm_audit.json").write_text(json.dumps({
        "gwtc4_bin_N95": n95_map,
        "gwtc4_6bin_bounds_sig06": binned_rows,
        "igm_profile_ROM08_vs_SPIK20": igm_rows,
    }, indent=2))
    print(f"\nDONE in {time.time() - t0:.1f} s! Saved catalog_and_igm_audit.json")


if __name__ == "__main__":
    main()
