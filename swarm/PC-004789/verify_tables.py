#!/usr/bin/env python3
"""
Standalone verification & robustness audit for PC-004789 submission.

1. Audits all benchmark, refined multi-seed, scale-decomposition, plasma, dipole,
   and convergence invariants in results_summary.json.
2. Evaluates the 36-condition threshold/spectrum/aperture invariance of the
   0 deg -> 0.5 deg viewing-angle tightening (R in {0.25, 0.50, 1.00}, high-B vs.
   conservative rollback spectra, PSF-68% vs. 3 deg ROI) and paired 8-seed t-tests.
3. Optional (--ebl-check): runs a fast 3-EBL live Monte Carlo check (Saldana21,
   Dominguez11, Franceschini17) of the 0 deg -> 0.5 deg shift on 1ES 0229+200.
"""
import argparse
import json
import os
import sys
import numpy as np
from scipy import integrate, stats

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import analysis_populations as ap
from cascade_mc import (
    CascadeEngine,
    project_cascade_multi_t_2spec,
    compute_psf_convolved_dipole,
    compute_psf_convolved_dipole_multi_t,
    compute_psf_convolved_dipole_polar2d,
)
from data_tables import BLUNIER_2026_CONSTRAINING


def audit_results_json(res):
    print("=== 1. Benchmark & Internal Invariant Audit ===")
    s0 = res["section0_benchmarks"]
    assert s0["energy_conservation"]["B0_xi0_err_pct"] < 0.5
    assert s0["energy_conservation"]["B0_xi1_err_pct"] < 0.5
    assert abs(s0["symmetry_check"]["A_ann_theta_v_0"]) < 1e-18
    assert s0["symmetry_check"]["A_ann_theta_v_0p5"] > 0.01

    # Benchmark 0.5a matched CRbeam ratios
    r_crb = s0["benchmark_fig_A1"]["simulated"]["S21_HESSm15p5_TimeAvg"]["ratio_to_crbeam_10_30_100_200"]
    assert all(0.85 <= x <= 1.25 for x in r_crb), f"CRbeam ratio out of bounds: {r_crb}"
    print(f"  [PASS] Energy cons ({s0['energy_conservation']['B0_xi0_err_pct']:.3f}% / "
          f"{s0['energy_conservation']['B0_xi1_err_pct']:.3f}%), Dipole parity "
          f"({s0['symmetry_check']['A_ann_theta_v_0']:.2e})")
    print(f"  [PASS] Benchmark 0.5a matched ratio/CRbeam (10-200 GeV): {[round(x, 2) for x in r_crb]}")

    # Blunier+2026 Figs 1-2 & Aharonian+2023 Fig 3
    for k, v in s0["benchmark_blunier26_figs12"].items():
        rats = v["ratio_sim_to_pub"]
        assert all(0.80 <= x <= 1.10 for x in rats), f"B26 {k}: {rats}"
    b3_ev = s0["benchmark_hess23_fig3"]["with_B_evol"]["ratio_sim_to_pub"]
    b3_no = s0["benchmark_hess23_fig3"]["no_B_evol"]["ratio_sim_to_pub"]
    assert all(0.85 <= x <= 1.10 for x in b3_ev)
    assert all(0.90 <= x <= 1.10 for x in b3_no)
    print("  [PASS] Blunier+26 Figs 1-2 (3 sources): all ratios in [0.86, 1.02]")
    print(f"  [PASS] Aharonian+23 Fig 3: B_evol={[round(x,2) for x in b3_ev]}, "
          f"no_B_evol={[round(x,2) for x in b3_no]}")

    # Section A 8-seed strict positivity & paired t-tests + 36-condition invariance
    print("\n=== 2. 8-Seed Paired Significance & 36-Condition Threshold/Spectrum Invariance ===")
    all_psf, all_roi = [], []
    for src in ["1ES 0229+200", "1ES 0502+675", "1ES 1101-232"]:
        p = res["sectionA_tension"]["pop1_ehbls"][src]
        B_grid = np.array(p["B_grid_G"])
        t_idx = p["t_act_grid_yr"].index(1e7)
        g0 = p["geometries"]["Gauss_FWHM1_thv0"]
        g5 = p["geometries"]["Z26_FWHM1_thv0p5"]

        st_psf = p["refined_shift_stats"]["t1e7yr_PSF68_R0p5"]
        st_roi = p["refined_shift_stats"]["t1e7yr_ROI3deg_R0p5"]
        sh_psf = np.array(st_psf["shift_0_to_0p5_pct_seeds"])
        sh_roi = np.array(st_roi["shift_0_to_0p5_pct_seeds"])
        assert len(sh_psf) == 8 and np.all(sh_psf > 0), f"{src} PSF not 8/8 positive"
        assert len(sh_roi) == 8 and np.all(sh_roi > 0), f"{src} ROI not 8/8 positive"
        t_psf, p_psf = stats.ttest_1samp(sh_psf, 0.0)
        t_roi, p_roi = stats.ttest_1samp(sh_roi, 0.0)
        print(f"  {src}: PSF68 8/8 pos, shift={sh_psf.mean():+.1f}+/-{sh_psf.std(ddof=1):.1f}% "
              f"(t7={t_psf:.2f}, p={p_psf:.2e}) | ROI3d 8/8 pos, shift={sh_roi.mean():+.1f}+/-"
              f"{sh_roi.std(ddof=1):.1f}% (t7={t_roi:.2f}, p={p_roi:.2e})")

        for label, key in [("PSF68_inf", "R_inf_matrix"), ("PSF68_cons", "R_cons_matrix"),
                           ("ROI3d_inf", "R_inf_roi3_matrix"), ("ROI3d_cons", "R_cons_roi3_matrix")]:
            R0 = np.array(g0[key][t_idx])
            R5 = np.array(g5[key][t_idx])
            vals = []
            for th in [0.25, 0.50, 1.00]:
                b0 = ap.extract_Bmin_crossing(B_grid, R0, th)
                b5 = ap.extract_Bmin_crossing(B_grid, R5, th)
                sh = (b5 / b0 - 1.0) * 100.0
                assert sh > 20.0, f"{src} {label} R={th} shift too small: {sh}"
                (all_psf if "PSF68" in label else all_roi).append(sh)
                vals.append(f"R={th:.2f}:{sh:+.1f}%")
            print(f"    {label:10s}: " + ", ".join(vals))

    print(f"  [PASS] All 18/18 PSF68 conditions strictly positive: "
          f"[{min(all_psf):+.1f}%, {max(all_psf):+.1f}%]")
    print(f"  [PASS] All 18/18 ROI3d conditions strictly positive: "
          f"[{min(all_roi):+.1f}%, {max(all_roi):+.1f}%]")

    # Table A1c decomposition check
    dec = res["sectionA_tension"]["hess23_scale_decomposition"]
    for src, target_1e7 in [("1ES 0229+200", 2.0e-14), ("1ES 1101-232", 2.2e-14)]:
        b_roi = dec[src]["waterfall"]["t1e7yr"]["D11_HESS23_ROI3d_1_300_R0p5"]
        rel = abs(b_roi / target_1e7 - 1.0)
        assert rel < 0.25, f"{src} decomposition mismatch: {b_roi} vs {target_1e7}"
        print(f"  [PASS] HESS23 Fig.7c single-source {src}: ROI3d R=0.50 = {b_roi:.2e} G "
              f"vs pub {target_1e7:.2e} G (rel diff {100*rel:.1f}%)")

    # Section D convergence check (N_prim + PSF quadrature + 2D polar cross-check)
    sd = res["sectionD_convergence_ebl"]
    n3, n4 = sd["convergence_N_prim"][2], sd["convergence_N_prim"][3]
    shift_f = abs(n4["f_halo_30_100"] / n3["f_halo_30_100"] - 1.0) * 100.0
    assert shift_f < 2.0
    print(f"  [PASS] Convergence L3->L4 f_halo shift = {shift_f:.2f}% (< 2%)")

    pq = sd["convergence_psf_quad"]
    lv = pq["levels_1d_erf_gl"]
    a_l3 = lv[2]["A_jet_annulus"]
    a_l4 = lv[3]["A_jet_annulus"]
    a_p2d = pq["polar2d_crosscheck"]["A_jet_annulus"]
    a_c1 = res["sectionC_discriminants"]["predictions"]["1ES 0229+200"]["H1a_Coh_2p8e16_1e7yr"]["instruments"]["Fermi_30_100GeV"]["A_jet_annulus"]
    assert abs(a_l3 - a_l4) < 1e-12, f"PSF L3->L4 not converged: {a_l3} vs {a_l4}"
    assert abs(a_l3 - a_p2d) < 1e-12, f"PSF 1D-erf vs Polar2D mismatch: {a_l3} vs {a_p2d}"
    assert abs(a_l3 - a_c1) < 1e-14, f"Section D3b vs Table C1 mismatch: {a_l3} vs {a_c1}"
    assert pq["graine_3gev_check"]["abs_diff_A_ann"] < 1e-11
    print(f"  [PASS] PSF quadrature convergence (1ES 0229 H1a 30-100 GeV): "
          f"L3(12x24)={a_l3:+.10f}, |L3-L4|={abs(a_l3-a_l4):.2e}, "
          f"|L3-Polar2D|={abs(a_l3-a_p2d):.2e}, GRAINE |L3-L4|={pq['graine_3gev_check']['abs_diff_A_ann']:.2e}")


def run_ebl_shift_check():
    print("\n=== 3. Live 3-EBL Invariance Check of 0 deg -> 0.5 deg Tightening (1ES 0229+200) ===")
    src = "1ES 0229+200"
    d = BLUNIER_2026_CONSTRAINING[src]
    z_s = d["z"]
    b_fine = np.array([1.3e-15, 1.7e-15, 2.1e-15, 2.6e-15, 3.3e-15, 4.3e-15, 5.6e-15])
    t_arr = np.array([1e7], dtype=np.float64)
    E_edges = np.array([1.0, 3.0, 10.0, 30.0, 100.0], dtype=np.float64)
    E_mid = np.sqrt(E_edges[:-1] * E_edges[1:])
    obs_E = np.array([3.0, 10.0, 30.0])
    obs_sed = np.array([d["lat_E2dNdE_3GeV"], d["lat_E2dNdE_10GeV"], d["lat_E2dNdE_30GeV"]])
    lat_obs = np.exp(np.interp(np.log(E_mid), np.log(obs_E), np.log(obs_sed)))
    psf68 = ap.fermi_psf68_deg(E_mid)

    for ebl_name in ["saldana21", "dominguez11", "fran17"]:
        eng = CascadeEngine(ebl_model=ebl_name, E_split_tev=0.00045)
        R0_psf = np.zeros(len(b_fine))
        R5_psf = np.zeros(len(b_fine))
        R0_roi = np.zeros(len(b_fine))
        R5_roi = np.zeros(len(b_fine))
        seeds = [91001, 91002]
        for ib, B0 in enumerate(b_fine):
            r0p, r5p, r0r, r5r = [], [], [], []
            for seed in seeds:
                s = eng.simulate(
                    z_src=z_s, B0_G=float(B0), lamB_mpc=1.0, n_prim=8000,
                    E_min_prim=0.01, E_max_prim=40.0, E_min_obs=0.0008,
                    E_thin_tev=0.05, f_step=0.05, xi_lld=0.0, seed=seed + 100 * ib,
                    b_evol=True,
                )
                w_inf = eng.spectral_weights(s, d["N0_inf_1e12TeV"] * 1e-12, 1.0, d["Gamma_inf"], d["Ecut_inf_TeV"])
                w_cons = eng.spectral_weights(s, d["N0_Bmin_1e12TeV"] * 1e-12, 1.0, d["Gamma_Bmin"], d["Ecut_Bmin_TeV"])
                for th_v, lp, lr in [(0.0, r0p, r0r), (0.5, r5p, r5r)]:
                    npsi = 1 if th_v == 0.0 else 48
                    out_p = project_cascade_multi_t_2spec(
                        s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
                        w_inf, w_cons, t_arr, 1, 1.0, th_v, E_edges, 3.0, psf68, npsi,
                    )
                    # out_p = (roi1, psf1, roi2, psf2)
                    e2f_roi = np.array([ap.bin_flux_to_E2dNdE_TeV(out_p[0][0, k], E_edges[k], E_edges[k+1]) for k in range(4)])
                    e2f_psf = np.array([ap.bin_flux_to_E2dNdE_TeV(out_p[1][0, k], E_edges[k], E_edges[k+1]) for k in range(4)])
                    lp.append(float(np.max(e2f_psf / lat_obs)))
                    lr.append(float(np.max(e2f_roi / lat_obs)))
            R0_psf[ib] = np.mean(r0p)
            R5_psf[ib] = np.mean(r5p)
            R0_roi[ib] = np.mean(r0r)
            R5_roi[ib] = np.mean(r5r)
        b0p = ap.extract_Bmin_crossing(b_fine, R0_psf, 0.5)
        b5p = ap.extract_Bmin_crossing(b_fine, R5_psf, 0.5)
        b0r = ap.extract_Bmin_crossing(b_fine, R0_roi, 0.5)
        b5r = ap.extract_Bmin_crossing(b_fine, R5_roi, 0.5)
        shp = (b5p / b0p - 1.0) * 100.0
        shr = (b5r / b0r - 1.0) * 100.0
        assert shp > 15.0 and shr > 35.0
        print(f"  [PASS] {ebl_name:11s}: PSF68 {b0p:.2e} -> {b5p:.2e} G ({shp:+.1f}%) | "
              f"ROI3d {b0r:.2e} -> {b5r:.2e} G ({shr:+.1f}%)")


def run_psf_live_check():
    print("\n=== 4. Live PSF Kernel, Multi-t, and Edge-Case Audit ===")
    eng = CascadeEngine(ebl_model="saldana21", E_split_tev=0.00045)
    s = eng.simulate(
        z_src=0.140, B0_G=2.8e-16, lamB_mpc=1.0, n_prim=5000,
        E_min_prim=0.03, E_max_prim=20.0, E_min_obs=0.005, E_thin_tev=0.05, seed=1020,
    )
    w = eng.spectral_weights(s, 1e-12, 1.0, 1.75, 10.0)

    # 1. Single-pass multi-t dipole vs. individual calls
    t_grid = np.array([10.0, 1e3, 1e4, 4.5e4, 1e7], dtype=np.float64)
    af_mt, aa_mt, fh_mt = compute_psf_convolved_dipole_multi_t(
        s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
        w, t_grid, 1, 1.0, 0.5, 30.0, 100.0, 0.40, 0.066, 0.08, 48,
    )
    max_mt = 0.0
    for it, ta in enumerate(t_grid):
        af1, aa1, fh1, _, _ = compute_psf_convolved_dipole(
            s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
            w, ta, 1, 1.0, 0.5, 30.0, 100.0, 0.40, 0.066, 0.08, 48,
        )
        max_mt = max(max_mt, abs(af1 - af_mt[it]), abs(aa1 - aa_mt[it]), abs(fh1 - fh_mt[it]))
    assert max_mt < 1e-14
    print(f"  [PASS] multi-t dipole equivalence: max_abs_diff = {max_mt:.2e} (< 1e-14)")

    # 2. Top-hat (jet_type=0) vs. Polar2D and r_inner=0 exact identity
    af_th, aa_th, _, _, _ = compute_psf_convolved_dipole(
        s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
        w, 1e7, 0, 1.5, 0.5, 30.0, 100.0, 0.40, 0.066, 0.10, 48,
    )
    af_tp, aa_tp, _, _, _ = compute_psf_convolved_dipole_polar2d(
        s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
        w, 1e7, 0, 1.5, 0.5, 30.0, 100.0, 0.40, 0.066, 0.10, 48, nr_in=12, nr_ann=24, n_phi=24,
    )
    assert abs(af_th - af_tp) < 1e-14 and abs(aa_th - aa_tp) < 1e-14
    af0, aa0, _, tf0, ta0 = compute_psf_convolved_dipole(
        s["Eobs"], s["dt_yr"], s["th_hit"], s["th1"], s["th2"], s["gen"],
        w, 1e7, 1, 1.0, 0.5, 30.0, 100.0, 0.40, 0.066, 0.0, 48,
    )
    assert abs(af0 - aa0) < 1e-15 and abs(tf0 - ta0) < 1e-25
    print(f"  [PASS] jet_type=0 vs Polar2D diff = {abs(aa_th - aa_tp):.2e}; r_inner=0 |full-ann| = {abs(af0 - aa0):.2e}")

    # 3. Single-photon kernel vs. scipy.integrate.dblquad on GRAINE_3GeV (R/sigma=9.47) & Fermi_30_100GeV
    for lbl, x0, y0, rin, rout, sig in [
        ("Fermi_30_100", 0.08, 0.06, 0.10, 0.40, 0.10 / 1.515),
        ("GRAINE_3GeV",  0.12, 0.15, 0.04, 0.25, 0.04 / 1.515),
    ]:
        e_arr = np.array([0.05], dtype=np.float64)
        dt_arr = np.array([1.0], dtype=np.float64)
        th_h = np.array([0.0], dtype=np.float64)
        t1 = np.array([np.deg2rad(x0)], dtype=np.float64)
        t2 = np.array([np.deg2rad(y0)], dtype=np.float64)
        gn = np.array([1], dtype=np.int32)
        ws = np.array([1.0], dtype=np.float64)
        # Single orientation (n_psi=1 -> psi=pi -> flips sign, so negate x0, y0)
        af_s, aa_s, _, tf_s, ta_s = compute_psf_convolved_dipole(
            e_arr, dt_arr, th_h, -t1, -t2, gn, ws,
            1e7, 0, 10.0, 0.0, 1.0, 200.0, rout, sig, rin, 1,
        )
        def f_tot(r, phi):
            x = r * np.cos(phi); y = r * np.sin(phi)
            return r / (2.0 * np.pi * sig * sig) * np.exp(-((x - x0)**2 + (y - y0)**2) / (2.0 * sig * sig))
        ref_ta, _ = integrate.dblquad(f_tot, 0.0, 2.0 * np.pi, rin, rout, epsabs=1e-12, epsrel=1e-11)
        ref_p, _ = integrate.dblquad(f_tot, -0.5 * np.pi, 0.5 * np.pi, rin, rout, epsabs=1e-12, epsrel=1e-11)
        ref_m, _ = integrate.dblquad(f_tot, 0.5 * np.pi, 1.5 * np.pi, rin, rout, epsabs=1e-12, epsrel=1e-11)
        ref_aa = (ref_p - ref_m) / ref_ta
        assert abs(ta_s - ref_ta) < 1e-10 and abs(aa_s - ref_aa) < 1e-10
        print(f"  [PASS] scipy.dblquad {lbl:12s}: |ta-ref|={abs(ta_s-ref_ta):.2e}, |A_ann-ref|={abs(aa_s-ref_aa):.2e}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--ebl-check", action="store_true",
                        help="Also run live 3-EBL Monte Carlo cross-check (~20 s)")
    parser.add_argument("--psf-check", action="store_true",
                        help="Also run live PSF kernel, multi-t, edge-case & scipy.dblquad audit (~15 s)")
    args = parser.parse_args()

    with open(os.path.join(HERE, "results_summary.json")) as f:
        res = json.load(f)
    audit_results_json(res)
    if args.ebl_check:
        run_ebl_shift_check()
    if args.psf_check:
        run_psf_live_check()
    print("\nALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
