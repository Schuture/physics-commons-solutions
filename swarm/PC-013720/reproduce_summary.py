"""Independent quick verification & table-printing script for PC-013720.

Usage (1 CPU thread, ~160-180 s):
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 reproduce_summary.py

1. Reads data/production_modes_v2.json, data/production_eob.json, and
   data/revision_checks.json, checking normalization identities, external
   validations (Gao & Steinhoff 2026; Zhong et al. 2026 matched K=90,200 models;
   Pereira et al. 2025 Fig. 2/3/4 comparison; Counsell et al. 2025 EOS 500.dat
   exact piecewise GR Cowling vs full GR + EOB).
2. Re-runs live from scratch (no cached values):
   - Rest-mass polytrope Gamma=2, K=100 (M=1.4 Msun) TOV + static k_2/Lambda
   - MST Regge-Wheeler Wronskian convergence (n_max=10, 14, 18)
   - Zhong et al. (2026) gamma=2.0, K=200.0, Delta eps=80 MeV/fm^3 live QNM &
     Q_scatt check against Fig. 2(f)
   - Counsell et al. (2025) EOS 500.dat (M=1.4 Msun) live exact piecewise GR
     Cowling check
   - Pereira 1.4 Msun, nq/nh=1.10 exact Cauchy-Pade pole check vs saved JSON
   - Pereira 1.4+1.4, nq/nh=1.50 EOB (fd=1, 200->1570 Hz) live spot check
"""
import os, sys, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "code"))

import numpy as np
from eos import (
    RestMassPolytrope, EnergyPolytropeCSS, PereiraHybridEOS, TabulatedPTEOS,
    MSUN_KM, MSUN_S, KM_TO_S,
)
from tov_pert import solve_tov
from mst import check_mst_wronskian
from cowling import solve_gr_cowling_mode
from eob_inspiral import EOBDynamicalTideSystem, ModeSpec, phase_shift_between
from run_production_modes import fast_find_star, extract_pole_cauchy, lam_at_mu0

SLY4_PATH = os.path.join(HERE, "eos", "sly4.dat")
C500_PATH = os.path.join(HERE, "eos", "counsell_500.dat")
MODES_PATH = os.path.join(HERE, "data", "production_modes_v2.json")
EOB_PATH = os.path.join(HERE, "data", "production_eob.json")
REV_PATH = os.path.join(HERE, "data", "revision_checks.json")


def main():
    t0 = time.time()
    md = json.load(open(MODES_PATH))
    ed = json.load(open(EOB_PATH))
    rv = json.load(open(REV_PATH))

    print("=== 1. Normalization Identity Across 5 Source Papers (M=1.4, R=10 km, f=1000 Hz, q=1, Q=1e-2) ===")
    M_km = 1.4 * MSUN_KM
    R_km = 10.0
    w_km = 2.0 * np.pi * 1000.0 * KM_TO_S
    Q = 1e-2
    dPhi_C_orb = -(5.0 * np.pi**2 / 2048.0) * (R_km**2 / (M_km**4 * w_km**2)) * Q**2
    dphi_C_gw = 2.0 * dPhi_C_orb
    Lam_eq = (4.0 * np.pi / 15.0) * (R_km**2 / (M_km**4 * w_km**2)) * Q**2
    dphi_GS_gw = -(75.0 * np.pi / 2048.0) * Lam_eq * 0.5
    dphi_Z_eq18 = -(5.0 * np.pi**2 / 2048.0) * Q**2 * (w_km**-2) * (R_km**2 / M_km**4) * 1.0
    dphi_P_gw = -4.0 * np.pi * 4.8e-3
    dphi_MZL_eq3 = -0.12 * (Q / 1e-2)**2 * (600.0 / 1000.0)**2 * (R_km / 12.0)**2
    assert abs(dphi_C_gw - dphi_GS_gw) < 1e-12
    assert abs(dPhi_C_orb - dphi_Z_eq18) < 1e-12
    assert abs(dphi_Z_eq18 / dphi_MZL_eq3 - 1.0) < 2e-3
    print(f"  GW 1-star: Counsell 2*Eq.(6) = GS Eq.(76) = {dphi_C_gw:.6f} rad | Pereira Eq.(1) = {dphi_P_gw:.6f} rad")
    print(f"  Orbital / single-m: Counsell Eq.(6) = Zhong Eq.(18) = {dPhi_C_orb:.6f} rad | MZL Eq.(3) = {dphi_MZL_eq3:.6f} rad")

    print("\n=== 2. Gao & Steinhoff (2026) 2611.14243 Validation (1.20+1.50 Msun, 52->1336 Hz) ===")
    gs = ed["gs_validation"]
    print(f"  ad-pp(1334 Hz) = {gs['dphi_ad_pp'][-1]:+.3f} rad (target -11.2)")
    print(f"  fd-ad(1334 Hz) = {gs['dphi_fd_ad'][-1]:+.3f} rad (target -4.6)")
    print(f"  i -fd(1334 Hz) = {gs['dphi_i_fd'][-1]:+.4e} rad (target -6.0e-3)")
    print(f"  E_i(1334 Hz)   = {gs['E_i_end_erg']:.3e} erg (target 3.0e48)")
    assert abs(gs["dphi_ad_pp"][-1] - (-11.2)) / 11.2 < 0.03
    assert abs(gs["dphi_fd_ad"][-1] - (-4.6)) / 4.6 < 0.03
    assert abs(gs["dphi_i_fd"][-1] - (-6.0e-3)) / 6.0e-3 < 0.25

    print("\n=== 3. Zhong et al. (2026) Matched-Model Validation & Tail Identity Q_scatt/Ihat = exp(pi M omega) ===")
    max_q_err, max_an_err, max_tail_dev = 0.0, 0.0, 0.0
    for r in rv["zhong_matched"]:
        im = r["i_mode"]; q = im["qnm"]; nz = im["near_zone"]; pub = r["published_zhong"]
        tail_dev = abs(r["Q_scatt_over_Ihat"] / r["tail_exp_piMw"] - 1.0)
        max_q_err = max(max_q_err, r["rel_err_Q_scatt"])
        max_an_err = max(max_an_err, r["rel_err_sqrt_An"])
        max_tail_dev = max(max_tail_dev, tail_dev)
        print(
            f"  g={r['gamma']} de={r['delta_eps_MeV']:3.0f} R={r['R_km']:.3f} | "
            f"Re f={im['f_hz']:7.2f}({pub['Re_f']:7.2f}) | Q_sc={q['Q_scatt']:.4e}({pub['Q_scatt']:.4e}, {r['rel_err_Q_scatt']*100:.2f}%) | "
            f"sqrtAn={nz['sqrt_An']:.4e}({pub['sqrt_An']:.4e}, {r['rel_err_sqrt_An']*100:.2f}%) | "
            f"Q/Ihat={r['Q_scatt_over_Ihat']:.4f} vs exp={r['tail_exp_piMw']:.4f}"
        )
    assert max_q_err < 0.01 and max_an_err < 0.01 and max_tail_dev < 0.015
    pb = rv["polytrope_fmode_benchmark"]; pfm = pb["f_mode"]
    print(f"  Polytrope G=2 K=100 f-mode: f={pfm['f_hz']:.2f} Hz, Lam_f/stat={pb['Lambda_f_over_static']:.4f}, "
          f"Q_sc/Ihat={pb['Q_scatt_over_Ihat']:.4f} vs exp={pb['tail_exp_piMw']:.4f}")
    assert abs(pb["Q_scatt_over_Ihat"] / pb["tail_exp_piMw"] - 1.0) < 0.005
    if "zhong_eob_fd1" in rv:
        for z in rv["zhong_eob_fd1"]:
            assert abs(z["sum_Lam_over_stat"] - 1.0) < 1e-3
            print(f"  Zhong EOB g={z['gamma']} de={z['delta_eps_MeV']:3.0f}: sum/st={z['sum_Lam_over_stat']:.4f}, Fig5={z['dphi2_fig5_pub']:.3e} vs EOB2={z['fd1_2star']['dphi_eob_end']:+.3e} ({z['dphi2_fig5_pub']/abs(z['fd1_2star']['dphi_eob_end']):.2f}x)")

    print("\n=== 4. Pereira et al. (2025) Complete 58/58 Model-by-Model Fig. 3 Comparison & Cutoff Separation ===")
    print(f"  Counts: Zhong={len(md['zhong'])}, Pereira={len(md['pereira'])} (58/58 Fig. 3), Detuning={len(md['pereira_detuning_1p1'])}, "
          f"Counsell500={len(md['counsell_500'])}, MZL={len(md['mzl_surrogates'])}")
    assert len(rv["pereira_published_comparison"]) == 58, f"Expected 58 Pereira models, got {len(rv['pereira_published_comparison'])}"
    for r in rv["pereira_published_comparison"]:
        assert r["dphi_eob_fd1_1star"] is not None, f"Missing EOB for {r['M_msun']},{r['nq_over_nh']}"
        assert r["dphi_15pn_1star"] is not None and r["dphi_newt_1star"] is not None
    # Verify key 58-model summary invariants
    p14 = [r for r in rv["pereira_published_comparison"] if abs(r["M_msun"] - 1.4) < 1e-6]
    p18 = [r for r in rv["pereira_published_comparison"] if abs(r["M_msun"] - 1.8) < 1e-6]
    p20 = [r for r in rv["pereira_published_comparison"] if abs(r["M_msun"] - 2.0) < 1e-6]
    assert len(p14) == 24 and len(p18) == 17 and len(p20) == 17
    # Monotonic Lambda_i at 1.4 Msun across all 24 jumps
    lams14 = [r["Lambda_i"] for r in sorted(p14, key=lambda x: x["nq_over_nh"])]
    assert all(lams14[i] < lams14[i + 1] for i in range(len(lams14) - 1)), "Lambda_i(1.4) not strictly monotonic!"
    assert max(abs(r["dphi_eob_fd1_1star"]) for r in p18) < 2.3e-3
    assert max(abs(r["dphi_eob_fd1_1star"]) for r in p20) < 5.0e-4
    print(f"  Verified all 58/58 Pereira Fig. 3 models (24 at 1.4, 17 at 1.8, 17 at 2.0 Msun); Lambda_i(1.4) strictly monotonic [{lams14[0]:.2e}, {lams14[-1]:.3f}]")
    for r in rv["pereira_published_comparison"]:
        if (r["M_msun"] == 1.4 and r["nq_over_nh"] in (1.075, 1.1, 1.15, 1.175, 1.225, 1.25, 1.3, 1.5, 1.6, 1.7, 1.8, 1.9)) or (r["M_msun"] in (1.8, 2.0) and r["nq_over_nh"] in (1.1, 1.2, 1.25, 1.5, 1.9)):
            print(
                f"  ({r['M_msun']:.1f},{r['nq_over_nh']:.3f}): Fig.3={r['dphi_g_pub_fig3']:.3e} | 1.5PN={abs(r['dphi_15pn_1star']):.3e} ({r['pub_over_15pn']:.2f}x) "
                f"| EOB1={abs(r['dphi_eob_fd1_1star']):.3e} ({r['pub_over_eob_1star']:.2f}x)"
            )
    assert "pereira_cutoff_separation" in rv and len(rv["pereira_cutoff_separation"]) == 11
    assert "pereira_2star_spa_decomposition" in rv and len(rv["pereira_2star_spa_decomposition"]) == 9
    print("  Cutoff-vs-relativity separation (1.4+1.4, nq=1.60..1.90):")
    s2_map = {round(x["nq_over_nh"], 2): x for x in rv["pereira_2star_spa_decomposition"]}
    for c in rv["pereira_cutoff_separation"]:
        if c["nq_over_nh"] >= 1.599:
            s2 = s2_map[round(c["nq_over_nh"], 2)]
            assert s2["2star_dpsi_pure_dyn_lin_detrend_max"] < 1e-2
            print(
                f"    nq={c['nq_over_nh']:.2f}: Fig3={c['dphi_g_pub_fig3']:.4f} | 1.5PN={abs(c['dphi_15pn_full']):.4f} | "
                f"Newt1570={abs(c['newt_ode_1570']):.4f} ({c['newt_cutoff_frac']*100:.0f}%) | "
                f"pp1570={abs(c['eob_pp_1570']):.4f} (hi={abs(c['eob_pp_full']):.4f}) | "
                f"fd1570={abs(c['eob_fd_1570']):.4f} (fc1={abs(c['eob_fd_fc1']):.4f}, hi={abs(c['eob_fd_hi']):.4f}) | "
                f"i_ad={abs(c['eob_iad_1570']):.4f}, dyn={abs(c['eob_pure_dyn_1570']):.4f} | "
                f"2st_dyn={abs(s2['2star_pure_dyn_1570']):.4f}, SPA_res2={s2['2star_dpsi_pure_dyn_lin_detrend_max']:.4f}"
            )
    for oc in md["orthogonality_checks"]:
        print(f"  Leak {oc['label']:20s}: Ihat={oc['Ihat_i']:.2e} | Q_P={oc['ov_i']['Q_Pereira']:+.2e} (<i|f>Qf={oc['pred_leak_P']:+.2e}) "
              f"| Q_MZL={oc['ov_i']['Q_MZL']:+.2e} (<i|f>Qf={oc['pred_leak_MZL']:+.2e})")

    print("\n=== 5. Counsell et al. (2025) EOS 500.dat Exact Piecewise GR Cowling vs Full GR + EOB ===")
    for r in rv["counsell_500_cowling"]:
        assert r["gr_dphi_eob_fd1_1star"] is not None, f"Missing C500 EOB for {r['M_msun']}"
        ci = r["cowling_i"]
        e1 = f"{r['gr_dphi_eob_fd1_1star']:+.3e} (Cow/EOB={r['cowling_over_eob_1star']:.2f}x)"
        print(f"  M={r['M_msun']:.1f}: Cowling f={ci['f_hz']:.2f} Hz, Q={ci['Q_Cow']:+.5f}, |dPhi_orb|={abs(ci['dPhi_orb_eq']):.3e}, |dphi_GW|={abs(ci['dphi_GW_eq']):.3e} | EOB1={e1}")
    c14 = [r for r in rv["counsell_500_cowling"] if abs(r["M_msun"] - 1.4) < 1e-6][0]
    assert abs(c14["cowling_i"]["dPhi_orb_eq"]) < 5e-3 and 1.5 < c14["cowling_over_eob_1star"] < 2.1
    if "counsell_500_cowling_smooth_tanh" in rv:
        th = rv["counsell_500_cowling_smooth_tanh"][-1]
        assert abs(th["f_hz"] / c14["cowling_i"]["f_hz"] - 1.0) < 5e-4
        print(f"  Smooth-tanh limit (dp/pt={th['dp_over_pt']:.0e}): f={th['f_hz']:.2f} Hz, Q={th['Q_Cow']:+.5f}, |dPhi_orb|={abs(th['dPhi_orb_eq']):.3e}")

    print("\n=== 6. Live Solver Spot Checks (no cached values) ===")
    # (a) Polytrope Gamma=2, K=100, M=1.4 Msun
    eos_poly = RestMassPolytrope(gamma=2.0, K_msun=100.0)
    st_poly, _ = fast_find_star(eos_poly, 1.4, rtol=1e-11, atol=1e-13)
    print(f"  (a) Poly(G=2,K=100,1.4): R={st_poly.R:.4f} km, k2={st_poly.k2_static:.6f}, Lambda={st_poly.Lambda_static:.3f}")
    assert abs(st_poly.R - 14.1553) < 0.01 and abs(st_poly.Lambda_static - 741.7) < 1.0

    # (b) MST Wronskian geometric convergence
    w_test = 2.0 * np.pi * 1285.0 * KM_TO_S
    prev = np.inf
    for nm, dp in [(10, 35), (14, 40), (18, 50)]:
        _, _, wr = check_mst_wronskian(1.4 * MSUN_KM, 12.404, w_test, n_max=nm, dps=dp)
        print(f"  (b) MST n_max={nm:2d}, dps={dp}: W_rel={wr:.3e}")
        assert wr < prev and wr < 1e-5
        prev = wr

    # (c) Live Zhong gamma=2.0, K=200.0, Delta eps=80 MeV/fm^3 QNM & Q_scatt check
    eos_z2 = EnergyPolytropeCSS(gamma=2.0, K_km=200.0, eps_t_MeV=400.0, delta_eps_MeV=80.0, cs2_q=0.6)
    st_z2, _ = fast_find_star(eos_z2, 1.4)
    im_z2 = extract_pole_cauchy(st_z2, 827.5, mode_type="i", bracket_fracs=(0.03,), do_qnm=True, do_nz=False, do_ov=False)
    q_z2 = im_z2["qnm"]["Q_scatt"]
    err_z2 = abs(q_z2 / 1.2415e-3 - 1.0)
    print(f"  (c) Live Zhong(g=2.0,K=200,de=80): R={st_z2.R:.3f} km, f={im_z2['f_hz']:.2f} Hz, Q_scatt={q_z2:.4e} (pub 1.2415e-3, err={err_z2*100:.2f}%)")
    assert abs(st_z2.R - 14.368) < 0.01 and err_z2 < 0.005

    # (d) Live Counsell 500.dat M=1.4 Msun exact piecewise GR Cowling check
    eos_c5 = TabulatedPTEOS(C500_PATH)
    st_c5, _ = fast_find_star(eos_c5, 1.4)
    cw_c5 = solve_gr_cowling_mode(st_c5, 820.0, 900.0, n_scan=6, dr_surf=1e-3, rtol=1e-8)[0]
    err_cw = abs(cw_c5["dPhi_orb_eq"] / c14["cowling_i"]["dPhi_orb_eq"] - 1.0)
    print(f"  (d) Live Counsell 500.dat (1.4) Cowling: f={cw_c5['f_hz']:.2f} Hz, Q_Cow={cw_c5['Q_Cow']:+.5f}, |dPhi_orb|={abs(cw_c5['dPhi_orb_eq']):.4e} (rel {err_cw:.2e})")
    assert abs(cw_c5["f_hz"] - c14["cowling_i"]["f_hz"]) < 0.05 and err_cw < 2e-3

    # (e) Live Pereira 1.4 Msun, nq/nh=1.10 i-mode pole check
    eos11 = PereiraHybridEOS(SLY4_PATH, nq_over_nh=1.10, cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
    st11, _ = fast_find_star(eos11, 1.4)
    im11 = extract_pole_cauchy(st11, 579.0, mode_type="i", bracket_fracs=(0.02,), do_qnm=False, do_nz=False, do_ov=True)
    Li11 = lam_at_mu0(st11, im11, 0.3269429)
    ref11 = [r for r in md["pereira"] if r["M_msun"] == 1.4 and abs(r["nq_over_nh"] - 1.1) < 1e-6][0]
    df11 = abs(im11["f_hz"] - ref11["i_mode"]["f_hz"])
    dL11 = abs(Li11 / ref11["Lambda_i_use"] - 1.0)
    print(f"  (e) Live P(1.4,1.10): f_i={im11['f_hz']:.4f} Hz (diff {df11:.2e}), Lam_i={Li11:.6f} (rel {dL11:.2e}), Q_P={im11['overlaps']['Q_Pereira']:+.5f}")
    assert df11 < 1e-3 and dL11 < 2e-3

    # (f) Live EOB spot check: Pereira 1.4+1.4, nq/nh=1.50 (fd=1, 200->1570 Hz)
    ref15 = [r for r in md["pereira"] if r["M_msun"] == 1.4 and abs(r["nq_over_nh"] - 1.5) < 1e-6][0]
    f_isco14 = 1.0 / (6.0**1.5 * np.pi * 2.8 * MSUN_S)
    fm_base = [ModeSpec(1, "f", ref15["f_mode"]["f_hz"], ref15["Lambda_f_use"], True),
               ModeSpec(2, "f", 1663.6, 605.5, True)]
    sb = EOBDynamicalTideSystem(1.4, 1.4, fm_base)
    sol_b, fg_b = sb.evolve(200.0, f_isco14, rtol=1e-9, atol=1e-11)
    sw = EOBDynamicalTideSystem(1.4, 1.4, fm_base + [ModeSpec(1, "i", ref15["i_mode"]["f_hz"], ref15["Lambda_i_use"], True)])
    sol_w, fg_w = sw.evolve(200.0, f_isco14, rtol=1e-9, atol=1e-11)
    f_al = max(fg_b[0], fg_w[0]) * 1.005
    f_hi = min(fg_b[-1], fg_w[-1]) * 0.9995
    dp, _ = phase_shift_between(sol_w, fg_w, sol_b, fg_b, f_al, np.array([f_hi]), M_s=sb.M_s)
    eob_ref = [x for x in ed["pereira_eob_fd1_f200"] if abs(x["nq"] - 1.5) < 1e-6][0]["fd1_1star"]["dphi_eob_end"]
    diff_eob = abs(dp[0] - eob_ref)
    print(f"  (f) Live EOB P(1.4+1.4,1.50,fd=1): dphi={dp[0]:+.6e} rad (ref {eob_ref:+.6e}, diff {diff_eob:.2e})")
    assert diff_eob < 5e-4

    print(f"\nALL CHECKS PASSED in {time.time()-t0:.1f}s!")


if __name__ == "__main__":
    main()
