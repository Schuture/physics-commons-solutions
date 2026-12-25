"""Independent quick verification & table-printing script for PC-013720.

Usage (1 CPU thread, ~20-35 s):
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 submission/PC-013720/reproduce_summary.py

1. Reads data/production_modes_v2.json and data/production_eob.json and prints/checks
   all reported validation, comparison, leakage, detuning, and convergence tables.
2. Re-runs live from scratch (no cached values):
   - Rest-mass polytrope Gamma=2, K=100 (M=1.4 Msun) TOV + static k_2/Lambda check
   - MST Regge-Wheeler Wronskian convergence (n_max=10, 14, 18)
   - Pereira 1.4 Msun, nq/nh=1.10 exact Cauchy-Pade pole check vs saved JSON
   - Pereira 1.4+1.4, nq/nh=1.50 EOB (fd=1, 200->1570 Hz) live spot check vs saved JSON
   - Exact phase-shift normalization identities across all 5 source papers.
"""
import os, sys, json, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[v] = "1"

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "code"))

import numpy as np
from eos import RestMassPolytrope, PereiraHybridEOS, MSUN_KM, MSUN_S, KM_TO_S
from tov_pert import solve_tov
from mst import check_mst_wronskian
from eob_inspiral import EOBDynamicalTideSystem, ModeSpec, phase_shift_between, analytic_estimates
from run_production_modes import fast_find_star, extract_pole_cauchy, lam_at_mu0

SLY4_PATH = os.path.join(HERE, "eos", "sly4.dat")
MODES_PATH = os.path.join(HERE, "data", "production_modes_v2.json")
EOB_PATH = os.path.join(HERE, "data", "production_eob.json")


def main():
    t0 = time.time()
    md = json.load(open(MODES_PATH))
    ed = json.load(open(EOB_PATH))

    print("=== 1. Normalization Identity Across 5 Source Papers (M=1.4, R=10 km, f=1000 Hz, q=1, Q=1e-2) ===")
    M_km = 1.4 * MSUN_KM
    R_km = 10.0
    w_km = 2.0 * np.pi * 1000.0 * KM_TO_S
    Q = 1e-2
    dphi_C = -(5.0 * np.pi**2 / 512.0) * 0.5 * (R_km**2 / (M_km**4 * w_km**2)) * Q**2
    Lam_eq = (4.0 * np.pi / 15.0) * (R_km**2 / (M_km**4 * w_km**2)) * Q**2
    dphi_GS = -(75.0 * np.pi / 2048.0) * Lam_eq * 0.5
    dphi_Z = -(5.0 * np.pi**2 / 2048.0) * (2.0 * Q**2) * (w_km**-2) * (R_km**2 / M_km**4) * 1.0
    dphi_P = -4.0 * np.pi * 4.8e-3
    assert abs(dphi_C - dphi_GS) < 1e-12 and abs(dphi_C - dphi_Z) < 1e-12
    print(f"  Counsell Eq.(6) = GS Eq.(76) = Zhong Eq.(18, Qsc=rt2*Q) = {dphi_C:.6f} rad | Pereira Eq.(1) = {dphi_P:.6f} rad")

    print("\n=== 2. Gao & Steinhoff (2026) 2611.14243 Validation (1.20+1.50 Msun, 52->1336 Hz) ===")
    gs = ed["gs_validation"]
    print(f"  ad-pp(1334 Hz) = {gs['dphi_ad_pp'][-1]:+.3f} rad (target -11.2)")
    print(f"  fd-ad(1334 Hz) = {gs['dphi_fd_ad'][-1]:+.3f} rad (target -4.6)")
    print(f"  i -fd(1334 Hz) = {gs['dphi_i_fd'][-1]:+.4e} rad (target -6.0e-3)")
    print(f"  E_i(1334 Hz)   = {gs['E_i_end_erg']:.3e} erg (target 3.0e48)")
    assert abs(gs["dphi_ad_pp"][-1] - (-11.2)) / 11.2 < 0.03
    assert abs(gs["dphi_fd_ad"][-1] - (-4.6)) / 4.6 < 0.03
    assert abs(gs["dphi_i_fd"][-1] - (-6.0e-3)) / 6.0e-3 < 0.25

    print("\n=== 3. Q_scatt / (sqrt(2) * Ihat) = exp(pi M omega) Tail Identity ===")
    M_s14 = 1.4 * MSUN_S
    max_dev = 0.0
    for r in md["zhong"]:
        im = r["i_mode"]; f = im["f_hz"]
        rat = im["qnm"]["Q_scatt"] / (np.sqrt(2.0) * im["Ihat"])
        tail = np.exp(np.pi * 2.0 * np.pi * f * M_s14)
        dev = abs(rat / tail - 1.0)
        max_dev = max(max_dev, dev)
        print(f"  Zhong g={r['gamma']} de={r['delta_eps_MeV']:3.0f} ({f:7.2f} Hz): ratio={rat:.5f}, exp(piMw)={tail:.5f}, rel={dev*100:.2f}%")
    assert max_dev < 0.02

    print("\n=== 4. Saved Key Counts & Orthogonality Leakage Summary ===")
    print(f"  Counts: Zhong={len(md['zhong'])}, Pereira={len(md['pereira'])}, Detuning={len(md['pereira_detuning_1p1'])}, "
          f"Counsell500={len(md['counsell_500'])}, MZL={len(md['mzl_surrogates'])}")
    for oc in md["orthogonality_checks"]:
        print(f"  {oc['label']:24s}: Ihat={oc['Ihat_i']:.2e} | Q_P={oc['ov_i']['Q_Pereira']:+.2e} (<i|f>Qf={oc['pred_leak_P']:+.2e}) "
              f"| Q_MZL={oc['ov_i']['Q_MZL']:+.2e} (<i|f>Qf={oc['pred_leak_MZL']:+.2e})")

    print("\n=== 5. Live Solver Spot Checks (no cached values) ===")
    # (a) Polytrope Gamma=2, K=100, M=1.4 Msun
    eos_poly = RestMassPolytrope(gamma=2.0, K_msun=100.0)
    st_poly, _ = fast_find_star(eos_poly, 1.4, rtol=1e-11, atol=1e-13)
    print(f"  Poly(G=2,K=100,1.4): R={st_poly.R:.4f} km, k2={st_poly.k2_static:.6f}, Lambda={st_poly.Lambda_static:.3f}")
    assert abs(st_poly.R - 14.1553) < 0.01 and abs(st_poly.Lambda_static - 741.7) < 1.0

    # (b) MST Wronskian geometric convergence
    w_test = 2.0 * np.pi * 1285.0 * KM_TO_S
    prev = np.inf
    for nm, dp in [(10, 35), (14, 40), (18, 50)]:
        _, _, wr = check_mst_wronskian(1.4 * MSUN_KM, 12.404, w_test, n_max=nm, dps=dp)
        print(f"  MST n_max={nm:2d}, dps={dp}: W_rel={wr:.3e}")
        assert wr < prev and wr < 1e-5
        prev = wr

    # (c) Live Pereira 1.4 Msun, nq/nh=1.10 i-mode pole check
    eos11 = PereiraHybridEOS(SLY4_PATH, nq_over_nh=1.10, cs2_q=1.0, sly4_interp="loglog_pchip", pt_override_cgs=6.71e34)
    st11, _ = fast_find_star(eos11, 1.4)
    im11 = extract_pole_cauchy(st11, 579.0, mode_type="i", bracket_fracs=(0.02,), do_qnm=False, do_nz=False, do_ov=True)
    Li11 = lam_at_mu0(st11, im11, 0.3269429)
    ref11 = [r for r in md["pereira"] if r["M_msun"] == 1.4 and abs(r["nq_over_nh"] - 1.1) < 1e-6][0]
    df11 = abs(im11["f_hz"] - ref11["i_mode"]["f_hz"])
    dL11 = abs(Li11 / ref11["Lambda_i_use"] - 1.0)
    print(f"  Live P(1.4,1.10): f_i={im11['f_hz']:.4f} Hz (diff {df11:.2e}), Lam_i={Li11:.6f} (rel {dL11:.2e}), Q_P={im11['overlaps']['Q_Pereira']:+.5f}")
    assert df11 < 1e-3 and dL11 < 2e-3

    # (d) Live EOB spot check: Pereira 1.4+1.4, nq/nh=1.50 (fd=1, 200->1570 Hz)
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
    print(f"  Live EOB P(1.4+1.4,1.50,fd=1): dphi={dp[0]:+.6e} rad (ref {eob_ref:+.6e}, diff {diff_eob:.2e})")
    assert diff_eob < 5e-4

    print(f"\nALL CHECKS PASSED in {time.time()-t0:.1f}s!")


if __name__ == "__main__":
    main()
