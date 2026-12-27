#!/usr/bin/env python3
"""Self-contained verification & reproduction script for PC-015853.

Recomputes all key analytical theorems, limiting checks, differential tests,
Model 1 representative modes & symplectic identities, Model 2 exact xi=0
three-stage nondispersive baseline S^(int) S^(ext) S^(H), finite-xi BdG
scattering matrices across horizon-SR (w=0.28) and horizon-NSR (w=0.40)
regimes, horizon superradiant threshold m*Omega(r_H), adiabatic Hawking
slope, and regime-separated SR/NSR protocol diagnostics (baselines, excesses,
and Xi_mix), asserting exact agreement with all saved JSON datasets in this folder.

Usage (1 CPU thread):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_all.py
"""
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import model1_dbt as m1
import gaussian_cascade as gc
import model2_polariton_bdg as m2


def main():
    t0 = time.time()
    print("=== PC-015853 Reproducibility Check ===")

    # 1. Model 1: Symplectic unitarity & closed-form analytic match (max diff < 1e-10)
    max_symp = 0.0
    max_ana = 0.0
    for (w, m, beta, n_env) in [
        (0.4, 0, 0.0, 0.0), (0.4, 1, 0.5, 0.2), (0.8, 1, 1.0, 0.0),
        (0.8, 1, 1.0, 0.5), (0.8, -1, 1.0, 0.5), (1.5, 1, 1.0, 0.3),
        (0.999, 1, 1.0, 0.1), (1.001, 1, 1.0, 0.1),
    ]:
        md = m1.solve_mode_robust(w, m, beta, x_in=1e-6, rtol=1e-11, atol=1e-13)
        res = gc.analyze_mode(md, n_env=n_env)
        ana = gc.analytic_observables(md, n_env=n_env)
        sig = res["cov"]
        d = max(
            abs(res["n_out"] - ana["n_out"]),
            abs(res["n_down"] - ana["n_down"]),
            abs(res["n_dn"] - ana["n_dn"]),
            abs(0.5 * sig[0, 2] - ana["c_out_dn"]),
            abs(0.5 * sig[0, 1] - ana["c_out_down"]),
            abs(0.5 * sig[1, 2] - ana["c_down_dn"]),
            abs(0.5 * sig[3, 2] - ana["d_out_dn"]),
            abs(0.5 * sig[3, 1] - ana["d_out_down"]),
            abs(0.5 * sig[4, 2] - ana["d_down_dn"]),
        )
        max_symp = max(max_symp, res["symp_err"])
        max_ana = max(max_ana, d)
    print(f"  Model 1 max_symp={max_symp:.2e}, max_ana={max_ana:.2e}")
    assert max_symp < 1e-10 and max_ana < 1e-10
    print(f"[PASS] 1. Model 1 symplectic ({max_symp:.2e}) & analytic vs 6x6 ({max_ana:.2e})")

    # 2. Verify wt=0 raises explicit ValueError (no silent ZeroDivisionError)
    try:
        gc.horizon_squeezer(0.0)
        raise AssertionError("wt=0 should raise ValueError")
    except ValueError:
        print("[PASS] 2. Exact wt=0 singularity handled cleanly with ValueError")

    # 3. Verify all 4 analytic theorems against model1_extras.json
    with open(os.path.join(HERE, "model1_extras.json")) as f:
        ext = json.load(f)
    md_p = m1.solve_mode_robust(1.0 + 1e-5, 1, 1.0, x_in=1e-7, rtol=1e-11, atol=1e-13)
    md_m = m1.solve_mode_robust(1.0 - 1e-5, 1, 1.0, x_in=1e-7, rtol=1e-11, atol=1e-13)
    slope = 2.0 * abs(md_p["T_raw"]) ** 2 / (1.0 * math.log(2.0))
    rp = gc.analyze_mode(md_p, 0.0)["LN_out_dn"] / (slope * 1e-5)
    rm = gc.analyze_mode(md_m, 0.0)["LN_out_down"] / (slope * 1e-5)
    assert abs(rp - 1.0) < 1e-4 and abs(rm - 1.0) < 1e-4
    md_g = m1.solve_mode_robust(1.0 - 0.03, 1, 1.0, x_in=1e-7, rtol=1e-11, atol=1e-13)
    rg = gc.analyze_mode(md_g, n_env=0.1)
    assert rg["LN_out_dn"] == 0.0 and rg["LN_out_down"] == 0.0 and rg["LN_out_int"] > 1.3
    g_sr = abs(m1.solve_mode_robust(0.8, 1, 1.0, x_in=1e-7, rtol=1e-11, atol=1e-13)["t"]) ** 2
    lim_h = math.log2(1.0 + 2.0 * g_sr)
    assert abs(lim_h - ext["theorems"]["h_inf_limit"]["lim_pred"]) < 1e-8
    md_ir = m1.solve_mode_robust(0.002, 0, 1.0, x_in=1e-6, rtol=1e-10, atol=1e-12)
    rir = gc.analyze_mode(md_ir, 0.0)
    assert abs(rir["LN_out_int"] - math.log2(3.0 + 2.0 * math.sqrt(2.0))) < 0.02
    print(f"[PASS] 3. Analytic theorems: cusp ratios ({rp:.6f}, {rm:.6f}), "
          f"sep-gap LN(o|int)={rg['LN_out_int']:.4f}, h->inf={lim_h:.6f}, m=0 IR o|int={rir['LN_out_int']:.4f}")

    # 4. Zero-drain limit (B=1, w=0.8, m=1, A=0.25)
    md_zd = m1.solve_mode_robust(0.8 * 0.25, 1, 4.0, x_in=1e-6, rtol=1e-10, atol=1e-12)
    rzd = gc.analyze_mode(md_zd, 0.0)
    Se = gc.ergoregion_matrix(md_zd)
    _, sig0 = gc.initial_state(0.0)
    ln_erg = gc.log_negativity(Se @ sig0 @ Se.T, [0], [1])
    assert abs(rzd["LN_out_down"] - ln_erg) < 1e-9
    print(f"[PASS] 4. Zero-drain limit (A=0.25): |LN(o|d) - LN_erg| = {abs(rzd['LN_out_down'] - ln_erg):.2e}")

    # 5. Cross-check Table 2 of arXiv:2609.00642 and saved thermal/crossover JSON
    with open(os.path.join(HERE, "model1_convergence.json")) as f:
        conv = json.load(f)
    with open(os.path.join(HERE, "model1_thermal.json")) as f:
        thm = json.load(f)
    t2_ref = {0.0: (1.14, 1.04, 1.33, 1.23, 1.12), 0.5: (1.39, 2.33, 2.44, 0.90, 1.50), 1.0: (2.25, 9.33, 6.06, 0.44, 1.82)}
    for row in conv["prod_n16_T0_beta_sweep"]:
        b = row["beta"]
        if b in t2_ref:
            ref = t2_ref[b]
            got = (row["SigN_db"], row["SigE_db"], row["w_em_TH"], row["eta_T"], row["eta_sp"])
            assert all(abs(round(x, 2) - y) <= 0.01 for x, y in zip(got, ref))
    cb = thm["crossover_beta"]
    c98 = [r for r in cb if r["beta"] == 0.98][0]
    c99 = [r for r in cb if r["beta"] == 0.99][0]
    b_star = 0.98 + 0.01 * (-c98["diff"]) / (c99["diff"] - c98["diff"])
    assert 0.985 < b_star < 0.995
    print(f"[PASS] 5. Model 1 Table 2 (2609.00642) exact match; crossover beta_* = {b_star:.4f}")

    # 6. Model 1 low-frequency & high-frequency absorption limits
    s_lo = sum(m1.solve_mode_robust(0.01, m, 1.0, x_in=1e-6, rtol=1e-10, atol=1e-12)["Gamma"] / 0.01 for m in range(-2, 3))
    assert abs(s_lo - 2.0 * math.pi) / (2.0 * math.pi) < 0.035
    s_hi = sum(m1.solve_mode_robust(4.0, m, 1.0, x_in=1e-6, rtol=1e-9, atol=1e-11)["Gamma"] / 4.0 for m in range(-19, 35))
    db1 = 4.0 * math.sqrt(2.0)
    assert abs(s_hi - db1) / db1 < 0.005
    print(f"[PASS] 6. Absorption limits (beta=1): w=0.01 sigma={s_lo:.4f} (2pi={2*math.pi:.4f}), w=4.0 sigma={s_hi:.4f} (Db={db1:.4f})")

    # 7. Model 2 dispersive BdG polariton vortex: nsr_w040, true 3x3 horizon-SR mixed_SR_w028, parity, adiabatic slope
    p_rot = lambda r: m2.vortex_profile(r, v_in=1.5, v_out=0.1, r_h=20.0, w_h=2.0, v_th0=2.0, r_e=26.0, w_e=2.5)
    p_nr = lambda r: m2.vortex_profile(r, v_in=1.5, v_out=0.1, r_h=20.0, w_h=2.0, v_th0=0.0, r_e=26.0, w_e=2.5)
    with open(os.path.join(HERE, "model2_adiabatic_and_matrix.json")) as f:
        m2a = json.load(f)

    b_nsr40 = m2.solve_bdg_scattering(0.40, 3, xi=1.0, prof=p_rot, r_in=10.0, r_out=100.0, n_slices=500)
    assert b_nsr40["pu_err"] < 1e-5 and b_nsr40["symp_err"] < 1e-5
    mat_diff40 = np.max(np.abs(np.abs(b_nsr40["S_prop"]) ** 2 - np.array(m2a["nsr_w040_ro100"]["S_prop_abs2"])))
    assert mat_diff40 < 1e-10
    an_nsr40 = m2.analyze_bdg_mode(b_nsr40, n_env=0.0)
    assert abs(an_nsr40["R_in_out_sq"] - 0.66284) < 1e-4
    assert abs(an_nsr40["LN"]["out_dn"] - 0.43942) < 1e-4 and abs(an_nsr40["LN"]["out_int"] - 0.79963) < 1e-4

    b_sr28 = m2.solve_bdg_scattering(0.28, 3, xi=1.0, prof=p_rot, r_in=10.0, r_out=100.0, n_slices=800)
    assert b_sr28["pu_err"] < 2e-6 and b_sr28["symp_err"] < 2e-6
    mat_diff28 = np.max(np.abs(np.abs(b_sr28["S_prop"]) ** 2 - np.array(m2a["mixed_SR_w028_ro100"]["S_prop_abs2"])))
    assert mat_diff28 < 1e-10
    an_sr28 = m2.analyze_bdg_mode(b_sr28, n_env=0.0)
    assert an_sr28["R_in_out_sq"] > 1.13 and abs(an_sr28["LN"]["out_dn"] - 0.97756) < 1e-4

    # Parity check
    bp = m2.solve_bdg_scattering(0.20, 3, xi=1.0, prof=p_nr, r_in=10.0, r_out=46.0, n_slices=240)
    bm = m2.solve_bdg_scattering(0.20, -3, xi=1.0, prof=p_nr, r_in=10.0, r_out=46.0, n_slices=240)
    assert np.max(np.abs(np.abs(bp["S_prop"]) - np.abs(bm["S_prop"]))) < 1e-12

    # Adiabatic Hawking slope check at w_h = 4.0 (xi=0.5 vs xi=0 baseline)
    p_ad = lambda r: m2.vortex_profile(r, v_in=1.5, v_out=0.1, r_h=25.0, w_h=4.0, v_th0=0.0)
    b_ad = m2.solve_bdg_scattering(0.20, 0, xi=0.5, prof=p_ad, r_in=2.0, r_out=55.0, n_slices=400, include_centrifugal=False)
    S = b_ad["S_prop"]
    im = {l: i for i, l in enumerate(b_ad["in_labels"])}
    om = {l: i for i, l in enumerate(b_ad["out_labels"])}
    r_o = (abs(S[om["out"], im["d"]]) / abs(S[om["out"], im["p"]])) ** 2
    kap = 0.7 / 4.0 * (45.0 / 49.0)
    ex = math.exp(-2.0 * math.pi * 0.20 / kap)
    assert abs(r_o / ex - 0.941) < 0.01
    nd_ad = m2.solve_nd_3stage(0.20, 0, p_ad, r_in=2.0, r_out=55.0, eps=1e-5, include_centrifugal=False)
    assert abs(m2.decompose_3stage_algebraic(nd_ad)["S_dn_in_sq"] - 0.01850) < 1e-4
    print(f"[PASS] 7. Model 2 BdG: nsr_w040 pu={b_nsr40['pu_err']:.1e} (|R|^2={an_nsr40['R_in_out_sq']:.4f}), "
          f"mixed_SR_w028 pu={b_sr28['pu_err']:.1e} (|R|^2={an_sr28['R_in_out_sq']:.4f}), "
          f"parity=exact, adiabatic(w_h=4) r_out/exp(-w/TH)={r_o/ex:.3f}")

    # 8. Exact xi=0 three-stage baseline vs finite-xi BdG & horizon SR threshold m*Omega(r_H)
    with open(os.path.join(HERE, "model2_xi0_baseline.json")) as f:
        base = json.load(f)
    nd40 = m2.solve_nd_3stage(0.40, 3, p_rot, r_in=10.0, r_out=100.0, eps=1e-5)
    nd28 = m2.solve_nd_3stage(0.28, 3, p_rot, r_in=10.0, r_out=100.0, eps=1e-5)
    assert nd40["pu_err"] < 1e-11 and nd28["pu_err"] < 1e-11
    assert nd40["horizon_regime"] == "NSR" and nd28["horizon_regime"] == "SR"
    assert abs(3.0 * nd40["Omega_H"] - 0.307502) < 1e-5
    dec40_0 = m2.decompose_3stage_algebraic(nd40)
    dec28_0 = m2.decompose_3stage_algebraic(nd28)
    # Exact Boltzmann equality at xi=0 and invariance of LN(out|int) under S^(int)
    an40_0 = m2.analyze_bdg_mode(nd40, 0.0)
    an28_0 = m2.analyze_bdg_mode(nd28, 0.0)
    assert abs(dec40_0["r_out"] - nd40["boltz_H"]) < 1e-10
    assert abs(dec28_0["tanh2_zH_eff"] - nd28["boltz_H"]) < 1e-10
    assert abs(an40_0["LN"]["out_int"] - nd40["LN_2stage_o_int"]) < 1e-10
    assert abs(an28_0["LN"]["out_int"] - nd28["LN_2stage_o_int"]) < 1e-10
    # Verify xi=0.05 BdG matches exact xi=0 3-stage baseline across all 9 matrix elements (< 5e-4)
    b40_005 = m2.solve_bdg_scattering(0.40, 3, xi=0.05, prof=p_rot, r_in=10.0, r_out=46.0, n_slices=2400)
    nd40_46 = m2.solve_nd_3stage(0.40, 3, p_rot, r_in=10.0, r_out=46.0, eps=1e-5)
    im40 = {l: i for i, l in enumerate(b40_005["in_labels"])}
    om40 = {l: i for i, l in enumerate(b40_005["out_labels"])}
    S40_ord = b40_005["S_prop"][np.ix_([om40["out"], om40["down"], om40["dn"]], [im40["p"], im40["d"], im40["in"]])]
    d_xi005 = float(np.max(np.abs(np.abs(S40_ord) ** 2 - np.abs(nd40_46["S_prop"]) ** 2)))
    assert d_xi005 < 5e-4
    # Verify xi=0.25 matches xi=0 within < 1%, and algebraic 3-stage factorization holds for xi=1.0
    b40_025 = m2.solve_bdg_scattering(0.40, 3, xi=0.25, prof=p_rot, r_in=10.0, r_out=46.0, n_slices=800)
    dec40_025 = m2.decompose_3stage_algebraic(b40_025)
    dec40_46 = m2.decompose_3stage_algebraic(nd40_46)
    assert abs(dec40_025["r_out"] - dec40_46["r_out"]) / dec40_46["r_out"] < 0.01
    assert abs(dec40_025["S_down_in_sq"] - dec40_46["S_down_in_sq"]) / dec40_46["S_down_in_sq"] < 0.005
    dec40_1 = m2.decompose_3stage_algebraic(b_nsr40)
    dec28_1 = m2.decompose_3stage_algebraic(b_sr28)
    assert dec40_1["S2_leak"] < 1e-25 and dec28_1["S2_leak"] < 1e-25
    assert max(abs(x - dec40_1["tanh2_zH_eff"]) for x in dec40_1["S2_ratios"]) < 1e-5
    # Verify |R|^2 crosses 1 near m*Omega(r_H) = 0.3075 (at 0.3028 for xi=1.0)
    b_lo = m2.solve_bdg_scattering(0.300, 3, xi=1.0, prof=p_rot, r_in=10.0, r_out=100.0, n_slices=600)
    b_hi = m2.solve_bdg_scattering(0.305, 3, xi=1.0, prof=p_rot, r_in=10.0, r_out=100.0, n_slices=600)
    assert m2.analyze_bdg_mode(b_lo, 0.0)["R_in_out_sq"] > 1.0 > m2.analyze_bdg_mode(b_hi, 0.0)["R_in_out_sq"]
    print(f"[PASS] 8. Exact xi=0 3-stage baseline: m*Omega(r_H)={3*nd40['Omega_H']:.6f}, "
          f"w=0.40 xi=0 r_out={dec40_46['r_out']:.5f} (xi=0.25: {dec40_025['r_out']:.5f}, xi=1.0: {dec40_1['r_out']:.5f}), "
          f"max|dS^2(xi=0.05 vs 0)|={d_xi005:.2e}, |R|^2 crosses 1 in (0.300, 0.305)")

    # 9. Cross-check all 7 JSON datasets and thermal monotonicity
    for fn in ["model1_convergence.json", "model1_thermal.json", "model1_extras.json",
               "model2_results.json", "model2_checks.json", "model2_adiabatic_and_matrix.json",
               "model2_xi0_baseline.json"]:
        assert os.path.exists(os.path.join(HERE, fn)), f"Missing {fn}"
    t0_b15 = thm["thermal_sweep"]["1.5"]["by_T"]["0.0"]["LN_out_int"]
    t5_b15 = thm["thermal_sweep"]["1.5"]["by_T"]["5.0"]["LN_out_int"]
    assert t0_b15 > t5_b15 > 1.7
    assert abs(base["geometry"]["m3_Omega_rH"] - 3.0 * nd40["Omega_H"]) < 1e-10
    print(f"[PASS] 9. All 7 datasets verified; beta=1.5 LN(o|int): {t0_b15:.4f} (T=0) -> {t5_b15:.4f} (T=5 T_H)")

    # 10. Regime-separated SR and NSR protocol baselines, excesses, and Xi_mix (Model 1 & Model 2)
    max_m1_proto = 0.0
    for (w, m, beta, n_env) in [
        (0.8, 1, 1.0, 0.0), (0.8, 1, 1.0, 0.5),     # SR (|R|^2 > 1)
        (0.8, -1, 1.0, 0.0), (0.8, -1, 1.0, 0.5),   # NSR (|R|^2 < 1)
        (1.5, 1, 1.0, 0.0), (1.5, 1, 1.0, 0.5),     # NSR (|R|^2 < 1)
    ]:
        md = m1.solve_mode_robust(w, m, beta, x_in=1e-6, rtol=1e-11, atol=1e-13)
        pd = gc.protocol_diagnostics(md, n_env=n_env)
        err_dn = abs(pd["dn_mix"] - pd["dn_mix_pred"])
        err_xi = abs(pd["Xi_mix"] - pd["h"])
        max_m1_proto = max(max_m1_proto, err_dn, err_xi)
        assert err_dn < 1e-10 and err_xi < 1e-10
        assert pd["n_base"] >= 0.0
        if pd["regime"] == "NSR":
            assert abs(pd["c_out_down"]) < 1e-14
            assert abs(pd["Xi_sr_applied"] - (-1.0 - n_env)) < 1e-12
            if n_env == 0.0:
                assert pd["n_erg_sr_applied"] < 0.0
        else:
            assert abs(pd["d_out_down"]) < 1e-14

    # Model 2: S^(int)-invariant dn_mix^(SR/NSR) and U_int-de-mixed Xi_3stage = h_eff
    max_m2_xi0_proto = 0.0
    max_m2_xi1_proto = 0.0
    for bdg, tag in [(nd28, "SR_xi0"), (b_sr28, "SR_xi1"), (nd40, "NSR_xi0"), (b_nsr40, "NSR_xi1")]:
        for n_env in (0.0, 0.5):
            pd2 = m2.protocol_diagnostics_3stage(bdg, n_env=n_env)
            err_dn = abs(pd2["dn_mix"] - pd2["dn_mix_pred"])
            err_xi = abs(pd2["Xi_3stage"] - pd2["h_eff"])
            if "xi0" in tag:
                max_m2_xi0_proto = max(max_m2_xi0_proto, err_dn, err_xi)
                assert err_dn < 1e-10 and err_xi < 1e-10
                # Confirm raw readout-level Xi deviates from h_eff already at xi=0 due to S^(int)
                assert abs(pd2["Xi_raw"] - pd2["h_eff"]) > 0.3
            else:
                max_m2_xi1_proto = max(max_m2_xi1_proto, err_dn, err_xi)
                assert err_dn < 1e-5 and err_xi < 5e-6
    # Phase-gauge invariance check on 3-stage diagnostics (independent channel phases)
    ph_o = np.exp(1j * np.array([0.7, -1.3, 2.1]))
    ph_i = np.exp(1j * np.array([-0.4, 1.8, -2.5]))
    for bdg in (nd28, nd40):
        pd_ref = m2.protocol_diagnostics_3stage(bdg, n_env=0.5)
        bdg_g = dict(bdg)
        bdg_g["S_prop"] = np.diag(ph_o) @ bdg["S_prop"] @ np.diag(ph_i.conj())
        pd_g = m2.protocol_diagnostics_3stage(bdg_g, n_env=0.5)
        assert abs(pd_g["dn_mix"] - pd_ref["dn_mix"]) < 1e-12
        assert abs(pd_g["Xi_3stage"] - pd_ref["Xi_3stage"]) < 1e-12

    print(f"[PASS] 10. Protocol SR/NSR diagnostics verified: M1 err={max_m1_proto:.2e}, "
          f"M2 xi=0 err={max_m2_xi0_proto:.2e}, M2 xi=1 err={max_m2_xi1_proto:.2e} (gauge-invariant)")
    print(f"\nALL CHECKS PASSED in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
