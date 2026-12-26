"""Clean supplemental production runner for PC-004947.

Runs all remaining tables cleanly (with fine T windows for Lambda=660, 700,
tighter bounce tol for Lambda=570 soft, both c6-excluded and c6-included
modified Gel'fand-Yaglom determinants, high-T Track B -> Track A check,
scale/pole sensitivity, and convergence tables one size beyond production).
"""
from __future__ import annotations

import csv
import json
import math
import os
import time
from typing import Dict, List

import numpy as np
from scipy.optimize import brentq

import run_all
from determinants import compute_fluctuation_determinant_ew
from matching import G_STAR, eval_hdo_3d, matching_3d_superren, msbar_4d_params, verify_ancillary_consistency
from potentials_and_bounce import (
    Delta_V_dim6_1loop,
    V_LO_3d,
    V_NLO_3d,
    V_eff_trackB,
    Z_NLO_3d,
    dV_LO_dphi_3d,
    find_broken_minimum,
    solve_bounce_O3,
)

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def save_csv(path: str, rows: List[Dict[str, object]]):
    if not rows:
        return
    keys: List[str] = []
    for r in rows:
        for k in r.keys():
            if k != "det" and k not in keys:
                keys.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def run_gy_case(Lam: float, T_ref: float, scale: str, inc_d6: bool, inc_c6_det: bool,
                inc_c6_temp: bool = True, l_max: int = 40, rtol: float = 1e-6,
                rmax_fac: float = 1.2, rmin_fac: float = 1e-3):
    p4 = msbar_4d_params(Lam, T_ref, use_1loop_pole=True)
    p3 = matching_3d_superren(p4, T_ref)
    hdo = eval_hdo_3d(p4, T_ref, xi=0.0)
    m_sq_key = "m3_bar_sq" if scale == "ultrasoft" else "m3_sq"
    mF = math.sqrt(-p3[m_sq_key])
    vf = lambda x: float(V_LO_3d(x, p3, scale))
    dvf = lambda x: float(dV_LO_dphi_3d(x, p3, scale))
    pt, vt = find_broken_minimum(vf, 0.5, 70.0, n_scan=300)
    if vt >= 0.0:
        return None
    b = solve_bounce_O3(vf, dvf, pt, mF, rtol=1e-9, atol=1e-11, r_max=100.0)
    d2V_fn = run_all.make_d2V_LO(p3, scale)

    def ddphi_fn(rr, pp, dpp):
        return dV_LO_dphi_3d(pp, p3, scale) - 2.0 * dpp / np.maximum(rr, 1e-12)

    det_info = compute_fluctuation_determinant_ew(
        b, p3, hdo,
        V_LO_p_fn=lambda x: dV_LO_dphi_3d(x, p3, scale),
        V_LO_pp_fn=d2V_fn,
        ddphi_fn=ddphi_fn,
        scale=scale,
        include_dim6=inc_d6,
        l_max=l_max,
        r_min_fac=rmin_fac,
        r_max_fac=rmax_fac,
        rtol=rtol,
        atol=rtol * 1e-2,
        include_c6_temporal=inc_c6_temp,
        include_c6_in_det=inc_c6_det,
    )
    r, ph, dph = b["r"], b["phi"], b["dphi"]
    w = 4.0 * math.pi * r**2
    g_l = p3["g3_bar"] if scale == "ultrasoft" else p3["g3"]
    gp_l = p3["gp3_bar"] if scale == "ultrasoft" else p3["gp3"]
    cub_dens = 4.0 * (0.5 * g_l * np.abs(ph)) ** 3 + 2.0 * (0.5 * math.sqrt(g_l**2 + gp_l**2) * np.abs(ph)) ** 3
    if scale == "soft":
        a11 = p3["mD_sq"] + p3["h1"] * ph**2
        a22 = p3["mDp_sq"] + p3["h2"] * ph**2
        a12 = -0.5 * p3["h3"] * ph**2
        tr = 0.5 * (a11 + a22)
        df = 0.5 * (a11 - a22)
        rad = np.sqrt(df**2 + a12**2)
        cub_dens += (2.0 * np.maximum(a11, 0.0) ** 1.5
                     + np.maximum(tr + rad, 0.0) ** 1.5
                     + np.maximum(tr - rad, 0.0) ** 1.5
                     - 3.0 * p3["mD_sq"] ** 1.5 - p3["mDp_sq"] ** 1.5)
    C_sub_V = -(1.0 / (12.0 * math.pi)) * float(np.trapezoid(w * cub_dens, r))
    neg_lnA = -(det_info["ln_A_tot"] + C_sub_V - 3.0 * math.log(T_ref))
    dB_hom_g = float(np.trapezoid(w * Delta_V_dim6_1loop(ph, p3, hdo, scale=scale,
                                                        include_spatial_gauge=True,
                                                        include_temporal_scalar=False), r))
    dB_hom_x0 = (float(np.trapezoid(w * Delta_V_dim6_1loop(ph, p3, hdo, scale=scale,
                                                           include_spatial_gauge=False,
                                                           include_temporal_scalar=True,
                                                           include_c6_temporal=inc_c6_temp), r))
                 if scale == "soft" else 0.0)
    dB_hom_x0_noc6 = (float(np.trapezoid(w * Delta_V_dim6_1loop(ph, p3, hdo, scale=scale,
                                                                include_spatial_gauge=False,
                                                                include_temporal_scalar=True,
                                                                include_c6_temporal=False), r))
                      if scale == "soft" else 0.0)
    dB_c6 = float(np.trapezoid(w * (0.125 * hdo["c6_SM_phys"] * ph**6), r))
    dB_der = float(np.trapezoid(w * (0.5 * hdo["alpha_K"] * ph**2 * dph**2), r))
    return dict(neg_lnA=neg_lnA, C_sub_V=C_sub_V, dB_hom_g=dB_hom_g, dB_hom_x0=dB_hom_x0,
                dB_hom_x0_noc6=dB_hom_x0_noc6, dB_c6=dB_c6, dB_der=dB_der, det=det_info,
                B0=float(b["S3"]), r_end=float(b["r_end"]), phi_0=float(b["phi_0"]))


def main():
    t0 = time.time()
    os.makedirs(DATA_DIR, exist_ok=True)
    summary: Dict[str, object] = {}

    # [1] Ancillary checks
    print("=== [1] Ancillary symbolic consistency ===")
    anc = verify_ancillary_consistency()
    assert anc["all_ok"]
    summary["ancillary_checks"] = anc
    print("  ALL 20 EXACT_ZERO; c6 rules:", anc["c6_dependent_rules_in_2503_bos"])

    # [2] Gauge invariance (xi in {0, 0.5, 1, 3})
    print("\n=== [2] Gauge invariance check ===")
    gauge_rows = []
    for Lam, T in [(590.0, 58.0), (620.0, 78.0)]:
        for xi in [0.0, 0.5, 1.0, 3.0]:
            r_gi = run_all.eval_trackA_point(Lam, T, "NLO_noHDO", scale="ultrasoft", xi=xi)
            r_tr = run_all.eval_trackA_point(Lam, T, "NLO_trad", scale="ultrasoft", xi=xi)
            r_s = run_all.eval_trackA_point(Lam, T, "NLO_noHDO", scale="soft", xi=xi)
            gauge_rows.append(dict(Lam=Lam, T=T, xi=xi,
                                   B_GI_US=(r_gi["B_eff"] if r_gi else None),
                                   B_trad_US=(r_tr["B_eff"] if r_tr else None),
                                   B_GI_soft=(r_s["B_eff"] if r_s else None)))
    save_csv(os.path.join(DATA_DIR, "gauge_check.csv"), gauge_rows)
    summary["gauge_check"] = gauge_rows

    # [2b] 2512.05565 Eq. (15) misprint impact (both dB and propagated dTn/dalpha/d(beta/H)!)
    print("\n=== [2b] 2512.05565 Eq. (15) misprint impact ===")
    mis_rows = []
    for Lam_m, T_m in [(587.22, 56.33), (590.0, 59.42), (620.0, 78.37), (660.0, 92.02)]:
        p4_m = msbar_4d_params(Lam_m, T_m)
        p3_m = matching_3d_superren(p4_m, T_m)
        mf_m = math.sqrt(-p3_m["m3_bar_sq"])
        vf = lambda x: float(V_LO_3d(x, p3_m, "ultrasoft"))
        dvf = lambda x: float(dV_LO_dphi_3d(x, p3_m, "ultrasoft"))
        pt, vt = find_broken_minimum(vf, 0.5, 70.0, n_scan=300)
        bm = solve_bounce_O3(vf, dvf, pt, mf_m)
        g2, gp2 = p3_m["g3_bar"] ** 2, p3_m["gp3_bar"] ** 2
        dB_c = ((-17.0 + 51.0) * g2**2 + (3.0 - 5.0) * gp2**2) / (512.0 * math.pi**2)
        dB_m = float(np.trapezoid(4.0 * math.pi * bm["r"] ** 2 * dB_c * bm["phi"] ** 2 * np.log(np.maximum(np.abs(bm["phi"]), 1e-30) / p3_m["mu3"]), bm["r"]))
        B_ex = float(bm["S3"] + np.trapezoid(4.0 * math.pi * bm["r"] ** 2 * (V_NLO_3d(bm["phi"], p3_m, 0.0, "ultrasoft") + 0.5 * Z_NLO_3d(bm["phi"], p3_m, "ultrasoft") * bm["dphi"] ** 2), bm["r"]))
        mis_rows.append(dict(Lam=Lam_m, T_n=T_m, B_exact=B_ex, dB_misprint=dB_m, rel_pct=100.0 * dB_m / B_ex))
        print(f"  Lam={Lam_m:6.2f} T={T_m:5.2f}: B_exact={B_ex:.4f}, dB(Eq15-exact)={dB_m:+.4f} ({100*dB_m/B_ex:+.2f}%)")
    save_csv(os.path.join(DATA_DIR, "eq15_misprint.csv"), mis_rows)
    summary["eq15_misprint"] = mis_rows

    # [3] Clean Track A ladder with tailored fine T windows (fixes Lam=660, 700, 570 soft!)
    print("\n=== [3] Clean Track A order ladder ===")
    windows = {570.0: (30.0, 55.0, 40), 587.22: (42.0, 75.0, 36), 590.0: (45.0, 76.0, 36),
               620.0: (68.0, 86.0, 36), 660.0: (86.0, 96.0, 40), 700.0: (96.0, 105.0, 40)}
    modes = ["LO", "NLO_noHDO", "NLO_phi6_resum", "NLO_phi6_der_resum"]
    ladder = []
    for scale in ["ultrasoft", "soft"]:
        print(f"\n--- scale = {scale} ---")
        for Lam in run_all.LAMBDAS:
            tlo, thi, ns = windows[Lam]
            for mode in modes:
                r = run_all.find_Tn_trackA(Lam, mode, scale=scale, T_lo=tlo, T_hi=thi, n_scan=ns,
                                           bounce_rtol=1e-8, bounce_atol=1e-10, bounce_n_shoot=65)
                ladder.append(r)
                if r["status"] == "ok":
                    print("  Lam=%6.2f %-19s: Tn=%6.3f alpha=%.5f b/H=%7.1f Om_noUp=%.2e Om_Up=%.2e f=%.2e mt/piT=%.3f B0=%.2f B1=%+.2f" % (
                        Lam, mode, r["T_n"], r["alpha"], r["beta_H"], r["Omega_sw_noUp"], r["Omega_sw_Up"], r["f_sw_Hz"], r["mt_over_piT"], r["B0"], r["B1"]))
                else:
                    print("  Lam=%6.2f %-19s: %s (minB=%s T=%s)" % (Lam, mode, r["status"], r.get("min_B_eff"), r.get("T_min_S")))
    save_csv(os.path.join(DATA_DIR, "trackA_ladder.csv"), ladder)
    summary["trackA_ladder"] = ladder

    # [3b] Perturbative HDO breakdown at T_n(NLO_noHDO) + Green's basis xi=0 & xi=1 (2503.20016 orange band!)
    print("\n=== [3b] Perturbative HDO breakdown at T_n(NLO_noHDO) (incl. Green's basis xi=0,1) ===")
    pert_rows = []
    for Lam in [570.0, 587.22, 590.0, 620.0, 660.0]:
        ref = next((x for x in ladder if x["scale"] == "ultrasoft" and x["Lam"] == Lam and x["mode"] == "NLO_noHDO"), None)
        T_r = ref["T_n"] if (ref and ref["status"] == "ok") else ref.get("T_min_S", 39.64)
        ru = run_all.eval_trackA_point(Lam, T_r, "NLO_full_homog", scale="ultrasoft", xi=0.0)
        rs = run_all.eval_trackA_point(Lam, T_r, "NLO_full_homog", scale="soft", xi=0.0)
        rs_noc6 = run_all.eval_trackA_point(Lam, T_r, "NLO_full_homog", scale="soft", xi=0.0, include_c6_temporal=False)
        p4 = msbar_4d_params(Lam, T_r)
        p3 = matching_3d_superren(p4, T_r)
        h0 = eval_hdo_3d(p4, T_r, xi=0.0)
        h1 = eval_hdo_3d(p4, T_r, xi=1.0)
        phi0 = ru["phi_0_3d"]
        dB_c6_G1 = float(h1["c6_SM_G"] / h0["c6_SM_G"]) * ru["dB_c6_G"]
        row = dict(
            Lam=Lam, T_ref=T_r, B0_US=ru["B0"], B1_US=ru["B1"],
            B1_over_B0=ru["B1"] / ru["B0"],
            dB_c6_phys=ru["dB_c6"], dB_c6_G_xi0=ru["dB_c6_G"], dB_c6_G_xi1=dB_c6_G1,
            dB_der=ru["dB_der"], dB_hom_g_US=ru["dB_hom_g"],
            dB_hom_X0_soft=rs["dB_hom_x0"], dB_hom_X0_soft_SM=rs_noc6["dB_hom_x0"],
            dB_hom_X0_c6_finite=(rs["dB_hom_x0"] - rs_noc6["dB_hom_x0"]),
            c6_SM_phys=h0["c6_SM_phys"], c6_SM_G_xi0=h0["c6_SM_G"], c6_SM_G_xi1=h1["c6_SM_G"],
            c6_3_bar=p3["c6_3_bar_tree_rg"], c6_SM_over_c6_3b=h0["c6_SM_phys"] / p3["c6_3_bar_tree_rg"],
            alpha_K=h0["alpha_K"], alpha_K_phi0_sq=h0["alpha_K"] * phi0**2,
            aH2W2=h0["aH2W2"], aH2W2_phi0_sq=h0["aH2W2"] * phi0**2,
            aH4W02_1_SM=h0["aH4W02_1_SM"], aH4W02_1_c6=h0["aH4W02_1_c6"],
            tachyonic_ratio=(3.75 * h0["c6_SM_phys"] * phi0**4) / (-p3["m3_bar_sq"]),
            mt_over_piT=ru["mt_over_piT"], mw_over_piT=ru["mw_over_piT"],
            phi_0_3d=phi0,
        )
        pert_rows.append(row)
        print("  Lam=%6.2f T=%5.2f: B1/B0=%+.3f, dB_c6=%+7.2f (G0=%+7.2f, G1=%+7.2f), dB_der=%+.3f, dB_g=%+.4f, dB_X0=%+.4f (c6fin=%+.4f), tach=%.2fx" % (
            Lam, T_r, row["B1_over_B0"], row["dB_c6_phys"], row["dB_c6_G_xi0"], row["dB_c6_G_xi1"],
            row["dB_der"], row["dB_hom_g_US"], row["dB_hom_X0_soft"], row["dB_hom_X0_c6_finite"], row["tachyonic_ratio"]))
    save_csv(os.path.join(DATA_DIR, "trackA_pert_at_Tn.csv"), pert_rows)
    summary["trackA_pert_at_Tn"] = pert_rows

    # [4] Modified Gel'fand-Yaglom 1-loop determinants (both c6-excl and c6-incl!)
    print("\n=== [4] Modified Gel'fand-Yaglom 1-loop determinant shifts (l_max=40, rtol=1e-6) ===")
    gy_specs = [
        ("ultrasoft", 570.0, 39.64),
        ("ultrasoft", 587.22, 56.33),
        ("ultrasoft", 620.0, 78.37),
        ("ultrasoft", 660.0, 92.02),
        ("soft", 587.22, 56.54),
        ("soft", 620.0, 78.81),
    ]
    gy_rows = []
    for scale, Lam, T_r in gy_specs:
        r0 = run_gy_case(Lam, T_r, scale, inc_d6=False, inc_c6_det=False, l_max=40, rtol=1e-6)
        r_noc6 = run_gy_case(Lam, T_r, scale, inc_d6=True, inc_c6_det=False, l_max=40, rtol=1e-6)
        r_c6 = run_gy_case(Lam, T_r, scale, inc_d6=True, inc_c6_det=True, l_max=40, rtol=1e-6)
        d0, dn, dc = r0["det"], r_noc6["det"], r_c6["det"]
        d_hom = r_noc6["dB_hom_g"] + r_noc6["dB_hom_x0"]
        row = dict(
            scale=scale, Lam=Lam, T_ref=T_r, B0=r0["B0"],
            neg_lnA0=r0["neg_lnA"], C_sub_V=r0["C_sub_V"],
            d_neg_lnA_der_gauge=(r_noc6["neg_lnA"] - r0["neg_lnA"]),
            d_neg_lnA_with_c6=(r_c6["neg_lnA"] - r0["neg_lnA"]),
            dS_hom_tot=d_hom, dS_hom_g=r_noc6["dB_hom_g"], dS_hom_x0=r_noc6["dB_hom_x0"],
            dS_hom_x0_c6fin=(r_noc6["dB_hom_x0"] - r_noc6["dB_hom_x0_noc6"]),
            inhomog_der_gauge=((r_noc6["neg_lnA"] - r0["neg_lnA"]) - d_hom),
            dg_S=-(dn["ln_det_S"] - d0["ln_det_S"]),
            dg_W=-(dn["ln_det_W_x2"] - d0["ln_det_W_x2"]),
            dg_Z=-(dn["ln_det_Z"] - d0["ln_det_Z"]),
            dg_A=-(dn["ln_det_A"] - d0["ln_det_A"]),
            dg_X0=-(dn["ln_det_X0"] - d0["ln_det_X0"]),
            dg_dyn=-(dn["ln_A_dyn"] - d0["ln_A_dyn"]),
            dc6_S=-(dc["ln_det_S"] - d0["ln_det_S"]),
            dc6_W=-(dc["ln_det_W_x2"] - d0["ln_det_W_x2"]),
            dc6_Z=-(dc["ln_det_Z"] - d0["ln_det_Z"]),
            W_last=dn["W_last"], Z_last=dn["Z_last"], S_last=dn["S_last"], X0_last=dn["X0_last"],
        )
        # In soft EFT at 587.22 & 620, also check finite rational c_6 X0 contribution inside GY!
        if scale == "soft":
            r_x0sm = run_gy_case(Lam, T_r, scale, inc_d6=True, inc_c6_det=False, inc_c6_temp=False, l_max=40, rtol=1e-6)
            row["d_neg_lnA_X0_c6fin"] = r_noc6["neg_lnA"] - r_x0sm["neg_lnA"]
        gy_rows.append(row)
        print("  [%9s] Lam=%6.2f T=%5.2f: -lnA0=%+6.2f | der+g GY=%+.5f vs hom=%+.5f (inhom=%+.5f; S=%+.5f W=%+.5f Z=%+.5f A=%+.5f X0=%+.5f) | +c6 GY=%+.3f" % (
            scale, Lam, T_r, row["neg_lnA0"], row["d_neg_lnA_der_gauge"], row["dS_hom_tot"], row["inhomog_der_gauge"],
            row["dg_S"], row["dg_W"], row["dg_Z"], row["dg_A"], row["dg_X0"], row["d_neg_lnA_with_c6"]))
    save_csv(os.path.join(DATA_DIR, "trackA_GY_shifts.csv"), gy_rows)
    summary["trackA_GY_shifts"] = gy_rows

    # [4b] Propagate GY shifts (der+gauge+X0, and baseline) into full rate S_rate = 4 ln(T/H)
    print("\n=== [4b] Propagated observables with 1-loop GY prefactor (S_rate = 4 ln(T/H)) ===")
    prop_rows = []
    for gr in gy_rows:
        scale, Lam = gr["scale"], gr["Lam"]
        tlo, thi, ns = windows[Lam]
        for label, base_mode, cshift in [
            ("noHDO+GY0", "NLO_noHDO", gr["neg_lnA0"]),
            ("phi6_der_resum+GY_dg", "NLO_phi6_der_resum", gr["neg_lnA0"] + gr["d_neg_lnA_der_gauge"]),
            ("phi6_der_resum+GY_c6", "NLO_phi6_der_resum", gr["neg_lnA0"] + gr["d_neg_lnA_with_c6"]),
        ]:
            Ts = np.linspace(tlo, thi, 30)
            pts = []
            for Ts_v in Ts:
                rr = run_all.eval_trackA_point(Lam, float(Ts_v), base_mode, scale=scale, xi=0.0,
                                               bounce_rtol=1e-7, bounce_atol=1e-9, bounce_n_shoot=55)
                if rr is not None:
                    pts.append((float(Ts_v), rr["B_eff"] + cshift - run_all.target_S_full(float(Ts_v))))
            out_s = dict(scale=scale, Lam=Lam, label=label, const_neg_lnA=cshift)
            if not pts:
                out_s["status"] = "no_tunneling"
            else:
                cv = [p[1] for p in pts]
                if min(cv) > 0.0:
                    im = int(np.argmin(cv))
                    out_s.update(status="no_nuc", T_min=pts[im][0], min_S=cv[im] + run_all.target_S_full(pts[im][0]))
                else:
                    br = next(((pts[i - 1][0], pts[i][0]) for i in range(len(pts) - 1, 0, -1) if cv[i] >= 0.0 and cv[i - 1] < 0.0), None)
                    if br is None:
                        out_s.update(status="no_upper_crossing", min_S=min(cv) + run_all.target_S_full(pts[int(np.argmin(cv))][0]))
                    else:
                        def _fb(x):
                            rx = run_all.eval_trackA_point(Lam, x, base_mode, scale=scale, xi=0.0)
                            return 1e6 if rx is None else (rx["B_eff"] + cshift - run_all.target_S_full(x))
                        if _fb(br[0]) * _fb(br[1]) > 0.0:
                            out_s["status"] = "no_nuc_exact"
                        else:
                            Tn_s = float(brentq(_fb, br[0], br[1], xtol=1e-3))
                            dT = 0.05
                            r_0 = run_all.eval_trackA_point(Lam, Tn_s, base_mode, scale=scale, xi=0.0)
                            r_p = run_all.eval_trackA_point(Lam, Tn_s + dT, base_mode, scale=scale, xi=0.0)
                            r_m = run_all.eval_trackA_point(Lam, Tn_s - dT, base_mode, scale=scale, xi=0.0)
                            bH = Tn_s * (r_p["B_eff"] - r_m["B_eff"]) / (2.0 * dT)
                            dVdT = (r_p["V4d_min"] - r_m["V4d_min"]) / (2.0 * dT)
                            rho = (math.pi**2 * G_STAR / 30.0) * Tn_s**4
                            alp = (-r_0["V4d_min"] + 0.25 * Tn_s * dVdT) / rho
                            gwd = run_all.gw_sound_wave(alp, bH, Tn_s, v_w=run_all.V_W)
                            out_s.update(status="ok", T_n=Tn_s, alpha=alp, beta_H=bH,
                                         S_target=run_all.target_S_full(Tn_s), **gwd)
            prop_rows.append(out_s)
            if out_s["status"] == "ok":
                print("  [%9s] Lam=%6.2f %-22s: Tn=%6.3f alpha=%.5f b/H=%7.1f Om_noUp=%.2e Om_Up=%.2e f=%.2e" % (
                    scale, Lam, label, out_s["T_n"], out_s["alpha"], out_s["beta_H"], out_s["Omega_sw_noUp"], out_s["Omega_sw_Up"], out_s["f_sw_Hz"]))
            else:
                print("  [%9s] Lam=%6.2f %-22s: %s (minS=%s)" % (scale, Lam, label, out_s["status"], out_s.get("min_S")))
    save_csv(os.path.join(DATA_DIR, "trackA_GY_propagated.csv"), prop_rows)
    summary["trackA_GY_propagated"] = prop_rows

    # [6] High-T limit check: Track B ('2pi_nlo_plus_hG') -> Track A 1-loop as m/(pi T) -> 0
    print("\n=== [6] High-T limit check: Track B -> 1-loop high-T ===")
    ht_rows = []
    p4_ref = msbar_4d_params(700.0, 200.0)
    for T_ht in [150.0, 300.0, 600.0, 1200.0]:
        p4_t = dict(p4_ref, mu_bar=T_ht)
        phi = 40.0
        vB = float(V_eff_trackB(phi, p4_t, T_ht, scheme="2pi_nlo_plus_hG"))
        Lb = 2.0 * math.log(p4_t["mu_bar"] / T_ht) - 2.0 * (math.log(4.0 * math.pi) - 0.5772156649015329)
        Lf = Lb + 4.0 * math.log(2.0)
        g2, gp2, yt2, lam, m2, c6 = p4_t["g2"], p4_t["gp2"], p4_t["yt2"], p4_t["lam"], p4_t["m2"], p4_t["c6"]
        Pi_SM = (T_ht**2 / 16.0) * (3 * g2 + gp2 + 4 * yt2 + 8 * lam)
        m3_1L = -m2 + Pi_SM
        lam_1L = lam + T_ht**2 * c6
        mW, mZ = 0.5 * math.sqrt(g2) * phi, 0.5 * math.sqrt(g2 + gp2) * phi
        mD2, mDp2 = g2 * T_ht**2 * 11.0 / 6.0, gp2 * T_ht**2 * 11.0 / 6.0
        a11, a22, a12 = mD2 + 0.25 * g2 * phi**2, mDp2 + 0.25 * gp2 * phi**2, -0.25 * math.sqrt(g2 * gp2) * phi**2
        tr, df = 0.5 * (a11 + a22), 0.5 * (a11 - a22)
        rad = math.sqrt(df**2 + a12**2)
        mWL, mZL, mAL = math.sqrt(a11), math.sqrt(tr + rad), math.sqrt(tr - rad)
        mh2_t = -m2 + 3 * lam * phi**2 + 3.75 * c6 * phi**4 + Pi_SM + 3 * c6 * T_ht**2 * phi**2
        mG2_t = -m2 + lam * phi**2 + 0.75 * c6 * phi**4 + Pi_SM + c6 * T_ht**2 * phi**2
        m02_t = -m2 + Pi_SM
        v_ht_log = (1.0 / (64.0 * math.pi**2)) * (
            6.0 * (0.25 * g2 * phi**2) ** 2 * (-Lb + 2.0 / 3.0)
            + 3.0 * (0.25 * (g2 + gp2) * phi**2) ** 2 * (-Lb + 2.0 / 3.0)
            - 12.0 * (0.5 * yt2 * phi**2) ** 2 * (-Lf)
            + (mh2_t**2 - m02_t**2) * (-Lb)
            + 3.0 * (mG2_t**2 - m02_t**2) * (-Lb)
            + (2.0 * (a11**2 - mD2**2) + (tr + rad) ** 2 - mD2**2 + (tr - rad) ** 2 - mDp2**2) * (-Lb)
        )
        v_ht_cub = -(T_ht / (12.0 * math.pi)) * (
            4 * mW**3 + 2 * mZ**3 + 2 * mWL**3 + mZL**3 + mAL**3 - 3 * mD2**1.5 - mDp2**1.5
            + max(mh2_t, 0.0) ** 1.5 + 3 * max(mG2_t, 0.0) ** 1.5 - 4 * max(m02_t, 0.0) ** 1.5
        )
        v_ht = 0.5 * m3_1L * phi**2 + 0.25 * lam_1L * phi**4 + 0.125 * c6 * phi**6 + v_ht_cub + v_ht_log
        rel = abs(vB - v_ht) / max(abs(vB), 1e-30)
        mt_piT = (math.sqrt(yt2 / 2.0) * phi) / (math.pi * T_ht)
        ht_rows.append(dict(T=T_ht, phi=phi, mt_over_piT=mt_piT, V_trackB=vB, V_highT_1L=v_ht, rel_err=rel))
        print(f"  T={T_ht:6.1f} (mt/piT={mt_piT:.4f}): V_B={vB:.6e}, V_HT={v_ht:.6e}, rel_err={rel:.3e}")
    save_csv(os.path.join(DATA_DIR, "trackB_highT_check.csv"), ht_rows)
    summary["trackB_highT_check"] = ht_rows

    # [7] Scale sensitivity (mu_bar = T vs pi*T) & 4D pole sensitivity (1-loop vs tree)
    print("\n=== [7] Scale (mu_bar = T vs pi*T) & 4D-pole sensitivity ===")
    sens_rows = []
    for Lam in [587.22, 620.0, 660.0]:
        tlo, thi, ns = windows[Lam]
        for mu_fac, use_1l in [(1.0, True), (math.pi, True), (1.0, False)]:
            r_no = run_all.find_Tn_trackA(Lam, "NLO_noHDO", scale="ultrasoft", mu_fac=mu_fac, use_1loop_pole=use_1l, T_lo=tlo - 8, T_hi=thi + 8, n_scan=36)
            r_p6 = run_all.find_Tn_trackA(Lam, "NLO_phi6_resum", scale="ultrasoft", mu_fac=mu_fac, use_1loop_pole=use_1l, T_lo=tlo - 8, T_hi=thi + 8, n_scan=36)
            sens_rows.append(dict(Lam=Lam, mu_fac=round(mu_fac, 4), use_1loop_pole=use_1l,
                                  status_no=r_no["status"], Tn_noHDO=r_no.get("T_n"), alpha_noHDO=r_no.get("alpha"), bH_noHDO=r_no.get("beta_H"),
                                  status_p6=r_p6["status"], Tn_p6=r_p6.get("T_n"), alpha_p6=r_p6.get("alpha"), bH_p6=r_p6.get("beta_H")))
            print(f"  Lam={Lam:6.2f} mu={mu_fac:.2f}T 1L={use_1l}: noHDO Tn={r_no.get('T_n')} a={r_no.get('alpha')}, p6 Tn={r_p6.get('T_n')} a={r_p6.get('alpha')}")
    save_csv(os.path.join(DATA_DIR, "scale_sensitivity.csv"), sens_rows)
    summary["scale_sensitivity"] = sens_rows

    # [8] Convergence tables (running ONE size beyond production!)
    print("\n=== [8] Convergence tables ===")
    conv_bounce = []
    for label, rtol, atol, rmax in [
        ("coarse", 1e-6, 1e-8, 50.0),
        ("med", 1e-8, 1e-10, 80.0),
        ("prod", 1e-9, 1e-11, 100.0),
        ("fine(+1)", 1e-11, 1e-13, 150.0),
    ]:
        rb = run_all.eval_trackA_point(620.0, 78.37, "NLO_phi6_der_pert", scale="ultrasoft",
                                       bounce_rtol=rtol, bounce_atol=atol, bounce_rmax=rmax)
        conv_bounce.append(dict(level=label, rtol=rtol, atol=atol, rmax=rmax,
                                B0=rb["B0"], B1=rb["B1"], B_eff=rb["B_eff"],
                                dB_c6=rb["dB_c6"], dB_der=rb["dB_der"], virial=rb["virial"]))
        print(f"  Bounce {label:8s}: B0={rb['B0']:.8f}, B1={rb['B1']:.8f}, dB_c6={rb['dB_c6']:.6f}, dB_der={rb['dB_der']:.6f}, vir={rb['virial']:.2e}")
    save_csv(os.path.join(DATA_DIR, "conv_bounce.csv"), conv_bounce)

    conv_dT = []
    Tn_c = 78.37
    r0_c = run_all.eval_trackA_point(620.0, Tn_c, "NLO_noHDO", scale="ultrasoft")
    rho_c = (math.pi**2 * G_STAR / 30.0) * Tn_c**4
    for dT_c in [0.2, 0.1, 0.05, 0.025]:
        rp = run_all.eval_trackA_point(620.0, Tn_c + dT_c, "NLO_noHDO", scale="ultrasoft")
        rm = run_all.eval_trackA_point(620.0, Tn_c - dT_c, "NLO_noHDO", scale="ultrasoft")
        bH_c = Tn_c * (rp["B_eff"] - rm["B_eff"]) / (2.0 * dT_c)
        dVdT_c = (rp["V4d_min"] - rm["V4d_min"]) / (2.0 * dT_c)
        alp_c = (-r0_c["V4d_min"] + 0.25 * Tn_c * dVdT_c) / rho_c
        conv_dT.append(dict(dT_GeV=dT_c, T_n=Tn_c, beta_H=bH_c, alpha=alp_c))
        print(f"  dT={dT_c:.3f}: beta/H={bH_c:.4f}, alpha={alp_c:.6f}")
    save_csv(os.path.join(DATA_DIR, "conv_dT.csv"), conv_dT)

    conv_gy = []
    for label, lmax, gtol, rmax_f, rmin_f in [
        ("l25", 25, 1e-5, 1.15, 2e-3),
        ("l40(prod)", 40, 1e-6, 1.2, 1e-3),
        ("l65(+1)", 65, 1e-7, 1.4, 5e-4),
    ]:
        r0 = run_gy_case(620.0, 78.81, "soft", inc_d6=False, inc_c6_det=False, l_max=lmax, rtol=gtol, rmax_fac=rmax_f, rmin_fac=rmin_f)
        r1 = run_gy_case(620.0, 78.81, "soft", inc_d6=True, inc_c6_det=False, l_max=lmax, rtol=gtol, rmax_fac=rmax_f, rmin_fac=rmin_f)
        conv_gy.append(dict(
            level=label, l_max=lmax, rtol=gtol, rmax_fac=rmax_f, rmin_fac=rmin_f,
            neg_lnA0=r0["neg_lnA"], neg_lnA_dg=r1["neg_lnA"], d_neg_lnA_dg=(r1["neg_lnA"] - r0["neg_lnA"]),
            W_last=r1["det"]["W_last"], Z_last=r1["det"]["Z_last"], S_last=r1["det"]["S_last"], X0_last=r1["det"]["X0_last"],
        ))
        print(f"  GY {label:9s}: -lnA0={r0['neg_lnA']:+.5f}, d(-lnA)_dg={r1['neg_lnA']-r0['neg_lnA']:+.6f}, last(S,W,Z,X0)=({r1['det']['S_last']:.1e},{r1['det']['W_last']:.1e},{r1['det']['Z_last']:.1e},{r1['det']['X0_last']:.1e})")
    save_csv(os.path.join(DATA_DIR, "conv_gy.csv"), conv_gy)

    summary["conv_bounce"] = conv_bounce
    summary["conv_dT"] = conv_dT
    summary["conv_gy"] = conv_gy
    summary["runtime_sec"] = round(time.time() - t0, 2)
    with open(os.path.join(DATA_DIR, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\n=== ALL DONE in {summary['runtime_sec']:.1f} s ===")


if __name__ == "__main__":
    main()
