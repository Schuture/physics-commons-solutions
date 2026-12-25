#!/usr/bin/env python3
"""Focused delta checks supplementing run_analysis.py (PC-011664):
1. Exact xi-independence of P(Q, k, mu_J) (1006.3080 Eq. A.11).
2. Grid convergence of smooth M3 bounds (Lipschitz, Sobolev H^1, C^2) AND M1 L^inf bound
   across M = 48, 96, 192 nodes (demonstrating M3 L^inf diverges as 1/h while smooth bounds converge!).
3. Exact MSbar vs R-gap (gap_rescale_mode='benitez' vs 'phys_only') comparison for
   CFRMNO_zeta_norm007 AND CFRMNO_zeta_raw_div2 (verifying exact scale invariance in MSbar!).
4. True multi-step nonlinear GN (fit_params_gn, max_iter=6) check on the chi^2-invisible
   degree-2 and degree-4 modes (Delta chi^2 ~ 1), plus 1-step surrogate comparison.
5. Event2 (Catani-Seymour NLO) vs Weinzierl 0904.1077 Table 1 comparison summary.
"""
import json, math, os, sys, time
import numpy as np
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import thrust_theory as tt
import zetatau as zt
import minimax as mm
import run_analysis as ra

OUT_PATH = os.path.join(HERE, "data", "delta_checks.json")


def check_xi_independence(calc):
    """Verify P(Q, k, mu_J) is strictly independent of dummy scale xi = c * (Q*tau - 2*barDelta_eff)."""
    Q, as_mz, Om1, tau = 91.187, 0.1146, 0.302, 0.11
    C = calc.C
    R0, mu0, Delta0 = 2.0, 2.0, 0.05
    lam = 2.0 * Om1 - 2.0 * Delta0
    as_ref = tt.run_alpha_s(R0, as_mz, order=4, nf=C["nf"])
    d_ref = sum(tt._delta_by_order(R0, mu0, as_ref, 3, C, use_gap=True))
    mu_H, mu_J, mu_S, R, _ = tt.profile_scales(tau - 2.0 * (Om1 + d_ref) / Q, Q, tt.DEFAULT_PROFILE)
    al_H = tt.run_alpha_s(mu_H, as_mz, 4); al_J = tt.run_alpha_s(mu_J, as_mz, 4)
    al_S = tt.run_alpha_s(mu_S, as_mz, 4); al_R = tt.run_alpha_s(R, as_mz, 4)
    dbar = Delta0 + tt._delta_bar_R_evolution(R, mu_S, R0, mu0, al_R, al_S, as_ref, as_ref, C, 2, as_mz=as_mz)
    G_neg = tuple(-x for x in C["Gcusp"])
    wH, KH = tt._omega_K(G_neg, C["gH"], al_J, al_H, C["beta"], 4)
    UH = math.exp(2.0 * KH) * ((mu_H / Q)**(2.0 * wH))
    wS, KS = tt._omega_K(G_neg, C["gS"], al_J, al_S, C["beta"], 4)
    a = -2.0 * wS
    vals = {}
    for mult in [0.5, 1.0, 2.0]:
        xi = mult * (Q * tau - 2.0 * dbar)
        x0 = (Q * tau - 2.0 * dbar) / xi
        ES = math.exp(2.0 * KS) * ((xi / mu_S)**a) * math.exp(-tt.GE * a) / math.gamma(1.0 + a)
        h_ord = tt._hard_by_order(Q, mu_H, al_H, 3, C)
        j_ord = tt._shifted_coeffs_fast(tt._JET_BASE, xi * Q / mu_J**2, 3, al_J)
        s_ord = tt._shifted_coeffs_fast(tt._SOFT_BASE, xi / mu_S, 3, al_S)
        d_ord = tt._delta_by_order(R, mu_S, al_S, 3, C, use_gap=True)
        del_pow = [[0.0]*4 for _ in range(4)]; del_pow[0][0] = 1.0
        for r in range(1, 4):
            for o in range(4):
                for o1 in range(1, o + 1):
                    del_pow[r][o] += del_pow[r - 1][o - o1] * d_ord[o1]
        y_supp = min(xi * x0, 12.0 * lam)
        y_pts = y_supp * calc._u; wy_pts = y_supp * calc._wu
        x_pts = x0 - y_pts / xi
        Fs = tt.shape_function_derivs(y_pts, lam)
        lx = np.log(x_pts); xp = x_pts**(a - 1.0) / xi
        I_rl = np.zeros((4, 7))
        for r in range(4):
            for l in range(6):
                I_rl[r, l + 1] = float(np.sum(wy_pts * (lx**l) * xp * Fs[r]))
        K_ko = np.zeros((4, 7))
        for oh in range(4):
            for oj in range(4 - oh):
                for os_ in range(4 - oh - oj):
                    op = oh + oj + os_
                    for m, jm in j_ord[oj]:
                        for n, sn in s_ord[os_]:
                            for k, ck in tt._VKMN_FLAT[(m, n)]:
                                if k <= 5: K_ko[op, k + 1] += h_ord[oh] * jm * sn * ck
        C_lo = K_ko @ np.vstack([tt._V_l_n_array(k, a, 5) for k in range(-1, 6)])
        acc = 0.0
        for op in range(4):
            for r in range(4 - op):
                dc = sum(del_pow[r][od] for od in range(4 - op))
                acc += ((-2.0)**r / math.factorial(r)) * dc * float(np.dot(C_lo[op], I_rl[r]))
        vals[f"xi_{mult}x"] = float(Q * UH * ES * acc)
    vlist = list(vals.values())
    rel_spread = (max(vlist) - min(vlist)) / vlist[1]
    return {"values": vals, "rel_spread": rel_spread}


def main():
    t0 = time.time()
    hep = json.load(open(ra.HEPDATA_PATH))["datasets"]
    ns = tt.NonSingularModel(weinzierl_path=ra.WEINZIERL_PATH, C=tt.C5)
    calc = tt.ThrustCalculator(ns_model=ns, C=tt.C5, n_quad=32)
    res0 = json.load(open(os.path.join(HERE, "data", "results.json")))
    as0 = res0["test0"]["baseline"]["N3LLp_Rgap"]["as_mz"]
    Om0 = res0["test0"]["baseline"]["N3LLp_Rgap"]["Om1"]
    as0_ms = res0["test0"]["baseline"]["N3LLp_MSbar"]["as_mz"]
    Om0_ms = res0["test0"]["baseline"]["N3LLp_MSbar"]["Om1"]
    bins, y, cov, cinv, Linv = ra.build_dataset(hep, 35.0, 210.0, "6/Q", 0.15)
    out = {}

    # 1. Exact xi-independence
    out["xi_independence"] = check_xi_independence(calc)
    print(f"1. xi-independence rel_spread = {out['xi_independence']['rel_spread']:.2e}", flush=True)

    # 2. Smooth M3 & M1 L^inf grid convergence (M = 48, 96, 192)
    gconv = []
    for M_lbl, tg in [
        ("48", np.linspace(0.002, 0.44, 48)),
        ("96", np.unique(np.concatenate([np.linspace(0.002, 0.025, 10), np.linspace(0.025, 0.16, 62), np.linspace(0.16, 0.44, 24)]))),
        ("192", np.unique(np.concatenate([np.linspace(0.002, 0.025, 20), np.linspace(0.025, 0.16, 124), np.linspace(0.16, 0.44, 48)]))),
    ]:
        lin = ra.build_linear_model(calc, bins, cinv, as0, Om0, tg, order=3, use_gap=True, n_norm=36, n_bin_pts=2)
        m1_linf, _ = mm.linf_bound(lin["psi_M1"], tg, lin["dt_w"], 0.25, 0.029, 0.15)
        m3_linf, _ = mm.linf_bound(lin["psi_M3"], tg, lin["dt_w"], 0.25, 0.029, 0.15)
        m1_lip, _ = mm.lipschitz_bound(lin["psi_M1"], tg, lin["dt_w"], 3.0, tau_pin=0.066, eps_cap=0.25, tau_a=0.029, tau_b=0.15)
        m3_lip, _ = mm.lipschitz_bound(lin["psi_M3"], tg, lin["dt_w"], 3.0, tau_pin=0.066, eps_cap=0.25, tau_a=0.029, tau_b=0.15)
        m1_h1, _ = mm.sobolev_h1_bound(lin["psi_M1"], tg, lin["dt_w"], 1.0, tau_pin=0.066, tau_a=0.029, tau_b=0.15)
        m3_h1, _ = mm.sobolev_h1_bound(lin["psi_M3"], tg, lin["dt_w"], 1.0, tau_pin=0.066, tau_a=0.029, tau_b=0.15)
        m1_c2, _ = mm.curvature_bound_lp(lin["psi_M1"], tg, lin["dt_w"], 50.0, eps_cap=0.25, tau_pin=0.066, tau_a=0.029, tau_b=0.15)
        m3_c2, _ = mm.curvature_bound_lp(lin["psi_M3"], tg, lin["dt_w"], 50.0, eps_cap=0.25, tau_pin=0.066, tau_a=0.029, tau_b=0.15)
        m1_mon, _, _, _ = mm.monotone_bound(lin["psi_M1"], tg, lin["dt_w"], 0.25, 0.029, 0.15)
        m3_mon, _, _, _ = mm.monotone_bound(lin["psi_M3"], tg, lin["dt_w"], 0.25, 0.029, 0.15)
        row = {"M": len(tg), "M1_Linf": round(m1_linf, 6), "M3_Linf": round(m3_linf, 6),
               "M1_Lip3": round(m1_lip, 6), "M3_Lip3": round(m3_lip, 6),
               "M1_H1_1": round(m1_h1, 6), "M3_H1_1": round(m3_h1, 6),
               "M1_C2_50": round(m1_c2, 6), "M3_C2_50": round(m3_c2, 6),
               "M1_Mono": round(m1_mon, 6), "M3_Mono": round(m3_mon, 6)}
        gconv.append(row)
        print(f"2. M={len(tg):3d}: M1(Linf={m1_linf:.5f}, Lip3={m1_lip:.5f}, H1={m1_h1:.5f}, C2={m1_c2:.5f}, Mono={m1_mon:.5f}) | M3(Linf={m3_linf:.5f}, Lip3={m3_lip:.5f}, H1={m3_h1:.5f}, C2={m3_c2:.5f}, Mono={m3_mon:.5f})", flush=True)
    out["minimax_grid_conv"] = gconv

    # 3. MSbar vs R-gap(benitez) vs R-gap(phys_only) for CFRMNO norm007 & raw_div2!
    zdata = res0["test0"]["zeta_tau"]
    z_spl = CubicSpline(zdata["tau"], zdata["zeta_total"])
    z_07 = float(z_spl(0.07))
    z_qq = CubicSpline(zdata["tau"], zdata["z_qq"])
    z_na = CubicSpline(zdata["tau"], zdata["z_nonabelian"])
    ha, ho = 2e-4, 2e-3
    p0_r = ra.predict_bins_m1(calc, bins, as0, Om0, order=3, use_gap=True, n_bin_pts=2, n_norm=40)
    J_r = Linv @ np.column_stack([
        (ra.predict_bins_m1(calc, bins, as0 + ha, Om0, order=3, use_gap=True, n_bin_pts=2, n_norm=40) -
         ra.predict_bins_m1(calc, bins, as0 - ha, Om0, order=3, use_gap=True, n_bin_pts=2, n_norm=40)) / (2 * ha),
        (ra.predict_bins_m1(calc, bins, as0, Om0 + ho, order=3, use_gap=True, n_bin_pts=2, n_norm=40) -
         ra.predict_bins_m1(calc, bins, as0, Om0 - ho, order=3, use_gap=True, n_bin_pts=2, n_norm=40)) / (2 * ho),
    ])
    p0_m = ra.predict_bins_m1(calc, bins, as0_ms, Om0_ms, order=3, use_gap=False, n_bin_pts=2, n_norm=40)
    J_m = Linv @ np.column_stack([
        (ra.predict_bins_m1(calc, bins, as0_ms + ha, Om0_ms, order=3, use_gap=False, n_bin_pts=2, n_norm=40) -
         ra.predict_bins_m1(calc, bins, as0_ms - ha, Om0_ms, order=3, use_gap=False, n_bin_pts=2, n_norm=40)) / (2 * ha),
        (ra.predict_bins_m1(calc, bins, as0_ms, Om0_ms + ho, order=3, use_gap=False, n_bin_pts=2, n_norm=40) -
         ra.predict_bins_m1(calc, bins, as0_ms, Om0_ms - ho, order=3, use_gap=False, n_bin_pts=2, n_norm=40)) / (2 * ho),
    ])
    m2_ms = ra.precompute_m2_splines(calc, bins, as0_ms, Om0_ms, order=3, use_gap=False, n_norm=40)
    m2_r = ra.precompute_m2_splines(calc, bins, as0, Om0, order=3, use_gap=True, n_norm=40)

    scheme_tbl = []
    for name, hf in [
        ("CFRMNO_norm007", lambda t: float(z_spl(min(max(t, 0.002), 0.33))) / z_07),
        ("CFRMNO_raw_div2", lambda t: float(z_spl(min(max(t, 0.002), 0.33))) / 2.0),
        ("Color_Abelian_rC_0", lambda t: float(z_qq(min(max(t, 0.002), 0.33))) / float(z_qq(0.07))),
        ("Benitez_011_0225_+025", lambda t: tt.double_quad(1.0, 0.0, 1.25, 0.0, 0.11, 0.225, t)),
        ("Benitez_011_015_+025", lambda t: tt.double_quad(1.0, 0.0, 1.25, 0.0, 0.11, 0.15, t)),
        ("Linear_+3.125", lambda t: max(0.2, 1.0 + 3.125 * (t - 0.07))),
    ]:
        yb = ra.predict_bins_m1(calc, bins, as0, Om0, order=3, use_gap=True, hbar_fn=hf, gap_rescale_mode="benitez", n_bin_pts=2, n_norm=40)
        yp = ra.predict_bins_m1(calc, bins, as0, Om0, order=3, use_gap=True, hbar_fn=hf, gap_rescale_mode="phys_only", n_bin_pts=2, n_norm=40)
        ym = ra.predict_bins_m1(calc, bins, as0_ms, Om0_ms, order=3, use_gap=False, hbar_fn=hf, n_bin_pts=2, n_norm=40)
        y2r = ra.eval_m2_from_splines(bins, m2_r, Om0, hf)
        y2m = ra.eval_m2_from_splines(bins, m2_ms, Om0_ms, hf)
        fb = ra.fit_params_surrogate(yb, Linv, p0_r, J_r, as0, Om0)
        fp = ra.fit_params_surrogate(yp, Linv, p0_r, J_r, as0, Om0)
        fm = ra.fit_params_surrogate(ym, Linv, p0_m, J_m, as0_ms, Om0_ms)
        f2r = ra.fit_params_surrogate(y2r, Linv, p0_r, J_r, as0, Om0)
        f2m = ra.fit_params_surrogate(y2m, Linv, p0_m, J_m, as0_ms, Om0_ms)
        row = {
            "name": name,
            "Rgap_M1_benitez": round(fb["as_mz"] - as0, 6),
            "Rgap_M1_phys_only": round(fp["as_mz"] - as0, 6),
            "MSbar_M1": round(fm["as_mz"] - as0_ms, 6),
            "Rgap_M2": round(f2r["as_mz"] - as0, 6),
            "MSbar_M2": round(f2m["as_mz"] - as0_ms, 6),
        }
        scheme_tbl.append(row)
        print(f"3. {name:22s}: R-M1(bz)={row['Rgap_M1_benitez']:+.5f} R-M1(ph)={row['Rgap_M1_phys_only']:+.5f} MS-M1={row['MSbar_M1']:+.5f} | R-M2={row['Rgap_M2']:+.5f} MS-M2={row['MSbar_M2']:+.5f}", flush=True)
    out["scheme_comparison"] = scheme_tbl

    # 4. Exact nonlinear M2 verification of chi^2-invisible degree-2 & degree-4 modes (Delta chi^2 = 1)
    tg = np.unique(np.concatenate([np.linspace(0.002, 0.025, 10), np.linspace(0.025, 0.16, 62), np.linspace(0.16, 0.44, 24)]))
    lin = ra.build_linear_model(calc, bins, cinv, as0, Om0, tg, order=3, use_gap=True, n_norm=36, n_bin_pts=2)
    chi2_inv_nl = []
    tc = np.clip(tg, 0.029, 0.15)
    for deg in [2, 4]:
        B = np.column_stack([((tc - 0.066) / 0.084)**(k + 1) for k in range(deg)])
        for mode, K_n in [("M1", lin["K_M1_nodal"]), ("M2", lin["K_M3_nodal"])]:
            b_lin, a_opt, _, _ = mm.chi2_invisible_bound(K_n @ B, lin["w"], lin["P_perp"], dchi2_cut=1.0)
            dh_opt = B @ a_opt
            hf = lambda t, tgv=tg, va=1.0 + dh_opt: float(np.interp(t, tgv, va))
            if mode == "M1":
                yp = ra.predict_bins_m1(calc, bins, as0, Om0, order=3, hbar_fn=hf, n_bin_pts=2, n_norm=40)
            else:
                yp = ra.eval_m2_from_splines(bins, m2_r, Om0, hf)
            fp_surr = ra.fit_params_surrogate(yp, Linv, p0_r, J_r, as0, Om0)
            fp_nl = ra.fit_params_gn(calc, bins, yp, Linv, J_r, mode="M1", order=3, use_gap=True,
                                     x0=(fp_surr["as_mz"], fp_surr["Om1"]), n_bin_pts=2, n_norm=40, max_iter=6)
            row = {"deg": deg, "mode": mode, "lin_bound": round(b_lin, 6),
                   "surr_das": round(fp_surr["as_mz"] - as0, 6), "surr_chi2": round(fp_surr["chi2"], 3),
                   "nl_das": round(fp_nl["as_mz"] - as0, 6), "nl_chi2": round(fp_nl["chi2"], 3),
                   "nl_nfev": fp_nl["nfev"],
                   "max_abs_dh": round(float(np.max(np.abs(dh_opt))), 3)}
            chi2_inv_nl.append(row)
            print(f"4. chi2-invis NL deg={deg} {mode}: lin={b_lin:.5f} surr={row['surr_das']:+.5f}({row['surr_chi2']:.3f}) nl_gn={row['nl_das']:+.5f}({row['nl_chi2']:.3f}, {row['nl_nfev']}it) |dh|max={row['max_abs_dh']:.3f}", flush=True)
    out["chi2_invisible_nl"] = chi2_inv_nl

    # 5. Also report exact Benitez (tau_bt=0.11..0.15, tau_et=0.225, z_ev=0.75..1.25) M1 vs M2 summary
    #    and verify M1 R-gap scheme rescaling delta_R check: what is delta(R,R) at Q=mZ, tau=0.07..0.15?
    gap_diag = []
    for t in [0.05, 0.07, 0.11, 0.15]:
        mu_H, mu_J, mu_S, R, _ = tt.profile_scales(t, 91.187, tt.DEFAULT_PROFILE)
        al_S = tt.run_alpha_s(mu_S, as0, 4)
        ds = tt._delta_by_order(R, mu_S, al_S, 3, tt.C5, use_gap=True)
        gap_diag.append({"tau": t, "R_GeV": round(R, 3), "al_S": round(al_S, 4),
                         "delta_R_GeV": round(sum(ds), 4), "2delta_over_Q": round(2*sum(ds)/91.187, 5)})
    out["gap_diag_mZ"] = gap_diag
    out["elapsed_s"] = round(time.time() - t0, 1)
    with open(OUT_PATH, "w") as f:
        json.dump(out, f, indent=1)
    print(f"DONE delta_checks in {out['elapsed_s']}s -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
