"""Numerical checks and literature comparisons for PC-013799.

Checks:
1. Analytic & symmetry identities (I_kc(1), photoproduction limit, C_MS - C_jet,
   c_fid(1,2,3) vs 2609.02280, A=1 => R_eA=1, Delta_phi -> 2pi-Delta_phi,
   positivity |h^0(q)| <= G^0(q) and h^0/G^0 -> +1, Woods-Saxon normalization).
2. Numerical convergence tables (running one size beyond quoted values!):
   - Ogata DE Hankel quadrature (N, h)
   - kc-rcBK grid (N_r, N_theta, dY)
   - Delta phi grid N_phi
3. Benchmark calibration 1: arXiv:2308.00022 Figs. 2 & 3 (dN^(0), v2, R_eA for LO,
   Sudakov-only, and NLO-full at A^{1/3}=6 and A^{1/3}=1..6).
4. Benchmark calibration 2: arXiv:2609.03434 Fig. 8 (CP-eA.pdf) away-side RMS widths
   for ep and eAu at E_e=20, E_{p/A} = 250, 1000, 25000 GeV.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from cgc_core import (
    C0,
    CF,
    NC,
    CiBKDipole,
    C_MS_dihadron_L,
    I_kc_2308,
    build_sudakov_interp,
    c_fid_2609,
    compute_qt_spectrum,
    dphi_from_qt_spectrum,
    extract_away_side_metrics,
    f1_f2_dijet_L,
    f1_f2_dijet_T,
    ogata_hankel,
    precompute_ogata,
    qs2_from_N,
    solve_kc_rcbk,
    woods_saxon_au_profiles,
    ww_from_mv_fn,
    ww_interpolator_from_N,
)


def check_identities_and_positivity(dip: CiBKDipole) -> dict:
    res = {}
    # 1. I_kc(1) = 2 pi^2 / 27
    ik1 = I_kc_2308(1.0)
    ik1_ex = 2.0 * math.pi * math.pi / 27.0
    res["I_kc_1"] = {"num": ik1, "exact": ik1_ex, "abs_err": abs(ik1 - ik1_ex)}

    # 2. Photoproduction limit of f1^T(chi->0, z1=0.5, R=0.4) vs 2308.00022 Eq. (S26)
    xc_xf = 1.0 / (math.e * C0 * C0)
    f1T_0, _ = f1_f2_dijet_T(1e-4, 0.5, 0.4, xc_xf)
    rk = math.log(xc_xf) ** 2 + 2.0 * math.log(xc_xf) - I_kc_2308(math.sqrt(xc_xf))
    fA1_0 = 9.5 - 7.0 * math.pi ** 2 / 6.0 - 1.5 * math.log(0.25 * 0.16) + 0.5 - math.log(0.5) ** 2 + rk
    # -2 chi^2 f_B1 -> -2 / (4 (z1^2 + z2^2)) = -1.0 at z1=z2=0.5
    f1T_exact = fA1_0 + 1.5 * math.log(0.5) - 1.0
    res["photoprod_f1T"] = {"num": f1T_0, "exact": f1T_exact, "abs_err": abs(f1T_0 - f1T_exact)}

    # 3. C_MS^L - C_jet^L(R=0.4) = C_F (-6 + 2 pi^2/3 + 3/2 ln R^2)
    f1L, f2L = f1_f2_dijet_L(0.25, 0.5, 0.4, xc_xf)
    c_jet = 0.5 * NC * f1L + 0.5 / NC * f2L
    c_ms = C_MS_dihadron_L(0.25, 0.5, xc_xf)
    diff_ex = CF * (-6.0 + 2.0 * math.pi ** 2 / 3.0 + 1.5 * math.log(0.4 * 0.4))
    res["CMS_minus_Cjet_L"] = {"num": c_ms - c_jet, "exact": diff_ex, "abs_err": abs((c_ms - c_jet) - diff_ex)}

    # 4. c_fid(Delta eta = 1, 2, 3) vs arXiv:2609.02280 (1.27, -0.431, -1.73)
    res["c_fid_2609"] = {
        str(de): {"val": c_fid_2609(de), "ref": ref}
        for de, ref in [(1.0, 1.27), (2.0, -0.431), (3.0, -1.73)]
    }

    # 5. WW TMD positivity |h^0(q)| <= G^0(q) and large-qT limit h^0/G^0 -> +1
    knots0, w0 = precompute_ogata(0, N=600, h=0.015)
    knots2, w2 = precompute_ogata(2, N=600, h=0.015)
    q_chk = np.array([0.2, 0.5, 1.0, 2.0, 4.0, 6.0])
    ww_p = dip.build_ww_interpolator(1e-3, c_nuc=1.0)
    G_q = ogata_hankel(lambda r: ww_p(r)[0], q_chk, knots0, w0)
    h_q = -ogata_hankel(lambda r: ww_p(r)[1], q_chk, knots2, w2)
    rat = (h_q / G_q).tolist()
    res["ww_positivity_ciBK_1e3"] = {
        "q": q_chk.tolist(),
        "G0": G_q.tolist(),
        "h0_over_G0": rat,
        "all_bounded_le_1": bool(np.all(np.abs(h_q / G_q) <= 1.0 + 1e-4)),
    }

    # 6. Analytic MV Hankel check: G^0(q) at q=1.0, 2.0 vs large-q analytic tail (2 CF * Nc/CF * Qs^2 / (2 pi q^2))?
    # Note: int (r dr / 2pi) J0(qr) (2 Nc * Qs^2 ln(1/(r lam))) -> Nc Qs^2 / (pi q^2) * ... check directly via Ogata convergence!
    mv_fn = ww_from_mv_fn(0.2, lam=0.24, gamma=1.0)
    Gm = ogata_hankel(lambda r: mv_fn(r)[0], q_chk, knots0, w0)
    hm = -ogata_hankel(lambda r: mv_fn(r)[1], q_chk, knots2, w2)
    res["ww_positivity_MV_0p2"] = {
        "q": q_chk.tolist(),
        "h0_over_G0": (hm / Gm).tolist(),
        "all_bounded_le_1": bool(np.all(np.abs(hm / Gm) <= 1.0 + 1e-4)),
    }

    # 7. Woods-Saxon geometry checks
    c_mb, w_mb, info_mb = woods_saxon_au_profiles(b_min_cut=0.0, b_max_cut=12.0, n_b=48)
    c_cen, w_cen, info_cen = woods_saxon_au_profiles(b_min_cut=0.0, b_max_cut=3.0, n_b=24, tp_eff=info_mb["tp_eff_fm2"])
    res["woods_saxon_au"] = {"min_bias": info_mb, "central_0_3fm": info_cen}

    # 8. Exact ciBK Qs^2(x) table
    res["ciBK_Qs2_vs_x"] = {
        f"{x:.0e}": dip.Qs2(x) for x in [2.5e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]
    }
    return res


def check_convergence(dip: CiBKDipole) -> dict:
    out = {}
    q_chk = np.array([0.25, 1.0, 2.5, 5.0])
    ww_p = dip.build_ww_interpolator(1e-3, c_nuc=1.0)
    sud = build_sudakov_interp(4.0, 0.25, z1=0.5, mode="dijet", R_jet=0.4)

    # 1. Ogata quadrature convergence (quoted: N=600, h=0.015; test one size beyond: N=900, h=0.010)
    og_rows = []
    for (N, h) in [(150, 0.04), (300, 0.025), (600, 0.015), (900, 0.010)]:
        k0, w0 = precompute_ogata(0, N=N, h=h)
        k2, w2 = precompute_ogata(2, N=N, h=h)
        gq = ogata_hankel(lambda r: ww_p(r)[0] * sud(r), q_chk, k0, w0)
        hq = -ogata_hankel(lambda r: ww_p(r)[1] * sud(r), q_chk, k2, w2)
        og_rows.append({"N": N, "h": h, "G0_q": gq.tolist(), "h0_q": hq.tolist()})
    out["ogata"] = og_rows

    # 2. kc-rcBK grid convergence (quoted: 120 x 16, dY=0.05; test one size beyond: 160 x 20, dY=0.025)
    Y_f = math.log(0.025 / 1.5e-3)
    bk_rows = []
    for (nr, nth, dy) in [(80, 12, 0.10), (120, 16, 0.05), (160, 20, 0.025)]:
        t0 = time.time()
        r = np.geomspace(1e-3, 80.0, nr)
        Np = solve_kc_rcbk(r, Y_f, 0.10, lam=0.24, dY=dy, n_th=nth)
        dt = time.time() - t0
        bk_rows.append({
            "nr": nr, "nth": nth, "dY": dy, "time_s": round(dt, 2),
            "Qs2_p": qs2_from_N(r, Np),
            "N_at_r1": float(np.interp(1.0, r, Np)),
            "N_at_r3": float(np.interp(3.0, r, Np)),
        })
    out["kc_rcbk"] = bk_rows

    # 3. Delta-phi grid convergence (quoted: N_phi=241; test one size beyond: 481)
    k0, w0 = precompute_ogata(0, N=600, h=0.015)
    k2, w2 = precompute_ogata(2, N=600, h=0.015)
    q_tab = np.linspace(0.02, 8.0, 160)
    sp = compute_qt_spectrum(ww_p, sud, q_tab, k0, w0, k2, w2, 90.0, 4.0, 5.5e-4, 4.0, mode="dijet")
    phi_rows = []
    for nphi in [61, 121, 241, 481]:
        dphi = np.linspace(0.5 * math.pi, 1.5 * math.pi, nphi)
        spec = dphi_from_qt_spectrum(q_tab, sp["dN0"], sp["dN2"], 4.0, dphi)
        sym_err = float(np.max(np.abs(spec - spec[::-1])) / np.max(spec))
        m = extract_away_side_metrics(dphi, spec)
        phi_rows.append({"nphi": nphi, "sigma_rms": m["sigma_rms"], "sigma_g": m["sigma_g"], "sigma_fwhm": m["sigma_fwhm"], "sym_err": sym_err})
    out["dphi_grid"] = phi_rows
    return out


def calibrate_2308() -> dict:
    """Compare with arXiv:2308.00022 Figs. 2 & 3 (sqrt_s=90, Q^2=4, xB=5.5e-4, P_T=4, z=0.5, R=0.4)."""
    knots0, w0 = precompute_ogata(0, N=600, h=0.015)
    knots2, w2 = precompute_ogata(2, N=600, h=0.015)
    sqrt_s, Q2, xB, P_T, z1, R_jet = 90.0, 4.0, 5.5e-4, 4.0, 0.5, 0.4
    y = Q2 / (xB * sqrt_s * sqrt_s)
    Mqq2 = P_T * P_T / (z1 * (1.0 - z1))
    W2 = y * sqrt_s * sqrt_s - Q2
    xg = (Mqq2 + Q2) / (W2 + Q2)
    chi = math.sqrt(Q2 / Mqq2)
    Y_f = math.log(0.025 / xg)

    r_bk = np.geomspace(1e-3, 80.0, 120)
    Np_ev = solve_kc_rcbk(r_bk, Y_f, 0.10, lam=0.24, dY=0.05, n_th=16)
    NA_ev = solve_kc_rcbk(r_bk, Y_f, 0.60, lam=0.24, dY=0.05, n_th=16)
    ww_p_init = ww_from_mv_fn(0.10, lam=0.24)
    ww_A_init = ww_from_mv_fn(0.60, lam=0.24)
    ww_p_ev = ww_interpolator_from_N(r_bk, Np_ev)
    ww_A_ev = ww_interpolator_from_N(r_bk, NA_ev)

    q_grid = np.array([0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
    sud_lo = build_sudakov_interp(P_T, chi, z1=z1, mode="none")
    sud_1 = build_sudakov_interp(P_T, chi, z1=z1, mode="dijet", R_jet=R_jet, c_scale=1.0, b_max=None, alpha_max_over_pi=0.24)

    lo_p = compute_qt_spectrum(ww_p_init, sud_lo, q_grid, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=False)
    lo_A = compute_qt_spectrum(ww_A_init, sud_lo, q_grid, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=False)
    sud_p = compute_qt_spectrum(ww_p_init, sud_1, q_grid, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=False)
    sud_A = compute_qt_spectrum(ww_A_init, sud_1, q_grid, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=False)
    nlo_p = compute_qt_spectrum(ww_p_ev, sud_1, q_grid, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=True)
    nlo_A = compute_qt_spectrum(ww_A_ev, sud_1, q_grid, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=True)

    # Verify non-tautological A^{1/3}=1 identity (fresh rcBK evolution at Q_s0^2=0.10 vs proton)
    NA_a1 = solve_kc_rcbk(r_bk, Y_f, 0.10, lam=0.24, dY=0.05, n_th=16)
    ww_a1_ev = ww_interpolator_from_N(r_bk, NA_a1)
    ww_a1_init = ww_from_mv_fn(0.10, lam=0.24)
    lo_a1 = compute_qt_spectrum(ww_a1_init, sud_lo, q_grid, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=False)
    nlo_a1 = compute_qt_spectrum(ww_a1_ev, sud_1, q_grid, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=True)
    self_ratio = (nlo_a1["dN0"] / np.maximum(nlo_p["dN0"], 1e-30)).tolist()

    # Check A^{1/3} = 1..6 at q_T = 1.5 GeV
    A13_rows = []
    for a13 in [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]:
        NA_a = solve_kc_rcbk(r_bk, Y_f, 0.10 * a13, lam=0.24, dY=0.05, n_th=16)
        ww_a = ww_interpolator_from_N(r_bk, NA_a)
        ww_a0 = ww_from_mv_fn(0.10 * a13, lam=0.24)
        q15 = np.array([1.5])
        lo_a = compute_qt_spectrum(ww_a0, sud_lo, q15, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=False)["dN0"][0]
        su_a = compute_qt_spectrum(ww_a0, sud_1, q15, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=False)["dN0"][0]
        nl_a = compute_qt_spectrum(ww_a, sud_1, q15, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, z1, R_jet, include_nlo_coeff=True)["dN0"][0]
        A13_rows.append({
            "A_1_3": a13,
            "ReA_LO": float(lo_a / (a13 * lo_p["dN0"][3])),
            "ReA_Sud": float(su_a / (a13 * sud_p["dN0"][3])),
            "ReA_NLO": float(nl_a / (a13 * nlo_p["dN0"][3])),
        })

    return {
        "kinematics": {"sqrt_s": sqrt_s, "Q2": Q2, "xB": xB, "y": y, "xg": xg, "Y_f": Y_f, "Qs2_p": qs2_from_N(r_bk, Np_ev), "Qs2_A": qs2_from_N(r_bk, NA_ev)},
        "q": q_grid.tolist(),
        "dN0_LO_A": lo_A["dN0"].tolist(),
        "dN0_Sud_A": sud_A["dN0"].tolist(),
        "dN0_NLO_A": nlo_A["dN0"].tolist(),
        "v2_LO_A_pct": (100.0 * lo_A["dN2"] / np.maximum(lo_A["dN0"], 1e-30)).tolist(),
        "v2_NLO_A_pct": (100.0 * nlo_A["dN2"] / np.maximum(nlo_A["dN0"], 1e-30)).tolist(),
        "ReA_LO": (lo_A["dN0"] / (6.0 * np.maximum(lo_p["dN0"], 1e-30))).tolist(),
        "ReA_Sud": (sud_A["dN0"] / (6.0 * np.maximum(sud_p["dN0"], 1e-30))).tolist(),
        "ReA_NLO": (nlo_A["dN0"] / (6.0 * np.maximum(nlo_p["dN0"], 1e-30))).tolist(),
        "A1_identity_check": self_ratio,
        "A1_LO_identity_check": (lo_a1["dN0"] / np.maximum(lo_p["dN0"], 1e-30)).tolist(),
        "A13_dep_q15": A13_rows,
        "ref_2308_Fig3_approx": {"ReA_LO_q": [0.41, 1.0, 2.0, 1.85, 1.5, 1.3, 1.19], "ReA_Sud_q": [0.86, 0.87, 0.90, 0.93, 0.96, 0.98, 1.00], "ReA_NLO_band_q025": [0.61, 0.73], "ReA_NLO_band_q30": [0.78, 0.91]},
        "ref_2308_Fig2_approx": {"dN0_NLO_q10": 6.9e-9, "v2_NLO_q15_pct": 0.5, "v2_NLO_q25_pct": 1.2},
    }


def calibrate_2609_03434(dip: CiBKDipole) -> dict:
    """Compare hadron-level away-side RMS widths against CGC-py arXiv:2609.03434 Fig. 8 (CP-eA.pdf).

    CGC-py cuts: E_e = 20 GeV, E_{p/A} = 250, 1000, 25000 GeV, 4 < Q^2 < 8 GeV^2,
    0.6 < y < 0.8, 0.1 < z_h < 0.5, p_T^trig > 2 GeV, 1 < p_T^assoc < 2 GeV.
    Effective representative partonic point: <Q^2>=5.5, <y>=0.7, <p_T^h1>=2.5, <p_T^h2>=1.45,
    representative fragmentation <zeta_1>=0.60, <zeta_2>=0.48 => <P_T> ~ 3.6 GeV (plus check zeta sweep).
    """
    knots0, w0 = precompute_ogata(0, N=600, h=0.015)
    knots2, w2 = precompute_ogata(2, N=600, h=0.015)
    q_tab = np.linspace(0.02, 10.0, 200)
    dphi = np.linspace(0.5 * math.pi, 1.5 * math.pi, 241)

    refs = [
        {"Ep": 250.0, "sqrt_s": math.sqrt(4.0 * 20.0 * 250.0), "ep_rms": 0.430, "eA_rms": 0.463},
        {"Ep": 1000.0, "sqrt_s": math.sqrt(4.0 * 20.0 * 1000.0), "ep_rms": 0.467, "eA_rms": 0.488},
        {"Ep": 25000.0, "sqrt_s": math.sqrt(4.0 * 20.0 * 25000.0), "ep_rms": 0.518, "eA_rms": 0.534},
    ]
    # Effective partonic scale matching CGC-py <pT_h1>~2.5, <pT_h2>~1.45, <zeta>~0.55 => P_T ~ 3.6 GeV
    Q2, y_avg = 5.5, 0.70
    zeta1, zeta2 = 0.60, 0.48
    pTh1, pTh2 = 2.5, 1.45
    P1_part, P2_part = pTh1 / zeta1, pTh2 / zeta2
    P_T = 0.5 * (P1_part + P2_part)  # ~ 3.60 GeV
    chi = math.sqrt(Q2 / (4.0 * P_T * P_T))

    # Fixed unequal parton magnitudes, g2=0, and two fragmentation choices.
    rows = []
    for pT_frag_sq in [0.15, 0.20]:
        sub = []
        for rf in refs:
            sqrt_s = rf["sqrt_s"]
            xB = Q2 / (y_avg * sqrt_s * sqrt_s)
            xg = (Q2 + 4.0 * P_T * P_T) / (y_avg * sqrt_s * sqrt_s)
            ww_p = dip.build_ww_interpolator(xg, c_nuc=1.0)
            ww_A = dip.build_ww_interpolator(xg, c_nuc=2.57)
            sud = build_sudakov_interp(
                P_T, chi, z1=0.5, mode="dihadron", alpha_mode="1loop_nf3",
                b_max=1.5, g2_np=0.0, zeta_pair=(zeta1, zeta2), pT_frag_sq=pT_frag_sq,
            )
            sp_p = compute_qt_spectrum(ww_p, sud, q_tab, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, mode="dihadron", include_nlo_coeff=False)
            sp_A = compute_qt_spectrum(ww_A, sud, q_tab, knots0, w0, knots2, w2, sqrt_s, Q2, xB, P_T, mode="dihadron", include_nlo_coeff=False)
            # Map hadronic Delta phi using effective hadronic imbalance q_h ~ zeta * q_part (approx via P1_part/P_T, P2_part/P_T)
            dp_p = dphi_from_qt_spectrum(q_tab, sp_p["dN0"], sp_p["dN2"], P_T, dphi, P1_ratio=P1_part / P_T, P2_ratio=P2_part / P_T, use_harmonic=False)
            dp_A = dphi_from_qt_spectrum(q_tab, sp_A["dN0"], sp_A["dN2"], P_T, dphi, P1_ratio=P1_part / P_T, P2_ratio=P2_part / P_T, use_harmonic=False)
            mp = extract_away_side_metrics(dphi, dp_p)
            mA = extract_away_side_metrics(dphi, dp_A)
            sub.append({
                "Ep": rf["Ep"], "sqrt_s": round(sqrt_s, 1), "xB": xB, "xg": xg,
                "ep_rms_model": mp["sigma_rms"], "eA_rms_model": mA["sigma_rms"],
                "delta_rms_model": mA["sigma_rms"] - mp["sigma_rms"],
                "rel_broad_model_pct": 100.0 * (mA["sigma_rms"] / mp["sigma_rms"] - 1.0),
                "ep_rms_2609": rf["ep_rms"], "eA_rms_2609": rf["eA_rms"],
                "delta_rms_2609": rf["eA_rms"] - rf["ep_rms"],
                "rel_broad_2609_pct": 100.0 * (rf["eA_rms"] / rf["ep_rms"] - 1.0),
                "ratio_area_A_over_257p": mA["area"] / (2.57 * max(mp["area"], 1e-30)),
            })
        rows.append({"pT_frag_sq": pT_frag_sq, "points": sub})
    return {
        "selection": "Fixed unequal parton magnitudes, not integrated over the experimental cuts. The fits key contains two illustrative parameter choices.",
        "parton_params": {"Q2": Q2, "y": y_avg, "zeta1": zeta1, "zeta2": zeta2,
                          "P_T_eff": P_T, "p1T": P1_part, "p2T": P2_part, "g2": 0., "c_nuc": 2.57},
        "fits": rows}


def main():
    t0 = time.time()
    dip = CiBKDipole()
    out = {}
    out["identities"] = check_identities_and_positivity(dip)
    print("=== Identities & Positivity ===")
    print(f"  I_kc(1) err:          {out['identities']['I_kc_1']['abs_err']:.2e}")
    print(f"  photoprod f1T err:    {out['identities']['photoprod_f1T']['abs_err']:.2e}")
    print(f"  CMS-Cjet (L) err:     {out['identities']['CMS_minus_Cjet_L']['abs_err']:.2e}")
    print(f"  c_fid(1,2,3):         {[(k, round(v['val'], 4), v['ref']) for k, v in out['identities']['c_fid_2609'].items()]}")
    print(f"  ciBK h0/G0 (1e-3):    {[round(x, 4) for x in out['identities']['ww_positivity_ciBK_1e3']['h0_over_G0']]}")
    print(f"  MV   h0/G0 (0.2):     {[round(x, 4) for x in out['identities']['ww_positivity_MV_0p2']['h0_over_G0']]}")
    ws_mb = out["identities"]["woods_saxon_au"]["min_bias"]
    ws_c = out["identities"]["woods_saxon_au"]["central_0_3fm"]
    print(f"  Woods-Saxon Au:       int_TA={ws_mb['int_TA']:.5f}, A*rho0={ws_mb['A_rho0_fm3']:.4f}, <c>_MB={ws_mb['mean_c_selected']:.3f}, <c>_(0-3fm)={ws_c['mean_c_selected']:.3f}")

    out["convergence"] = check_convergence(dip)
    print("\n=== Convergence ===")
    for r in out["convergence"]["ogata"]:
        print(f"  Ogata ({r['N']:3d}, {r['h']:.3f}): G0(1.0)={r['G0_q'][1]:.6e}, G0(5.0)={r['G0_q'][3]:.6e}, h0(1.0)={r['h0_q'][1]:.6e}")
    for r in out["convergence"]["kc_rcbk"]:
        print(f"  kc-rcBK ({r['nr']:3d}x{r['nth']:2d}, dY={r['dY']:.3f}, {r['time_s']:.2f}s): Qs2={r['Qs2_p']:.5f}, N(1)={r['N_at_r1']:.5f}, N(3)={r['N_at_r3']:.5f}")
    for r in out["convergence"]["dphi_grid"]:
        print(f"  dphi N={r['nphi']:3d}: sig_rms={r['sigma_rms']:.6f}, sig_g={r['sigma_g']:.6f}, sym_err={r['sym_err']:.2e}")

    out["cal_2308"] = calibrate_2308()
    c2 = out["cal_2308"]
    print("\n=== Calibration 1: arXiv:2308.00022 Figs. 2 & 3 ===")
    print(f"  kin: y={c2['kinematics']['y']:.4f}, xg={c2['kinematics']['xg']:.5f}, Qs2_p={c2['kinematics']['Qs2_p']:.4f}, Qs2_A={c2['kinematics']['Qs2_A']:.4f}")
    print(f"  q         = {c2['q']}")
    print(f"  dN0_NLO_A = {[float(f'{x:.3e}') for x in c2['dN0_NLO_A']]}  (2308 q=1: ~6.9e-9)")
    print(f"  v2_LO(%)  = {[round(x, 3) for x in c2['v2_LO_A_pct']]}")
    print(f"  v2_NLO(%) = {[round(x, 3) for x in c2['v2_NLO_A_pct']]}  (2308: q=1.5 ~+0.5%, q=2.5 ~+1.2%)")
    print(f"  R_eA LO   = {[round(x, 3) for x in c2['ReA_LO']]}  (2308: 0.41..2.07..1.19)")
    print(f"  R_eA Sud  = {[round(x, 3) for x in c2['ReA_Sud']]}  (2308: 0.86..0.90..1.00)")
    print(f"  R_eA NLO  = {[round(x, 3) for x in c2['ReA_NLO']]}  (2308: 0.61-0.73..0.78-0.91)")

    out["cal_2609_03434"] = calibrate_2609_03434(dip)
    print("\n=== Calibration 2: arXiv:2609.03434 Fig. 8 (CP-eA.pdf) ===")
    for fg in out["cal_2609_03434"]["fits"]:
        print(f"  pT_frag^2 = {fg['pT_frag_sq']} GeV^2:")
        for p in fg["points"]:
            print(f"    Ep={p['Ep']:5.0f} (xg={p['xg']:.2e}): ep={p['ep_rms_model']:.3f} ({p['ep_rms_2609']:.3f}), "
                  f"eA={p['eA_rms_model']:.3f} ({p['eA_rms_2609']:.3f}), "
                  f"broad={p['rel_broad_model_pct']:+.2f}% ({p['rel_broad_2609_pct']:+.2f}%), R_area={p['ratio_area_A_over_257p']:.3f}")

    out["elapsed_s"] = round(time.time() - t0, 2)
    Path(__file__).resolve().with_name("validation_results.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"\nSaved validation_results.json ({out['elapsed_s']}s)")


if __name__ == "__main__":
    main()
