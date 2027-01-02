"""
Supplemental Diagnostics for PC-003218:
  1. Non-canceling +-15% differential cross-section bracket (varying 4He->3He and B-production
     independently while holding AMS-02 B/C fixed via X_esc ~ 1/b_prod_scale, in addition to
     the exact uniform xs_scale invariance verified in Part II).
  2. Direct N_R grid convergence (160, 200, 400, 800, 1600) on the actual fitted
     M3d_FreeO_SepCut, M3c_Univ3_Cut, M2e_WN_PeVatron, and M3c(E_He=4) models.
  3. Direct observational summary table of the 5-decade non-monotonic H/He(R) trajectory
     (AMS-02 -> CALET -> DAMPE 2026 -> LHAASO 2026 across all 3 hadronic models, with two-bin
     diagonal stat (+) sys endpoint rise 178 TV -> 5.62 PV) + He/O flatness.
  4. High-rigidity He/O predictions for the three best-fitting 5-decade models (M3c_Univ3_Cut,
     M2e_WN_PeVatron, M3d_FreeO_SepCut), plus M3d_FreeO_SepCut O-cutoff sensitivity (RcheA vs RcpA
     vs none) and M3d_FreeO_SharedCut sub-PeV Class-A basin check (RcA <= 500 TV, gB >= 1.7).
  5. Physical cutoff-ratio profile r_c = R_c,He,A / R_c,p,A in {0.5, 1.0, 2.0, 4.0, 8.0} testing
     canonical single-scale cutoff laws (equal total energy, equal rigidity, equal E_k/n).
  6. Symmetric deep full-grid polish audit across M2e, M3c, M3d_FreeO_SepCut, M2d, M3b, M1c
     and differential cross-section / grammage sensitivity check on the model ranking.
  7. M3c composition and cutoff-structure diagnostics: exact check of the E_He=4 EPOS-LHC point,
     fixed-E_He profiles across all 3 LHAASO models, fixed-He/O_B profile on EPOS-LHC, and
     two-cutoff M3c (RcA = RcB, nesting M2e_WN_PeVatron) across all 3 LHAASO models.
"""
import json
import os
import numpy as np
from scipy.optimize import minimize
from nuclear_transport import (
    NuclearTransportModel, SPECIES, build_master_dataset, evaluate_joint_chi2,
)
from part2_m1_m2_mechanisms import m1_sedov_spectra_pair


def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    data = json.load(open(os.path.join(base_dir, "data", "crdb_hadronic.json")))
    p1 = json.load(open(os.path.join(base_dir, "part1_m3_results.json")))
    p2 = json.load(open(os.path.join(base_dir, "part2_m1_m2_results.json")))
    cal = p1["transport_calibration"]

    # 1. Exact 5-decade observational H/He(R) trajectory summary from cached CRDB v4.2 data
    obs_summary = {"ams02_HHe": [], "ams02_HeO_slopes": {}, "calet_HHe": [], "dampe_HHe": [], "lhaaso_HHe": {}}
    ams_hh = data["H_He_R"]["AMS02(2011/05-2018/05)"]
    for r0 in [10.5, 50.0, 100.0, 300.0, 727.0, 1426.0]:
        c = min(ams_hh, key=lambda r: abs(r["E"] - r0))
        e = float(np.hypot(0.5 * (c["stat_lo"] + c["stat_hi"]), 0.5 * (c["sys_lo"] + c["sys_hi"])))
        obs_summary["ams02_HHe"].append({"R_GV": c["E"], "val": c["val"], "err": e})

    heo = data["He_O_R"]["AMS02(2011/05-2018/05)"]
    for lo, hi in [(15, 60), (60, 200), (200, 2324), (60, 2324)]:
        rr = [r for r in heo if lo <= r["E"] <= hi]
        R = np.array([r["E"] for r in rr])
        y = np.array([r["val"] for r in rr])
        e = np.array([np.hypot(0.5 * (r["stat_lo"] + r["stat_hi"]), 0.5 * (r["sys_lo"] + r["sys_hi"])) for r in rr])
        slope = float(np.polyfit(np.log(R), np.log(y), 1, w=y / e)[0])
        obs_summary["ams02_HeO_slopes"][f"{lo}_{hi}GV"] = {"dlnHeO_dlnR": slope, "dG_He_O": -slope}

    for c in data["H_He_R"]["CALET(2015/10-2022/04)"]:
        e = float(np.hypot(0.5 * (c["stat_lo"] + c["stat_hi"]), 0.5 * (c["sys_lo"] + c["sys_hi"])))
        obs_summary["calet_HHe"].append({"R_GV": c["E"], "val": c["val"], "err": e})

    # Matched-rigidity DAMPE 2026 H/He ratio
    ds_ep = build_master_dataset(data, lhaaso_model="EPOS-LHC", R_min_ams=15.0)
    Rdh, ydh, edh = ds_ep["dam_H"]
    Rdhe, ydhe, edhe = ds_ep["dam_He"]
    for i, r_val in enumerate(Rdh):
        if Rdhe[0] * 0.98 <= r_val <= Rdhe[-1] * 1.02:
            he_interp = float(np.exp(np.interp(np.log(r_val), np.log(Rdhe), np.log(ydhe))))
            j = int(np.argmin(np.abs(Rdhe - r_val)))
            rel_err = float(np.hypot(edh[i] / ydh[i], edhe[j] / ydhe[j]))
            rat = float(ydh[i] / he_interp)
            obs_summary["dampe_HHe"].append({"R_GV": float(r_val), "val": rat, "err": rat * rel_err})

    # Matched-rigidity LHAASO 2026 H/He ratio across ALL 3 hadronic models
    for hm in ["EPOS-LHC", "QGSJet-II-04", "SIBYLL-2.3d"]:
        ds_h = build_master_dataset(data, lhaaso_model=hm, R_min_ams=15.0)
        Rlh, ylh, elh = ds_h["lha_H"]
        Rlhe, ylhe, elhe = ds_h["lha_He"]
        rows = []
        for i, r_val in enumerate(Rlh):
            if Rlhe[0] * 0.98 <= r_val <= Rlhe[-1] * 1.02:
                he_i = float(np.exp(np.interp(np.log(r_val), np.log(Rlhe), np.log(ylhe))))
                j = int(np.argmin(np.abs(Rlhe - r_val)))
                rel_e = float(np.hypot(elh[i] / ylh[i], elhe[j] / ylhe[j]))
                rat = float(ylh[i] / he_i)
                rows.append({"R_GV": float(r_val), "val": rat, "err": rat * rel_e})
        # Rebound significance: lowest bin (178 TV) vs peak (5.62 PV)
        r_lo, r_hi = rows[0], rows[-1]
        sig_rebound = float((r_hi["val"] - r_lo["val"]) / np.hypot(r_hi["err"], r_lo["err"]))
        obs_summary["lhaaso_HHe"][hm] = {"points": rows, "rebound_sigma_178TV_to_5p6PV": sig_rebound}

    # 2. Non-canceling +-15% differential cross-section bracket + elastic (29 mb) vs catastrophic (41 mb) p loss
    Rg = np.geomspace(1.0, 2e7, 400)
    lnRg = np.log(Rg)
    Q_u = {
        "p": lambda R: 5.0 * (R / 100.0) ** (-2.35),
        "He4": lambda R: 1.0 * (R / 100.0) ** (-2.35),
        "O": lambda R: 0.036 * (R / 100.0) ** (-2.35),
        "N": lambda R: 0.003 * (R / 100.0) ** (-2.35),
        "C": lambda R: 0.030 * (R / 100.0) ** (-2.35),
    }
    diff_xs_bracket = []
    for label, he3_m, b_m, p_mb in [
        ("fiducial_elastic_p29", 1.0, 1.0, 29.0),
        ("catastrophic_p41", 1.0, 1.0, 41.0),
        ("low_3He_prod_0p85", 0.85, 1.0, 29.0),
        ("high_3He_prod_1p15", 1.15, 1.0, 29.0),
        ("low_B_prod_high_Xesc_0p85", 1.0, 0.85, 29.0),
        ("high_B_prod_low_Xesc_1p15", 1.0, 1.15, 29.0),
    ]:
        tm_t = NuclearTransportModel(
            D0_over_H=cal["D0_over_H_at_4GV"] * b_m, H_kpc=4.0, delta1=cal["delta1"], delta2=cal["delta2"],
            Rb_GV=cal["Rb_GV"], Rl_GV=cal["Rl_GV"], eta=cal["eta"], phi_GV=cal["phi_GV"],
            b_prod_scale=cal["b_prod_scale"] * b_m, he3_prod_scale=cal["he3_prod_scale"] * he3_m,
            p_base_mb=p_mb,
        )
        lu = tm_t.propagate_network(Rg, Q_u)
        dg_tot = -np.gradient(np.log(lu["p"] / lu["He"]), lnRg)
        dg_he4 = -np.gradient(np.log(lu["p"] / lu["He4"]), lnRg)
        dg_heo = -np.gradient(np.log(lu["He"] / lu["O"]), lnRg)
        diff_xs_bracket.append({
            "case": label, "he3_prod_mult": he3_m, "b_prod_mult": b_m, "p_base_mb": p_mb,
            "he4_to_he3_branching": float(64.0 * he3_m / 130.0),
            "X_esc_10GV": float(tm_t.X_esc(10.0, 12.0, 6.0)),
            "X_esc_100GV": float(tm_t.X_esc(100.0, 12.0, 6.0)),
            "dG_spall_50GV": float(np.interp(np.log(50.0), lnRg, dg_tot)),
            "dG_spall_100GV": float(np.interp(np.log(100.0), lnRg, dg_tot)),
            "dG_spall_300GV": float(np.interp(np.log(300.0), lnRg, dg_tot)),
            "dG_spall_1TV": float(np.interp(np.log(1000.0), lnRg, dg_tot)),
            "dG_spall_10TV": float(np.interp(np.log(10000.0), lnRg, dg_tot)),
            "dG_4He_only_100GV": float(np.interp(np.log(100.0), lnRg, dg_he4)),
            "dG_HeO_spall_100GV": float(np.interp(np.log(100.0), lnRg, dg_heo)),
        })

    # 3. Direct N_R convergence on actual fitted M3d_FreeO_SepCut, M3c_Univ3_Cut, and M2e_WN_PeVatron (EPOS-LHC)
    tm_f = NuclearTransportModel(
        D0_over_H=cal["D0_over_H_at_4GV"], H_kpc=4.0, delta1=cal["delta1"], delta2=cal["delta2"],
        Rb_GV=cal["Rb_GV"], Rl_GV=cal["Rl_GV"], eta=cal["eta"], phi_GV=cal["phi_GV"],
        b_prod_scale=cal["b_prod_scale"], he3_prod_scale=cal["he3_prod_scale"],
    )

    def make_Q_m3c(pm):
        (lnApA, gA, lnRcA, lnApB, gB, lnRcB, lnApC, gC, lnRcC, lnAheA, lnAheB, lnAheC, lnAoA, lnAoB, co_r) = pm
        sA = lambda R: ((R / 100.0) ** (-gA)) * np.exp(-np.clip(R / np.exp(lnRcA), 0.0, 200.0))
        sB = lambda R: ((R / 100.0) ** (-gB)) * np.exp(-np.clip(R / np.exp(lnRcB), 0.0, 200.0))
        sC = lambda R: ((R / 100.0) ** (-gC)) * np.exp(-np.clip(R / np.exp(lnRcC), 0.0, 200.0))
        AoC = np.exp(lnAheC) / 28.0
        return {
            "p": lambda R: np.exp(lnApA) * sA(R) + np.exp(lnApB) * sB(R) + np.exp(lnApC) * sC(R),
            "He4": lambda R: np.exp(lnAheA) * sA(R) + np.exp(lnAheB) * sB(R) + np.exp(lnAheC) * sC(R),
            "O": lambda R: np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R) + AoC * sC(R),
            "N": lambda R: 0.08 * (np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R) + AoC * sC(R)),
            "C": lambda R: co_r * (np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R) + AoC * sC(R)),
        }

    def make_Q_m2e(p2m):
        lnAp, g0, lnRcut, lnAhe, lnAo, co2, lnDel, s_grad, lnApP, gP, lnRcP, lnAheP = p2m
        Rcut, Del = np.exp(lnRcut), np.exp(lnDel)
        base = lambda R: ((R / 100.0) ** (-g0)) * np.exp(-np.clip(R / Rcut, 0.0, 200.0))
        enh = lambda R: 1.0 + Del * ((R / Rcut) ** s_grad)
        sP = lambda R: ((R / 100.0) ** (-gP)) * np.exp(-np.clip(R / np.exp(lnRcP), 0.0, 200.0))
        AoP = np.exp(lnAheP) / 28.0
        return {
            "p": lambda R: np.exp(lnAp) * base(R) + np.exp(lnApP) * sP(R),
            "He4": lambda R: np.exp(lnAhe) * base(R) * enh(R) + np.exp(lnAheP) * sP(R),
            "O": lambda R: np.exp(lnAo) * base(R) + AoP * sP(R),
            "N": lambda R: 0.08 * (np.exp(lnAo) * base(R) + AoP * sP(R)),
            "C": lambda R: co2 * np.exp(lnAo) * base(R) + co2 * AoP * sP(R),
        }

    def make_Q_m3d_freeO(p3d, o_cut_mode="he"):
        lnApA, gpA, lnRcpA, lnAheA, gheA, lnRcheA, lnAoA, gOA, co_r, lnApB, gB, lnRcB, lnAheB = p3d
        spA = lambda R: ((R / 100.0) ** (-gpA)) * np.exp(-np.clip(R / np.exp(lnRcpA), 0.0, 200.0))
        sheA = lambda R: ((R / 100.0) ** (-gheA)) * np.exp(-np.clip(R / np.exp(lnRcheA), 0.0, 200.0))
        if o_cut_mode == "he":
            soA = lambda R: ((R / 100.0) ** (-gOA)) * np.exp(-np.clip(R / np.exp(lnRcheA), 0.0, 200.0))
        elif o_cut_mode == "p":
            soA = lambda R: ((R / 100.0) ** (-gOA)) * np.exp(-np.clip(R / np.exp(lnRcpA), 0.0, 200.0))
        else:
            soA = lambda R: ((R / 100.0) ** (-gOA))
        sB = lambda R: ((R / 100.0) ** (-gB)) * np.exp(-np.clip(R / np.exp(lnRcB), 0.0, 200.0))
        AoB = np.exp(lnAheB) / 28.0
        return {
            "p": lambda R: np.exp(lnApA) * spA(R) + np.exp(lnApB) * sB(R),
            "He4": lambda R: np.exp(lnAheA) * sheA(R) + np.exp(lnAheB) * sB(R),
            "O": lambda R: np.exp(lnAoA) * soA(R) + AoB * sB(R),
            "N": lambda R: 0.08 * (np.exp(lnAoA) * soA(R) + AoB * sB(R)),
            "C": lambda R: co_r * (np.exp(lnAoA) * soA(R) + AoB * sB(R)),
        }

    Qm3 = make_Q_m3c(p1["regime2_full_gev_pev"]["EPOS-LHC"]["models"]["M3c_Univ3_Cut"]["params"])
    Qm2 = make_Q_m2e(p2["regime2_full_gev_pev"]["EPOS-LHC"]["models"]["M2e_WN_PeVatron"]["params"])
    Qm3d = make_Q_m3d_freeO(p1["regime2_full_gev_pev"]["EPOS-LHC"]["models"]["M3d_FreeO_SepCut"]["params"])
    c3_ref = evaluate_joint_chi2(tm_f, np.geomspace(1.0, 2e7, 1600), Qm3, ds_ep, True)[0]
    c2_ref = evaluate_joint_chi2(tm_f, np.geomspace(1.0, 2e7, 1600), Qm2, ds_ep, True)[0]
    cd_ref = evaluate_joint_chi2(tm_f, np.geomspace(1.0, 2e7, 1600), Qm3d, ds_ep, True)[0]
    conv_fitted = []
    for nR in [160, 200, 400, 800, 1600]:
        Rg_n = np.geomspace(1.0, 2e7, nR)
        c3 = evaluate_joint_chi2(tm_f, Rg_n, Qm3, ds_ep, True)[0]
        c2 = evaluate_joint_chi2(tm_f, Rg_n, Qm2, ds_ep, True)[0]
        cd = evaluate_joint_chi2(tm_f, Rg_n, Qm3d, ds_ep, True)[0]
        conv_fitted.append({
            "n_R": nR,
            "chi2_M3d_FreeO_SepCut": float(cd), "rel_diff_M3d_FreeO_SepCut": float(abs(cd / cd_ref - 1.0)),
            "chi2_M3c": float(c3), "rel_diff_M3c": float(abs(c3 / c3_ref - 1.0)),
            "chi2_M2e": float(c2), "rel_diff_M2e": float(abs(c2 / c2_ref - 1.0)),
        })

    # 4. High-rigidity He/O predictions for all three surviving 5-decade models & M3d sensitivity checks
    heo_grid_R = [100.0, 2000.0, 10000.0, 50000.0, 200000.0, 1000000.0]
    heo_keys = ["0.1TV", "2TV", "10TV", "50TV", "200TV", "1PV"]
    surviving_heo = {}
    m3d_o_cut_check = {}
    m3d_shared_subpev = {}

    def Q_m3d_shared(p):
        lnApA, gpA, lnRcA, lnAheA, gheA, lnAoA, gOA, co_r, lnApB, gB, lnRcB, lnAheB = p
        cutA = lambda R: np.exp(-np.clip(R / np.exp(lnRcA), 0.0, 200.0))
        spA = lambda R: ((R / 100.0) ** (-gpA)) * cutA(R)
        sheA = lambda R: ((R / 100.0) ** (-gheA)) * cutA(R)
        soA = lambda R: ((R / 100.0) ** (-gOA)) * cutA(R)
        sB = lambda R: ((R / 100.0) ** (-gB)) * np.exp(-np.clip(R / np.exp(lnRcB), 0.0, 200.0))
        AoB = np.exp(lnAheB) / 28.0
        return {
            "p": lambda R: np.exp(lnApA) * spA(R) + np.exp(lnApB) * sB(R),
            "He4": lambda R: np.exp(lnAheA) * sheA(R) + np.exp(lnAheB) * sB(R),
            "O": lambda R: np.exp(lnAoA) * soA(R) + AoB * sB(R),
            "N": lambda R: 0.08 * (np.exp(lnAoA) * soA(R) + AoB * sB(R)),
            "C": lambda R: co_r * (np.exp(lnAoA) * soA(R) + AoB * sB(R)),
        }

    X100_p = float(tm_f.X_esc(100.0, 1.0, 1.0))
    X100_he = float(tm_f.X_esc(100.0, 4.0, 2.0))
    X100_o = float(tm_f.X_esc(100.0, 16.0, 8.0))
    J_p_100 = float(np.exp(np.interp(np.log(100.0), np.log(ds_ep["ams_H"][0]), np.log(ds_ep["ams_H"][1]))))
    HHe_100 = float(np.interp(np.log(100.0), np.log(ds_ep["ams_HHe"][0]), ds_ep["ams_HHe"][1]))
    J_o_100 = float(np.exp(np.interp(np.log(100.0), np.log(ds_ep["ams_O"][0]), np.log(ds_ep["ams_O"][1]))))
    Ap0 = J_p_100 / X100_p
    Ahe0 = (J_p_100 / HHe_100) / X100_he
    Ao0 = J_o_100 / X100_o

    b_sep = [
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(1e9)),
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(1e9)),
        (-28, 0), (1.9, 2.8), (0.5, 1.1),
        (-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2),
    ]
    b_sh_sub = [
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(5e5)),
        (-25, 2), (1.9, 2.8),
        (-28, 0), (1.9, 2.8), (0.5, 1.1),
        (-30, 2), (1.7, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2),
    ]

    # Regime I O-cutoff sensitivity on M3d_FreeO_SepCut
    p_d_r1 = p1["regime1_direct_space"]["models"]["M3d_FreeO_SepCut"]["params"]
    oc_r1 = {}
    for omode in ["he", "p", "none"]:
        def lf_oc_r1(p):
            for v, (lo, hi) in zip(p, b_sep):
                if not (lo <= v <= hi):
                    return 1e12
            return evaluate_joint_chi2(tm_f, Rg, make_Q_m3d_freeO(p, omode), ds_ep, False)[0]
        r_oc1 = minimize(lf_oc_r1, p_d_r1, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-4, "fatol": 1e-3})
        oc_r1[f"O_cut_{omode}"] = float(r_oc1.fun)
    m3d_o_cut_check["RegimeI"] = oc_r1

    for hm in ["EPOS-LHC", "QGSJet-II-04", "SIBYLL-2.3d"]:
        ds_h = build_master_dataset(data, lhaaso_model=hm, R_min_ams=15.0)
        p_d = p1["regime2_full_gev_pev"][hm]["models"]["M3d_FreeO_SepCut"]["params"]
        p_3 = p1["regime2_full_gev_pev"][hm]["models"]["M3c_Univ3_Cut"]["params"]
        p_2 = p2["regime2_full_gev_pev"][hm]["models"]["M2e_WN_PeVatron"]["params"]
        surviving_heo[hm] = {}
        for lbl, qd in [
            ("M3d_FreeO_SepCut_O_Rche", make_Q_m3d_freeO(p_d, "he")),
            ("M3d_FreeO_SepCut_O_Rcp", make_Q_m3d_freeO(p_d, "p")),
            ("M2e_WN_PeVatron", make_Q_m2e(p_2)),
            ("M3c_Univ3_Cut", make_Q_m3c(p_3)),
        ]:
            lis_m = tm_f.propagate_network(Rg, qd)
            heo_m = lis_m["He"] / lis_m["O"]
            surviving_heo[hm][lbl] = {
                k: float(np.interp(np.log(r), lnRg, heo_m)) for k, r in zip(heo_keys, heo_grid_R)
            }

        # O-cutoff sensitivity on M3d_FreeO_SepCut (re-polished from p_d)
        oc_res = {}
        for omode in ["he", "p", "none"]:
            def lf_oc(p):
                for v, (lo, hi) in zip(p, b_sep):
                    if not (lo <= v <= hi):
                        return 1e12
                return evaluate_joint_chi2(tm_f, Rg, make_Q_m3d_freeO(p, omode), ds_h, True)[0]
            r_oc = minimize(lf_oc, p_d, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-4, "fatol": 1e-3})
            oc_res[f"O_cut_{omode}"] = float(r_oc.fun)
        m3d_o_cut_check[hm] = oc_res

        # Sub-PeV Class-A basin check for M3d_FreeO_SharedCut (RcA <= 500 TV, gB >= 1.7)
        def lf_sub(p):
            for v, (lo, hi) in zip(p, b_sh_sub):
                if not (lo <= v <= hi):
                    return 1e12
            return evaluate_joint_chi2(tm_f, Rg, Q_m3d_shared(p), ds_h, True)[0]
        p0_sub = [np.log(0.98 * Ap0), 2.36, np.log(1.8e5), np.log(0.98 * Ahe0), 2.30,
                  np.log(Ao0), 2.36, 0.81, np.log(0.015 * Ap0), 1.95, np.log(5e6), np.log(0.015 * Ahe0)]
        r1_s = minimize(lf_sub, p0_sub, method="Powell", bounds=b_sh_sub, options={"maxiter": 25, "ftol": 1e-4})
        r2_s = minimize(lf_sub, r1_s.x, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 1e-4})
        c2_s, parts_s, _ = evaluate_joint_chi2(tm_f, Rg, Q_m3d_shared(r2_s.x), ds_h, True)
        m3d_shared_subpev[hm] = {
            "chi2": float(c2_s), "AIC": float(c2_s + 24.0),
            "RcA_TV": float(np.exp(r2_s.x[2]) / 1e3), "gB": float(r2_s.x[9]),
            "RcB_PV": float(np.exp(r2_s.x[10]) / 1e6), "HHe_PeVatron": float(np.exp(r2_s.x[8] - r2_s.x[11])),
            "parts": parts_s,
        }

    # 5. Physical cutoff-ratio profile r_c = R_c,He,A / R_c,p,A in {0.5, 1.0, 2.0, 4.0, 8.0} (12 params)
    def make_Q_m3d_rc(rc_ratio):
        def Q_rc(p):
            lnApA, gpA, lnRcpA, lnAheA, gheA, lnAoA, gOA, co_r, lnApB, gB, lnRcB, lnAheB = p
            RcpA = np.exp(lnRcpA)
            RcheA = rc_ratio * RcpA
            spA = lambda R: ((R / 100.0) ** (-gpA)) * np.exp(-np.clip(R / RcpA, 0.0, 200.0))
            sheA = lambda R: ((R / 100.0) ** (-gheA)) * np.exp(-np.clip(R / RcheA, 0.0, 200.0))
            soA = lambda R: ((R / 100.0) ** (-gOA)) * np.exp(-np.clip(R / RcheA, 0.0, 200.0))
            sB = lambda R: ((R / 100.0) ** (-gB)) * np.exp(-np.clip(R / np.exp(lnRcB), 0.0, 200.0))
            AoB = np.exp(lnAheB) / 28.0
            return {
                "p": lambda R: np.exp(lnApA) * spA(R) + np.exp(lnApB) * sB(R),
                "He4": lambda R: np.exp(lnAheA) * sheA(R) + np.exp(lnAheB) * sB(R),
                "O": lambda R: np.exp(lnAoA) * soA(R) + AoB * sB(R),
                "N": lambda R: 0.08 * (np.exp(lnAoA) * soA(R) + AoB * sB(R)),
                "C": lambda R: co_r * (np.exp(lnAoA) * soA(R) + AoB * sB(R)),
            }
        return Q_rc

    Rg_opt = np.geomspace(1.0, 2e7, 160)
    b_12_rc = [
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(1e9)),
        (-25, 2), (1.9, 2.8),
        (-28, 0), (1.9, 2.8), (0.5, 1.1),
        (-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2),
    ]
    lo_12 = np.array([b[0] for b in b_12_rc])
    hi_12 = np.array([b[1] for b in b_12_rc])
    m3d_rc_profile = {}
    for hm in ["EPOS-LHC", "QGSJet-II-04", "SIBYLL-2.3d"]:
        ds_h = build_master_dataset(data, lhaaso_model=hm, R_min_ams=15.0)
        p_sep = p1["regime2_full_gev_pev"][hm]["models"]["M3d_FreeO_SepCut"]["params"]
        p_sh = p1["regime2_full_gev_pev"][hm]["models"]["M3d_FreeO_SharedCut"]["params"]
        rows_rc = []
        for rc in [0.5, 1.0, 2.0, 4.0, 8.0]:
            Q_fn = make_Q_m3d_rc(rc)
            def lf_rc(p):
                for v, (lo, hi) in zip(p, b_12_rc):
                    if not (lo <= v <= hi):
                        return 1e12
                return evaluate_joint_chi2(tm_f, Rg_opt, Q_fn(p), ds_h, True)[0]
            def lfull_rc(p):
                for v, (lo, hi) in zip(p, b_12_rc):
                    if not (lo <= v <= hi):
                        return 1e12
                return evaluate_joint_chi2(tm_f, Rg, Q_fn(p), ds_h, True)[0]
            s1 = [p_sep[0], p_sep[1], p_sep[2], p_sep[3], p_sep[4], p_sep[6], p_sep[7], p_sep[8], p_sep[9], p_sep[10], p_sep[11], p_sep[12]]
            s2 = [p_sep[0], p_sep[1], np.clip(p_sep[5] - np.log(rc), np.log(3.1e3), np.log(9e8)),
                  p_sep[3], p_sep[4], p_sep[6], p_sep[7], p_sep[8], p_sep[9], p_sep[10], p_sep[11], p_sep[12]]
            s3 = list(p_sh)
            bx, bf = None, 1e30
            for st in [s1, s2, s3]:
                stc = np.clip(st, lo_12 + 1e-5, hi_12 - 1e-5)
                r1 = minimize(lf_rc, stc, method="Powell", bounds=b_12_rc, options={"maxiter": 20, "ftol": 1e-3})
                r2 = minimize(lf_rc, np.clip(r1.x, lo_12, hi_12), method="Nelder-Mead", options={"maxiter": 2000, "xatol": 2e-4, "fatol": 5e-3})
                if r2.fun < bf:
                    bx, bf = r2.x, float(r2.fun)
                r3 = minimize(lf_rc, stc, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 2e-4, "fatol": 5e-3})
                if r3.fun < bf:
                    bx, bf = r3.x, float(r3.fun)
            rf = minimize(lfull_rc, bx, method="Nelder-Mead", options={"maxiter": 800, "xatol": 1e-4, "fatol": 1e-3})
            c2_rc, pt_rc, _ = evaluate_joint_chi2(tm_f, Rg, Q_fn(rf.x), ds_h, True)
            rows_rc.append({
                "r_c_He_over_p": rc, "n_params": 12,
                "chi2": float(c2_rc), "AIC": float(c2_rc + 24.0),
                "RcpA_TV": float(np.exp(rf.x[2]) / 1e3), "RcheA_TV": float(rc * np.exp(rf.x[2]) / 1e3),
                "gB": float(rf.x[9]), "cal_HHe": float(pt_rc["cal_HHe"]), "lha_H_He": float(pt_rc["lha_H_He"]),
            })
        m3d_rc_profile[hm] = rows_rc

    # 6. Symmetric deep full-grid polish audit (Nelder-Mead + Powell + NM on N_R=400 inside exact original bounds)
    b_M2d = [(-15, 2), (1.9, 2.8), (np.log(5e3), np.log(5e6)), (-15, 2), (-18, 0),
             (0.4, 1.2), (np.log(0.05), np.log(500.0)), (0.01, 0.80),
             (-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2)]
    b_M3c = [
        (-25, 2), (1.9, 2.9), (np.log(2e3), np.log(1e9)),
        (-30, 2), (1.7, 2.8), (np.log(5e3), np.log(1e9)),
        (-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)),
        (-30, 2), (-25, 2), (-30, 2),
        (-32, 0), (-28, 0), (0.5, 1.1),
    ]
    b_M3b = [(-25, 2), (1.8, 2.9), (np.log(2e3), np.log(1e9)),
             (-25, 2), (1.5, 2.7), (np.log(5e3), np.log(1e9)),
             (-25, 2), (-25, 2), (-28, 0), (-28, 0), (0.5, 1.1)]
    b_M1c = [(-15, 2), (-15, 2), (-18, 0), (0.5, 1.1), (0.0, 0.9), (np.log(1e-3), np.log(5.0)),
             (np.log(5e3), np.log(1e9)), (0.3, 15.0), (10.0, 200.0),
             (-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2)]

    def make_Q_m2d(p2m):
        lnAp, g0, lnRcut, lnAhe, lnAo, co2, lnDel, s_grad, lnApP, gP, lnRcP, lnAheP = p2m
        Rcut, Del = np.exp(lnRcut), np.exp(lnDel)
        base = lambda R: ((R / 100.0) ** (-g0)) * np.exp(-np.clip(R / Rcut, 0.0, 200.0))
        enh = lambda R: 1.0 + Del * ((R / Rcut) ** s_grad)
        sP = lambda R: ((R / 100.0) ** (-gP)) * np.exp(-np.clip(R / np.exp(lnRcP), 0.0, 200.0))
        AoP = np.exp(lnAheP) / 28.0
        return {
            "p": lambda R: np.exp(lnAp) * base(R) + np.exp(lnApP) * sP(R),
            "He4": lambda R: np.exp(lnAhe) * base(R) * enh(R) + np.exp(lnAheP) * sP(R),
            "O": lambda R: np.exp(lnAo) * base(R) * enh(R) + AoP * sP(R),
            "N": lambda R: 0.08 * (np.exp(lnAo) * base(R) * enh(R) + AoP * sP(R)),
            "C": lambda R: co2 * np.exp(lnAo) * base(R) * enh(R) + co2 * AoP * sP(R),
        }

    def make_Q_m3b(p):
        lnApA, gA, lnRcA, lnApB, gB, lnRcB, lnAheA, lnAheB, lnAoA, lnAoB, co_r = p
        sA = lambda R: ((R / 100.0) ** (-gA)) * np.exp(-np.clip(R / np.exp(lnRcA), 0.0, 200.0))
        sB = lambda R: ((R / 100.0) ** (-gB)) * np.exp(-np.clip(R / np.exp(lnRcB), 0.0, 200.0))
        return {
            "p": lambda R: np.exp(lnApA) * sA(R) + np.exp(lnApB) * sB(R),
            "He4": lambda R: np.exp(lnAheA) * sA(R) + np.exp(lnAheB) * sB(R),
            "O": lambda R: np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R),
            "N": lambda R: 0.08 * (np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R)),
            "C": lambda R: co_r * (np.exp(lnAoA) * sA(R) + np.exp(lnAoB) * sB(R)),
        }

    def make_Q_m1c_unsat(p):
        lnAp, lnAhe, lnAo, co_r, dq_nl, lnRinj, lnRmax0, beta_R, Mmax, lnApP, gP, lnRcP, lnAheP = p
        Np, Nhe = m1_sedov_spectra_pair(Rg, M_min=3.8, M_max=Mmax, R_inj=np.exp(lnRinj), dq_nl=dq_nl,
                                        R_max0=np.exp(lnRmax0), beta_R=beta_R, sat_ratio=None, n_M=200)
        sp = Np / np.interp(np.log(100.0), lnRg, Np)
        she = Nhe / np.interp(np.log(100.0), lnRg, Nhe)
        sP = ((Rg / 100.0) ** (-gP)) * np.exp(-np.clip(Rg / np.exp(lnRcP), 0.0, 200.0))
        AoP = np.exp(lnAheP) / 28.0
        return {
            "p": lambda R: np.exp(lnAp) * sp + np.exp(lnApP) * sP,
            "He4": lambda R: np.exp(lnAhe) * she + np.exp(lnAheP) * sP,
            "O": lambda R: np.exp(lnAo) * she + AoP * sP,
            "N": lambda R: 0.08 * (np.exp(lnAo) * she + AoP * sP),
            "C": lambda R: co_r * (np.exp(lnAo) * she + AoP * sP),
        }

    def deep_polish(q_fn, p0, bounds, ds_h, nm1=1800, pw=12, nm2=1400):
        lo_a = np.array([b[0] for b in bounds])
        hi_a = np.array([b[1] for b in bounds])
        def f(p):
            for v, (lo, hi) in zip(p, bounds):
                if not (lo <= v <= hi):
                    return 1e12
            return evaluate_joint_chi2(tm_f, Rg, q_fn(p), ds_h, True)[0]
        r1 = minimize(f, p0, method="Nelder-Mead", options={"maxiter": nm1, "xatol": 1e-4, "fatol": 1e-3})
        r2 = minimize(f, np.clip(r1.x, lo_a, hi_a), method="Powell", bounds=bounds, options={"maxiter": pw, "ftol": 1e-4})
        r3 = minimize(f, np.clip(r2.x, lo_a, hi_a), method="Nelder-Mead", options={"maxiter": nm2, "xatol": 1e-4, "fatol": 1e-3})
        best = r3 if r3.fun < r1.fun else r1
        c2_b, pt_b, lis_b = evaluate_joint_chi2(tm_f, Rg, q_fn(best.x), ds_h, True)
        return best.x, float(c2_b), pt_b, lis_b

    deep_polish_audit = {}
    deep_epos_params = {}
    for hm in ["EPOS-LHC", "QGSJet-II-04", "SIBYLL-2.3d"]:
        ds_h = build_master_dataset(data, lhaaso_model=hm, R_min_ams=15.0)
        deep_polish_audit[hm] = {}
        # M2e_WN_PeVatron (12p)
        m2e_orig = p2["regime2_full_gev_pev"][hm]["models"]["M2e_WN_PeVatron"]
        x2, c2, pt2, lis2 = deep_polish(make_Q_m2e, m2e_orig["params"], b_M2d, ds_h)
        heo2 = lis2["He"] / lis2["O"]
        deep_polish_audit[hm]["M2e_WN_PeVatron"] = {
            "n_params": 12, "chi2_baseline": float(m2e_orig["chi2"]),
            "chi2_deep": c2, "AIC_deep": float(c2 + 24.0), "BIC_deep": float(c2 + 12 * np.log(317)),
            "derived": {
                "g0": float(x2[1]), "Rcut_TV": float(np.exp(x2[2]) / 1e3),
                "Delta_enr_at_Rcut": float(np.exp(x2[6])), "s_grad_k_over_alpha": float(x2[7]),
                "g_PeV": float(x2[9]), "Rc_PeV_PV": float(np.exp(x2[10]) / 1e6),
                "HHe_PeV": float(np.exp(x2[8] - x2[11])),
            },
            "parts": pt2,
            "HeO_pred": {k: float(np.interp(np.log(r), lnRg, heo2)) for k, r in zip(heo_keys, heo_grid_R)},
        }
        # M3c_Univ3_Cut (15p)
        m3c_orig = p1["regime2_full_gev_pev"][hm]["models"]["M3c_Univ3_Cut"]
        x3, c3, pt3, lis3 = deep_polish(make_Q_m3c, m3c_orig["params"], b_M3c, ds_h)
        heo3 = lis3["He"] / lis3["O"]
        deep_polish_audit[hm]["M3c_Univ3_Cut"] = {
            "n_params": 15, "chi2_baseline": float(m3c_orig["chi2"]),
            "chi2_deep": c3, "AIC_deep": float(c3 + 30.0), "BIC_deep": float(c3 + 15 * np.log(317)),
            "derived": {
                "gA": float(x3[1]), "RcA_TV": float(np.exp(x3[2]) / 1e3),
                "gB": float(x3[4]), "RcB_TV": float(np.exp(x3[5]) / 1e3),
                "gC": float(x3[7]), "RcC_PV": float(np.exp(x3[8]) / 1e6),
                "HHe_A": float(np.exp(x3[0] - x3[9])),
                "HHe_B": float(np.exp(x3[3] - x3[10])),
                "HHe_C": float(np.exp(x3[6] - x3[11])),
                "E_He_B_over_A": float(np.exp((x3[10] - x3[9]) - (x3[3] - x3[0]))),
                "HeO_A": float(np.exp(x3[9] - x3[12])),
                "HeO_B": float(np.exp(x3[10] - x3[13])),
            },
            "parts": pt3,
            "HeO_pred": {k: float(np.interp(np.log(r), lnRg, heo3)) for k, r in zip(heo_keys, heo_grid_R)},
        }
        # M3d_FreeO_SepCut (13p)
        m3d_orig = p1["regime2_full_gev_pev"][hm]["models"]["M3d_FreeO_SepCut"]
        xd, cd, ptd, _ = deep_polish(lambda p: make_Q_m3d_freeO(p, "he"), m3d_orig["params"], b_sep, ds_h, nm1=1200, pw=8, nm2=1000)
        deep_polish_audit[hm]["M3d_FreeO_SepCut"] = {
            "n_params": 13, "chi2_baseline": float(m3d_orig["chi2"]),
            "chi2_deep": cd, "AIC_deep": float(cd + 26.0), "BIC_deep": float(cd + 13 * np.log(317)),
            "parts": ptd,
        }
        # Excluded controls: M2d, M3b, M1c_unsat
        m2d_orig = p2["regime2_full_gev_pev"][hm]["models"]["M2d_M2c_PeVatron"]
        x2d, c2d, pt2d, _ = deep_polish(make_Q_m2d, m2d_orig["params"], b_M2d, ds_h, nm1=1400, pw=10, nm2=1000)
        deep_polish_audit[hm]["M2d_M2c_PeVatron"] = {
            "n_params": 12, "chi2_baseline": float(m2d_orig["chi2"]),
            "chi2_deep": c2d, "AIC_deep": float(c2d + 24.0), "parts": pt2d,
        }
        m3b_orig = p1["regime2_full_gev_pev"][hm]["models"]["M3b_Univ2_Cut"]
        x3b, c3b, pt3b, _ = deep_polish(make_Q_m3b, m3b_orig["params"], b_M3b, ds_h, nm1=1400, pw=10, nm2=1000)
        deep_polish_audit[hm]["M3b_Univ2_Cut"] = {
            "n_params": 11, "chi2_baseline": float(m3b_orig["chi2"]),
            "chi2_deep": c3b, "AIC_deep": float(c3b + 22.0), "parts": pt3b,
        }
        m1c_orig = p2["regime2_full_gev_pev"][hm]["models"]["M1c_M1unsat_PeV"]
        x1c, c1c, pt1c, _ = deep_polish(make_Q_m1c_unsat, m1c_orig["params"], b_M1c, ds_h, nm1=900, pw=6, nm2=600)
        deep_polish_audit[hm]["M1c_M1unsat_PeV"] = {
            "n_params": 13, "chi2_baseline": float(m1c_orig["chi2"]),
            "chi2_deep": c1c, "AIC_deep": float(c1c + 26.0), "parts": pt1c,
        }
        if hm == "EPOS-LHC":
            deep_epos_params = {"M2e": x2, "M3c": x3, "M3d_Sep": xd,
                                "M3d_Sh": np.array(p1["regime2_full_gev_pev"][hm]["models"]["M3d_FreeO_SharedCut"]["params"])}

    # 7. Differential cross-section / grammage systematic sensitivity check on EPOS-LHC surviving-model ranking
    xs_ranking_check = []
    for case_lbl, b_m, p_mb in [
        ("fiducial_b1.00_p29", 1.0, 29.0),
        ("high_Xesc_b0.85_p29", 0.85, 29.0),
        ("low_Xesc_b1.15_p29", 1.15, 29.0),
        ("catastrophic_p41", 1.0, 41.0),
    ]:
        tm_c = NuclearTransportModel(
            D0_over_H=cal["D0_over_H_at_4GV"] * b_m, H_kpc=4.0, delta1=cal["delta1"], delta2=cal["delta2"],
            Rb_GV=cal["Rb_GV"], Rl_GV=cal["Rl_GV"], eta=cal["eta"], phi_GV=cal["phi_GV"],
            b_prod_scale=cal["b_prod_scale"] * b_m, he3_prod_scale=cal["he3_prod_scale"], p_base_mb=p_mb,
        )
        def _refit(q_fn, p_init, bnds):
            r = minimize(
                lambda p: evaluate_joint_chi2(tm_c, Rg, q_fn(p), ds_ep, True)[0] if all(lo <= v <= hi for v, (lo, hi) in zip(p, bnds)) else 1e12,
                p_init, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 1e-4, "fatol": 1e-3},
            )
            return r.x, float(r.fun)
        x_d, c_d = _refit(lambda p: make_Q_m3d_freeO(p, "he"), deep_epos_params["M3d_Sep"], b_sep)
        _, c_2 = _refit(make_Q_m2e, deep_epos_params["M2e"], b_M2d)
        _, c_3 = _refit(make_Q_m3c, deep_epos_params["M3c"], b_M3c)
        _, c_s = _refit(Q_m3d_shared, deep_epos_params["M3d_Sh"], b_12_rc)
        xs_ranking_check.append({
            "case": case_lbl, "b_prod_mult": b_m, "p_base_mb": p_mb,
            "X_esc_100GV": float(tm_c.X_esc(100.0, 12.0, 6.0)),
            "chi2_M2e_deep": c_2, "chi2_M3d_FreeO_SepCut": c_d,
            "chi2_M3c_deep": c_3, "chi2_M3d_FreeO_SharedCut": c_s,
            "M3d_Sep_dG_HeO": float(x_d[4] - x_d[7]),
        })

    # 8. Deep-polished N_R convergence (EPOS-LHC), 12-param He-only anomaly check (gOA = gpA), and 50-250 TV H/He trough predictions
    Qm2_deep_ep = make_Q_m2e(deep_epos_params["M2e"])
    Qm3_deep_ep = make_Q_m3c(deep_epos_params["M3c"])
    c2d_ref = evaluate_joint_chi2(tm_f, np.geomspace(1.0, 2e7, 1600), Qm2_deep_ep, ds_ep, True)[0]
    c3d_ref = evaluate_joint_chi2(tm_f, np.geomspace(1.0, 2e7, 1600), Qm3_deep_ep, ds_ep, True)[0]
    conv_deep = []
    for nR in [160, 200, 400, 800, 1600]:
        Rg_n = np.geomspace(1.0, 2e7, nR)
        c2n = evaluate_joint_chi2(tm_f, Rg_n, Qm2_deep_ep, ds_ep, True)[0]
        c3n = evaluate_joint_chi2(tm_f, Rg_n, Qm3_deep_ep, ds_ep, True)[0]
        conv_deep.append({
            "n_R": nR,
            "chi2_M2e_deep": float(c2n), "rel_diff_M2e_deep": float(abs(c2n / c2d_ref - 1.0)),
            "chi2_M3c_deep": float(c3n), "rel_diff_M3c_deep": float(abs(c3n / c3d_ref - 1.0)),
        })

    # 12-param M3d with gOA = gpA (only He harder, separate p & He cutoffs)
    b_12_he = [
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(1e9)),
        (-25, 2), (1.9, 2.8), (np.log(3e3), np.log(1e9)),
        (-28, 0), (0.5, 1.1),
        (-30, 2), (1.5, 2.5), (np.log(3e5), np.log(3e7)), (-30, 2),
    ]
    def make_Q_m3d_gO_eq_gp(p12):
        lnApA, gpA, lnRcpA, lnAheA, gheA, lnRcheA, lnAoA, co_r, lnApB, gB, lnRcB, lnAheB = p12
        return make_Q_m3d_freeO([lnApA, gpA, lnRcpA, lnAheA, gheA, lnRcheA, lnAoA, gpA, co_r, lnApB, gB, lnRcB, lnAheB], "he")

    m3d_gO_eq_gp = {}
    for lbl, hm, lh, mdict in [
        ("RegimeI", "EPOS-LHC", False, p1["regime1_direct_space"]["models"]),
        ("EPOS-LHC", "EPOS-LHC", True, p1["regime2_full_gev_pev"]["EPOS-LHC"]["models"]),
        ("QGSJet-II-04", "QGSJet-II-04", True, p1["regime2_full_gev_pev"]["QGSJet-II-04"]["models"]),
        ("SIBYLL-2.3d", "SIBYLL-2.3d", True, p1["regime2_full_gev_pev"]["SIBYLL-2.3d"]["models"]),
    ]:
        ds_h = build_master_dataset(data, lhaaso_model=hm, R_min_ams=15.0)
        pf = mdict["M3d_FreeO_SepCut"]["params"]
        p0_12 = [pf[0], 0.5 * (pf[1] + pf[7]), pf[2], pf[3], pf[4], pf[5], pf[6], pf[8], pf[9], pf[10], pf[11], pf[12]]
        def f12(p):
            for v, (lo, hi) in zip(p, b_12_he):
                if not (lo <= v <= hi):
                    return 1e12
            return evaluate_joint_chi2(tm_f, Rg, make_Q_m3d_gO_eq_gp(p), ds_h, lh)[0]
        r12 = minimize(f12, p0_12, method="Nelder-Mead", options={"maxiter": 2500, "xatol": 1e-4, "fatol": 1e-3})
        c12, pt12, _ = evaluate_joint_chi2(tm_f, Rg, make_Q_m3d_gO_eq_gp(r12.x), ds_h, lh)
        m3d_gO_eq_gp[lbl] = {
            "n_params": 12, "chi2": float(c12), "AIC": float(c12 + 24.0),
            "gp_eq_gO": float(r12.x[1]), "gheA": float(r12.x[4]),
            "dG_pO_minus_He": float(r12.x[1] - r12.x[4]),
            "RcpA_TV": float(np.exp(r12.x[2]) / 1e3), "RcheA_TV": float(np.exp(r12.x[5]) / 1e3),
            "parts": pt12,
        }

    # Exact H/He(50, 80, 120, 180, 250 TV) trough predictions (EPOS-LHC)
    trough_R = [5e4, 8e4, 1.2e5, 1.8e5, 2.5e5]
    trough_keys = ["50TV", "80TV", "120TV", "180TV", "250TV"]
    hhe_trough_epos = {}
    for lbl, qd in [
        ("M2e_WN_PeVatron_deep", Qm2_deep_ep),
        ("M3d_FreeO_SepCut", make_Q_m3d_freeO(deep_epos_params["M3d_Sep"], "he")),
        ("M3c_Univ3_Cut_deep", Qm3_deep_ep),
    ]:
        lis_t = tm_f.propagate_network(Rg, qd)
        hhe_t = lis_t["p"] / lis_t["He"]
        hhe_trough_epos[lbl] = {k: float(np.interp(np.log(r), lnRg, hhe_t)) for k, r in zip(trough_keys, trough_R)}

    # 9. M3c composition & cutoff-structure diagnostics (Point 1):
    #    (a) Exact check of the EPOS-LHC E_He=4.0 point in Q_M3c parameter order
    p_m3c_rev = [
        -4.19114142, 2.37231928, 10.68598442, -7.14763246, 1.98465756,
        12.42657824, -7.74837550, 1.90677171, 15.51002812, -5.73726644,
        -7.30746312, -9.19309886, -8.69911435, -12.07280974, 0.81024206,
    ]
    c2_rev, pt_rev, lis_rev = evaluate_joint_chi2(tm_f, Rg, make_Q_m3c(p_m3c_rev), ds_ep, True)
    heo_rev = lis_rev["He"] / lis_rev["O"]
    hhe_rev = lis_rev["p"] / lis_rev["He"]
    m3c_rev_check = {
        "params": p_m3c_rev, "chi2": float(c2_rev),
        "AIC": float(c2_rev + 30.0), "BIC": float(c2_rev + 15 * np.log(317)),
        "in_original_bounds": bool(all(lo <= v <= hi for v, (lo, hi) in zip(p_m3c_rev, b_M3c))),
        "derived": {
            "gA": float(p_m3c_rev[1]), "RcA_TV": float(np.exp(p_m3c_rev[2]) / 1e3),
            "gB": float(p_m3c_rev[4]), "RcB_TV": float(np.exp(p_m3c_rev[5]) / 1e3),
            "gC": float(p_m3c_rev[7]), "RcC_PV": float(np.exp(p_m3c_rev[8]) / 1e6),
            "HHe_A": float(np.exp(p_m3c_rev[0] - p_m3c_rev[9])),
            "HHe_B": float(np.exp(p_m3c_rev[3] - p_m3c_rev[10])),
            "HHe_C": float(np.exp(p_m3c_rev[6] - p_m3c_rev[11])),
            "E_He_B_over_A": float(np.exp((p_m3c_rev[10] - p_m3c_rev[9]) - (p_m3c_rev[3] - p_m3c_rev[0]))),
            "HeO_A": float(np.exp(p_m3c_rev[9] - p_m3c_rev[12])),
            "HeO_B": float(np.exp(p_m3c_rev[10] - p_m3c_rev[13])),
        },
        "parts": pt_rev,
        "HeO_pred": {k: float(np.interp(np.log(r), lnRg, heo_rev)) for k, r in zip(heo_keys, heo_grid_R)},
        "HHe_trough": {k: float(np.interp(np.log(r), lnRg, hhe_rev)) for k, r in zip(trough_keys, trough_R)},
    }

    #    (b) Fixed-E_He profile scans across all 3 LHAASO models
    def fit_m3c_fixed_E(E_val, ds_h, p_init):
        idxs = [0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14]
        b14 = [b_M3c[i] for i in idxs]
        lo14, hi14 = np.array([b[0] for b in b14]), np.array([b[1] for b in b14])
        def unpack(q):
            p = np.zeros(15)
            for k, i in enumerate(idxs):
                p[i] = q[k]
            p[3] = p[10] + (p[0] - p[9]) - np.log(E_val)
            return p
        def f_opt(q, grid):
            for v, (lo, hi) in zip(q, b14):
                if not (lo <= v <= hi):
                    return 1e12
            p = unpack(q)
            if not (b_M3c[3][0] <= p[3] <= b_M3c[3][1]):
                return 1e12
            return evaluate_joint_chi2(tm_f, grid, make_Q_m3c(p), ds_h, True)[0]
        q0 = np.clip([p_init[i] for i in idxs], lo14 + 1e-5, hi14 - 1e-5)
        r1 = minimize(lambda q: f_opt(q, Rg_opt), q0, method="Powell", bounds=b14, options={"maxiter": 12, "ftol": 1e-4})
        r2 = minimize(lambda q: f_opt(q, Rg), np.clip(r1.x, lo14, hi14), method="Nelder-Mead",
                      options={"maxiter": 1200, "xatol": 1e-4, "fatol": 1e-3})
        pf = unpack(r2.x)
        c2_e, pt_e, lis_e = evaluate_joint_chi2(tm_f, Rg, make_Q_m3c(pf), ds_h, True)
        return pf, float(c2_e), pt_e, lis_e

    m3c_enrichment_profile = {}
    for hm, E_list in [
        ("EPOS-LHC", [1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0, 20.0, 100.0]),
        ("QGSJet-II-04", [2.0, 3.0, 4.0, 6.0, 10.0, 20.0]),
        ("SIBYLL-2.3d", [2.0, 3.0, 4.0, 6.0, 10.0, 20.0]),
    ]:
        ds_h = build_master_dataset(data, lhaaso_model=hm, R_min_ams=15.0)
        p_cur = list(p_m3c_rev)
        rows_e = []
        for Ev in E_list:
            pf, c2_e, pt_e, lis_e = fit_m3c_fixed_E(Ev, ds_h, p_cur)
            p_cur = pf.tolist()
            row = {
                "E_He": float(Ev), "chi2": c2_e, "AIC_15p": float(c2_e + 30.0),
                "gA": float(pf[1]), "RcA_TV": float(np.exp(pf[2]) / 1e3),
                "gB": float(pf[4]), "RcB_TV": float(np.exp(pf[5]) / 1e3),
                "gC": float(pf[7]), "RcC_PV": float(np.exp(pf[8]) / 1e6),
                "HHe_A": float(np.exp(pf[0] - pf[9])), "HHe_C": float(np.exp(pf[6] - pf[11])),
                "HeO_B": float(np.exp(pf[10] - pf[13])),
                "cal_HHe": float(pt_e["cal_HHe"]), "dam_H_He": float(pt_e["dam_H_He"]),
                "lha_H_He": float(pt_e["lha_H_He"]),
            }
            if Ev == 4.0:
                heo_e = lis_e["He"] / lis_e["O"]
                row["HeO_pred"] = {k: float(np.interp(np.log(r), lnRg, heo_e)) for k, r in zip(heo_keys, heo_grid_R)}
            rows_e.append(row)
        m3c_enrichment_profile[hm] = rows_e

    #    (c) Fixed-He/O_B profile on EPOS-LHC
    m3c_heoB_profile = []
    for hv in [28.0, 45.0, 70.0, 120.0]:
        idxs = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14]
        b14 = [b_M3c[i] for i in idxs]
        lo14, hi14 = np.array([b[0] for b in b14]), np.array([b[1] for b in b14])
        def unpack_h(q, hval=hv):
            p = np.zeros(15)
            for k, i in enumerate(idxs):
                p[i] = q[k]
            p[13] = p[10] - np.log(hval)
            return p
        def f_h(q, grid):
            for v, (lo, hi) in zip(q, b14):
                if not (lo <= v <= hi):
                    return 1e12
            return evaluate_joint_chi2(tm_f, grid, make_Q_m3c(unpack_h(q)), ds_ep, True)[0]
        q0 = np.clip([p_m3c_rev[i] for i in idxs], lo14 + 1e-5, hi14 - 1e-5)
        r1 = minimize(lambda q: f_h(q, Rg_opt), q0, method="Powell", bounds=b14, options={"maxiter": 12, "ftol": 1e-4})
        r2 = minimize(lambda q: f_h(q, Rg), np.clip(r1.x, lo14, hi14), method="Nelder-Mead",
                      options={"maxiter": 1200, "xatol": 1e-4, "fatol": 1e-3})
        pf = unpack_h(r2.x)
        c2_h, pt_h, _ = evaluate_joint_chi2(tm_f, Rg, make_Q_m3c(pf), ds_ep, True)
        m3c_heoB_profile.append({
            "HeO_B": float(hv), "chi2": float(c2_h),
            "E_He": float(np.exp((pf[10] - pf[9]) - (pf[3] - pf[0]))),
            "RcA_TV": float(np.exp(pf[2]) / 1e3), "RcB_TV": float(np.exp(pf[5]) / 1e3),
            "ams_HeO": float(pt_h["ams_HeO"]), "ams_O": float(pt_h["ams_O"]),
            "dam_H_He": float(pt_h["dam_H_He"]),
        })

    #    (d) Two-cutoff M3c (RcA = RcB, 14 params; strictly nests M2e_WN_PeVatron as ApB, AoB -> 0)
    m3c_two_cutoff = {}
    for hm in ["EPOS-LHC", "QGSJet-II-04", "SIBYLL-2.3d"]:
        ds_h = build_master_dataset(data, lhaaso_model=hm, R_min_ams=15.0)
        p2_exact = p2["regime2_full_gev_pev"][hm]["models"]["M2e_WN_PeVatron"]["params"]
        lnAp2, g0, lnRc, lnAhe2, lnAo2, co2, lnDel, s_g, lnApP, gP, lnRcP, lnAheP = p2_exact
        idxs = [0, 1, 2, 3, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14]
        b14 = [b_M3c[i] for i in idxs]
        lo14, hi14 = np.array([b[0] for b in b14]), np.array([b[1] for b in b14])
        def unpack_2c(q):
            p = np.zeros(15)
            for k, i in enumerate(idxs):
                p[i] = q[k]
            p[5] = p[2]
            return p
        def f_2c(q, grid):
            for v, (lo, hi) in zip(q, b14):
                if not (lo <= v <= hi):
                    return 1e12
            return evaluate_joint_chi2(tm_f, grid, make_Q_m3c(unpack_2c(q)), ds_h, True)[0]
        # Exact algebraic embedding of M2e_WN_PeVatron inside M3c(RcA = RcB):
        # He4_A + He4_B = exp(lnAhe2)*(R/100)^(-g0)*[1 + exp(lnDel)*(R/Rcut)^s_g]*exp(-R/Rcut)
        p_emb = [
            lnAp2, g0, lnRc, -29.9, max(1.701, g0 - s_g), lnRc, lnApP, gP, lnRcP,
            lnAhe2, lnAhe2 + lnDel + s_g * (np.log(100.0) - lnRc), lnAheP,
            lnAo2, -27.9, co2,
        ]
        p_mod = list(p_m3c_rev)
        p_mod[2] = np.log(1.45e5)
        bx, bf = None, 1e30
        for st in [p_emb, p_mod]:
            q0 = np.clip([st[i] for i in idxs], lo14 + 1e-4, hi14 - 1e-4)
            # Direct full-grid NM from exact embedding guarantees chi2 <= M2e!
            r0 = minimize(lambda q: f_2c(q, Rg), q0, method="Nelder-Mead",
                          options={"maxiter": 1200, "xatol": 1e-4, "fatol": 1e-3})
            if r0.fun < bf:
                bx, bf = r0.x, float(r0.fun)
            r1 = minimize(lambda q: f_2c(q, Rg_opt), q0, method="Powell", bounds=b14, options={"maxiter": 14, "ftol": 1e-4})
            r2 = minimize(lambda q: f_2c(q, Rg), np.clip(r1.x, lo14, hi14), method="Nelder-Mead",
                          options={"maxiter": 1200, "xatol": 1e-4, "fatol": 1e-3})
            if r2.fun < bf:
                bx, bf = r2.x, float(r2.fun)
        pf = unpack_2c(bx)
        c2_2c, pt_2c, _ = evaluate_joint_chi2(tm_f, Rg, make_Q_m3c(pf), ds_h, True)
        m3c_two_cutoff[hm] = {
            "n_params": 14, "chi2": float(c2_2c), "AIC": float(c2_2c + 28.0),
            "BIC": float(c2_2c + 14 * np.log(317)),
            "RcAB_TV": float(np.exp(pf[2]) / 1e3), "RcC_PV": float(np.exp(pf[8]) / 1e6),
            "gA": float(pf[1]), "gB": float(pf[4]), "gC": float(pf[7]),
            "E_He": float(np.exp((pf[10] - pf[9]) - (pf[3] - pf[0]))),
            "parts": pt_2c,
        }

    #    (e) Joint two-cutoff (RcA = RcB) + fixed-E_He trade-off profile on EPOS-LHC
    m3c_two_cutoff_enr_epos = []
    idxs13 = [0, 1, 2, 4, 6, 7, 8, 9, 10, 11, 12, 13, 14]
    b13 = [b_M3c[i] for i in idxs13]
    lo13, hi13 = np.array([b[0] for b in b13]), np.array([b[1] for b in b13])
    p_cur13 = list(p_m3c_rev)
    p_cur13[2] = np.log(1.2e5)
    for Ev in [3.0, 4.0, 6.0, 10.0, 20.0]:
        def unpack_13(q, eval_E=Ev):
            p = np.zeros(15)
            for k, i in enumerate(idxs13):
                p[i] = q[k]
            p[5] = p[2]
            p[3] = p[10] + (p[0] - p[9]) - np.log(eval_E)
            return p
        def f_13(q, grid):
            for v, (lo, hi) in zip(q, b13):
                if not (lo <= v <= hi):
                    return 1e12
            p = unpack_13(q)
            if not (b_M3c[3][0] <= p[3] <= b_M3c[3][1]):
                return 1e12
            return evaluate_joint_chi2(tm_f, grid, make_Q_m3c(p), ds_ep, True)[0]
        q0 = np.clip([p_cur13[i] for i in idxs13], lo13 + 1e-5, hi13 - 1e-5)
        r1 = minimize(lambda q: f_13(q, Rg_opt), q0, method="Powell", bounds=b13, options={"maxiter": 15, "ftol": 1e-4})
        r2 = minimize(lambda q: f_13(q, Rg), np.clip(r1.x, lo13, hi13), method="Nelder-Mead",
                      options={"maxiter": 1500, "xatol": 1e-4, "fatol": 1e-3})
        pf = unpack_13(r2.x)
        p_cur13 = pf.tolist()
        c2_13, pt_13, _ = evaluate_joint_chi2(tm_f, Rg, make_Q_m3c(pf), ds_ep, True)
        m3c_two_cutoff_enr_epos.append({
            "E_He": float(Ev), "chi2": float(c2_13), "AIC_14p": float(c2_13 + 28.0),
            "RcAB_TV": float(np.exp(pf[2]) / 1e3), "RcC_PV": float(np.exp(pf[8]) / 1e6),
            "gA": float(pf[1]), "gB": float(pf[4]), "gC": float(pf[7]),
            "HeO_B": float(np.exp(pf[10] - pf[13])),
            "cal_HHe": float(pt_13["cal_HHe"]), "dam_H_He": float(pt_13["dam_H_He"]),
            "lha_H_He": float(pt_13["lha_H_He"]),
        })

    out = {
        "observational_5decade_summary": obs_summary,
        "differential_xs_bracket": diff_xs_bracket,
        "fitted_model_N_R_convergence": conv_fitted,
        "deep_polish_N_R_convergence": conv_deep,
        "surviving_models_HeO_predictions": surviving_heo,
        "surviving_models_HHe_trough_EPOS": hhe_trough_epos,
        "m3d_O_cutoff_sensitivity": m3d_o_cut_check,
        "m3d_shared_cutoff_subPeV_basin": m3d_shared_subpev,
        "m3d_cutoff_ratio_profile": m3d_rc_profile,
        "m3d_gO_eq_gp_12p_check": m3d_gO_eq_gp,
        "deep_polish_audit": deep_polish_audit,
        "xs_grammage_ranking_check": xs_ranking_check,
        "m3c_reviewer_epos_point": m3c_rev_check,
        "m3c_enrichment_profile": m3c_enrichment_profile,
        "m3c_heoB_profile_epos": m3c_heoB_profile,
        "m3c_two_cutoff_RcA_eq_RcB": m3c_two_cutoff,
        "m3c_two_cutoff_enrichment_profile_epos": m3c_two_cutoff_enr_epos,
    }
    out_path = os.path.join(base_dir, "part3_diagnostics.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print("LHAASO rebound significances (178 TV -> 5.62 PV, two-bin diagonal stat+sys):",
          {hm: round(obs_summary["lhaaso_HHe"][hm]["rebound_sigma_178TV_to_5p6PV"], 2) for hm in obs_summary["lhaaso_HHe"]})
    print("Fitted M3d_FreeO_SepCut / M3c / M2e N_R convergence:", conv_fitted)
    print("M3c reviewer EPOS point:", round(m3c_rev_check["chi2"], 4), "E_He=", round(m3c_rev_check["derived"]["E_He_B_over_A"], 4))
    print("M3c enrichment profile:", {hm: [(r["E_He"], round(r["chi2"], 1)) for r in rows] for hm, rows in m3c_enrichment_profile.items()})
    print("M3c He/O_B profile (EPOS):", [(r["HeO_B"], round(r["chi2"], 1)) for r in m3c_heoB_profile])
    print("M3c two-cutoff (RcA=RcB):", {hm: round(v["chi2"], 2) for hm, v in m3c_two_cutoff.items()})
    print("M3d O-cutoff sensitivity:", m3d_o_cut_check)
    print("M3d SharedCut sub-PeV basin:", {k: round(v["chi2"], 2) for k, v in m3d_shared_subpev.items()})
    print("M3d cutoff-ratio profile:", {hm: [(r["r_c_He_over_p"], round(r["chi2"], 1)) for r in rows] for hm, rows in m3d_rc_profile.items()})
    print("Deep polish audit:", {hm: {m: round(v["chi2_deep"], 1) for m, v in d.items()} for hm, d in deep_polish_audit.items()})
    print("XS grammage ranking check:", xs_ranking_check)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
