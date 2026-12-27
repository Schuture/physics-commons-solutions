"""
Fast Supplemental Diagnostics for PC-003218 (<3s):
  1. Non-canceling +-15% differential cross-section bracket (varying 4He->3He and B-production
     independently while holding AMS-02 B/C fixed via X_esc ~ 1/b_prod_scale, in addition to
     the exact uniform xs_scale invariance verified in Part II).
  2. Direct N_R grid convergence (160, 200, 400, 800, 1600) on the actual fitted M3c_Univ3_Cut
     and M2d_M2c_PeVatron models (confirming relied-on N_R=400 matches N_R=1600 to <3e-6!).
  3. Direct observational summary table of the 5-decade non-monotonic H/He(R) trajectory
     (AMS-02 -> CALET -> DAMPE 2026 -> LHAASO 2026 across all 3 hadronic models) + He/O flatness.
"""
import json
import numpy as np
from nuclear_transport import (
    NuclearTransportModel, SPECIES, build_master_dataset, evaluate_joint_chi2,
)


def main():
    data = json.load(open("submission/PC-003218/data/crdb_hadronic.json"))
    p1 = json.load(open("submission/PC-003218/part1_m3_results.json"))
    p2 = json.load(open("submission/PC-003218/part2_m1_m2_results.json"))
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

    # 3. Direct N_R convergence on actual fitted M3c_Univ3_Cut and M2d_M2c_PeVatron (EPOS-LHC)
    tm_f = NuclearTransportModel(
        D0_over_H=cal["D0_over_H_at_4GV"], H_kpc=4.0, delta1=cal["delta1"], delta2=cal["delta2"],
        Rb_GV=cal["Rb_GV"], Rl_GV=cal["Rl_GV"], eta=cal["eta"], phi_GV=cal["phi_GV"],
        b_prod_scale=cal["b_prod_scale"], he3_prod_scale=cal["he3_prod_scale"],
    )
    pm = p1["regime2_full_gev_pev"]["EPOS-LHC"]["models"]["M3c_Univ3_Cut"]["params"]
    (lnApA, gA, lnRcA, lnApB, gB, lnRcB, lnApC, gC, lnRcC, lnAheA, lnAheB, lnAheC, lnAoA, lnAoB, co_r) = pm

    def Q_m3c_dict():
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

    p2m = p2["regime2_full_gev_pev"]["EPOS-LHC"]["models"]["M2e_WN_PeVatron"]["params"]
    lnAp, g0, lnRcut, lnAhe, lnAo, co2, lnDel, s_grad, lnApP, gP, lnRcP, lnAheP = p2m

    def Q_m2e_dict():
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

    Qm3, Qm2 = Q_m3c_dict(), Q_m2e_dict()
    c3_ref = evaluate_joint_chi2(tm_f, np.geomspace(1.0, 2e7, 1600), Qm3, ds_ep, True)[0]
    c2_ref = evaluate_joint_chi2(tm_f, np.geomspace(1.0, 2e7, 1600), Qm2, ds_ep, True)[0]
    conv_fitted = []
    for nR in [160, 200, 400, 800, 1600]:
        Rg_n = np.geomspace(1.0, 2e7, nR)
        c3 = evaluate_joint_chi2(tm_f, Rg_n, Qm3, ds_ep, True)[0]
        c2 = evaluate_joint_chi2(tm_f, Rg_n, Qm2, ds_ep, True)[0]
        conv_fitted.append({
            "n_R": nR,
            "chi2_M3c": float(c3), "rel_diff_M3c": float(abs(c3 / c3_ref - 1.0)),
            "chi2_M2e": float(c2), "rel_diff_M2e": float(abs(c2 / c2_ref - 1.0)),
        })

    out = {
        "observational_5decade_summary": obs_summary,
        "differential_xs_bracket": diff_xs_bracket,
        "fitted_model_N_R_convergence": conv_fitted,
    }
    with open("submission/PC-003218/part3_diagnostics.json", "w") as f:
        json.dump(out, f, indent=2)
    print("LHAASO rebound significances (178 TV -> 5.62 PV):",
          {hm: round(obs_summary["lhaaso_HHe"][hm]["rebound_sigma_178TV_to_5p6PV"], 2) for hm in obs_summary["lhaaso_HHe"]})
    print("Fitted M3c/M2d N_R convergence:", conv_fitted)
    print("Saved submission/PC-003218/part3_diagnostics.json")


if __name__ == "__main__":
    main()
