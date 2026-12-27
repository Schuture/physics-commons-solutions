#!/usr/bin/env python3
"""
Compute exact CR age distributions G(t), survival fractions F(R) = G_tilde(1/(gamma*tau_d)),
and Talbot-contour convergence checks (M = 24, 48, 96) using the fitted best-fit parameters
in data/fit_results.json (using matched-extent B_eROSITA_H2_30 as the primary two-zone model,
plus geometry-limited B_eROSITA_H2_14 for comparison).
Saves compact results to data/age_comparison.json.
"""
import json
import math
import os
import numpy as np
import mpmath as mp

from age_distributions import (
    CMS2_TO_KPC2_MYR, KMS_TO_KPC_MYR, TAU_10BE_MYR,
    f0_two_zone, f0_powerlaw_halo, f0_giant_halo_disk,
    G_giant_halo_exact, talbot_invert,
)
from cr_data import DATA_DIR, M_U_GEV

mp.mp.dps = 40


def main():
    fr = json.load(open(os.path.join(DATA_DIR, "fit_results.json")))
    s1 = fr["stage1_baseline_fits"]["S1_break"]["params"]
    b30 = fr["stage1_baseline_fits"]["B_eROSITA_H2_30"]["params"]
    b14 = fr["stage1_baseline_fits"]["B_eROSITA_H2_14"]["params"]
    c = fr["stage1_baseline_fits"]["C_McM_CGM_br"]["params"]

    t_grid = np.geomspace(0.03, 500.0, 50)
    out = {"t_Myr": t_grid.tolist(), "models_10GV": {}, "models_300GV": {}, "talbot_convergence": {}, "survival_fraction": {}}

    D0_S = (10 ** s1["log10_D0"]) * 1e28 * CMS2_TO_KPC2_MYR
    dl_S, H_S, u1_S = s1["delta"], s1["H_kpc"], s1["u1_kms"] * KMS_TO_KPC_MYR

    D0_B30 = (10 ** b30["log10_D0"]) * 1e28 * CMS2_TO_KPC2_MYR
    dl_B30, H1_B30, u1_B30 = b30["delta1"], b30["H1_kpc"], b30["u1_kms"] * KMS_TO_KPC_MYR
    u2_B30 = (10 ** b30["log10_u2_kms"]) * KMS_TO_KPC_MYR
    D2r_B30 = 10 ** b30["log10_D2_ratio"]
    H2_B30 = 30.0

    D0_B14 = (10 ** b14["log10_D0"]) * 1e28 * CMS2_TO_KPC2_MYR
    dl_B14, H1_B14, u1_B14 = b14["delta1"], b14["H1_kpc"], b14["u1_kms"] * KMS_TO_KPC_MYR
    u2_B14 = (10 ** b14["log10_u2_kms"]) * KMS_TO_KPC_MYR
    D2r_B14 = 10 ** b14["log10_D2_ratio"]
    H2_B14 = 14.0

    D0_C_1GV = (10 ** c["log10_D0_1GV"]) * 1e28 * CMS2_TO_KPC2_MYR
    dl_C, Rd_C = c["delta"], c["R_d_kpc"]
    Rb_C, dhi_C = 10 ** c["log10_Rb_GV"], c["delta_hi"]

    def D_C_at_R(R):
        return D0_C_1GV * (R ** dl_C) * (1.0 + (R / Rb_C) ** ((dl_C - dhi_C) / 0.1)) ** (-0.1)

    for label, R_GV in [("models_10GV", 10.0), ("models_300GV", 300.0)]:
        beta_R = R_GV / math.sqrt(R_GV**2 + (2.5 * M_U_GEV) ** 2)
        D_S_r = D0_S * beta_R * ((R_GV / 10.0) ** dl_S)
        D1_B30_r = D0_B30 * beta_R * ((R_GV / 10.0) ** dl_B30)
        D2_B30_r = D1_B30_r * D2r_B30
        D1_B14_r = D0_B14 * beta_R * ((R_GV / 10.0) ** dl_B14)
        D2_B14_r = D1_B14_r * D2r_B14
        D_C_r = D_C_at_R(R_GV) * beta_R

        f0S = float(mp.re(f0_two_zone(0, D_S_r, u1_S, H_S, D_S_r, u1_S, H_S, gamma_H=2.7)))
        gS = [talbot_invert(lambda s: f0_two_zone(s, D_S_r, u1_S, H_S, D_S_r, u1_S, H_S, gamma_H=2.7) / f0S, ti, M=48) for ti in t_grid]

        f0B30 = float(mp.re(f0_two_zone(0, D1_B30_r, u1_B30, H1_B30, D2_B30_r, u2_B30, H2_B30, gamma_H=2.7)))
        gB30 = [talbot_invert(lambda s: f0_two_zone(s, D1_B30_r, u1_B30, H1_B30, D2_B30_r, u2_B30, H2_B30, gamma_H=2.7) / f0B30, ti, M=48) for ti in t_grid]

        f0B30_1 = float(mp.re(f0_two_zone(0, D1_B30_r, u1_B30, H1_B30, D1_B30_r, u2_B30, H2_B30, gamma_H=2.7)))
        gB30_1 = [talbot_invert(lambda s: f0_two_zone(s, D1_B30_r, u1_B30, H1_B30, D1_B30_r, u2_B30, H2_B30, gamma_H=2.7) / f0B30_1, ti, M=48) for ti in t_grid]

        f0B14 = float(mp.re(f0_two_zone(0, D1_B14_r, u1_B14, H1_B14, D2_B14_r, u2_B14, H2_B14, gamma_H=2.7)))
        gB14 = [talbot_invert(lambda s: f0_two_zone(s, D1_B14_r, u1_B14, H1_B14, D2_B14_r, u2_B14, H2_B14, gamma_H=2.7) / f0B14, ti, M=48) for ti in t_grid]

        zc_A = 4.0
        f0A43 = float(mp.re(f0_powerlaw_halo(0, D_S_r, zc_A, 4.0 / 3.0)))
        gA43 = [talbot_invert(lambda s: f0_powerlaw_halo(s, D_S_r, zc_A, 4.0 / 3.0) / f0A43, ti, M=48) for ti in t_grid]

        gC = G_giant_halo_exact(t_grid, D_C_r, Rd_C, R_obs=8.2, n_r=150, n_phi=150).tolist()

        out[label] = {
            "R_GV": R_GV,
            "t_b_B30_Myr": 4.0 * D2_B30_r / (u2_B30 ** 2),
            "t_b_B30_D2eq1_Myr": 4.0 * D1_B30_r / (u2_B30 ** 2),
            "Pe2_B30": u2_B30 * (H2_B30 - H1_B30) / D2_B30_r,
            "t_b_B14_Myr": 4.0 * D2_B14_r / (u2_B14 ** 2),
            "Pe2_B14": u2_B14 * (H2_B14 - H1_B14) / D2_B14_r,
            "G_S1": gS,
            "G_B30": gB30,
            "G_B30_D2eq1": gB30_1,
            "G_B14": gB14,
            "G_A_alpha43": gA43,
            "G_C_giant": gC,
        }

    # Talbot contour convergence check on primary matched Model B_H2_30 at 10 GV
    D1_10 = D0_B30
    D2_10 = D0_B30 * D2r_B30
    f0B10 = float(mp.re(f0_two_zone(0, D1_10, u1_B30, H1_B30, D2_10, u2_B30, H2_B30, gamma_H=2.7)))
    ts_chk = [0.1, 1.0, 10.0, 50.0, 200.0]
    g_ref = [talbot_invert(lambda s: f0_two_zone(s, D1_10, u1_B30, H1_B30, D2_10, u2_B30, H2_B30, gamma_H=2.7) / f0B10, ti, M=96) for ti in ts_chk]
    for M in [24, 48, 96]:
        gm = [talbot_invert(lambda s: f0_two_zone(s, D1_10, u1_B30, H1_B30, D2_10, u2_B30, H2_B30, gamma_H=2.7) / f0B10, ti, M=M) for ti in ts_chk]
        err = max(abs(x - y) / max(abs(y), 1e-30) for x, y in zip(gm, g_ref))
        out["talbot_convergence"][f"M_{M}"] = {"max_rel_err_vs_M96": float(err), "values": gm}

    E_arr = np.geomspace(0.1, 50.0, 25)
    F_S, F_B30, F_B30_1, F_B14, F_A12, F_A43, F_A15, F_C = [], [], [], [], [], [], [], []
    for E in E_arr:
        gam = 1.0 + E / M_U_GEV
        beta = math.sqrt(1.0 - 1.0 / (gam * gam))
        R_10Be = (10.0 / 4.0) * math.sqrt(E * (E + 2.0 * M_U_GEV))
        s_dec = 1.0 / (gam * TAU_10BE_MYR)

        DS = D0_S * beta * ((R_10Be / 10.0) ** dl_S)
        f0 = float(mp.re(f0_two_zone(0, DS, u1_S, H_S, DS, u1_S, H_S, 2.7)))
        F_S.append(float(mp.re(f0_two_zone(s_dec, DS, u1_S, H_S, DS, u1_S, H_S, 2.7))) / f0)

        DB1 = D0_B30 * beta * ((R_10Be / 10.0) ** dl_B30)
        DB2 = DB1 * D2r_B30
        f0 = float(mp.re(f0_two_zone(0, DB1, u1_B30, H1_B30, DB2, u2_B30, H2_B30, 2.7)))
        F_B30.append(float(mp.re(f0_two_zone(s_dec, DB1, u1_B30, H1_B30, DB2, u2_B30, H2_B30, 2.7))) / f0)

        f0 = float(mp.re(f0_two_zone(0, DB1, u1_B30, H1_B30, DB1, u2_B30, H2_B30, 2.7)))
        F_B30_1.append(float(mp.re(f0_two_zone(s_dec, DB1, u1_B30, H1_B30, DB1, u2_B30, H2_B30, 2.7))) / f0)

        DB14_1 = D0_B14 * beta * ((R_10Be / 10.0) ** dl_B14)
        DB14_2 = DB14_1 * D2r_B14
        f0 = float(mp.re(f0_two_zone(0, DB14_1, u1_B14, H1_B14, DB14_2, u2_B14, H2_B14, 2.7)))
        F_B14.append(float(mp.re(f0_two_zone(s_dec, DB14_1, u1_B14, H1_B14, DB14_2, u2_B14, H2_B14, 2.7))) / f0)

        f0 = float(mp.re(f0_powerlaw_halo(0, DS, 4.0, 1.2)))
        F_A12.append(float(mp.re(f0_powerlaw_halo(s_dec, DS, 4.0, 1.2))) / f0)
        f0 = float(mp.re(f0_powerlaw_halo(0, DS, 4.0, 4.0 / 3.0)))
        F_A43.append(float(mp.re(f0_powerlaw_halo(s_dec, DS, 4.0, 4.0 / 3.0))) / f0)
        f0 = float(mp.re(f0_powerlaw_halo(0, DS, 4.0, 1.5)))
        F_A15.append(float(mp.re(f0_powerlaw_halo(s_dec, DS, 4.0, 1.5))) / f0)

        DC = D_C_at_R(R_10Be) * beta
        f0 = float(np.real(f0_giant_halo_disk(0.0, DC, Rd_C, R_obs=8.2, n_r=100, n_phi=100)))
        F_C.append(float(np.real(f0_giant_halo_disk(s_dec, DC, Rd_C, R_obs=8.2, n_r=100, n_phi=100))) / f0)

    out["survival_fraction"] = {
        "E_GeVn": E_arr.tolist(),
        "F_S1": F_S, "F_B_H2_30": F_B30, "F_B_H2_30_D2eq1": F_B30_1, "F_B_H2_14": F_B14,
        "F_A_alpha1p2": F_A12, "F_A_alpha43": F_A43, "F_A_alpha1p5": F_A15,
        "F_C_giant": F_C,
    }

    with open(os.path.join(DATA_DIR, "age_comparison.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Wrote age_comparison.json; Talbot convergence:", {k: v["max_rel_err_vs_M96"] for k, v in out["talbot_convergence"].items()})


if __name__ == "__main__":
    main()
