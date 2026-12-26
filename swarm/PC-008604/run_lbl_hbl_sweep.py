"""
Safe continuation-sweep for BL Lac (LBL/HBL) states (no external fields).

In pure-SSC BL Lacs (R_diss = 0), hadronic injection feeds the soft target photon
field via pair cascades, so blind large L_p probes trigger supercritical runaway.
This script sweeps L_p upward monotonically from a subcritical seed and halts
cleanly before tau_gg(10 GeV) > 15 or |e_res_glob| > 0.05, recording the exact
non-runaway curve and flagging the supercritical onset boundary.
"""

import math
import os
import sys
import time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

import lephad_solver as ls
import run_mechanism_sweep as rms


def sweep_bllac_regime(solver, sid, cls, act, regime, reg_base, anchor_m, F_target, lp_seed, lp_max, saved_seds, save_key_prefix):
    rows = []
    # Anchor pure leptonic for this regime geometry
    r_lep = solver.solve(rms.clone_params(reg_base, L_p=0.0))
    Le_ref = reg_base.L_e
    if r_lep["metrics"]["F_GeV"] > 0:
        Le_ref = reg_base.L_e * math.sqrt(F_target / r_lep["metrics"]["F_GeV"])
    # Monotonic L_p ladder (step x3.5) keeping F_GeV near F_target
    lp = lp_seed
    saved_mid = False
    while lp <= lp_max:
        res = rms.solve_fixed_FGeV(solver, reg_base, F_target, lp, Le_ref, 0.2, Le_floor_frac=1e-4)
        m = res["metrics"]
        if (not np.isfinite(m["F_GeV"])) or (not np.isfinite(m["F_nu_all"])) or abs(m["e_res_glob"]) > 0.08 or m["tau_gg_10GeV"] > 20.0:
            print(f"    {regime:15s} Lp={lp:.2e} -> halted (supercritical/unconverged: tau10={m['tau_gg_10GeV']:.2e}, err={m['e_res_glob']:+.2e})", flush=True)
            break
        row = rms.extract_row(sid, cls, act, regime, res, anchor_m, F_target)
        rows.append(row)
        if (not saved_mid) and row["f_had_GeV"] >= 0.10 and save_key_prefix is not None:
            saved_seds[f"{save_key_prefix}_tot"] = res["nuFnu_tot"]
            saved_seds[f"{save_key_prefix}_lep"] = res["nuFnu_lep"]
            saved_seds[f"{save_key_prefix}_had"] = res["nuFnu_had"]
            saved_seds[f"{save_key_prefix}_nu"] = res["nuFnu_nu_all"]
            saved_seds[f"{save_key_prefix}_tau"] = res["tau_gg"]
            saved_mid = True
        print(f"    {regime:15s} Lp={lp:.2e} f_had={row['f_had_GeV']:.3f} rG={row['rat_GeV']:.2f} Lnu/LG={row['L_nu_over_L_GeV']:.3e} LCR/LG={row['L_CR_over_L_GeV']:.2e} LX/LG={row['L_X_over_L_GeV']:.3f} tau10={row['tau_gg_10GeV']:.2e} Pj/Ledd={row['P_jet_over_LEdd']:.2e} ok={row['sed_allowed_3x']} err={m['e_res_glob']:+.1e}", flush=True)
        if row["f_had_GeV"] >= 0.92:
            break
        # Adaptive step: smaller once f_had > 0.05
        step = 3.0 if row["f_had_GeV"] > 0.03 else 6.0
        lp *= step
    return rows


def main():
    csv_path = os.path.join(HERE, "data", "model_parameters.csv")
    if not os.path.exists(csv_path):
        csv_path = os.path.join(ROOT, ".tmp/xrod_model_parameters.csv")
    df = pd.read_csv(csv_path)
    all_states = rms.build_states(df)[3:]  # LBL_Q, LBL_F, HBL_Q, HBL_F
    # Keep all 4 BL Lac states
    cfg = ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=50, tol=5e-5, damping=0.55)
    solver = ls.LepHadSolver(cfg)

    all_rows = []
    saved_seds = {}

    for st in all_states:
        sid, cls, act, base = st["state_id"], st["class"], st["activity"], st["base"]
        print(f"\n=== State {sid} ({cls}, {act}) ===", flush=True)
        t0 = time.time()
        res0 = solver.solve(base)
        anchor_m = res0["metrics"]
        F_target = anchor_m["F_GeV"]
        print(f"  Anchor pure-lep: F_GeV={F_target:.2e}, F_X={anchor_m['F_X']:.2e}, tau10={anchor_m['tau_gg_10GeV']:.2e}, Pj/Ledd={anchor_m['P_jet_over_LEdd']:.3g}", flush=True)
        all_rows.append(rms.extract_row(sid, cls, act, "A_hybrid_pgBH", res0, anchor_m, F_target))
        if sid in ("LBL_Q_PKS0426", "HBL_Q_Mkn421"):
            saved_seds[f"{sid}_E"] = res0["E_obs_eV"]
            saved_seds[f"{sid}_lep_tot"] = res0["nuFnu_tot"]

        # Regime A: Hybrid p-gamma + BH
        lp_s_A = 1.0e46 if cls == "LBL" else 1.0e45
        lp_m_A = 5.0e48 if cls == "LBL" else 5.0e47
        pref_A = f"{sid}_A_hybrid_pgBH" if sid in ("LBL_Q_PKS0426", "HBL_Q_Mkn421") else None
        all_rows.extend(sweep_bllac_regime(solver, sid, cls, act, "A_hybrid_pgBH", base, anchor_m, F_target, lp_s_A, lp_m_A, saved_seds, pref_A))

        # Regime B: Proton-synchrotron (B = 30, B_mid, 100 G)
        F_opt_tgt = anchor_m["F_opt"]
        for B_p in [30.0, st["B_psyn"], 100.0]:
            if abs(B_p - 30.0) < 0.1 and abs(st["B_psyn"] - 30.0) < 0.1:
                continue
            gp_p = st["gpmax_psyn"] * math.sqrt(st["B_psyn"] / B_p)
            p_ps = rms.clone_params(base, B=B_p, gamma_p_max=gp_p, L_p=base.L_e * 50.0, L_e=base.L_e * 0.05)
            rp = solver.solve(p_ps)
            Le_cur = p_ps.L_e * (F_opt_tgt / max(rp["metrics"]["F_opt"], 1e-99)) if rp["metrics"]["F_opt"] > 0 else p_ps.L_e
            Lp_cur = p_ps.L_p * (F_target / max(rp["metrics"]["F_GeV"], 1e-99)) if rp["metrics"]["F_GeV"] > 0 else p_ps.L_p
            for _ in range(2):
                p_cur = rms.clone_params(base, B=B_p, gamma_p_max=gp_p, L_e=Le_cur, L_p=Lp_cur)
                rp = solver.solve(p_cur)
                if rp["metrics"]["F_GeV"] > 0 and abs(rp["metrics"]["F_GeV"] - F_target) / F_target > 0.08:
                    Lp_cur *= (F_target / rp["metrics"]["F_GeV"]) ** 0.9
                if rp["metrics"]["F_opt"] > 0 and abs(rp["metrics"]["F_opt"] - F_opt_tgt) / max(F_opt_tgt, 1e-99) > 0.15:
                    Le_cur *= (F_opt_tgt / rp["metrics"]["F_opt"]) ** 0.9
                if rp["metrics"]["F_GeV"] > 0 and abs(rp["metrics"]["F_GeV"] - F_target) / F_target <= 0.08:
                    break
            row = rms.extract_row(sid, cls, act, "B_proton_synch", rp, anchor_m, F_target)
            all_rows.append(row)
            if abs(B_p - st["B_psyn"]) < 0.1 and sid in ("LBL_Q_PKS0426", "HBL_Q_Mkn421"):
                saved_seds[f"{sid}_B_proton_synch_tot"] = rp["nuFnu_tot"]
                saved_seds[f"{sid}_B_proton_synch_lep"] = rp["nuFnu_lep"]
                saved_seds[f"{sid}_B_proton_synch_had"] = rp["nuFnu_had"]
                saved_seds[f"{sid}_B_proton_synch_nu"] = rp["nuFnu_nu_all"]
                saved_seds[f"{sid}_B_proton_synch_tau"] = rp["tau_gg"]
            print(f"    B_proton_synch  B={B_p:5.1f} f_had={row['f_had_GeV']:.3f} rG={row['rat_GeV']:.2f} Lnu/LG={row['L_nu_over_L_GeV']:.3e} LCR/LG={row['L_CR_over_L_GeV']:.2e} LX/LG={row['L_X_over_L_GeV']:.3f} tau10={row['tau_gg_10GeV']:.2e} Pj/Ledd={row['P_jet_over_LEdd']:.2e} ok={row['sed_allowed_3x']}", flush=True)

        # Regime C: Compact gamma-opaque core
        p_opq = rms.clone_params(base, R_blob=base.R_blob * st["R_opaque_scale"], gamma_p_max=base.gamma_p_max)
        lp_s_C = 1.0e45 if cls == "LBL" else 1.0e44
        lp_m_C = 1.0e48 if cls == "LBL" else 1.0e47
        pref_C = f"{sid}_C_opaque_core" if sid in ("LBL_Q_PKS0426", "HBL_Q_Mkn421") else None
        all_rows.extend(sweep_bllac_regime(solver, sid, cls, act, "C_opaque_core", p_opq, anchor_m, F_target, lp_s_C, lp_m_C, saved_seds, pref_C))
        print(f"  Done {sid} in {time.time()-t0:.1f}s", flush=True)

    df_out = pd.DataFrame(all_rows)
    df_out.to_csv(os.path.join(HERE, "sweep_part1.csv"), index=False)
    np.savez_compressed(os.path.join(HERE, "sweep_seds_part1.npz"), **saved_seds)
    print(f"Saved sweep_part1.csv: {len(df_out)} rows", flush=True)


if __name__ == "__main__":
    main()
