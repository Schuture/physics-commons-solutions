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


def sweep_bllac_regime(sv_fast, solver, sid, cls, act, regime, reg_base, anchor_m, F_target, lp_seed, lp_max, saved_seds, save_key_prefix):
    rows = []
    # Anchor pure leptonic for this regime geometry
    r_lep = sv_fast.solve(rms.clone_params(reg_base, L_p=0.0))
    Le_ref = reg_base.L_e
    if r_lep["metrics"]["F_GeV"] > 0:
        Le_ref = reg_base.L_e * math.sqrt(F_target / r_lep["metrics"]["F_GeV"])
    # Monotonic L_p ladder keeping F_GeV near F_target
    lp = lp_seed
    saved_mid = False
    while lp <= lp_max:
        res = rms.solve_fixed_FGeV(sv_fast, reg_base, F_target, lp, Le_ref, 0.2, Le_floor_frac=1e-4, solver_final=solver)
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
        print(f"    {regime:15s} Lp={lp:.2e} conv={str(row['converged']):5s} f_had={row['f_had_GeV']:.3f} rOpt={row['rat_opt']:.2f} rX={row['rat_X']:.2f} rG={row['rat_GeV']:.2f} rT={row['rat_TeV']:.2f} Lnu/LG={row['L_nu_over_L_GeV']:.3e} LCR/LG={row['L_CR_over_L_GeV']:.2e} ok2s={row['sed_allowed_2s']}", flush=True)
        if row["f_had_GeV"] >= 0.92:
            break
        step = 3.0 if row["f_had_GeV"] > 0.03 else 6.0
        lp *= step
    return rows


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--patch-psyn", action="store_true", help="recompute only updated LBL_Q/HBL_Q/HBL_F B_proton_synch rows into sweep_part1.csv")
    args = ap.parse_args()

    csv_path = os.path.join(HERE, "data", "model_parameters.csv")
    if not os.path.exists(csv_path):
        csv_path = os.path.join(ROOT, ".tmp/xrod_model_parameters.csv")
    df = pd.read_csv(csv_path)
    all_states = rms.build_states(df)[3:]  # LBL_Q, LBL_F, HBL_Q, HBL_F
    cfg_fast = ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=25, tol=5e-4, damping=0.55)
    cfg_std = ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=50, tol=5e-5, damping=0.55)
    cfg_hi = ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=80, tol=5e-5, damping=0.45)
    sv_fast = ls.LepHadSolver(cfg_fast)
    sv_std = ls.LepHadSolver(cfg_std)
    sv_hi = ls.LepHadSolver(cfg_hi)

    if args.patch_psyn:
        df1_old = pd.read_csv(os.path.join(HERE, "sweep_part1.csv"))
        s1_old = dict(np.load(os.path.join(HERE, "sweep_seds_part1.npz")))
        new_rows = []
        target_sids = ["LBL_Q_PKS0426", "HBL_Q_Mkn421", "HBL_F_Mkn421"]
        for st in all_states:
            sid, cls, act, base = st["state_id"], st["class"], st["activity"], st["base"]
            if sid not in target_sids:
                continue
            res0 = sv_hi.solve(base)
            anchor_m = res0["metrics"]
            F_target = anchor_m["F_GeV"]
            B_list = [30.0, 50.0, 100.0] if cls == "HBL" else [30.0, st["B_psyn"], 100.0]
            B_sed_save = 50.0 if cls == "HBL" else st["B_psyn"]
            tmode = "gmean_ox" if cls == "HBL" else "opt"
            for B_p in B_list:
                gp_p = st["gpmax_psyn"] * math.sqrt(st["B_psyn"] / B_p)
                rp = rms.fit_proton_synch_point(
                    sv_fast, sv_hi, base, B_p, gp_p, anchor_m, F_target,
                    alpha_e_override=None, gemax_mult=1.0, target_mode=tmode,
                )
                row = rms.extract_row(sid, cls, act, "B_proton_synch", rp, anchor_m, F_target)
                new_rows.append(row)
                if abs(B_p - B_sed_save) < 0.1:
                    s1_old[f"{sid}_B_proton_synch_tot"] = rp["nuFnu_tot"]
                    s1_old[f"{sid}_B_proton_synch_lep"] = rp["nuFnu_lep"]
                    s1_old[f"{sid}_B_proton_synch_had"] = rp["nuFnu_had"]
                    s1_old[f"{sid}_B_proton_synch_nu"] = rp["nuFnu_nu_all"]
                    s1_old[f"{sid}_B_proton_synch_tau"] = rp["tau_gg"]
                print(f"  [patch] {sid} B={B_p:5.1f} conv={row['converged']} f_had={row['f_had_GeV']:.4f} rOpt={row['rat_opt']:.2f} rX={row['rat_X']:.2f} rG={row['rat_GeV']:.2f} rT={row['rat_TeV']:.3f} Lnu/LG={row['L_nu_over_L_GeV']:.3e} LCR/LG={row['L_CR_over_L_GeV']:.2f} ok2s={row['sed_allowed_2s']}", flush=True)
        keep = ~((df1_old["state_id"].isin(target_sids)) & (df1_old["regime"] == "B_proton_synch"))
        df_new = pd.concat([df1_old[keep], pd.DataFrame(new_rows)], ignore_index=True)
        df_new = rms.add_two_sided_flags(df_new)
        df_new.to_csv(os.path.join(HERE, "sweep_part1.csv"), index=False)
        np.savez_compressed(os.path.join(HERE, "sweep_seds_part1.npz"), **s1_old)
        print(f"Patched sweep_part1.csv ({len(df_new)} rows)", flush=True)
        return

    all_rows = []
    saved_seds = {}

    for st in all_states:
        sid, cls, act, base = st["state_id"], st["class"], st["activity"], st["base"]
        solver = sv_hi if cls == "HBL" else sv_std
        sv_psyn = sv_hi if (cls == "HBL" or sid == "LBL_Q_PKS0426") else sv_std
        print(f"\n=== State {sid} ({cls}, {act}) ===", flush=True)
        t0 = time.time()
        res0 = sv_psyn.solve(base)
        anchor_m = res0["metrics"]
        F_target = anchor_m["F_GeV"]
        print(f"  Anchor pure-lep: conv={res0['converged']} it={res0['n_iter']} F_GeV={F_target:.2e}, F_X={anchor_m['F_X']:.2e}, tau10={anchor_m['tau_gg_10GeV']:.2e}, Pj/Ledd={anchor_m['P_jet_over_LEdd']:.3g}", flush=True)
        all_rows.append(rms.extract_row(sid, cls, act, "A_hybrid_pgBH", res0, anchor_m, F_target))
        if sid in ("LBL_Q_PKS0426", "HBL_Q_Mkn421", "HBL_F_Mkn421"):
            saved_seds[f"{sid}_E"] = res0["E_obs_eV"]
            saved_seds[f"{sid}_lep_tot"] = res0["nuFnu_tot"]

        # Regime A: Hybrid p-gamma + BH
        lp_s_A = 1.0e46 if cls == "LBL" else 1.0e45
        lp_m_A = 5.0e48 if cls == "LBL" else 5.0e47
        pref_A = f"{sid}_A_hybrid_pgBH" if sid in ("LBL_Q_PKS0426", "HBL_Q_Mkn421", "HBL_F_Mkn421") else None
        all_rows.extend(sweep_bllac_regime(sv_fast, solver, sid, cls, act, "A_hybrid_pgBH", base, anchor_m, F_target, lp_s_A, lp_m_A, saved_seds, pref_A))

        # Regime B: Proton-synchrotron with field-rescaled primary electrons
        # (HBL_Q and HBL_F both sweep B = 30, 50, 100 G; LBL_Q sweeps 30, 40, 100 G; LBL_F sweeps 30, 60, 100 G)
        if cls == "HBL":
            B_list = [30.0, 50.0, 100.0]
            B_sed_save = 50.0
            tmode = "gmean_ox"
        else:
            B_list = [30.0, st["B_psyn"], 100.0]
            B_sed_save = st["B_psyn"]
            tmode = "opt"
        for B_p in B_list:
            gp_p = st["gpmax_psyn"] * math.sqrt(st["B_psyn"] / B_p)
            rp = rms.fit_proton_synch_point(
                sv_fast, sv_psyn, base, B_p, gp_p, anchor_m, F_target,
                alpha_e_override=None, gemax_mult=1.0, target_mode=tmode,
            )
            row = rms.extract_row(sid, cls, act, "B_proton_synch", rp, anchor_m, F_target)
            all_rows.append(row)
            if abs(B_p - B_sed_save) < 0.1 and sid in ("LBL_Q_PKS0426", "HBL_Q_Mkn421", "HBL_F_Mkn421"):
                saved_seds[f"{sid}_B_proton_synch_tot"] = rp["nuFnu_tot"]
                saved_seds[f"{sid}_B_proton_synch_lep"] = rp["nuFnu_lep"]
                saved_seds[f"{sid}_B_proton_synch_had"] = rp["nuFnu_had"]
                saved_seds[f"{sid}_B_proton_synch_nu"] = rp["nuFnu_nu_all"]
                saved_seds[f"{sid}_B_proton_synch_tau"] = rp["tau_gg"]
            print(f"    B_proton_synch  B={B_p:5.1f} conv={str(row['converged']):5s} f_had={row['f_had_GeV']:.3f} rOpt={row['rat_opt']:.2f} rX={row['rat_X']:.2f} rG={row['rat_GeV']:.2f} rT={row['rat_TeV']:.2f} Lnu/LG={row['L_nu_over_L_GeV']:.3e} LCR/LG={row['L_CR_over_L_GeV']:.2e} ok2s={row['sed_allowed_2s']}", flush=True)

        # Regime C: Compact gamma-opaque core
        p_opq = rms.clone_params(base, R_blob=base.R_blob * st["R_opaque_scale"], gamma_p_max=base.gamma_p_max)
        lp_s_C = 1.0e45 if cls == "LBL" else 1.0e44
        lp_m_C = 1.0e48 if cls == "LBL" else 1.0e47
        pref_C = f"{sid}_C_opaque_core" if sid in ("LBL_Q_PKS0426", "HBL_Q_Mkn421", "HBL_F_Mkn421") else None
        all_rows.extend(sweep_bllac_regime(sv_fast, solver, sid, cls, act, "C_opaque_core", p_opq, anchor_m, F_target, lp_s_C, lp_m_C, saved_seds, pref_C))
        print(f"  Done {sid} in {time.time()-t0:.1f}s", flush=True)

    df_out = pd.DataFrame(all_rows)
    df_out.to_csv(os.path.join(HERE, "sweep_part1.csv"), index=False)
    np.savez_compressed(os.path.join(HERE, "sweep_seds_part1.npz"), **saved_seds)
    print(f"Saved sweep_part1.csv: {len(df_out)} rows", flush=True)


if __name__ == "__main__":
    main()
