#!/usr/bin/env python3
"""
Analyze all PC-011271 simulation outputs in data/,
compute exact uncertainties (binomial SE, per-bin MC SE, split-half unbiased CV,
bootstrap 95% CIs, bin-alignment shifts, MHD phase-ensemble SD),
compute like-for-like average-to-average and same-field/same-bin bulk-TQ comparisons,
write compact summary tables (results_tables.json, results_tables.md),
and generate 6 publication-quality figures in figures/.
"""
import json, math, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from footprint_analysis import (
    WallGeom, GRID_SPECS, load_pooled_batches, bin_hits,
    summarize_grid, split_half_cv, bootstrap_peak, shift_sensitivity,
    like_for_like_bulk_comparison, continuous_disk_and_ribbon_analysis,
)

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
FIGS = os.path.join(BASE, "figures")
os.makedirs(FIGS, exist_ok=True)

with open(os.path.join(BASE, "iter_eq_meta.json")) as f:
    EQ = json.load(f)
GEOM = WallGeom(os.path.join(BASE, "iter_eq_meta.json"))


def load(name):
    p = os.path.join(DATA, f"{name}_summary.json")
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)


def binom_se(p, n):
    return math.sqrt(max(p * (1.0 - p), 0.0) / max(n, 1))


def fmt_row(name, d):
    if d is None:
        return None
    se_n = binom_se(d["fN_loss"], d["N_particles"])
    se_e = se_n * (d["fE_loss"] / max(d["fN_loss"], 1e-6)) if d["fN_loss"] > 0 else 0.0
    reg = d["fE_regions"]
    return dict(
        case=name, pusher=d["pusher"], topo=d["topo"], dB=d["dB_rms"],
        N=d["N_particles"], tTQ_ms=d["t_TQ_s"]*1e3, tend_ms=d["t_end_s"]*1e3, dt_s=d["dt_s"],
        W_a_MJ=d["W_alpha_inventory_MJ"], W_loss_MJ=d["W_loss_MJ"],
        fE_loss_pct=d["fE_loss"]*100, fE_se_pct=se_e*100,
        fN_loss_pct=d["fN_loss"]*100, fN_se_pct=se_n*100,
        fE_coll_pct=d["fE_coll"]*100, fE_elec_pct=d["fE_elec"]*100, fE_rem_pct=d["fE_rem"]*100,
        bal_err=d["fE_balance_err"],
        OUT_pct=reg["OUTBOARD_FW"]*100, TOP_pct=reg["TOP_FW"]*100,
        IN_pct=reg["INBOARD_FW"]*100, DIV_pct=reg["DIVERTOR"]*100,
        u_mean_MJm2=d["u_mean_all_MJm2"],
        u_peak_36=d["u_peak_MJm2_36x18"], u_peak_72=d["u_peak_MJm2_72x36"], u_peak_144=d["u_peak_MJm2_144x72"],
        u_peak_se_36=d.get("u_peak_se_MJm2_36x18", None),
        u_peak_se_72=d.get("u_peak_se_MJm2_72x36", None),
        u_peak_se_144=d.get("u_peak_se_MJm2_144x72", None),
        k_peak_36=d.get("peak_count_36x18", None),
        k_peak_72=d.get("peak_count_72x36", None),
        k_peak_144=d.get("peak_count_144x72", None),
        PF_36=d["PF_all_36x18"], PF_72=d["PF_all_72x36"], PF_144=d["PF_all_144x72"],
        PF_fw_72=d["PF_fw_72x36"], u_peak_fw_72=d["u_peak_fw_MJm2_72x36"],
        D_eff=d["D_eff_m2s"], inc_deg=d["mean_inc_deg"],
    )


def main():
    tables = {}

    # 1. Suite B: Amplitude & Topology Sweep
    b_names = ["b_axisym"] + [f"b_global_{x}" for x in ["3e-4","1e-3","3e-3","6e-3","1e-2","1.5e-2","2e-2"]] \
              + [f"b_core_{x}" for x in ["3e-3","1e-2","2e-2"]] \
              + ["b_barrier_6e-3", "b_barrier_1e-2_dt50", "b_barrier_2e-2_dt50"] \
              + [f"b_lown_{x}" for x in ["6e-3","1e-2","2e-2"]] \
              + [f"b_n1_{x}" for x in ["1e-2","2e-2"]] + ["b_rot1k_1e-2"]
    tables["suite_b"] = [fmt_row(n, load(n)) for n in b_names if load(n)]
    tables["barrier_dt"] = [fmt_row(n, load(n)) for n in ["b_barrier_1e-2","b_barrier_1e-2_dt50","b_barrier_2e-2","b_barrier_2e-2_dt50"] if load(n)]

    # 2. Suite C: Physics Sensitivity
    c_names = ["b_global_1e-2", "c_tTQ_0.5e-3", "c_tTQ_3.0e-3", "c_tTQ_5.0e-3",
               "c_ne3e20_D", "c_ne1e21_D", "c_ne1e21_Ne6",
               "c_Tf_5eV", "c_Tf_50eV",
               "c_Ephi0_5", "c_Ephi0_15", "c_Ephi0_30", "c_noE3d",
               "c_mono35", "c_nocoll", "b_rot1k_1e-2"]
    tables["suite_c"] = [fmt_row(n, load(n)) for n in c_names if load(n)]

    # 3. Suite C2: ZOW vs GC
    z_rows = []
    for topo in ["global", "lown"]:
        dbs = ["3e-3","6e-3","1e-2","1.5e-2","2e-2"] if topo == "global" else ["6e-3","1e-2","2e-2"]
        for db in dbs:
            dz = load(f"zow_{topo}_{db}"); dg = load(f"b_{topo}_{db}")
            if dz and dg:
                ratio = dg["fE_loss"] / dz["fE_loss"] if dz["fE_loss"] > 1e-6 else np.nan
                z_rows.append(dict(topo=topo, dB=float(db), zow_fE=dz["fE_loss"]*100, gc_fE=dg["fE_loss"]*100,
                                   fow_ratio=ratio, zow_W=dz["W_loss_MJ"], gc_W=dg["W_loss_MJ"],
                                   zow_D=dz["D_eff_m2s"], gc_D=dg["D_eff_m2s"],
                                   zow_DIV=dz["fE_regions"]["DIVERTOR"]*100, gc_DIV=dg["fE_regions"]["DIVERTOR"]*100))
    tables["zow_vs_gc"] = z_rows

    # 4. Suite D: Full-orbit Boris vs GC vs ZOW
    d_rows = []
    for topo, db in [("axisym","0"), ("global","6e-3"), ("global","1e-2"), ("global","2e-2"), ("lown","1e-2")]:
        db_ = load(f"d_boris_{topo}_{db}"); dg_ = load(f"d_gc_{topo}_{db}"); dz_ = load(f"d_zow_{topo}_{db}")
        if db_ and dg_ and dz_:
            d_rows.append(dict(
                topo=topo, dB=float(db), N=db_["N_particles"],
                boris_fE=db_["fE_loss"]*100, boris_se=binom_se(db_["fN_loss"], db_["N_particles"])*100,
                gc_fE=dg_["fE_loss"]*100, gc_se=binom_se(dg_["fN_loss"], dg_["N_particles"])*100,
                zow_fE=dz_["fE_loss"]*100,
                boris_fN=db_["fN_loss"]*100, gc_fN=dg_["fN_loss"]*100, zow_fN=dz_["fN_loss"]*100,
                boris_D=db_["D_eff_m2s"], gc_D=dg_["D_eff_m2s"], zow_D=dz_["D_eff_m2s"],
                boris_inc=db_["mean_inc_deg"], gc_inc=dg_["mean_inc_deg"],
                boris_bal=db_["fE_balance_err"], gc_bal=dg_["fE_balance_err"],
                flr_ratio=(db_["fE_loss"]/dg_["fE_loss"]) if dg_["fE_loss"]>1e-6 else np.nan,
            ))
    tables["boris_vs_gc"] = d_rows

    # 5. Suite E: Original Convergence & Phase Ensemble
    tables["conv_N"] = [fmt_row(f"e_N_{n}", load(f"e_N_{n}")) for n in [500,1000,2000] if load(f"e_N_{n}")] \
                       + ([fmt_row("b_global_1e-2", load("b_global_1e-2"))] if load("b_global_1e-2") else []) \
                       + ([fmt_row("e_N_8000", load("e_N_8000"))] if load("e_N_8000") else [])
    tables["conv_dt_gc"] = [fmt_row(f"e_dt_gc_{dt}", load(f"e_dt_gc_{dt}")) for dt in ["4e-7","2e-7","1e-7","5e-8"] if load(f"e_dt_gc_{dt}")]
    tables["conv_dt_boris"] = [fmt_row(f"e_dt_boris_{dt}", load(f"e_dt_boris_{dt}")) for dt in ["2e-9","1e-9","0.5e-9"] if load(f"e_dt_boris_{dt}")]
    tables["conv_modes"] = [fmt_row(n, load(n)) for n in ["e_modes_global_narrow","b_global_1e-2","e_modes_global_wide"] if load(n)]

    phase_stats_orig = {}
    for topo in ["global", "lown"]:
        vals = [load(f"b_{topo}_1e-2")] + [load(f"e_phase_{topo}_{ps}") for ps in [101,202,303,404]]
        vals = [v for v in vals if v]
        if vals:
            fe = np.array([v["fE_loss"]*100 for v in vals])
            wl = np.array([v["W_loss_MJ"] for v in vals])
            up = np.array([v["u_peak_MJm2_72x36"] for v in vals])
            pf = np.array([v["PF_all_72x36"] for v in vals])
            pf36 = np.array([v["PF_all_36x18"] for v in vals])
            phase_stats_orig[topo] = dict(
                n_seeds=len(vals),
                fE_vals=fe.tolist(), fE_mean=float(fe.mean()), fE_std=float(fe.std(ddof=1)) if len(fe)>1 else 0.0,
                W_mean=float(wl.mean()), W_std=float(wl.std(ddof=1)) if len(wl)>1 else 0.0,
                u_peak_72_mean=float(up.mean()), u_peak_72_std=float(up.std(ddof=1)) if len(up)>1 else 0.0,
                PF_72_mean=float(pf.mean()), PF_72_std=float(pf.std(ddof=1)) if len(pf)>1 else 0.0,
                PF_36_mean=float(pf36.mean()), PF_36_std=float(pf36.std(ddof=1)) if len(pf36)>1 else 0.0,
            )
    tables["phase_ensemble_orig_lowN"] = phase_stats_orig

    # 6. Suite F: RR analytical benchmark & TFTR
    rr_rows = []
    v_a0 = 1.30293e7; R_cyl = 6.20; q_half = 1.1 + 1.9 * 0.25
    dg0 = load("f_rr_gc_0"); D_gc0 = dg0["D_eff_m2s"] if dg0 else 0.0
    for db in ["1e-3","2e-3","3e-3","5e-3","8e-3"]:
        dz = load(f"f_rr_zow_{db}"); dg = load(f"f_rr_gc_{db}")
        D_RR = 0.5 * math.pi * q_half * R_cyl * v_a0 * (float(db)**2)
        if dz and dg:
            dg_ex = dg["D_eff_m2s"] - D_gc0
            rr_rows.append(dict(dB=float(db), D_RR_iso=D_RR, D_zow=dz["D_eff_m2s"], D_gc=dg["D_eff_m2s"],
                                D_gc_excess=dg_ex, D_gc0=D_gc0,
                                ratio_zow=dz["D_eff_m2s"]/D_RR, ratio_gc_zow=dg_ex/max(dz["D_eff_m2s"],1e-9),
                                zow_fE=dz["fE_loss"]*100, gc_fE=dg["fE_loss"]*100))
    tables["rr_bench"] = rr_rows
    tables["tftr"] = [fmt_row(f"f_tftr_{db}", load(f"f_tftr_{db}")) for db in ["0","3e-3","1e-2"] if load(f"f_tftr_{db}")]

    # ------------------------------------------------------------------
    # 7. REVISION ANALYSES (Suites R1-R4: Peak Convergence, Unbiased CV,
    #    Equal-Area Patches, Converged Phase Ensemble, Like-for-Like Bulk TQ)
    # ------------------------------------------------------------------
    all_grids = ["36x18", "72x36", "144x72", "ea_1.0m2", "ea_0.25m2", "ea_0.10m2"]
    r1_batches = [f"r_global_1e-2_s42_b{k}" for k in [1, 2, 3, 4] if load(f"r_global_1e-2_s42_b{k}")]

    # 7a. Extended N-convergence table (seed 42, global 1e-2)
    rev_conv_rows = []
    # Original low-N runs (note: e_N_500/1000/2000/8000 did not dump hits, only summary JSONs; b_global_1e-2 dumped hits!)
    for cname in ["e_N_500", "e_N_1000", "e_N_2000", "b_global_1e-2", "e_N_8000"]:
        d = load(cname)
        if not d:
            continue
        row = dict(
            label=cname, N=d["N_particles"], fE_loss_pct=d["fE_loss"]*100,
            fE_se_pct=binom_se(d["fN_loss"], d["N_particles"])*(d["fE_loss"]/max(d["fN_loss"],1e-6))*100,
            W_loss_MJ=d["W_loss_MJ"], u_mean_all=d["u_mean_all_MJm2"],
            u36=d["u_peak_MJm2_36x18"], u36_se=None, k36=None,
            u72=d["u_peak_MJm2_72x36"], u72_se=None, k72=None,
            u144=d["u_peak_MJm2_144x72"], u144_se=None, k144=None,
            u_ea1=None, u_ea1_se=None, k_ea1=None,
            u_ea025=None, u_ea025_se=None, k_ea025=None,
            u_ea010=None, u_ea010_se=None, k_ea010=None,
            PF36=d["PF_all_36x18"], PF72=d["PF_all_72x36"], PF144=d["PF_all_144x72"],
        )
        # If hits exist (b_global_1e-2), fill exact k, SE, and equal-area grids
        pack = load_pooled_batches(DATA, [cname])
        if pack is not None:
            m_, h_, e_ = pack
            for gk, uk, sek, kk in [
                ("36x18","u36","u36_se","k36"), ("72x36","u72","u72_se","k72"), ("144x72","u144","u144_se","k144"),
                ("ea_1.0m2","u_ea1","u_ea1_se","k_ea1"), ("ea_0.25m2","u_ea025","u_ea025_se","k_ea025"),
                ("ea_0.10m2","u_ea010","u_ea010_se","k_ea010"),
            ]:
                sg = summarize_grid(m_, h_, e_, GEOM, gk)
                row[uk] = sg["u_peak"]; row[sek] = sg["u_peak_se"]; row[kk] = sg["k_peak"]
        rev_conv_rows.append(row)

    # Pooled cumulative high-N batches: b1 (12k), b1..b2 (24k), b1..b3 (36k), b1..b4 (48k)
    s42_full_pack = None
    for m_cnt in range(1, len(r1_batches) + 1):
        sub_names = r1_batches[:m_cnt]
        pack = load_pooled_batches(DATA, sub_names)
        if pack is None:
            continue
        m_, h_, e_ = pack
        if m_cnt == len(r1_batches):
            s42_full_pack = pack
        row = dict(
            label=f"r_s42_N{m_['N_tot']}", N=m_["N_tot"],
            fE_loss_pct=m_["fE_loss"]*100, fE_se_pct=m_["fE_se"]*100,
            W_loss_MJ=m_["W_loss_MJ"], u_mean_all=m_["W_loss_MJ"]/GEOM.A_tot,
        )
        for gk, uk, sek, kk, pfk in [
            ("36x18","u36","u36_se","k36","PF36"),
            ("72x36","u72","u72_se","k72","PF72"),
            ("144x72","u144","u144_se","k144","PF144"),
            ("ea_1.0m2","u_ea1","u_ea1_se","k_ea1","PF_ea1"),
            ("ea_0.25m2","u_ea025","u_ea025_se","k_ea025","PF_ea025"),
            ("ea_0.10m2","u_ea010","u_ea010_se","k_ea010","PF_ea010"),
        ]:
            sg = summarize_grid(m_, h_, e_, GEOM, gk)
            row[uk] = sg["u_peak"]; row[sek] = sg["u_peak_se"]; row[kk] = sg["k_peak"]
            row[pfk] = sg["PF_all"]
            row[f"ij_{gk}"] = sg["peak_ij"]
            row[f"A_{gk}"] = sg["A_peak_m2"]
        rev_conv_rows.append(row)
    tables["rev_conv_N"] = rev_conv_rows

    # 7b. Individual R1 batch stability, Split-Half Unbiased CV, Bootstrap 95% CI, Half-bin Shift Sensitivity
    tables["rev_r1_batches"] = []
    for bn in r1_batches:
        pk = load_pooled_batches(DATA, [bn])
        if pk:
            m_, h_, e_ = pk
            entry = dict(case=bn, N=m_["N_tot"], fE_loss_pct=m_["fE_loss"]*100, W_loss_MJ=m_["W_loss_MJ"])
            for gk in all_grids:
                sg = summarize_grid(m_, h_, e_, GEOM, gk)
                entry[gk] = dict(u_peak=sg["u_peak"], se=sg["u_peak_se"], k=sg["k_peak"], ij=sg["peak_ij"], A=sg["A_peak_m2"])
            tables["rev_r1_batches"].append(entry)

    if len(r1_batches) >= 2 and s42_full_pack is not None:
        mid = len(r1_batches) // 2
        halfA, halfB = r1_batches[:mid], r1_batches[mid:2*mid]
        tables["rev_split_half_cv"] = [split_half_cv(DATA, halfA, halfB, GEOM, gk) for gk in all_grids]
        tables["rev_bootstrap"] = [bootstrap_peak(s42_full_pack[0], s42_full_pack[1], s42_full_pack[2], GEOM, gk, n_boot=1000, seed=2026) for gk in all_grids]
        tables["rev_shift_sens"] = [shift_sensitivity(s42_full_pack[0], s42_full_pack[1], s42_full_pack[2], GEOM, gk) for gk in all_grids]
        tables["rev_s42_full_summary"] = {gk: summarize_grid(s42_full_pack[0], s42_full_pack[1], s42_full_pack[2], GEOM, gk) for gk in all_grids}
        disk_res = continuous_disk_and_ribbon_analysis(DATA, halfA, halfB, ["r_bulk_global_1e-2_s42"], GEOM)
        if disk_res is not None:
            tables["rev_continuous_disks"] = disk_res["disks"]
            tables["rev_ribbon_widths"] = disk_res["ribbons"]

    # 7c. Converged 5-Seed MHD Phase Ensemble (global 1e-2)
    phase_packs = {}
    if s42_full_pack is not None:
        phase_packs[42] = s42_full_pack
    for ps in [101, 202, 303, 404]:
        pk = load_pooled_batches(DATA, [f"r_phase_global_{ps}"])
        if pk is not None:
            phase_packs[ps] = pk
    rev_phase_rows = []
    for ps, pk in sorted(phase_packs.items()):
        m_, h_, e_ = pk
        r = dict(
            phase_seed=ps, N=m_["N_tot"], n_hits=m_["n_hits"],
            fE_loss_pct=m_["fE_loss"]*100, fE_se_pct=m_["fE_se"]*100,
            W_loss_MJ=m_["W_loss_MJ"], u_mean_all=m_["W_loss_MJ"]/GEOM.A_tot,
            fw_frac_pct=100.0*(m_["fE_regions"]["OUTBOARD_FW"]+m_["fE_regions"]["TOP_FW"]+m_["fE_regions"]["INBOARD_FW"])/max(m_["fE_loss"],1e-12),
        )
        for gk in all_grids:
            sg = summarize_grid(m_, h_, e_, GEOM, gk)
            r[f"u_{gk}"] = sg["u_peak"]; r[f"se_{gk}"] = sg["u_peak_se"]; r[f"k_{gk}"] = sg["k_peak"]
            r[f"PF_{gk}"] = sg["PF_all"]; r[f"A_{gk}"] = sg["A_peak_m2"]
        rev_phase_rows.append(r)
    tables["rev_phase_per_seed"] = rev_phase_rows
    if len(rev_phase_rows) >= 2:
        ens = dict(n_seeds=len(rev_phase_rows), seeds=[r["phase_seed"] for r in rev_phase_rows])
        for key in ["fE_loss_pct", "W_loss_MJ", "u_mean_all", "fw_frac_pct"] + [f"u_{gk}" for gk in all_grids] + [f"PF_{gk}" for gk in all_grids]:
            arr = np.array([r[key] for r in rev_phase_rows], dtype=float)
            ens[key + "_mean"] = float(arr.mean())
            ens[key + "_std"]  = float(arr.std(ddof=1))
            ens[key + "_min"]  = float(arr.min())
            ens[key + "_max"]  = float(arr.max())
        # Bootstrap-debiased 5-seed summary on converged scales
        boot_per_seed = []
        for ps, pk in sorted(phase_packs.items()):
            m_, h_, e_ = pk
            b_row = dict(phase_seed=ps, N=m_["N_tot"])
            for gk in ["36x18", "ea_1.0m2", "72x36", "ea_0.25m2"]:
                bp = bootstrap_peak(m_, h_, e_, GEOM, gk, n_boot=500, seed=100 + ps)
                b_row[f"raw_{gk}"] = bp["u_raw"]
                b_row[f"deb_{gk}"] = bp["u_boot_debiased"]
                b_row[f"ci_lo_{gk}"] = bp["ci95_lo"]
                b_row[f"ci_hi_{gk}"] = bp["ci95_hi"]
            boot_per_seed.append(b_row)
        tables["rev_phase_bootstrap"] = boot_per_seed
        for gk in ["36x18", "ea_1.0m2", "72x36", "ea_0.25m2"]:
            darr = np.array([r[f"deb_{gk}"] for r in boot_per_seed], dtype=float)
            ens[f"u_{gk}_boot_deb_mean"] = float(darr.mean())
            ens[f"u_{gk}_boot_deb_std"]  = float(darr.std(ddof=1))
        tables["rev_phase_ensemble"] = ens

    # 7d. High-N extra footprints (global 2e-2, lown 1e-2, mitigated ne1e21_D)
    rev_extra = {}
    for cname in ["r_global_2e-2", "r_lown_1e-2", "r_ne1e21_D"]:
        pk = load_pooled_batches(DATA, [cname])
        if pk is not None:
            m_, h_, e_ = pk
            rev_extra[cname] = dict(
                N=m_["N_tot"], n_hits=m_["n_hits"], fE_loss_pct=m_["fE_loss"]*100,
                fE_se_pct=m_["fE_se"]*100, W_loss_MJ=m_["W_loss_MJ"],
                u_mean_all=m_["W_loss_MJ"]/GEOM.A_tot,
                grids={gk: summarize_grid(m_, h_, e_, GEOM, gk) for gk in all_grids},
            )
    tables["rev_extra_footprints"] = rev_extra

    # 7e. Like-for-like Bulk TQ Comparisons (same field, same bins!)
    bulk_comps = {}
    bulk_s42_pack = load_pooled_batches(DATA, ["r_bulk_global_1e-2_s42"])
    if s42_full_pack is not None and bulk_s42_pack is not None:
        bulk_comps["global_1e-2_s42"] = {
            "alpha_meta": s42_full_pack[0],
            "bulk_meta": bulk_s42_pack[0],
            "by_grid": {gk: like_for_like_bulk_comparison(s42_full_pack, bulk_s42_pack, GEOM, gk) for gk in all_grids},
        }
    # Mitigated alphas (ne_post=1e21 D) vs same-field bulk proxy
    mit_pack = load_pooled_batches(DATA, ["r_ne1e21_D"])
    if mit_pack is not None and bulk_s42_pack is not None:
        bulk_comps["mitigated_ne1e21_s42"] = {
            "alpha_meta": mit_pack[0],
            "bulk_meta": bulk_s42_pack[0],
            "by_grid": {gk: like_for_like_bulk_comparison(mit_pack, bulk_s42_pack, GEOM, gk) for gk in all_grids},
        }
    # Global 2e-2 and lown 1e-2
    for tag, acase, bcase in [
        ("global_2e-2_s42", "r_global_2e-2", "r_bulk_global_2e-2_s42"),
        ("lown_1e-2_s42",   "r_lown_1e-2",   "r_bulk_lown_1e-2_s42"),
    ]:
        ap = load_pooled_batches(DATA, [acase])
        bp = load_pooled_batches(DATA, [bcase])
        if ap is not None and bp is not None:
            bulk_comps[tag] = {
                "alpha_meta": ap[0], "bulk_meta": bp[0],
                "by_grid": {gk: like_for_like_bulk_comparison(ap, bp, GEOM, gk) for gk in all_grids},
            }
    # 5-seed phase ensemble bulk vs alpha
    phase_bulk_rows = []
    for ps in [42, 101, 202, 303, 404]:
        ap = phase_packs.get(ps)
        bp = load_pooled_batches(DATA, [f"r_bulk_global_1e-2_s{ps}"])
        if ap is not None and bp is not None:
            c1 = like_for_like_bulk_comparison(ap, bp, GEOM, "ea_1.0m2")
            c025 = like_for_like_bulk_comparison(ap, bp, GEOM, "ea_0.25m2")
            c72 = like_for_like_bulk_comparison(ap, bp, GEOM, "72x36")
            c36 = like_for_like_bulk_comparison(ap, bp, GEOM, "36x18")
            phase_bulk_rows.append(dict(
                phase_seed=ps,
                alpha_fE_pct=ap[0]["fE_loss"]*100, bulk_fE_pct=bp[0]["fE_loss"]*100,
                avg_ratio_Wth_pct=c72["avg_ratio_vs_Wth_pct"],
                a_ea1=c1["alpha_peak"], b_ea1=c1["bulk_cond_peak"], r_ea1_pct=c1["peak_ratio_alpha_over_bulk_cond_pct"],
                a_ea025=c025["alpha_peak"], b_ea025=c025["bulk_cond_peak"], r_ea025_pct=c025["peak_ratio_alpha_over_bulk_cond_pct"],
                a_36=c36["alpha_peak"], b_36=c36["bulk_cond_peak"], r_36_pct=c36["peak_ratio_alpha_over_bulk_cond_pct"],
                a_72=c72["alpha_peak"], b_72=c72["bulk_cond_peak"], r_72_pct=c72["peak_ratio_alpha_over_bulk_cond_pct"],
            ))
    if phase_bulk_rows:
        bulk_comps["phase_ensemble_5seed"] = phase_bulk_rows
    tables["rev_bulk_like_for_like"] = bulk_comps

    with open(os.path.join(BASE, "results_tables.json"), "w") as f:
        json.dump(tables, f, indent=2)

    # ------------------------------------------------------------------
    # Write readable results_tables.md
    # ------------------------------------------------------------------
    md = ["# PC-011271 Quantitative Summary Tables\n"]
    def write_tbl(title, rows, cols):
        md.append(f"\n## {title}\n")
        if not rows:
            md.append("_(no data)_\n"); return
        md.append("| " + " | ".join(cols) + " |")
        md.append("|" + "|".join(["---"]*len(cols)) + "|")
        for r in rows:
            vals = []
            for c in cols:
                v = r.get(c, "")
                if v is None:
                    vals.append("—")
                elif isinstance(v, float):
                    vals.append(f"{v:.3g}" if (abs(v) > 0 and (abs(v) < 0.01 or abs(v) >= 1000)) else f"{v:.3f}")
                else:
                    vals.append(str(v))
            md.append("| " + " | ".join(vals) + " |")

    write_tbl("Suite B: ITER Q=10 Amplitude & Topology Sweep (GC, tTQ=1.5ms, tend=6ms)", tables["suite_b"],
              ["case","dB","N","fE_loss_pct","fE_se_pct","W_loss_MJ","fE_coll_pct","OUT_pct","TOP_pct","IN_pct","DIV_pct","u_mean_MJm2","D_eff","bal_err"])
    write_tbl("Suite C: Physics Sensitivity (global dB=1e-2, GC)", tables["suite_c"],
              ["case","tTQ_ms","tend_ms","fE_loss_pct","fE_se_pct","W_loss_MJ","fE_coll_pct","fE_elec_pct","OUT_pct","IN_pct","DIV_pct","u_mean_MJm2","D_eff"])
    write_tbl("Suite C2: ZOW vs GC Finite-Orbit-Width Comparison", tables["zow_vs_gc"],
              ["topo","dB","zow_fE","gc_fE","fow_ratio","zow_W","gc_W","zow_DIV","gc_DIV","zow_D","gc_D"])
    write_tbl("Suite D: Full-Orbit Boris vs GC vs ZOW (matched seed, tend=1.0ms)", tables["boris_vs_gc"],
              ["topo","dB","N","boris_fE","boris_se","gc_fE","gc_se","zow_fE","flr_ratio","boris_D","gc_D","boris_inc","gc_inc","boris_bal"])
    write_tbl("Suite R1: Extended Marker-Count Convergence of Peak Alpha Fluence (Seed 42, global dB=1e-2, 6 ms)", tables["rev_conv_N"],
              ["label","N","fE_loss_pct","fE_se_pct","u36","u36_se","k36","u72","u72_se","k72","u144","u144_se","k144","u_ea1","u_ea1_se","k_ea1","u_ea025","u_ea025_se","k_ea025"])
    if "rev_split_half_cv" in tables:
        write_tbl("Suite R1b: Split-Half Unbiased Cross-Validated Peak Fluence (Seed 42, Half A vs Half B)", tables["rev_split_half_cv"],
                  ["grid","N_half","N_tot","A_peak_m2","same_bin","u_pooled_raw","u_pooled_se","k_pooled","u_cv","u_cv_se","raw_minus_cv_pct"])
    if "rev_bootstrap" in tables:
        write_tbl("Suite R1c: Non-Parametric Bootstrap 95% CI (Seed 42, N=max, 1000 resamples)", tables["rev_bootstrap"],
                  ["grid","u_raw","boot_mean","boot_sd","ci95_lo","ci95_hi","boot_bias","u_boot_debiased"])
    if "rev_shift_sens" in tables:
        write_tbl("Suite R1d: Half-Bin Grid-Alignment Shift Sensitivity (4 shifts)", tables["rev_shift_sens"],
                  ["grid","u_min","u_mean","u_max"])
    if "rev_continuous_disks" in tables:
        write_tbl("Suite R1e: Grid-Free 3D Continuous Circular-Patch (Disk) Peak Fluence & Same-Disk Bulk Comparison (Seed 42, N=48k)", tables["rev_continuous_disks"],
                  ["A_nom_m2","r_disk_m","A_exact_alpha_m2","alpha_peak","alpha_peak_se","alpha_k","alpha_cv","alpha_cv_se","raw_minus_cv_pct","bulk_peak","bulk_peak_se","peak_ratio_pct"])
    if "rev_ribbon_widths" in tables:
        write_tbl("Suite R1f: Physical Strike-Ribbon Poloidal Widths (Seed 42, N=48k)", tables["rev_ribbon_widths"],
                  ["ribbon","alpha_n","alpha_s_mean_m","alpha_sigma_cm","alpha_iqr_cm","bulk_n","bulk_s_mean_m","bulk_sigma_cm","bulk_iqr_cm"])
    if rev_phase_rows:
        write_tbl("Suite R2: Converged 5-Seed MHD Phase Ensemble (global dB=1e-2, high-N)", rev_phase_rows,
                  ["phase_seed","N","fE_loss_pct","W_loss_MJ","u_mean_all","u_36x18","se_36x18","k_36x18","u_72x36","se_72x36","k_72x36","u_ea_1.0m2","se_ea_1.0m2","u_ea_0.25m2","se_ea_0.25m2"])
    if "rev_phase_bootstrap" in tables:
        write_tbl("Suite R2b: 5-Seed Bootstrap Debiasing & 95% CIs (500 resamples)", tables["rev_phase_bootstrap"],
                  ["phase_seed","N","raw_ea_1.0m2","deb_ea_1.0m2","raw_72x36","deb_72x36","raw_ea_0.25m2","deb_ea_0.25m2"])
    if "global_1e-2_s42" in bulk_comps:
        rows_bl = [bulk_comps["global_1e-2_s42"]["by_grid"][gk] for gk in all_grids]
        write_tbl("Suite R4: Like-for-Like Alpha vs Same-Field Conductive Bulk-TQ Proxy (Seed 42, global 1e-2)", rows_bl,
                  ["grid","A_peak_alpha_m2","u_alpha_avg_all","u_th_avg_all","avg_ratio_vs_Wth_pct","alpha_peak","alpha_peak_se","bulk_cond_peak","bulk_cond_peak_se","peak_ratio_alpha_over_bulk_cond_pct","bulk_cond_at_alpha_peak","combined_unmit_increment_pct","bulk_cond10_peak","peak_ratio_alpha_over_rad90_PF2p0_pct"])
    if phase_bulk_rows:
        write_tbl("Suite R4b: 5-Seed Phase-Ensemble Like-for-Like Alpha vs Conductive Bulk-TQ Peak", phase_bulk_rows,
                  ["phase_seed","alpha_fE_pct","bulk_fE_pct","avg_ratio_Wth_pct","a_36","b_36","r_36_pct","a_72","b_72","r_72_pct","a_ea1","b_ea1","r_ea1_pct","a_ea025","b_ea025","r_ea025_pct"])
    write_tbl("Suite E2: GC Time-Step Convergence (tend=3ms, N=1500)", tables["conv_dt_gc"],
              ["case","dt_s","fE_loss_pct","fN_loss_pct","fE_coll_pct","fE_elec_pct","D_eff","inc_deg","bal_err"])
    write_tbl("Suite E3: Boris Time-Step Convergence (tend=0.5ms, N=100)", tables["conv_dt_boris"],
              ["case","dt_s","fE_loss_pct","fN_loss_pct","fE_elec_pct","D_eff","inc_deg","bal_err"])
    write_tbl("Suite E4: Mode Truncation Convergence (global dB=1e-2)", tables["conv_modes"],
              ["case","fE_loss_pct","fE_se_pct","W_loss_MJ","u_mean_MJm2","D_eff"])
    write_tbl("Suite F1: Rechester-Rosenbluth Cylindrical Benchmark (t=0.02ms, D_gc0=383.5 m2/s subtracted)", tables["rr_bench"],
              ["dB","D_RR_iso","D_zow","ratio_zow","D_gc","D_gc_excess","ratio_gc_zow","zow_fE","gc_fE"])
    write_tbl("Barrier Edge-Step Time-Step Check (dt=200ns vs 50ns)", tables["barrier_dt"],
              ["case","dt_s","fE_loss_pct","fN_loss_pct","DIV_pct","D_eff","bal_err"])
    write_tbl("Suite F2: TFTR Comparison (Zweben NF 1999)", tables["tftr"],
              ["case","dB","fE_loss_pct","fE_se_pct","fN_loss_pct","OUT_pct","IN_pct","D_eff","bal_err"])
    if "rev_phase_ensemble" in tables:
        md.append("\n## Suite R2 Summary: Converged 5-Seed Phase Ensemble Statistics\n```json\n" + json.dumps(tables["rev_phase_ensemble"], indent=2) + "\n```\n")
    with open(os.path.join(BASE, "results_tables.md"), "w") as f:
        f.write("\n".join(md))

    # ------------------------------------------------------------------
    # FIGURES (clean styling, legible labels, high DPI)
    # ------------------------------------------------------------------
    plt.rcParams.update({"font.size": 10, "figure.dpi": 150, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Equilibrium + q(rho) + 4 Poincare plots (unchanged)
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 8.2))
    wp = np.array(EQ["wall_pts"])
    wp_c = np.vstack([wp, wp[0]])
    colors_t = {0: "#1f77b4", 1: "#2ca02c", 2: "#9467bd", 3: "#d62728"}
    ax = axes[0, 0]
    for i in range(len(wp)):
        j = (i + 1) % len(wp)
        ax.plot([wp[i,0], wp[j,0]], [wp[i,1], wp[j,1]], color=colors_t[int(wp[i,2])], lw=2.2)
    ax.plot(EQ["R_ax"], EQ["Z_ax"], "k+", ms=10, mew=2, label="Mag. axis")
    ax.plot(EQ["R_X"], EQ["Z_X"], "rx", ms=9, mew=2, label="X-point")
    ax.set_aspect("equal"); ax.set_xlabel("R [m]"); ax.set_ylabel("Z [m]")
    ax.set_title("ITER Q=10 Wall & Divertor (FW=676 m², DIV=136 m²)")
    ax.legend(fontsize=8, loc="upper right")

    ax = axes[0, 1]
    ax.plot(EQ["rhos_q"], EQ["qs"], "o-", color="#1f77b4", lw=2)
    for qres, lab in [(1.0,"1/1"), (1.5,"3/2"), (2.0,"2/1"), (2.5,"5/2"), (3.0,"3/1")]:
        ax.axhline(qres, color="gray", ls="--", lw=0.8)
        ax.text(0.06, qres+0.04, f"q={lab}", fontsize=7, color="#444")
    ax.set_xlabel(r"Normalized poloidal flux $\rho_{\rm pol}$"); ax.set_ylabel("Safety factor q")
    ax.set_title(f"GS Equilibrium: $q_0$={EQ['q0']:.2f}, $q_{{95}}$={EQ['q95']:.2f}, $I_p$=15 MA")

    poinc_specs = [
        (axes[0,2], "f_poinc_global_3e-3", "Poincaré: Global $\\delta B_r/B_0=3\\times 10^{-3}$"),
        (axes[1,0], "f_poinc_global_1e-2", "Poincaré: Global $\\delta B_r/B_0=10^{-2}$"),
        (axes[1,1], "f_poinc_core_1e-2",   "Poincaré: Core-only $\\delta B_r/B_0=10^{-2}$"),
        (axes[1,2], "f_poinc_lown_1e-2",   "Poincaré: Low-n + sea $\\delta B_r/B_0=10^{-2}$"),
    ]
    for pax, pname, ptitle in poinc_specs:
        ppath = os.path.join(DATA, f"{pname}_poincare.csv")
        if os.path.exists(ppath):
            dfp = pd.read_csv(ppath)
            pax.scatter(dfp["R"], dfp["Z"], c=dfp["seed_idx"], s=0.35, cmap="turbo", alpha=0.85, rasterized=True)
        pax.plot(wp_c[:,0], wp_c[:,1], "k-", lw=1.2)
        pax.set_aspect("equal"); pax.set_title(ptitle, fontsize=9.5)
        pax.set_xlabel("R [m]"); pax.set_ylabel("Z [m]")
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig1_equilibrium_poincare.png"), dpi=160)
    plt.close(fig)

    # Fig 2: Lost alpha energy fraction & Boris vs GC vs ZOW
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.2, 5.0))
    def plot_series(ax_, prefix, dbs, label, style, col):
        xs, ys, es = [], [], []
        for db in dbs:
            d = load(f"{prefix}_{db}")
            if d:
                xs.append(float(db)); ys.append(d["fE_loss"]*100)
                se = binom_se(d["fN_loss"], d["N_particles"]) * (d["fE_loss"]/max(d["fN_loss"],1e-6) if d["fN_loss"]>0 else 0.0)
                es.append(se*100)
        if xs:
            ax_.errorbar(xs, ys, yerr=es, fmt=style, color=col, lw=2, ms=6, capsize=3, label=label)
    plot_series(a1, "b_global",  ["3e-4","1e-3","3e-3","6e-3","1e-2","1.5e-2","2e-2"], "ITER GC: global (n=1–5)", "o-", "#d62728")
    plot_series(a1, "b_lown",    ["6e-3","1e-2","2e-2"], "ITER GC: low-n + sea", "s-", "#ff7f0e")
    bx, by, be = [], [], []
    for db, cn in [("6e-3","b_barrier_6e-3"),("1e-2","b_barrier_1e-2_dt50"),("2e-2","b_barrier_2e-2_dt50")]:
        d = load(cn)
        if d:
            bx.append(float(db)); by.append(d["fE_loss"]*100)
            be.append(binom_se(d["fN_loss"],d["N_particles"])*(d["fE_loss"]/max(d["fN_loss"],1e-6) if d["fN_loss"]>0 else 0)*100)
    if bx: a1.errorbar(bx, by, yerr=be, fmt="^--", color="#9467bd", lw=2, ms=6, capsize=3, label="ITER GC: edge barrier (dt=50 ns)")
    plot_series(a1, "b_core",    ["3e-3","1e-2","2e-2"], "ITER GC: core-only (Izzo-like)", "v:", "#2ca02c")
    plot_series(a1, "b_n1",      ["1e-2","2e-2"],        "ITER GC: n=1 coherent", "d-.", "#8c564b")
    plot_series(a1, "zow_global",["3e-3","6e-3","1e-2","1.5e-2","2e-2"], "ITER ZOW (field line): global", "x--", "#1f77b4")
    dax = load("b_axisym")
    if dax: a1.axhline(dax["fE_loss"]*100, color="k", ls=":", lw=1.2, label=f"ITER axisym first-orbit ({dax['fE_loss']*100:.2f}%)")
    a1.set_xscale("log"); a1.set_xlabel(r"RMS radial perturbation $\delta B_r / B_0$")
    a1.set_ylabel(r"Lost alpha energy fraction $f_{E,\mathrm{loss}}$ [%]")
    a1.set_title("ITER Q=10 Alpha Energy Loss (t_TQ=1.5 ms, t_end=6 ms)")
    a1.legend(fontsize=7.8, loc="upper left")

    if tables["boris_vs_gc"]:
        labs, bv, gv, zv, bse, gse = [], [], [], [], [], []
        for r in tables["boris_vs_gc"]:
            labs.append(f"{r['topo']}\n{r['dB']:.0e}" if r["dB"]>0 else "axisym\n0")
            bv.append(r["boris_fE"]); gv.append(r["gc_fE"]); zv.append(r["zow_fE"])
            bse.append(r["boris_se"]); gse.append(r["gc_se"])
        x = np.arange(len(labs)); w = 0.26
        a2.bar(x-w, zv, w, color="#1f77b4", label="ZOW (field line)")
        a2.bar(x,   gv, w, yerr=gse, capsize=2, color="#d62728", label="GC (FOW)")
        a2.bar(x+w, bv, w, yerr=bse, capsize=2, color="#2ca02c", label="Full-orbit Boris (FOW+FLR)")
        a2.set_xticks(x); a2.set_xticklabels(labs, fontsize=8.5)
        a2.set_ylabel(r"$f_{E,\mathrm{loss}}$ [%] at $t=1.0$ ms (matched seed)")
        a2.set_title("Full-Orbit Boris vs GC vs ZOW (FLR/FOW Check)")
        a2.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig2_loss_vs_dB_topology.png"), dpi=160)
    plt.close(fig)

    # Fig 3: Time evolution & spectrum
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.3))
    for cname, lab, col in [("b_global_3e-3","global 3e-3","#1f77b4"),
                            ("b_global_6e-3","global 6e-3","#ff7f0e"),
                            ("b_global_1e-2","global 1e-2","#d62728"),
                            ("b_global_2e-2","global 2e-2","#9467bd"),
                            ("b_lown_1e-2","low-n 1e-2","#2ca02c")]:
        d = load(cname)
        if not d: continue
        t_ms = np.linspace(0, d["t_end_s"]*1e3, len(d["P_wall_MW_t"]), endpoint=False) + 0.5*(d["t_end_s"]*1e3/len(d["P_wall_MW_t"]))
        axes[0].plot(t_ms, np.array(d["P_wall_MW_t"])/1e3, lw=1.8, color=col, label=lab)
        axes[1].plot(t_ms, np.array(d["fE_loss_cum_t"])*100, lw=1.8, color=col, label=lab)
    axes[0].axvline(1.5, color="k", ls="--", lw=1.0, label=r"$t_{\rm TQ}=1.5$ ms")
    axes[0].set_xlabel("Time [ms]"); axes[0].set_ylabel(r"Alpha wall power $P_{\alpha,\mathrm{wall}}$ [GW]")
    axes[0].set_title("Time-Resolved Alpha Wall Power"); axes[0].legend(fontsize=7.5)
    axes[1].axvline(1.5, color="k", ls="--", lw=1.0)
    axes[1].set_xlabel("Time [ms]"); axes[1].set_ylabel(r"Cumulative $f_{E,\mathrm{loss}}(t)$ [%]")
    axes[1].set_title("Cumulative Lost Energy vs TQ"); axes[1].legend(fontsize=7.5)
    for cname, lab, col in [("b_global_6e-3","global 6e-3","#ff7f0e"),
                            ("b_global_1e-2","global 1e-2","#d62728"),
                            ("b_global_2e-2","global 2e-2","#9467bd")]:
        d = load(cname)
        if not d: continue
        eb = np.linspace(0, 3.52, len(d["E_loss_spec_frac"]), endpoint=False) + 0.5*(3.52/len(d["E_loss_spec_frac"]))
        axes[2].plot(eb, np.array(d["E_loss_spec_frac"])*100, lw=1.8, color=col, label=lab)
    axes[2].set_xlabel("Impact energy $E_{\\rm hit}$ [MeV]"); axes[2].set_ylabel("Fraction of $W_\\alpha$ per bin [%]")
    axes[2].set_title("Lost Alpha Impact Energy Spectrum"); axes[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig3_time_and_energy.png"), dpi=160)
    plt.close(fig)

    # Fig 4: Converged 2D Wall Footprints (Alphas vs Same-Field Bulk Conductive Proxy + Regional Breakdown)
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.4))
    if s42_full_pack is not None:
        mA, hA, eA = s42_full_pack
        bA = bin_hits(hA, eA, GEOM, "72x36")
        sgA = summarize_grid(mA, hA, eA, GEOM, "72x36")
        im = axes[0,0].imshow(bA["u"].T, origin="lower", aspect="auto", extent=[0, 1.0, 0, 360], cmap="inferno")
        plt.colorbar(im, ax=axes[0,0], label=r"Alpha fluence $u_\alpha$ [MJ/m²]")
        axes[0,0].set_title(
            f"Converged Alphas: Global $\\delta B_r/B_0=10^{{-2}}$ (N={mA['N_tot']:,})\n"
            f"W={mA['W_loss_MJ']:.2f} MJ, avg={sgA['u_mean_all']:.3f}, peak={sgA['u_peak']:.2f}±{sgA['u_peak_se']:.2f} MJ/m² (k={sgA['k_peak']})",
            fontsize=8.8
        )
        axes[0,0].set_xlabel(r"Normalized poloidal wall coord $s_{\rm wall}/L_{\rm wall}$")
        axes[0,0].set_ylabel(r"Toroidal angle $\varphi$ [deg]")

    if bulk_s42_pack is not None:
        mB, hB, eB = bulk_s42_pack
        bB = bin_hits(hB, eB, GEOM, "72x36")
        sgB = summarize_grid(mB, hB, eB, GEOM, "72x36")
        im = axes[0,1].imshow(bB["u"].T, origin="lower", aspect="auto", extent=[0, 1.0, 0, 360], cmap="inferno")
        plt.colorbar(im, ax=axes[0,1], label=r"Bulk conductive proxy $u_{\rm bulk}$ [MJ/m²]")
        axes[0,1].set_title(
            f"Same-Field Conductive Bulk-TQ Proxy ($f_{{\\rm cond}}=1$, N={mB['N_tot']:,})\n"
            f"W={mB['W_loss_MJ']:.1f} MJ, avg={sgB['u_mean_all']:.3f}, peak={sgB['u_peak']:.1f}±{sgB['u_peak_se']:.1f} MJ/m² (k={sgB['k_peak']})",
            fontsize=8.8
        )
        axes[0,1].set_xlabel(r"Normalized poloidal wall coord $s_{\rm wall}/L_{\rm wall}$")
        axes[0,1].set_ylabel(r"Toroidal angle $\varphi$ [deg]")

    # Bottom-left: High-N global 2e-2 (or fallback b_global_2e-2)
    p2 = load_pooled_batches(DATA, ["r_global_2e-2"]) or load_pooled_batches(DATA, ["b_global_2e-2"])
    if p2 is not None:
        m2, h2, e2 = p2
        b2 = bin_hits(h2, e2, GEOM, "72x36")
        sg2 = summarize_grid(m2, h2, e2, GEOM, "72x36")
        im = axes[1,0].imshow(b2["u"].T, origin="lower", aspect="auto", extent=[0, 1.0, 0, 360], cmap="inferno")
        plt.colorbar(im, ax=axes[1,0], label=r"Alpha fluence $u_\alpha$ [MJ/m²]")
        axes[1,0].set_title(
            f"Alphas: Global $\\delta B_r/B_0=2\\times 10^{{-2}}$ (N={m2['N_tot']:,})\n"
            f"W={m2['W_loss_MJ']:.1f} MJ, avg={sg2['u_mean_all']:.3f}, peak={sg2['u_peak']:.2f}±{sg2['u_peak_se']:.2f} MJ/m² (k={sg2['k_peak']})",
            fontsize=8.8
        )
        axes[1,0].set_xlabel(r"Normalized poloidal wall coord $s_{\rm wall}/L_{\rm wall}$")
        axes[1,0].set_ylabel(r"Toroidal angle $\varphi$ [deg]")

    # Bottom-right: Regional breakdown
    rax = axes[1, 1]
    rdbs = ["3e-3", "6e-3", "1e-2", "1.5e-2", "2e-2"]
    rvals = {k: [] for k in ["OUTBOARD_FW","TOP_FW","INBOARD_FW","DIVERTOR"]}
    rlabs = []
    for db in rdbs:
        d = load(f"b_global_{db}")
        if d:
            rlabs.append(db)
            for k in rvals: rvals[k].append(d["fE_regions"][k]*100)
    if rlabs:
        x = np.arange(len(rlabs)); bot = np.zeros(len(rlabs))
        for k, col in [("OUTBOARD_FW","#1f77b4"),("TOP_FW","#2ca02c"),("INBOARD_FW","#9467bd"),("DIVERTOR","#d62728")]:
            v = np.array(rvals[k])
            rax.bar(x, v, bottom=bot, color=col, label=k)
            bot += v
        rax.set_xticks(x); rax.set_xticklabels(rlabs)
        rax.set_xlabel(r"Global $\delta B_r/B_0$"); rax.set_ylabel(r"Lost $W_\alpha$ fraction [%]")
        rax.set_title("Regional Wall-Loss Partitioning (ITER GC)")
        rax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig4_wall_footprint_2d.png"), dpi=160)
    plt.close(fig)

    # Fig 5: Sensitivity & Convergence panels (updated N-convergence up to 48k!)
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.0))
    s_ax = axes[0, 0]
    sens_cases = [
        ("c_tTQ_0.5e-3","tTQ=0.5 ms"), ("c_tTQ_3.0e-3","tTQ=3.0 ms"), ("c_tTQ_5.0e-3","tTQ=5.0 ms"),
        ("c_ne3e20_D","ne_post=3e20 D"), ("c_ne1e21_D","ne_post=1e21 D"), ("c_ne1e21_Ne6","ne_post=1e21 Ne6+"),
        ("c_Tf_5eV","Tf=5 eV"), ("c_Tf_50eV","Tf=50 eV"),
        ("c_Ephi0_5","E_phi=5 V/m"), ("c_Ephi0_15","E_phi=15 V/m"), ("c_Ephi0_30","E_phi=30 V/m"),
        ("c_noE3d","no Faraday E_3D"), ("c_mono35","mono 3.52 MeV"), ("c_nocoll","collisionless"),
        ("b_rot1k_1e-2","f_rot=1 kHz"),
    ]
    slabs, svals = [], []
    base_d = load("b_global_1e-2")
    base_fe = base_d["fE_loss"]*100 if base_d else 0.0
    for cn, cl in sens_cases:
        d = load(cn)
        if d: slabs.append(cl); svals.append(d["fE_loss"]*100)
    if slabs:
        y = np.arange(len(slabs))
        s_ax.barh(y, svals, color="#4c78a8")
        s_ax.axvline(base_fe, color="#d62728", ls="--", lw=1.5, label=f"Baseline ({base_fe:.1f}%)")
        s_ax.set_yticks(y); s_ax.set_yticklabels(slabs, fontsize=8)
        s_ax.set_xlabel(r"$f_{E,\mathrm{loss}}$ [%]")
        s_ax.set_title(r"Sensitivity around Global $\delta B_r/B_0=10^{-2}$")
        s_ax.legend(fontsize=8)

    c1 = axes[0, 1]
    if rev_conv_rows:
        ns = [r["N"] for r in rev_conv_rows]
        fs = [r["fE_loss_pct"] for r in rev_conv_rows]
        es = [r["fE_se_pct"] for r in rev_conv_rows]
        c1.errorbar(ns, fs, yerr=es, fmt="o-", color="#d62728", capsize=3, label="GC seed=42")
        if "rev_phase_ensemble" in tables:
            ps = tables["rev_phase_ensemble"]
            c1.axhspan(ps["fE_loss_pct_mean"]-ps["fE_loss_pct_std"], ps["fE_loss_pct_mean"]+ps["fE_loss_pct_std"],
                       color="#ff7f0e", alpha=0.22,
                       label=f"5-seed phase SD ({ps['fE_loss_pct_mean']:.1f}±{ps['fE_loss_pct_std']:.1f}%)")
        c1.set_xscale("log"); c1.set_xlabel("Marker count N"); c1.set_ylabel(r"$f_{E,\mathrm{loss}}$ [%]")
        c1.set_title("Total Energy-Loss Convergence & Phase Variance")
        c1.legend(fontsize=8)

    c2 = axes[1, 0]
    if tables["conv_dt_gc"]:
        dts = [r["dt_s"]*1e9 for r in tables["conv_dt_gc"]]
        fs  = [r["fE_loss_pct"] for r in tables["conv_dt_gc"]]
        es  = [r["fE_se_pct"] for r in tables["conv_dt_gc"]]
        c2.errorbar(dts, fs, yerr=es, fmt="s-", color="#1f77b4", capsize=3, label="GC (t_end=3 ms)")
        c2.set_xscale("log"); c2.set_xlabel(r"GC time step $\Delta t$ [ns]"); c2.set_ylabel(r"$f_{E,\mathrm{loss}}$ [%]")
        c2.set_title("GC Time-Step Convergence (50–400 ns)")
        c2.legend(fontsize=8)

    c3 = axes[1, 1]
    if tables["rr_bench"]:
        dbs = [r["dB"] for r in tables["rr_bench"]]
        c3.loglog(dbs, [r["D_RR_iso"] for r in tables["rr_bench"]], "k--", lw=1.6, label=r"Analytic $D_{\rm RR}=\frac{1}{2}\pi q R v_{\alpha 0}(\delta B_r/B_0)^2$")
        c3.loglog(dbs, [r["D_zow"] for r in tables["rr_bench"]], "o-", color="#1f77b4", label="ZOW field-line (cyl)")
        c3.loglog(dbs, [max(1.0, r["D_gc_excess"]) for r in tables["rr_bench"]], "s-", color="#d62728", label=r"GC $\alpha$: $D_{\rm eff}-D_{\rm eff}(0)$")
        c3.set_xlabel(r"RMS $\delta B_r / B_0$"); c3.set_ylabel(r"Effective diffusivity $D_{\rm eff}$ [m²/s]")
        c3.set_title("Cylindrical RR Benchmark (t=0.02 ms)")
        c3.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "fig5_sensitivity_convergence.png"), dpi=160)
    plt.close(fig)

    # Fig 6 (NEW): Peak Fluence Convergence in N, Area Scaling, and Like-for-Like Bulk Comparison
    if rev_conv_rows and s42_full_pack is not None:
        fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.6))

        # (0,0) Marker-count convergence of u_peak at fixed grids + split-half CV reference
        ax = axes[0, 0]
        ns = [r["N"] for r in rev_conv_rows]
        s42_sum_tmp = tables.get("rev_s42_full_summary", {})
        a36 = s42_sum_tmp.get("36x18", {}).get("A_peak_m2", 1.23)
        a72 = s42_sum_tmp.get("72x36", {}).get("A_peak_m2", 0.31)
        a144 = s42_sum_tmp.get("144x72", {}).get("A_peak_m2", 0.068)
        for uk, sek, col, mk, lab in [
            ("u36",     "u36_se",    "#1f77b4", "o-", f"36×18 ($A_{{\\rm pk}}={a36:.2f}\\,$m²)"),
            ("u_ea1",   "u_ea1_se",  "#2ca02c", "D:", "Equal-area $1.00\\,$m²"),
            ("u72",     "u72_se",    "#d62728", "s-", f"72×36 ($A_{{\\rm pk}}={a72:.2f}\\,$m²)"),
            ("u_ea025", "u_ea025_se","#ff7f0e", "v:", "Equal-area $0.25\\,$m²"),
            ("u144",    "u144_se",   "#9467bd", "^-", f"144×72 ($A_{{\\rm pk}}={a144:.3f}\\,$m², unconverged)"),
        ]:
            xs, ys, es = [], [], []
            for r in rev_conv_rows:
                if r.get(uk) is not None:
                    xs.append(r["N"]); ys.append(r[uk])
                    es.append(r[sek] if r.get(sek) is not None else 0.0)
            if xs:
                ax.errorbar(xs, ys, yerr=es, fmt=mk, color=col, lw=1.7, ms=5.0, capsize=2.5, label=lab)
        if "rev_split_half_cv" in tables:
            cv_map = {c["grid"]: c for c in tables["rev_split_half_cv"] if c}
            for gk, col in [("36x18","#1f77b4"), ("72x36","#d62728"), ("144x72","#9467bd")]:
                if gk in cv_map:
                    ax.axhline(cv_map[gk]["u_cv"], color=col, ls="--", lw=1.0, alpha=0.75)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("Marker count N (seed 42, global $\\delta B_r/B_0=10^{-2}$)")
        ax.set_ylabel(r"Peak alpha fluence $u_{\alpha,\mathrm{peak}}$ [MJ/m²]")
        ax.set_title("Peak Fluence Convergence in N (dashed = unbiased split-half CV)")
        ax.legend(fontsize=7.3, loc="upper right")

        # (0,1) Peak fluence vs physical averaging area A_bin (equal-area + (s,phi) + shift band + 5-seed ensemble)
        ax = axes[0, 1]
        cv_map = {c["grid"]: c for c in tables.get("rev_split_half_cv", []) if c}
        sh_map = {s["grid"]: s for s in tables.get("rev_shift_sens", []) if s}
        s42_sum = tables.get("rev_s42_full_summary", {})
        ea_grids = ["ea_0.10m2", "ea_0.25m2", "ea_1.0m2"]
        sp_grids = ["144x72", "72x36", "36x18"]
        if all(g in s42_sum for g in ea_grids):
            xs_ea = [s42_sum[g]["A_peak_m2"] for g in ea_grids]
            ys_ea = [s42_sum[g]["u_peak"] for g in ea_grids]
            es_ea = [s42_sum[g]["u_peak_se"] for g in ea_grids]
            ax.errorbar(xs_ea, ys_ea, yerr=es_ea, fmt="o-", color="#d62728", lw=2, ms=6.5, capsize=3,
                        label=f"Seed 42 (N={s42_full_pack[0]['N_tot']:,}), equal-area bins")
            if all(g in sh_map for g in ea_grids):
                ax.fill_between(xs_ea, [sh_map[g]["u_min"] for g in ea_grids],
                                [sh_map[g]["u_max"] for g in ea_grids], color="#d62728", alpha=0.15, label="4-shift bin-alignment band")
        if all(g in s42_sum for g in sp_grids):
            xs_sp = [s42_sum[g]["A_peak_m2"] for g in sp_grids]
            ys_sp = [s42_sum[g]["u_peak"] for g in sp_grids]
            es_sp = [s42_sum[g]["u_peak_se"] for g in sp_grids]
            ax.errorbar(xs_sp, ys_sp, yerr=es_sp, fmt="s--", color="#1f77b4", lw=1.6, ms=5.5, capsize=3,
                        label=r"Seed 42, $(s_{\rm wall},\varphi)$ grids (144/72/36)")
        if "rev_continuous_disks" in tables:
            dks = tables["rev_continuous_disks"]
            ax.errorbar([d["A_exact_alpha_m2"]*0.95 for d in dks], [d["alpha_cv"] for d in dks],
                        yerr=[d["alpha_cv_se"] for d in dks], fmt="^:", color="#2ca02c", lw=1.6, ms=6, capsize=3,
                        label="Seed 42, grid-free 3D disk CV")
        if "rev_phase_ensemble" in tables:
            ens = tables["rev_phase_ensemble"]
            xs_e = [s42_sum[g]["A_peak_m2"] for g in ea_grids]
            ys_e = [ens[f"u_{g}_mean"] for g in ea_grids]
            es_e = [ens[f"u_{g}_std"] for g in ea_grids]
            ax.errorbar([x*1.06 for x in xs_e], ys_e, yerr=es_e, fmt="D-", color="#ff7f0e", lw=2, ms=6, capsize=3,
                        label="5-seed MHD phase mean ± SD (equal-area)")
        # Mark FLR area floor (pi * rho_alpha^2 ~ 0.008 m^2, (2*rho_alpha)^2 ~ 0.01 m^2, and 0.1 m^2 near-FLR)
        ax.axvspan(0.03, 0.10, color="gray", alpha=0.15, label=r"Near GC/FLR scale ($\Delta s \sim 2\rho_\alpha$)")
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel(r"Physical bin averaging area $A_{\rm bin}$ [m²]")
        ax.set_ylabel(r"Converged peak alpha fluence $u_{\alpha,\mathrm{peak}}$ [MJ/m²]")
        ax.set_title("Physical Scale Dependence of Alpha Peak Fluence")
        ax.legend(fontsize=7.5, loc="upper right")

        # (1,0) Like-for-like Bulk TQ Comparison (log scale bar chart)
        ax = axes[1, 0]
        if "global_1e-2_s42" in bulk_comps:
            c1 = bulk_comps["global_1e-2_s42"]["by_grid"]["ea_1.0m2"]
            c025 = bulk_comps["global_1e-2_s42"]["by_grid"]["ea_0.25m2"]
            cats = [
                "Whole-wall\navg (812 m²)",
                "Main FW\navg (676 m²)",
                "Peak (1.0 m²)\nvs cond. proxy",
                "Peak (0.25 m²)\nvs cond. proxy",
                "Peak (0.25 m²)\nvs 10% cond.",
                "Peak (0.25 m²)\nvs rad. FW (PF=2)",
            ]
            alpha_v = [
                c1["u_alpha_avg_all"],
                c1["u_alpha_avg_fw"],
                c1["alpha_peak"],
                c025["alpha_peak"],
                c025["alpha_peak"],
                c025["alpha_peak"],
            ]
            bulk_v = [
                c1["u_th_avg_all"],
                c1["u_th_avg_fw"],
                c1["bulk_cond_peak"],
                c025["bulk_cond_peak"],
                c025["bulk_cond10_peak"],
                c025["bulk_rad90_peak_PF2p0"],
            ]
            x = np.arange(len(cats)); w = 0.36
            ax.bar(x - w/2, bulk_v, w, color="#4c78a8", label="Bulk plasma TQ (like-for-like)")
            ax.bar(x + w/2, alpha_v, w, color="#d62728", label="Fusion alphas (global $10^{-2}$, seed 42)")
            for i in range(len(cats)):
                pct = 100.0 * alpha_v[i] / bulk_v[i]
                ax.text(x[i] + w/2, alpha_v[i]*1.18, f"{pct:.1f}%", ha="center", va="bottom", fontsize=7.5, color="#b00")
            ax.set_yscale("log")
            ax.set_xticks(x); ax.set_xticklabels(cats, fontsize=7.5)
            ax.set_ylabel(r"Fluence $u$ [MJ/m²]")
            ax.set_title("Like-for-Like Alpha vs Bulk TQ Wall Fluence")
            ax.set_ylim(3e-3, max(bulk_v)*3.0)
            ax.legend(fontsize=8, loc="upper left")

        # (1,1) Converged 5-seed phase ensemble: old low-N biased vs converged high-N
        ax = axes[1, 1]
        if rev_phase_rows:
            seeds = [r["phase_seed"] for r in rev_phase_rows]
            x = np.arange(len(seeds)); w = 0.25
            old72 = [load(f"b_global_1e-2" if s == 42 else f"e_phase_global_{s}")["u_peak_MJm2_72x36"] for s in seeds]
            new72 = [r["u_72x36"] for r in rev_phase_rows]
            se72  = [r["se_72x36"] for r in rev_phase_rows]
            new1  = [r["u_ea_1.0m2"] for r in rev_phase_rows]
            se1   = [r["se_ea_1.0m2"] for r in rev_phase_rows]
            ax.bar(x - w, old72, w, color="#cccccc", edgecolor="#555", label="Old 72×36 (N=1.5k–4k, shot-noise biased)")
            ax.bar(x,     new72, w, yerr=se72, capsize=3, color="#d62728", label="Converged 72×36 (N=6k–48k, ~0.25 m²)")
            ax.bar(x + w, new1,  w, yerr=se1,  capsize=3, color="#1f77b4", label="Converged equal-area 1.00 m²")
            ax.set_xticks(x); ax.set_xticklabels([f"seed {s}" for s in seeds], fontsize=8.5)
            ax.set_ylabel(r"Peak alpha fluence $u_{\alpha,\mathrm{peak}}$ [MJ/m²]")
            ax.set_title("5-Seed MHD Phase Ensemble: Shot-Noise Removal & Phase Variance")
            ax.legend(fontsize=7.5)

        fig.tight_layout()
        fig.savefig(os.path.join(FIGS, "fig6_peak_convergence_and_bulk_comparison.png"), dpi=160)
        plt.close(fig)

    print("[ANALYZE OK] Wrote results_tables.json, results_tables.md, and figures in figures/")


if __name__ == "__main__":
    main()
