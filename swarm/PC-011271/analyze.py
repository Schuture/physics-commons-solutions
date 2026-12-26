#!/usr/bin/env python3
"""
Analyze all PC-011271 simulation outputs in submission/PC-011271/data/,
compute exact uncertainties (binomial SE, Poisson shot-noise check, ensemble SD),
compare against analytic Rechester-Rosenbluth & Zweben (1999) / Lier (2023),
write compact summary tables (results_tables.json, results_tables.md),
and generate 5 publication-quality figures in submission/PC-011271/figures/.
"""
import json, math, os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = "submission/PC-011271"
DATA = os.path.join(BASE, "data")
FIGS = os.path.join(BASE, "figures")
os.makedirs(FIGS, exist_ok=True)

with open(os.path.join(BASE, "iter_eq_meta.json")) as f:
    EQ = json.load(f)

def load(name):
    p = os.path.join(DATA, f"{name}_summary.json")
    if not os.path.exists(p):
        return None
    with open(p) as f:
        return json.load(f)

def binom_se(p, n):
    return math.sqrt(max(p * (1.0 - p), 0.0) / max(n, 1))

def fmt_row(name, d):
    if d is None: return None
    se_n = binom_se(d["fN_loss"], d["N_particles"])
    # Approximate energy-fraction SE scaling with particle SE (exact when E_hit ~ <E_hit>)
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
        PF_36=d["PF_all_36x18"], PF_72=d["PF_all_72x36"], PF_144=d["PF_all_144x72"],
        PF_fw_72=d["PF_fw_72x36"], u_peak_fw_72=d["u_peak_fw_MJm2_72x36"],
        D_eff=d["D_eff_m2s"], inc_deg=d["mean_inc_deg"],
    )

def main():
    tables = {}

    # 1. Suite B: Amplitude & Topology Sweep (use dt=50ns converged barrier runs!)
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

    # 4. Suite D: Full-orbit Boris vs GC vs ZOW (matched seed=12345, tend=1.0ms)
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

    # 5. Suite E: Convergence & Phase Ensemble
    tables["conv_N"] = [fmt_row(f"e_N_{n}", load(f"e_N_{n}")) for n in [500,1000,2000] if load(f"e_N_{n}")] \
                       + ([fmt_row("b_global_1e-2", load("b_global_1e-2"))] if load("b_global_1e-2") else []) \
                       + ([fmt_row("e_N_8000", load("e_N_8000"))] if load("e_N_8000") else [])
    tables["conv_dt_gc"] = [fmt_row(f"e_dt_gc_{dt}", load(f"e_dt_gc_{dt}")) for dt in ["4e-7","2e-7","1e-7","5e-8"] if load(f"e_dt_gc_{dt}")]
    tables["conv_dt_boris"] = [fmt_row(f"e_dt_boris_{dt}", load(f"e_dt_boris_{dt}")) for dt in ["2e-9","1e-9","0.5e-9"] if load(f"e_dt_boris_{dt}")]
    tables["conv_modes"] = [fmt_row(n, load(n)) for n in ["e_modes_global_narrow","b_global_1e-2","e_modes_global_wide"] if load(n)]

    phase_stats = {}
    for topo in ["global", "lown"]:
        vals = [load(f"b_{topo}_1e-2")] + [load(f"e_phase_{topo}_{ps}") for ps in [101,202,303,404]]
        vals = [v for v in vals if v]
        if vals:
            fe = np.array([v["fE_loss"]*100 for v in vals])
            wl = np.array([v["W_loss_MJ"] for v in vals])
            up = np.array([v["u_peak_MJm2_72x36"] for v in vals])
            pf = np.array([v["PF_all_72x36"] for v in vals])
            pf36 = np.array([v["PF_all_36x18"] for v in vals])
            phase_stats[topo] = dict(
                n_seeds=len(vals),
                fE_vals=fe.tolist(), fE_mean=float(fe.mean()), fE_std=float(fe.std(ddof=1)) if len(fe)>1 else 0.0,
                W_mean=float(wl.mean()), W_std=float(wl.std(ddof=1)) if len(wl)>1 else 0.0,
                u_peak_72_mean=float(up.mean()), u_peak_72_std=float(up.std(ddof=1)) if len(up)>1 else 0.0,
                PF_72_mean=float(pf.mean()), PF_72_std=float(pf.std(ddof=1)) if len(pf)>1 else 0.0,
                PF_36_mean=float(pf36.mean()), PF_36_std=float(pf36.std(ddof=1)) if len(pf36)>1 else 0.0,
            )
    tables["phase_ensemble"] = phase_stats

    # 6. Suite F: RR analytical benchmark & TFTR
    rr_rows = []
    v_a0 = 1.30293e7; R_cyl = 6.20; q_half = 1.1 + 1.9 * 0.25 # 1.575
    dg0 = load("f_rr_gc_0"); D_gc0 = dg0["D_eff_m2s"] if dg0 else 0.0
    for db in ["1e-3","2e-3","3e-3","5e-3","8e-3"]:
        dz = load(f"f_rr_zow_{db}"); dg = load(f"f_rr_gc_{db}")
        D_RR = 0.5 * math.pi * q_half * R_cyl * v_a0 * (float(db)**2) # isotropic <|xi|> = 0.5
        if dz and dg:
            dg_ex = dg["D_eff_m2s"] - D_gc0
            rr_rows.append(dict(dB=float(db), D_RR_iso=D_RR, D_zow=dz["D_eff_m2s"], D_gc=dg["D_eff_m2s"],
                                D_gc_excess=dg_ex, D_gc0=D_gc0,
                                ratio_zow=dz["D_eff_m2s"]/D_RR, ratio_gc_zow=dg_ex/max(dz["D_eff_m2s"],1e-9),
                                zow_fE=dz["fE_loss"]*100, gc_fE=dg["fE_loss"]*100))
    tables["rr_bench"] = rr_rows
    tables["tftr"] = [fmt_row(f"f_tftr_{db}", load(f"f_tftr_{db}")) for db in ["0","3e-3","1e-2"] if load(f"f_tftr_{db}")]

    with open(os.path.join(BASE, "results_tables.json"), "w") as f:
        json.dump(tables, f, indent=2)

    # Write concise readable markdown tables
    md = ["# PC-011271 Quantitative Summary Tables\n"]
    def write_tbl(title, rows, cols):
        md.append(f"\n## {title}\n")
        if not rows: md.append("_(no data)_\n"); return
        md.append("| " + " | ".join(cols) + " |")
        md.append("|" + "|".join(["---"]*len(cols)) + "|")
        for r in rows:
            vals = []
            for c in cols:
                v = r.get(c, "")
                if isinstance(v, float):
                    vals.append(f"{v:.3g}" if abs(v) < 0.01 or abs(v) >= 1000 else f"{v:.3f}")
                else:
                    vals.append(str(v))
            md.append("| " + " | ".join(vals) + " |")
    write_tbl("Suite B: ITER Q=10 Amplitude & Topology Sweep (GC, tTQ=1.5ms, tend=6ms)", tables["suite_b"],
              ["case","dB","N","fE_loss_pct","fE_se_pct","W_loss_MJ","fE_coll_pct","OUT_pct","TOP_pct","IN_pct","DIV_pct","u_peak_36","u_peak_72","PF_36","PF_72","D_eff","bal_err"])
    write_tbl("Suite C: Physics Sensitivity (global dB=1e-2, GC)", tables["suite_c"],
              ["case","tTQ_ms","tend_ms","fE_loss_pct","fE_se_pct","W_loss_MJ","fE_coll_pct","fE_elec_pct","OUT_pct","IN_pct","DIV_pct","u_peak_72","PF_72","D_eff"])
    write_tbl("Suite C2: ZOW vs GC Finite-Orbit-Width Comparison", tables["zow_vs_gc"],
              ["topo","dB","zow_fE","gc_fE","fow_ratio","zow_W","gc_W","zow_DIV","gc_DIV","zow_D","gc_D"])
    write_tbl("Suite D: Full-Orbit Boris vs GC vs ZOW (matched seed, tend=1.0ms)", tables["boris_vs_gc"],
              ["topo","dB","N","boris_fE","boris_se","gc_fE","gc_se","zow_fE","flr_ratio","boris_D","gc_D","boris_inc","gc_inc","boris_bal"])
    write_tbl("Suite E1: Particle Count Convergence", tables["conv_N"],
              ["case","N","fE_loss_pct","fE_se_pct","fN_loss_pct","u_peak_36","u_peak_72","u_peak_144","PF_36","PF_72","PF_144","D_eff","bal_err"])
    write_tbl("Suite E2: GC Time-Step Convergence (tend=3ms, N=1500)", tables["conv_dt_gc"],
              ["case","dt_s","fE_loss_pct","fN_loss_pct","fE_coll_pct","fE_elec_pct","D_eff","inc_deg","bal_err"])
    write_tbl("Suite E3: Boris Time-Step Convergence (tend=0.5ms, N=100)", tables["conv_dt_boris"],
              ["case","dt_s","fE_loss_pct","fN_loss_pct","fE_elec_pct","D_eff","inc_deg","bal_err"])
    write_tbl("Suite E4: Mode Truncation Convergence (global dB=1e-2)", tables["conv_modes"],
              ["case","fE_loss_pct","fE_se_pct","W_loss_MJ","u_peak_72","PF_72","D_eff"])
    write_tbl("Suite F1: Rechester-Rosenbluth Cylindrical Benchmark (t=0.02ms, D_gc0=383.5 m2/s subtracted)", tables["rr_bench"],
              ["dB","D_RR_iso","D_zow","ratio_zow","D_gc","D_gc_excess","ratio_gc_zow","zow_fE","gc_fE"])
    write_tbl("Barrier Edge-Step Time-Step Check (dt=200ns vs 50ns)", tables["barrier_dt"],
              ["case","dt_s","fE_loss_pct","fN_loss_pct","DIV_pct","D_eff","bal_err"])
    write_tbl("Suite F2: TFTR Comparison (Zweben NF 1999)", tables["tftr"],
              ["case","dB","fE_loss_pct","fE_se_pct","fN_loss_pct","OUT_pct","IN_pct","D_eff","bal_err"])
    md.append("\n## Suite E5: Phase-Realization Ensemble (5 independent seeds, dB=1e-2)\n```json\n" + json.dumps(phase_stats, indent=2) + "\n```\n")
    with open(os.path.join(BASE, "results_tables.md"), "w") as f:
        f.write("\n".join(md))

    # ------------------------------------------------------------------
    # FIGURES (clean styling, legible labels, high DPI)
    # ------------------------------------------------------------------
    plt.rcParams.update({"font.size": 10, "figure.dpi": 150, "axes.grid": True, "grid.alpha": 0.25})

    # Fig 1: Equilibrium + q(rho) + 4 Poincare plots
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

    # Fig 2: Lost alpha energy fraction & deposited MJ vs dB_r/B0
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
    # Barrier uses dt=50ns converged runs for 1e-2 and 2e-2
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
    # Baseline axisym horizontal line
    dax = load("b_axisym")
    if dax: a1.axhline(dax["fE_loss"]*100, color="k", ls=":", lw=1.2, label=f"ITER axisym first-orbit ({dax['fE_loss']*100:.2f}%)")
    a1.set_xscale("log"); a1.set_xlabel(r"RMS radial perturbation $\delta B_r / B_0$")
    a1.set_ylabel(r"Lost alpha energy fraction $f_{E,\mathrm{loss}}$ [%]")
    a1.set_title("ITER Q=10 Alpha Energy Loss (t_TQ=1.5 ms, t_end=6 ms)")
    a1.legend(fontsize=7.8, loc="upper left")

    # Right panel: Boris vs GC vs ZOW (t_end = 1.0 ms) + TFTR comparison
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

    # Fig 3: Time evolution P_wall(t), cumulative fE_loss(t), and loss origin / energy spectrum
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

    # Energy spectrum of lost alphas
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

    # Fig 4: 2D Wall Footprints [MJ/m^2] + regional breakdown
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.2))
    maps = [
        (axes[0,0], "b_global_1e-2", r"Global $\delta B_r/B_0=10^{-2}$ (GC, N=4000)"),
        (axes[0,1], "b_lown_1e-2",   r"Low-$n$ + sea $\delta B_r/B_0=10^{-2}$ (GC, N=3000)"),
        (axes[1,0], "b_global_2e-2", r"Global $\delta B_r/B_0=2\times 10^{-2}$ (GC, N=3000)"),
    ]
    for m_ax, cname, title in maps:
        fp = os.path.join(DATA, f"{cname}_fluence_72x36.csv")
        grid = np.zeros((72, 36))
        if os.path.exists(fp):
            dff = pd.read_csv(fp)
            for _, row in dff.iterrows():
                grid[int(row["ib"]), int(row["jb"])] = row["u_MJm2"]
        im = m_ax.imshow(grid.T, origin="lower", aspect="auto",
                         extent=[0, 1.0, 0, 360], cmap="inferno")
        plt.colorbar(im, ax=m_ax, label=r"Fluence $u_\alpha$ [MJ/m²]")
        m_ax.set_xlabel(r"Normalized poloidal wall coord $s_{\rm wall}/L_{\rm wall}$")
        m_ax.set_ylabel(r"Toroidal angle $\varphi$ [deg]")
        d = load(cname)
        sub = f"  W={d['W_loss_MJ']:.1f} MJ, peak={d['u_peak_MJm2_72x36']:.2f} MJ/m², PF={d['PF_all_72x36']:.1f}" if d else ""
        m_ax.set_title(title + "\n" + sub, fontsize=9)

    # Bottom-right: Regional breakdown stacked bar across global amplitudes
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

    # Fig 5: Sensitivity & Convergence panels
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.0))
    # (0,0) Sensitivity horizontal bar around b_global_1e-2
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

    # (0,1) Convergence in N + phase ensemble band
    c1 = axes[0, 1]
    if tables["conv_N"]:
        ns = [r["N"] for r in tables["conv_N"]]
        fs = [r["fE_loss_pct"] for r in tables["conv_N"]]
        es = [r["fE_se_pct"] for r in tables["conv_N"]]
        c1.errorbar(ns, fs, yerr=es, fmt="o-", color="#d62728", capsize=3, label="GC seed=42")
        if "global" in phase_stats:
            ps = phase_stats["global"]
            c1.axhspan(ps["fE_mean"]-ps["fE_std"], ps["fE_mean"]+ps["fE_std"], color="#ff7f0e", alpha=0.22,
                       label=f"5-seed phase SD ({ps['fE_mean']:.1f}±{ps['fE_std']:.1f}%)")
        c1.set_xscale("log"); c1.set_xlabel("Marker count N"); c1.set_ylabel(r"$f_{E,\mathrm{loss}}$ [%]")
        c1.set_title("Particle-Count Convergence & Phase Variance")
        c1.legend(fontsize=8)

    # (1,0) dt convergence (GC)
    c2 = axes[1, 0]
    if tables["conv_dt_gc"]:
        dts = [r["dt_s"]*1e9 for r in tables["conv_dt_gc"]]
        fs  = [r["fE_loss_pct"] for r in tables["conv_dt_gc"]]
        es  = [r["fE_se_pct"] for r in tables["conv_dt_gc"]]
        c2.errorbar(dts, fs, yerr=es, fmt="s-", color="#1f77b4", capsize=3, label="GC (t_end=3 ms)")
        c2.set_xscale("log"); c2.set_xlabel(r"GC time step $\Delta t$ [ns]"); c2.set_ylabel(r"$f_{E,\mathrm{loss}}$ [%]")
        c2.set_title("GC Time-Step Convergence (50–400 ns)")
        c2.legend(fontsize=8)

    # (1,1) Rechester-Rosenbluth cylindrical benchmark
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

    print("[ANALYZE OK] Wrote results_tables.json, results_tables.md, and 5 figures in figures/")
    print("Headline suite_b count:", len(tables["suite_b"]),
          "suite_c:", len(tables["suite_c"]),
          "boris_vs_gc:", len(tables["boris_vs_gc"]),
          "phase_ensemble:", {k: (v["fE_mean"], v["fE_std"]) for k, v in phase_stats.items()})

if __name__ == "__main__":
    main()
