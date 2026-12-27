"""Analyze long multi-seed trajectories, update summary_results.json, and regenerate plots.

Reads trajectory .npz files produced by long_stationarity.py (default: long_runs),
computes split-half and inter-seed stationarity metrics + PBE fits across both the original
[15k, 45k] window and extended late windows ([60k, 135k], [75k, 135k], [60k, 105k]),
adds exact per-unit-time merger/split rates to ic_D25 in summary_results.json,
and generates updated fig2_pbe_vs_pde.png and new fig5_stationarity_multiseed.png.
"""
import glob
import json
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import ks_2samp, wasserstein_distance, gamma as gamma_dist

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from long_stationarity import extract_window_arrays, fit_pbe_on_window


def block_series(npz_path, t_edges):
    d = np.load(npz_path)
    ts, Ns, all_d, all_t, pols = d["ts"], d["Ns"], d["all_d"], d["all_t"], d["pols"]
    out = []
    for t0, t1 in zip(t_edges[:-1], t_edges[1:]):
        mf = (ts > t0) & (ts <= t1)
        if not np.any(mf):
            continue
        ma = (all_t > t0) & (all_t <= t1)
        ad = all_d[ma]
        mu = float(ad.mean()) if len(ad) else 0.0
        sd = float(ad.std()) if len(ad) else 0.0
        out.append({
            "t_mid": 0.5 * (t0 + t1), "t0": float(t0), "t1": float(t1),
            "N_mean": float(Ns[mf].mean()), "d_mean": mu, "d_std": sd,
            "alpha": (mu / sd) ** 2 if sd > 0 else 0.0,
            "P_pol": float(np.nanmean(pols[mf])),
        })
    return out


def window_stats_only(data):
    runs = data["per_run"]
    pair_ks, pair_w1 = [], []
    for i in range(len(runs)):
        for j in range(i + 1, len(runs)):
            pair_ks.append(float(ks_2samp(runs[i]["all_d"], runs[j]["all_d"]).statistic))
            pair_w1.append(float(wasserstein_distance(runs[i]["all_d"], runs[j]["all_d"])))
    ad = data["all_d"]
    mu, sd = float(ad.mean()), float(ad.std())
    return {
        "T_window": data["T_window"], "n_runs": data["n_runs"],
        "N_mean": float(np.mean(data["Ns"])), "f_area": float(np.mean(data["f_areas"])),
        "d_mean": mu, "d_std": sd, "gamma_alpha": (mu / sd) ** 2 if sd > 0 else 0.0,
        "P_pol": float(np.nanmean(data["pols"])),
        "inter_seed_ks": pair_ks, "inter_seed_w1": pair_w1,
        "per_run_summary": [{k: v for k, v in r.items() if k != "all_d"} for r in runs],
    }


def strip_weights(fit_dict):
    out = {k: v for k, v in fit_dict.items() if k not in ("d_grid", "models")}
    out["models"] = {}
    for mn, mv in fit_dict["models"].items():
        out["models"][mn] = {k: v for k, v in mv.items() if k != "w"}
    return out


def main(run_dir="long_runs"):
    sr_path = os.path.join(HERE, "summary_results.json")
    sr = json.load(open(sr_path))

    # 1. Add exact T_meas and per-unit-time rates to ic_D25 (Request 2)
    tm_map = {
        "ss_D10_Dt25_p50": 30000.0,
        "ic_D25_single_drop": 15000.0,
        "ic_D25_single_drop_c2": 15000.0,
        "ic_D25_slab": 15000.0,
        "ic_D25_slab_c2": 15000.0,
        "ic_D25_lattice_small": 15000.0,
        "ic_D25_lattice_large": 15000.0,
        "ic_D25_counter_bands": 15000.0,
        "ic_D25_counter_bands_c2": 15000.0,
        "ic_D25_bimodal": 15000.0,
        "ic_D25_lattice_aligned": 15000.0,
        "ic_D25_lattice_aligned_c2": 20000.0,
        "ic_D25_lat6_kick10": 15000.0,
        "ic_D25_lat5_aligned": 15000.0,
        "ic_D25_lat7_aligned": 15000.0,
        "ic_D25_lat8_aligned": 15000.0,
    }
    rm_spin = sr["ic_D25"]["ss_D10_Dt25_p50"]["n_merges_bin"] / 30000.0
    rs_spin = sr["ic_D25"]["ss_D10_Dt25_p50"]["n_splits"] / 30000.0
    for k, m in sr["ic_D25"].items():
        tm = tm_map[k]
        rm = m["n_merges_bin"] / tm
        rs = m["n_splits"] / tm
        m["T_meas"] = tm
        m["R_merge_bin"] = rm
        m["R_split"] = rs
        m["merger_rate_ratio_vs_spinodal"] = rm_spin / rm if rm > 0 else None
        m["split_rate_ratio_vs_spinodal"] = rs_spin / rs if rs > 0 else None

    # 2. Analyze all long multi-seed trajectories
    couplings = [
        ("Dt18", -0.18, (75000.0, 135000.0)),
        ("Dt20", -0.20, (75000.0, 135000.0)),
        ("Dt22", -0.22, (60000.0, 135000.0)),
        ("Dt25", -0.25, (75000.0, 135000.0)),
    ]
    long_summary = {}
    plot_fits = {}
    t_edges = np.arange(15000.0, 135001.0, 15000.0)

    print("=== LONG MULTI-SEED ANALYSIS ===", flush=True)
    for tag, Dt, main_win in couplings:
        paths = sorted(glob.glob(os.path.join(run_dir, f"long_{tag}_s*.npz")))
        if not paths:
            continue
        p135 = [p for p in paths if json.load(open(p.replace(".npz", ".json")))["T_end"] >= 134000.0]
        p105 = [p for p in paths if json.load(open(p.replace(".npz", ".json")))["T_end"] >= 104000.0]

        entry = {"D_tilde": Dt, "main_late_window": list(main_win), "seeds_135k": [], "seeds_all": [], "blocks": {}}
        for p in paths:
            meta = json.load(open(p.replace(".npz", ".json")))
            sd = meta["seed"]
            entry["seeds_all"].append(sd)
            if meta["T_end"] >= 134000.0:
                entry["seeds_135k"].append(sd)
            entry["blocks"][f"s{sd}"] = block_series(p, t_edges)

        # Fast stats for [15k, 45k], [60k, 105k], [90k, 135k]
        entry["window_15k_45k_stats"] = window_stats_only(extract_window_arrays(paths, 15000.0, 45000.0))
        entry["window_60k_105k_stats"] = window_stats_only(extract_window_arrays(p105, 60000.0, 105000.0))
        entry["window_90k_135k_stats"] = window_stats_only(extract_window_arrays(p135, 90000.0, 135000.0))

        # Full PBE fits on main late window (pooled 135k seeds + per-seed)
        d_late = extract_window_arrays(p135, main_win[0], main_win[1])
        f_late = fit_pbe_on_window(d_late)
        entry["late_pooled"] = strip_weights(f_late)
        entry["late_per_seed"] = {}
        per_seed_full = {}
        for p in p135:
            sd = json.load(open(p.replace(".npz", ".json")))["seed"]
            ds = extract_window_arrays([p], main_win[0], main_win[1])
            fs = fit_pbe_on_window(ds)
            entry["late_per_seed"][f"s{sd}"] = strip_weights(fs)
            per_seed_full[f"s{sd}"] = (ds, fs)

        # Extra 3-seed PBE fits for Dt22 (chaotic branch s1+s2 on [60k,105k]) and Dt25 (3-seed s0+s1+s2 on [60k,105k])
        if tag == "Dt22":
            chaotic_p, crystal_p = [], []
            for p in p105:
                r0 = extract_window_arrays([p], 60000.0, 105000.0)["per_run"][0]
                (crystal_p if r0["gamma_alpha"] > 12.0 else chaotic_p).append(p)
            entry["crystal_seeds"] = [json.load(open(p.replace(".npz", ".json")))["seed"] for p in crystal_p]
            entry["chaotic_seeds"] = [json.load(open(p.replace(".npz", ".json")))["seed"] for p in chaotic_p]
            if chaotic_p:
                dc = extract_window_arrays(chaotic_p, 60000.0, 105000.0)
                fc = fit_pbe_on_window(dc)
                entry["chaotic_branch_60k_105k"] = strip_weights(fc)
        if tag == "Dt25" and len(p105) >= 3:
            d3 = extract_window_arrays(p105, 60000.0, 105000.0)
            entry["three_seed_60k_105k"] = strip_weights(fit_pbe_on_window(d3))

        long_summary[tag] = entry
        plot_fits[tag] = {"d_late": d_late, "f_late": f_late, "per_seed": per_seed_full, "paths": paths}

        print(f"\n--- {tag} (Dt={Dt}, late window {main_win}) ---", flush=True)
        w15 = entry["window_15k_45k_stats"]
        print(f"  [15k,45k] all seeds ({len(paths)}): inter-seed KS={[round(x,3) for x in w15['inter_seed_ks']]}, W1={[round(x,2) for x in w15['inter_seed_w1']]}", flush=True)
        for pr in w15["per_run_summary"]:
            print(f"    s{pr['seed']}: N={pr['N_mean']:.2f} <d>={pr['d_mean']:.2f}±{pr['d_std']:.2f} a={pr['gamma_alpha']:.2f} KSh={pr['ks_half']:.3f} W1h={pr['w1_half']:.2f}", flush=True)
        print(f"  LATE {main_win} (135k seeds):", flush=True)
        for sk, sv in entry["late_per_seed"].items():
            pr = sv["per_run_summary"][0]
            ck = sv["models"]["constK_powB_disG"]
            si = sv["models"]["ballSI_powB_disG"]
            ray = sv["models"]["analytic_Rayleigh"]
            print(f"    {sk}: N={pr['N_mean']:.2f} <d>={pr['d_mean']:.2f}±{pr['d_std']:.2f} a={pr['gamma_alpha']:.2f} "
                  f"P={pr['P_pol']:.3f} KSh={pr['ks_half']:.3f} W1h={pr['w1_half']:.2f} | "
                  f"eta_si={sv['eta_si']:.3f} B_p={sv['B_pow'][1]:.2f} beta_a={sv['beta_a']:.2f} | "
                  f"Ray({ray['W1']:.2f}/{ray['KS']:.3f}) ConstK({ck['W1']:.2f}/{ck['KS']:.3f}) SI({si['W1']:.2f}/{si['KS']:.3f})", flush=True)
        lp = entry["late_pooled"]
        print(f"    POOLED: inter-seed KS={[round(x,3) for x in lp['inter_seed_ks']]}, W1={[round(x,2) for x in lp['inter_seed_w1']]} | "
              f"N={lp['N_mean']:.2f} <d>={lp['d_mean']:.2f}±{lp['d_std']:.2f} a={lp['gamma_alpha']:.2f} P={lp['P_pol']:.3f} eta_si={lp['eta_si']:.3f} | "
              f"Ray({lp['models']['analytic_Rayleigh']['W1']:.2f}/{lp['models']['analytic_Rayleigh']['KS']:.3f}) "
              f"ConstK({lp['models']['constK_powB_disG']['W1']:.2f}/{lp['models']['constK_powB_disG']['KS']:.3f}) "
              f"SI({lp['models']['ballSI_powB_disG']['W1']:.2f}/{lp['models']['ballSI_powB_disG']['KS']:.3f})", flush=True)
        if "chaotic_branch_60k_105k" in entry:
            cb = entry["chaotic_branch_60k_105k"]
            print(f"    CHAOTIC s{entry['chaotic_seeds']} [60k,105k]: inter-seed KS={[round(x,3) for x in cb['inter_seed_ks']]}, W1={[round(x,2) for x in cb['inter_seed_w1']]} | "
                  f"N={cb['N_mean']:.2f} <d>={cb['d_mean']:.2f}±{cb['d_std']:.2f} a={cb['gamma_alpha']:.2f} | "
                  f"Ray({cb['models']['analytic_Rayleigh']['W1']:.2f}/{cb['models']['analytic_Rayleigh']['KS']:.3f}) "
                  f"ConstK({cb['models']['constK_powB_disG']['W1']:.2f}/{cb['models']['constK_powB_disG']['KS']:.3f}) "
                  f"SI({cb['models']['ballSI_powB_disG']['W1']:.2f}/{cb['models']['ballSI_powB_disG']['KS']:.3f})", flush=True)
        if "three_seed_60k_105k" in entry:
            t3 = entry["three_seed_60k_105k"]
            print(f"    3-SEED [60k,105k]: inter-seed KS={[round(x,3) for x in t3['inter_seed_ks']]}, W1={[round(x,2) for x in t3['inter_seed_w1']]} | "
                  f"N={t3['N_mean']:.2f} <d>={t3['d_mean']:.2f}±{t3['d_std']:.2f} a={t3['gamma_alpha']:.2f} | "
                  f"Ray({t3['models']['analytic_Rayleigh']['W1']:.2f}/{t3['models']['analytic_Rayleigh']['KS']:.3f}) "
                  f"ConstK({t3['models']['constK_powB_disG']['W1']:.2f}/{t3['models']['constK_powB_disG']['KS']:.3f}) "
                  f"SI({t3['models']['ballSI_powB_disG']['W1']:.2f}/{t3['models']['ballSI_powB_disG']['KS']:.3f})", flush=True)
        w90 = entry["window_90k_135k_stats"]
        print(f"    [90k,135k] 135k seeds: inter-seed KS={[round(x,3) for x in w90['inter_seed_ks']]}, W1={[round(x,2) for x in w90['inter_seed_w1']]}, "
              f"KSh={[round(r['ks_half'],3) for r in w90['per_run_summary']]}", flush=True)

    sr["long_stationarity"] = long_summary
    json.dump(sr, open(sr_path, "w"), indent=2)
    print(f"\nUpdated {sr_path}", flush=True)

    # 3. Regenerate fig2_pbe_vs_pde.png
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.8), dpi=150)
    panel_cfg = [
        ("Dt18", axes[0, 0], "pooled", r"$D_{12}=-0.18$ ($\theta=-3.24$, $t\in[75,135]\mathrm{k}$, evolving)"),
        ("Dt20", axes[0, 1], "pooled", r"$D_{12}=-0.20$ ($\theta=-4.00$, $t\in[75,135]\mathrm{k}$, slow relax.)"),
        ("Dt22", axes[1, 0], "chaotic_s1", r"$D_{12}=-0.22$ ($\theta=-4.84$, $t\in[60,135]\mathrm{k}$, chaotic s1 vs crystal s0)"),
        ("Dt25", axes[1, 1], "pooled", r"$D_{12}=-0.25$ ($\theta=-6.25$, $t\in[75,135]\mathrm{k}$, 2-seed pooled)"),
    ]
    for tag, ax, mode, title in panel_cfg:
        if mode == "chaotic_s1":
            d_obj, f_obj = plot_fits[tag]["per_seed"]["s1"]
            ks_ref = f_obj["per_run_summary"][0]["ks_half"]
            ref_lbl = f"KS½={ks_ref:.3f}"
        else:
            d_obj, f_obj = plot_fits[tag]["d_late"], plot_fits[tag]["f_late"]
            kshs = [r["ks_half"] for r in f_obj["per_run_summary"]]
            kss = f_obj["inter_seed_ks"][0] if f_obj["inter_seed_ks"] else 0.0
            ref_lbl = f"KS½={min(kshs):.2f}–{max(kshs):.2f}, Δseed={kss:.2f}"
        all_d = d_obj["all_d"]
        d_g = np.array(f_obj["d_grid"])
        edges = np.empty(len(d_g) + 1)
        edges[1:-1] = 0.5 * (d_g[:-1] + d_g[1:])
        edges[0] = max(0.0, d_g[0] - 0.5 * (d_g[1] - d_g[0]))
        edges[-1] = d_g[-1] + 0.5 * (d_g[-1] - d_g[-2])
        dd = np.diff(edges)

        xmax = min(105.0, max(85.0, float(np.quantile(all_d, 0.995)) * 1.15))
        bins = np.linspace(0.0, xmax, 34)
        ax.hist(all_d, bins=bins, density=True, alpha=0.42, color="#4C72B0", edgecolor="#2b4570",
                linewidth=0.6, label=f"2D PDE (N={f_obj['N_mean']:.1f}; {ref_lbl})")
        for mn, ls, col, lbl in [
            ("analytic_Rayleigh", ":", "#666666", "Rayleigh"),
            ("constK_powB_disG", "--", "#E67E22", "Const-K+disG"),
            ("ballSI_powB_disG", "-", "#D62728", "SI-ball+disG"),
        ]:
            mv = f_obj["models"][mn]
            w = np.array(mv["w"])
            ax.plot(d_g, w / dd, ls, color=col, lw=2.0,
                    label=f"{lbl} (W1={mv['W1']:.2f}, KS={mv['KS']:.3f})")
        ga, gb = f_obj["gamma_mle"]
        xx = np.linspace(1e-3, xmax, 300)
        ax.plot(xx, gamma_dist.pdf(xx, ga, loc=0.0, scale=gb), "-.", color="black", lw=1.2,
                label=rf"$\Gamma({ga:.2f}, {gb:.2f})$")
        if tag == "Dt22":
            d_s0, f_s0 = plot_fits[tag]["per_seed"]["s0"]
            ax.hist(d_s0["all_d"], bins=bins, density=True, histtype="step", lw=1.8, color="#2CA02C",
                    label=f"s0 crystal (N={f_s0['N_mean']:.1f}, α={f_s0['gamma_alpha']:.1f}, KS½={f_s0['per_run_summary'][0]['ks_half']:.3f})")
        ax.set_xlim(0, xmax)
        ax.set_xlabel(r"Droplet size $d = \sqrt{A}$")
        ax.set_ylabel(r"$P(\sqrt{A})$")
        ax.set_title(title, fontsize=10.2)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7.3, frameon=True, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_pbe_vs_pde.png"), dpi=150)
    plt.close(fig)

    # 4. Create fig5_stationarity_multiseed.png
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.8), dpi=150)
    ax = axes[0, 0]
    cols = {"Dt18": "#1f77b4", "Dt20": "#ff7f0e", "Dt22": "#2ca02c", "Dt25": "#d62728"}
    lss = {"s0": "-", "s1": "--", "s2": ":"}
    for tag, Dt, _ in couplings:
        for sk, blks in long_summary[tag]["blocks"].items():
            ts_b = [b["t_mid"] / 1000.0 for b in blks]
            ns_b = [b["N_mean"] for b in blks]
            ax.plot(ts_b, ns_b, linestyle=lss.get(sk, "-."), color=cols[tag], marker="o", ms=3.5, lw=1.7,
                    label=f"{Dt:.2f} ({sk})")
    ax.axvspan(15, 45, color="gray", alpha=0.14, label="Original [15k, 45k]")
    ax.axvline(60, color="k", ls=":", lw=1.0)
    ax.set_xlabel(r"Time $t / 10^3$")
    ax.set_ylabel(r"Droplet count $N(t)$ (15k block mean)")
    ax.set_title("(a) Long-time coarsening, relaxation, and Dt=-0.22 bifurcation")
    ax.grid(alpha=0.25)
    ax.legend(fontsize=6.9, ncol=2, loc="upper right")

    ax = axes[0, 1]
    x = np.arange(4)
    w_bar = 0.19
    orig_ksh = [sr["pbe_analysis"][f"ss_D10_{t}_p50"]["meta"]["ks_half"] for t in ["Dt18", "Dt20", "Dt22", "Dt25"]]
    late_ksh_max = [max(r["ks_half"] for r in long_summary[t]["late_pooled"]["per_run_summary"]) for t in ["Dt18", "Dt20", "Dt22", "Dt25"]]
    late_inter = [long_summary[t]["late_pooled"]["inter_seed_ks"][0] for t in ["Dt18", "Dt20", "Dt22", "Dt25"]]
    late_pbe = []
    for t in ["Dt18", "Dt20", "Dt22", "Dt25"]:
        src = long_summary[t]["late_per_seed"]["s1"] if t == "Dt22" else long_summary[t]["late_pooled"]
        late_pbe.append(min(src["models"]["constK_powB_disG"]["KS"], src["models"]["ballSI_powB_disG"]["KS"]))
    ax.bar(x - 1.5 * w_bar, orig_ksh, w_bar, color="#8c564b", label=r"Orig. [15,45]k $\mathrm{KS}_{1/2}$ (s0)")
    ax.bar(x - 0.5 * w_bar, late_ksh_max, w_bar, color="#1f77b4", label=r"Late max $\mathrm{KS}_{1/2}$ (s0,s1)")
    ax.bar(x + 0.5 * w_bar, late_inter, w_bar, color="#ff7f0e", label=r"Late inter-seed $\mathrm{KS}$ (s0 vs s1)")
    ax.bar(x + 1.5 * w_bar, late_pbe, w_bar, color="#2ca02c", label="Late best PBE KS (chaotic)")
    ax.set_xticks(x)
    ax.set_xticklabels([r"$-0.18$", r"$-0.20$", r"$-0.22$", r"$-0.25$"])
    ax.set_xlabel(r"Nonreciprocal coupling $D_{12}$")
    ax.set_ylabel("KS distance")
    ax.set_title("(b) Target non-stationarity & seed spread vs PBE error")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.3, loc="upper left")

    ax = axes[1, 0]
    phi_s0 = np.load(os.path.join(run_dir, "long_Dt22_s0.npz"))["phi_final"]
    ax.imshow(phi_s0.T, origin="lower", cmap="inferno", vmin=-1.0, vmax=1.0)
    r0 = long_summary["Dt22"]["late_per_seed"]["s0"]["per_run_summary"][0]
    ax.set_title(f"(c) Dt=-0.22 seed 0 (t=135k): spontaneous crystal\nN={r0['N_mean']:.1f}, <d>={r0['d_mean']:.1f}±{r0['d_std']:.1f}, α={r0['gamma_alpha']:.1f}, KS½={r0['ks_half']:.3f}", fontsize=9.5)
    ax.set_xticks([]); ax.set_yticks([])

    ax = axes[1, 1]
    phi_s1 = np.load(os.path.join(run_dir, "long_Dt22_s1.npz"))["phi_final"]
    ax.imshow(phi_s1.T, origin="lower", cmap="inferno", vmin=-1.0, vmax=1.0)
    r1 = long_summary["Dt22"]["late_per_seed"]["s1"]["per_run_summary"][0]
    ax.set_title(f"(d) Dt=-0.22 seed 1 (t=135k): chaotic droplet gas\nN={r1['N_mean']:.1f}, <d>={r1['d_mean']:.1f}±{r1['d_std']:.1f}, α={r1['gamma_alpha']:.1f}, KS½={r1['ks_half']:.3f}", fontsize=9.5)
    ax.set_xticks([]); ax.set_yticks([])

    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig5_stationarity_multiseed.png"), dpi=150)
    plt.close(fig)
    print("Saved fig2_pbe_vs_pde.png and fig5_stationarity_multiseed.png", flush=True)


if __name__ == "__main__":
    rd = sys.argv[1] if len(sys.argv) > 1 else "long_runs"
    main(rd)
