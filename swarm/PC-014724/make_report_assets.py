#!/usr/bin/env python3
"""
Builds compact summary CSVs/JSONs and publication-grade figures inside
submission/PC-014724/data/ and submission/PC-014724/figures/ from the
completed hall_mhd and test_electrons runs in .tmp/pc014724/.
"""
import csv, glob, json, os, sys
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(ROOT, "..", ".."))
WORK = os.path.join(REPO, ".tmp", "pc014724")
DATA = os.path.join(ROOT, "data")
FIGS = os.path.join(ROOT, "figures")
os.makedirs(DATA, exist_ok=True)
os.makedirs(FIGS, exist_ok=True)

def load_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}
    out = {}
    for k in rows[0].keys():
        try:
            out[k] = np.array([float(r[k]) for r in rows])
        except ValueError:
            out[k] = [r[k] for r in rows]
    return out

def summarize_events(path):
    d = load_csv(path)
    if not d:
        return {}
    kinds = {0: "entry", 1: "escape", 2: "mid_trap", 3: "open_ctrl"}
    cols = ["dlnmu", "kappa_ad", "epar_frac", "J_norm", "dlnB", "dtheta", "B_loc", "K_loc"]
    out = {}
    for k, nm in kinds.items():
        m = d["kind"] == k
        n = int(np.sum(m))
        row = {"n": n}
        if n > 0:
            for c in cols:
                a = d[c][m]
                row[c] = {
                    "median": float(np.median(a)),
                    "q25": float(np.percentile(a, 25)),
                    "q75": float(np.percentile(a, 75)),
                    "mean": float(np.mean(a)),
                }
        out[nm] = row
    # Effect sizes (Mann-Whitney U & rank-biserial r = 2U/(n1*n2) - 1) vs open_ctrl and vs mid_trap
    tests = {}
    for pair in [("entry", "open_ctrl"), ("escape", "open_ctrl"),
                 ("entry", "mid_trap"), ("escape", "mid_trap"),
                 ("entry", "escape")]:
        a_id = [k for k, v in kinds.items() if v == pair[0]][0]
        b_id = [k for k, v in kinds.items() if v == pair[1]][0]
        ma, mb = d["kind"] == a_id, d["kind"] == b_id
        na, nb = int(np.sum(ma)), int(np.sum(mb))
        if na < 5 or nb < 5:
            continue
        tp = {}
        for c in ["dlnmu", "kappa_ad", "epar_frac", "J_norm", "dlnB", "dtheta"]:
            xa, xb = d[c][ma], d[c][mb]
            u, p = stats.mannwhitneyu(xa, xb, alternative="two-sided")
            r_rb = 2.0 * u / (na * nb) - 1.0 # >0 means pair[0] > pair[1]
            tp[c] = {"U": float(u), "p": float(p), "rank_biserial": float(r_rb),
                     "med_ratio": float(np.median(xa) / max(1e-12, np.median(xb)))}
        tests[f"{pair[0]}_vs_{pair[1]}"] = tp
    out["tests"] = tests
    return out

def main():
    # 1. MHD summaries + spectra snapshot CSV
    mhd_sum = {}
    for p in sorted(glob.glob(os.path.join(WORK, "mhd", "*", "diag.csv"))):
        nm = os.path.basename(os.path.dirname(p))
        mp = os.path.join(os.path.dirname(p), "meta.txt")
        if not os.path.exists(mp):
            continue
        meta = {}
        for line in open(mp):
            parts = line.strip().split()
            if len(parts) == 2:
                try: meta[parts[0]] = float(parts[1])
                except ValueError: meta[parts[0]] = parts[1]
        d = load_csv(p)
        t0, t1 = meta.get("t_start", 1.5), meta.get("t_end", float(d["t"][-1]))
        msk = (d["t"] >= t0 - 1e-9) & (d["t"] <= t1 + 1e-9)
        if not np.any(msk):
            msk = np.ones_like(d["t"], dtype=bool)
        mhd_sum[nm] = {
            "dim": int(meta["dim"]), "N": int(meta["nx"]),
            "d_i": meta["d_i"], "nu": meta["nu"], "eta": meta["eta"],
            "db_init": meta["db_rms"], "seed": int(meta["seed"]),
            "n_frames": int(meta["n_frames"]), "t_start": t0, "t_end": t1,
            "dt_frame": meta["dt_frame"], "wall_s": meta.get("wall_s", 0.0),
            "brms_mean": float(np.mean(d["b_rms"][msk])),
            "urms_mean": float(np.mean(d["u_rms"][msk])),
            "Jrms_mean": float(np.mean(d["J_rms"][msk])),
            "Jrms_max": float(np.max(d["J_rms"])),
            "ell_corr_mean": float(np.mean(d["ell_corr"][msk])),
            "ell_J_mean": float(np.mean(d["ell_J"][msk])),
            "E_bal_err_max": float(np.max(np.abs(d["E_bal_err"]))),
            "divB_max": float(np.max(d["divB_max"])),
        }
        # Save compact end-of-window spectrum
        sp_p = os.path.join(os.path.dirname(p), "spectra.csv")
        if os.path.exists(sp_p):
            sp = load_csv(sp_p)
            ts = np.unique(sp["t"])
            t_pick = ts[-1]
            sm = sp["t"] == t_pick
            mhd_sum[nm]["spec_t"] = float(t_pick)
            # Fit slope in inertial [4, 12] and Hall [8, 24]
            ks, eb = sp["k"][sm], sp["E_b"][sm]
            for label, k1, k2 in [("slope_4_12", 4, 12), ("slope_8_20", 8, 20)]:
                fm = (ks >= k1) & (ks <= k2) & (eb > 1e-18)
                if np.sum(fm) >= 3:
                    sl, _ = np.polyfit(np.log10(ks[fm]), np.log10(eb[fm]), 1)
                    mhd_sum[nm][label] = float(sl)
    with open(os.path.join(DATA, "mhd_summary.json"), "w") as f:
        json.dump(mhd_sum, f, indent=2)

    # 2. All electron run summaries (+ events summary for runs with events.csv)
    elec_sum = {}
    for p in sorted(glob.glob(os.path.join(WORK, "runs", "*", "summary.json"))):
        nm = os.path.basename(os.path.dirname(p))
        s = json.load(open(p))
        ep = os.path.join(os.path.dirname(p), "events.csv")
        if os.path.exists(ep):
            s["events_summary"] = summarize_events(ep)
        # Compute net/gross and efficiency ratios
        for cname, c in s["criteria"].items():
            gross = c["W_trap_pos"] + abs(c["W_trap_neg"]) + c["W_open_pos"] + abs(c["W_open_neg"])
            c["net_to_gross"] = float(c["W_net_tot"] / gross) if gross > 0 else 0.0
            c["eta_eff"] = float(c["f_trap_net"] / c["time_frac"]) if c["time_frac"] > 1e-6 else 0.0
            c["W_trap_net_to_gross"] = float(c["W_trap_net"] / (c["W_trap_pos"] + abs(c["W_trap_neg"]))) if (c["W_trap_pos"] + abs(c["W_trap_neg"])) > 0 else 0.0
        # Attach actual brms_mean from matching MHD dir if available
        if s["dim"] == 2 and nm.startswith("d2_amp"):
            tag = nm[6:9]
            mk = f"d2_n128_db{tag}"
            if mk in mhd_sum:
                s["brms_mean"] = mhd_sum[mk]["brms_mean"]
                s["kappa_ad_eff"] = float(np.sqrt(s["ell_struct"] / max(1e-12, s["rho_e0"] * mhd_sum[mk]["brms_mean"])))
        if s["dim"] == 3 and nm.startswith("d3_amp"):
            tag = nm[6:9]
            mk = f"d3_n64_db{tag}"
            if mk in mhd_sum:
                s["brms_mean"] = mhd_sum[mk]["brms_mean"]
                s["kappa_ad_eff"] = float(np.sqrt(s["ell_struct"] / max(1e-12, s["rho_e0"] * mhd_sum[mk]["brms_mean"])))
        elec_sum[nm] = s
    with open(os.path.join(DATA, "electron_summaries.json"), "w") as f:
        json.dump(elec_sum, f, indent=2)

    # Save compact CSV table of the main 2.5D & 3D sweeps
    fields = ["run", "dim", "method", "db_init", "brms_mean", "alpha_e", "v0", "rho_e0", "ell_J",
              "rho_over_ell", "kappa_ad_eff", "dK_over_K0", "max_dmu_rel", "work_err",
              "c1_tf", "c1_f", "c1_lo", "c1_hi", "c1_eff", "c1_nep",
              "c2_tf", "c2_f", "c2_lo", "c2_hi", "c2_eff",
              "c3_tf", "c3_f", "c3_lo", "c3_hi", "c3_eff",
              "W_ideal", "W_hall", "W_res_perp", "W_par", "W_net", "net_to_gross"]
    with open(os.path.join(DATA, "sweep_table.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(fields)
        for nm, s in sorted(elec_sum.items()):
            c1, c2, c3 = s["criteria"]["C1_mirror"], s["criteria"]["C2_struct"], s["criteria"]["C3_spatial"]
            wi = c1["trap_work_E"]["ideal"] + c1["open_work_E"]["ideal"]
            wh = c1["trap_work_E"]["hall"] + c1["open_work_E"]["hall"]
            wr = c1["trap_work_E"]["res_perp"] + c1["open_work_E"]["res_perp"]
            wp = c1["trap_work_E"]["par"] + c1["open_work_E"]["par"]
            w.writerow([
                nm, s["dim"], s["method"], s["db_rms_init"], s.get("brms_mean", ""), s["alpha_e"], s["v0"],
                f"{s['rho_e0']:.6g}", f"{s['ell_struct']:.6g}", f"{s['rho_over_ell']:.6g}",
                f"{s.get('kappa_ad_eff', 0):.6g}", f"{s['mean_dK_over_K0']:.6g}",
                f"{s['mean_max_dmu_rel']:.6g}", f"{s['max_work_err']:.3e}",
                f"{c1['time_frac']:.5f}", f"{c1['f_trap_net']:.5f}", f"{c1['f_trap_ci95'][0]:.5f}", f"{c1['f_trap_ci95'][1]:.5f}", f"{c1['eta_eff']:.4f}", c1["n_episodes"],
                f"{c2['time_frac']:.5f}", f"{c2['f_trap_net']:.5f}", f"{c2['f_trap_ci95'][0]:.5f}", f"{c2['f_trap_ci95'][1]:.5f}", f"{c2['eta_eff']:.4f}",
                f"{c3['time_frac']:.5f}", f"{c3['f_trap_net']:.5f}", f"{c3['f_trap_ci95'][0]:.5f}", f"{c3['f_trap_ci95'][1]:.5f}", f"{c3['eta_eff']:.4f}",
                f"{wi:.5g}", f"{wh:.5g}", f"{wr:.5g}", f"{wp:.5g}", f"{c1['W_net_tot']:.5g}", f"{c1['net_to_gross']:.4e}"
            ])

    # 3. Figures
    # Fig 1: MHD spectra (2.5D N=64,128,256 & 3D N=32,64)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    for nm, lbl, ls in [("d2_n64_db030", "2.5D N=64", ":"),
                        ("d2_n128_db030", "2.5D N=128", "-"),
                        ("d2_n256_db030", "2.5D N=256", "--")]:
        sp_p = os.path.join(WORK, "mhd", nm, "spectra.csv")
        if os.path.exists(sp_p):
            sp = load_csv(sp_p)
            if "t" not in sp: continue
            ts = np.unique(sp["t"]); m = (sp["t"] == ts[-1]) & (sp["E_b"] > 1e-18)
            axes[0].loglog(sp["k"][m], sp["E_b"][m], ls=ls, lw=1.6, label=f"{lbl} (t={ts[-1]:.1f})")
    kr = np.array([3.0, 20.0])
    axes[0].loglog(kr, 1.5e-2*(kr/3.0)**(-5/3), "k--", lw=0.9, label=r"$k^{-5/3}$")
    axes[0].loglog(kr, 1.5e-2*(kr/3.0)**(-7/3), "k:", lw=0.9, label=r"$k^{-7/3}$")
    axes[0].set_title(r"2.5D Hall-MHD ($\delta B_0=0.30, d_i=0.06, \nu=\eta=8\times 10^{-4}$)")
    axes[0].set_xlabel("$k$"); axes[0].set_ylabel("$E_B(k)$"); axes[0].legend(fontsize=8); axes[0].grid(alpha=0.3, which="both")

    for nm, lbl, ls in [("d3_n32_db030", "3D N=32", ":"),
                        ("d3_n64_db030", "3D N=64", "-"),
                        ("d3_n128_db030", "3D N=128", "--")]:
        sp_p = os.path.join(WORK, "mhd", nm, "spectra.csv")
        if os.path.exists(sp_p):
            sp = load_csv(sp_p)
            if "t" not in sp: continue
            ts = np.unique(sp["t"]); m = (sp["t"] == ts[-1]) & (sp["E_b"] > 1e-18)
            axes[1].loglog(sp["k"][m], sp["E_b"][m], ls=ls, lw=1.6, label=f"{lbl} (t={ts[-1]:.1f})")
    kr3 = np.array([3.0, 14.0])
    axes[1].loglog(kr3, 1.5e-2*(kr3/3.0)**(-5/3), "k--", lw=0.9, label=r"$k^{-5/3}$")
    axes[1].loglog(kr3, 1.5e-2*(kr3/3.0)**(-7/3), "k:", lw=0.9, label=r"$k^{-7/3}$")
    axes[1].set_title(r"3D Hall-MHD ($\delta B_0=0.30, d_i=0.10, \nu=\eta=2\times 10^{-3}$)")
    axes[1].set_xlabel("$k$"); axes[1].set_ylabel("$E_B(k)$"); axes[1].legend(fontsize=8); axes[1].grid(alpha=0.3, which="both")
    plt.tight_layout(); plt.savefig(os.path.join(FIGS, "fig1_mhd_spectra.png"), dpi=160); plt.close()

    # Fig 2: Trapped time_frac and f_trap_net vs rho_e/ell_J for 2.5D and 3D across all 3 criteria
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.6), sharex=True)
    for row_i, (dim_tag, dname) in enumerate([("d2_amp", "2.5D"), ("d3_amp", "3D")]):
        for col_i, (ck, ct) in enumerate([("C1_mirror", "C1: Mirror bounce"),
                                          ("C2_struct", "C2: Closed island / flux rope"),
                                          ("C3_spatial", "C3: Spatial confinement")]):
            ax = axes[row_i, col_i]
            groups = {}
            for k, s in elec_sum.items():
                if not k.startswith(dim_tag) or s["method"] != "boris" or "_gca" in k:
                    continue
                at = k.rsplit("_a", 1)[0]
                groups.setdefault(at, []).append(s)
            for at, lst in sorted(groups.items()):
                lst.sort(key=lambda r: r["rho_over_ell"])
                xs = [r["rho_over_ell"] for r in lst]
                ys = [r["criteria"][ck]["time_frac"] for r in lst]
                ax.semilogx(xs, ys, "o-", ms=4, label=f"dB={lst[0]['db_rms_init']:.2f} (tf)")
            ax.set_title(f"{dname} — {ct}")
            if row_i == 1: ax.set_xlabel(r"$\rho_{e0} / \ell_J$")
            if col_i == 0: ax.set_ylabel("Trapped time fraction $f_{\\rm time}$")
            ax.grid(alpha=0.3, which="both")
            if row_i == 0 and col_i == 0 and groups: ax.legend(fontsize=7)
    plt.tight_layout(); plt.savefig(os.path.join(FIGS, "fig2_trapped_time_fraction.png"), dpi=160); plt.close()

    # Fig 3: f_trap_net vs rho_e/ell_J for 2.5D and 3D (showing C1/C2/C3 and dB0)
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 7.6), sharex=True)
    for row_i, (dim_tag, dname) in enumerate([("d2_amp", "2.5D"), ("d3_amp", "3D")]):
        for col_i, (ck, ct) in enumerate([("C1_mirror", "C1: Mirror bounce"),
                                          ("C2_struct", "C2: Closed island / flux rope"),
                                          ("C3_spatial", "C3: Spatial confinement")]):
            ax = axes[row_i, col_i]
            groups = {}
            for k, s in elec_sum.items():
                if not k.startswith(dim_tag) or s["method"] != "boris" or "_gca" in k:
                    continue
                at = k.rsplit("_a", 1)[0]
                groups.setdefault(at, []).append(s)
            for at, lst in sorted(groups.items()):
                lst.sort(key=lambda r: r["rho_over_ell"])
                xs = [r["rho_over_ell"] for r in lst]
                ys = [np.clip(r["criteria"][ck]["f_trap_net"], -1.5, 2.5) for r in lst]
                yerr = [min(1.0, r["criteria"][ck]["f_trap_se"]) for r in lst]
                ax.errorbar(xs, ys, yerr=yerr, fmt="o-", ms=4, capsize=2, label=f"dB={lst[0]['db_rms_init']:.2f}")
            ax.set_xscale("log")
            ax.axhline(0, color="k", ls="--", lw=0.7); ax.axhline(1, color="k", ls=":", lw=0.7)
            ax.set_ylim(-0.6, 1.8)
            ax.set_title(f"{dname} — {ct}")
            if row_i == 1: ax.set_xlabel(r"$\rho_{e0} / \ell_J$")
            if col_i == 0: ax.set_ylabel(r"$f_{\rm trap}^{\rm net} = W_{\rm trap}/W_{\rm net}$")
            ax.grid(alpha=0.3, which="both")
            if row_i == 0 and col_i == 0 and groups: ax.legend(fontsize=7)
    plt.tight_layout(); plt.savefig(os.path.join(FIGS, "fig3_ftrap_net_sweep.png"), dpi=160); plt.close()

    # Fig 4: Boris vs GCA breakdown (2.5D and 3D at dB0=0.30)
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.1))
    for dtag, dname, mk in [("d2_amp030", "2.5D", "o"), ("d3_amp030", "3D", "s")]:
        pairs = []
        for k, s in elec_sum.items():
            if k.startswith(dtag + "_a") and k.endswith("_gca"):
                bk = k[:-4]
                if bk in elec_sum:
                    pairs.append((elec_sum[bk], s))
        pairs.sort(key=lambda p: p[0]["rho_over_ell"])
        if not pairs: continue
        xs = [p[0]["rho_over_ell"] for p in pairs]
        axes[0].loglog(xs, [max(1e-5, abs(p[0]["mean_dK_over_K0"])) for p in pairs], mk+"-", label=f"{dname} Boris")
        axes[0].loglog(xs, [max(1e-5, abs(p[1]["mean_dK_over_K0"])) for p in pairs], mk+"--", label=f"{dname} GCA")
        axes[1].semilogx(xs, [p[0]["criteria"]["C1_mirror"]["time_frac"] for p in pairs], mk+"-", label=f"{dname} Boris")
        axes[1].semilogx(xs, [p[1]["criteria"]["C1_mirror"]["time_frac"] for p in pairs], mk+"--", label=f"{dname} GCA")
        axes[2].loglog(xs, [max(1e-5, p[0]["mean_max_dmu_rel"]) for p in pairs], mk+"-", label=f"{dname} Boris |dmu|/mu")
    axes[0].set_title(r"$|\langle \Delta K \rangle / K_0|$"); axes[0].set_xlabel(r"$\rho_{e0}/\ell_J$"); axes[0].legend(fontsize=7); axes[0].grid(alpha=0.3, which="both")
    axes[1].set_title("C1 Mirror Trapped Time Fraction"); axes[1].set_xlabel(r"$\rho_{e0}/\ell_J$"); axes[1].legend(fontsize=7); axes[1].grid(alpha=0.3, which="both")
    axes[2].set_title(r"Mean $\max |\Delta \mu_E / \mu_{E0}|$ (Boris)"); axes[2].set_xlabel(r"$\rho_{e0}/\ell_J$"); axes[2].axhline(0.1, color="r", ls=":", lw=0.8, label="10%"); axes[2].legend(fontsize=7); axes[2].grid(alpha=0.3, which="both")
    plt.tight_layout(); plt.savefig(os.path.join(FIGS, "fig4_boris_vs_gca.png"), dpi=160); plt.close()

    # Fig 5: Entry vs Escape causal diagnostics (2.5D & 3D headline dB0=0.30, a400)
    avail = [(k, elec_sum[k]["events_summary"]) for k in ["d2_amp030_a400", "d3_amp030_a400"] if k in elec_sum and "events_summary" in elec_sum[k]]
    if avail:
        fig, axes = plt.subplots(len(avail), 5, figsize=(14.0, 3.6 * len(avail)), squeeze=False)
        cols = ["dlnmu", "dtheta", "kappa_ad", "J_norm", "dlnB"]
        cats = ["entry", "escape", "mid_trap", "open_ctrl"]
        clrs = ["#d95f02", "#7570b3", "#1b9e77", "#666666"]
        for ri, (nm, es) in enumerate(avail):
            for ci, col in enumerate(cols):
                ax = axes[ri, ci]
                meds, lo, hi = [], [], []
                for c in cats:
                    if c in es and es[c].get("n", 0) > 0:
                        m = es[c][col]["median"]
                        meds.append(m); lo.append(m - es[c][col]["q25"]); hi.append(es[c][col]["q75"] - m)
                    else:
                        meds.append(0); lo.append(0); hi.append(0)
                x = np.arange(len(cats))
                ax.bar(x, meds, yerr=[lo, hi], color=clrs, capsize=3, alpha=0.88)
                ax.set_xticks(x); ax.set_xticklabels(["Entry", "Escape", "Mid-trap", "Open"], rotation=20, fontsize=8)
                ax.set_title(f"{nm}: {col}", fontsize=9)
                ax.grid(alpha=0.3, axis="y")
        plt.tight_layout(); plt.savefig(os.path.join(FIGS, "fig5_entry_escape_causes.png"), dpi=160); plt.close()

    # Fig 6: Sample trapped trajectory in 2.5D (if saved)
    tp = os.path.join(WORK, "runs", "d2_amp030_a400", "traj_sample.csv")
    if os.path.exists(tp):
        tr = load_csv(tp)
        # Pick particle with highest C1+C3 trapping time
        best_p, best_s = 0, -1
        for pid in np.unique(tr["pid"]):
            m = tr["pid"] == pid
            sc = np.sum(tr["c1"][m]) + np.sum(tr["c3"][m])
            if sc > best_s: best_s = sc; best_p = pid
        m = tr["pid"] == best_p
        fig, axes = plt.subplots(1, 3, figsize=(13.0, 3.8))
        t_ = tr["t"][m]
        axes[0].plot(t_, (tr["K"][m] - tr["K"][m][0]) / tr["K"][m][0], lw=1.0, color="k")
        c1m = tr["c1"][m] > 0.5
        axes[0].scatter(t_[c1m], ((tr["K"][m] - tr["K"][m][0]) / tr["K"][m][0])[c1m], s=5, color="#d95f02", label="C1 trapped")
        axes[0].set_xlabel("$t / \\tau_A$"); axes[0].set_ylabel("$(K - K_0)/K_0$"); axes[0].set_title(f"Particle #{int(best_p)} energy"); axes[0].legend(fontsize=8); axes[0].grid(alpha=0.3)
        axes[1].plot(t_, tr["xi"][m], lw=0.8, color="steelblue")
        axes[1].axhline(0, color="k", ls="--", lw=0.6)
        axes[1].set_xlabel("$t / \\tau_A$"); axes[1].set_ylabel(r"$\xi = v_\parallel / v$"); axes[1].set_title("Pitch-angle cosine"); axes[1].grid(alpha=0.3)
        axes[2].plot(tr["x"][m], tr["y"][m], lw=0.7, color="gray", alpha=0.8)
        axes[2].scatter(tr["x"][m][c1m], tr["y"][m][c1m], s=4, color="#d95f02", label="C1 trapped")
        axes[2].set_xlabel("$x$"); axes[2].set_ylabel("$y$"); axes[2].set_title("Unwrapped 2D orbit"); axes[2].legend(fontsize=8); axes[2].grid(alpha=0.3)
        plt.tight_layout(); plt.savefig(os.path.join(FIGS, "fig6_sample_trajectory.png"), dpi=160); plt.close()

    # Fig 7: E-field work decomposition (stacked bar for 2.5D & 3D dB0=0.30 across alpha)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.3))
    for ax, dtag, title in [(axes[0], "d2_amp030_a", "2.5D (dB0=0.30)"), (axes[1], "d3_amp030_a", "3D (dB0=0.30)")]:
        lst = [s for k, s in elec_sum.items() if k.startswith(dtag) and not k.endswith("_gca")]
        lst.sort(key=lambda r: r["rho_over_ell"])
        if not lst: continue
        xs = [f"{r['rho_over_ell']:.2f}" for r in lst]
        x = np.arange(len(xs))
        wi = np.array([r["criteria"]["C1_mirror"]["trap_work_E"]["ideal"] + r["criteria"]["C1_mirror"]["open_work_E"]["ideal"] for r in lst])
        wh = np.array([r["criteria"]["C1_mirror"]["trap_work_E"]["hall"] + r["criteria"]["C1_mirror"]["open_work_E"]["hall"] for r in lst])
        wp = np.array([r["criteria"]["C1_mirror"]["trap_work_E"]["par"] + r["criteria"]["C1_mirror"]["open_work_E"]["par"] for r in lst])
        wr = np.array([r["criteria"]["C1_mirror"]["trap_work_E"]["res_perp"] + r["criteria"]["C1_mirror"]["open_work_E"]["res_perp"] for r in lst])
        wt = wi + wh + wp + wr
        wt = np.where(np.abs(wt) > 1e-12, wt, 1.0)
        w = 0.2
        ax.bar(x - 1.5*w, wi/wt, w, label=r"$E_{\rm ideal}$")
        ax.bar(x - 0.5*w, wh/wt, w, label=r"$E_{\rm Hall}$")
        ax.bar(x + 0.5*w, wp/wt, w, label=r"$E_\parallel$")
        ax.bar(x + 1.5*w, wr/wt, w, label=r"$E_{\rm res,\perp}$")
        ax.set_xticks(x); ax.set_xticklabels(xs)
        ax.set_xlabel(r"$\rho_{e0}/\ell_J$"); ax.set_ylabel(r"Fraction of total net work $W_{\rm net}$")
        ax.set_title(title); ax.axhline(0, color="k", lw=0.7); ax.legend(fontsize=8); ax.grid(alpha=0.3, axis="y")
    plt.tight_layout(); plt.savefig(os.path.join(FIGS, "fig7_efield_channels.png"), dpi=160); plt.close()

    print(f"Wrote {len(mhd_sum)} MHD summaries, {len(elec_sum)} electron summaries, CSV table, and figures to {ROOT}/{{data,figures}}/")

if __name__ == "__main__":
    main()
