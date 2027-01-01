#!/usr/bin/env python3
"""
Analysis, statistical summary, convergence checks, and figure generation
for PC-014724: Contribution of magnetic trapping to turbulent electron energization.
Reads compact JSON/CSV outputs produced by hall_mhd and test_electrons.
"""
import json, os, sys, glob, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def load_json(path):
    with open(path) as f:
        return json.load(f)

def load_csv(path):
    with open(path) as f:
        r = csv.DictReader(f)
        rows = list(r)
    if not rows:
        return {}
    out = {}
    for k in rows[0].keys():
        try:
            out[k] = np.array([float(row[k]) for row in rows])
        except ValueError:
            out[k] = [row[k] for row in rows]
    return out

def summarize_events(path):
    d = load_csv(path)
    if not d:
        return {}
    kinds = {0: "entry", 1: "escape", 2: "mid_trap", 3: "open_ctrl"}
    res = {}
    for k_id, name in kinds.items():
        m = d["kind"] == k_id
        n = int(np.sum(m))
        if n == 0:
            res[name] = {"n": 0}
            continue
        entry = {"n": n}
        cand_cols = ["t_ev", "dlnmu", "kappa_ad", "epar_frac", "J_norm", "J_rel",
                     "J_loc", "J_loc_rel", "J_rms_ev", "dlnB", "dtheta", "B_loc", "K_loc"]
        for col in cand_cols:
            if col not in d:
                continue
            arr = d[col][m]
            entry[col] = {
                "median": float(np.median(arr)),
                "q25": float(np.percentile(arr, 25)),
                "q75": float(np.percentile(arr, 75)),
                "mean": float(np.mean(arr)),
            }
        res[name] = entry
    return res

def collect_dir(base_dir):
    out = {}
    for p in sorted(glob.glob(os.path.join(base_dir, "*", "summary.json"))):
        name = os.path.basename(os.path.dirname(p))
        s = load_json(p)
        evp = os.path.join(os.path.dirname(p), "events.csv")
        if os.path.exists(evp):
            s["events_summary"] = summarize_events(evp)
        out[name] = s
    return out

def fmt_table_md(rows, headers):
    lines = ["| " + " | ".join(headers) + " |",
             "| " + " | ".join(["---"] * len(headers)) + " |"]
    for r in rows:
        lines.append("| " + " | ".join(str(x) for x in r) + " |")
    return "\n".join(lines)

def main():
    if len(sys.argv) < 3:
        print("Usage: analyze.py <runs_root> <out_dir>")
        sys.exit(1)
    root, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    data = collect_dir(root)
    with open(os.path.join(out_dir, "all_summaries.json"), "w") as f:
        json.dump(data, f, indent=2)
    print(f"Collected {len(data)} electron runs into {out_dir}/all_summaries.json")

    # Collect MHD diagnostics summary if present
    mhd_dir = os.path.join(root, "..", "mhd")
    mhd_sum = {}
    for p in sorted(glob.glob(os.path.join(mhd_dir, "*", "diag.csv"))):
        name = os.path.basename(os.path.dirname(p))
        d = load_csv(p)
        meta_p = os.path.join(os.path.dirname(p), "meta.txt")
        meta = {}
        if os.path.exists(meta_p):
            for line in open(meta_p):
                parts = line.strip().split()
                if len(parts) == 2:
                    try: meta[parts[0]] = float(parts[1])
                    except ValueError: meta[parts[0]] = parts[1]
        t0 = meta.get("t_start", 1.5)
        t1 = meta.get("t_end", float(d["t"][-1]))
        msk = (d["t"] >= t0 - 1e-9) & (d["t"] <= t1 + 1e-9)
        if np.sum(msk) == 0:
            msk = np.ones_like(d["t"], dtype=bool)
        mhd_sum[name] = {
            "meta": meta,
            "brms_mean": float(np.mean(d["b_rms"][msk])),
            "brms_init": float(d["b_rms"][0]),
            "urms_mean": float(np.mean(d["u_rms"][msk])),
            "Jrms_mean": float(np.mean(d["J_rms"][msk])),
            "ell_corr_mean": float(np.mean(d["ell_corr"][msk])),
            "ell_J_mean": float(np.mean(d["ell_J"][msk])),
            "E_bal_err_max": float(np.max(np.abs(d["E_bal_err"]))),
            "divB_max": float(np.max(d["divB_max"])),
        }
    with open(os.path.join(out_dir, "mhd_summary.json"), "w") as f:
        json.dump(mhd_sum, f, indent=2)
    print(f"Collected {len(mhd_sum)} MHD runs into {out_dir}/mhd_summary.json")

    # Quick diagnostic plots if sweep runs exist
    # 1. Trapping fraction heatmap/curves vs rho_e/ell_J and deltaB/B0
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=False)
    for ax, dim_tag, title in [(axes[0], "d2_amp", "2.5D Hall-MHD"), (axes[1], "d3_amp", "3D Hall-MHD")]:
        groups = {}
        for k, v in data.items():
            if not k.startswith(dim_tag) or v["method"] != "boris":
                continue
            parts = k.split("_a")
            amp_tag = parts[0]
            groups.setdefault(amp_tag, []).append(v)
        for amp_tag, lst in sorted(groups.items()):
            lst.sort(key=lambda r: r["rho_over_ell"])
            xs = [r["rho_over_ell"] for r in lst]
            ys = [r["criteria"]["C1_mirror"]["f_trap_net"] for r in lst]
            yerr = [r["criteria"]["C1_mirror"]["f_trap_se"] for r in lst]
            lbl = f"dB0={lst[0]['db_rms_init']:.2f}"
            ax.errorbar(xs, ys, yerr=yerr, marker="o", capsize=2, label=lbl)
        ax.set_xscale("log")
        ax.set_xlabel(r"$\rho_{e0} / \ell_J$")
        ax.set_ylabel(r"$f_{\rm trap}^{\rm net} = W_{\rm trap} / W_{\rm net}$ (C1 mirror)")
        ax.set_title(title)
        ax.axhline(0, color="k", ls="--", lw=0.7)
        ax.axhline(1, color="k", ls=":", lw=0.7)
        ax.set_ylim(-0.5, 2.0)
        ax.grid(alpha=0.3)
        if groups: ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "fig_ftrap_sweep.png"), dpi=150)
    plt.close()

    # 2. MHD Spectra check
    spec_files = sorted(glob.glob(os.path.join(mhd_dir, "*db030*", "spectra.csv")))
    if spec_files:
        fig, ax = plt.subplots(figsize=(6.5, 4.5))
        for sf in spec_files[:6]:
            nm = os.path.basename(os.path.dirname(sf))
            sd = load_csv(sf)
            ts = np.unique(sd["t"])
            t_pick = ts[len(ts)//2]
            m = (sd["t"] == t_pick) & (sd["E_b"] > 1e-18)
            ax.loglog(sd["k"][m], sd["E_b"][m], label=f"{nm} (t={t_pick:.1f})")
        kref = np.array([3.0, 20.0])
        ax.loglog(kref, 1e-2 * (kref / 3.0)**(-5.0/3.0), "k--", lw=1, label=r"$k^{-5/3}$")
        ax.loglog(kref, 1e-2 * (kref / 3.0)**(-7.0/3.0), "k:", lw=1, label=r"$k^{-7/3}$")
        ax.set_xlabel("Wavenumber $k$")
        ax.set_ylabel(r"$E_B(k)$")
        ax.set_title("Turbulent Magnetic Energy Spectra")
        ax.legend(fontsize=7)
        ax.grid(alpha=0.3, which="both")
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, "fig_spectra.png"), dpi=150)
        plt.close()

    # 3. GCA vs Boris comparison
    gca_pairs = []
    for k, v in data.items():
        if v["method"] == "gca":
            bk = k.replace("_gca", "_boris")
            if bk in data:
                gca_pairs.append((data[bk], v))
    if gca_pairs:
        gca_pairs.sort(key=lambda pair: pair[0]["rho_over_ell"])
        fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
        xs = [p[0]["rho_over_ell"] for p in gca_pairs]
        axes[0].loglog(xs, [max(1e-6, abs(p[0]["mean_dK_over_K0"])) for p in gca_pairs], "o-", label="Full-orbit Boris")
        axes[0].loglog(xs, [max(1e-6, abs(p[1]["mean_dK_over_K0"])) for p in gca_pairs], "s--", label="GCA (RK4)")
        axes[0].set_xlabel(r"$\rho_{e0} / \ell_J$")
        axes[0].set_ylabel(r"$|\langle \Delta K \rangle / K_0|$")
        axes[0].set_title("Mean Energy Gain: Boris vs GCA")
        axes[0].legend(); axes[0].grid(alpha=0.3, which="both")
        axes[1].semilogx(xs, [p[0]["criteria"]["C1_mirror"]["time_frac"] for p in gca_pairs], "o-", label="Boris C1 tf")
        axes[1].semilogx(xs, [p[1]["criteria"]["C1_mirror"]["time_frac"] for p in gca_pairs], "s--", label="GCA C1 tf")
        axes[1].set_xlabel(r"$\rho_{e0} / \ell_J$")
        axes[1].set_ylabel("Trapped Time Fraction (C1)")
        axes[1].set_title("Trapped Time Fraction: Boris vs GCA")
        axes[1].legend(); axes[1].grid(alpha=0.3)
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, "fig_boris_vs_gca.png"), dpi=150)
        plt.close()

    # 4. Entry vs Escape causal statistics for headline run
    hl = None
    for cand in ["d2_amp030_a400", "d3_amp030_a400"]:
        if cand in data and "events_summary" in data[cand]:
            hl = (cand, data[cand]["events_summary"])
            break
    if hl:
        nm, es = hl
        j_col = "J_rel" if ("entry" in es and "J_rel" in es["entry"]) else "J_norm"
        cols = ["dlnmu", "kappa_ad", "epar_frac", j_col, "dlnB", "dtheta"]
        cats = ["entry", "escape", "mid_trap", "open_ctrl"]
        fig, axes = plt.subplots(2, 3, figsize=(11, 6.2))
        for ax, col in zip(axes.ravel(), cols):
            meds, lo, hi = [], [], []
            for c in cats:
                if c in es and es[c].get("n", 0) > 0 and col in es[c]:
                    m_ = es[c][col]["median"]
                    meds.append(m_)
                    lo.append(m_ - es[c][col]["q25"])
                    hi.append(es[c][col]["q75"] - m_)
                else:
                    meds.append(0); lo.append(0); hi.append(0)
            x = np.arange(len(cats))
            ax.bar(x, meds, yerr=[lo, hi], capsize=3, alpha=0.8)
            ax.set_xticks(x); ax.set_xticklabels(cats, rotation=20, fontsize=8)
            ax.set_title(r"$|\mathbf{J}|/J_{\rm rms}(t)$" if col == "J_rel" else col)
            if col in ["dlnmu", "kappa_ad", "epar_frac"]:
                ax.set_yscale("log")
            ax.grid(alpha=0.3, axis="y")
        fig.suptitle(f"Entry/Escape Diagnostics ({nm})")
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, "fig_events.png"), dpi=150)
        plt.close()

if __name__ == "__main__":
    main()
