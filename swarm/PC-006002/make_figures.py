#!/usr/bin/env python3
"""
make_figures.py — Extended statistical analysis (including phonon-control cage-relative chi_CR,
waiting-time growth chi(cw), power-law FSS fits, Wang-Pan-Jin gap scaling rho(h)) and
publication-quality figures for PC-006002.
"""
import glob
import math
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = sys.argv[1] if len(sys.argv) > 1 else ".tmp/PC-006002/data/prod"
OUT_DIR = sys.argv[2] if len(sys.argv) > 2 else "submission/PC-006002"
os.makedirs(OUT_DIR, exist_ok=True)


def sigma_bar_over_L(N, phi):
    return ((72.0 * phi) / (13.0 * math.pi * N)) ** (1.0 / 3.0)


def load_combined_pairs(tags):
    dfs = []
    for t in tags:
        p = os.path.join(DATA_DIR, f"{t}_pairs.csv")
        if os.path.exists(p) and os.path.getsize(p) > 100:
            d = pd.read_csv(p)
            d["src_tag"] = t
            # Offset sample id so combined datasets keep distinct disorder realizations
            d["uid"] = t + "_" + d["sample"].astype(str)
            dfs.append(d)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def boot_mean_se(vals, n_boot=300, seed=7):
    a = np.asarray(vals, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return np.nan, np.nan
    m = float(np.mean(a))
    if len(a) < 2:
        return m, 0.0
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(a), size=(n_boot, len(a)))
    return m, float(np.std(a[idx].mean(axis=1), ddof=1))


def boot_ratio_stat(df_g, fn, n_boot=300, seed=11):
    n = len(df_g)
    if n == 0:
        return np.nan, np.nan
    cols = {c: df_g[c].to_numpy() for c in df_g.columns}
    val = float(fn(cols))
    if n < 2:
        return val, 0.0
    rng = np.random.default_rng(seed)
    bs = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        bs[b] = fn({c: v[idx] for c, v in cols.items()})
    return val, float(np.std(bs, ddof=1))


def compute_detailed_table(df, cw_sel=512):
    if df.empty:
        return pd.DataFrame()
    sub = df[df["cw"] == cw_sel].copy()
    rows = []
    for zi, g in sub.groupby("z_idx"):
        N = int(g["N"].iloc[0])
        ns = len(g)
        phi = float(g["phi"].mean())
        Z_s = float(g["Z_snap"].mean())
        Z_e = float(g["Z_end"].mean())

        def mk_chi_in(vc, ic, bb=False):
            def fn(c):
                neff = np.mean(c["N"] * c["frac_bb"]) if bb else N
                den = np.mean(c[ic])
                return neff * np.mean(c[vc]) / den if den > 1e-30 else 0.0
            return fn

        def mk_chi_tot(mc, vc, ic, bb=False):
            def fn(c):
                neff = np.mean(c["N"] * c["frac_bb"]) if bb else N
                den = np.mean(c[ic])
                if den <= 1e-30:
                    return 0.0
                vin = np.mean(c[vc])
                vs2s = np.var(c[mc], ddof=1) if len(c[mc]) > 1 else 0.0
                return neff * (vin + vs2s) / den
            return fn

        cq_in, cq_in_se = boot_ratio_stat(g, mk_chi_in("q_ab_var_in", "q_ab_i_var"))
        cq_tot, cq_tot_se = boot_ratio_stat(g, mk_chi_tot("q_ab_mean", "q_ab_var_in", "q_ab_i_var"))
        cq_disj, cq_disj_se = boot_ratio_stat(g, mk_chi_in("disj_q_var_in", "q_ab_i_var"))
        ccr_in, ccr_in_se = boot_ratio_stat(g, mk_chi_in("Delta_ab_CR_var_in", "Delta_ab_CR_i_var"))
        ccr_tot, ccr_tot_se = boot_ratio_stat(g, mk_chi_tot("Delta_ab_CR_mean", "Delta_ab_CR_var_in", "Delta_ab_CR_i_var"))
        cbb_in, cbb_in_se = boot_ratio_stat(g, mk_chi_in("Delta_ab_bb_var_in", "Delta_ab_bb_i_var", True))
        cbb_tot, cbb_tot_se = boot_ratio_stat(g, mk_chi_tot("Delta_ab_bb_mean", "Delta_ab_bb_var_in", "Delta_ab_bb_i_var", True))
        cD_in, cD_in_se = boot_ratio_stat(g, mk_chi_in("Delta_ab_var_in", "Delta_ab_i_var"))

        sk1, sk1_se = boot_mean_se(g["Sk_q_1"])
        sk2, sk2_se = boot_mean_se(g["Sk_q_2"])
        sk3, _ = boot_mean_se(g["Sk_q_3"])
        sk4, _ = boot_mean_se(g["Sk_q_4"])
        sk5, _ = boot_mean_se(g["Sk_q_5"])
        sk6, _ = boot_mean_se(g["Sk_q_6"])
        skbb1, skbb1_se = boot_mean_se(g["Sk_bb_1"])
        skbb2, _ = boot_mean_se(g["Sk_bb_2"])

        dab_d, dab_d_se = boot_ratio_stat(g, lambda c: np.mean(c["Delta_ab_mean"]) / max(np.mean(c["Delta"]), 1e-30))
        dcr_d, _ = boot_ratio_stat(g, lambda c: np.mean(c["Delta_ab_CR_mean"]) / max(np.mean(c["Delta_CR"]), 1e-30))

        # Short-time cw=16 values for waiting-time growth comparison
        g16 = df[(df["cw"] == 16) & (df["z_idx"] == zi)]
        cq_16 = float(N * g16["q_ab_var_in"].mean() / max(g16["q_ab_i_var"].mean(), 1e-30)) if not g16.empty else np.nan
        ccr_16 = float(N * g16["Delta_ab_CR_var_in"].mean() / max(g16["Delta_ab_CR_i_var"].mean(), 1e-30)) if not g16.empty else np.nan
        sk1_16 = float(g16["Sk_q_1"].mean()) if not g16.empty else np.nan
        F_16 = float(g16["F_tw"].mean()) if not g16.empty else np.nan
        D_16 = float(g16["Delta"].mean()) if not g16.empty else np.nan

        rows.append({
            "N": N, "Ns": ns, "z_idx": int(zi), "phi": phi,
            "L_over_sig": 1.0 / sigma_bar_over_L(N, phi),
            "Z_snap": Z_s, "Z_end": Z_e, "Z_relax": (Z_s - Z_e) / max(Z_s, 1.0),
            "Delta_16": D_16, "Delta": float(g["Delta"].mean()), "Delta_ab": float(g["Delta_ab_mean"].mean()),
            "Dab_over_D": dab_d, "Dab_over_D_se": dab_d_se, "Dcr_over_D": dcr_d,
            "F_16": F_16, "F_tw": float(g["F_tw"].mean()), "frac_large": float(g["frac_large"].mean()),
            "chi_q_16": cq_16, "chi_q_in": cq_in, "chi_q_in_se": cq_in_se,
            "chi_q_tot": cq_tot, "chi_q_tot_se": cq_tot_se,
            "chi_q_disj": cq_disj, "chi_q_disj_se": cq_disj_se,
            "chi_CR_16": ccr_16, "chi_CR_in": ccr_in, "chi_CR_in_se": ccr_in_se,
            "chi_CR_tot": ccr_tot, "chi_CR_tot_se": ccr_tot_se,
            "chi_bb_in": cbb_in, "chi_bb_in_se": cbb_in_se,
            "chi_bb_tot": cbb_tot, "chi_bb_tot_se": cbb_tot_se,
            "chi_D_in": cD_in, "chi_D_in_se": cD_in_se,
            "Sk_q1_16": sk1_16, "Sk_q1": sk1, "Sk_q1_se": sk1_se,
            "Sk_q2": sk2, "Sk_q2_se": sk2_se, "Sk_q3": sk3, "Sk_q4": sk4, "Sk_q5": sk5, "Sk_q6": sk6,
            "Sk_bb1": skbb1, "Sk_bb1_se": skbb1_se, "Sk_bb2": skbb2,
        })
    return pd.DataFrame(rows)


def parse_gap_histograms(prefix_list):
    """Aggregate log-binned static gap distributions rho(h) across samples for Wang-Pan-Jin check."""
    dfs = []
    for p in prefix_list:
        f = os.path.join(DATA_DIR, f"{p}_gaps.csv")
        if os.path.exists(f) and os.path.getsize(f) > 50:
            lines = open(f).read().splitlines()
            # Keep only complete quoted rows (closing quote present)
            clean = [lines[0]] + [ln for ln in lines[1:] if ln.count('"') == 2]
            if len(clean) > 1:
                import io
                dfs.append(pd.read_csv(io.StringIO("\n".join(clean))))
    if not dfs:
        return {}
    df = pd.concat(dfs, ignore_index=True)
    edges = np.linspace(-6.0, 0.0, 61)
    centers = 10.0 ** (0.5 * (edges[:-1] + edges[1:]))
    widths = 10.0 ** edges[1:] - 10.0 ** edges[:-1]
    res = {}
    for zi, g in df.groupby("z_idx"):
        counts = np.zeros(60)
        for hstr in g["hist"]:
            vals = np.array([float(x) for x in str(hstr).split(";")])
            if len(vals) == 60:
                counts += vals
        tot = counts.sum()
        rho = counts / (tot * widths) if tot > 0 else np.zeros(60)
        res[int(zi)] = {
            "Z": float(g["Z_snap"].mean()),
            "phi": float(g["phi"].mean()),
            "frac_large": float(g["frac_large"].mean()),
            "h": centers,
            "rho": rho,
            "counts": counts,
        }
    return res


def main():
    # 1. Combine LS datasets by system size (combining main + UM runs at identical N, gamma=0.10, phi_eq=0.30, cw=512!)
    ls_sets = {
        128: ["LS_N128"],
        256: ["LS_N256", "UM_LS_N256"],
        512: ["LS_N512", "UM_LS_N512"],
        1024: ["LS_N1024"],
        2048: ["LS_N2048"],
    }
    ls_tabs = {}
    print("=== COMBINED LS FINITE-SIZE SCALING (gamma=0.10, phi_eq=0.30, cw=512) ===")
    for N, tags in ls_sets.items():
        d = load_combined_pairs(tags)
        if not d.empty:
            t = compute_detailed_table(d, 512)
            ls_tabs[N] = t
            t.to_csv(os.path.join(OUT_DIR, f"table_LS_N{N}.csv"), index=False)
            print(f"\n[LS N={N}, Ns={int(t.Ns.iloc[0])}, L/sig={t.L_over_sig.iloc[2]:.2f}]")
            for _, r in t.iterrows():
                print(
                    f"  z={int(r.z_idx)} Z={r.Z_snap:6.1f}->{r.Z_end:6.1f} "
                    f"chi_q(16->512)={r.chi_q_16:4.1f}->{r.chi_q_in:5.1f}+/-{r.chi_q_in_se:4.1f} (tot={r.chi_q_tot:5.1f}) "
                    f"chi_CR(16->512)={r.chi_CR_16:4.1f}->{r.chi_CR_in:5.1f}+/-{r.chi_CR_in_se:4.1f} (tot={r.chi_CR_tot:5.1f}) "
                    f"Sk_q1(16->512)={r.Sk_q1_16:.2f}->{r.Sk_q1:.2f}+/-{r.Sk_q1_se:.2f} Sk_bb1={r.Sk_bb1:.2f} F={r.F_tw:.2f}"
                )

    # 2. MC and CM cross-protocol tables
    mc_tabs, cm_tabs = {}, {}
    print("\n=== MC & CM CROSS-PROTOCOL TABLES (phi_eq=0.30, cw=512) ===")
    for scheme, mapping, store in [
        ("MC", {128: ["MC_N128"], 256: ["MC_N256", "UM_MC_N256"], 512: ["MC_N512"], 1024: ["MC_N1024"]}, mc_tabs),
        ("CM", {128: ["CM_N128"], 256: ["CM_N256", "UM_CM_N256"], 512: ["CM_N512"]}, cm_tabs),
    ]:
        for N, tags in mapping.items():
            d = load_combined_pairs(tags)
            if not d.empty:
                t = compute_detailed_table(d, 512)
                store[N] = t
                t.to_csv(os.path.join(OUT_DIR, f"table_{scheme}_N{N}.csv"), index=False)
                print(f"\n[{scheme} N={N}, Ns={int(t.Ns.iloc[0])}]")
                for _, r in t.iterrows():
                    print(
                        f"  z={int(r.z_idx)} phi={r.phi:.5f} Z={r.Z_snap:6.1f}->{r.Z_end:6.1f} "
                        f"chi_q(16->512)={r.chi_q_16:4.1f}->{r.chi_q_in:5.1f}+/-{r.chi_q_in_se:4.1f} (tot={r.chi_q_tot:5.1f}) "
                        f"chi_CR={r.chi_CR_in:5.1f}+/-{r.chi_CR_in_se:4.1f} "
                        f"Sk_q1={r.Sk_q1:.2f}+/-{r.Sk_q1_se:.2f} Sk_bb1={r.Sk_bb1:.2f} F={r.F_tw:.2f}"
                    )

    # 3. Finite-size scaling power-law fits for LS at Gardner regime z_idx=2 (Z~300) and z_idx=3 (Z~750)
    print("\n=== FINITE-SIZE SCALING FITS (LS, N=128..1024 relied, N=2048 check) ===")
    for zi in [1, 2, 3, 4]:
        Ns_avail = [N for N in sorted(ls_tabs) if zi in ls_tabs[N]["z_idx"].values]
        if len(Ns_avail) >= 3:
            pts = {N: ls_tabs[N][ls_tabs[N]["z_idx"] == zi].iloc[0] for N in Ns_avail}
            Ns_fit = [N for N in Ns_avail if N <= 1024]
            if len(Ns_fit) >= 3:
                logN = np.log(Ns_fit)
                logL = np.log([pts[N]["L_over_sig"] for N in Ns_fit])
                for col, label in [("chi_q_in", "chi_q_in"), ("chi_CR_in", "chi_CR_in"), ("Sk_q1", "Sk_q1-1")]:
                    ys = np.array([pts[N][col] - (1.0 if col == "Sk_q1" else 0.0) for N in Ns_fit])
                    if np.all(ys > 0):
                        slope_N, int_N = np.polyfit(logN, np.log(ys), 1)
                        slope_L, int_L = np.polyfit(logL, np.log(ys), 1)
                        pred_2048 = math.exp(int_N + slope_N * math.log(2048)) + (1.0 if col == "Sk_q1" else 0.0)
                        obs_2048 = pts[2048][col] if 2048 in pts else np.nan
                        print(f"  z={zi} {label:10s}: ~ N^{slope_N:.3f} (L^{slope_L:.3f}) | N<=1024 vals={[round(pts[N][col],2) for N in Ns_fit]} | pred(2048)={pred_2048:.2f} obs(2048)={obs_2048:.2f}")

    # 4. Waiting-time evolution chi(cw) for LS_N256 & CONV_LS_cw2048
    print("\n=== WAITING-TIME GROWTH chi_q(cw) & chi_CR(cw) ===")
    for tag in ["LS_N256", "LS_N512", "CONV_LS_cw2048", "MC_N256", "CM_N256"]:
        p = os.path.join(DATA_DIR, f"{tag}_pairs.csv")
        if os.path.exists(p) and os.path.getsize(p) > 100:
            d = pd.read_csv(p)
            print(f"\n[{tag}]")
            for zi in [1, 2, 3, 4]:
                g = d[d["z_idx"] == zi]
                if g.empty:
                    continue
                parts = []
                for cw, gc in g.groupby("cw"):
                    N = int(gc["N"].iloc[0])
                    cq = N * gc["q_ab_var_in"].mean() / max(gc["q_ab_i_var"].mean(), 1e-30)
                    ccr = N * gc["Delta_ab_CR_var_in"].mean() / max(gc["Delta_ab_CR_i_var"].mean(), 1e-30)
                    sk1 = gc["Sk_q_1"].mean()
                    parts.append(f"cw={int(cw)}:cq={cq:.1f},ccr={ccr:.1f},Sk1={sk1:.2f}")
                print(f"  z={zi} (Z~{g.Z_snap.mean():.0f}): " + " | ".join(parts))

    # 5. Convergence controls (rate gamma at N=128 vs N=256 baseline)
    print("\n=== CONVERGENCE & CONTROL RUNS (rate gamma at N=128, cw=512) ===")
    for tag in ["CONV_LS_g003", "LS_N128", "CONV_LS_g030"]:
        p = os.path.join(DATA_DIR, f"{tag}_pairs.csv")
        if os.path.exists(p) and os.path.getsize(p) > 100:
            d = pd.read_csv(p)
            t = compute_detailed_table(d, 512)
            if t.empty:
                continue
            print(f"[{tag}] Ns={int(t.Ns.iloc[0])}")
            for _, r in t[t["z_idx"].isin([1, 2, 3, 4])].iterrows():
                print(f"  z={int(r.z_idx)} phi={r.phi:.5f} Z={r.Z_snap:6.1f}->{r.Z_end:6.1f} chi_q={r.chi_q_in:5.1f}+/-{r.chi_q_in_se:4.1f} chi_CR={r.chi_CR_in:5.1f} Sk1={r.Sk_q1:.2f}+/-{r.Sk_q1_se:.2f}")

    # 6. Static gap distribution power-law checks (Wang-Pan-Jin 2410.23797)
    print("\n=== STATIC GAP DISTRIBUTION SCALINGS (Wang-Pan-Jin check) ===")
    gaps_LS = parse_gap_histograms(["LS_N512", "LS_N1024", "LS_N256"])
    for zi, info in sorted(gaps_LS.items()):
        h, rho, Z = info["h"], info["rho"], info["Z"]
        # Fit quasi-contact power law rho(h) ~ h^{-alpha} for h in [max(3/Z, 5e-3), 0.1]
        m_qc = (h > max(4.0 / Z, 3e-3)) & (h < 0.08) & (rho > 0)
        alpha_fit = -np.polyfit(np.log(h[m_qc]), np.log(rho[m_qc]), 1)[0] if np.sum(m_qc) >= 4 else np.nan
        # Fit contact power law rho(h) ~ h^{-(2+theta)} for h*Z in [0.8, 6.0]
        m_c = (h * Z > 0.7) & (h * Z < 5.0) & (h < 0.05) & (rho > 0)
        slope_c = -np.polyfit(np.log(h[m_c]), np.log(rho[m_c]), 1)[0] if np.sum(m_c) >= 4 else np.nan
        print(f"  LS z={zi} Z={Z:6.1f} phi={info['phi']:.5f} F>0.1={info['frac_large']:.4f} alpha_qc={alpha_fit:.3f} (MFT=0.413) 2+theta_c={slope_c:.3f} (MFT=2.423)")

    # =========================================================================
    # GENERATE 4 PUBLICATION-QUALITY FIGURES
    # =========================================================================
    plt.rcParams.update({"font.size": 10, "axes.labelsize": 10, "axes.titlesize": 11, "legend.fontsize": 8.5})

    # --- FIG 1: FSS Collective Instability ---
    if ls_tabs:
        fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
        colors = {128: "#1f77b4", 256: "#ff7f0e", 512: "#2ca02c", 1024: "#d62728", 2048: "#9467bd"}
        for N, t in sorted(ls_tabs.items()):
            ns_min, ns_max = int(t["Ns"].min()), int(t["Ns"].max())
            ns_lbl = f"{ns_min}" if ns_min == ns_max else f"{ns_min}–{ns_max}"
            axes[0].errorbar(t["Z_snap"], t["chi_q_in"], yerr=t["chi_q_in_se"], marker="o", lw=1.6,
                             color=colors[N], label=f"$N={N}$ ($N_s={ns_lbl}$)")
            axes[1].errorbar(t["Z_snap"], t["chi_CR_in"], yerr=t["chi_CR_in_se"], marker="s", lw=1.6,
                             color=colors[N], label=f"$N={N}$ (CR)")
            # Plot S_AB(k) at z_idx=3 (Z~750, solid) AND z_idx=0 (Z~41 NVE control, dashed!) vs k*sigma_bar
            r3 = t[t["z_idx"] == 3]
            if not r3.empty:
                r = r3.iloc[0]
                sb = sigma_bar_over_L(N, r["phi"])
                ks = 2.0 * math.pi * np.sqrt(np.array([1, 2, 3, 4, 5, 6])) * sb
                sks = [r["Sk_q1"], r["Sk_q2"], r["Sk_q3"], r["Sk_q4"], r["Sk_q5"], r["Sk_q6"]]
                axes[2].plot(ks, sks, "o-", lw=1.6, color=colors[N], label=f"$N={N}$ ($Z\\approx 750$)")
            r0 = t[t["z_idx"] == 0]
            if not r0.empty and N in (128, 512, 2048):
                r = r0.iloc[0]
                sb = sigma_bar_over_L(N, r["phi"])
                ks = 2.0 * math.pi * np.sqrt(np.array([1, 2, 3, 4, 5, 6])) * sb
                sks = [r["Sk_q1"], r["Sk_q2"], r["Sk_q3"], r["Sk_q4"], r["Sk_q5"], r["Sk_q6"]]
                axes[2].plot(ks, sks, "--", lw=1.1, alpha=0.65, color=colors[N], label=f"$N={N}$ ($Z\\approx 41$, NVE)")
        axes[0].set_xscale("log"); axes[0].set_yscale("log")
        axes[0].set_xlabel("Reduced pressure $Z$"); axes[0].set_ylabel(r"Within-sample overlap $\chi_{AB}^{(q),\mathrm{in}}$")
        axes[0].set_title(r"(a) Overlap susceptibility vs $Z, N$ (LS, $\phi_{\rm eq}=0.30$)")
        axes[0].legend(frameon=False); axes[0].grid(True, alpha=0.25)

        axes[1].set_xscale("log"); axes[1].set_yscale("log")
        axes[1].set_xlabel("Reduced pressure $Z$"); axes[1].set_ylabel(r"Cage-relative $\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$")
        axes[1].set_title("(b) Phonon-subtracted cage-relative $\chi_{AB}$")
        axes[1].legend(frameon=False); axes[1].grid(True, alpha=0.25)

        axes[2].set_xscale("log"); axes[2].set_yscale("log")
        axes[2].axhline(1.0, ls=":", color="k", alpha=0.5, label="Uncorrelated ($S=1$)")
        axes[2].set_xlabel(r"Wavevector $k\bar{\sigma}$"); axes[2].set_ylabel(r"Lab-frame $S_{AB}^{(q)}(k)$")
        axes[2].set_title(r"(c) Lab-frame $S_{AB}(k)$: $Z\approx 750$ vs $Z\approx 41$ NVE")
        axes[2].legend(frameon=False, fontsize=7.0, ncol=2); axes[2].grid(True, alpha=0.25)

        fig.tight_layout()
        fig.savefig(os.path.join(OUT_DIR, "fig1_fss_collective.png"), dpi=160)
        plt.close(fig)

    # --- FIG 2: Cross-Protocol Comparison & Decompression Reversibility ---
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    for lbl, tab_dict, col, mk in [("LS (ballistic EDMD)", ls_tabs, "#1f77b4", "o"),
                                   ("MC (stochastic local)", mc_tabs, "#2ca02c", "s"),
                                   ("CM (athermal FIRE)", cm_tabs, "#d62728", "^")]:
        N_use = 256 if 256 in tab_dict else (128 if 128 in tab_dict else None)
        if N_use is not None:
            t = tab_dict[N_use]
            axes[0].errorbar(t["Z_snap"], t["chi_q_in"], yerr=t["chi_q_in_se"], marker=mk, lw=1.6,
                             color=col, label=f"{lbl}, $N={N_use}$")
            axes[1].errorbar(t["Z_snap"], t["chi_CR_in"], yerr=t["chi_CR_in_se"], marker=mk, lw=1.6,
                             color=col, label=f"{lbl}, $N={N_use}$")
    axes[0].set_xscale("log"); axes[0].set_yscale("log")
    axes[0].set_xlabel("Reduced pressure $Z$"); axes[0].set_ylabel(r"$\chi_{AB}^{(q),\mathrm{in}}$")
    axes[0].set_title("(a) Cross-protocol overlap susceptibility"); axes[0].legend(frameon=False); axes[0].grid(True, alpha=0.25)
    axes[1].set_xscale("log"); axes[1].set_yscale("log")
    axes[1].set_xlabel("Reduced pressure $Z$"); axes[1].set_ylabel(r"$\chi_{AB}^{(\mathrm{CR}),\mathrm{in}}$")
    axes[1].set_title("(b) Phonon-subtracted cage-relative $\\chi_{AB}$"); axes[1].legend(frameon=False); axes[1].grid(True, alpha=0.25)

    # Panel (c): Decompression memory
    sdec_path = os.path.join(OUT_DIR, "summary_decomp.csv")
    if os.path.exists(sdec_path):
        dec = pd.read_csv(sdec_path)
        for tag, col, mk, lbl in [("LS_N256", "#1f77b4", "o", "LS $N=256$"),
                                  ("LS_N512", "#17becf", "d", "LS $N=512$"),
                                  ("MC_N256", "#2ca02c", "s", "MC $N=256$"),
                                  ("CM_N256", "#d62728", "^", "CM $N=256$")]:
            g = dec[dec["tag"] == tag]
            if not g.empty:
                axes[2].errorbar(g["Z_snap"], g["Dab_dec_over_ref"], yerr=g["Dab_dec_over_ref_se"],
                                 marker=mk, lw=1.5, color=col, label=lbl)
    axes[2].axhline(1.0, ls="--", color="k", alpha=0.6, label="100% reversible")
    axes[2].set_xscale("log")
    axes[2].set_xlabel("Compressed pressure $Z$"); axes[2].set_ylabel(r"$\langle\Delta_{ab}^{\rm dec}\rangle / \langle\Delta_{ab}^{\rm ref}\rangle$")
    axes[2].set_title("(c) Decompression reversibility memory"); axes[2].legend(frameon=False); axes[2].grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_cross_protocol.png"), dpi=160)
    plt.close(fig)

    # --- FIG 3: Ultrametricity (Honest Star-Null vs Shuffled-Null) & In-Flight Branching ---
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    star_dir = os.path.join(os.path.dirname(DATA_DIR.rstrip("/")), "star")
    plotted_star = False
    for fname, col, mk, lbl in [("UMSTAR_LS_N128_um.csv", "#1f77b4", "o", "LS $N=128$"),
                                ("UMSTAR_MC_N128_um.csv", "#2ca02c", "s", "MC $N=128$")]:
        fp = os.path.join(star_dir, fname)
        if not os.path.exists(fp):
            fp = os.path.join(OUT_DIR, fname)
        if os.path.exists(fp) and os.path.getsize(fp) > 50:
            ds = pd.read_csv(fp)
            if not ds.empty and "K_norm_star" in ds.columns:
                g = ds.groupby("z_idx").mean(numeric_only=True)
                axes[0].plot(g["Z_snap"], g["K_norm_null"] - g["K_norm"], ls="--", marker=mk, ms=4, alpha=0.55,
                             color=col, label=f"{lbl} vs shuf null")
                axes[0].plot(g["Z_snap"], g["K_norm_star"] - g["K_norm"], ls="-", marker=mk, lw=1.8,
                             color=col, label=f"{lbl} vs star null")
                plotted_star = True
    if not plotted_star:
        sum_um_path = os.path.join(OUT_DIR, "summary_um.csv")
        if os.path.exists(sum_um_path):
            um = pd.read_csv(sum_um_path)
            for tag, col, mk, lbl in [("UM_LS_N256", "#1f77b4", "o", "LS $N=256$"),
                                      ("UM_MC_N256", "#2ca02c", "s", "MC $N=256$"),
                                      ("UM_CM_N128", "#d62728", "^", "CM $N=128$")]:
                g = um[um["tag"] == tag]
                if not g.empty:
                    axes[0].errorbar(g["Z_snap"], g["dK_um_gain"], yerr=g["dK_um_gain_se"],
                                     marker=mk, lw=1.6, color=col, label=lbl)
    axes[0].axhline(0.0, ls=":", color="k", alpha=0.6)
    axes[0].set_xscale("log")
    axes[0].set_xlabel("Reduced pressure $Z$"); axes[0].set_ylabel(r"Excess $K_{\rm norm}^{\rm null} - K_{\rm norm}$")
    axes[0].set_title(r"(a) Star-null vs shuffled-null ($N_c=24$)")
    axes[0].legend(frameon=False, fontsize=7.5); axes[0].grid(True, alpha=0.25)

    sum_if_path = os.path.join(OUT_DIR, "summary_inflight.csv")
    if os.path.exists(sum_if_path):
        inf = pd.read_csv(sum_if_path)
        for tag, col, mk, lbl in [("IF_LS_N128", "#aec7e8", "o", "LS $N=128$"),
                                  ("IF_LS_N256", "#1f77b4", "o", "LS $N=256$"),
                                  ("IF_LS_N512", "#08306b", "d", "LS $N=512$"),
                                  ("IF_MC_N256", "#2ca02c", "s", "MC $N=256$"),
                                  ("IF_CM_N256", "#d62728", "^", "CM $N=256$")]:
            g = inf[inf["tag"] == tag]
            if not g.empty:
                axes[1].errorbar(g["Z_split"], g["D_contact"], yerr=g["D_contact_se"],
                                 marker=mk, lw=1.5, color=col, label=lbl)
                axes[2].errorbar(g["Z_split"], g["Sk_jam_1"], yerr=g["Sk_jam_1_se"],
                                 marker=mk, lw=1.5, color=col, label=lbl)
    axes[1].set_xscale("log"); axes[1].set_xlabel(r"Branching pressure $Z_{\rm split}$")
    axes[1].set_ylabel(r"Contact distance $1 - |c_a\cap c_b|/|c_a\cup c_b|$")
    axes[1].set_title("(b) In-flight contact-network sensitivity"); axes[1].legend(frameon=False); axes[1].grid(True, alpha=0.25)
    axes[2].set_xscale("log"); axes[2].axhline(1.0, ls="--", color="k", alpha=0.5)
    axes[2].set_xlabel(r"Branching pressure $Z_{\rm split}$"); axes[2].set_ylabel(r"Jammed-state $S_{AB}^{\rm jam}(k_{\min})$")
    axes[2].set_title("(c) Collective jammed-state divergence"); axes[2].legend(frameon=False); axes[2].grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_ultrametric_inflight.png"), dpi=160)
    plt.close(fig)

    # --- FIG 4: Static Gap Scalings & Convergence ---
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    if gaps_LS:
        cmap = plt.cm.viridis(np.linspace(0.1, 0.9, len(gaps_LS)))
        for idx, (zi, info) in enumerate(sorted(gaps_LS.items())):
            m = info["rho"] > 0
            axes[0].loglog(info["h"][m], info["rho"][m], lw=1.5, color=cmap[idx],
                           label=f"$Z\\approx{info['Z']:.0f}$ ($F_{{>0.1}}={info['frac_large']:.2f}$)")
        href = np.logspace(-3, -1, 50)
        axes[0].loglog(href, 1.5 * href ** (-0.413), "k--", lw=1.2, label=r"MFT $h^{-\alpha}$ ($\alpha=0.413$)")
        axes[0].set_xlabel(r"Scaled interparticle gap $h$"); axes[0].set_ylabel(r"Gap distribution $\rho(h)$")
        axes[0].set_title("(a) Emergence of jamming gap scaling (LS)")
        axes[0].legend(frameon=False, fontsize=7.5); axes[0].grid(True, alpha=0.25)

    # Panel (b): Waiting-time growth chi_q(cw) at N=256
    for tag, ls_st, lbl in [("LS_N256", "-", "LS $N=256$"), ("CONV_LS_cw2048", "--", "LS $N=256$ ($c_w=2048$)")]:
        p = os.path.join(DATA_DIR, f"{tag}_pairs.csv")
        if os.path.exists(p) and os.path.getsize(p) > 100:
            d = pd.read_csv(p)
            for zi, col in [(1, "#1f77b4"), (2, "#2ca02c"), (3, "#d62728"), (4, "#9467bd")]:
                g = d[d["z_idx"] == zi]
                if g.empty:
                    continue
                cws, cqs = [], []
                for cw, gc in g.groupby("cw"):
                    cws.append(cw)
                    cqs.append(256 * gc["q_ab_var_in"].mean() / max(gc["q_ab_i_var"].mean(), 1e-30))
                axes[1].plot(cws, cqs, ls=ls_st, marker="o", ms=4, color=col,
                             label=f"{lbl}, $Z\\approx{g.Z_snap.mean():.0f}$" if ls_st == "-" else None)
    axes[1].set_xscale("log"); axes[1].set_yscale("log")
    axes[1].set_xlabel(r"Waiting time $c_w$ (collisions/particle)"); axes[1].set_ylabel(r"$\chi_{AB}^{(q),\mathrm{in}}(c_w)$")
    axes[1].set_title(r"(b) Aging growth of $\chi_{AB}(c_w)$ (rules out static phonons)")
    axes[1].legend(frameon=False, fontsize=7.5); axes[1].grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_gaps_convergence.png"), dpi=160)
    plt.close(fig)
    print("\nSaved 4 figures and detailed CSV tables to", OUT_DIR)


if __name__ == "__main__":
    main()
