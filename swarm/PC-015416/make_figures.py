"""Generate 5 publication-grade diagnostic figures for PC-015416."""
from __future__ import annotations
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from loaders import (
    load_oconnor2013, load_oconnor2015, load_nakazato2013_bh,
    load_zha2021, load_sukhbold2015, load_walk2019, load_fornax2024,
)
from analyze_degeneracy import extract_features

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
plt.rcParams.update({
    "font.size": 10, "axes.labelsize": 10.5, "axes.titlesize": 11,
    "legend.fontsize": 8.2, "figure.dpi": 150,
})


def fig1_degeneracy_planes(res, oc_feat):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7))
    ls = oc_feat["NMO"]["LS220"]
    hs = oc_feat["NMO"]["HShen"]

    oc15 = extract_features(load_oconnor2015(), "NMO", t_end=0.45)
    w40 = [extract_features(m, "NMO", t_end=0.45) for m in load_walk2019()[:3]]
    sk = load_sukhbold2015()
    sk_ls = extract_features(sk[0], "NMO", t_end=0.45)
    sk_sf = extract_features(sk[1], "NMO", t_end=0.45)
    nk = load_nakazato2013_bh()
    nk_sh = extract_features(nk[1], "NMO", t_end=0.45)
    nk_tg = extract_features(nk[2], "NMO", t_end=0.45)
    fx = [extract_features(m, "NMO", t_end=0.45) for m in load_fornax2024(["12.25", "14"])]

    # Panel (a): O'Connor & Ott 2013 Fig. 8 plane (known d = 10 kpc, NMO)
    ax = axes[0]
    ood_f8 = res["analysis_d"]["ood_classification"]["E_IBD_400+N_IBD_400"]
    n_c, n_t = ood_f8["ls220_ood_n_correct"], ood_f8["ls220_ood_n_total"]
    ax.scatter([r["N_IBD_400"]/1e3 for r in ls], [r["E_IBD_400"] for r in ls], c="#1f77b4", s=36, label="OC13 LS220 (32)", zorder=3)
    ax.scatter([r["N_IBD_400"]/1e3 for r in hs], [r["E_IBD_400"] for r in hs], c="#d62728", marker="s", s=30, alpha=0.85, label="OC13 HShen (32)", zorder=3)
    ax.scatter([oc15["N_IBD_400"]/1e3], [oc15["E_IBD_400"]], c="#1f77b4", marker="*", s=180, edgecolor="k", label="OC15 s40 LS220", zorder=5)
    ax.scatter([w["N_IBD_400"]/1e3 for w in w40], [w["E_IBD_400"] for w in w40], c="#17becf", marker="^", s=70, edgecolor="k", label="Walk19 3D s40 LS220", zorder=5)
    ax.scatter([sk_ls["N_IBD_400"]/1e3], [sk_ls["E_IBD_400"]], c="#2ca02c", marker="D", s=65, edgecolor="k", label="SK15 s27 LS220 (expl.)", zorder=5)
    ax.set_xlabel(r"$N_{\mathrm{IBD}}(0\text{-}0.40\,\mathrm{s})$ at 10 kpc [$10^3$, SK 32 kt]")
    ax.set_ylabel(r"$\langle E_{e^+}\rangle_{[0.35,0.45\,\mathrm{s}]}$ [MeV] (NMO)")
    ax.set_title(f"(a) O'Connor & Ott (2013) plane\n[100% noiseless in-suite; {n_c}/{n_t} failed-SN OOD LS220]")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right", frameon=True, fontsize=7.6)

    # Panel (b): Distance-free (E_IBD_100, N_IC_over_IBD)
    ax = axes[1]
    ax.scatter([r["E_IBD_100"] for r in ls], [r["N_IC_over_IBD"] for r in ls], c="#1f77b4", s=36, label="OC13 LS220", zorder=3)
    ax.scatter([r["E_IBD_100"] for r in hs], [r["N_IC_over_IBD"] for r in hs], c="#d62728", marker="s", s=30, alpha=0.85, label="OC13 HShen", zorder=3)
    ax.scatter([oc15["E_IBD_100"]], [oc15["N_IC_over_IBD"]], c="#1f77b4", marker="*", s=180, edgecolor="k", label="OC15 s40 LS220", zorder=5)
    ax.scatter([w["E_IBD_100"] for w in w40], [w["N_IC_over_IBD"] for w in w40], c="#17becf", marker="^", s=70, edgecolor="k", label="Walk19 3D s40 LS220", zorder=5)
    ax.scatter([nk_sh["E_IBD_100"]], [nk_sh["N_IC_over_IBD"]], c="#ff7f0e", marker="P", s=95, edgecolor="k", label="NK s30 Shen", zorder=5)
    ax.scatter([nk_tg["E_IBD_100"]], [nk_tg["N_IC_over_IBD"]], c="#9467bd", marker="X", s=90, edgecolor="k", label="NK s30 Togashi", zorder=5)
    ax.set_xlabel(r"$\langle E_{e^+}\rangle_{[0.08,0.12\,\mathrm{s}]}$ [MeV] (NMO, free $d$)")
    ax.set_ylabel(r"$N_{\mathrm{IceCube}} / N_{\mathrm{SK}}$ on $[0.10,0.45\,\mathrm{s}]$")
    ax.set_title("(b) Distance-free early-E vs IC/SK ratio\n[100% noiseless LOPO; shifted by 2013→2015]")
    ax.grid(alpha=0.25)
    ax.legend(loc="lower right", frameon=True)

    # Panel (c): Pooled single-window E_std_over_mean across suites (NMO, e_max=200 MeV)
    ax = axes[2]
    estd_a = [x for x in res["analysis_a"]["NMO"]["single"] if x["feature"] == "E_std_over_mean"][0]
    estd_c = [x for x in res["analysis_c"]["NMO"] if x["feature"] == "E_std_over_mean"][0]
    cats = [
        ("OC13 LS220", [r["E_std_over_mean"] for r in ls], "#1f77b4", "o"),
        ("OC13 HShen", [r["E_std_over_mean"] for r in hs], "#d62728", "s"),
        ("OC15 LS220", [oc15["E_std_over_mean"]], "#1f77b4", "*"),
        ("Walk19 LS220", [w["E_std_over_mean"] for w in w40], "#17becf", "^"),
        ("SK15 LS220*", [sk_ls["E_std_over_mean"]], "#2ca02c", "D"),
        ("SK15 SFHo*", [sk_sf["E_std_over_mean"]], "#8c564b", "D"),
        ("NK Togashi", [nk_tg["E_std_over_mean"]], "#9467bd", "X"),
        ("NK Shen", [nk_sh["E_std_over_mean"]], "#ff7f0e", "P"),
        ("Fornax SFHo", [f["E_std_over_mean"] for f in fx], "#e377c2", "v"),
    ]
    thr = 0.5 * (np.median([r["E_std_over_mean"] for r in ls]) + np.median([r["E_std_over_mean"] for r in hs]))
    ax.axhline(thr, color="k", ls="--", lw=1.2, label=f"OC13 midpoint ({thr:.4f})")
    rng = np.random.default_rng(0)
    for i, (lbl, vals, col, mk) in enumerate(cats):
        xs = np.full(len(vals), i) + (rng.uniform(-0.18, 0.18, len(vals)) if len(vals) > 3 else 0.0)
        sz = 130 if mk == "*" else (28 if len(vals) > 3 else 65)
        ec = "none" if len(vals) > 3 else "k"
        ax.scatter(xs, vals, c=col, marker=mk, s=sz, edgecolor=ec, alpha=0.85, zorder=4)
    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels([c[0].split("\n")[0] for c in cats], rotation=35, ha="right", fontsize=8.2)
    ax.set_ylabel(r"Pooled $\sigma_{E_{e^+}} / \langle E_{e^+}\rangle$ on $[0.10,0.45\,\mathrm{s}]$ (NMO)")
    ax.set_title(
        f"(c) Pooled spectral width (*=expl.)\n"
        f"[LOPO={estd_a['lopo_acc']:.2f}, ov={estd_a['overlap_1d']:.2f}; "
        f"{estd_c['snr_vs_GR1D_13v15']:.1f}x 13v15, {estd_c['snr_vs_15v3D']:.1f}x 15v3D]"
    )
    ax.grid(alpha=0.25, axis="y")
    ax.legend(loc="lower left", frameon=True, fontsize=7.6)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig1_degeneracy_planes.png"))
    plt.close(fig)


def fig2_detector_reach(res):
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6), sharey=True)
    styles = {
        "Network": ("#000000", "-", 2.3, "Network (HK+JUNO+DUNE+IC)"),
        "HK": ("#1f77b4", "-", 1.9, "Hyper-K (187 kt)"),
        "IceCube": ("#17becf", "--", 1.8, "IceCube (rate-only)"),
        "SK": ("#2ca02c", "-.", 1.6, "Super-K (32 kt)"),
        "JUNO": ("#ff7f0e", ":", 1.8, "JUNO (20 kt)"),
        "DUNE": ("#d62728", "--", 1.5, "DUNE (40 kt)"),
    }
    for ax, regime, title in zip(
        axes, ("free_d_NMO", "free_d_IMO"),
        ("(a) Normal Mass Ordering (free $d$, unk. prog.)", "(b) Inverted Mass Ordering (free $d$, unk. prog.)"),
    ):
        for dn in ("Network", "HK", "IceCube", "SK", "JUNO", "DUNE"):
            curve = res["analysis_b"]["reach"][dn][regime]["curve"]
            ds = np.array([c["d_kpc"] for c in curve])
            ms = np.array([c["med_dC"] for c in curve])
            col, ls, lw, lbl = styles[dn]
            dmax = res["analysis_b"]["reach"][dn][regime]["dmax_3sig_median"]
            ax.loglog(ds, np.maximum(ms, 0.05), color=col, ls=ls, lw=lw, label=f"{lbl} ({dmax} kpc)")
        if regime == "free_d_NMO":
            mc = res["analysis_b"]["mc_check"]
            ax.scatter([x["d_kpc"] for x in mc], [x["mc_med_dC"] for x in mc],
                       c="#1f77b4", marker="o", s=55, edgecolor="k", zorder=6, label="HK MC (4-prog subset)")
            ax.scatter([x["d_kpc"] for x in mc], [x["asimov_med_dC_4prog"] for x in mc],
                       c="k", marker="x", s=55, linewidths=1.5, zorder=7, label="HK Asimov (same 4 progs)")
        ax.axhline(9.0, color="crimson", ls=":", lw=1.2)
        ax.text(2.15, 11.2, r"$3\sigma$ ($\Delta C = 9$)", color="crimson", fontsize=9)
        ax.set_xlabel("Galactic distance $d$ [kpc]")
        ax.set_xlim(2, 120)
        ax.set_ylim(0.1, 3000)
        ax.set_title(title)
        ax.grid(alpha=0.25, which="both")
        ax.legend(loc="lower left", fontsize=7.6, frameon=True)
    axes[0].set_ylabel(r"Median profile-likelihood $\Delta C$ (LS220 vs HShen)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig2_detector_reach.png"))
    plt.close(fig)


def fig3_systematic_floor(res):
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 6.4), sharey=True)
    # Plot all 21 features grouped cleanly with 2015-vs-3D survivors near the top
    key_feats = [
        "N_IC_over_IBD", "E_IBD_400", "E_IBD_all",
        "E_IBD_100", "E_IBD_200", "w_burst_DUNE",
        "E_DUNE_all", "dlnE_dlnR_IBD", "R_eff_400",
        "E_std_over_mean", "t50_IBD", "f_late_IBD",
        "E_ratio_late_early", "dE_dt_IBD", "E_DUNE_over_IBD",
        "N_DUNE_over_IBD", "N_IC_400", "N_IBD_400",
        "N_IBD_200", "N_DUNE_400", "L_IBD_pk",
    ]
    y = np.arange(len(key_feats))
    for ax, ord_name in zip(axes, ("Unosc", "NMO", "IMO")):
        rmap = {r["feature"]: r for r in res["analysis_c"][ord_name]}
        summ = res["analysis_c_summary"][ord_name]
        s_gr = [rmap[f]["snr_vs_GR1D_13v15"] for f in key_feats]
        s_3d = [rmap[f]["snr_vs_15v3D"] for f in key_feats]
        h = 0.37
        ax.barh(y - h / 2, s_gr, height=h, color="#1f77b4", label=r"$|\Delta_{\rm EOS,2013}| / |\Delta_{\rm GR1D\,13\to 15}|$")
        ax.barh(y + h / 2, s_3d, height=h, color="#ff7f0e", label=r"$|\Delta_{\rm EOS,2013}| / |\Delta_{\rm 15\,1D\ vs\ 3D\,Walk}|$")
        ax.axvline(2.0, color="crimson", ls="--", lw=1.4, label=r"$2\times$ pass threshold")
        ax.axvline(1.0, color="gray", ls=":", lw=1.0)
        ax.set_xscale("log")
        ax.set_xlim(0.02, 70)
        ax.set_title(
            f"{ord_name}: {summ['n_pass_15v3D_2x']}/21 ≥2× vs 15–3D\n"
            f"({summ['n_pass_GR1D_13v15_2x']}/21 vs 13–15; {summ['n_pass_both_2x']}/21 both)",
            fontsize=10.2,
        )
        ax.set_xlabel(r"Ratio $|\Delta_{\rm EOS,2013}| / |\Delta_{\rm sys}|$ (s40WH07, LS220)")
        ax.grid(alpha=0.25, axis="x", which="both")
        if ord_name == "Unosc":
            ax.set_yticks(y)
            ax.set_yticklabels(key_feats, fontsize=8.8)
            ax.invert_yaxis()
        if ord_name == "NMO":
            ax.legend(loc="lower right", fontsize=7.8, frameon=True)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig3_systematic_floor.png"))
    plt.close(fig)


def fig4_fullbh_and_3d(res):
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6))

    # Panel (a): Full-to-BH (t_BH vs final <E_e+>) + Zha_2021 s25 PT burst inset
    ax = axes[0]
    nk = res["analysis_d"]["nakazato_bh"]
    zh = res["analysis_d"]["zha_quark"]
    oc15 = load_oconnor2015()
    w40 = load_walk2019()[:3]
    fx = load_fornax2024(["12.25", "14"])
    from analyze_degeneracy import wmean_win
    from detectors import compute_differential_rate

    def end_e(m):
        ju = compute_differential_rate(m, "JUNO", "NMO", 10.0, n_e=400, e_max=200.0)
        return float(m.t[-1]), wmean_win(m.t, ju["R"], ju["E_mean"], max(0.01, float(m.t[-1]) - 0.05), float(m.t[-1]))

    for r, col, mk in zip(nk, ("#1f77b4", "#ff7f0e", "#9467bd"), ("o", "P", "X")):
        ax.scatter([r["t_end"]], [r["E_JU_end"]], c=col, marker=mk, s=110, edgecolor="k", label=f"NK s30 {r['eos']}", zorder=5)
    ax.scatter([r["t_end"] for r in zh], [r["E_JU_end"] for r in zh], c="#2ca02c", marker="s", s=40, alpha=0.85, label="Zha21 hybrid quark (15)", zorder=4)
    t15, e15 = end_e(oc15)
    ax.scatter([t15], [e15], c="#1f77b4", marker="*", s=180, edgecolor="k", label="OC15 s40 LS220", zorder=6)
    wte = [end_e(m) for m in w40]
    ax.scatter([x[0] for x in wte], [x[1] for x in wte], c="#17becf", marker="^", s=70, edgecolor="k", label="Walk19 3D s40 LS220", zorder=5)
    fte = [end_e(m) for m in fx]
    ax.scatter([x[0] for x in fte], [x[1] for x in fte], c="#e377c2", marker="v", s=80, edgecolor="k", label="Fornax24 3D SFHo", zorder=5)
    ax.set_xlabel(r"BH formation time $t_{\mathrm{BH}}$ [s post-bounce]")
    ax.set_ylabel(r"Final 50 ms $\langle E_{e^+}\rangle$ [MeV] (JUNO, NMO)")
    ax.set_title("(a) Full-to-BH models across 5 EOSs")
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", fontsize=7.6, frameon=True)

    ax.set_ylim(16.5, 55.0)
    # Inset: Zha_2021 s25 quark-PT burst (placed cleanly below y=30 to clear Zha21 & Fornax24 points)
    s25 = [m for m in load_zha2021() if m.progenitor == "s25"][0]
    ins = ax.inset_axes([0.50, 0.10, 0.46, 0.25])
    mk = (s25.t >= 0.48) & (s25.t <= 0.68)
    ins.plot(s25.t[mk], s25.L["nuebar"][mk] / 1e51, color="#2ca02c", lw=1.3)
    ins.set_title("Zha21 s25 PT burst", fontsize=7.5)
    ins.set_xlabel("t [s]", fontsize=7)
    ins.set_ylabel(r"$L_{\bar\nu_e}$ [B/s]", fontsize=7)
    ins.tick_params(labelsize=6.5)
    ins.grid(alpha=0.25)

    # Panel (b): 3D viewing-angle spread vs SASI smoothing tau
    ax = axes[1]
    sm = res["analysis_d"]["walk_smoothing"]
    taus = [r["tau_ms"] for r in sm]
    for fn, col, lbl in [
        ("f_late_IBD", "#d62728", r"$f_{\mathrm{late}}$"),
        ("N_IBD_400", "#ff7f0e", r"$N_{\mathrm{IBD}}(0.4\,\mathrm{s})$"),
        ("dE_dt_IBD", "#2ca02c", r"$d\langle E_{e^+}\rangle/dt$"),
        ("E_IBD_all", "#1f77b4", r"$\langle E_{e^+}\rangle_{\mathrm{all}}$"),
        ("E_DUNE_over_IBD", "#9467bd", r"$\langle E_{\rm DUNE}\rangle/\langle E_{\rm IBD}\rangle$"),
        ("N_IC_over_IBD", "#17becf", r"$N_{\rm IC}/N_{\rm IBD}$"),
    ]:
        ax.plot(taus, [r[fn]["ptp_over_dEOS"] for r in sm], "o-", color=col, lw=1.8, ms=5, label=lbl)
    ax.axhline(1.0, color="crimson", ls="--", lw=1.1, label="1:1 (spread = EOS shift)")
    ax.set_xlabel(r"SASI boxcar smoothing window $\tau$ [ms]")
    ax.set_ylabel(r"3D sightline ptp spread / $|\Delta_{\mathrm{EOS}}|$ (NMO)")
    ax.set_title(r"(b) Walk_2019 s40.0c (3 sightlines) vs $|\Delta_{\rm EOS}|$")
    ax.set_ylim(0, 0.36)
    ax.grid(alpha=0.25)
    ax.legend(loc="upper right", ncol=2, fontsize=7.8, frameon=True)

    fig.tight_layout()
    fig.savefig(os.path.join(OUT_DIR, "fig4_fullbh_and_3d.png"))
    plt.close(fig)


def fig5_noisy_lopo_10kpc(res):
    na = res["analysis_a_noisy_10kpc"]
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.2), sharey=True)

    rows = [
        ("E_IBD_100\n(40 ms, 1D)", "single", "E_IBD_100", None),
        ("E_IBD_400\n(100 ms, 1D)", "single", "E_IBD_400", None),
        ("N_IC / N_IBD\n(350 ms, 1D)", "single", "N_IC_over_IBD", None),
        ("(N_IC/IBD, w_burst)\n[noise-aware 2D]", "pair_na", "N_IC_over_IBD+w_burst_DUNE", None),
        ("(E_100, E_200)\n[noise-aware 2D]", "pair_na", "E_IBD_100+E_IBD_200", None),
        ("(N_400, E_400)\n[Fig. 8, known d]", "pair_nl", "N_IBD_400+E_IBD_400", None),
        ("Full time-energy\n[free d, LOPO-bank]", "tm", "lopo_bank", None),
        ("Full time-energy\n[free d, in-bank]", "tm", "in_bank", None),
    ]

    y = np.arange(len(rows))
    h = 0.24
    for ax, ord_name, title in zip(
        axes, ("NMO", "IMO"),
        ("(a) Normal Mass Ordering (10 kpc, 32 progenitors x 2 EOSs)", "(b) Inverted Mass Ordering (10 kpc, 32 progenitors x 2 EOSs)"),
    ):
        d = na[ord_name]
        def extract_vals(det_key):
            out = []
            for _, kind, key, _ in rows:
                if kind == "single":
                    out.append(d["single_features"][det_key][key]["noisy_lopo_mean"] * 100.0)
                elif kind == "pair_na":
                    out.append(d["pairs"][det_key][key]["noise_aware_lopo_mean"] * 100.0)
                elif kind == "pair_nl":
                    out.append(d["pairs"][det_key][key]["noisy_lopo_mean"] * 100.0)
                elif kind == "tm":
                    out.append(d["template_matching_free_d"][det_key][key]["acc_mean"] * 100.0)
            return out

        def extract_nl():
            out = []
            for _, kind, key, _ in rows:
                if kind == "single":
                    out.append(d["single_features"]["SK_32kt"][key]["noiseless_lopo"] * 100.0)
                elif kind in ("pair_na", "pair_nl"):
                    out.append(d["pairs"]["SK_32kt"][key]["noiseless_lopo"] * 100.0)
                else:
                    out.append(100.0)
            return out

        v_sk = extract_vals("SK_32kt")
        v_ju = extract_vals("JUNO")
        v_hk = extract_vals("HK")
        v_nl = extract_nl()

        ax.barh(y - h, v_sk, height=h, color="#2ca02c", label="SK (32 kt)")
        ax.barh(y, v_ju, height=h, color="#ff7f0e", label="JUNO (20 kt)")
        ax.barh(y + h, v_hk, height=h, color="#1f77b4", label="HK (187 kt)")
        ax.scatter(v_nl, y, color="black", marker="D", s=34, zorder=6, label="Noiseless model curves")

        # Annotate E_IBD_100 bars explicitly
        for dy, val in ((-h, v_sk[0]), (0.0, v_ju[0]), (h, v_hk[0])):
            ax.text(val + 0.6, y[0] + dy, f"{val:.1f}%", va="center", fontsize=7.6)

        ax.axvline(50.0, color="gray", ls=":", lw=1.0)
        ax.set_xlim(50.0, 104.5)
        ax.set_xlabel("Classification accuracy at 10 kpc [%]")
        ax.set_title(title, fontsize=10.5)
        ax.grid(alpha=0.25, axis="x")
        if ord_name == "NMO":
            ax.set_yticks(y)
            ax.set_yticklabels([r[0] for r in rows], fontsize=8.8)
            ax.invert_yaxis()
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=4, fontsize=8.8, frameon=True, bbox_to_anchor=(0.55, 0.995))
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.92])
    fig.savefig(os.path.join(OUT_DIR, "fig5_noisy_lopo_10kpc.png"))
    plt.close(fig)


if __name__ == "__main__":
    res = json.load(open(os.path.join(OUT_DIR, "results.json")))
    oc_feat = json.load(open(os.path.join(OUT_DIR, "oc13_features.json")))
    fig1_degeneracy_planes(res, oc_feat)
    fig2_detector_reach(res)
    fig3_systematic_floor(res)
    fig4_fullbh_and_3d(res)
    fig5_noisy_lopo_10kpc(res)
    print(f"Generated fig1..fig5 in {OUT_DIR}")
