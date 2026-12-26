"""
Generate publication-quality summary figures for PC-014513 directly from
submission/PC-014513/data/*.json and profile_*.npz.

Outputs:
  submission/PC-014513/fig1_vw_shift_and_residual.png
  submission/PC-014513/fig2_wall_profile_and_tail.png
  submission/PC-014513/fig3_uncertainty_and_validity_map.png
"""

from __future__ import annotations

import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data"


def load(name: str) -> list[dict]:
    p = DATA / f"{name}.json"
    return json.load(open(p)) if p.exists() else []


def ok_rows(rows: list[dict]) -> list[dict]:
    return [r for r in rows if r.get("ok_exact") and r.get("vw_exact") is not None and not np.isnan(r.get("vw_exact", np.nan))]


def setup_style():
    plt.rcParams.update({
        "font.size": 10.5,
        "axes.titlesize": 11.5,
        "axes.labelsize": 11,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "lines.linewidth": 1.8,
        "lines.markersize": 6,
        "figure.dpi": 160,
        "savefig.bbox": "tight",
    })


def make_fig1():
    smeft = ok_rows(load("smeft_main"))
    smeft_all = load("smeft_main")
    sys_r = ok_rows(load("smeft_systematics"))
    daisy = ok_rows(load("smeft_daisy"))
    convN = ok_rows(load("convergence_N"))
    xsm = ok_rows(load("xsm_main"))
    lh = ok_rows(load("lighthiggs_main"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.0), gridspec_kw={"wspace": 0.27})

    # Panel (a): Δv_w / v_w (%) vs alpha_n
    smeft_s = sorted(smeft, key=lambda r: r["alpha_n"])
    a_sm = np.array([r["alpha_n"] for r in smeft_s])
    s_sm = np.array([r["rel_shift"] * 100.0 for r in smeft_s])
    ax1.plot(a_sm, s_sm, "o-", color="#1f4e79", label=r"$\phi^6$ SMEFT, top ($N{=}11$, $\kappa{=}1$)")

    # cm=0.5 and cm=2.0 band
    cm05 = sorted([r for r in sys_r if r.get("variant") == "top_cm0.5"], key=lambda r: r["alpha_n"])
    cm20 = sorted([r for r in sys_r if r.get("variant") == "top_cm2.0"], key=lambda r: r["alpha_n"])
    if cm05:
        ax1.plot([r["alpha_n"] for r in cm05], [r["rel_shift"] * 100 for r in cm05], "^--", color="#4f81bd", alpha=0.85, label=r"$\phi^6$ SMEFT, top ($\kappa{=}0.5$, $2\times$ mfp)")
    if cm20:
        ax1.plot([r["alpha_n"] for r in cm20], [r["rel_shift"] * 100 for r in cm20], "v--", color="#9bbb59", alpha=0.90, label=r"$\phi^6$ SMEFT, top ($\kappa{=}2.0$, $0.5\times$ mfp)")

    # N=21 points
    if convN:
        cNs = sorted(convN, key=lambda r: r["alpha_n"])
        ax1.scatter([r["alpha_n"] for r in cNs], [r["rel_shift"] * 100 for r in cNs], s=95, marker="*", zorder=6, color="#c00000", label=r"$\phi^6$ SMEFT, top ($N{=}21$, $M{=}20$)")
        for r in cNs:
            if r["alpha_n"] > 0.08:
                ax1.annotate(f"N=21: {r['rel_shift']*100:+.1f}%", (r["alpha_n"], r["rel_shift"] * 100),
                             xytext=(-62, 10), textcoords="offset points", fontsize=8, color="#c00000",
                             arrowprops=dict(arrowstyle="->", color="#c00000", lw=0.9))

    # top+W mth=0
    tw0 = sorted([r for r in sys_r if r.get("variant") == "topW_mth0_M20"], key=lambda r: r["alpha_n"])
    if tw0:
        ax1.plot([r["alpha_n"] for r in tw0], [r["rel_shift"] * 100 for r in tw0], "D:", color="#8064a2", label=r"$\phi^6$ SMEFT, top+$W$ ($m_{\rm th}{=}0$)")

    # daisy
    if daisy:
        ds = sorted(daisy, key=lambda r: r["alpha_n"])
        ax1.scatter([r["alpha_n"] for r in ds], [r["rel_shift"] * 100 for r in ds], s=42, marker="P", color="#009688", zorder=5, label=r"$\phi^6$ SMEFT, daisy")

    # LTE
    lte = [r for r in sys_r if r.get("variant") == "LTE"]
    if lte:
        ax1.scatter([r["alpha_n"] for r in lte], [r["rel_shift"] * 100 for r in lte], s=50, marker="s", facecolor="none", edgecolor="#555555", lw=1.4, label=r"$\phi^6$ SMEFT, LTE ($\delta f{=}0$)")

    # Z2-xSM
    if xsm:
        xs = sorted(xsm, key=lambda r: r["alpha_n"])
        ax1.scatter([r["alpha_n"] for r in xs], [r["rel_shift"] * 100 for r in xs], s=55, marker="s", color="#d95f02", zorder=5, label=r"$\mathbb{Z}_2$-xSM (2-field, $N{=}11$)")

    # Light Higgs
    if lh:
        ax1.scatter([r["alpha_n"] for r in lh], [r["rel_shift"] * 100 for r in lh], s=48, marker="o", facecolor="none", edgecolor="#7570b3", lw=1.5, label=r"Light-Higgs SM ($m_h{=}34\text{–}81$ GeV)")

    # Runaway region
    runaway = [r["alpha_n"] for r in smeft_all if r.get("vw_tanh") is None or np.isnan(r.get("vw_tanh", np.nan))]
    if runaway:
        ax1.axvspan(min(runaway), 0.35, color="#f2dede", alpha=0.45, label=r"SMEFT top-only runaway")

    ax1.axhline(0.0, color="k", lw=0.8, ls="-", alpha=0.5)
    ax1.set_xscale("log")
    ax1.set_xlim(6e-4, 0.25)
    ax1.set_ylim(-13, 38)
    ax1.set_xlabel(r"Transition strength $\alpha_n$")
    ax1.set_ylabel(r"$(v_w^{\mathrm{exact}} - v_w^{\tanh}) / v_w^{\mathrm{exact}}$ [%]")
    ax1.set_title(r"(a) True $\tanh$-ansatz wall-velocity shift vs $\alpha_n$")
    ax1.grid(True, which="both", alpha=0.22)
    ax1.legend(loc="upper center", fontsize=6.9, framealpha=0.94, ncol=2)

    # Panel (b): R_RMS before (tanh) vs after (exact & independent uniform FD)
    ax2.scatter(a_sm, [r["R_rms_tanh_max"] for r in smeft_s], color="#1f4e79", marker="o", label=r"SMEFT $\tanh$ $R_{\mathrm{RMS}}$")
    ax2.scatter(a_sm, [r["R_rms_exact_max"] for r in smeft_s], color="#1f4e79", marker="o", facecolor="none", lw=1.3, label=r"SMEFT exact $R_{\mathrm{RMS}}$")
    ax2.scatter(a_sm, [r["fd_rms_max"] for r in smeft_s], color="#2ca02c", marker="x", s=40, label=r"SMEFT exact FD check")
    if xsm:
        xs = sorted(xsm, key=lambda r: r["alpha_n"])
        ax2.scatter([r["alpha_n"] for r in xs], [r["R_rms_tanh_max"] for r in xs], color="#d95f02", marker="s", label=r"$\mathbb{Z}_2$-xSM $\tanh$ $R_{\mathrm{RMS}}$")
        ax2.scatter([r["alpha_n"] for r in xs], [r["R_rms_exact_max"] for r in xs], color="#d95f02", marker="s", facecolor="none", lw=1.3, label=r"$\mathbb{Z}_2$-xSM exact $R_{\mathrm{RMS}}$")
    if lh:
        ax2.scatter([r["alpha_n"] for r in lh], [r["R_rms_tanh_max"] for r in lh], color="#7570b3", marker="^", label=r"Light-Higgs $\tanh$ $R_{\mathrm{RMS}}$")
        ax2.scatter([r["alpha_n"] for r in lh], [r["R_rms_exact_max"] for r in lh], color="#7570b3", marker="^", facecolor="none", lw=1.3, label=r"Light-Higgs exact $R_{\mathrm{RMS}}$")

    ax2.axhline(0.5, color="#c00000", ls=":", lw=1.2, label=r"Table 3 of 2510.27691 ($50\%^*$ EOM err.)")
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(6e-4, 0.2)
    ax2.set_ylim(2e-5, 1.8)
    ax2.set_xlabel(r"Transition strength $\alpha_n$")
    ax2.set_ylabel(r"Normalized EOM residual $R_{\mathrm{RMS}}$")
    ax2.set_title(r"(b) Continuous EOM residual: $\tanh$ vs exact BVP")
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="center left", bbox_to_anchor=(0.01, 0.42), fontsize=7.2, framealpha=0.94, ncol=2)

    plt.savefig(HERE / "fig1_vw_shift_and_residual.png")
    plt.close(fig)


def make_fig2():
    specs = [
        ("profile_smeft_M600.npz", r"SMEFT $M{=}600$ ($\alpha_n{=}0.0275$)", "#1f4e79"),
        ("profile_smeft_M562.npz", r"SMEFT $M{=}562$ ($\alpha_n{=}0.1046$)", "#c00000"),
        ("profile_xSM_WGdef_ms120_lhs0.90_T100.npz", r"$\mathbb{Z}_2$-xSM WGdef ($\alpha_n{=}0.0101$)", "#d95f02"),
    ]
    avail = [(DATA / f, lbl, col) for f, lbl, col in specs if (DATA / f).exists()]
    if not avail:
        return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 4.8), gridspec_kw={"wspace": 0.26})

    for p, lbl, col in avail:
        d = np.load(p)
        Tn = float(d["T_n"])
        z = d["z_dense"] * Tn
        phi0 = d["phi_dense"][:, 0]
        v_LT = float(d["vev_LT"][0])
        v_HT = float(d["vev_HT"][0])
        L0 = float(d["tanh_widths"][0])
        off0 = float(d["tanh_offsets"][0])
        phi_tanh = 0.5 * (v_LT + v_HT) + 0.5 * (v_HT - v_LT) * np.tanh(d["z_dense"] / L0 + off0)
        mask = (z >= -20) & (z <= 12)
        dphi_norm = (phi0[mask] - phi_tanh[mask]) / abs(v_LT - v_HT)
        ax1.plot(z[mask], dphi_norm * 100.0, color=col, label=lbl)

        # Panel (b): local inverse wall steepness |d(phi_0)/dz| / (v_LT * T_n) -> 1/(2 L_loc T_n)
        dphi_dz = d["dphi_dense"][:, 0]
        steep = 2.0 * np.abs(dphi_dz) / (abs(v_LT - v_HT) * Tn)  # = 1/(L_loc T_n)
        mask2 = (z >= -12) & (z <= 8)
        ax2.plot(z[mask2], steep[mask2], color=col, label=lbl + " (exact)")
        # Corresponding tanh steepness
        st_tanh = (1.0 / (L0 * Tn)) / np.cosh(d["z_dense"] / L0 + off0) ** 2
        ax2.plot(z[mask2], st_tanh[mask2], color=col, ls="--", alpha=0.55, lw=1.2)

    ax1.axhline(0.0, color="k", lw=0.7, alpha=0.5)
    ax1.axvline(0.0, color="k", lw=0.7, ls=":", alpha=0.5)
    ax1.text(-19.2, 0.75, "broken phase\n(behind wall,\n$1/\\Gamma$ tail)", fontsize=8, color="#444444")
    ax1.text(2.8, -2.85, "symmetric phase\n(in front of wall)", fontsize=8, color="#444444")
    ax1.set_xlim(-20, 12)
    ax1.set_ylim(-3.6, 4.7)
    ax1.set_xlabel(r"Wall coordinate $z T_n$")
    ax1.set_ylabel(r"$(\phi_0^{\mathrm{exact}} - \phi_0^{\tanh}) / |\Delta\phi_0|$ [%]")
    ax1.set_title(r"(a) Exact minus $\tanh$ Higgs profile asymmetry")
    ax1.grid(True, alpha=0.22)
    ax1.legend(loc="upper center", fontsize=7.7, framealpha=0.94, ncol=1)

    ax2.axhline(0.5, color="#333333", ls=":", lw=1.2, label=r"$L_{\mathrm{loc}} T_n = 2$ ($1/(L_{\mathrm{loc}}T_n){=}0.5$)")
    ax2.set_xlim(-12, 8)
    ax2.set_ylim(-0.02, 0.68)
    ax2.set_xlabel(r"Wall coordinate $z T_n$")
    ax2.set_ylabel(r"Local inverse thickness $2|\partial_z\phi_0|/(|\Delta\phi_0| T_n)$")
    ax2.set_title(r"(b) Core steepening: exact (solid) vs $\tanh$ (dashed)")
    ax2.grid(True, alpha=0.22)
    ax2.legend(loc="upper left", fontsize=7.7, framealpha=0.94)

    plt.savefig(HERE / "fig2_wall_profile_and_tail.png")
    plt.close(fig)


def make_fig3():
    smeft = {r["M_cutoff"]: r for r in ok_rows(load("smeft_main")) if "M_cutoff" in r}
    sys_r = ok_rows(load("smeft_systematics"))
    daisy = {r["M_cutoff"]: r for r in ok_rows(load("smeft_daisy")) if "M_cutoff" in r}
    convN = {r["M_cutoff"]: r for r in ok_rows(load("convergence_N")) if "M_cutoff" in r}
    nonlin = {r["label"]: r for r in load("nonlinear_df_audit")}
    xsm = ok_rows(load("xsm_main"))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.0), gridspec_kw={"wspace": 0.28})

    # Panel (a): Grouped bar chart of |Δv_w / v_w| (%) across uncertainty sources at M=750, 650, 600, 575, 562
    Ms = [750, 650, 600, 575, 562]
    x = np.arange(len(Ms))
    w = 0.17

    def get_sys(M, var):
        for r in sys_r:
            if r.get("M_cutoff") == M and r.get("variant") == var:
                return r
        return None

    tanh_abs = [abs(smeft[M]["rel_shift"]) * 100 if M in smeft else 0 for M in Ms]
    cm_spread = []
    mth_shift = []
    n21_shift = []
    for M in Ms:
        r05 = get_sys(M, "top_cm0.5")
        r20 = get_sys(M, "top_cm2.0")
        base = smeft[M]["vw_exact"]
        if r05 and r20:
            cm_spread.append((r20["vw_exact"] - r05["vw_exact"]) / base * 100)
        elif r05:
            # M562 cm2.0 hits Jouguet vJ=0.77039
            cm_spread.append((0.77039 - r05["vw_exact"]) / base * 100)
        else:
            cm_spread.append(0)
        rm = get_sys(M, "top_mth1")
        mth_shift.append(abs(rm["vw_exact"] - base) / base * 100 if rm else 0)
        if M in convN:
            n21_shift.append(abs(convN[M]["vw_exact"] - base) / base * 100)
        else:
            n21_shift.append(np.nan)

    ax1.bar(x - 1.5 * w, tanh_abs, width=w, color="#1f4e79", label=r"$|\Delta v_w/v_w|$ $\tanh$ ($\kappa{=}1$)")
    ax1.bar(x - 0.5 * w, mth_shift, width=w, color="#8064a2", label=r"$m_{\mathrm{th}}$ on vs off (fixed coll.)")
    ax1.bar(x + 0.5 * w, cm_spread, width=w, color="#e6ab02", label=r"$\kappa_{\mathrm{coll}} \in [0.5, 2.0]$ spread")
    # Plot N=21 where available
    n_idx = [i for i, v in enumerate(n21_shift) if not np.isnan(v)]
    if n_idx:
        ax1.bar([x[i] + 1.5 * w for i in n_idx], [n21_shift[i] for i in n_idx], width=w, color="#c00000", label=r"$N{=}11\to 21$ (at $M{=}20$)")

    ax1.set_xticks(x)
    ax1.set_xticklabels([f"M={M}\n($\\alpha_n$={smeft[M]['alpha_n']:.3f})" for M in Ms], fontsize=8.5)
    ax1.set_ylabel(r"Relative shift in $v_w^{\mathrm{exact}}$ [%]")
    ax1.set_title(r"(a) Uncertainty hierarchy across $\phi^6$ SMEFT")
    ax1.grid(True, axis="y", alpha=0.25)
    ax1.legend(loc="upper right", fontsize=7.8, framealpha=0.92)

    # Panel (b): Validity phase diagram (alpha_n vs L_loc,min * T_n), colored by eps_WKB^th
    pts_sm = [r for r in smeft.values() if r.get("L_loc_min_T_exact", 0) > 0]
    sc = ax2.scatter([r["alpha_n"] for r in pts_sm], [r["L_loc_min_T_exact"] for r in pts_sm],
                     c=[r["eps_wkb_th_exact"] for r in pts_sm], cmap="viridis", vmin=0.0, vmax=0.65,
                     s=80, marker="o", edgecolor="k", lw=0.7, label=r"$\phi^6$ SMEFT (top)")
    if xsm:
        ax2.scatter([r["alpha_n"] for r in xsm], [r["L_loc_min_T_exact"] for r in xsm],
                    c=[r["eps_wkb_th_exact"] for r in xsm], cmap="viridis", vmin=0.0, vmax=0.65,
                    s=75, marker="s", edgecolor="k", lw=0.7, label=r"$\mathbb{Z}_2$-xSM")

    # Mark nonlinear |df/feq|>1 pressure fraction >= 40% with outer ring
    for r in list(pts_sm) + list(xsm):
        nl = nonlin.get(r["label"])
        if nl and nl.get("P_frac_gt_1.0", 0) >= 0.40:
            ax2.scatter([r["alpha_n"]], [r["L_loc_min_T_exact"]], s=185, facecolor="none", edgecolor="#c00000", lw=1.4, zorder=4)
    ax2.scatter([], [], s=160, facecolor="none", edgecolor="#c00000", lw=1.4, label=r"$P_{\mathrm{out}}(|\delta f/f_{\mathrm{eq}}|>1) \geq 40\%$")

    ax2.axhline(2.0, color="#c00000", ls="--", lw=1.3, label=r"$L_{\mathrm{loc,min}} T_n = 2$ (WKB caution)")
    ax2.axhspan(0.8, 2.0, color="#f2dede", alpha=0.35)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(2e-3, 0.18)
    ax2.set_ylim(1.2, 22)
    ax2.set_xlabel(r"Transition strength $\alpha_n$")
    ax2.set_ylabel(r"Minimum local wall width $L_{\mathrm{loc,min}} T_n$ (exact profile)")
    ax2.set_title(r"(b) WKB & linearized-$\delta f$ validity map")
    ax2.grid(True, which="both", alpha=0.22)
    cbar = plt.colorbar(sc, ax=ax2, pad=0.02)
    cbar.set_label(r"$\varepsilon_{\mathrm{WKB}}^{\mathrm{th}} = \max |\partial_z m_t| / (m_{t,\mathrm{th}} T_n)$", fontsize=9)
    ax2.legend(loc="upper right", fontsize=7.5, framealpha=0.92)

    plt.savefig(HERE / "fig3_uncertainty_and_validity_map.png")
    plt.close(fig)


def main():
    setup_style()
    make_fig1()
    make_fig2()
    make_fig3()
    print("[saved] fig1, fig2, fig3 in", HERE)


if __name__ == "__main__":
    main()
