#!/usr/bin/env python3
"""Recompute PC-003901 derived quantities and plots without overwriting the archive.

By default, use the published component summaries. Supply --raw DIR to analyze
fresh JSONL output instead. A partial replay writes only its available data.
"""
import argparse
import json
import math
import os
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

import analyze_rfot as ar
import review_checks

ARCHIVE = Path(__file__).resolve().with_name("rfot_ups_data.json")


def read_replay(work):
    res = {k: {} for k in ("bulk_L8", "cav_N576", "is_N576", "is_N1024", "hess_N576")}
    for path in sorted(work.glob("*.jsonl")):
        if path.name.endswith(".hess.jsonl"):
            continue
        if path.name.startswith(("bulk_L8_T", "cav_N576_T")):
            d = ar.analyze_pt_file(path)
            t = str(d["meta"]["T"])
            if d["meta"]["mode"] == "cavity_pt":
                res["cav_N576"][f"T{t}_R{int(d['meta']['R'])}"] = d
            else:
                res["bulk_L8"][t] = d
        elif path.name.startswith(("is_N576_T", "is_N1024_T")):
            d = ar.analyze_is_swap(path)
            t = str(d["meta"]["T"])
            res[f"is_N{d['meta']['N']}"][t] = d
            coords = Path(str(path) + ".hess.jsonl")
            if coords.is_file():
                res["hess_N576"][t] = ar.analyze_hess_file(coords)
        else:
            continue
        print(f"Read {path.name}", flush=True)
    if not any(res.values()):
        raise ValueError(f"No simulation files found in {work}")
    return res


def get_R(rows, radius):
    return rows.get(f"{float(radius):g}") or rows.get(str(float(radius)))


def compare_pt(replay, archive):
    """Compare PT summaries recomputed from raw JSONL files against rfot_ups_data.json."""
    for group in ("bulk_L8", "cav_N576"):
        for key, row in replay[group].items():
            saved = archive[group].get(key)
            if saved is None:
                continue
            print(f"\n{group} {key}")
            print("            mean field +/- SE          overlap span    mean traversals")
            for name, item in (("saved", saved), ("raw", row)):
                print(f"{name:>8s}   {item['per_cfg_eps_mean']:.8f} +/- {item['per_cfg_eps_se']:.8f}"
                      f"     {item['pooled']['dQ_asym']:.6f}         {item['round_trips_mean']:.3f}")
            print(f"Same input metadata: {saved['meta'] == row['meta']}")


def decompose(res):
    """Rebuild the original fields, including legacy names used by the data file."""
    res["decomposition"] = {}
    temperatures = {d["meta"]["T"] for d in res["cav_N576"].values()}
    temperatures.update(map(float, res["is_N576"]))
    temperatures.update(map(float, res["bulk_L8"]))
    Ts = [str(t) for t in sorted(temperatures)]
    for Ts_k in Ts:
        T = float(Ts_k)
        row = {"T": T}
        b = res["bulk_L8"].get(Ts_k)
        c2 = res["cav_N576"].get(f"T{Ts_k}_R2")
        c4 = res["cav_N576"].get(f"T{Ts_k}_R4")
        isn = res["is_N576"].get(Ts_k)
        hn = res["hess_N576"].get(Ts_k)

        if b:
            row["bulk_eps_pool"] = b["pooled"]["eps_star"]
            row["bulk_eps_pool_se"] = b["pooled_jk_se_eps"]
            row["bulk_eps_pc"] = b["per_cfg_eps_mean"]
            row["bulk_eps_pc_se"] = b["per_cfg_eps_se"]
            row["bulk_dQ_asym"] = b["pooled"]["dQ_asym"]
            row["bulk_dQ_branch"] = b["pooled"]["dQ"]
            row["bulk_Sigma_raw"] = b["per_cfg_eps_mean"] / T
            row["bulk_Sigma_dQ"] = b["per_cfg_eps_mean"] * b["pooled"]["dQ_asym"] / T
            row["bulk_dU_per_N"] = b["pooled"]["dU_hi_lo"] / 64.0
            row["bulk_pt_min"] = b["pt_acc_min"]
            row["bulk_rt"] = b["round_trips_mean"]
            row["bulk_sh"] = b["split_half_eps"]

        if c2 and c4:
            e2p, se2p = c2["per_cfg_eps_mean"], c2["per_cfg_eps_se"]
            e4p, se4p = c4["per_cfg_eps_mean"], c4["per_cfg_eps_se"]
            dq2a, dq4a = c2["pooled"]["dQ_asym"], c4["pooled"]["dQ_asym"]
            dq2b, dq4b = c2["pooled"]["dQ"], c4["pooled"]["dQ"]
            row["Ups_GTB_pc"] = 2.0 * (e2p - e4p)
            row["Ups_GTB_pc_se"] = 2.0 * math.hypot(se2p, se4p)
            row["Ups_GTB_pc_over_T"] = row["Ups_GTB_pc"] / T
            row["Ups_GTB_dQasym_pc"] = 2.0 * (e2p * dq2a - e4p * dq4a)
            row["Ups_GTB_dQasym_pc_se"] = 2.0 * math.hypot(se2p * dq2a, se4p * dq4a)
            row["Ups_GTB_dQasym_over_T"] = row["Ups_GTB_dQasym_pc"] / T
            row["Ups_GTB_dQbr_pc"] = 2.0 * (e2p * dq2b - e4p * dq4b)
            # Pooled comparison
            e2o, se2o = c2["pooled"]["eps_star"], c2["pooled_jk_se_eps"]
            e4o, se4o = c4["pooled"]["eps_star"], c4["pooled_jk_se_eps"]
            row["Ups_GTB_pool"] = 2.0 * (e2o - e4o)
            row["Ups_GTB_pool_se"] = 2.0 * math.hypot(se2o, se4o)
            row["Sigma_GTB_pc"] = (2.0 * e4p - e2p) / T

        if b:
            eb, seb = b["per_cfg_eps_mean"], b["per_cfg_eps_se"]
            dqba = b["pooled"]["dQ_asym"]
            ub = b["pooled"]["dU_hi_lo"] / 64.0
            for R, c in [(2, c2), (4, c4)]:
                if not c:
                    continue
                ec, sec = c["per_cfg_eps_mean"], c["per_cfg_eps_se"]
                dqa = c["pooled"]["dQ_asym"]
                Re = c["radial"]["R_eff_int"]
                Rt = c["radial"]["R_eff_tanh"]
                w = c["radial"]["w_tanh"]
                row[f"cav_R{R}_eps_pc"] = ec
                row[f"cav_R{R}_eps_pc_se"] = sec
                row[f"cav_R{R}_eps_pool"] = c["pooled"]["eps_star"]
                row[f"cav_R{R}_eps_pool_se"] = c["pooled_jk_se_eps"]
                row[f"cav_R{R}_dQ_asym"] = dqa
                row[f"cav_R{R}_Q_asym"] = [c["pooled"]["Q_asym_lo"], c["pooled"]["Q_asym_hi"]]
                row[f"cav_R{R}_dQ_branch"] = c["pooled"]["dQ"]
                row[f"cav_R{R}_Reff_int"] = Re
                row[f"cav_R{R}_Reff_tanh"] = Rt
                row[f"cav_R{R}_w_tanh"] = w
                row[f"cav_R{R}_far_dq"] = c["radial"]["far_dq_mean"]
                row[f"cav_R{R}_pt_min"] = c["pt_acc_min"]
                row[f"cav_R{R}_rt"] = c["round_trips_mean"]
                row[f"cav_R{R}_sh"] = c["split_half_eps"]
                # Single-radius bulk-subtracted tension
                row[f"Ups_app_R{R}"] = 0.5 * R * (ec - eb)
                row[f"Ups_app_R{R}_se"] = 0.5 * R * math.hypot(sec, seb)
                row[f"Ups_app_dQasym_R{R}"] = 0.5 * R * (ec * dqa - eb * dqba)
                row[f"Ups_app_dQasym_R{R}_se"] = 0.5 * R * math.hypot(sec * dqa, seb * dqba)
                # Profile sensitivity under two radius choices. Legacy halo_share
                # is a ratio at one T, not a fraction of the two-radius trend.
                if Re > 0 and not math.isnan(Re):
                    row[f"Ups_geom_raw_R{R}"] = (R * R * ec - Re * Re * eb) / (2.0 * Re)
                    row[f"Ups_geom_dQasym_R{R}"] = (R * R * ec * dqa - Re * Re * eb * dqba) / (2.0 * Re)
                    row[f"halo_share_R{R}"] = (Re * Re - R * R) * eb / max(R * R * (ec - eb), 1e-12)
                if Rt > 0 and not math.isnan(Rt):
                    row[f"Ups_geom_tanh_raw_R{R}"] = (R * R * ec - Rt * Rt * eb) / (2.0 * Rt)
                    row[f"Ups_geom_tanh_dQasym_R{R}"] = (R * R * ec * dqa - Rt * Rt * eb * dqba) / (2.0 * Rt)
                # Finite-T excess energy
                row[f"cav_R{R}_dU"] = c["pooled"]["dU_hi_lo"]
                row[f"Ups_U_R{R}"] = (c["pooled"]["dU_hi_lo"] - math.pi * R * R * ub) / (2.0 * math.pi * R)

        if isn:
            Rs = sorted(float(k) for k in isn["by_R"])
            dEs = [get_R(isn["by_R"], r)["dE_IS_mean"] for r in Rs]
            dE_ses = [get_R(isn["by_R"], r)["dE_IS_se"] for r in Rs]
            Ecs = [get_R(isn["by_R"], r)["Ecross_mean"] for r in Rs]
            Ess = [get_R(isn["by_R"], r)["Es_Cam_mean"] for r in Rs]
            # Power law dE_IS = 2*pi*Y * R^theta
            popt, pcov = curve_fit(lambda r, A, th: A * r**th, Rs, dEs, sigma=dE_ses, absolute_sigma=True, p0=[0.5, 1.0])
            row["IS_theta_dE"] = float(popt[1])
            row["IS_theta_dE_se"] = float(math.sqrt(pcov[1, 1]))
            # Descriptive finite-range fit at fixed theta=1, dE_IS = 2*pi*Y_inf*R - c.
            popt1, pcov1 = curve_fit(lambda r, yinf, c0: 2.0 * math.pi * yinf * r - c0, Rs, dEs, sigma=dE_ses, absolute_sigma=True, p0=[0.1, 0.5])
            row["IS_Y_inf"] = float(popt1[0])
            row["IS_Y_inf_se"] = float(math.sqrt(pcov1[0, 0]))
            row["IS_curv_c"] = float(popt1[1])
            row["IS_curv_c_se"] = float(math.sqrt(pcov1[1, 1]))
            # Also Cammarota raw Es power law & curvature fit
            poptc, pcovc = curve_fit(lambda r, A, th: A * r**th, Rs, Ess, p0=[1.0, 1.0])
            row["Cam_theta_Es"] = float(poptc[1])
            row["Cam_theta_Es_se"] = float(math.sqrt(pcovc[1, 1]))
            # Alternative two-parameter fit, fixing theta=1 and omega=0.5.
            popt_om, pcov_om = curve_fit(lambda r, yinf, d0: 2.0 * math.pi * yinf * r - d0 * np.sqrt(r), Rs, dEs, sigma=dE_ses, absolute_sigma=True, p0=[0.2, 0.5])
            row["IS_Y_inf_om05"] = float(popt_om[0])
            row["IS_Y_inf_om05_se"] = float(math.sqrt(pcov_om[0, 0]))
            row["IS_delta_om05"] = float(popt_om[1])
            for r in (2, 3, 4, 5, 6, 8):
                vr = get_R(isn["by_R"], r)
                if vr:
                    row[f"IS_Y_R{r}"] = vr["Y_IS_over_2piR"]
                    row[f"IS_Y_R{r}_se"] = vr["dE_IS_se"] / (2.0 * math.pi * r)
                    row[f"Cam_Y_R{r}"] = vr["Es_Cam_mean"] / (2.0 * math.pi * r)
                    row[f"Ec_Y_R{r}"] = vr["Ecross_mean"] / (2.0 * math.pi * r)
                    row[f"IS_dr_w_R{r}"] = vr["dr_width_sig"]
                    row[f"IS_dr_bg_R{r}"] = vr.get("dr_bg", float("nan"))

        if hn:
            for r in (2, 4, 8):
                hr = get_R(hn, r)
                if hr:
                    row[f"dF_vib_R{r}"] = hr["dF_vib_mean"]
                    row[f"dF_vib_R{r}_se"] = hr["dF_vib_se"]
                    row[f"dS_vib_R{r}"] = hr["dS_vib_mean"]
                    row[f"Ups_harm_R{r}"] = hr["dF_harm_mean"] / (2.0 * math.pi * r)
                    row[f"Ups_dE_sub_R{r}"] = hr["dE_IS_mean"] / (2.0 * math.pi * r)
                    row[f"Ups_vib_R{r}"] = hr["dF_vib_mean"] / (2.0 * math.pi * r)
                    row[f"hess_max_nneg_R{r}"] = hr["max_n_neg"]

        res["decomposition"][Ts_k] = row


# Shared colors mark the same observables in each panel.
RAW, WEIGHTED = "#195a93", "#b15412"
APP, PROFILE = "#087868", "#864496"
ENERGY, HARM = "#215461", "#bc405c"
INK, GRID = "#183348", "#dce4eb"


def draw(res, outdir):
    """Plot quantities in the report only for a full set of inputs."""
    from matplotlib import use
    use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FormatStrFormatter
    from matplotlib.transforms import ScaledTranslation

    outdir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
        "axes.spines.left": False, "axes.spines.bottom": False,
        "axes.titlesize": 12, "axes.titleweight": "bold", "axes.titlepad": 12,
        "axes.labelcolor": INK, "text.color": INK, "axes.titlecolor": INK,
        "xtick.color": INK, "ytick.color": INK, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.axisbelow": True, "legend.frameon": False,
        "legend.fontsize": 9, "legend.borderaxespad": 0.25, "lines.linewidth": 1.9,
        "lines.markersize": 6, "font.family": "DejaVu Sans",
    })
    dec = res["decomposition"]
    comparison = review_checks.compute(res)
    is_keys = list(comparison["is_N576"])
    cav_keys = list(comparison["cavity"])

    def save(fig, name):
        fig.savefig(outdir / name, dpi=160, bbox_inches="tight", pad_inches=0.15)
        plt.close(fig)

    def panel(ax, title, xlabel, ylabel):
        ax.set_title(title, loc="left")
        ax.set_xlabel(xlabel, labelpad=7)
        ax.set_ylabel(ylabel, labelpad=7)
        ax.grid(axis="y", color=GRID, lw=0.8)

    def cooling(ax, keys):
        # Temperature runs from warm to cold, matching the endpoint differences.
        ax.set_xticks([float(t) for t in keys])
        ax.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
        ax.set_xlim(0.209, 0.061)
        ax.set_xlabel("Temperature  $T$   (cooling →)", labelpad=7)

    def curve(ax, keys, name, label, color, marker, se=False, divide=False, ls="-", offset=0):
        x = np.array([float(t) for t in keys])
        y = np.array([dec[t][name] for t in keys])
        yerr = np.array([dec[t][name + "_se"] for t in keys]) if se else None
        if divide:
            y = y / x
            if se:
                yerr = yerr / x
        # Offset in display points to separate coincident markers and error bars.
        trans = ax.transData + ScaledTranslation(offset / 72., 0, fig.dpi_scale_trans)
        ax.errorbar(x, y, yerr=yerr, capsize=4, color=color, marker=marker,
                    ls=ls, label=label, elinewidth=1.35, markeredgewidth=1.2, transform=trans)

    # Keep changes separate from ratios and show the null value.
    fig, axes = plt.subplots(2, 2, figsize=(11.9, 8.6))
    fig.subplots_adjust(wspace=0.29, hspace=0.52, left=0.085, right=0.98, top=0.945, bottom=0.125)
    ax = axes[0, 0]
    panel(ax, "A   Disk exchange at $R=8$", "", "Excess per nominal perimeter")
    curve(ax, is_keys, "IS_Y_R8", "IS energy, 120 pairs", ENERGY, "o", se=True)
    curve(ax, is_keys, "Ups_harm_R8", "Harmonic, 12 pairs", HARM, "D", ls="--")
    cooling(ax, is_keys)
    ax.set_ylim(0.045, 0.385)
    ax.legend(loc="upper left")

    ax = axes[0, 1]
    panel(ax, "B   Two-radius cavity estimate", "", "Estimate")
    ax.axhline(0, lw=1, color="#798b99")
    curve(ax, cav_keys, "Ups_GTB_pc", "Raw", RAW, "o", se=True, offset=-5)
    curve(ax, cav_keys, "Ups_GTB_dQasym_pc", "Overlap rescaling", WEIGHTED, "s", se=True, ls="--", offset=5)
    cooling(ax, cav_keys)
    ax.set_ylim(-0.045, 0.215)
    ax.legend(loc="upper left")

    ax = axes[1, 0]
    panel(ax, "C   Cavity change on cooling", "Estimate at 0.070 minus estimate at 0.200", "")
    ax.axvline(0, color="#526c7d", ls=":", lw=1.5)
    ax.set_xlim(-0.120, 0.145)
    ax.set_ylim(-0.65, 1.9)
    ax.set_yticks([])
    ax.grid(axis="x", color=GRID, lw=0.8)
    for y, (key, label, color, marker) in enumerate([
            ("Ups_GTB_dQasym_pc", "Overlap rescaling", WEIGHTED, "s"),
            ("Ups_GTB_pc", "Raw", RAW, "o")]):
        change = comparison["changes"][key]
        delta, error = change["cold_minus_warm"], change["se"]
        ax.errorbar(delta, y, xerr=error, color=color, fmt=marker, ms=7, capsize=5, lw=2)
        ax.text(-0.112, y + 0.28, label, color=color, weight="bold")
        ax.text(0.137, y + 0.28, "$" + f"{delta:+.3f} \\pm {error:.3f}$", color=color, ha="right")

    ax = axes[1, 1]
    panel(ax, "D   Cavity ratios depend on the definition", "", "Point estimate divided by $T$")
    ax.axhline(0, color="#798b99", lw=1)
    for k, name, color, marker, ls in [
            ("Ups_GTB_pc", "Raw", RAW, "o", "-"),
            ("Ups_GTB_dQasym_pc", "Overlap rescaling", WEIGHTED, "s", "--"),
            ("Ups_app_R4", "$R=4$, bulk subtraction", APP, "^", "-."),
            ("Ups_geom_dQasym_R4", "$R=4$, profile + overlap", PROFILE, "D", ":")]:
        curve(ax, cav_keys, k, name, color, marker, divide=True, ls=ls,
              offset=-5 if color in (RAW, APP) else 5)
    cooling(ax, cav_keys)
    ax.set_ylim(-0.28, 1.55)
    ax.legend(loc="upper left", ncol=2, columnspacing=0.85, fontsize=8.6)
    fig.text(0.084, 0.000, "Bars show one standard error. IS bars describe pair sampling. "
             "Rescaled cavity errors hold overlap contrasts fixed.\n"
             "In B and D the series are offset horizontally for visibility. Lines guide the eye.",
             fontsize=9, color="#496273")
    save(fig, "ups_vs_T.png")

    # Radial profiles. The shaded bins also enter the integral effective radius.
    fig, axes = plt.subplots(1, 2, figsize=(11.9, 4.15), sharey=True)
    fig.subplots_adjust(wspace=0.10, left=0.08, right=0.985, top=0.85, bottom=0.18)
    temps = {"0.2": "#b45118", "0.115": "#187368", "0.07": "#295b9d"}
    for i, (ax, radius) in enumerate(zip(axes, (2, 4))):
        panel(ax, f"{'AB'[i]}   Cavity radius $R={radius}$", "Distance from center  $r$",
              r"$q_{\rm hi}(r)-q_{\rm lo}(r)$" if i == 0 else "")
        ax.set_xlim(0, radius + 4)
        ax.set_ylim(-0.055, 0.975)
        ax.axhline(0, lw=1, color="#798b99")
        ax.axvline(radius, lw=1.2, color=INK, ls="--")
        ax.axvspan(radius + 2.5, radius + 4, color="#edf1f6", zorder=-1)
        ax.text(radius + 3.25, 0.70, "Far bins", color="#5a7181", ha="center", fontsize=9)
        for (t, color), ls in zip(temps.items(), ("-", "--", "-.")):
            p = res["cav_N576"][f"T{t}_R{radius}"]["radial"]
            ax.plot(p["r"], p["dq_r"], color=color, lw=1.75, ls=ls, label=f"$T={float(t):.3f}$")
        ax.legend(loc="upper right")
    save(fig, "radial_profiles.png")

    # IS size dependence and the additive energy identity.
    fig, axes = plt.subplots(1, 2, figsize=(11.9, 4.9))
    fig.subplots_adjust(wspace=0.26, left=0.08, right=0.98, top=0.90, bottom=0.22)
    ax = axes[0]
    panel(ax, "A   Exchange energy vs disk radius", "Radius  $R$", r"$\langle\Delta E_{\rm IS}\rangle/(2\pi R)$")
    series = [(t, 576) for t in is_keys] + [("0.07", 1024)]
    colors = ["#a54313", "#cf8025", "#688646", "#087868", "#385198", "#794091", INK]
    for color, (t, size) in zip(colors, series):
        rows = comparison[f"is_N{size}"][t]
        radii = sorted(rows, key=float)
        style = "o-" if size == 576 else "s--"
        ax.errorbar([float(r) for r in radii], [rows[r]["IS"] for r in radii],
                    yerr=[rows[r]["IS_se"] for r in radii], fmt=style, color=color,
                    lw=1.45, ms=4.6, capsize=2, label=f"{float(t):.3f}" if size == 576 else "0.070 (1024)")
    ax.set_xticks([2, 3, 4, 5, 6, 8, 10])
    ax.set_ylim(0.035, 0.35)
    ax.legend(loc="upper left", ncol=2, title="$T$  ($N=576$ unless labeled)", title_fontsize=8.5,
              columnspacing=0.8, fontsize=8.2, handlelength=1.8)
    ax = axes[1]
    panel(ax, "B   Energy contributions at $R=8$", "", "Energy per nominal perimeter")
    curve(ax, is_keys, "Cam_Y_R8", "Including crossing pairs", INK, "s", ls="--")
    curve(ax, is_keys, "IS_Y_R8", "Exchange excess", ENERGY, "o", se=True)
    curve(ax, is_keys, "Ec_Y_R8", "Parent crossing pairs", WEIGHTED, "^", ls=":")
    cooling(ax, is_keys)
    ax.set_ylim(0.04, 0.48)
    ax.legend(loc="upper left", fontsize=8.6)
    fig.text(0.08, 0.042, "IS error bars show nominal pair standard errors. "
             "Pairs reuse 30 parents at $N=576$ and 14 at $N=1024$.",
             fontsize=9, color="#496273")
    save(fig, "is_scaling.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--raw", type=Path, help="directory of simulator JSONL files")
    source.add_argument("--summary", type=Path, default=ARCHIVE, help="input data for reanalysis")
    parser.add_argument("--out", type=Path, default=Path(".tmp/rfot-ups/analysis"),
                        help="output directory for derived JSON and figures")
    parser.add_argument("--no-figures", action="store_true")
    args = parser.parse_args()
    target = args.out / "rfot_ups_data.json"
    if target.resolve() in (ARCHIVE.resolve(), args.summary.resolve()):
        parser.error("choose a separate output directory to preserve the input data")
    args.out.mkdir(parents=True, exist_ok=True)
    if args.raw:
        results = read_replay(args.raw)
    else:
        results = json.loads(args.summary.read_text())
        # Check comparisons in the input before replacing the derived table.
        review_checks.compute(results)
    decompose(results)
    target.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(f"Saved {target}", flush=True)
    archive = json.loads(ARCHIVE.read_text())
    if args.raw:
        compare_pt(results, archive)
    full = all(set(archive[name]) <= set(results[name]) for name in archive)
    if full:
        review_checks.display(review_checks.compute(results))
        if not args.no_figures:
            os.environ.setdefault("MPLCONFIGDIR", str((args.out / ".mplconfig").resolve()))
            draw(results, args.out / "figures")
            print(f"Saved figures to {args.out / 'figures'}")
    else:
        print("Subset of simulations read. Skipping full comparison and plots.")


if __name__ == "__main__":
    main()
