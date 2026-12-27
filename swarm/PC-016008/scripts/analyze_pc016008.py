"""Offline analysis & figures for PC-016008 (cGENIE worbe2, scl_fwf=0.65 & sensitivity checks)."""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
SUB_DIR = THIS_DIR.parent
DATA_DIR = SUB_DIR / "data"
FIG_DIR = SUB_DIR / "figures"
sys.path.insert(0, str(THIS_DIR))
import cgenie_io as cg


def load_all_runs(data_dir: Path) -> Dict[str, Dict]:
    runs: Dict[str, Dict] = {}
    for jf in sorted(data_dir.glob("*.json")):
        if jf.name.startswith("batch_") or jf.name in ("ctrl065_snapshots.json", "summary_metrics.json", "sea_ice_lat_profiles.json", "timestep_ablation.json"):
            continue
        meta = json.loads(jf.read_text())
        if meta.get("rc") != 0:
            continue
        npz_path = data_dir / f"{meta['name']}.npz"
        if npz_path.exists():
            meta["ts"] = dict(np.load(npz_path))
            runs[meta["name"]] = meta
    return runs


def stitch_chain(run_list: List[Dict]) -> Dict[str, np.ndarray]:
    out: Dict[str, np.ndarray] = {}
    keys = run_list[0]["ts"].keys()
    for k in keys:
        if k == "basin_area_m2":
            out[k] = run_list[0]["ts"][k]
        elif k.endswith("yr"):
            parts = []
            offset = 0.0
            for r in run_list:
                arr = r["ts"][k]
                parts.append(arr + offset)
                offset += float(arr[-1])
            out[k] = np.concatenate(parts)
        else:
            out[k] = np.concatenate([r["ts"][k] for r in run_list])
    return out


def classify_outcome(atl_end: float, j_end: int) -> str:
    if atl_end >= 9.0 and j_end >= 31:
        return "restored"
    if atl_end <= 5.5 or j_end <= 28:
        return "collapsed"
    return "intermediate"


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    ctrl = dict(np.load(DATA_DIR / "ctrl_065_4x_stitched.npz"))
    pi_on = dict(np.load(DATA_DIR / "ctrl_065_pi_on.npz"))
    pi_off = dict(np.load(DATA_DIR / "ctrl_065_pi_off.npz"))
    runs = load_all_runs(DATA_DIR)

    # Build stitched multi-segment series where extensions exist
    full_ts: Dict[str, Dict[str, np.ndarray]] = {k: v["ts"] for k, v in runs.items()}
    chains = {
        "m_y450_srm8_800y": ["m_y450_srm8", "ext_y450_srm8_400_800"],
        "s_y450_co2drop_2000y": ["s_y450_co2drop", "ext_y450_co2drop_400_800", "ext_y450_co2drop_800_1200", "ext_y450_co2drop_1200_2000"],
        "m_y600_srm8_800y": ["m_y600_srm8", "ext_y600_srm8_400_800"],
        "s_y600_co2drop_1200y": ["s_y600_co2drop", "ext_y600_co2drop_400_800", "ext_y600_co2drop_800_1200"],
        "m_y750_srm12_800y": ["m_y750_srm12", "ext_y750_srm12_400_800"],
        "m_y900_srm12_800y": ["m_y900_srm12", "ext_y900_srm12_400_800"],
        "m_y900_srm16_800y": ["m_y900_srm16", "ext_y900_srm16_400_800"],
    }
    for out_k, parts in chains.items():
        if all(p in runs for p in parts):
            full_ts[out_k] = stitch_chain([runs[p] for p in parts])

    # ---------------- Figure 1: Control collapse + SRM & CO2-removal trajectories (nyear=96) ----------------
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.1), sharey=True)
    panels = [
        (450, "a. Early (t$_b$ = 450 yr, 7.74 Sv)", [
            ("m_y450_srm6", 450, "#d95f02", "-", "ΔF = −6 W/m² (400y)"),
            ("m_y450_srm8_800y", 450, "#1f78b4", "-", "ΔF = −8 W/m² (800y)"),
            ("m_y450_srm12", 450, "#6a3d9a", "-", "ΔF = −12 W/m² (400y)"),
            ("s_y450_co2drop_2000y", 450, "#2ca02c", "--", "CO₂→278 ppm (2000y)"),
            ("s_y450_pulse150_srm8", 450, "#e31a1c", ":", "150-yr pulse ΔF = −8"),
        ]),
        (750, "b. Mid (t$_b$ = 600–750 yr, 6.62–5.52 Sv)", [
            ("m_y600_srm8_800y", 600, "#1f78b4", "-.", "t$_b$=600, ΔF=−8 (800y)"),
            ("s_y600_co2drop_1200y", 600, "#1b9e77", "--", "t$_b$=600, CO₂→278 (1200y)"),
            ("m_y750_srm8", 750, "#ff7f00", "-", "t$_b$=750, ΔF=−8 (400y)"),
            ("m_y750_srm12_800y", 750, "#6a3d9a", "-", "t$_b$=750, ΔF=−12 (800y)"),
            ("s_y750_co2drop", 750, "#2ca02c", ":", "t$_b$=750, CO₂→278 (400y)"),
        ]),
        (900, "c. Late (t$_b$ = 900 yr, 4.41 Sv; committed)", [
            ("m_y900_srm12_800y", 900, "#ff7f00", "-", "ΔF = −12 W/m² (800y)"),
            ("m_y900_srm16_800y", 900, "#b2182b", "-", "ΔF = −16 W/m² (800y)"),
            ("s_y900_co2drop", 900, "#2ca02c", "--", "CO₂→278 ppm (400y)"),
        ]),
    ]
    for ax, (tb_ref, title, specs) in zip(axes, panels):
        ax.axhline(pi_on["atl_max"][-1], color="#1f4e79", ls="--", lw=1.0, alpha=0.8, label=f"PI ON y600 ({pi_on['atl_max'][-1]:.1f} Sv)")
        ax.axhline(pi_off["atl_max"][-1], color="#7f7f7f", ls=":", lw=1.1, alpha=0.9, label=f"PI OFF ({pi_off['atl_max'][-1]:.1f} Sv)")
        ax.plot(ctrl["yr"], ctrl["atl_max"], color="black", lw=2.1, label="4×CO₂ control (2.7 Sv)")
        ax.axvline(tb_ref, color="0.45", ls="-.", lw=0.9, alpha=0.65)
        for key, tb, col, ls, lbl in specs:
            if key in full_ts:
                ts = full_ts[key]
                end_v = float(ts["atl_max"][-1])
                ax.plot(ts["yr"] + tb, ts["atl_max"], color=col, ls=ls, lw=1.9, label=f"{lbl} → {end_v:.2f} Sv")
        ax.set_title(title, fontsize=10.3, fontweight="bold")
        ax.set_xlabel("Model year since 4×CO₂ onset")
        ax.set_xlim(0, 2500 if tb_ref == 450 else 1850)
        ax.set_ylim(0, 15.2)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=6.9, loc="best", frameon=True, framealpha=0.9)

    axes[0].set_ylabel("AMOC peak (Atl$_\\mathrm{max}$, Sv)")
    fig.suptitle("cGENIE (worbe2, scl_fwf = 0.65, nyear = 96): SRM vs. CO₂-removal commitment tests across branch dates", fontsize=11.8, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig1_amoc_trajectories.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 2: Phase diagram (nyear=96) + 59°N sea-ice latitude profile ----------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2), gridspec_kw={"width_ratios": [1.18, 1.0]})
    ext_map = {
        "m_y450_srm8": "ext_y450_srm8_400_800",
        "m_y600_srm8": "ext_y600_srm8_400_800",
        "m_y750_srm12": "ext_y750_srm12_400_800",
        "m_y900_srm12": "ext_y900_srm12_400_800",
        "m_y900_srm16": "ext_y900_srm16_400_800",
    }
    pts = []
    for name, r in runs.items():
        if r.get("group") != "main065":
            continue
        tb = int(r["params"]["t_b"])
        df = float(r["params"]["df_srm"])
        ext_k = ext_map.get(name)
        if ext_k and ext_k in runs:
            er = runs[ext_k]
            a_end, j_end, tag_yr = er["atl_end_last"], er["atl_jmax_end"], "800y"
        else:
            a_end, j_end, tag_yr = r["atl_end_last"], r["atl_jmax_end"], "400y"
        pts.append((tb, df, a_end, j_end, tag_yr, classify_outcome(a_end, j_end)))

    # Shade verified committed zone (nyear=96, 400-yr CO2-removal collapses)
    ax1.axvspan(675, 975, color="#fee0d2", alpha=0.35, zorder=0, label="Committed within 400y at nyear=96\n(CO₂→278 collapses to j=28 by yr 400)")
    ax1.axvspan(390, 675, color="#fff7bc", alpha=0.30, zorder=0, label="j=31 at yr 400 under CO₂→278\n(slow multi-century collapse: y600→1200y, y450→2000y)")

    marker_map = {
        "restored": ("o", "#1b7837", "Strong deep ON (≥9 Sv, j=31)"),
        "intermediate": ("s", "#e6ab02", "Weakened ON / intermediate (j=31)"),
        "collapsed": ("X", "#b2182b", "Collapsed / shallow-shifted (j≤28)"),
    }
    used = set()
    for tb, df, a_end, j_end, tag_yr, cls in pts:
        mk, col, lbl = marker_map[cls]
        ax1.scatter(tb, df, s=280, marker=mk, color=col, edgecolor="black", lw=1.0, zorder=4, label=(lbl if cls not in used else None))
        used.add(cls)
        dy = 15 if df > -14 else -24
        ax1.annotate(f"{a_end:.2f} Sv\nj={j_end} ({tag_yr})", (tb, df), xytext=(0, dy),
                     textcoords="offset points", ha="center", va="center", fontsize=6.7, fontweight="bold",
                     bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="0.7", alpha=0.9))

    ax1.axhline(-8.0, color="#1f4e79", ls="--", lw=1.3, label="100% 4×CO₂ RF offset (ΔF = −8.0 W m⁻²)")
    ax1.set_xlabel("Intervention branch year t$_b$ after 4×CO₂ onset")
    ax1.set_ylabel("SRM planetary SW forcing ΔF$_\\mathrm{SRM}$ (W m⁻²)")
    ax1.set_xlim(390, 975)
    ax1.set_ylim(-18.2, -4.4)
    ax1.set_title("a. Outcome phase diagram (fixed nyear = 96)", fontsize=10.6, fontweight="bold")
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=6.8, loc="lower left", frameon=True, framealpha=0.93)

    # Panel b: Atlantic sea-ice fraction latitude profile
    sic_path = DATA_DIR / "sea_ice_lat_profiles.json"
    if sic_path.exists():
        sic_prof = json.loads(sic_path.read_text())
        lats = sic_prof["lats"]
        style_map = {
            "PI_ON": ("#1f4e79", "--", 1.9, "PI ON y600 (12.95 Sv)"),
            "PI_OFF": ("#7f7f7f", ":", 1.9, "PI OFF (3.93 Sv)"),
            "ext_y450_srm8_400_800": ("#1b7837", "-", 2.0, "y450 ΔF=−8, 800y (10.30 Sv)"),
            "s_y750_srm12_dt2": ("#17becf", "-.", 2.0, "y750 ΔF=−12 dt/2, 800y (13.50 Sv)"),
            "ext_y750_srm12_400_800": ("#6a3d9a", "-", 2.0, "y750 ΔF=−12, 800y (7.80 Sv)"),
            "ext_y900_srm12_400_800": ("#d95f02", "--", 2.0, "y900 ΔF=−12, 800y (5.52 Sv)"),
            "ext_y900_srm16_400_800": ("#b2182b", "-", 2.3, "y900 ΔF=−16, 800y (4.97 Sv!)"),
        }
        for k, (col, ls, lw, lbl) in style_map.items():
            if k in sic_prof["profiles"]:
                ax2.plot(lats, sic_prof["profiles"][k], color=col, ls=ls, lw=lw, marker="o", ms=3.8, label=lbl)
        ax2.axvline(59.4, color="0.5", ls=":", lw=1.0)
        ax2.text(59.4, 0.96, "59°N\nconv.", ha="center", va="top", fontsize=7.5, color="0.3")
        ax2.set_xlabel("Atlantic latitude (°N)")
        ax2.set_ylabel("Zonal-mean Atlantic sea-ice fraction")
        ax2.set_title("b. Subpolar sea-ice encroachment sealing convection", fontsize=10.6, fontweight="bold")
        ax2.set_ylim(-0.03, 1.05)
        ax2.grid(alpha=0.25)
        ax2.legend(fontsize=7.0, loc="upper left", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_phase_and_seaice.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 3: Mechanisms time series (800-yr apples-to-apples) ----------------
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 8.2))
    show_keys = [
        ("m_y450_srm8_800y", 450, "#1b7837", "-", "y450 ΔF=−8 (800y, 10.30 Sv)"),
        ("m_y450_srm12", 450, "#1f78b4", "--", "y450 ΔF=−12 (400y)"),
        ("m_y750_srm8", 750, "#ff7f00", "-", "y750 ΔF=−8 (400y, collapsed)"),
        ("m_y750_srm12_800y", 750, "#6a3d9a", "-", "y750 ΔF=−12 (800y, j=28)"),
        ("m_y900_srm12_800y", 900, "#d95f02", "--", "y900 ΔF=−12 (800y, 5.52 Sv)"),
        ("m_y900_srm16_800y", 900, "#b2182b", "-", "y900 ΔF=−16 (800y, 4.97 Sv backfire)"),
    ]
    for key, tb, col, ls, lbl in show_keys:
        ts = full_ts.get(key)
        if ts is None:
            continue
        t = ts["yr"] + tb
        axes[0, 0].plot(t, ts["sat_nh"], color=col, ls=ls, lw=1.8, label=lbl)
        axes[0, 1].plot(t, ts["sic_area_nh"] / 1e12, color=col, ls=ls, lw=1.8, label=lbl)
        axes[1, 0].plot(t, -ts["hf_atl_wm2"], color=col, ls=ls, lw=1.8, label=lbl)
        axes[1, 1].plot(t, ts["s_atl_upper"] - ts["s_pac_upper"], color=col, ls=ls, lw=1.8, label=lbl)

    axes[0, 0].plot(ctrl["yr"], ctrl["sat_nh"], color="black", lw=1.8, label="4×CO₂ control")
    axes[0, 0].axhline(pi_on["sat_nh"][-1], color="#1f4e79", ls="--", lw=0.9)
    axes[0, 0].set_ylabel("NH mean air temp (°C)")
    axes[0, 0].set_title("a. NH air temperature & severe overcooling penalty", fontweight="bold")

    axes[0, 1].plot(ctrl["yr"], ctrl["sic_area_nh"] / 1e12, color="black", lw=1.8)
    axes[0, 1].axhline(pi_on["sic_area_nh"][-1] / 1e12, color="#1f4e79", ls="--", lw=0.9)
    axes[0, 1].set_ylabel("NH sea-ice area (10⁶ km²)")
    axes[0, 1].set_title("b. NH sea-ice area (discrete cell-freezing jumps)", fontweight="bold")

    axes[1, 0].plot(ctrl["yr"], -ctrl["hf_atl_wm2"], color="black", lw=1.8)
    axes[1, 0].axhline(-pi_on["hf_atl_wm2"][-1], color="#1f4e79", ls="--", lw=0.9)
    axes[1, 0].set_ylabel("Atlantic net heat loss to atm (W m⁻²)")
    axes[1, 0].set_title("c. Ocean-to-atmosphere heat loss (−fx0neto)", fontweight="bold")
    axes[1, 0].set_xlabel("Model year since 4×CO₂ onset")

    axes[1, 1].plot(ctrl["yr"], ctrl["s_atl_upper"] - ctrl["s_pac_upper"], color="black", lw=1.8)
    axes[1, 1].axhline(pi_on["s_atl_upper"][-1] - pi_on["s_pac_upper"][-1], color="#1f4e79", ls="--", lw=0.9)
    axes[1, 1].set_ylabel("Upper Atl − Pac salinity (psu)")
    axes[1, 1].set_title("d. Inter-basin upper-ocean salinity contrast", fontweight="bold")
    axes[1, 1].set_xlabel("Model year since 4×CO₂ onset")

    for ax in axes.flat:
        ax.grid(alpha=0.25)
    axes[0, 0].legend(fontsize=6.7, loc="best", frameon=True, framealpha=0.9)
    fig.suptitle("Feedback competition (nyear = 96): surface cooling vs. sea-ice shielding vs. Atlantic salinity", fontsize=12.0, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(FIG_DIR / "fig3_mechanisms.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 4: Timestep sensitivity at year 750 (nyear = 96 vs 192 vs 384) ----------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.0))
    dt_pairs = [
        ("s_y750_co2drop", "s_y750_co2drop_dt2", "#2ca02c", "CO₂→278 ppm"),
        ("m_y750_srm8", "s_y750_srm8_dt2", "#ff7f00", "ΔF = −8 W/m²"),
        ("m_y750_srm12_800y", "s_y750_srm12_dt2", "#6a3d9a", "ΔF = −12 W/m² (800y)"),
    ]
    for k96, k192, col, lbl in dt_pairs:
        if k96 in full_ts:
            t96 = full_ts[k96]
            ax1.plot(t96["yr"], t96["atl_max"], color=col, ls="--", lw=1.8, alpha=0.85,
                     label=f"{lbl}, nyear=96 → {t96['atl_max'][-1]:.2f} Sv (j={int(t96['atl_jmax'][-1])})")
        if k192 in full_ts:
            t192 = full_ts[k192]
            ax1.plot(t192["yr"], t192["atl_max"], color=col, ls="-", lw=2.2,
                     label=f"{lbl}, nyear=192 → {t192['atl_max'][-1]:.2f} Sv (j={int(t192['atl_jmax'][-1])})")
    # Also show 4xCO2 control from y750 at dt vs dt/2
    mask = (ctrl["yr"] >= 750) & (ctrl["yr"] <= 1150)
    ax1.plot(ctrl["yr"][mask] - 750.0, ctrl["atl_max"][mask], color="black", ls="--", lw=1.7,
             label=f"4×CO₂ control, nyear=96 → {ctrl['atl_max'][mask][-1]:.2f} Sv")
    if "diag_y750_4xctrl_dt2" in full_ts:
        tctrl2 = full_ts["diag_y750_4xctrl_dt2"]
        ax1.plot(tctrl2["yr"], tctrl2["atl_max"], color="black", ls="-", lw=2.1,
                 label=f"4×CO₂ control, nyear=192 → {tctrl2['atl_max'][-1]:.2f} Sv")
    ax1.set_xlabel("Years after year-750 branch")
    ax1.set_ylabel("AMOC peak (Atl$_\\mathrm{max}$, Sv)")
    ax1.set_title("a. Year-750 branches flip qualitatively at halved timestep", fontsize=10.5, fontweight="bold")
    ax1.set_ylim(2.5, 14.5)
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=6.8, loc="lower right", frameon=True, framealpha=0.94)

    # Panel b: Atlantic freshwater flux fw_atl_sv across nyear = 96, 192, 384
    if "s_y750_co2drop" in full_ts and "s_y750_co2drop_dt2" in full_ts:
        ax2.plot(full_ts["s_y750_co2drop"]["yr"], full_ts["s_y750_co2drop"]["fw_atl_sv"], color="#2ca02c", ls="--", lw=1.9, label="CO₂→278, nyear=96 (dt = 3.80 d)")
        ax2.plot(full_ts["s_y750_co2drop_dt2"]["yr"], full_ts["s_y750_co2drop_dt2"]["fw_atl_sv"], color="#2ca02c", ls="-", lw=2.2, label="CO₂→278, nyear=192 (dt = 1.90 d)")
    if "diag_y750_co2drop_dt4_30y" in full_ts:
        td4 = full_ts["diag_y750_co2drop_dt4_30y"]
        ax2.plot(td4["yr"], td4["fw_atl_sv"], color="#00441b", ls="-", lw=2.5, marker="o", ms=5, label="CO₂→278, nyear=384 (dt = 0.95 d)")
    if "m_y750_srm12_800y" in full_ts and "s_y750_srm12_dt2" in full_ts:
        ax2.plot(full_ts["m_y750_srm12_800y"]["yr"][:40], full_ts["m_y750_srm12_800y"]["fw_atl_sv"][:40], color="#6a3d9a", ls="--", lw=1.7, label="ΔF=−12, nyear=96")
        ax2.plot(full_ts["s_y750_srm12_dt2"]["yr"][:40], full_ts["s_y750_srm12_dt2"]["fw_atl_sv"][:40], color="#6a3d9a", ls="-", lw=2.0, label="ΔF=−12, nyear=192")
    ax2.plot(ctrl["yr"][mask] - 750.0, ctrl["fw_atl_sv"][mask], color="black", ls="--", lw=1.6, label="4×CO₂ control, nyear=96")
    if "diag_y750_4xctrl_dt2" in full_ts:
        ax2.plot(full_ts["diag_y750_4xctrl_dt2"]["yr"], full_ts["diag_y750_4xctrl_dt2"]["fw_atl_sv"], color="black", ls="-", lw=1.9, label="4×CO₂ control, nyear=192")
    ax2.set_xlabel("Years after year-750 branch")
    ax2.set_ylabel("Atlantic net freshwater flux FW$_\\mathrm{atl}$ (Sv, P−E+R+adj)")
    ax2.set_title("b. Immediate −0.029 Sv Atlantic drying at dt/2 (−0.051 Sv at dt/4)", fontsize=10.5, fontweight="bold")
    ax2.set_ylim(-0.145, -0.043)
    ax2.grid(alpha=0.25)
    ax2.legend(fontsize=6.6, loc="lower right", ncol=2, frameon=True, framealpha=0.94)

    fig.suptitle("Timestep non-convergence in cGENIE (flag_ents = .false.): EMBM precipitation splitting shifts FW$_\\mathrm{atl}$", fontsize=11.6, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig4_timestep_sensitivity.png", dpi=180)
    plt.close(fig)

    # Save summary table JSON
    summary = []
    for name, r in sorted(runs.items()):
        item = {k: v for k, v in r.items() if k != "ts"}
        item["outcome"] = classify_outcome(r["atl_end_last"], r["atl_jmax_end"])
        summary.append(item)
    (DATA_DIR / "summary_metrics.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Analyzed {len(runs)} runs; wrote fig1..fig4 + summary_metrics.json")


if __name__ == "__main__":
    main()
