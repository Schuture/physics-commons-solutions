"""Offline analysis & figures for PC-016008 (timestep-converged finite-tau cGENIE worbe2, scl_fwf=0.88)."""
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
    skip = {
        "ctrl065_snapshots.json",
        "summary_metrics.json",
        "sea_ice_lat_profiles.json",
        "ft088_sea_ice_lat_profiles.json",
        "timestep_ablation.json",
    }
    for jf in sorted(data_dir.glob("*.json")):
        if jf.name.startswith("batch_") or jf.name in skip:
            continue
        meta = json.loads(jf.read_text())
        if meta.get("rc") != 0 or "atl_end_last" not in meta:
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
    if atl_end >= 9.0 and j_end >= 30:
        return "restored"
    if atl_end <= 5.5 or j_end <= 28:
        return "collapsed"
    return "intermediate"


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    ctrl96 = dict(np.load(DATA_DIR / "ft088_ctrl_4x_ny96.npz"))
    ctrl192 = dict(np.load(DATA_DIR / "ft088_ctrl_4x_ny192.npz"))
    runs = load_all_runs(DATA_DIR)

    full_ts: Dict[str, Dict[str, np.ndarray]] = {k: v["ts"] for k, v in runs.items()}
    chains = {
        "ft088_y750_srm16_800y": ["ft088_y750_srm16", "ft088_y750_srm16_ext400_800"],
        "ft088_y750_srm20_800y": ["ft088_y750_srm20", "ft088_y750_srm20_ext400_800"],
        "old_y900_srm12_800y": ["m_y900_srm12", "ext_y900_srm12_400_800"],
        "old_y900_srm16_800y": ["m_y900_srm16", "ext_y900_srm16_400_800"],
    }
    for out_k, parts in chains.items():
        if all(p in runs for p in parts):
            full_ts[out_k] = stitch_chain([runs[p] for p in parts])

    pi_on_v = runs["ft088_pi_on_ext400"]["atl_end_last"]
    pi_off_v = runs["ft088_pi_off"]["atl_end_last"]

    # ---------------- Figure 1: Timestep-converged control, commitment, and SRM trajectories ----------------
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.1), sharey=True)
    panels = [
        (300, "a. Control collapse & commitment (t$_b$ = 300–750 yr)", [
            ("ft088_y300_co2drop", 300, "#1b9e77", "--", "t$_b$=300 CO₂→278 (400y)"),
            ("ft088_y600_co2drop", 600, "#d95f02", "--", "t$_b$=600 CO₂→278 (400y)"),
            ("ft088_y750_co2drop", 750, "#e31a1c", "--", "t$_b$=750 CO₂→278 ny=96 (400y)"),
            ("ft088_y750_co2drop_dt2", 750, "#e31a1c", ":", "t$_b$=750 CO₂→278 ny=192 (400y)"),
        ]),
        (750, "b. Committed t$_b$ = 750 yr (4.75 Sv): SRM threshold", [
            ("ft088_y750_srm8", 750, "#ff7f00", "-", "ΔF = −8 W/m² (400y)"),
            ("ft088_y750_srm12", 750, "#1f78b4", "-", "ΔF = −12 W/m² (400y)"),
            ("ft088_y750_srm16_800y", 750, "#6a3d9a", "-", "ΔF = −16 W/m² (800y)"),
            ("ft088_y750_srm20_800y", 750, "#b2182b", "-", "ΔF = −20 W/m² (800y)"),
            ("ft088_y750_pulse200_srm16", 750, "#33a02c", ":", "200-yr pulse ΔF=−16→0"),
        ]),
        (900, "c. Earlier (y600) & deeper (y900) committed dates", [
            ("ft088_y600_co2drop", 600, "#2ca02c", "--", "t$_b$=600 CO₂→278 (400y)"),
            ("ft088_y600_srm12", 600, "#1f78b4", "-", "t$_b$=600 ΔF=−12 (400y)"),
            ("ft088_y900_srm16", 900, "#6a3d9a", "-", "t$_b$=900 ΔF=−16 (400y)"),
            ("ft088_y750_srm16_800y", 750, "#9e9ac8", "-.", "t$_b$=750 ΔF=−16 (ref)"),
        ]),
    ]
    for ax, (tb_ref, title, specs) in zip(axes, panels):
        ax.axhline(pi_on_v, color="#1f4e79", ls="--", lw=1.0, alpha=0.8, label=f"PI ON ({pi_on_v:.2f} Sv, j=31)")
        ax.axhline(pi_off_v, color="#7f7f7f", ls=":", lw=1.1, alpha=0.9, label=f"PI OFF ({pi_off_v:.2f} Sv, j=28)")
        ax.plot(ctrl96["yr"], ctrl96["atl_max"], color="black", lw=2.1, label="4×CO₂ control ny=96 (2.99 Sv)")
        if tb_ref == 300:
            ax.plot(ctrl192["yr"], ctrl192["atl_max"], color="0.45", ls="-.", lw=1.8, label="4×CO₂ control ny=192 (3.63 Sv)")
        ax.axvline(tb_ref, color="0.5", ls=":", lw=0.9, alpha=0.6)
        for key, tb, col, ls, lbl in specs:
            if key in full_ts:
                ts = full_ts[key]
                end_v = float(ts["atl_max"][-1])
                ax.plot(ts["yr"] + tb, ts["atl_max"], color=col, ls=ls, lw=1.9, label=f"{lbl} → {end_v:.2f} Sv")
        ax.set_title(title, fontsize=10.0, fontweight="bold")
        ax.set_xlabel("Model year since 4×CO₂ onset")
        ax.set_xlim(0, 1600)
        ax.set_ylim(1.5, 16.8)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=6.7, loc="best", frameon=True, framealpha=0.92)
    axes[0].set_ylabel("AMOC peak (Atl$_\\mathrm{max}$, Sv)")
    fig.suptitle("Timestep-converged cGENIE (worbe2, timepptn = 7.30 d, scl_fwf = 0.88): commitment & SRM restoration", fontsize=11.6, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig1_amoc_trajectories.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 2: Timestep-converged phase diagram + sea-ice latitude profiles ----------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.2), gridspec_kw={"width_ratios": [1.18, 1.0]})
    pts = [
        (600, -12.0, runs["ft088_y600_srm12"]["atl_end_last"], runs["ft088_y600_srm12"]["atl_jmax_end"], "400y"),
        (750, -8.0, runs["ft088_y750_srm8"]["atl_end_last"], runs["ft088_y750_srm8"]["atl_jmax_end"], "400y"),
        (750, -12.0, runs["ft088_y750_srm12"]["atl_end_last"], runs["ft088_y750_srm12"]["atl_jmax_end"], "400y"),
        (750, -16.0, runs["ft088_y750_srm16_ext400_800"]["atl_end_last"], runs["ft088_y750_srm16_ext400_800"]["atl_jmax_end"], "800y"),
        (750, -20.0, runs["ft088_y750_srm20_ext400_800"]["atl_end_last"], runs["ft088_y750_srm20_ext400_800"]["atl_jmax_end"], "800y"),
        (900, -16.0, runs["ft088_y900_srm16"]["atl_end_last"], runs["ft088_y900_srm16"]["atl_jmax_end"], "400y"),
    ]
    ax1.axvspan(520, 960, color="#fee0d2", alpha=0.38, zorder=0, label="Verified committed zone\n(CO₂→278 collapses to j=28 by yr 400)")
    ax1.axvspan(260, 520, color="#e5f5e0", alpha=0.35, zorder=0, label="Pre-committed (t$_b$=300: CO₂→278 holds j=31)")
    marker_map = {
        "restored": ("o", "#1b7837", "Restored strong ON (≥10 Sv)"),
        "intermediate": ("s", "#e6ab02", "Recovering / intermediate (j=31)"),
        "collapsed": ("X", "#b2182b", "Collapsed (j=28)"),
    }
    used = set()
    for tb, df, a_end, j_end, tag in pts:
        cls = classify_outcome(a_end, j_end)
        mk, col, lbl = marker_map[cls]
        ax1.scatter(tb, df, s=280, marker=mk, color=col, edgecolor="black", lw=1.0, zorder=4, label=(lbl if cls not in used else None))
        used.add(cls)
        dy = 17 if df > -18 else -22
        ax1.annotate(f"{a_end:.2f} Sv\nj={j_end} ({tag})", (tb, df), xytext=(0, dy),
                     textcoords="offset points", ha="center", va="center", fontsize=6.9, fontweight="bold",
                     bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="0.7", alpha=0.92))
    ax1.axhline(-8.0, color="#1f4e79", ls="--", lw=1.3, label="100% 4×CO₂ RF offset (−8.0 W m⁻²)")
    ax1.axhline(-16.0, color="#6a3d9a", ls=":", lw=1.3, label="200% 4×CO₂ RF offset (−16.0 W m⁻²)")
    ax1.set_xlabel("Intervention branch year t$_b$ after 4×CO₂ onset")
    ax1.set_ylabel("SRM planetary SW forcing ΔF$_\\mathrm{SRM}$ (W m⁻²)")
    ax1.set_xlim(260, 960)
    ax1.set_ylim(-22.5, -5.5)
    ax1.set_title("a. Restoration phase diagram (timepptn = 7.30 d, scl_fwf = 0.88)", fontsize=10.2, fontweight="bold")
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=6.8, loc="lower left", frameon=True, framealpha=0.93, markerscale=0.55)

    sic_path = DATA_DIR / "ft088_sea_ice_lat_profiles.json"
    if sic_path.exists():
        sic_prof = json.loads(sic_path.read_text())
        lats = sic_prof["lats"]
        style_map = {
            "PI_ON_base": ("#1f4e79", "--", 1.8, "PI ON base (11.6 Sv)"),
            "ctrl_y750": ("black", ":", 1.8, "4×CO₂ y750 start (4.75 Sv)"),
            "ft088_y750_srm12": ("#1f78b4", "-", 1.9, "y750 ΔF=−12, 400y (5.04 Sv)"),
            "ft088_y750_srm16_ext400_800": ("#6a3d9a", "-", 2.0, "y750 ΔF=−16, 800y (12.43 Sv)"),
            "ft088_y750_srm20_ext400_800": ("#b2182b", "-", 2.2, "y750 ΔF=−20, 800y (14.37 Sv)"),
            "ft088_y900_srm16": ("#d95f02", "-.", 1.9, "y900 ΔF=−16, 400y (6.99 Sv)"),
        }
        for k, (col, ls, lw, lbl) in style_map.items():
            if k in sic_prof["profiles"]:
                ax2.plot(lats, sic_prof["profiles"][k], color=col, ls=ls, lw=lw, marker="o", ms=4.0, label=lbl)
        ax2.axvline(59.4, color="0.5", ls=":", lw=1.0)
        ax2.text(59.4, 0.94, "59.4°N\n(j=34)", ha="center", va="top", fontsize=7.5, color="0.3")
        ax2.set_xlabel("Atlantic latitude (°N)")
        ax2.set_ylabel("Zonal-mean Atlantic sea-ice fraction")
        ax2.set_title("b. Subpolar sea-ice profiles (59.4°N ≤ 20% even at −20 W m⁻²)", fontsize=10.1, fontweight="bold")
        ax2.set_ylim(-0.03, 1.05)
        ax2.grid(alpha=0.25)
        ax2.legend(fontsize=7.0, loc="upper left", frameon=True, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_phase_and_seaice.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 3: Causal test of sea-ice shielding vs deep-Atlantic thermal relaxation ----------------
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.2))
    s20 = full_ts["ft088_y750_srm20_800y"]
    s20_ni = full_ts["ft088_y750_srm20_nosubice"]
    s16 = full_ts["ft088_y750_srm16_800y"]
    s12 = full_ts["ft088_y750_srm12"]

    # Panel a: AMOC overshoot & relaxation with vs without subpolar sea ice (j<=35)
    axes[0, 0].plot(s20["yr"], s20["atl_max"], color="#b2182b", lw=2.2, label="ΔF=−20 W/m² interactive ice (pk 16.05→12.73→14.37 Sv)")
    axes[0, 0].plot(s20_ni["yr"], s20_ni["atl_max"], color="#e66101", ls="--", lw=2.2, label="ΔF=−20 W/m² NO subpolar ice j≤35 (pk 13.66→11.30 Sv)")
    axes[0, 0].plot(s16["yr"], s16["atl_max"], color="#6a3d9a", lw=2.0, label="ΔF=−16 W/m² interactive ice (10.79→12.43 Sv)")
    axes[0, 0].plot(s12["yr"], s12["atl_max"], color="#1f78b4", ls=":", lw=1.8, label="ΔF=−12 W/m² (5.04 Sv, collapsed)")
    axes[0, 0].set_ylabel("AMOC peak (Sv)")
    axes[0, 0].set_title("a. Causal ablation: post-peak fall persists with zero subpolar ice", fontsize=10.0, fontweight="bold")
    axes[0, 0].legend(fontsize=6.9, loc="best", frameon=True)

    # Panel b: Deep Atlantic temperature (driver of post-peak relaxation!)
    axes[0, 1].plot(s20["yr"], s20["t_atl_deep"], color="#b2182b", lw=2.2, label="ΔF=−20 interactive ice")
    axes[0, 1].plot(s20_ni["yr"], s20_ni["t_atl_deep"], color="#e66101", ls="--", lw=2.2, label="ΔF=−20 no subpolar ice (j≤35)")
    axes[0, 1].plot(s16["yr"], s16["t_atl_deep"], color="#6a3d9a", lw=2.0, label="ΔF=−16 interactive ice")
    axes[0, 1].plot(s12["yr"], s12["t_atl_deep"], color="#1f78b4", ls=":", lw=1.8, label="ΔF=−12")
    axes[0, 1].set_ylabel("Deep Atlantic mean temp (°C)")
    axes[0, 1].set_title("b. Deep Atlantic cooling relaxes transient vertical overshoot", fontsize=10.0, fontweight="bold")
    axes[0, 1].legend(fontsize=7.2, loc="best", frameon=True)

    # Panel c: NH sea-ice area & NH SAT
    axes[1, 0].plot(s20["yr"], s20["sic_area_nh"] / 1e12, color="#b2182b", lw=2.2, label="ΔF=−20 interactive ice")
    axes[1, 0].plot(s20_ni["yr"], s20_ni["sic_area_nh"] / 1e12, color="#e66101", ls="--", lw=2.2, label="ΔF=−20 no subpolar ice (j≤35)")
    axes[1, 0].plot(s16["yr"], s16["sic_area_nh"] / 1e12, color="#6a3d9a", lw=2.0, label="ΔF=−16 interactive ice")
    axes[1, 0].plot(s12["yr"], s12["sic_area_nh"] / 1e12, color="#1f78b4", ls=":", lw=1.8, label="ΔF=−12")
    axes[1, 0].set_ylabel("NH sea-ice area (10⁶ km²)")
    axes[1, 0].set_xlabel("Years after year-750 branch")
    axes[1, 0].set_title("c. NH sea-ice area is nearly flat during yr 200–400 AMOC fall", fontsize=10.0, fontweight="bold")
    axes[1, 0].legend(fontsize=7.2, loc="best", frameon=True)

    # Panel d: Re-analysis of archived non-converged y900 (-12 vs -16 W/m2)
    o12 = full_ts["old_y900_srm12_800y"]
    o16 = full_ts["old_y900_srm16_800y"]
    ax_d = axes[1, 1]
    ax_d2 = ax_d.twinx()
    l1, = ax_d.plot(o16["yr"], o16["atl_max"], color="#b2182b", lw=2.1, label="Old ny=96 y900 −16 AMOC (Sv)")
    l2, = ax_d.plot(o12["yr"], o12["atl_max"], color="#d95f02", ls="--", lw=1.8, label="Old ny=96 y900 −12 AMOC (Sv)")
    l3, = ax_d2.plot(o16["yr"], o16["t_atl_deep"], color="#3182bd", ls="-.", lw=1.7, label="Old −16 T_atl_deep (°C)")
    ax_d.axvspan(180, 520, color="#deebf7", alpha=0.35, label="yr 180–520: 70% drop, ice flat")
    ax_d.axvline(560, color="0.3", ls=":", lw=1.2)
    ax_d.text(570, 6.7, "yr 560 cell\nfreeze", fontsize=7.2, color="0.25")
    ax_d.set_xlabel("Years after year-900 branch (archived scl_fwf=0.65)")
    ax_d.set_ylabel("AMOC peak (Sv)")
    ax_d2.set_ylabel("Deep Atlantic T (°C)", color="#3182bd")
    ax_d.set_title("d. Archived y900 −16 vs −12: deep cooling vs yr-560 cell step", fontsize=9.8, fontweight="bold")
    ax_d.legend(handles=[l1, l2, l3], fontsize=6.8, loc="upper right", frameon=True)

    for ax in axes.flat:
        ax.grid(alpha=0.25)
    fig.suptitle("Mechanistic test: deep-Atlantic thermal relaxation vs. sea-ice shielding", fontsize=11.8, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(FIG_DIR / "fig3_mechanisms.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 4: Timestep convergence — new finite-tau vs old stock flag_ents=.false. ----------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.2))
    pairs = [
        ("ft088_y750_co2drop", "ft088_y750_co2drop_dt2", "#2ca02c", "CO₂→278 ppm"),
        ("ft088_y750_srm8", "ft088_y750_srm8_dt2", "#ff7f00", "ΔF = −8 W/m²"),
        ("ft088_y750_srm12", "ft088_y750_srm12_dt2", "#1f78b4", "ΔF = −12 W/m²"),
        ("ft088_y750_srm16", "ft088_y750_srm16_dt2", "#6a3d9a", "ΔF = −16 W/m²"),
    ]
    for k96, k192, col, lbl in pairs:
        t96, t192 = full_ts[k96], full_ts[k192]
        ax1.plot(t96["yr"], t96["atl_max"], color=col, ls="--", lw=1.8,
                 label=f"{lbl} ny=96 → {t96['atl_max'][-1]:.2f} Sv (j={int(t96['atl_jmax'][-1])})")
        ax1.plot(t192["yr"], t192["atl_max"], color=col, ls="-", lw=2.2,
                 label=f"{lbl} ny=192 → {t192['atl_max'][-1]:.2f} Sv (j={int(t192['atl_jmax'][-1])})")
    ax1.set_xlabel("Years after year-750 branch")
    ax1.set_ylabel("AMOC peak (Atl$_\\mathrm{max}$, Sv)")
    ax1.set_title("a. Finite-τ (timepptn = 7.30 d): all 4 branches agree at dt vs dt/2", fontsize=10.2, fontweight="bold")
    ax1.set_ylim(2.5, 11.8)
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=6.7, loc="upper left", frameon=True, framealpha=0.93)

    # Panel b: FW_atl convergence across nyear = 96, 192, 384 (new vs old)
    ax2.plot(full_ts["ft088_y750_co2drop"]["yr"], full_ts["ft088_y750_co2drop"]["fw_atl_sv"], color="#1b7837", ls="--", lw=2.0, label="New finite-τ CO₂→278, ny=96")
    ax2.plot(full_ts["ft088_y750_co2drop_dt2"]["yr"], full_ts["ft088_y750_co2drop_dt2"]["fw_atl_sv"], color="#1b7837", ls="-", lw=2.2, label="New finite-τ CO₂→278, ny=192 (Δy400=−0.0033 Sv)")
    td4 = full_ts["ft088_y750_co2drop_dt4_30y"]
    ax2.plot(td4["yr"], td4["fw_atl_sv"], color="#00441b", marker="o", ms=5.0, lw=2.2, label="New finite-τ CO₂→278, ny=384 (O(dt) ratio 0.43)")
    ax2.plot(ctrl96["yr"][ctrl96["yr"] >= 750] - 750.0, ctrl96["fw_atl_sv"][ctrl96["yr"] >= 750], color="black", ls="--", lw=1.7, label="New 4×CO₂ control (y750+), ny=96")
    ax2.plot(ctrl192["yr"][ctrl192["yr"] >= 750] - 750.0, ctrl192["fw_atl_sv"][ctrl192["yr"] >= 750], color="black", ls="-", lw=1.9, label="New 4×CO₂ control (y750+), ny=192 (Δ=−0.0017 Sv)")
    # Contrast with old stock flag_ents=.false. non-convergence
    ax2.plot(full_ts["s_y750_co2drop"]["yr"], full_ts["s_y750_co2drop"]["fw_atl_sv"], color="#d73027", ls="--", lw=1.4, alpha=0.75, label="Old stock (τ=0) CO₂→278, ny=96")
    ax2.plot(full_ts["s_y750_co2drop_dt2"]["yr"], full_ts["s_y750_co2drop_dt2"]["fw_atl_sv"], color="#d73027", ls="-", lw=1.6, alpha=0.75, label="Old stock (τ=0) ny=192 (Δ=−0.029 Sv jump!)")
    ax2.plot(full_ts["diag_y750_co2drop_dt4_30y"]["yr"], full_ts["diag_y750_co2drop_dt4_30y"]["fw_atl_sv"], color="#7f0000", marker="s", ms=4.5, lw=1.8, alpha=0.8, label="Old stock (τ=0) ny=384 (−0.051 Sv!)")
    ax2.set_xlabel("Years after year-750 branch")
    ax2.set_ylabel("Atlantic net freshwater flux FW$_\\mathrm{atl}$ (Sv)")
    ax2.set_title("b. FW$_\\mathrm{atl}$ converges O(dt) with finite-τ vs. non-convergent stock τ=0", fontsize=10.1, fontweight="bold")
    ax2.set_ylim(-0.135, -0.040)
    ax2.grid(alpha=0.25)
    ax2.legend(fontsize=6.3, loc="lower right", frameon=True, framealpha=0.94)

    fig.suptitle("Timestep-convergence proof: finite-timescale precipitation eliminates the O(dt$^{1/2}$) flux jump", fontsize=11.6, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig4_timestep_sensitivity.png", dpi=180)
    plt.close(fig)

    summary = []
    for name, r in sorted(runs.items()):
        item = {k: v for k, v in r.items() if k != "ts"}
        item["outcome"] = classify_outcome(r["atl_end_last"], r["atl_jmax_end"])
        summary.append(item)
    (DATA_DIR / "summary_metrics.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Analyzed {len(runs)} runs; regenerated fig1..fig4 + summary_metrics.json")


if __name__ == "__main__":
    main()
