"""Offline analysis & figures for PC-016008 (cGENIE worbe2, scl_fwf=0.65 & 0.60 sensitivity)."""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path("")
DATA_DIR = REPO / "submission" / "PC-016008" / "data"
FIG_DIR = REPO / "submission" / "PC-016008" / "figures"
sys.path.insert(0, str(REPO / "submission" / "PC-016008" / "scripts"))
import cgenie_io as cg


def load_all_runs(data_dir: Path) -> Dict[str, Dict]:
    runs: Dict[str, Dict] = {}
    for jf in sorted(data_dir.glob("*.json")):
        if jf.name.startswith("batch_") or jf.name in ("ctrl065_snapshots.json", "summary_metrics.json", "sea_ice_lat_profiles.json"):
            continue
        meta = json.loads(jf.read_text())
        if meta.get("rc") != 0:
            continue
        npz_path = data_dir / f"{meta['name']}.npz"
        if npz_path.exists():
            meta["ts"] = dict(np.load(npz_path))
            runs[meta["name"]] = meta
    return runs


def stitch_pair(r1: Dict, r2: Dict) -> Dict[str, np.ndarray]:
    out = {}
    for k in r1["ts"]:
        if k == "basin_area_m2":
            out[k] = r1["ts"][k]
        elif k.endswith("yr"):
            out[k] = np.concatenate([r1["ts"][k], r2["ts"][k] + r1["ts"][k][-1]])
        else:
            out[k] = np.concatenate([r1["ts"][k], r2["ts"][k]])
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

    # Build stitched 800-yr series where extensions exist
    full_ts: Dict[str, Dict[str, np.ndarray]] = {k: v["ts"] for k, v in runs.items()}
    if "m_y750_srm12" in runs and "ext_y750_srm12_400_800" in runs:
        full_ts["m_y750_srm12_800y"] = stitch_pair(runs["m_y750_srm12"], runs["ext_y750_srm12_400_800"])
    if "m_y900_srm16" in runs and "ext_y900_srm16_400_800" in runs:
        full_ts["m_y900_srm16_800y"] = stitch_pair(runs["m_y900_srm16"], runs["ext_y900_srm16_400_800"])

    # ---------------- Figure 1: Control collapse + SRM trajectories (3 panels) ----------------
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.9), sharey=True)
    panels = [
        (450, "a. Early collapse (t$_b$ = 450 yr, 7.74 Sv)", [
            ("m_y450_srm6", "#d95f02", "-", "ΔF = −6 W/m²"),
            ("m_y450_srm8", "#1f78b4", "-", "ΔF = −8 W/m² (100% offset)"),
            ("m_y450_srm12", "#6a3d9a", "-", "ΔF = −12 W/m² (150% offset)"),
            ("s_y450_pulse150_srm8", "#e31a1c", "--", "150-yr pulse ΔF = −8"),
            ("s_y450_ramp50_srm8", "#33a02c", ":", "50-yr ramp ΔF = −8"),
        ]),
        (750, "b. Mid-collapse (t$_b$ = 600–750 yr, 6.62–5.52 Sv)", [
            ("m_y600_srm8", "#1f78b4", "-.", "t$_b$=600, ΔF = −8 W/m²"),
            ("m_y750_srm8", "#ff7f00", "-", "t$_b$=750, ΔF = −8 W/m²"),
            ("m_y750_srm12_800y", "#6a3d9a", "-", "t$_b$=750, ΔF = −12 (800 yr)"),
            ("s_y750_co2drop", "#2ca02c", "--", "t$_b$=750, CO₂→278 ppm"),
            ("s_y750_srm12_dt2", "#111111", ":", "t$_b$=750, ΔF=−12 (dt/2)"),
        ]),
        (900, "c. Late collapse (t$_b$ = 900 yr, 4.41 Sv)", [
            ("m_y900_srm12", "#ff7f00", "-", "ΔF = −12 W/m² (150% offset)"),
            ("m_y900_srm16_800y", "#b2182b", "-", "ΔF = −16 W/m² (200%, 800 yr)"),
        ]),
    ]
    for ax, (tb_ref, title, specs) in zip(axes, panels):
        ax.axhline(pi_on["atl_max"][-1], color="#1f4e79", ls="--", lw=1.0, alpha=0.8, label=f"PI ON ({pi_on['atl_max'][-1]:.1f} Sv)")
        ax.axhline(pi_off["atl_max"][-1], color="#7f7f7f", ls=":", lw=1.1, alpha=0.9, label=f"PI OFF ({pi_off['atl_max'][-1]:.1f} Sv)")
        ax.plot(ctrl["yr"], ctrl["atl_max"], color="black", lw=2.1, label="4×CO₂ control (2.7 Sv)")
        ax.axvline(tb_ref, color="0.45", ls="-.", lw=0.9, alpha=0.65)
        for key, col, ls, lbl in specs:
            if key in full_ts:
                ts = full_ts[key]
                tb = 600 if key == "m_y600_srm8" else tb_ref
                end_v = float(np.mean(ts["atl_max"][-min(10, len(ts["atl_max"])):]))
                ax.plot(ts["yr"] + tb, ts["atl_max"], color=col, ls=ls, lw=1.9, label=f"{lbl} → {end_v:.1f} Sv")
            elif key in runs:
                ts = runs[key]["ts"]
                tb = int(runs[key]["params"].get("t_b", tb_ref))
                end_v = runs[key]["atl_end_100y"]
                ax.plot(ts["yr"] + tb, ts["atl_max"], color=col, ls=ls, lw=1.9, label=f"{lbl} → {end_v:.1f} Sv")
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_xlabel("Model year since 4×CO₂ onset")
        ax.set_xlim(0, 1720)
        ax.set_ylim(0, 15.2)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=7.0, loc="best", frameon=True, framealpha=0.9)

    axes[0].set_ylabel("AMOC peak (Atl$_\\mathrm{max}$, Sv)")
    fig.suptitle("cGENIE (worbe2, scl_fwf = 0.65): Post-onset solar dimming against a committed 4×CO₂ AMOC collapse", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(FIG_DIR / "fig1_amoc_trajectories.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 2: Phase diagram + 59°N sea-ice latitude profile ----------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.1), gridspec_kw={"width_ratios": [1.15, 1.0]})
    pts = []
    for name, r in runs.items():
        if r.get("group") != "main065":
            continue
        tb = int(r["params"]["t_b"])
        df = float(r["params"]["df_srm"])
        # Use 800-yr extension end state where available!
        if name == "m_y750_srm12" and "ext_y750_srm12_400_800" in runs:
            er = runs["ext_y750_srm12_400_800"]
            a_end, j_end, tag_yr = er["atl_end_100y"], er["atl_jmax_end"], "800y"
        elif name == "m_y900_srm16" and "ext_y900_srm16_400_800" in runs:
            er = runs["ext_y900_srm16_400_800"]
            a_end, j_end, tag_yr = er["atl_end_100y"], er["atl_jmax_end"], "800y"
        else:
            a_end, j_end, tag_yr = r["atl_end_100y"], r["atl_jmax_end"], "400y"
        pts.append((tb, df, a_end, j_end, tag_yr, classify_outcome(a_end, j_end)))

    marker_map = {
        "restored": ("o", "#1b7837", "Restored (≥9 Sv, j=31)"),
        "intermediate": ("s", "#e6ab02", "Shallow-shifted / partial"),
        "collapsed": ("X", "#b2182b", "Collapsed / re-collapsed (≤5.5 Sv or j≤28)"),
    }
    used = set()
    for tb, df, a_end, j_end, tag_yr, cls in pts:
        mk, col, lbl = marker_map[cls]
        ax1.scatter(tb, df, s=300, marker=mk, color=col, edgecolor="black", lw=1.0, zorder=4, label=(lbl if cls not in used else None))
        used.add(cls)
        ax1.annotate(f"{a_end:.1f} Sv\nj={j_end} ({tag_yr})", (tb, df), xytext=(0, 14 if df > -14 else -24),
                     textcoords="offset points", ha="center", va="center", fontsize=6.8, fontweight="bold",
                     bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="0.7", alpha=0.88))

    ax1.axhline(-8.0, color="#1f4e79", ls="--", lw=1.4, label="100% 4×CO₂ RF offset (ΔF = −8.0 W m⁻²)")
    ax1.set_xlabel("Intervention branch year t$_b$ after 4×CO₂ onset")
    ax1.set_ylabel("SRM planetary SW forcing ΔF$_\\mathrm{SRM}$ (W m⁻²)")
    ax1.set_xlim(390, 970)
    ax1.set_ylim(-18.2, -4.5)
    ax1.set_title("a. Recovery vs. re-collapse phase diagram", fontsize=10.8, fontweight="bold")
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=7.3, loc="lower left", frameon=True, framealpha=0.92)

    # Panel b: Atlantic sea-ice fraction latitude profile (loaded from sea_ice_lat_profiles.json)
    sic_path = DATA_DIR / "sea_ice_lat_profiles.json"
    if sic_path.exists():
        sic_prof = json.loads(sic_path.read_text())
        lats = sic_prof["lats"]
        style_map = {
            "PI_ON": ("#1f4e79", "--", 2.0, "PI ON (13.0 Sv)"),
            "PI_OFF": ("#7f7f7f", ":", 2.0, "PI OFF (3.9 Sv)"),
            "m_y450_srm8": ("#1b7837", "-", 2.0, "y450 ΔF=−8 (10.5 Sv)"),
            "m_y750_srm8": ("#ff7f00", "-", 1.8, "y750 ΔF=−8 (5.0 Sv)"),
            "ext_y750_srm12_400_800": ("#6a3d9a", "-", 2.1, "y750 ΔF=−12, 800y (7.8 Sv)"),
            "m_y900_srm12": ("#d95f02", "--", 1.8, "y900 ΔF=−12 (5.2 Sv)"),
            "ext_y900_srm16_400_800": ("#b2182b", "-", 2.3, "y900 ΔF=−16, 800y (5.0 Sv!)"),
        }
        for k, (col, ls, lw, lbl) in style_map.items():
            if k in sic_prof["profiles"]:
                ax2.plot(lats, sic_prof["profiles"][k], color=col, ls=ls, lw=lw, marker="o", ms=3.8, label=lbl)
        ax2.axvline(59.4, color="0.5", ls=":", lw=1.0)
        ax2.text(59.4, 0.96, "59°N\nconv.", ha="center", va="top", fontsize=7.5, color="0.3")
        ax2.set_xlabel("Atlantic latitude (°N)")
        ax2.set_ylabel("Zonal-mean Atlantic sea-ice fraction")
        ax2.set_title("b. Subpolar sea-ice encroachment sealing convection", fontsize=10.8, fontweight="bold")
        ax2.set_ylim(-0.03, 1.05)
        ax2.grid(alpha=0.25)
        ax2.legend(fontsize=7.3, loc="upper left", frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_phase_and_seaice.png", dpi=180)
    plt.close(fig)

    # ---------------- Figure 3: Mechanisms time series ----------------
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.1))
    show_keys = [
        ("m_y450_srm8", 450, "#1b7837", "-", "y450 ΔF=−8 (restored)"),
        ("m_y450_srm12", 450, "#1f78b4", "--", "y450 ΔF=−12 (over-restored)"),
        ("m_y750_srm8", 750, "#ff7f00", "-", "y750 ΔF=−8 (collapsed)"),
        ("m_y750_srm12_800y", 750, "#6a3d9a", "-", "y750 ΔF=−12 (800y, j=28)"),
        ("m_y900_srm12", 900, "#d95f02", "--", "y900 ΔF=−12 (collapsed)"),
        ("m_y900_srm16_800y", 900, "#b2182b", "-", "y900 ΔF=−16 (800y, backfired!)"),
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
    axes[0, 0].legend(fontsize=6.8, loc="best", frameon=True, framealpha=0.9)
    fig.suptitle("Feedback competition: surface cooling vs. sea-ice shielding vs. Atlantic salinity", fontsize=12.2, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(FIG_DIR / "fig3_mechanisms.png", dpi=180)
    plt.close(fig)

    # Save summary table JSON
    summary = []
    for name, r in sorted(runs.items()):
        item = {k: v for k, v in r.items() if k != "ts"}
        item["outcome"] = classify_outcome(r["atl_end_100y"], r["atl_jmax_end"])
        summary.append(item)
    (DATA_DIR / "summary_metrics.json").write_text(json.dumps(summary, indent=2))
    print(f"Analyzed {len(runs)} runs; wrote fig1..fig3 + summary_metrics.json")


if __name__ == "__main__":
    main()
