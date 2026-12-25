#!/usr/bin/env python3
"""Export clean CSV/JSON summaries and generate 4 publication-quality figures for PC-014909."""
from __future__ import annotations
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
TMP = ROOT / ".tmp" / "pc014909"
SUB = Path(__file__).resolve().parent
DATA = SUB / "data"
FIGS = SUB / "figures"
DATA.mkdir(parents=True, exist_ok=True)
FIGS.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


def load_if(p: Path):
    return json.loads(p.read_text()) if p.exists() else None


def main():
    vg_p = load_if(TMP / "validation_gates_pace.json")
    vg_n = load_if(TMP / "validation_gates_nqc.json")
    st_p = load_if(TMP / "exp_strain_pace.json")
    st_n = load_if(TMP / "exp_strain_nqc.json")
    gbs = load_if(TMP / "exp_gbs_pace.json")
    dis = load_if(TMP / "exp_disloc_pace.json")
    ref_p = load_if(TMP / "final_refine_pace.json") or []
    ref_n = load_if(TMP / "final_refine_nqc.json") or []

    # Copy compact JSONs into submission/PC-014909/data/
    for src, dst in [
        (TMP / "validation_gates_pace.json", DATA / "validation_gates_pace.json"),
        (TMP / "validation_gates_nqc.json", DATA / "validation_gates_nqc.json"),
        (TMP / "exp_strain_pace.json", DATA / "strain_pace.json"),
        (TMP / "exp_strain_nqc.json", DATA / "strain_nqc.json"),
        (TMP / "exp_gbs_pace.json", DATA / "gbs_pace.json"),
        (TMP / "exp_disloc_pace.json", DATA / "disloc_pace.json"),
        (TMP / "final_refine_pace.json", DATA / "refine_pace.json"),
        (TMP / "final_refine_nqc.json", DATA / "refine_nqc.json"),
    ]:
        if src.exists():
            dst.write_text(src.read_text())

    # Build master pathway CSV
    master_rows = []
    # Clean surfaces
    for pot, vg in [("pace", vg_p), ("nqc", vg_n)]:
        master_rows.append(dict(
            potential=pot, defect_class="clean", system="Fe(100)_4F->T1",
            E_ads_eV=vg["fe100"]["4x4_9L"]["E_ads_4F_eV"],
            E_sub_eV=vg["fe100"]["4x4_9L"]["E_ads_T1_eV"],
            h_fin_A=vg["fe100"]["4x4_9L"]["h_T1_A"],
            Ea_fwd_eV=vg["fe100"]["4x4_9L"]["neb_4F_T1"]["15"]["barrier_fwd_eV"],
            Ea_rev_eV=vg["fe100"]["4x4_9L"]["neb_4F_T1"]["15"]["barrier_rev_eV"],
            E_TS_eV=vg["fe100"]["4x4_9L"]["E_ads_4F_eV"] + vg["fe100"]["4x4_9L"]["neb_4F_T1"]["15"]["barrier_fwd_eV"],
            min_FeH_A=vg["fe100"]["4x4_9L"]["neb_4F_T1"]["15"]["saddle_env"]["min_FeH_A"],
            converged=vg["fe100"]["4x4_9L"]["neb_4F_T1"]["15"]["converged"],
        ))
        master_rows.append(dict(
            potential=pot, defect_class="clean", system="Fe(100)_T1->T2",
            E_ads_eV=vg["fe100"]["4x4_9L"]["E_ads_T1_eV"],
            E_sub_eV=vg["fe100"]["4x4_9L"]["E_ads_T2_eV"],
            h_fin_A=vg["fe100"]["4x4_9L"]["h_T2_A"],
            Ea_fwd_eV=vg["fe100"]["4x4_9L"]["neb_T1_T2"]["barrier_fwd_eV"],
            Ea_rev_eV=vg["fe100"]["4x4_9L"]["neb_T1_T2"]["barrier_rev_eV"],
            E_TS_eV=vg["fe100"]["4x4_9L"]["E_ads_T1_eV"] + vg["fe100"]["4x4_9L"]["neb_T1_T2"]["barrier_fwd_eV"],
            min_FeH_A=vg["fe100"]["4x4_9L"]["neb_T1_T2"]["saddle_env"]["min_FeH_A"],
            converged=vg["fe100"]["4x4_9L"]["neb_T1_T2"]["converged"],
        ))
        master_rows.append(dict(
            potential=pot, defect_class="clean", system="Fe(110)_3F->T2",
            E_ads_eV=vg["fe110"]["4x4_7L"]["E_ads_3F_eV"],
            E_sub_eV=vg["fe110"]["4x4_7L"]["E_ads_T2_eV"],
            h_fin_A=vg["fe110"]["4x4_7L"]["h_T2_A"],
            Ea_fwd_eV=vg["fe110"]["4x4_7L"]["neb_3F_T2"]["barrier_fwd_eV"],
            Ea_rev_eV=vg["fe110"]["4x4_7L"]["neb_3F_T2"]["barrier_rev_eV"],
            E_TS_eV=vg["fe110"]["4x4_7L"]["E_ads_3F_eV"] + vg["fe110"]["4x4_7L"]["neb_3F_T2"]["barrier_fwd_eV"],
            min_FeH_A=vg["fe110"]["4x4_7L"]["neb_3F_T2"]["saddle_env"]["min_FeH_A"],
            converged=vg["fe110"]["4x4_7L"]["neb_3F_T2"]["converged"],
        ))
        master_rows.append(dict(
            potential=pot, defect_class="clean", system="Fe(111)",
            E_ads_eV=vg["fe111"]["E_ads_min_eV"],
            E_sub_eV=vg["fe111"]["E_sub_eV"],
            h_fin_A=vg["fe111"]["h_sub_A"],
            Ea_fwd_eV=vg["fe111"]["neb_111"]["barrier_fwd_eV"],
            Ea_rev_eV=vg["fe111"]["neb_111"]["barrier_rev_eV"],
            E_TS_eV=vg["fe111"]["E_ads_min_eV"] + vg["fe111"]["neb_111"]["barrier_fwd_eV"],
            min_FeH_A=vg["fe111"]["neb_111"]["saddle_env"]["min_FeH_A"],
            converged=vg["fe111"]["neb_111"]["converged"],
        ))
    # Strained
    for pot, rows in [("pace", st_p), ("nqc", st_n)]:
        for r in rows:
            if r["surface"] == "100":
                master_rows.append(dict(
                    potential=pot, defect_class="strain_100", system=r["label"] + "_4F->T1",
                    E_ads_eV=r["E_ads_4F_eV"], E_sub_eV=r["E_T1_eV"], h_fin_A=r["h_T1_A"],
                    Ea_fwd_eV=r["Ea_4F_T1_eV"], Ea_rev_eV=r["Ea_rev_T1_4F_eV"],
                    E_TS_eV=r["E_ads_4F_eV"] + r["Ea_4F_T1_eV"],
                    min_FeH_A=r["saddle1_env"]["min_FeH_A"], converged=r["conv_1"],
                ))
            else:
                master_rows.append(dict(
                    potential=pot, defect_class="strain_110", system=r["label"] + "_3F->T2",
                    E_ads_eV=r["E_ads_3F_eV"], E_sub_eV=r["E_T2_eV"], h_fin_A=r["h_T2_A"],
                    Ea_fwd_eV=r["Ea_3F_T2_eV"], Ea_rev_eV=r["Ea_rev_T2_3F_eV"],
                    E_TS_eV=r["E_ads_3F_eV"] + r["Ea_3F_T2_eV"],
                    min_FeH_A=r["saddle_env"]["min_FeH_A"], converged=r["conv"],
                ))
    # GBs
    for gname, ginfo in (gbs or {}).items():
        dcls = "twin_GB" if "Sigma3" in gname else "HAGB"
        for p in ginfo.get("paths", []):
            master_rows.append(dict(
                potential="pace", defect_class=dcls, system=f"{gname}_r{p['site_rank']}",
                E_ads_eV=p["E_ads_eV"], E_sub_eV=p["E_sub_eV"], h_fin_A=p["h_fin_A"],
                Ea_fwd_eV=p["Ea_fwd_eV"], Ea_rev_eV=p["Ea_rev_eV"],
                E_TS_eV=p["E_TS_rel_H2_eV"], min_FeH_A=p["saddle_env"]["min_FeH_A"],
                converged=p["converged"],
            ))
    # Dislocations
    for dname, dinfo in (dis or {}).items():
        for reg in dinfo.get("regions", []):
            for p in reg.get("paths", []):
                master_rows.append(dict(
                    potential="pace", defect_class=f"disloc_{dinfo['surface']}",
                    system=f"{dname}_{p['region']}",
                    E_ads_eV=p["E_ads_eV"], E_sub_eV=p["E_sub_eV"], h_fin_A=p["h_fin_A"],
                    Ea_fwd_eV=p["Ea_fwd_eV"], Ea_rev_eV=p["Ea_rev_eV"],
                    E_TS_eV=p["E_TS_rel_H2_eV"], min_FeH_A=p["saddle_env"]["min_FeH_A"],
                    converged=p["converged"],
                ))

    csv_path = DATA / "master_pathways.csv"
    with csv_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(master_rows[0].keys()))
        w.writeheader()
        w.writerows(master_rows)

    # ---------------- FIG 1: Validation + Pure Strain ----------------
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
    ax = axes[0]
    refs = [
        ("Bulk T→T", 0.088, vg_p["bulk_h"]["4x4x4"]["neb_TT"]["15"]["barrier_fwd_eV"], vg_n["bulk_h"]["4x4x4"]["neb_TT"]["15"]["barrier_fwd_eV"]),
        ("Fe(100) 4F→T1*", 0.35, vg_p["fe100"]["4x4_9L"]["neb_4F_T1"]["15"]["barrier_fwd_eV"], vg_n["fe100"]["4x4_9L"]["neb_4F_T1"]["15"]["barrier_fwd_eV"]),
        ("Fe(100) T1→T2*", 0.355, vg_p["fe100"]["4x4_9L"]["neb_T1_T2"]["barrier_fwd_eV"], vg_n["fe100"]["4x4_9L"]["neb_T1_T2"]["barrier_fwd_eV"]),
        ("Fe(100) 4F→T2", 0.70, vg_p["fe100"]["4x4_9L"]["E_ads_T1_eV"] - vg_p["fe100"]["4x4_9L"]["E_ads_4F_eV"] + vg_p["fe100"]["4x4_9L"]["neb_T1_T2"]["barrier_fwd_eV"], vg_n["fe100"]["4x4_9L"]["E_ads_T1_eV"] - vg_n["fe100"]["4x4_9L"]["E_ads_4F_eV"] + vg_n["fe100"]["4x4_9L"]["neb_T1_T2"]["barrier_fwd_eV"]),
        ("Σ5(310) site 4", 0.80, vg_p["sigma5_310_fe100"]["site4_nebs"][0]["barrier_fwd_eV"], vg_n["sigma5_310_fe100"]["site4_nebs"][0]["barrier_fwd_eV"]),
        ("Fe(111) min", 0.91, vg_p["fe111"]["neb_111"]["barrier_fwd_eV"], vg_n["fe111"]["neb_111"]["barrier_fwd_eV"]),
        ("Fe(110) 3F→T2", 1.09, vg_p["fe110"]["4x4_7L"]["neb_3F_T2"]["barrier_fwd_eV"], vg_n["fe110"]["4x4_7L"]["neb_3F_T2"]["barrier_fwd_eV"]),
    ]
    xs = np.array([r[1] for r in refs])
    yp = np.array([r[2] for r in refs])
    yn = np.array([r[3] for r in refs])
    ax.plot([0, 1.25], [0, 1.25], "k--", lw=1.0, alpha=0.6, label="DFT 1:1 line")
    ax.scatter(xs, yp, s=55, c="#1f77b4", zorder=4, label="Fe-H_PACE (classical)")
    ax.scatter(xs, yn, s=45, c="#d62728", marker="^", zorder=5, label="Fe-H_NQC-PACE (300 K)")
    offsets = [(0.02, -0.055), (0.02, -0.07), (0.02, 0.04), (-0.25, 0.065), (-0.27, -0.085), (0.02, -0.055), (-0.29, 0.04)]
    for (lbl, x, y1, _), (dx, dy) in zip(refs, offsets):
        ax.annotate(lbl, (x, y1), xytext=(x + dx, y1 + dy), fontsize=7.3,
                    arrowprops=dict(arrowstyle="-", color="gray", lw=0.5) if abs(dx) > 0.1 else None)
    ax.set_xlabel("Published PBE DFT barrier (eV)")
    ax.set_ylabel("MLIP CI-NEB barrier (eV)")
    ax.set_title("(a) Validation Gates vs. PBE DFT (*T1 offset flagged)")
    ax.set_xlim(0.0, 1.22); ax.set_ylim(0.0, 1.22); ax.legend(loc="upper left")
    ax.grid(alpha=0.25)

    # (b) Pure strain baselines
    ax = axes[1]
    bi100_p = sorted([r for r in st_p if r["label"].startswith("Fe100_bi_")], key=lambda r: r["exx"])
    bi100_n = sorted([r for r in st_n if r["label"].startswith("Fe100_bi_")], key=lambda r: r["exx"])
    bi110_p = sorted([r for r in st_p if r["label"].startswith("Fe110_bi_")], key=lambda r: r["exx"])
    bi110_n = sorted([r for r in st_n if r["label"].startswith("Fe110_bi_")], key=lambda r: r["exx"])
    e_pct = [100 * r["exx"] for r in bi100_p]
    ax.plot(e_pct, [r["Ea_3F_T2_eV"] for r in bi110_p], "o-", c="#2ca02c", label="Fe(110) 3F→T2 biaxial (PACE)")
    ax.plot(e_pct, [r["Ea_3F_T2_eV"] for r in bi110_n], "^--", c="#2ca02c", alpha=0.65, ms=4.5, label="Fe(110) (NQC 300 K)")
    ax.plot(e_pct, [r["Ea_eff_tot_eV"] for r in bi100_p], "s-", c="#1f77b4", label="Fe(100) 4F→T2 total (PACE)")
    ax.plot(e_pct, [r["Ea_4F_T1_eV"] for r in bi100_p], "D-", c="#ff7f0e", label="Fe(100) 4F→T1 step 1 (PACE)")
    uni_p = sorted([r for r in st_p if r["label"].startswith("Fe100_uni_")], key=lambda r: r["exx"])
    eu = [100 * r["exx"] for r in uni_p]
    ax.plot(eu, [r["Ea_4F_T1_eV"] for r in uni_p], ":", c="#d62728", marker="v", ms=4.5, label="Fe(100) uni-x: x-bridge 4F→T1")
    ax.plot(eu, [r["Ea_eff_tot_eV"] for r in uni_p], ":", c="#9467bd", marker="x", ms=5, label="Fe(100) uni-x: x-bridge total")
    ax.axhline(0.2555, color="#ff7f0e", ls="-.", lw=0.6, alpha=0.4)
    ax.axhline(0.8411, color="#1f77b4", ls="-.", lw=0.6, alpha=0.4)
    ax.set_xlabel("Applied surface strain ε (%)")
    ax.set_ylabel("CI-NEB barrier (eV)")
    ax.set_title("(b) Pure Biaxial & Uniaxial Strain Baselines")
    ax.legend(loc="upper right", fontsize=6.9)
    ax.grid(alpha=0.25)
    fig.savefig(FIGS / "fig1_validation_and_strain.png")
    plt.close(fig)

    # ---------------- FIG 2: Sigma5 MEP + GB Character & Inclination ----------------
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.3))
    ax = axes[0]
    # Look up refined MEPs
    def get_row(lst, lbl):
        return next((r for r in lst if r["label"] == lbl), None)

    r_ok_p = get_row(ref_p, "Sigma5_310_psi0:open_kite")
    r_bb_p = get_row(ref_p, "Sigma5_310_psi0:B_to_B0")
    r_s4_p = get_row(ref_p, "Sigma5_310_psi0:site4_r0")
    r_ok_n = get_row(ref_n, "Sigma5_310_psi0:open_kite:nqc")
    r_bb_n = get_row(ref_n, "Sigma5_310_psi0:B_to_B0:nqc")
    r_100_1 = get_row(ref_n, "Fe100_4F_T1:pace")
    r_100_2 = get_row(ref_n, "Fe100_T1_T2:pace")

    if r_ok_p and r_bb_p:
        x1 = np.array(r_ok_p["s_H_A"]); y1 = r_ok_p["E_ini_eV"] + np.array(r_ok_p["rel_energies_eV"])
        x2 = x1[-1] + np.array(r_bb_p["s_H_A"]); y2 = r_bb_p["E_ini_eV"] + np.array(r_bb_p["rel_energies_eV"])
        ax.plot(np.concatenate([x1, x2[1:]]), np.concatenate([y1, y2[1:]]), "o-", c="#1f77b4", ms=3.8, lw=1.8, label="Σ5(310) open kite → B → B0 (PACE)")
    if r_ok_n and r_bb_n:
        x1 = np.array(r_ok_n["s_H_A"]); y1 = r_ok_n["E_ini_eV"] + np.array(r_ok_n["rel_energies_eV"])
        x2 = x1[-1] + np.array(r_bb_n["s_H_A"]); y2 = r_bb_n["E_ini_eV"] + np.array(r_bb_n["rel_energies_eV"])
        ax.plot(np.concatenate([x1, x2[1:]]), np.concatenate([y1, y2[1:]]), "^--", c="#d62728", ms=3.5, lw=1.4, label="Σ5(310) open kite → B → B0 (NQC 300 K)")
    if r_s4_p:
        xs4 = np.array(r_s4_p["s_H_A"]); ys4 = r_s4_p["E_ini_eV"] + np.array(r_s4_p["rel_energies_eV"])
        ax.plot(xs4, ys4, "s:", c="#9467bd", ms=3.8, lw=1.4, label="Σ5(310) site 4 trap (0.676 eV)")
    if r_100_1 and r_100_2:
        xf1 = np.array(r_100_1["s_H_A"]); yf1 = r_100_1["E_ini_eV"] + np.array(r_100_1["rel_energies_eV"])
        xf2 = xf1[-1] + np.array(r_100_2["s_H_A"]); yf2 = r_100_2["E_ini_eV"] + np.array(r_100_2["rel_energies_eV"])
        ax.plot(np.concatenate([xf1, xf2[1:]]), np.concatenate([yf1, yf2[1:]]), "k-", lw=1.5, alpha=0.75, label="Clean Fe(100) 4F → T1 → T2 (PACE)")
    ax.axhline(0.0, color="gray", ls=":", lw=0.8)
    ax.axhline(vg_p["bulk_h"]["4x4x4"]["E_sol_T_eV"], color="gray", ls="--", lw=0.8, label="Bulk T (+0.236 eV)")
    ax.set_xlabel("Cumulative H path coordinate s_H (Å)")
    ax.set_ylabel("Energy rel. to slab + ½ H₂ (eV)")
    ax.set_title("(a) Σ5(310)/Fe(100) Entry Profiles vs. Clean Fe(100)")
    ax.legend(loc="lower right", fontsize=6.9)
    ax.grid(alpha=0.25)

    ax = axes[1]
    gb_order = [
        ("Σ5(310)\nψ=0°", "Sigma5_310_psi0", "100"),
        ("Σ17(410)\nψ=0°", "Sigma17_410_psi0", "100"),
        ("Σ5 Asym\n(100)/(430)", "Sigma5_Asym_100_430", "100"),
        ("Σ5(210)\nψ=0°", "Sigma5_210_psi0", "100"),
        ("Σ5(310)\nψ=20°", "Sigma5_310_psi20", "100"),
        ("Σ5(310)\nψ=40°", "Sigma5_310_psi40", "100"),
        ("Σ3(112)\nψ=30°", "Sigma3_112_Fe110_psi30", "110"),
    ]
    labels, min_ea, max_ea, colors = [], [], [], []
    for lbl, key, surf in gb_order:
        if key in gbs and gbs[key].get("paths"):
            ps = gbs[key]["paths"]
            labels.append(lbl)
            min_ea.append(min(p["Ea_fwd_eV"] for p in ps))
            max_ea.append(max(p["Ea_fwd_eV"] for p in ps))
            colors.append("#1f77b4" if surf == "100" else "#2ca02c")
    xi = np.arange(len(labels))
    ax.bar(xi, min_ea, color=colors, width=0.58, alpha=0.88, label="Lowest-barrier GB path (step 1)")
    for i, (lo, hi) in enumerate(zip(min_ea, max_ea)):
        if hi > lo + 0.02:
            ax.plot([i, i], [lo, hi], color="#333333", lw=1.6)
            ax.plot(i, hi, "v", color="#333333", ms=4.5, label="Highest-barrier (trap) site" if i == 0 else None)
    ax.axhline(0.2555, color="#ff7f0e", ls="--", lw=1.2, label="Clean Fe(100) 4F→T1 (0.256 eV)")
    ax.axhline(0.8411, color="#1f77b4", ls=":", lw=1.2, label="Clean Fe(100) 4F→T2 (0.841 eV)")
    ax.axhline(1.0886, color="#2ca02c", ls=":", lw=1.2, label="Clean Fe(110) 3F→T2 (1.089 eV)")
    ax.set_xticks(xi); ax.set_xticklabels(labels, fontsize=7.5)
    ax.set_ylabel("Surface-to-subsurface barrier E_a (eV)")
    ax.set_title("(b) GB Character & Inclination Angle ψ Sweep (PACE)")
    ax.set_ylim(0.0, 1.25); ax.legend(loc="upper left", fontsize=6.7)
    ax.grid(axis="y", alpha=0.25)
    fig.savefig(FIGS / "fig2_sigma5_gateway_and_inclination.png")
    plt.close(fig)

    # ---------------- FIG 3: Dislocations + 300 K NQE Shift ----------------
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
    ax = axes[0]
    e100 = dis.get("Edge_100_Fe100")
    if e100:
        rmap = {"tension_mid": -6.0, "tension_near": -3.2, "core": 0.0, "compression_near": 3.2, "compression_mid": 6.0, "side_far": 7.8}
        pts = []
        for reg in e100["regions"]:
            if reg["paths"]:
                pts.append((rmap[reg["region"]], min(p["Ea_fwd_eV"] for p in reg["paths"]), reg["region"]))
        pts.sort()
        ax.plot([p[0] for p in pts if p[2] != "side_far"], [p[1] for p in pts if p[2] != "side_far"], "o-", c="#1f77b4", lw=1.8, ms=6, label="a₀[100](010) edge on Fe(100)")
        sf = [p for p in pts if p[2] == "side_far"]
        if sf:
            ax.scatter([sf[0][0]], [sf[0][1]], marker="D", s=50, c="#1f77b4", label="Edge[100] side far (x=+7 Å)")
    e111 = dis.get("Edge_111_Fe110_R14")
    if e111:
        rmap2 = {"tension_near": -3.2, "core": 0.0, "compression_near": 3.2, "side_far": 6.2}
        pts2 = [(rmap2[reg["region"]], min(p["Ea_fwd_eV"] for p in reg["paths"]), reg["region"]) for reg in e111["regions"] if reg["paths"]]
        pts2.sort()
        ax.plot([p[0] for p in pts2 if p[2] != "side_far"], [p[1] for p in pts2 if p[2] != "side_far"], "s-", c="#2ca02c", lw=1.8, ms=6, label="½[111](112̄) edge on Fe(110)")
        sf2 = [p for p in pts2 if p[2] == "side_far"]
        if sf2:
            ax.scatter([sf2[0][0]], [sf2[0][1]], marker="D", s=50, c="#2ca02c", label="Edge[111] side far (x=+5.8 Å)")
    ax.axvline(0.0, color="gray", ls=":", lw=0.8)
    ax.axhline(0.8411, color="#1f77b4", ls="--", lw=1.0, alpha=0.6, label="Clean Fe(100) 4F→T2")
    ax.axhline(1.0886, color="#2ca02c", ls="--", lw=1.0, alpha=0.6, label="Clean Fe(110) 3F→T2")
    ax.text(-5.2, 0.36, "TENSION\n(expanded)", fontsize=8, color="#b22222", ha="center")
    ax.text(4.5, 0.36, "COMPRESSION\n(squeezed)", fontsize=8, color="#004c99", ha="center")
    ax.set_xlabel("Position normal to slip plane y (Å)")
    ax.set_ylabel("Lowest local entry barrier E_a (eV)")
    ax.set_title("(a) Emerging Edge Dislocations (PACE)")
    ax.set_ylim(0.28, 1.28); ax.legend(loc="upper left", fontsize=6.8)
    ax.grid(alpha=0.25)

    # (b) 300 K NQE shift (NQC-PACE - PACE)
    ax = axes[1]
    nqe_items = [
        ("Bulk T→T", vg_n["bulk_h"]["4x4x4"]["neb_TT"]["15"]["barrier_fwd_eV"] - vg_p["bulk_h"]["4x4x4"]["neb_TT"]["15"]["barrier_fwd_eV"]),
        ("Fe(100) bi −4%", next(r["Ea_4F_T1_eV"] for r in st_n if r["label"] == "Fe100_bi_-0.04") - next(r["Ea_4F_T1_eV"] for r in st_p if r["label"] == "Fe100_bi_-0.04")),
        ("Fe(100) 4F→T1", vg_n["fe100"]["4x4_9L"]["neb_4F_T1"]["15"]["barrier_fwd_eV"] - vg_p["fe100"]["4x4_9L"]["neb_4F_T1"]["15"]["barrier_fwd_eV"]),
        ("Fe(100) bi +4%", next(r["Ea_4F_T1_eV"] for r in st_n if r["label"] == "Fe100_bi_+0.04") - next(r["Ea_4F_T1_eV"] for r in st_p if r["label"] == "Fe100_bi_+0.04")),
        ("Fe(110) bi −4%", next(r["Ea_3F_T2_eV"] for r in st_n if r["label"] == "Fe110_bi_-0.04") - next(r["Ea_3F_T2_eV"] for r in st_p if r["label"] == "Fe110_bi_-0.04")),
        ("Fe(110) 3F→T2", vg_n["fe110"]["4x4_7L"]["neb_3F_T2"]["barrier_fwd_eV"] - vg_p["fe110"]["4x4_7L"]["neb_3F_T2"]["barrier_fwd_eV"]),
        ("Fe(110) bi +4%", next(r["Ea_3F_T2_eV"] for r in st_n if r["label"] == "Fe110_bi_+0.04") - next(r["Ea_3F_T2_eV"] for r in st_p if r["label"] == "Fe110_bi_+0.04")),
        ("Fe(111) min", vg_n["fe111"]["neb_111"]["barrier_fwd_eV"] - vg_p["fe111"]["neb_111"]["barrier_fwd_eV"]),
        ("Σ5(310) site 4*", vg_n["sigma5_310_fe100"]["site4_nebs"][0]["barrier_fwd_eV"] - vg_p["sigma5_310_fe100"]["site4_nebs"][0]["barrier_fwd_eV"]),
    ]
    if r_ok_p and r_ok_n:
        nqe_items.append(("Σ5(310) open kite", r_ok_n["Ea_fwd_eV"] - r_ok_p["Ea_fwd_eV"]))
    if r_bb_p and r_bb_n:
        nqe_items.append(("Σ5(310) B→B0", r_bb_n["Ea_fwd_eV"] - r_bb_p["Ea_fwd_eV"]))
    for gname, short in [("Sigma5_210_psi0", "Σ5(210) min"), ("Sigma17_410_psi0", "Σ17(410) min"), ("Sigma5_Asym_100_430", "Σ5 Asym min")]:
        rp = get_row(ref_p, f"{gname}:min"); rn = get_row(ref_n, f"{gname}:min:nqc")
        if rp and rn and rp["Ea_fwd_eV"] < 1.2 and rn["Ea_fwd_eV"] < 1.2:
            nqe_items.append((short, rn["Ea_fwd_eV"] - rp["Ea_fwd_eV"]))
        elif gname == "Sigma17_410_psi0" and rn and gbs.get(gname, {}).get("paths"):
            nqe_items.append((short, rn["Ea_fwd_eV"] - gbs[gname]["paths"][0]["Ea_fwd_eV"]))

    nlbls = [x[0] for x in nqe_items]
    nvals = [1000 * x[1] for x in nqe_items]
    ncols = ["#d62728" if v > 0 else "#1f77b4" for v in nvals]
    yi = np.arange(len(nlbls))
    ax.barh(yi, nvals, color=ncols, height=0.65, alpha=0.88)
    ax.axvline(0.0, color="k", lw=0.9)
    ax.set_yticks(yi); ax.set_yticklabels(nlbls, fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlabel("ΔE_a^NQE = E_a(NQC-PACE 300 K) − E_a(PACE)  (meV)")
    ax.set_title("(b) Sign Flip of 300 K Nuclear Quantum Effects")
    ax.text(0.03, 0.62, "Red: stiffening\nBlue: lowering", transform=ax.transAxes,
            ha="left", va="center", fontsize=7.1, bbox=dict(boxstyle="round,pad=0.25", fc="white", alpha=0.9, ec="gray"))
    ax.grid(axis="x", alpha=0.25)
    fig.subplots_adjust(wspace=0.46)
    fig.savefig(FIGS / "fig3_dislocations_and_nqe.png")
    plt.close(fig)

    # ---------------- FIG 4: Gateway Rule Synthesis + HTST ----------------
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.3))
    ax = axes[0]
    styles = {
        "clean": ("*", "#000000", 110, "Clean Fe(100)/(110)/(111)"),
        "strain_100": ("s", "#ff7f0e", 42, "Strained Fe(100) 4F→T1 (±4%)"),
        "strain_110": ("D", "#2ca02c", 42, "Strained Fe(110) 3F→T2 (±4%)"),
        "HAGB": ("o", "#1f77b4", 48, "HAGBs (Σ5, Σ17, Asym)"),
        "twin_GB": ("P", "#17becf", 60, "Coherent Σ3(112) twin"),
        "disloc_100": ("^", "#d62728", 48, "Edge[100]/Fe(100)"),
        "disloc_110": ("v", "#9467bd", 48, "Edge[111]/Fe(110)"),
    }
    used = set()
    for r in master_rows:
        if r["potential"] != "pace":
            continue
        if r["system"] == "Fe(100)_T1->T2" or r["Ea_fwd_eV"] > 1.7:
            continue
        mk, col, sz, lbl = styles[r["defect_class"]]
        ax.scatter(r["E_ads_eV"], r["Ea_fwd_eV"], marker=mk, c=col, s=sz, alpha=0.85,
                   edgecolors="k" if mk == "*" else "none", lw=0.4,
                   label=lbl if r["defect_class"] not in used else None, zorder=5 if mk == "*" else 3)
        used.add(r["defect_class"])
    # Fit linear trend on HAGB paths only
    hp = [r for r in master_rows if r["potential"] == "pace" and r["defect_class"] == "HAGB" and r["Ea_fwd_eV"] < 1.2]
    if len(hp) >= 3:
        xh = np.array([r["E_ads_eV"] for r in hp]); yh = np.array([r["Ea_fwd_eV"] for r in hp])
        m, b = np.polyfit(xh, yh, 1)
        r2 = float(np.corrcoef(xh, yh)[0, 1] ** 2)
        xx = np.linspace(xh.min() - 0.02, xh.max() + 0.02, 50)
        ax.plot(xx, m * xx + b, "--", c="#1f77b4", lw=1.2, alpha=0.75, label=f"HAGB fit: slope={m:.2f} (R²={r2:.2f})")
    ax.set_xlabel("Initial surface adsorption energy E_ads (eV)")
    ax.set_ylabel("Surface-to-subsurface barrier E_a (eV)")
    ax.set_title("(a) Test of Meier et al. (2025) Gateway-Site Rule")
    ax.legend(loc="upper right", fontsize=6.4)
    ax.set_ylim(0.10, 1.56)
    ax.grid(alpha=0.25)

    # (b) HTST log10(k_fwd) vs log10(k_rev) at 300 K
    ax = axes[1]
    htst_pts = []
    for src in (ref_p, ref_n):
        for r in src:
            hf = r.get("htst_fwd_300K", {}); hr = r.get("htst_rev_300K", {})
            if hf.get("valid") and hr.get("valid") and hf["rate_cl_s"] > 0 and hr["rate_cl_s"] > 0 and r["Ea_fwd_eV"] < 1.2:
                htst_pts.append((r["label"], np.log10(hf["rate_cl_s"]), np.log10(hr["rate_cl_s"])))
    man_off = {
        "Fe100_4F_T1:pace": (-72, 10),
        "Fe100_4F_T1:nqc": (-95, -4),
        "Sigma17_410_psi0:min:nqc": (-108, -16),
        "Sigma5_310_psi0:open_kite": (6, -12),
        "Sigma5_310_psi0:open_kite:nqc": (-88, -11),
        "Sigma5_310_psi0:B_to_B0": (6, -3),
        "Sigma5_310_psi0:B_to_B0:nqc": (-58, -12),
        "Sigma5_210_psi0:min": (6, 4),
        "Sigma5_210_psi0:min:nqc": (6, -8),
    }
    if htst_pts:
        for lbl, xf, yr in htst_pts:
            c = "#d62728" if "nqc" in lbl else "#1f77b4"
            mk = "^" if "nqc" in lbl else "o"
            ax.scatter(xf, yr, c=c, marker=mk, s=52, zorder=4)
            short = lbl.replace("Sigma5_310_psi0:", "Σ5 ").replace("Sigma5_210_psi0:min", "Σ5(210)").replace("Sigma17_410_psi0:min", "Σ17(410)").replace("Fe100_4F_T1", "Fe(100) 4F→T1").replace(":pace", " (P)").replace(":nqc", " (N)")
            ox, oy = man_off.get(lbl, (5, 3))
            ax.annotate(short, (xf, yr), xytext=(ox, oy), textcoords="offset points", fontsize=6.4,
                        arrowprops=dict(arrowstyle="-", color="gray", lw=0.45) if abs(ox) > 25 else None)
    ax.set_xlim(-1.0, 8.9); ax.set_ylim(2.2, 14.3)
    ax.set_xlabel("log₁₀ k_fwd(300 K)  [s⁻¹]  (entry rate →)")
    ax.set_ylabel("log₁₀ k_rev(300 K)  [s⁻¹]  (← escape / trapping ↓)")
    ax.set_title("(b) 300 K HTST Entry Rate vs. Retention (PACE / NQC)")
    ax.grid(alpha=0.25)
    fig.savefig(FIGS / "fig4_gateway_rule_synthesis.png")
    plt.close(fig)
    print(f"Exported {len(master_rows)} rows to {csv_path} and 4 PNG figures to {FIGS}", flush=True)


if __name__ == "__main__":
    main()
