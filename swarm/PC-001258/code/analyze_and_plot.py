#!/usr/bin/env python3
"""
analyze_and_plot.py

Recomputes data/analysis_summary.json and generates figures/fig1..fig6.png
from archived simulation outputs in data/.
"""
import glob
import json
import math
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, ".."))
DATA_ROOT = os.path.join(ROOT, "data")
FIG_ROOT = os.path.join(ROOT, "figures")
os.makedirs(FIG_ROOT, exist_ok=True)


def load_phase_jsons(phase_name: str):
    d = os.path.join(DATA_ROOT, phase_name)
    out = {}
    if not os.path.isdir(d):
        return out
    for path in sorted(glob.glob(os.path.join(d, "*.json"))):
        obj = json.load(open(path))
        out[obj["case_id"]] = obj
    return out


def extract_curve(runs_dict, fam: str, n_corr: int):
    pts = {}
    for cid, obj in runs_dict.items():
        m = obj["meta"]
        if m["n_corridor"] != n_corr:
            continue
        if m.get("tag", "").startswith("dt") or m.get("tag", "").startswith("fine_abl"):
            continue
        # Match exact family prefix (either "{fam}_g", "fine_{fam}_g", "grid_fine_{fam}_g", "grid_base_{fam}_g")
        ok = False
        for pref in (f"{fam}_g", f"fine_{fam}_g", f"grid_fine_{fam}_g", f"grid_base_{fam}_g"):
            if cid.startswith(pref):
                # Ensure not rigid_op or other variant
                if "_rig_" not in cid and "syop" not in cid and "coup" not in cid:
                    ok = True
                    break
        if not ok:
            continue
        g = round(float(m["gamma_660_MPaK"]), 5)
        s = obj["summary"]
        pts[g] = s
    return sorted(pts.items())


def compute_gcrit(curve, thresh: float = 0.35):
    """Return bracket [g_lo, g_hi], linear interpolation, midpoint, and endpoint f_lm_30 values."""
    best = None
    for k in range(len(curve) - 1):
        g0, s0 = curve[k]
        g1, s1 = curve[k + 1]
        f0, f1 = s0["f_lm_30"], s1["f_lm_30"]
        if f0 < thresh <= f1:
            best = (g0, f0, g1, f1)
    if best is None:
        return None
    g0, f0, g1, f1 = best
    gc_lin = g0 + (thresh - f0) / max(1e-12, f1 - f0) * (g1 - g0)
    gc_mid = 0.5 * (g0 + g1)
    return {
        "g_crit": float(gc_lin),
        "g_mid": float(gc_mid),
        "half_width": float(0.5 * (g1 - g0)),
        "g_lo": float(g0),
        "g_hi": float(g1),
        "f_lo": float(f0),
        "f_hi": float(f1),
        "bracket": f"[{g0:.4f}, {g1:.4f}]",
    }


def shift_with_bounds(a_info, b_info):
    """Return shift = a_crit - b_crit (positive when b is colder than a), plus exact interval bounds
    [min_shift, max_shift] guaranteed solely by the monotone brackets without linear interpolation."""
    if not a_info or not b_info:
        return None
    lin = a_info["g_crit"] - b_info["g_crit"]
    mid = a_info["g_mid"] - b_info["g_mid"]
    lo = a_info["g_lo"] - b_info["g_hi"]
    hi = a_info["g_hi"] - b_info["g_lo"]
    return {
        "linear": float(lin),
        "midpoint": float(mid),
        "bound_lo": float(lo),
        "bound_hi": float(hi),
    }


def ratio_with_bounds(num_s, den_s):
    if not num_s or not den_s:
        return None
    r_lin = num_s["linear"] / den_s["linear"] if abs(den_s["linear"]) > 1e-9 else None
    r_mid = num_s["midpoint"] / den_s["midpoint"] if abs(den_s["midpoint"]) > 1e-9 else None
    r_lo = (num_s["bound_lo"] / den_s["bound_hi"]) if (den_s["bound_hi"] > 0 and num_s["bound_lo"] > 0) else None
    r_hi = (num_s["bound_hi"] / den_s["bound_lo"]) if (den_s["bound_lo"] > 0 and num_s["bound_hi"] > 0) else None
    return {"linear": r_lin, "midpoint": r_mid, "bound_lo": r_lo, "bound_hi": r_hi}


def compute_classifier(runs_list):
    xs, ys = [], []
    for obj in runs_list:
        s = obj["summary"]
        r = s.get("ret_over_sink", None)
        f = s.get("f_lm_30", None)
        if r is not None and f is not None and math.isfinite(r):
            xs.append(r)
            ys.append(1 if f < 0.35 else 0)
    if not xs:
        return None
    xs = np.array(xs)
    ys = np.array(ys)
    best_acc, best_th = -1.0, 2.0
    for th in np.linspace(0.5, 5.0, 451):
        pred = (xs > th).astype(int)
        acc = float(np.mean(pred == ys))
        if acc > best_acc:
            best_acc = acc
            best_th = float(th)
    return {
        "n": int(len(xs)),
        "n_stag": int(np.sum(ys)),
        "best_ratio": round(best_th, 3),
        "accuracy": best_acc,
    }


def build_summary():
    p1 = load_phase_jsons("p1_main")
    p1b = load_phase_jsons("p1b_bisect")
    p5 = load_phase_jsons("p5_conv")
    p6 = load_phase_jsons("p6_fine_confirm")

    all_base = {}
    all_base.update(p1)
    all_base.update(p1b)
    all_fine = {}
    all_fine.update(p5)
    # Include fine source runs from p6 (tag='fine_equiv_src') if any
    for k, v in p6.items():
        if v["meta"].get("tag") == "fine_equiv_src":
            all_fine[k] = v

    fams = ["R_free", "G_free", "P_free", "G_pin", "P_pin", "R_pin", "R_fix"]

    # Base 121x57 gcrits
    base_gcrits = {}
    for fam in fams:
        curve = extract_curve(all_base, fam, 121)
        if not curve:
            continue
        ths = {}
        for th in (0.20, 0.35, 0.45):
            gc = compute_gcrit(curve, th)
            if gc:
                ths[f"{th:.2f}"] = gc
        base_gcrits[fam] = {
            "n_pts": len(curve),
            "thresholds": ths,
            "curve": [
                [g, s["f_lm_30"], s["tau_stag_myr"], s["v_op_mean"], s["v_sp_mean"],
                 s["v_ret_mean"], s["v_sink_mean"], s["L_flat_30_km"]]
                for g, s in curve
            ],
        }

    # Fine 161x73 gcrits
    fine_gcrits = {}
    for fam in fams:
        curve = extract_curve(all_fine, fam, 161)
        if not curve:
            continue
        gc35 = compute_gcrit(curve, 0.35)
        gc20 = compute_gcrit(curve, 0.20)
        gc45 = compute_gcrit(curve, 0.45)
        fine_gcrits[fam] = {
            "n_pts": len(curve),
            "thresholds": {
                "0.20": gc20,
                "0.35": gc35,
                "0.45": gc45,
            },
            "curve": [
                [g, s["f_lm_30"], s["tau_stag_myr"], s["v_op_mean"], s["v_sp_mean"],
                 s["v_ret_mean"], s["v_sink_mean"], s["L_flat_30_km"]]
                for g, s in curve
            ],
        }

    def collect_shifts(gc_map):
        def g35(f):
            return gc_map.get(f, {}).get("thresholds", {}).get("0.35")
        pairs = {
            "R_free_to_R_fix": ("R_free", "R_fix"),
            "R_free_to_R_pin": ("R_free", "R_pin"),
            "G_free_to_G_pin": ("G_free", "G_pin"),
            "P_free_to_P_pin": ("P_free", "P_pin"),
            "R_free_to_G_free": ("R_free", "G_free"),
            "R_pin_to_G_pin": ("R_pin", "G_pin"),
            "G_pin_to_R_pin": ("G_pin", "R_pin"),
            "P_free_to_G_free": ("P_free", "G_free"),
            "P_pin_to_G_pin": ("P_pin", "G_pin"),
        }
        sh = {}
        for k, (a, b) in pairs.items():
            val = shift_with_bounds(g35(a), g35(b))
            if val:
                sh[k] = val
        ratios = {}
        if "R_free_to_R_fix" in sh and "G_free_to_G_pin" in sh:
            ratios["Rfix_over_Gpin"] = ratio_with_bounds(sh["R_free_to_R_fix"], sh["G_free_to_G_pin"])
        if "R_free_to_R_fix" in sh and "R_free_to_R_pin" in sh:
            ratios["Rfix_over_Rpin"] = ratio_with_bounds(sh["R_free_to_R_fix"], sh["R_free_to_R_pin"])
        if "R_free_to_R_pin" in sh and "G_free_to_G_pin" in sh:
            ratios["Rpin_over_Gpin"] = ratio_with_bounds(sh["R_free_to_R_pin"], sh["G_free_to_G_pin"])
        return sh, ratios

    base_shifts, base_ratios = collect_shifts(base_gcrits)
    fine_shifts, fine_ratios = collect_shifts(fine_gcrits)

    # Spatial and temporal convergence tables from p5_conv
    conv = {}
    for cid, obj in sorted(p5.items()):
        m, s = obj["meta"], obj["summary"]
        conv[cid] = {
            "tag": m.get("tag", ""),
            "n_corr": m["n_corridor"],
            "nz": m["nz"],
            "dt_max": m["dt_max_myr"],
            "gamma": m["gamma_660_MPaK"],
            "mode": s["mode"],
            "f_lm_30": s["f_lm_30"],
            "tau": s["tau_stag_myr"],
            "v_op": s["v_op_mean"],
            "v_sp": s["v_sp_mean"],
            "v_ret": s["v_ret_mean"],
            "v_sink": s["v_sink_mean"],
            "L_flat_30": s["L_flat_30_km"],
            "wall_s": s["wall_s"],
        }

    # Parse p6_fine_confirm categories
    p6_cats = {
        "two_plate": {}, "coupling": {}, "sy_op": {}, "rigid_op": {},
        "equiv": {}, "driven": {}, "eta_trail": {}, "switches": {}, "ablations": {},
    }
    for cid, obj in sorted(p6.items()):
        m, s = obj["meta"], obj["summary"]
        tag = m.get("tag", "")
        rec = {
            "tag": tag, "geom": m["geom"], "topology": m["topology"],
            "gamma": m["gamma_660_MPaK"], "h_op_km": m["h_op_km"],
            "eta_crust": m["eta_crust"], "eta_trail": m["eta_trail"],
            "sy_op_MPa": m["sy_op_MPa"], "op_bc": m["op_bc"],
            "op_bc_vel": m["op_bc_vel_cmyr"], "eta_lm_jump": m["eta_lm_jump"],
            "mode": s["mode"], "f_lm_30": s["f_lm_30"], "f_lm_end": s["f_lm_end"],
            "tau": s["tau_stag_myr"], "v_op": s["v_op_mean"], "v_sp": s["v_sp_mean"],
            "v_ret": s["v_ret_mean"], "v_sink": s["v_sink_mean"],
            "L_flat_30": s["L_flat_30_km"], "z_tip_end": s["z_tip_end_km"],
        }
        if tag == "fine_2pl_hop":
            p6_cats["two_plate"][cid] = rec
        elif tag == "fine_coupling":
            p6_cats["coupling"][cid] = rec
        elif tag == "fine_sy_op":
            p6_cats["sy_op"][cid] = rec
        elif tag == "fine_rigid_op":
            p6_cats["rigid_op"][cid] = rec
        elif tag.startswith("fine_equiv_"):
            # Pair with source fine global run
            # cid format: fine_eq_RdrvNNR_G_free_gm2p5
            parts = cid.split("_")
            tail = "_".join(parts[3:])
            src = all_fine.get("fine_" + tail) or all_fine.get("grid_fine_" + tail)
            src_id = ("fine_" + tail) if ("fine_" + tail) in all_fine else ("grid_fine_" + tail)
            if src:
                gs = src["summary"]
                rec["src_id"] = src_id
                rec["g_f_lm_30"] = gs["f_lm_30"]
                rec["df_lm_30"] = s["f_lm_30"] - gs["f_lm_30"]
                rec["g_tau"] = gs["tau_stag_myr"]
                rec["g_v_sp"] = gs["v_sp_mean"]
                rec["g_v_op"] = gs["v_op_mean"]
                rec["g_mode"] = gs["mode"]
            p6_cats["equiv"][cid] = rec
        elif tag == "fine_driven":
            p6_cats["driven"][cid] = rec
        elif tag == "fine_eta_trail":
            p6_cats["eta_trail"][cid] = rec
        elif tag.startswith("fine_switch_"):
            p6_cats["switches"][cid] = rec
        elif tag.startswith("fine_abl_"):
            p6_cats["ablations"][cid] = rec

    # Unified kinematic classifiers
    clf_all = compute_classifier(list(p1.values()) + list(p1b.values()) + list(p5.values()) + list(p6.values()))
    clf_fine = compute_classifier([v for v in list(p5.values()) + list(p6.values()) if v["meta"]["n_corridor"] == 161])

    theory_path = os.path.join(DATA_ROOT, "theory_balance.json")
    theory = json.load(open(theory_path)) if os.path.isfile(theory_path) else {}

    summary = {
        "counts": {
            "p1_main": len(p1),
            "p1b_bisect": len(p1b),
            "p5_conv": len(p5),
            "p6_fine_confirm": len(p6),
            "total": len(p1) + len(p1b) + len(p5) + len(p6),
        },
        "theory_lubrication": theory,
        "base_gcrits": base_gcrits,
        "base_shifts_MPaK": base_shifts,
        "base_ratios": base_ratios,
        "fine_gcrits": fine_gcrits,
        "fine_shifts_MPaK": fine_shifts,
        "fine_ratios": fine_ratios,
        "conv": conv,
        "fine_confirm": p6_cats,
        "ret_over_sink_classifier_all": clf_all,
        "ret_over_sink_classifier_fine": clf_fine,
    }
    with open(os.path.join(DATA_ROOT, "analysis_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    return summary, p1, p1b, p5, p6


def plot_fig1(p5):
    """fig1_morphologies.png: Fine-mesh (161x73) slab morphologies at gamma=-2.5 MPa/K."""
    snap_dir = os.path.join(DATA_ROOT, "p5_conv", "snaps")
    candidates = [
        ("grid_fine_G_free_gm2p5", "G_free (annulus, free OP)"),
        ("grid_fine_G_pin_gm2p5",  "G_pin (annulus, pinned OP)"),
        ("grid_fine_R_free_gm2p5", "R_free (regional box, free OP)"),
        ("grid_fine_R_pin_gm2p5",  "R_pin (regional box, pinned OP)"),
        ("grid_fine_R_fix_gm2p5",  "R_fix (regional box, fixed u_OP=0)"),
    ]
    avail = [(c, lbl, os.path.join(snap_dir, f"{c}.npz")) for c, lbl in candidates
             if os.path.isfile(os.path.join(snap_dir, f"{c}.npz"))]
    if not avail:
        # Fallback to p1_main snaps
        snap_dir = os.path.join(DATA_ROOT, "p1_main", "snaps")
        candidates = [
            ("G_free_gm2p5", "G_free (base, free OP)"),
            ("G_pin_gm2p5",  "G_pin (base, pinned OP)"),
            ("R_free_gm2p5", "R_free (base, free OP)"),
            ("R_pin_gm2p5",  "R_pin (base, pinned OP)"),
            ("R_fix_gm2p5",  "R_fix (base, fixed OP)"),
        ]
        avail = [(c, lbl, os.path.join(snap_dir, f"{c}.npz")) for c, lbl in candidates
                 if os.path.isfile(os.path.join(snap_dir, f"{c}.npz"))]
    if not avail:
        return

    fig, axes = plt.subplots(len(avail), 1, figsize=(10, 2.3 * len(avail)), sharex=True)
    if len(avail) == 1:
        axes = [axes]
    for ax, (cid, lbl, sp) in zip(axes, avail):
        d = np.load(sp)
        s = d["s_km"]
        z = d["z_km"]
        T = d["T_end"]
        im = ax.pcolormesh(s, z, T.T, cmap="RdYlBu_r", vmin=0, vmax=1300, shading="auto")
        ax.axhline(660, color="k", ls="--", lw=0.9, alpha=0.7)
        ax.invert_yaxis()
        ax.set_ylim(1800, 0)
        ax.set_xlim(-3500, 3500)
        ax.set_ylabel("Depth (km)")
        extra = ""
        if cid in p5:
            sm = p5[cid]["summary"]
            extra = f" | mode={sm['mode']}, f_LM,30={sm['f_lm_30']:.3f}, v_OP={sm['v_op_mean']:.2f} cm/yr"
        ax.set_title(f"{lbl} at t={float(d['t_end']):.0f} Myr, γ660=-2.5 MPa/K{extra}", fontsize=9.5)
    axes[-1].set_xlabel("Corridor arc distance s (km)")
    cbar = fig.colorbar(im, ax=axes, shrink=0.85, pad=0.02)
    cbar.set_label("Temperature (°C)")
    fig.suptitle("Dynamic Slab Morphologies Across Global Annulus vs Matched Regional Box (161×73 Fine Mesh)", fontsize=11, y=0.995)
    fig.savefig(os.path.join(FIG_ROOT, "fig1_morphologies.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig2(summary):
    """fig2_phase_diagram.png: Fine & base phase boundaries + shift decomposition."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    colors = {
        "R_free": "#1f77b4", "G_free": "#2ca02c", "P_free": "#17becf",
        "G_pin":  "#d62728", "P_pin":  "#ff7f0e", "R_pin":  "#9467bd", "R_fix": "#333333",
    }
    markers = {
        "R_free": "o", "G_free": "s", "P_free": "^",
        "G_pin": "s", "P_pin": "^", "R_pin": "o", "R_fix": "D",
    }

    for ax, key, title in [
        (axes[0], "fine_gcrits", "Fine Mesh (161×73, bisected ≤0.0625 MPa/K)"),
        (axes[1], "base_gcrits", "Base Mesh (121×57, bisected ≤0.0625 MPa/K)"),
    ]:
        gmap = summary.get(key, {})
        for fam, info in gmap.items():
            c = np.array(info["curve"])
            if len(c) == 0:
                continue
            ls = "--" if "free" in fam else "-"
            ax.plot(c[:, 0], c[:, 1], ls=ls, marker=markers.get(fam, "o"), ms=4.5,
                    color=colors.get(fam, "k"), label=fam, lw=1.6)
        ax.axhline(0.35, color="gray", ls=":", lw=1.2)
        ax.set_xlabel("Clapeyron slope γ660 (MPa/K)")
        ax.set_ylabel("Lower-mantle slab fraction f_LM,30")
        ax.set_title(title, fontsize=10)
        ax.set_ylim(-0.04, 0.78)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8, ncol=2, loc="upper left")

    # Panel C: Shift decomposition with exact bracket error bars on fine mesh
    ax = axes[2]
    fsh = summary.get("fine_shifts_MPaK", {})
    bsh = summary.get("base_shifts_MPaK", {})
    keys = ["R_free_to_R_fix", "R_free_to_R_pin", "P_free_to_P_pin", "G_free_to_G_pin"]
    labels = ["R_free→R_fix\n(fixed u_OP=0)", "R_free→R_pin\n(box pinned)", "P_free→P_pin\n(periodic)", "G_free→G_pin\n(global annulus)"]
    x = np.arange(len(keys))
    w = 0.36
    f_mid, f_lo, f_hi, b_mid = [], [], [], []
    for k in keys:
        fv = fsh.get(k)
        bv = bsh.get(k)
        if fv:
            m = fv["midpoint"]
            f_mid.append(m)
            f_lo.append(max(0.0, m - fv["bound_lo"]))
            f_hi.append(max(0.0, fv["bound_hi"] - m))
        else:
            f_mid.append(0.0); f_lo.append(0.0); f_hi.append(0.0)
        b_mid.append(bv["midpoint"] if bv else 0.0)
    ax.bar(x - w/2, f_mid, width=w, color="#d62728", alpha=0.85, label="Fine 161×73 (bracket bounds)")
    ax.errorbar(x - w/2, f_mid, yerr=[f_lo, f_hi], fmt="none", ecolor="k", capsize=4, lw=1.3)
    ax.bar(x + w/2, b_mid, width=w, color="#1f77b4", alpha=0.55, label="Base 121×57")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.2)
    ax.set_ylabel("|Δγ660^crit| (MPa/K)")
    ax.set_title("Sensitivity Shift Decomposition", fontsize=10)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_ROOT, "fig2_phase_diagram.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig3(summary, p5, p6):
    """fig3_mechanisms_and_driven.png: Fine-mesh R_driven(v_OP(t)) equivalence, R_driven(U_OP),
    and G_2pl / rigid-craton mechanistic checks."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    fc = summary["fine_confirm"]

    # Panel A: Exact R_driven(v_OP(t)) equivalence bias (161x73)
    ax = axes[0]
    eq = fc["equiv"]
    gx, rx, lbls, cols = [], [], [], []
    for k, r in sorted(eq.items()):
        if "g_f_lm_30" in r:
            gx.append(r["g_f_lm_30"])
            rx.append(r["f_lm_30"])
            cols.append("#d62728" if "G_pin" in k else "#2ca02c")
            lbls.append(k.replace("fine_eq_", ""))
    if gx:
        ax.scatter(gx, rx, c=cols, s=65, edgecolors="k", zorder=3)
        ax.plot([0, 0.72], [0, 0.72], "k--", lw=1.1, label="1:1 exact match")
        mean_bias = float(np.mean(np.array(rx) - np.array(gx)))
        ax.set_title(f"R_driven(v_OP(t)) Equivalence (161×73)\nmean Δf_LM,30 = {mean_bias:+.3f}", fontsize=9.8)
    else:
        ax.set_title("R_driven(v_OP(t)) Equivalence (161×73)", fontsize=9.8)
    ax.set_xlabel("Source global annulus G f_LM,30")
    ax.set_ylabel("Regional R_driven(v_OP(t)) f_LM,30")
    ax.set_xlim(-0.02, 0.72); ax.set_ylim(-0.02, 0.72)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    # Panel B: Constant-velocity R_driven(U_OP) at gamma=-3.5 (161x73)
    ax = axes[1]
    drv = fc["driven"]
    pts = [(r["op_bc_vel"], r["f_lm_30"]) for r in drv.values()]
    # Include R_fix (U_OP=0) at -3.55 or -3.5 from p5_conv
    for cid, obj in p5.items():
        if cid.startswith("fine_R_fix_gm3p5"):
            pts.append((0.0, obj["summary"]["f_lm_30"]))
            break
    pts = sorted(set((round(x, 2), y) for x, y in pts))
    if pts:
        ax.plot([p[0] for p in pts], [p[1] for p in pts], "D-", color="#d62728", lw=1.8, ms=6)
    ax.axhline(0.35, color="gray", ls=":")
    ax.axvline(0.0, color="k", ls="--", lw=0.8, alpha=0.5)
    ax.set_xlabel("Prescribed OP velocity U_OP (cm/yr; <0 retreat, >0 advance)")
    ax.set_ylabel("f_LM,30 (γ660 = -3.5 MPa/K)")
    ax.set_title("Externally Driven Regional OP (161×73)", fontsize=9.8)
    ax.grid(alpha=0.25)

    # Panel C: Mechanistic checks on 161x73 (G_2pl h_OP & Rigid craton G_pin_rig vs R_pin_rig)
    ax = axes[2]
    bars_lbl, bars_f, bars_v, bars_col = [], [], [], []
    for hop in (50, 260):
        k = f"fine_G2pl_h{hop}_gm2p5"
        if k in fc["two_plate"]:
            r = fc["two_plate"][k]
            bars_lbl.append(f"G_2pl\nh={hop}km\n(-2.5)")
            bars_f.append(r["f_lm_30"])
            bars_v.append(abs(r["v_op"]))
            bars_col.append("#2ca02c")
    for fam, col in [("G_pin", "#d62728"), ("R_pin", "#9467bd")]:
        k = f"fine_{fam}_rig_gm3p5"
        if k in fc["rigid_op"]:
            r = fc["rigid_op"][k]
            bars_lbl.append(f"{fam}_rig\ncraton\n(-3.5)")
            bars_f.append(r["f_lm_30"])
            bars_v.append(abs(r["v_op"]))
            bars_col.append(col)
    if bars_lbl:
        x = np.arange(len(bars_lbl))
        ax.bar(x, bars_f, width=0.55, color=bars_col, alpha=0.85)
        for xi, fv, vv in zip(x, bars_f, bars_v):
            ax.text(xi, fv + 0.02, f"f={fv:.2f}\n|v|={vv:.2f}", ha="center", va="bottom", fontsize=7.8)
        ax.set_xticks(x)
        ax.set_xticklabels(bars_lbl, fontsize=8)
    ax.axhline(0.35, color="gray", ls=":")
    ax.set_ylim(0.0, 0.85)
    ax.set_ylabel("f_LM,30")
    ax.set_title("2-Plate Thickness & Rigid Craton Checks (161×73)", fontsize=9.8)
    ax.grid(axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_ROOT, "fig3_mechanisms_and_driven.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig4(summary, p1, p1b, p5, p6):
    """fig4_convergence_and_collapse.png: 4-level spatial convergence, dt convergence, and kinematic collapse."""
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    conv = summary["conv"]

    # Panel A: 4-level spatial convergence at gamma=-2.5 MPa/K
    ax = axes[0]
    grids = [("coarse", 91), ("base", 121), ("fine", 161), ("finest", 201)]
    for fam, col, mk in [("R_free", "#1f77b4", "o"), ("G_free", "#2ca02c", "s"),
                         ("G_pin", "#d62728", "s"), ("R_pin", "#9467bd", "o"), ("R_fix", "#333333", "D")]:
        xs, ys = [], []
        for gname, nc in grids:
            cid = f"grid_{gname}_{fam}_gm2p5"
            if cid in conv:
                xs.append(nc)
                ys.append(conv[cid]["f_lm_30"])
        if xs:
            ax.plot(xs, ys, marker=mk, color=col, lw=1.8, label=fam)
    ax.axhline(0.35, color="gray", ls=":")
    ax.set_xticks([91, 121, 161, 201])
    ax.set_xticklabels(["91×45", "121×57", "161×73", "201×89"])
    ax.set_xlabel("Corridor mesh resolution")
    ax.set_ylabel("f_LM,30 (at γ660 = -2.5 MPa/K)")
    ax.set_title("4-Level Spatial Convergence", fontsize=10)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2)

    # Panel B: Temporal convergence (121x57, gamma=-2.5)
    ax = axes[1]
    for fam, col in [("R_free", "#1f77b4"), ("G_free", "#2ca02c")]:
        pts = sorted((v["dt_max"], v["f_lm_30"]) for k, v in conv.items()
                     if v["tag"] == "dt" and k.endswith(f"_{fam}"))
        if pts:
            ax.semilogx([p[0] for p in pts], [p[1] for p in pts], "o-", color=col, lw=1.8, label=fam)
    ax.axhline(0.35, color="gray", ls=":")
    ax.set_xlabel("Max timestep Δt_max (Myr)")
    ax.set_ylabel("f_LM,30 (γ660 = -2.5 MPa/K)")
    ax.set_title("Temporal Convergence (121×57)", fontsize=10)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    # Panel C: Unified v_ret / v_sink collapse across all fine-mesh (161x73) runs
    ax = axes[2]
    fine_objs = [v for v in list(p5.values()) + list(p6.values()) if v["meta"]["n_corridor"] == 161]
    xs = [o["summary"]["ret_over_sink"] for o in fine_objs]
    ys = [o["summary"]["f_lm_30"] for o in fine_objs]
    cs = ["#2ca02c" if o["meta"]["geom"] == "annulus" else ("#ff7f0e" if o["meta"]["geom"] == "periodic" else "#1f77b4")
          for o in fine_objs]
    ax.scatter(xs, ys, c=cs, s=36, alpha=0.8, edgecolors="k", linewidths=0.35)
    clf = summary.get("ret_over_sink_classifier_fine")
    if clf:
        ax.axvline(clf["best_ratio"], color="#d62728", ls="--", lw=1.5,
                   label=f"v_ret/v_sink={clf['best_ratio']:.2f}\n(acc={clf['accuracy']*100:.1f}%, n={clf['n']})")
    ax.axhline(0.35, color="gray", ls=":")
    ax.set_xlim(-0.2, min(10.0, max(xs) + 0.5) if xs else 8.0)
    ax.set_xlabel("Velocity ratio v_ret / v_sink")
    ax.set_ylabel("f_LM,30")
    ax.set_title("Unified Kinematic Collapse (161×73 Fine Runs)", fontsize=10)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_ROOT, "fig4_convergence_and_collapse.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def main():
    summary, p1, p1b, p5, p6 = build_summary()
    print("=== Summary counts ===", summary["counts"])
    print("=== Fine-mesh (161x73) critical Clapeyron slopes (f_LM,30 = 0.35) ===")
    for fam, info in summary["fine_gcrits"].items():
        g35 = info["thresholds"].get("0.35")
        if g35:
            print(f"  {fam:8s}: g_crit={g35['g_crit']:.4f} (mid={g35['g_mid']:.4f} +/- {g35['half_width']:.4f}) "
                  f"bracket={g35['bracket']} f=[{g35['f_lo']:.3f}, {g35['f_hi']:.3f}]")
    print("=== Fine-mesh shifts (MPa/K) ===")
    for k, v in summary["fine_shifts_MPaK"].items():
        print(f"  {k:20s}: lin={v['linear']:.4f} mid={v['midpoint']:.4f} bounds=[{v['bound_lo']:.4f}, {v['bound_hi']:.4f}]")
    print("=== Fine-mesh ratios ===")
    for k, v in summary["fine_ratios"].items():
        print(f"  {k:20s}: lin={v['linear']} mid={v['midpoint']} bounds=[{v['bound_lo']}, {v['bound_hi']}]")

    plot_fig1(p5)
    plot_fig2(summary)
    plot_fig3(summary, p5, p6)
    plot_fig4(summary, p1, p1b, p5, p6)
    print(f"=== Wrote data/analysis_summary.json and figures/fig1..fig4.png ===")


if __name__ == "__main__":
    main()
