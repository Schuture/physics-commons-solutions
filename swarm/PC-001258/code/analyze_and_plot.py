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
        ok = False
        for pref in (
            f"{fam}_g", f"fine_{fam}_g", f"grid_fine_{fam}_g", f"grid_base_{fam}_g",
            f"finest_{fam}_g", f"grid_finest_{fam}_g", f"ultra_{fam}_g", f"grid_ultra_{fam}_g",
        ):
            if cid.startswith(pref):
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

    def build_gcrits(runs_dict, n_corr):
        out = {}
        for fam in fams:
            curve = extract_curve(runs_dict, fam, n_corr)
            if not curve:
                continue
            ths = {}
            for th in (0.20, 0.35, 0.45):
                gc = compute_gcrit(curve, th)
                if gc:
                    ths[f"{th:.2f}"] = gc
            out[fam] = {
                "n_pts": len(curve),
                "thresholds": ths,
                "curve": [
                    [g, s["f_lm_30"], s["tau_stag_myr"], s["v_op_mean"], s["v_sp_mean"],
                     s["v_ret_mean"], s["v_sink_mean"], s["L_flat_30_km"]]
                    for g, s in curve
                ],
            }
        return out

    base_gcrits = build_gcrits(all_base, 121)
    fine_gcrits = build_gcrits(all_fine, 161)
    finest_gcrits = build_gcrits(p5, 201)
    ultra_gcrits = build_gcrits(p5, 251)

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
            "G_free_minus_R_free": ("G_free", "R_free"),
            "G_pin_minus_R_pin": ("G_pin", "R_pin"),
            "R_pin_minus_R_fix": ("R_pin", "R_fix"),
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
    finest_shifts, finest_ratios = collect_shifts(finest_gcrits)
    ultra_shifts, ultra_ratios = collect_shifts(ultra_gcrits)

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

    # Parse p6_fine_confirm categories (161x73 fine and 201x89 finest)
    p6_cats = {
        "two_plate": {}, "coupling": {}, "sy_op": {}, "rigid_op": {},
        "equiv": {}, "driven": {}, "eta_trail": {}, "switches": {}, "ablations": {},
    }
    p6_finest = {"two_plate": {}, "rigid_op": {}, "equiv": {}, "driven": {}}
    for cid, obj in sorted(p6.items()):
        m, s = obj["meta"], obj["summary"]
        tag = m.get("tag", "")
        rec = {
            "tag": tag, "geom": m["geom"], "topology": m["topology"],
            "n_corr": m["n_corridor"], "nz": m["nz"],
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
        elif tag == "finest_2pl_hop":
            p6_finest["two_plate"][cid] = rec
        elif tag == "fine_coupling":
            p6_cats["coupling"][cid] = rec
        elif tag == "fine_sy_op":
            p6_cats["sy_op"][cid] = rec
        elif tag == "fine_rigid_op":
            p6_cats["rigid_op"][cid] = rec
        elif tag == "finest_rigid_op":
            p6_finest["rigid_op"][cid] = rec
        elif tag.startswith("fine_equiv_"):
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
        elif tag.startswith("finest_equiv_"):
            parts = cid.split("_")
            tail = "_".join(parts[3:])
            src = p5.get("finest_" + tail) or p5.get("grid_finest_" + tail)
            src_id = ("finest_" + tail) if ("finest_" + tail) in p5 else ("grid_finest_" + tail)
            if src:
                gs = src["summary"]
                rec["src_id"] = src_id
                rec["g_f_lm_30"] = gs["f_lm_30"]
                rec["df_lm_30"] = s["f_lm_30"] - gs["f_lm_30"]
                rec["g_tau"] = gs["tau_stag_myr"]
                rec["g_v_sp"] = gs["v_sp_mean"]
                rec["g_v_op"] = gs["v_op_mean"]
                rec["g_mode"] = gs["mode"]
            p6_finest["equiv"][cid] = rec
        elif tag == "fine_driven":
            p6_cats["driven"][cid] = rec
        elif tag == "finest_driven":
            p6_finest["driven"][cid] = rec
        elif tag == "fine_eta_trail":
            p6_cats["eta_trail"][cid] = rec
        elif tag.startswith("fine_switch_"):
            p6_cats["switches"][cid] = rec
        elif tag.startswith("fine_abl_"):
            p6_cats["ablations"][cid] = rec

    # Unified kinematic classifiers
    clf_all = compute_classifier(list(p1.values()) + list(p1b.values()) + list(p5.values()) + list(p6.values()))
    clf_fine = compute_classifier([v for v in list(p5.values()) + list(p6.values()) if v["meta"]["n_corridor"] == 161])
    clf_finest = compute_classifier([v for v in p5.values() if v["meta"]["n_corridor"] == 201])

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
        "finest_gcrits": finest_gcrits,
        "finest_shifts_MPaK": finest_shifts,
        "finest_ratios": finest_ratios,
        "ultra_gcrits": ultra_gcrits,
        "ultra_shifts_MPaK": ultra_shifts,
        "ultra_ratios": ultra_ratios,
        "conv": conv,
        "fine_confirm": p6_cats,
        "finest_confirm": p6_finest,
        "ret_over_sink_classifier_all": clf_all,
        "ret_over_sink_classifier_fine": clf_fine,
        "ret_over_sink_classifier_finest": clf_finest,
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
        ax.set_title(f"{lbl} (t={float(d['t_end']):.0f} Myr, γ660=-2.5){extra}", fontsize=8.8)
    axes[-1].set_xlabel("Corridor arc distance s (km)")
    cbar = fig.colorbar(im, ax=axes, shrink=0.85, pad=0.025)
    cbar.set_label("Temperature (°C)")
    fig.suptitle("Dynamic Slab Morphologies Across Global Annulus vs Matched Regional Box (161×73 Fine Mesh)", fontsize=11, y=0.995)
    fig.savefig(os.path.join(FIG_ROOT, "fig1_morphologies.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig2(summary):
    """fig2_phase_diagram.png: 201x89 & 161x73 phase boundaries + 3-mesh shift/offset decomposition."""
    fig, axes = plt.subplots(1, 3, figsize=(15.6, 4.7))
    colors = {
        "R_free": "#1f77b4", "G_free": "#2ca02c", "P_free": "#17becf",
        "G_pin":  "#d62728", "P_pin":  "#ff7f0e", "R_pin":  "#9467bd", "R_fix": "#333333",
    }
    markers = {
        "R_free": "o", "G_free": "s", "P_free": "^",
        "G_pin": "s", "P_pin": "^", "R_pin": "o", "R_fix": "D",
    }

    for ax, key, title in [
        (axes[0], "finest_gcrits", "Finest Mesh (201×89, bisected ≤0.0625 MPa/K)"),
        (axes[1], "fine_gcrits", "Fine Mesh (161×73, bisected ≤0.0625 MPa/K)"),
    ]:
        gmap = summary.get(key, {})
        for fam in ["G_free", "R_free", "G_pin", "R_pin", "R_fix"]:
            info = gmap.get(fam)
            if not info:
                continue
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
        ax.set_ylim(-0.04, 0.72)
        ax.grid(alpha=0.25)
        ax.legend(fontsize=8.2, ncol=2, loc="upper left")

    # Panel C: Multi-mesh shift & offset decomposition (121x57 vs 161x73 vs 201x89)
    ax = axes[2]
    bsh = summary.get("base_shifts_MPaK", {})
    fsh = summary.get("fine_shifts_MPaK", {})
    fnsh = summary.get("finest_shifts_MPaK", {})
    keys = ["R_free_to_R_fix", "R_free_to_R_pin", "G_free_to_G_pin", "G_free_minus_R_free", "G_pin_minus_R_pin"]
    labels = ["R_free→\nR_fix", "R_free→\nR_pin", "G_free→\nG_pin", "G_free−\nR_free", "G_pin−\nR_pin"]
    x = np.arange(len(keys))
    w = 0.26
    for off, sh_map, col, lbl in [
        (-w, bsh,  "#4c72b0", "121×57"),
        (0.0, fsh, "#dd8452", "161×73"),
        (+w, fnsh, "#c44e52", "201×89"),
    ]:
        mids, los, his = [], [], []
        for k in keys:
            v = sh_map.get(k)
            if v:
                m = v["midpoint"]
                mids.append(m)
                los.append(max(0.0, m - v["bound_lo"]))
                his.append(max(0.0, v["bound_hi"] - m))
            else:
                mids.append(0.0); los.append(0.0); his.append(0.0)
        ax.bar(x + off, mids, width=w, color=col, alpha=0.85, label=lbl)
        ax.errorbar(x + off, mids, yerr=[los, his], fmt="none", ecolor="k", capsize=2.8, lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.2)
    ax.set_ylabel("Δγ660^crit (MPa/K)")
    ax.set_title("Multi-Mesh Shift & Offset Decomposition\n(bars: fixed-mesh bisection bounds)", fontsize=9.5)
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

    # Panel A: Exact R_driven(v_OP(t)) equivalence bias (161x73 & 201x89)
    ax = axes[0]
    eq = fc["equiv"]
    eq_fn = summary.get("finest_confirm", {}).get("equiv", {})
    gx, rx, cols = [], [], []
    for k, r in sorted(eq.items()):
        if "g_f_lm_30" in r:
            gx.append(r["g_f_lm_30"]); rx.append(r["f_lm_30"])
            cols.append("#d62728" if "G_pin" in k else "#2ca02c")
    gx2, rx2, cols2 = [], [], []
    for k, r in sorted(eq_fn.items()):
        if "g_f_lm_30" in r:
            gx2.append(r["g_f_lm_30"]); rx2.append(r["f_lm_30"])
            cols2.append("#d62728" if "G_pin" in k else "#2ca02c")
    if gx:
        ax.scatter(gx, rx, c=cols, s=62, marker="o", edgecolors="k", zorder=3, label="161×73 (n=%d)" % len(gx))
    if gx2:
        ax.scatter(gx2, rx2, c=cols2, s=74, marker="^", edgecolors="k", zorder=4, label="201×89 (n=%d)" % len(gx2))
    ax.plot([0, 0.72], [0, 0.72], "k--", lw=1.1, label="1:1 match")
    all_df = list(np.array(rx) - np.array(gx)) + list(np.array(rx2) - np.array(gx2))
    if all_df:
        ax.set_title(f"R_driven(v_OP(t)) Equivalence\nmean Δf_LM,30 = {float(np.mean(all_df)):+.3f}", fontsize=9.8)
    else:
        ax.set_title("R_driven(v_OP(t)) Equivalence", fontsize=9.8)
    ax.set_xlabel("Source global annulus G f_LM,30")
    ax.set_ylabel("Regional R_driven(v_OP(t)) f_LM,30")
    ax.set_xlim(-0.02, 0.72); ax.set_ylim(-0.02, 0.72)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    # Panel B: Constant-velocity R_driven(U_OP) at gamma=-3.5 (161x73 & 201x89)
    ax = axes[1]
    drv = fc["driven"]
    pts = [(r["op_bc_vel"], r["f_lm_30"]) for r in drv.values()]
    for cid, obj in p5.items():
        if cid.startswith("fine_R_fix_gm3p5"):
            pts.append((0.0, obj["summary"]["f_lm_30"]))
            break
    pts = sorted(set((round(x, 2), y) for x, y in pts))
    if pts:
        ax.plot([p[0] for p in pts], [p[1] for p in pts], "D-", color="#1f77b4", lw=1.7, ms=5.5, label="161×73")
    drv2 = summary.get("finest_confirm", {}).get("driven", {})
    pts2 = [(r["op_bc_vel"], r["f_lm_30"]) for r in drv2.values()]
    # Include R_fix at -3.60 (closest 201x89 point below -3.5) or -3.40 interpolated to -3.5
    if "finest_R_fix_gm3p4" in p5 and "finest_R_fix_gm3p6" in p5:
        f34 = p5["finest_R_fix_gm3p4"]["summary"]["f_lm_30"]
        f36 = p5["finest_R_fix_gm3p6"]["summary"]["f_lm_30"]
        pts2.append((0.0, 0.5 * (f34 + f36)))
    pts2 = sorted(set((round(x, 2), y) for x, y in pts2))
    if len(pts2) >= 2:
        ax.plot([p[0] for p in pts2], [p[1] for p in pts2], "^--", color="#d62728", lw=1.8, ms=6.2, label="201×89")
    ax.axhline(0.35, color="gray", ls=":")
    ax.axvline(0.0, color="k", ls="--", lw=0.8, alpha=0.5)
    ax.set_xlabel("Prescribed OP velocity U_OP (cm/yr; <0 retreat, >0 advance)")
    ax.set_ylabel("f_LM,30 (γ660 = -3.5 MPa/K)")
    ax.set_title("Externally Driven Regional OP (161×73 & 201×89)", fontsize=9.5)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    # Panel C: Mechanistic checks on 161x73 & 201x89 (G_2pl h_OP & Rigid craton G_pin_rig vs R_pin_rig)
    ax = axes[2]
    fc2 = summary.get("finest_confirm", {})
    specs = [
        ("G_2pl\nh=50km\n(-2.5)",  fc["two_plate"].get("fine_G2pl_h50_gm2p5"),   fc2.get("two_plate", {}).get("finest_G2pl_h50_gm2p5"),  "#2ca02c"),
        ("G_2pl\nh=260km\n(-2.5)", fc["two_plate"].get("fine_G2pl_h260_gm2p5"),  fc2.get("two_plate", {}).get("finest_G2pl_h260_gm2p5"), "#2ca02c"),
        ("G_pin_rig\ncraton\n(-3.5)", fc["rigid_op"].get("fine_G_pin_rig_gm3p5"), fc2.get("rigid_op", {}).get("finest_G_pin_rig_gm3p5"), "#d62728"),
        ("R_pin_rig\ncraton\n(-3.5)", fc["rigid_op"].get("fine_R_pin_rig_gm3p5"), fc2.get("rigid_op", {}).get("finest_R_pin_rig_gm3p5"), "#9467bd"),
    ]
    x = np.arange(len(specs))
    w = 0.36
    for i, (lbl, r1, r2, col) in enumerate(specs):
        if r1:
            ax.bar(i - w/2, r1["f_lm_30"], width=w, color=col, alpha=0.55, edgecolor="k", lw=0.6,
                   label="161×73" if i == 0 else None)
            ax.text(i - w/2, r1["f_lm_30"] + 0.015, f"{r1['f_lm_30']:.2f}\n|{abs(r1['v_op']):.2f}|",
                    ha="center", va="bottom", fontsize=6.6)
        if r2:
            ax.bar(i + w/2, r2["f_lm_30"], width=w, color=col, alpha=0.92, edgecolor="k", lw=0.6,
                   label="201×89" if i == 0 else None)
            ax.text(i + w/2, r2["f_lm_30"] + 0.015, f"{r2['f_lm_30']:.2f}\n|{abs(r2['v_op']):.2f}|",
                    ha="center", va="bottom", fontsize=6.6)
    ax.set_xticks(x)
    ax.set_xticklabels([s[0] for s in specs], fontsize=7.8)
    ax.axhline(0.35, color="gray", ls=":")
    ax.set_ylim(0.0, 0.78)
    ax.set_ylabel("f_LM,30  (text: f, |v_OP| cm/yr)")
    ax.set_title("2-Plate & Rigid Craton Checks (161×73 vs 201×89)", fontsize=9.4)
    ax.grid(axis="y", alpha=0.25)
    ax.legend(fontsize=7.8, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_ROOT, "fig3_mechanisms_and_driven.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def plot_fig4(summary, p1, p1b, p5, p6):
    """fig4_convergence_and_collapse.png: Spatial convergence at gamma=-2.5, multi-mesh g_crit drift,
    dt convergence, and kinematic collapse."""
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.6))
    conv = summary["conv"]

    # Panel A: 4-level spatial convergence at gamma=-2.5 MPa/K
    ax = axes[0, 0]
    grids = [("coarse", 91), ("base", 121), ("fine", 161), ("finest", 201)]
    fstyles = [("R_free", "#1f77b4", "o"), ("G_free", "#2ca02c", "s"),
               ("G_pin", "#d62728", "s"), ("R_pin", "#9467bd", "o"), ("R_fix", "#333333", "D")]
    for fam, col, mk in fstyles:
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
    ax.set_title("(a) 4-Level Spatial Convergence at γ660 = -2.5 MPa/K", fontsize=10)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2)

    # Panel B: Multi-mesh critical Clapeyron slope drift (121x57 -> 161x73 -> 201x89 -> 251x113)
    ax = axes[0, 1]
    mesh_maps = [
        (121, "121×57", summary.get("base_gcrits", {})),
        (161, "161×73", summary.get("fine_gcrits", {})),
        (201, "201×89", summary.get("finest_gcrits", {})),
        (251, "251×113", summary.get("ultra_gcrits", {})),
    ]
    used_x = set()
    for fam, col, mk in fstyles:
        xs, ys, yerr = [], [], []
        for nc, _, gmap in mesh_maps:
            g35 = gmap.get(fam, {}).get("thresholds", {}).get("0.35")
            if g35:
                xs.append(nc); ys.append(g35["g_mid"]); yerr.append(g35["half_width"])
                used_x.add(nc)
        if xs:
            ax.errorbar(xs, ys, yerr=yerr, marker=mk, color=col, lw=1.8, capsize=3.5, label=fam)
    x_ticks = sorted(used_x)
    x_lbls = {121: "121×57", 161: "161×73", 201: "201×89", 251: "251×113"}
    ax.set_xticks(x_ticks)
    ax.set_xticklabels([x_lbls[k] for k in x_ticks])
    ax.set_xlabel("Corridor mesh resolution")
    ax.set_ylabel("Critical Clapeyron slope γ660^crit (MPa/K)")
    ax.set_title("(b) Critical Boundary Mesh Drift (error bars: bisection width)", fontsize=10)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2)

    # Panel C: Temporal convergence (121x57, gamma=-2.5)
    ax = axes[1, 0]
    for fam, col in [("R_free", "#1f77b4"), ("G_free", "#2ca02c")]:
        pts = sorted((v["dt_max"], v["f_lm_30"]) for k, v in conv.items()
                     if v["tag"] == "dt" and k.endswith(f"_{fam}"))
        if pts:
            ax.semilogx([p[0] for p in pts], [p[1] for p in pts], "o-", color=col, lw=1.8, label=fam)
    ax.axhline(0.35, color="gray", ls=":")
    ax.set_xlabel("Max timestep Δt_max (Myr)")
    ax.set_ylabel("f_LM,30 (γ660 = -2.5 MPa/K)")
    ax.set_title("(c) Temporal Convergence (121×57)", fontsize=10)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)

    # Panel D: Overriding-plate retreat speed |v_OP| across meshes at gamma=-2.5 (mechanism of mesh drift)
    ax = axes[1, 1]
    for fam, col, mk in fstyles:
        xs, ys = [], []
        for gname, nc in grids:
            cid = f"grid_{gname}_{fam}_gm2p5"
            if cid in conv:
                xs.append(nc)
                ys.append(abs(conv[cid]["v_op"]))
        if xs:
            ax.plot(xs, ys, marker=mk, color=col, lw=1.8, label=fam)
    ax.set_xticks([91, 121, 161, 201])
    ax.set_xticklabels(["91×45", "121×57", "161×73", "201×89"])
    ax.set_xlabel("Corridor mesh resolution (ds_trench: 55 → 25 km)")
    ax.set_ylabel("|v_OP| mean retreat speed (cm/yr)")
    ax.set_title("(d) OP Retreat Speed Drift at γ660 = -2.5 (h_crust = 25 km)", fontsize=10)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8, ncol=2)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_ROOT, "fig4_convergence_and_collapse.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


def main():
    summary, p1, p1b, p5, p6 = build_summary()
    print("=== Summary counts ===", summary["counts"])
    for label, gkey, skey, rkey in [
        ("Base 121x57", "base_gcrits", "base_shifts_MPaK", "base_ratios"),
        ("Fine 161x73", "fine_gcrits", "fine_shifts_MPaK", "fine_ratios"),
        ("Finest 201x89", "finest_gcrits", "finest_shifts_MPaK", "finest_ratios"),
        ("Ultra 251x113", "ultra_gcrits", "ultra_shifts_MPaK", "ultra_ratios"),
    ]:
        gmap = summary.get(gkey, {})
        if not gmap:
            continue
        print(f"=== {label} critical Clapeyron slopes (f_LM,30 = 0.35) ===")
        for fam, info in gmap.items():
            g35 = info["thresholds"].get("0.35")
            if g35:
                print(f"  {fam:8s}: g_crit={g35['g_crit']:.4f} (mid={g35['g_mid']:.4f} +/- {g35['half_width']:.4f}) "
                      f"bracket={g35['bracket']} f=[{g35['f_lo']:.3f}, {g35['f_hi']:.3f}]")
        smap = summary.get(skey, {})
        if smap:
            print(f"--- {label} shifts (MPa/K) ---")
            for k, v in smap.items():
                print(f"  {k:22s}: lin={v['linear']:+.4f} mid={v['midpoint']:+.4f} bounds=[{v['bound_lo']:+.4f}, {v['bound_hi']:+.4f}]")
        rmap = summary.get(rkey, {})
        if rmap:
            print(f"--- {label} ratios ---")
            for k, v in rmap.items():
                blo = f"{v['bound_lo']:.3f}" if v["bound_lo"] is not None else "None"
                bhi = f"{v['bound_hi']:.3f}" if v["bound_hi"] is not None else "None"
                print(f"  {k:22s}: lin={v['linear']:.3f} mid={v['midpoint']:.3f} bounds=[{blo}, {bhi}]")

    fn_c = summary.get("finest_confirm", {})
    if any(fn_c.values()):
        print("=== Finest 201x89 mechanistic confirmations ===")
        for cat, d in fn_c.items():
            for cid, r in sorted(d.items()):
                extra = f" (src={r['g_f_lm_30']:.3f}, df={r['df_lm_30']:+.3f})" if "df_lm_30" in r else ""
                print(f"  [{cat:9s}] {cid:32s}: mode={r['mode']} f30={r['f_lm_30']:.3f} v_op={r['v_op']:6.2f}{extra}")

    hc50 = {k: v for k, v in summary["conv"].items() if v["tag"] == "ctrl_hc50"}
    if hc50:
        print("=== Controlled h_crust=50 km mesh-drift test (R_free, gamma=-2.0) ===")
        for cid, r in sorted(hc50.items(), key=lambda kv: kv[1]["n_corr"]):
            print(f"  {cid:30s}: {r['n_corr']}x{r['nz']} mode={r['mode']} f30={r['f_lm_30']:.3f} v_op={r['v_op']:6.2f} v_sp={r['v_sp']:5.2f}")

    plot_fig1(p5)
    plot_fig2(summary)
    plot_fig3(summary, p5, p6)
    plot_fig4(summary, p1, p1b, p5, p6)
    print(f"=== Wrote data/analysis_summary.json and figures/fig1..fig4.png ===")


if __name__ == "__main__":
    main()
