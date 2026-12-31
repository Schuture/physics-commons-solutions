#!/usr/bin/env python3
"""
Aggregate all Tier-1 (exact bag-EOS CSS + Poisson-Boolean MC), 1D droplet_1d pairs,
and 3D scalar_fluid_3d matched-pair runs for PC-007008, compute exact S(da2)/S(da1)
and SSM-calibrated S ratios, verify convergence, and generate 3 publication-quality PNGs.

Run:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  TMPDIR=$PWD/.tmp/PC-007008 python3 submission/PC-007008/analyze_and_plot.py
"""

import csv
import glob
import json
import math
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(OUT_DIR, "data")
FIG_DIR = os.path.join(OUT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

# 1906.00480 Table 1 published references (da/a = 0.0059, L=960, N_b=8, R_*=480)
REF_1906 = {
    (0.24, 0.05): {"Uf_max": 0.036, "Uf_exp": 0.039, "Q_gw": 4.6e-8, "Q_exp": 1.2e-7, "S": 4.6e-8 / 1.2e-7},
    (0.24, 0.16): {"Uf_max": 0.074, "Uf_exp": 0.120, "Q_gw": 6.0e-7, "Q_exp": 9.5e-6, "S": 6.0e-7 / 9.5e-6},
    (0.24, 0.34): {"Uf_max": 0.066, "Uf_exp": 0.220, "Q_gw": 2.3e-7, "Q_exp": 1.2e-4, "S": 2.3e-7 / 1.2e-4},
    (0.44, 0.05): {"Uf_max": 0.066, "Uf_exp": 0.061, "Q_gw": 5.6e-7, "Q_exp": 7.2e-7, "S": 5.6e-7 / 7.2e-7},
    (0.44, 0.16): {"Uf_max": 0.150, "Uf_exp": 0.160, "Q_gw": 2.0e-5, "Q_exp": 3.7e-5, "S": 2.0e-5 / 3.7e-5},
    (0.44, 0.34): {"Uf_max": 0.180, "Uf_exp": 0.300, "Q_gw": 5.2e-5, "Q_exp": 4.2e-4, "S": 5.2e-5 / 4.2e-4},
    (0.44, 0.50): {"Uf_max": 0.190, "Uf_exp": 0.390, "Q_gw": 5.8e-5, "Q_exp": 1.2e-3, "S": 0.048},
}


def load_csv(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def load_3d_runs():
    runs = {}
    for p in sorted(glob.glob(os.path.join(DATA_DIR, "*_summary.json"))):
        name = os.path.basename(p).replace("_summary.json", "")
        with open(p) as f:
            s = json.load(f)
        ts_path = p.replace("_summary.json", "_ts.csv")
        ts = load_csv(ts_path) if os.path.exists(ts_path) else []
        s["name"] = name
        s["ts"] = ts
        # Compute peak Q_gw and late acoustic-window average (for f_sym < 0.02 or last 40% of t_fin)
        q_vals = [(float(r["t"]), float(r["f_sym"]), float(r["Q_gw"]), float(r["U_f"]), float(r["K"]),
                   float(r["v_perp2"]), float(r["v_par2"]), float(r["vw_eff"]))
                  for r in ts if float(r["Q_gw"]) > 0]
        if q_vals:
            s["Q_gw_peak"] = max(x[2] for x in q_vals)
            post = [x for x in q_vals if x[1] < 0.02]
            if not post:
                post = q_vals[-2:]
            s["Q_gw_post_mean"] = float(np.mean([x[2] for x in post]))
            s["t_last_fsym"] = q_vals[-1][1]
            # Late wall velocity (mean vw_eff over 0.02 <= f_sym <= 0.15)
            drop_w = [x[7] for x in q_vals if 0.02 <= x[1] <= 0.25 and x[7] > 0]
            s["vw_late_3d"] = float(np.mean(drop_w)) if drop_w else None
        else:
            s["Q_gw_peak"] = s["Q_gw_late"]
            s["Q_gw_post_mean"] = s["Q_gw_late"]
            s["t_last_fsym"] = None
            s["vw_late_3d"] = None
        # Early mean vw_eff over first 3 snapshots (pre-percolation)
        early_w = [float(r["vw_eff"]) for r in ts[:3] if float(r["vw_eff"]) > 0]
        s["vw_early_3d"] = float(np.mean(early_w)) if early_w else None
        # Interval-midpoint wall speed: -(f_sym[i]-f_sym[i-1]) / ((t[i]-t[i-1]) * 0.5*(A_wall[i]+A_wall[i-1]))
        # Avoids end-of-interval A_wall bias when A_wall shrinks rapidly near completion.
        vw_mid_series = []
        vw_raw_bulk = []
        prev_t, prev_f, prev_A = 0.0, s.get("f_sym_0", 1.0), None
        for r in ts:
            t_cur = float(r["t"])
            f_cur = float(r["f_sym"])
            A_cur = float(r["A_wall"])
            vw_raw = float(r["vw_eff"])
            if f_cur >= 0.10 and vw_raw > 0:
                vw_raw_bulk.append(vw_raw)
            if prev_A is not None and (prev_f >= 0.02 or f_cur >= 0.02):
                A_mid = 0.5 * (prev_A + A_cur)
                if A_mid > 1e-6 and t_cur > prev_t:
                    vw_m = -(f_cur - prev_f) / ((t_cur - prev_t) * A_mid)
                    if vw_m > 0:
                        vw_mid_series.append((0.5 * (prev_t + t_cur), 0.5 * (prev_f + f_cur), vw_m))
            prev_t, prev_f, prev_A = t_cur, f_cur, A_cur
        s["vw_mid_series"] = vw_mid_series
        s["vw_mid_max"] = float(max(x[2] for x in vw_mid_series)) if vw_mid_series else None
        s["vw_mid_min"] = float(min(x[2] for x in vw_mid_series)) if vw_mid_series else None
        s["vw_raw_bulk_max"] = float(max(vw_raw_bulk)) if vw_raw_bulk else None
        runs[name] = s
    return runs


def main():
    # 1. Load Tier-1, 1D pairs, and 3D runs
    t1 = json.load(open(os.path.join(OUT_DIR, "tier1_hydro_mc.json")))
    p1d_rows = load_csv(os.path.join(OUT_DIR, "droplet_1d_pairs.csv"))
    # Index 1D by (vw, alpha, da)
    p1d = {}
    for r in p1d_rows:
        key = (round(float(r["vw_target"]), 2), round(float(r["alpha"]), 2), round(float(r["da_over_a"]), 4))
        p1d[key] = {k: float(v) for k, v in r.items()}

    # Build CSS K_b lookup from Tier-1 for exact S_SSM
    css_kb = {}
    for r in t1["hydro_and_mc_rows"]:
        if r.get("valid"):
            css_kb[(round(r["vw"], 2), round(r["alpha_N"], 2), round(r["da_over_a"], 4))] = r["K_b"]

    runs = load_3d_runs()
    print(f"Loaded {len(runs)} 3D runs, {len(p1d)} 1D pairs")

    # 2. Match pairs sharing (prefix_family, vw, alpha, N, dx, N_bub, seed) with da=0.0059 as baseline
    groups = {}
    for name, s in runs.items():
        # Group by (vw_approx from name or alpha/eta match, N, dx, N_bub, seed, t_fin)
        # Extract vw from run name cleanly
        vw = None
        for tag, val in [("vw024", 0.24), ("vw044", 0.44), ("vw056", 0.56)]:
            if tag in name:
                vw = val
        if vw is None:
            continue
        alpha = round(s["alpha"], 2)
        da = round(s["da_over_a"], 4)
        s["vw_target"] = vw
        kb_1d = p1d.get((vw, alpha, da), {}).get("K_b", css_kb.get((vw, alpha, da), None))
        kb_css = css_kb.get((vw, alpha, da), kb_1d)
        s["K_b_1d"] = kb_1d
        s["K_b_css"] = kb_css
        # SSM estimate: Q_gw,exp = 3 * tilde_Omega_gw * K_b^2 (tilde_Omega_gw = 0.011 from 1704.05871 Table 4 vw=0.44)
        s["Q_gw_exp_ssm"] = (3.0 * 0.011 * kb_css * kb_css) if kb_css else None
        s["S_ssm"] = (s["Q_gw_late"] / s["Q_gw_exp_ssm"]) if s["Q_gw_exp_ssm"] else None
        # Also ratio using 1906.00480's exact Q_exp if available
        ref = REF_1906.get((vw, alpha), None)
        s["S_vs_1906_exp"] = (s["Q_gw_late"] / ref["Q_exp"]) if ref else None
        s["tag_2603"] = ("2603" in name)
        if "conv" in name:
            continue
        gkey = (vw, alpha, s["N"], round(s["dx"], 2), s["N_bub"], s["seed"], round(s["t_fin"], 1), s["tag_2603"])
        groups.setdefault(gkey, {})[da] = s

    pair_rows = []
    print("\n=== 3D MATCHED-PAIR SUMMARY ===")
    for gkey in sorted(groups.keys()):
        g = groups[gkey]
        if 0.0059 not in g:
            continue
        base = g[0.0059]
        vw, alpha, N, dx, Nb, seed, tfin, t2603 = gkey
        for da in sorted(g.keys()):
            if da == 0.0059:
                continue
            cur = g[da]
            q_rat = cur["Q_gw_late"] / base["Q_gw_late"]
            qp_rat = cur["Q_gw_peak"] / base["Q_gw_peak"]
            ql_rat = cur["Q_gw_last"] / base["Q_gw_last"]
            kb_rat = (cur["K_b_1d"] / base["K_b_1d"]) if (cur["K_b_1d"] and base["K_b_1d"]) else 1.0
            s_rat = q_rat / (kb_rat * kb_rat)
            sp_rat = qp_rat / (kb_rat * kb_rat)
            sl_rat = ql_rat / (kb_rat * kb_rat)
            u_rat = cur["U_f_max"] / base["U_f_max"]
            k_rat = cur["K_max"] / base["K_max"]
            vp_rat = (cur["v_perp2_max"] / base["v_perp2_max"]) if base["v_perp2_max"] > 0 else float("nan")
            within_2x = (0.5 <= s_rat <= 2.0)
            L_val = round(N * dx, 1)
            # Exclude small-box L=96 pairs where walls exceed c_s or fail to match v_w=0.44:
            # - (vw=0.44, alpha=0.05, L=96): 21.2% initial bubble volume, mismatched vw_eff=0.78/0.56
            # - (vw=0.44, alpha=0.16, L=96): 21.2% initial bubble volume, supersonic vw_eff=0.62-0.72 > c_s=0.577
            #   (superseded in the headline by the subsonic N=96, L=144 pair r96_vw044_a016)
            # Keep alternate-seed checks (seed != 42) separately tagged as seed_check.
            if seed != 42:
                role = "seed_check"
                is_headline = False
            elif vw == 0.44 and alpha in (0.05, 0.16) and L_val <= 100.0:
                role = "excluded_small_box"
                is_headline = False
            else:
                role = "headline"
                is_headline = True
            row = {
                "vw": vw, "alpha": alpha, "da_over_a": da, "N": N, "dx": dx, "L": L_val,
                "R_star": round(base["R_star"], 2), "t_fin": tfin, "seed": seed, "tag_2603": t2603,
                "gw_source": base.get("gw_source", "unknown"),
                "headline": is_headline,
                "role": role,
                "f_sym_0_base": base.get("f_sym_0"), "f_sym_0_cur": cur.get("f_sym_0"),
                "vw_early_base": base.get("vw_early_3d"), "vw_early_cur": cur.get("vw_early_3d"),
                "vw_mid_max_base": base.get("vw_mid_max"), "vw_mid_max_cur": cur.get("vw_mid_max"),
                "eta_base": base["eta"], "eta_cur": cur["eta"],
                "f_sym_end_base": base["t_last_fsym"], "f_sym_end_cur": cur["t_last_fsym"],
                "Uf_base": base["U_f_max"], "Uf_cur": cur["U_f_max"], "Uf_ratio": u_rat,
                "K_base": base["K_max"], "K_cur": cur["K_max"], "K_ratio": k_rat,
                "vperp2_ratio": vp_rat,
                "Q_late_base": base["Q_gw_late"], "Q_late_cur": cur["Q_gw_late"],
                "Q_last_base": base["Q_gw_last"], "Q_last_cur": cur["Q_gw_last"],
                "Kb_ratio": kb_rat,
                "S_ratio_late": s_rat, "S_ratio_last": sl_rat, "S_ratio_peak": sp_rat,
                "within_2x": within_2x,
                "dE_max_base": base["dE_rel_max"], "dE_max_cur": cur["dE_rel_max"],
            }
            pair_rows.append(row)
            tag = "HEADLINE" if is_headline else ("SEED-CHECK" if role == "seed_check" else "EXCLUDED-DIAG")
            print(f"[{tag:13s}] vw={vw:.2f} a={alpha:.2f} da={da:.4f} N={N}(L={L_val:.0f}) s={seed} src={row['gw_source']} | "
                  f"Uf {u_rat:.3f}x K {k_rat:.3f}x vperp2 {vp_rat:.3f}x | "
                  f"S_late={s_rat:.3f}x S_last={sl_rat:.3f}x S_peak={sp_rat:.3f}x | "
                  f"vw_mid_max={base.get('vw_mid_max', 0):.3f}/{cur.get('vw_mid_max', 0):.3f} | "
                  f"dE={max(base['dE_rel_max'], cur['dE_rel_max']):.2e}")

    print("\n=== COMPARISON WITH 1906.00480 TABLE 1 (BASELINE da/a=0.0059, FLUID-ONLY) ===")
    for name, s in sorted(runs.items()):
        if abs(s["da_over_a"] - 0.0059) > 1e-6:
            continue
        vw = s.get("vw_target")
        alpha = round(s["alpha"], 2)
        ref = REF_1906.get((vw, alpha))
        if ref:
            s_ours = s["Q_gw_late"] / ref["Q_exp"]
            print(f"{name:30s} R*={s['R_star']:4.1f} Q_late={s['Q_gw_late']:.3e} (1906 Q_gw={ref['Q_gw']:.2e}, Q_exp={ref['Q_exp']:.2e}) | S_ours={s_ours:.4f} vs 1906 S={ref['S']:.4f}")

    # Save summary CSV & JSON
    if pair_rows:
        with open(os.path.join(OUT_DIR, "results_3d_pairs.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()))
            w.writeheader()
            w.writerows(pair_rows)

    all_runs_summary = []
    for name, s in sorted(runs.items()):
        c = {k: v for k, v in s.items() if k not in ("ts", "vw_mid_series")}
        all_runs_summary.append(c)
    # Print dx=1.5 -> 1.0 convergence check if present
    c1 = runs.get("pilot64_vw044_a016_da0059")
    c2 = runs.get("conv96dx10_vw044_a016_da0059")
    conv_info = None
    if c1 and c2:
        # Compare at t=168 (common diagnostic time!)
        def at_t(r, tgt):
            hits = [x for x in r["ts"] if abs(float(x["t"]) - tgt) < 1.0 and float(x["Q_gw"]) > 0]
            return hits[0] if hits else None
        h1, h2 = at_t(c1, 168.0), at_t(c2, 168.0)
        conv_info = {
            "t_compare": 168.0,
            "dx15": {"N": 64, "dx": 1.5, "dt": 0.30, "U_f_max": c1["U_f_max"], "K_max": c1["K_max"],
                     "t168_Uf": float(h1["U_f"]) if h1 else None, "t168_Qgw": float(h1["Q_gw"]) if h1 else None,
                     "dE_max": c1["dE_rel_max"]},
            "dx10": {"N": 96, "dx": 1.0, "dt": 0.25, "U_f_max": c2["U_f_max"], "K_max": c2["K_max"],
                     "t168_Uf": float(h2["U_f"]) if h2 else None, "t168_Qgw": float(h2["Q_gw"]) if h2 else None,
                     "dE_max": c2["dE_rel_max"]},
        }
        print("\n=== CONVERGENCE dx=1.5 (N=64) -> dx=1.0 (N=96), IDENTICAL L=96 R*=48 ===")
        print(json.dumps(conv_info, indent=2))

    with open(os.path.join(OUT_DIR, "results_3d_runs.json"), "w") as f:
        json.dump({"runs": all_runs_summary, "pairs": pair_rows, "convergence_dx": conv_info}, f, indent=2)

    # 3. Figures!
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.28})

    # --- Fig 1: Tier-1 shock overlap + 1D droplet K_d/K_b & |v_{w,d}| ---
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    # (a) f_shock_hit = 1 - (vw/xi_sh)^3 vs vw
    ax = axes[0]
    t1_valid = [r for r in t1["hydro_and_mc_rows"] if r.get("valid") and abs(r["da_over_a"] - 0.0059) < 1e-6]
    for a_val, col, mk in [(0.05, "#1f77b4", "o"), (0.16, "#ff7f0e", "s"), (0.34, "#2ca02c", "^"), (0.50, "#d62728", "D")]:
        pts = sorted([(r["vw"], r["f_shock_hit1_exact"], r["f_shock_hit1_mc"]) for r in t1_valid if abs(r["alpha_N"] - a_val) < 1e-6])
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], f"-{mk}", color=col, lw=1.8, ms=6, label=rf"$\alpha={a_val:.2f}$ (exact)")
            ax.plot([p[0] for p in pts], [p[2] for p in pts], mk, color=col, mfc="none", ms=9, mew=1.2)
    ax.set_xlabel(r"Expanding wall speed $v_w$")
    ax.set_ylabel(r"Shock-overlap fraction $f_{\rm sh} = 1-(v_w/\xi_{\rm sh})^3$")
    ax.set_title("(a) 3D Poisson-Boolean shock overlap\n(open = 3D MC, $N_b=64$)")
    ax.set_ylim(0, 1.02)
    ax.legend(fontsize=8.5)

    # (b) 1D droplet K_d / K_b vs da/a
    ax = axes[1]
    for (vw, a_val, col, mk, ls) in [
        (0.24, 0.05, "#1f77b4", "o", "-"),
        (0.24, 0.16, "#ff7f0e", "s", "-"),
        (0.24, 0.34, "#2ca02c", "^", "-"),
        (0.44, 0.05, "#1f77b4", "o", "--"),
        (0.44, 0.16, "#ff7f0e", "s", "--"),
        (0.44, 0.34, "#2ca02c", "^", "--"),
        (0.44, 0.50, "#d62728", "D", "--"),
    ]:
        pts = sorted([(k[2], v["Kd_over_Kb"]) for k, v in p1d.items() if k[0] == vw and k[1] == a_val and v["Kd_over_Kb"] > 0])
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], linestyle=ls, marker=mk, color=col, lw=1.6, ms=5.5,
                    label=rf"$v_w={vw:.2f},\alpha={a_val:.2f}$")
    ax.axhline(1.0, color="k", lw=0.8, ls=":")
    ax.set_xlabel(r"$\delta a / a_0$")
    ax.set_ylabel(r"1D spherical droplet $K_d / K_b(R_{d0})$")
    ax.set_title(r"(b) 1D droplet kinetic efficiency ($R_{d0}=600$)")
    ax.legend(fontsize=7.2, ncol=2, loc="upper right")

    # (c) 1D droplet |v_{w,late}| vs da/a
    ax = axes[2]
    for (vw, a_val, col, mk, ls) in [
        (0.24, 0.05, "#1f77b4", "o", "-"),
        (0.24, 0.16, "#ff7f0e", "s", "-"),
        (0.24, 0.34, "#2ca02c", "^", "-"),
        (0.44, 0.05, "#1f77b4", "o", "--"),
        (0.44, 0.16, "#ff7f0e", "s", "--"),
        (0.44, 0.34, "#2ca02c", "^", "--"),
        (0.44, 0.50, "#d62728", "D", "--"),
    ]:
        pts = sorted([(k[2], v["vw_drop_abs"]) for k, v in p1d.items() if k[0] == vw and k[1] == a_val and v["vw_drop_abs"] > 0])
        if pts:
            ax.plot([p[0] for p in pts], [p[1] for p in pts], linestyle=ls, marker=mk, color=col, lw=1.6, ms=5.5,
                    label=rf"$v_w={vw:.2f},\alpha={a_val:.2f}$")
    ax.set_xlabel(r"$\delta a / a_0$")
    ax.set_ylabel(r"1D late droplet speed $|v_{w,\rm late}|$")
    ax.set_title("(c) 1D droplet speed (matched $\\eta$)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_tier1_shock_and_1d.png"), dpi=160)
    plt.close(fig)

    # --- Fig 2: Headline 3D fluid-only S(da/a) / S(0.0059) vs factor-of-2 band! ---
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))
    ax = axes[0]
    ax.axhspan(0.5, 2.0, color="#2ca02c", alpha=0.12, label="Factor-of-2 band $[0.5, 2.0]$")
    ax.axhline(1.0, color="k", lw=1.0, ls="--")
    # Plot S_ratio_late for headline pairs, seed checks, and excluded small-box diagnostics
    std_pairs = [r for r in pair_rows if not r["tag_2603"] and r["role"] == "headline"]
    seed_pairs = [r for r in pair_rows if not r["tag_2603"] and r["role"] == "seed_check"]
    excl_pairs = [r for r in pair_rows if not r["tag_2603"] and r["role"] == "excluded_small_box"]
    for vw, col, mk in [(0.24, "#d62728", "s"), (0.44, "#1f77b4", "o"), (0.56, "#9467bd", "^")]:
        p059 = sorted([(r["alpha"], r["S_ratio_late"], r["N"]) for r in std_pairs if r["vw"] == vw and abs(r["da_over_a"] - 0.059) < 0.002])
        if p059:
            ax.plot([p[0] for p in p059], [p[1] for p in p059], f"-{mk}", color=col, lw=2.0, ms=8,
                    label=rf"$v_w={vw:.2f}$, $\delta a/a=0.059$ (headline)")
        p100 = sorted([(r["alpha"], r["S_ratio_late"], r["N"]) for r in std_pairs if r["vw"] == vw and abs(r["da_over_a"] - 0.10) < 0.005])
        if p100:
            ax.plot([p[0] for p in p100], [p[1] for p in p100], f"--{mk}", color=col, mfc="none", lw=1.6, ms=9, mew=1.6,
                    label=rf"$v_w={vw:.2f}$, $\delta a/a=0.100$ (headline)")
    if seed_pairs:
        ax.plot([r["alpha"] for r in seed_pairs], [r["S_ratio_late"] for r in seed_pairs],
                "D", color="#1f77b4", mfc="none", ms=8.5, mew=1.7, linestyle="none",
                label=r"$v_w=0.44$, $L=144$ seed 101 check")
    if excl_pairs:
        ax.plot([r["alpha"] for r in excl_pairs], [r["S_ratio_late"] for r in excl_pairs],
                "x", color="#7f7f7f", ms=8.5, mew=1.8, linestyle="none",
                label=r"Excluded $L=96$ diag. ($\alpha=0.05, 0.16$)")
    ax.set_xlabel(r"Transition strength $\alpha_N$")
    ax.set_ylabel(r"$S(\delta a/a)\ /\ S(0.0059)$")
    ax.set_title(r"(a) 3D fluid-only GW suppression ratio (fixed $M^2, \ell_w$)")
    ax.set_yscale("log")
    ax.set_ylim(0.35, 3.0)
    ax.set_xlim(0.02, 0.54)
    ax.legend(fontsize=7.8, loc="best")

    # (b) U_f,max / U_f,base and K_max / K_base
    ax = axes[1]
    ax.axhline(1.0, color="k", lw=1.0, ls="--")
    for vw, col, mk in [(0.24, "#d62728", "s"), (0.44, "#1f77b4", "o")]:
        p059 = sorted([(r["alpha"], r["K_ratio"], r["Uf_ratio"]) for r in std_pairs if r["vw"] == vw and abs(r["da_over_a"] - 0.059) < 0.002])
        if p059:
            ax.plot([p[0] for p in p059], [p[1] for p in p059], f"-{mk}", color=col, lw=1.9, ms=7.5, label=rf"$K_{{\max}}$ ratio ($v_w={vw:.2f}$)")
            ax.plot([p[0] for p in p059], [p[2] for p in p059], f":{mk}", color=col, mfc="none", lw=1.6, ms=7.5, label=rf"$U_{{f,\max}}$ ratio ($v_w={vw:.2f}$)")
    if excl_pairs:
        ax.plot([r["alpha"] for r in excl_pairs], [r["K_ratio"] for r in excl_pairs],
                "x", color="#7f7f7f", ms=8.0, mew=1.8, linestyle="none",
                label=r"Excluded $L=96$ diag. $K_{\max}$ ($\alpha=0.05, 0.16$)")
        ax.plot([r["alpha"] for r in excl_pairs], [r["Uf_ratio"] for r in excl_pairs],
                "+", color="#7f7f7f", ms=8.5, mew=1.8, linestyle="none",
                label=r"Excluded $L=96$ diag. $U_{f,\max}$ ($\alpha=0.05, 0.16$)")
    ax.set_xlabel(r"Transition strength $\alpha_N$")
    ax.set_ylabel(r"Ratio $(\delta a/a = 0.059)\ /\ (0.0059)$")
    ax.set_title(r"(b) Kinetic fraction $K_{\max}$ & RMS fluid velocity $U_{f,\max}$ ratios")
    ax.set_ylim(0.65, 1.45)
    ax.set_xlim(0.02, 0.54)
    ax.legend(fontsize=7.6, loc="best")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_3d_matched_pairs.png"), dpi=160)
    plt.close(fig)

    # --- Fig 3: Flagship 3D time evolution (f_sym, U_f, Q_gw, and wall speed vs c_s) ---
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.2))
    ax_f, ax_u, ax_q, ax_v = axes[0, 0], axes[0, 1], axes[1, 0], axes[1, 1]
    plot_specs = [
        ("r96_vw024_a034_da0059", r"$v_w=0.24,\alpha=0.34,0.0059$ ($L=144$)", "#d62728", "-"),
        ("r96_vw024_a034_da059",  r"$v_w=0.24,\alpha=0.34,0.059$ ($L=144$)",  "#d62728", "--"),
        ("r96_vw044_a016_da0059", r"$v_w=0.44,\alpha=0.16,0.0059$ ($L=144$)", "#ff7f0e", "-"),
        ("r96_vw044_a016_da059",  r"$v_w=0.44,\alpha=0.16,0.059$ ($L=144$)",  "#ff7f0e", "--"),
        ("r96_vw044_a034_da0059", r"$v_w=0.44,\alpha=0.34,0.0059$ ($L=144$)", "#1f77b4", "-"),
        ("r96_vw044_a034_da059",  r"$v_w=0.44,\alpha=0.34,0.059$ ($L=144$)",  "#1f77b4", "--"),
        ("r64_vw044_a050_da0059", r"$v_w=0.44,\alpha=0.50,0.0059$ ($L=96$)",  "#2ca02c", "-"),
        ("r64_vw044_a050_da059",  r"$v_w=0.44,\alpha=0.50,0.059$ ($L=96$)",   "#2ca02c", "--"),
    ]
    for name, lbl, col, ls in plot_specs:
        if name not in runs:
            continue
        ts = runs[name]["ts"]
        Rstar = runs[name]["R_star"]
        t = np.array([float(r["t"]) / Rstar for r in ts])
        fs = np.array([float(r["f_sym"]) for r in ts])
        uf = np.array([float(r["U_f"]) for r in ts])
        qg = np.array([float(r["Q_gw"]) for r in ts])
        ax_f.plot(t, fs, linestyle=ls, color=col, lw=1.7, label=lbl)
        ax_u.plot(t, uf, linestyle=ls, color=col, lw=1.7, label=lbl)
        m = qg > 0
        ax_q.plot(t[m], qg[m], linestyle=ls, marker="o", ms=3.2, color=col, lw=1.5, label=lbl)
        vwm = runs[name].get("vw_mid_series", [])
        if vwm:
            ax_v.plot([x[0] / Rstar for x in vwm], [x[2] for x in vwm], linestyle=ls, color=col, lw=1.7, label=lbl)
    # Also show excluded L=96 (0.44, 0.16) wall speed in panel (d) for direct comparison with c_s
    for name, lbl, ls in [
        ("pilot64_vw044_a016_da0059", r"Excl. $L=96$: $\alpha=0.16, 0.0059$", "-"),
        ("pilot64_vw044_a016_da059",  r"Excl. $L=96$: $\alpha=0.16, 0.059$",  "--"),
    ]:
        if name in runs and runs[name].get("vw_mid_series"):
            Rstar = runs[name]["R_star"]
            vwm = runs[name]["vw_mid_series"]
            ax_v.plot([x[0] / Rstar for x in vwm], [x[2] for x in vwm], linestyle=ls, color="#7f7f7f", lw=1.4, alpha=0.85, label=lbl)
    ax_v.axhline(1.0 / math.sqrt(3.0), color="k", lw=1.2, ls=":", label=r"Sound speed $c_s = 0.577$")
    ax_v.axhline(0.44, color="#ff7f0e", lw=0.9, ls="-.", alpha=0.55)
    ax_f.set_xlabel(r"$t / R_*$"); ax_f.set_ylabel(r"False-vacuum fraction $f_{\rm sym}(t)$")
    ax_f.set_title("(a) Phase transition completion & droplets")
    ax_f.legend(fontsize=7.0, loc="upper right")
    ax_u.set_xlabel(r"$t / R_*$"); ax_u.set_ylabel(r"RMS fluid velocity $\overline{U}_f(t)$")
    ax_u.set_title("(b) Fluid kinetic evolution")
    ax_q.set_xlabel(r"$t / R_*$"); ax_q.set_ylabel(r"$Q_{\rm gw} = [\Omega_{\rm gw}/(H_n t)]/(H_n R_*)$")
    ax_q.set_yscale("log")
    ax_q.set_title("(c) Fluid-only acoustic GW power")
    ax_v.set_xlabel(r"$t / R_*$"); ax_v.set_ylabel(r"Midpoint wall speed $v_{w,\rm mid}(t)$ ($f_{\rm sym} \geq 0.02$)")
    ax_v.set_title(r"(d) Subsonic wall-speed verification vs $c_s = 1/\sqrt{3}$")
    ax_v.set_ylim(0.0, 0.78)
    ax_v.legend(fontsize=6.8, loc="upper right", ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_3d_timeseries.png"), dpi=160)
    plt.close(fig)
    print(f"Saved 3 figures to {FIG_DIR}")


if __name__ == "__main__":
    main()
