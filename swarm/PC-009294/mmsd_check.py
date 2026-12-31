#!/usr/bin/env python3
"""Paired step-rule comparison (mmsd=1 vs mmsd=0 at f_P=0.5 through phi=0.595).

Reads only the separate step-rule runs in data/mmsd_check/. Never modifies
the historical summary_points.csv archive. Compares archived and newly simulated
curves on identical grids and computes paired seed-level shifts.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from analyze import (
    bootstrap_fits,
    interp_crossing_and_slope,
    load_runs,
    retained_points,
    standard_error,
    summarize_groups,
)
from endpoint_check import direct_halves
from run_sweep import MMSD_CHECK_RUNS

HERE = Path(__file__).resolve().parent
RAW = HERE / "data" / "mmsd_check"
BASE_KEY = (512, "power3", 0.2, 0.0, 0.5)


def read_runs(raw, seeds_filter=None):
    groups = load_runs(raw)
    expected = {}
    for phi, eq, prod, seeds in MMSD_CHECK_RUNS:
        use_seeds = [s for s in seeds if seeds_filter is None or s in seeds_filter]
        if not use_seeds:
            continue
        for mmsd in (0, 1):
            expected[BASE_KEY + (mmsd, phi)] = (eq, prod, use_seeds)
    if set(groups) != set(expected):
        missing = sorted(set(expected) - set(groups))
        extra = sorted(set(groups) - set(expected))
        raise ValueError(f"Group mismatch: missing={missing}, extra={extra}")
    for key, runs in groups.items():
        eq, prod, seeds = expected[key]
        mmsd = key[5]
        if sorted(m["seed"] for m, *_ in runs) != sorted(seeds):
            raise ValueError(f"Seed mismatch at {key}: expected {seeds}")
        for m, curve, gaps, _ in runs:
            if (m["eq_sweeps"], m["prod_sweeps"]) != (eq, prod):
                raise ValueError(f"Schedule mismatch at {key}, seed {m['seed']}")
            assert m["N"] == 512 and m["n_free"] == 256 and m["n_planar"] == 256
            assert m["dmax_swap"] == 0 and m["stratified"] == 1
            assert abs(m["delta"] - 0.23) < 1e-4
            assert m["max_plane_err"] < 1e-9
            ratio = m["dl_planar"] / m["dl_free"]
            expected_ratio = np.sqrt(1.5) if mmsd == 1 else 1.0
            np.testing.assert_allclose(ratio, expected_ratio, rtol=1e-6, atol=1e-6)
            assert Path(gaps).is_file()
            assert curve.lag.is_monotonic_increasing and curve.lag.is_unique and (curve.cnt > 0).all()
            assert curve.lag.min() == 1 and 0.9 * prod <= curve.lag.max() <= prod
            assert np.isfinite(curve.fs1_all).all()
            assert np.isfinite(m["k1_eff"]) and abs(m["k1_eff"] - 2 * np.pi) < 0.06
    return groups


def summarize_points(groups):
    """Build per-run and pooled rows for all mmsd_check runs."""
    fields = (
        "mmsd", "phi", "n_runs", "eq_max", "max_prod", "fs1_min", "end_lag",
        "tau1", "log10_tau1", "log10_tau1_se", "tau1_1e", "log10_tau1_1e", "beta1",
        "log10_tau0", "log10_tau1_rel", "log10_tau_free", "log10_tau_planar",
        "planar_free_ratio", "tau_h1", "tau_h2", "aging_ratio",
        "Z_exp", "Z_lin", "Z_BMCSL", "Z_se", "dl_free", "dl_planar", "acc_t", "acc_sw",
    )
    rows = []
    pooled_by_mmsd = {0: [], 1: []}
    single_by_seed = {}

    for key, runs in sorted(groups.items()):
        mmsd, phi = key[5], key[6]
        indiv_rows = []
        for run in sorted(runs, key=lambda r: r[0]["seed"]):
            m, curve, gaps, _ = run
            single = summarize_groups({key: [run]}, n_boot=0).iloc[0]
            # Independent check of 1/e crossing and Z_exp
            below = np.flatnonzero(curve.fs1_all.to_numpy() <= np.exp(-1))
            if len(below):
                j = below[0]
                assert j > 0
                pair = curve.iloc[[j, j - 1]]
                log_cross = np.interp(np.exp(-1), pair.fs1_all, np.log10(pair.lag))
                np.testing.assert_allclose(single.log10_tau1_1e, log_cross)
            bins = pd.read_csv(gaps).query("type == 'gap' and x < 0.02")
            np.testing.assert_allclose(bins.x, (np.arange(10) + 0.5) * 0.002)
            gx, gy = bins.x.to_numpy(), np.log(bins.val.to_numpy())
            slope = np.dot(gx - gx.mean(), gy - gy.mean()) / np.sum((gx - gx.mean()) ** 2)
            np.testing.assert_allclose(single.Z_exp, 1 + np.exp(gy.mean() - slope * gx.mean()))

            h1, h2, hratio = direct_halves([run])
            rec = {
                "profile": f"seed_{m['seed']}",
                "seed": int(m["seed"]),
                **{col: single[col] for col in fields},
                "log10_tau1_se_runs": np.nan,
                "tau_h1_1e": h1,
                "tau_h2_1e": h2,
                "aging_ratio_1e": hratio,
            }
            rows.append(rec)
            indiv_rows.append(rec)
            single_by_seed.setdefault((int(m["seed"]), mmsd), []).append(rec)

        pooled = summarize_groups({key: runs}, n_boot=300, seed=0).iloc[0]
        h1, h2, hratio = direct_halves(runs)
        indiv_y = np.array([r["log10_tau1"] for r in indiv_rows], float)
        se_runs = float(np.std(indiv_y, ddof=1) / np.sqrt(len(indiv_y))) if len(indiv_y) > 1 else np.nan
        prec = {
            "profile": "pooled",
            "seed": np.nan,
            **{col: pooled[col] for col in fields},
            "log10_tau1_se_runs": se_runs,
            "tau_h1_1e": h1,
            "tau_h2_1e": h2,
            "aging_ratio_1e": hratio,
        }
        rows.append(prec)
        pooled_by_mmsd[mmsd].append(prec)

    points_df = pd.DataFrame(rows)
    pooled_dfs = {m: pd.DataFrame(v).sort_values("phi").reset_index(drop=True)
                  for m, v in pooled_by_mmsd.items()}
    return points_df, pooled_dfs, single_by_seed


def compute_paired(points_df):
    """Compute paired mmsd=1 minus mmsd=0 differences per seed and mean across seeds."""
    singles = points_df.loc[points_df.seed.notna()].copy()
    singles["seed"] = singles["seed"].astype(int)
    m0 = singles.loc[singles.mmsd == 0].set_index(["phi", "seed"])
    m1 = singles.loc[singles.mmsd == 1].set_index(["phi", "seed"])
    common = m0.index.intersection(m1.index)
    rows = []
    cols = [
        ("d_log10_tau1", "log10_tau1"),
        ("d_log10_tau1_1e", "log10_tau1_1e"),
        ("d_log10_tau1_rel", "log10_tau1_rel"),
        ("d_log10_tau_free", "log10_tau_free"),
        ("d_log10_tau_planar", "log10_tau_planar"),
        ("d_beta1", "beta1"),
        ("d_Z_exp", "Z_exp"),
    ]
    for phi, seed in sorted(common):
        r0, r1 = m0.loc[(phi, seed)], m1.loc[(phi, seed)]
        rec = {
            "phi": phi, "seed": str(seed),
            "y_mmsd0": r0["log10_tau1"], "y_mmsd1": r1["log10_tau1"],
            "dl_free_ratio": r1["dl_free"] / r0["dl_free"],
            "dl_planar_ratio": r1["dl_planar"] / r0["dl_planar"],
        }
        for out_c, in_c in cols:
            rec[out_c] = float(r1[in_c] - r0[in_c])
        rows.append(rec)
    df = pd.DataFrame(rows)
    # Summary per phi across seeds
    summary_rows = []
    for phi, sub in df.groupby("phi"):
        rec = {
            "phi": phi, "seed": "mean",
            "y_mmsd0": sub["y_mmsd0"].mean(), "y_mmsd1": sub["y_mmsd1"].mean(),
            "dl_free_ratio": sub["dl_free_ratio"].mean(),
            "dl_planar_ratio": sub["dl_planar_ratio"].mean(),
        }
        se_rec = {
            "phi": phi, "seed": "se",
            "y_mmsd0": sub["y_mmsd0"].std(ddof=1) / np.sqrt(len(sub)) if len(sub) > 1 else np.nan,
            "y_mmsd1": sub["y_mmsd1"].std(ddof=1) / np.sqrt(len(sub)) if len(sub) > 1 else np.nan,
            "dl_free_ratio": np.nan,
            "dl_planar_ratio": np.nan,
        }
        for out_c, _ in cols:
            rec[out_c] = sub[out_c].mean()
            se_rec[out_c] = sub[out_c].std(ddof=1) / np.sqrt(len(sub)) if len(sub) > 1 else np.nan
        summary_rows.extend([rec, se_rec])
    return pd.concat([df, pd.DataFrame(summary_rows)], ignore_index=True)


def fit_series_slopes(label, series, targets=(4.5, 5.0, 5.3, 5.5, 5.7), nboot=400, seed=123,
                      se_col="log10_tau1_se", clock="sweeps", time_col="log10_tau1"):
    """Compute quadratic/PCHIP/secant/1e slopes and conditional bootstrap SEs for one series."""
    sub = series.dropna(subset=[time_col]).sort_values("phi")
    phi = sub["phi"].to_numpy(float)
    y = sub[time_col].to_numpy(float)
    y1e = sub["log10_tau1_1e"].to_numpy(float) if clock == "sweeps" else np.full_like(y, np.nan)
    z = sub["Z_exp"].to_numpy(float)
    zb = sub["Z_BMCSL"].to_numpy(float)
    se = sub[se_col].to_numpy(float) if se_col in sub.columns else np.full_like(y, np.nan)
    use_boot = nboot if np.all(np.isfinite(se) & (se > 0)) else 0
    rng = np.random.default_rng(seed)

    rows = []
    for t in targets:
        rp = interp_crossing_and_slope(phi, y, t)
        if rp is None:
            continue
        rz = interp_crossing_and_slope(z, y, t)
        rzb = interp_crossing_and_slope(zb, y, t)
        rp1e = interp_crossing_and_slope(phi, y1e, t) if clock == "sweeps" else None

        m_phi_se = m_Z_se = m_Zb_se = m_phi_lin_se = np.nan
        n_phi = n_Z = 0
        if use_boot:
            noise = rng.normal(0.0, se, (use_boot, len(phi)))
            ys = y + noise
            bp = bootstrap_fits(phi, ys, t)
            bz = bootstrap_fits(z, ys, t)
            bzb = bootstrap_fits(zb, ys, t)
            m_phi_se = standard_error(bp["m_quad"])
            m_Z_se = standard_error(bz["m_quad"])
            m_Zb_se = standard_error(bzb["m_quad"])
            m_phi_lin_se = standard_error(bp["m_lin"])
            n_phi = int(np.isfinite(bp["m_quad"]).sum())
            n_Z = int(np.isfinite(bz["m_quad"]).sum())

        rows.append({
            "series": label,
            "clock": clock,
            "target": t,
            "n_pts": len(phi),
            "fit_phi": " ".join(f"{v:g}" for v in rp["anchors"]),
            "phi_lo": rp["bracket_lo"],
            "phi_hi": rp["bracket_hi"],
            "phi_g": rp["xg_pchip"],
            "phi_g_quad": rp["xg_quad"],
            "m_phi_quad": rp["m_quad"],
            "m_phi_se": m_phi_se,
            "m_phi_pchip": rp["m_pchip"],
            "m_phi_lin": rp["m_lin"],
            "m_phi_lin_se": m_phi_lin_se,
            "m_phi_1e": rp1e["m_quad"] if rp1e else np.nan,
            "Z_g": rz["xg_pchip"] if rz else np.nan,
            "Z_g_quad": rz["xg_quad"] if rz else np.nan,
            "m_Z_quad": rz["m_quad"] if rz else np.nan,
            "m_Z_se": m_Z_se,
            "m_Zb_quad": rzb["m_quad"] if rzb else np.nan,
            "m_Zb_se": m_Zb_se,
            "n_phi": n_phi,
            "n_Z": n_Z,
        })
    return rows


def compute_slopes(pooled_dfs, single_by_seed):
    pts = retained_points(pd.read_csv(HERE / "data" / "summary_points.csv", float_precision="round_trip"))
    arch_u = pts.query("N==512 and dist=='power3' and f_R==0 and f_P==0 and mmsd==0").dropna(subset=["tau1"])
    arch_0 = pts.query("N==512 and dist=='power3' and f_R==0 and f_P==0.5 and mmsd==0").dropna(subset=["tau1"])
    arch_1 = pts.query("N==512 and dist=='power3' and f_R==0 and f_P==0.5 and mmsd==1").dropna(subset=["tau1"])
    arch_8 = pts.query("N==512 and dist=='power3' and f_R==0 and f_P==0.8 and mmsd==0").dropna(subset=["tau1"])

    win5 = [0.50, 0.53, 0.55, 0.57, 0.585]
    arch_0_win5 = arch_0.loc[arch_0.phi.isin(win5)]
    new_0 = pooled_dfs[0]
    new_1 = pooled_dfs[1]
    new_0_win5 = new_0.loc[new_0.phi.isin(win5)]
    new_1_win5 = new_1.loc[new_1.phi.isin(win5)]

    # Diagnostic hybrid: archived mmsd=1 (0.50..0.585) extended with new pooled 0.595
    pt_595 = new_1.loc[np.isclose(new_1.phi, 0.595)]
    arch_1_ext = pd.concat([arch_1, pt_595], ignore_index=True).sort_values("phi")

    rows = []
    specs = [
        ("archive_fP0", arch_u, "log10_tau1_se"),
        ("archive_mmsd0", arch_0, "log10_tau1_se"),
        ("archive_mmsd0_win5", arch_0_win5, "log10_tau1_se"),
        ("archive_mmsd1", arch_1, "log10_tau1_se"),
        ("archive_mmsd1_plus_0.595", arch_1_ext, "log10_tau1_se"),
        ("archive_fP0.8", arch_8, "log10_tau1_se"),
        ("new_mmsd0", new_0, "log10_tau1_se"),
        ("new_mmsd1", new_1, "log10_tau1_se"),
        ("new_mmsd0_runs_se", new_0, "log10_tau1_se_runs"),
        ("new_mmsd1_runs_se", new_1, "log10_tau1_se_runs"),
        ("new_mmsd0_win5", new_0_win5, "log10_tau1_se"),
        ("new_mmsd1_win5", new_1_win5, "log10_tau1_se"),
    ]
    for label, df_s, se_col in specs:
        rows.extend(fit_series_slopes(label, df_s, se_col=se_col, clock="sweeps", time_col="log10_tau1"))

    # Relative-clock check on main archived and new paired series
    for label, df_s, se_col in [
        ("archive_fP0", arch_u, "log10_tau1_se"),
        ("archive_mmsd0", arch_0, "log10_tau1_se"),
        ("archive_mmsd1", arch_1, "log10_tau1_se"),
        ("new_mmsd0", new_0, "log10_tau1_se"),
        ("new_mmsd1", new_1, "log10_tau1_se"),
        ("new_mmsd0_runs_se", new_0, "log10_tau1_se_runs"),
        ("new_mmsd1_runs_se", new_1, "log10_tau1_se_runs"),
    ]:
        rows.extend(fit_series_slopes(
            label, df_s, targets=(1.0, 1.3, 1.6, 1.9), se_col=se_col,
            clock="relative", time_col="log10_tau1_rel",
        ))

    # Per-seed individual series for paired slope differences
    for (s, mmsd), recs in sorted(single_by_seed.items()):
        sdf = pd.DataFrame(recs).sort_values("phi")
        rows.extend(fit_series_slopes(f"seed_{s}_mmsd{mmsd}", sdf, nboot=0, clock="sweeps", time_col="log10_tau1"))

    return pd.DataFrame(rows)


def plot_step_rule(pooled_dfs, paired_df, slopes_df, path):
    from plot_results import plt, INK, GRAY, RULES
    pts = retained_points(pd.read_csv(HERE / "data" / "summary_points.csv", float_precision="round_trip"))
    arch_0 = pts.query("N==512 and dist=='power3' and f_R==0 and f_P==0.5 and mmsd==0").dropna(subset=["tau1"]).sort_values("phi")
    arch_1 = pts.query("N==512 and dist=='power3' and f_R==0 and f_P==0.5 and mmsd==1").dropna(subset=["tau1"]).sort_values("phi")
    new_0, new_1 = pooled_dfs[0], pooled_dfs[1]

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.35))
    titles = [
        "A   Relaxation curves ($f_P=0.5$)",
        "B   Paired shift: scaled minus equal",
        "C   Packing slope $m_\\phi$ vs target",
    ]
    for ax, title in zip(axes, titles):
        ax.set_title(title, loc="left", pad=10)
        ax.grid(axis="y")

    c0 = RULES[0.5][0]
    c1 = "#754083"
    cu = RULES[0.0][0]

    # Panel A: log10 tau1 vs phi
    ax = axes[0]
    ax.plot(arch_0.phi, arch_0.log10_tau1, color=c0, marker="s", mfc="white", ls=":", lw=1.2, ms=5,
            label="Archive equal step ($\\ell_p=\\ell_f$)")
    ax.plot(arch_1.phi, arch_1.log10_tau1, color=c1, marker="D", mfc="white", ls=":", lw=1.2, ms=5,
            label="Archive scaled step (mmsd=1)")
    ax.errorbar(new_0.phi, new_0.log10_tau1, yerr=new_0.log10_tau1_se_runs, color=c0,
                fmt="s-", lw=1.7, ms=5.5, capsize=2.5, label="New paired equal step")
    ax.errorbar(new_1.phi, new_1.log10_tau1, yerr=new_1.log10_tau1_se_runs, color=c1,
                fmt="D--", lw=1.7, ms=5.2, capsize=2.5, label="New paired scaled step")
    ax.axhline(5.5, color=GRAY, lw=0.9, ls=(0, (3, 3)))
    ax.set_xlabel(r"Packing fraction $\phi$")
    ax.set_ylabel(r"$\log_{10}\tau_\alpha$  (sweeps)")
    ax.set_xlim(0.495, 0.600)
    ax.set_ylim(3.55, 6.0)
    ax.legend(loc="upper left", fontsize=8.0)

    # Panel B: paired difference per seed and mean ± SE
    ax = axes[1]
    ax.axhline(0.0, color=GRAY, lw=1.0, ls="--")
    indiv = paired_df.loc[~paired_df.seed.isin(["mean", "se"])]
    means = paired_df.loc[paired_df.seed == "mean"].sort_values("phi")
    ses = paired_df.loc[paired_df.seed == "se"].sort_values("phi")
    for s, sub in indiv.groupby("seed"):
        sub = sub.sort_values("phi")
        ax.plot(sub.phi, sub.d_log10_tau1, color=c1, alpha=0.35, lw=1.0, marker="o", ms=3.5)
    ax.errorbar(means.phi, means.d_log10_tau1, yerr=ses.d_log10_tau1, color=INK,
                fmt="o-", lw=1.8, ms=5.5, capsize=3, label="Paired mean $\\pm$ SE")
    # Also show archived difference (unpaired) for contrast
    arch_m = pd.merge(arch_0[["phi", "log10_tau1"]], arch_1[["phi", "log10_tau1"]],
                      on="phi", suffixes=("_0", "_1"))
    ax.plot(arch_m.phi, arch_m.log10_tau1_1 - arch_m.log10_tau1_0, color="#a5374d",
            marker="x", ms=6, ls=":", lw=1.3, label="Archived (unpaired)")
    ax.set_xlabel(r"Packing fraction $\phi$")
    ax.set_ylabel(r"$\Delta\log_{10}\tau_\alpha$  (mmsd=1 $-$ mmsd=0)")
    ax.set_xlim(0.495, 0.600)
    ax.legend(loc="lower left", fontsize=8.2)

    # Panel C: m_phi_quad vs log10 tau*
    ax = axes[2]
    ax.axvline(5.5, color=GRAY, lw=0.9, ls=(0, (3, 3)))
    plot_specs = [
        ("archive_fP0", cu, "o-", "Unrestricted (archive)"),
        ("archive_mmsd0", c0, "s:", "50% equal (archive)"),
        ("archive_mmsd1", c1, "D:", "50% scaled (archive)"),
        ("new_mmsd0", c0, "s-", "50% equal (new paired)"),
        ("new_mmsd1", c1, "D--", "50% scaled (new paired)"),
    ]
    for name, col, fmt, lbl in plot_specs:
        sub = slopes_df.loc[(slopes_df.series == name) & (slopes_df.clock == "sweeps") & (slopes_df.target >= 4.5)].sort_values("target")
        if not len(sub):
            continue
        is_arch = name.startswith("archive_") and name != "archive_fP0"
        ax.errorbar(
            sub.target, sub.m_phi_quad, yerr=sub.m_phi_se,
            color=col, fmt=fmt, lw=1.2 if is_arch else 1.7,
            ms=4.8 if is_arch else 5.5,
            mfc="white" if is_arch else col,
            capsize=2.5, elinewidth=1.1, label=lbl,
        )
    ax.set_xlabel(r"$\log_{10}\tau_\alpha^*$")
    ax.set_ylabel(r"$m_\phi$ (five-point quadratic)")
    ax.set_xticks([4.5, 5.0, 5.3, 5.5, 5.7])
    ax.legend(loc="upper left", fontsize=7.8)

    fig.text(
        0.5, 0.015,
        r"$N=512$ with swaps ($f_P=0.5$).  Paired runs share initial equilibrated configurations and plane normals across mmsd=0 and mmsd=1.",
        ha="center", va="bottom", fontsize=9.0, color=GRAY,
    )
    fig.tight_layout(rect=(0, 0.06, 1, 1), w_pad=2.0)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=RAW)
    ap.add_argument("--out", type=Path, default=HERE / "data")
    ap.add_argument("--seeds", help="optional comma-separated seed filter for partial inspection")
    ap.add_argument("--check", action="store_true", help="validate existing CSVs and figure without writing")
    ap.add_argument("--no-plot", action="store_true", help="skip generating figure")
    args = ap.parse_args()

    seeds_filter = {int(x) for x in args.seeds.split(",")} if args.seeds else None
    groups = read_runs(args.raw, seeds_filter=seeds_filter)
    points_df, pooled_dfs, single_by_seed = summarize_points(groups)
    paired_df = compute_paired(points_df)
    slopes_df = compute_slopes(pooled_dfs, single_by_seed)

    tables = [("mmsd_points", points_df), ("mmsd_paired", paired_df), ("mmsd_slopes", slopes_df)]
    if not args.check:
        args.out.mkdir(parents=True, exist_ok=True)
    for name, frame in tables:
        p = args.out / f"{name}.csv"
        if args.check:
            pd.testing.assert_frame_equal(pd.read_csv(p), frame, check_exact=False, rtol=2e-6, atol=1e-7)
        else:
            frame.to_csv(p, index=False)

    print("=== POOLED NEW STEP-RULE POINTS ===")
    p_only = points_df.loc[points_df.profile == "pooled"]
    print(p_only[["mmsd", "phi", "n_runs", "log10_tau1", "log10_tau1_se", "log10_tau1_se_runs",
                  "beta1", "planar_free_ratio", "aging_ratio", "Z_exp"]].round(5).to_string(index=False))
    print("\n=== PAIRED DIFFERENCES (mmsd=1 minus mmsd=0) ===")
    print(paired_df.loc[paired_df.seed.isin(["mean", "se"]),
                        ["phi", "seed", "y_mmsd0", "y_mmsd1", "d_log10_tau1",
                         "d_log10_tau_free", "d_log10_tau_planar", "d_beta1"]].round(5).to_string(index=False))
    print("\n=== SLOPES COMPARISON (sweeps, targets 5.0, 5.3, 5.5, 5.7) ===")
    show = slopes_df.loc[(slopes_df.clock == "sweeps") & (slopes_df.target >= 5.0),
                         ["series", "target", "phi_g", "m_phi_quad", "m_phi_se",
                          "m_phi_pchip", "m_phi_lin", "m_Z_quad", "m_Z_se", "m_Zb_quad"]]
    print(show.round(4).to_string(index=False))
    print("\n=== RELATIVE CLOCK SLOPES (target 1.9) ===")
    rshow = slopes_df.loc[(slopes_df.clock == "relative") & (slopes_df.target == 1.9),
                          ["series", "target", "phi_g", "m_phi_quad", "m_phi_se", "m_Z_quad", "m_Z_se"]]
    print(rshow.round(4).to_string(index=False))

    parent = HERE / "figures" if args.out.resolve() == (HERE / "data").resolve() else args.out
    fig_path = parent / "fig6_step_rule_check.png"
    if args.check:
        assert fig_path.read_bytes().startswith(b"\x89PNG")
        print("Step-rule check tables and figure verified.")
    elif not args.no_plot:
        plot_step_rule(pooled_dfs, paired_df, slopes_df, fig_path)
        print(f"Wrote {fig_path}")


if __name__ == "__main__":
    main()
