"""Analyze time-resolved m=1 electron-slippage drive-strength, scale-separation,
and mass-ratio checks for PC-005927, benchmarked against the exact 1D linearized
kinetic Vlasov-Maxwell Volterra solution in theory_check.py.

Usage:
  python3 analyze_slippage_check.py [BASE_DIR]     # read raw PIC outputs from BASE_DIR (default ../.tmp/rev2_slip)
  python3 analyze_slippage_check.py --from-csv     # recompute summary JSON + fig5 from cached data/rev2_m1_slippage_scan.csv
  python3 analyze_slippage_check.py --merge-2d-nonrel DIR  # append 2d_nonrel runs from DIR into cached CSV and re-analyze

Exports:
  - data/rev2_m1_slippage_scan.csv
  - data/rev2_m1_slippage_summary.json
  - figures/fig5_m1_slippage_drive.png
"""
import json
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from theory_check import solve_linear_vlasov_m1

OUT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(OUT, "data")
FIG = os.path.join(OUT, "figures")
os.makedirs(DATA, exist_ok=True)
os.makedirs(FIG, exist_ok=True)


def fit_loglog(x, y):
    lx = np.log(np.asarray(x, float))
    ly = np.log(np.asarray(y, float))
    p, cov = np.polyfit(lx, ly, 1, cov=True)
    se = float(np.sqrt(cov[0, 0])) if (len(x) > 2 and np.isfinite(cov[0, 0])) else float("nan")
    pred = np.polyval(p, lx)
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return {"slope": float(p[0]), "intercept": float(p[1]), "se": se, "r2": r2}


def sample_run(path, Lx, vthe, mu=25.0, taus=(0.10, 0.25, 0.50, 0.75, 1.00), kcut_di=6.0):
    d = pd.read_csv(os.path.join(path, "history.csv"))
    sp = pd.read_csv(os.path.join(path, "spectra.csv"))
    di = np.sqrt(mu)
    L_di = Lx / di
    k1 = 2.0 * np.pi / Lx
    Pi0 = vthe * vthe  # Ti = Te = me * vthe^2
    vthi = vthe / di
    t_scale = Lx / vthi
    pref_in = 2.0 * (np.pi ** 2) / ((mu ** 2) * (L_di ** 2))

    sp_ts = np.sort(sp["t"].unique())
    out = []
    for tau_tgt in taus:
        t_tgt = tau_tgt * t_scale
        tv = float(sp_ts[np.argmin(np.abs(sp_ts - t_tgt))])
        g = sp[sp["t"] == tv]
        m1 = float(g.loc[g["k_de"] <= 1.1 * k1, "MB_z"].sum() / Pi0)
        g2 = g.loc[(g["k_de"] > 1.1 * k1) & (g["k_de"] * di < kcut_di)]
        m2 = float(g2["MB_z"].sum() / Pi0) if len(g2) else 0.0
        idx = int((d["t"] - tv).abs().idxmin())
        r = d.loc[idx]
        Mi = float(r["Mi"])
        Me = float(r["Me"])
        gam_e = float(1.0 + r["EKe"])
        b_in = float(pref_in * (Mi ** 2))
        B1_pk = float(np.sqrt(4.0 * m1 * Pi0))
        out.append({
            "tau_target": float(tau_tgt),
            "tau_actual": float(r["t_vthi_L"]),
            "t": tv,
            "m1": m1,
            "m2": m2,
            "Mi": Mi,
            "Me": Me,
            "gam_e": gam_e,
            "De": float(r["Delta_e_glob"]),
            "Di": float(r["Delta_i_glob"]),
            "k1_rhoe": float(r["rho_e_eff"] * k1),
            "k1_rhoi": float(r["rho_i_eff"] * k1),
            "Wce_t": float(B1_pk * tv),
            "b_slip_in": b_in,
            "ratio_in": float(m1 / b_in) if b_in > 0 else float("nan"),
            "ratio_rel": float(m1 / (b_in * gam_e * gam_e)) if b_in > 0 else float("nan"),
        })
    return out


def add_linear_vlasov_cols(df, taus=(0.10, 0.25, 0.50, 0.75, 1.00)):
    """Attach exact 1D linearized relativistic Vlasov-Maxwell benchmark (m1_lin_rel, pic_over_lin_rel, Wce_t)."""
    df["Wce_t"] = np.sqrt(4.0 * df["m1"] * (df["vthe"] ** 2)) * df["t"]
    # Precompute unit-a0 linear Vlasov curves per (L_di, mu, vthe)
    cache = {}
    lin_vals = []
    for _, r in df.iterrows():
        mu = float(r["mi_me"])
        L_di = float(r["L_di"])
        vthe = float(r["vthe"])
        di = np.sqrt(mu)
        Lx = L_di * di
        vthi = vthe / di
        tend = Lx / vthi
        key = (round(L_di, 4), round(mu, 4), round(vthe, 5))
        if key not in cache:
            # Solve with a0 = 1.0 (linear equation => B1 scales linearly with a0, beta_m1 scales as a0^2!)
            _, tau_grid, _, bm1_unit = solve_linear_vlasov_m1(Lx, mu, vthe, 1.0, tend, nt=800, relativistic=True)
            cache[key] = (tau_grid, bm1_unit)
        tau_grid, bm1_unit = cache[key]
        if r["suite"] == "1d_mu_vthe0.25":
            a0 = 24.674011 * (vthi ** 2) / Lx
        else:
            a0 = float(r["S0"]) * (np.pi ** 2) * vthe * vthi / Lx
        lv = float(np.interp(float(r["tau_target"]), tau_grid, bm1_unit) * (a0 ** 2))
        lin_vals.append(lv)
    df["m1_lin_rel"] = lin_vals
    df["pic_over_lin_rel"] = df["m1"] / df["m1_lin_rel"]
    return df


def build_from_raw(base_dir, taus=(0.10, 0.25, 0.50, 0.75, 1.00)):
    rows = []
    for S_str in ["0.05", "0.10", "0.15", "0.25", "0.35", "0.5", "0.75", "1.0", "1.5"]:
        p = os.path.join(base_dir, "1d_s0", f"s{S_str}")
        for rec in sample_run(p, Lx=80.0, vthe=0.25, mu=25.0, taus=taus):
            rows.append({"suite": "1d_s0_vthe0.25", "dim": "1D", "vthe": 0.25, "mi_me": 25.0, "L_di": 16.0, "S0": float(S_str), **rec})
    for L_di, Lx, p in [
        (8.0, 40.0, os.path.join(base_dir, "1d_L", "Ldi8")),
        (16.0, 80.0, os.path.join(base_dir, "1d_s0", "s0.5")),
        (32.0, 160.0, os.path.join(base_dir, "1d_L", "Ldi32")),
    ]:
        for rec in sample_run(p, Lx=Lx, vthe=0.25, mu=25.0, taus=taus):
            rows.append({"suite": "1d_L_vthe0.25", "dim": "1D", "vthe": 0.25, "mi_me": 25.0, "L_di": L_di, "S0": 0.5, **rec})
    if os.path.isdir(os.path.join(base_dir, "1d_mu")):
        for mu in [16.0, 25.0, 64.0, 100.0]:
            p = os.path.join(base_dir, "1d_mu", f"mu{int(mu)}")
            if os.path.exists(os.path.join(p, "spectra.csv")):
                Lx = 16.0 * np.sqrt(mu)
                for rec in sample_run(p, Lx=Lx, vthe=0.25, mu=mu, taus=taus):
                    rows.append({"suite": "1d_mu_vthe0.25", "dim": "1D", "vthe": 0.25, "mi_me": mu, "L_di": 16.0, "S0": np.nan, **rec})
    for S_str in ["0.15", "0.25", "0.35", "0.50", "0.75"]:
        p = os.path.join(base_dir, "1d_nonrel", f"s{S_str}")
        for rec in sample_run(p, Lx=40.0, vthe=0.08, mu=25.0, taus=taus):
            rows.append({"suite": "1d_s0_vthe0.08", "dim": "1D", "vthe": 0.08, "mi_me": 25.0, "L_di": 8.0, "S0": float(S_str), **rec})
    for S_str in ["0.25", "0.5", "1.0", "2.0"]:
        p = os.path.join(base_dir, "2d_s0", f"s{S_str}")
        for rec in sample_run(p, Lx=40.0, vthe=0.25, mu=25.0, taus=taus):
            rows.append({"suite": "2d_s0_vthe0.25", "dim": "2D", "vthe": 0.25, "mi_me": 25.0, "L_di": 8.0, "S0": float(S_str), **rec})
    if os.path.isdir(os.path.join(base_dir, "2d_nonrel")):
        for S_str in ["0.25", "0.5", "1.0"]:
            p = os.path.join(base_dir, "2d_nonrel", f"s{S_str}")
            if os.path.exists(os.path.join(p, "spectra.csv")):
                for rec in sample_run(p, Lx=40.0, vthe=0.125, mu=25.0, taus=taus):
                    rows.append({"suite": "2d_s0_vthe0.125", "dim": "2D", "vthe": 0.125, "mi_me": 25.0, "L_di": 8.0, "S0": float(S_str), **rec})
    return pd.DataFrame(rows)


def main():
    taus = (0.10, 0.25, 0.50, 0.75, 1.00)
    csv_path = os.path.join(DATA, "rev2_m1_slippage_scan.csv")

    if len(sys.argv) >= 2 and sys.argv[1] == "--from-csv":
        df = pd.read_csv(csv_path)
    elif len(sys.argv) >= 3 and sys.argv[1] == "--merge-2d-nonrel":
        df = pd.read_csv(csv_path)
        df = df[df["suite"] != "2d_s0_vthe0.125"].copy()
        d2n_dir = os.path.abspath(sys.argv[2])
        new_rows = []
        for S_str in ["0.25", "0.5", "1.0"]:
            p = os.path.join(d2n_dir, f"s{S_str}")
            for rec in sample_run(p, Lx=40.0, vthe=0.125, mu=25.0, taus=taus):
                new_rows.append({"suite": "2d_s0_vthe0.125", "dim": "2D", "vthe": 0.125, "mi_me": 25.0, "L_di": 8.0, "S0": float(S_str), **rec})
        df = pd.concat([df, pd.DataFrame(new_rows)], ignore_index=True)
    else:
        base_dir = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.abspath(os.path.join(OUT, "..", ".tmp", "rev2_slip"))
        df = build_from_raw(base_dir, taus=taus)

    df = add_linear_vlasov_cols(df, taus=taus)
    df.to_csv(csv_path, index=False)

    summary = {"fits_vs_tau": {}, "linear_vlasov_benchmark": {}, "existing_csv_fits": {}}

    fit_specs = [
        ("1d_s0_0.15_0.75", "1d_s0_vthe0.25", lambda d: (d["S0"] >= 0.15) & (d["S0"] <= 0.75), "S0"),
        ("1d_s0_0.15_1.50", "1d_s0_vthe0.25", lambda d: d["S0"] >= 0.15, "S0"),
        ("1d_s0_0.05_0.15", "1d_s0_vthe0.25", lambda d: d["S0"] <= 0.15, "S0"),
        ("1d_nonrel_0.15_0.75", "1d_s0_vthe0.08", lambda d: (d["S0"] >= 0.15) & (d["S0"] <= 0.75), "S0"),
        ("2d_s0_0.25_2.00", "2d_s0_vthe0.25", lambda d: d["S0"] >= 0.25, "S0"),
        ("2d_s0_0.25_1.00", "2d_s0_vthe0.25", lambda d: d["S0"] <= 1.00, "S0"),
        ("2d_nonrel_0.25_1.00", "2d_s0_vthe0.125", lambda d: d["S0"] >= 0.25, "S0"),
        ("1d_L_8_32", "1d_L_vthe0.25", lambda d: d["L_di"] >= 8.0, "L_di"),
        ("1d_mu_16_100", "1d_mu_vthe0.25", lambda d: d["mi_me"] >= 16.0, "mi_me"),
    ]

    for name, suite, mask_fn, xcol in fit_specs:
        sub_suite = df[df["suite"] == suite]
        if len(sub_suite) == 0:
            continue
        summary["fits_vs_tau"][name] = {}
        for tau in taus:
            sub = sub_suite[(sub_suite["tau_target"] == tau) & mask_fn(sub_suite)].sort_values(xcol)
            rec = {"vs_" + xcol: fit_loglog(sub[xcol], sub["m1"])}
            if xcol == "S0":
                rec["vs_Mi_tau"] = fit_loglog(sub["Mi"], sub["m1"])
                rec["Mi_vs_S0"] = fit_loglog(sub["S0"], sub["Mi"])
                rec["ratio_in_range"] = [float(sub["ratio_in"].min()), float(sub["ratio_in"].max())]
                rec["ratio_rel_range"] = [float(sub["ratio_rel"].min()), float(sub["ratio_rel"].max())]
                rec["gam_e_range"] = [float(sub["gam_e"].min()), float(sub["gam_e"].max())]
                rec["pic_over_lin_range"] = [float(sub["pic_over_lin_rel"].min()), float(sub["pic_over_lin_rel"].max())]
                rec["Wce_t_range"] = [float(sub["Wce_t"].min()), float(sub["Wce_t"].max())]
            elif xcol == "mi_me":
                rec["lin_rel_vs_mi_me"] = fit_loglog(sub["mi_me"], sub["m1_lin_rel"])
                rec["pic_over_lin"] = [float(x) for x in sub["pic_over_lin_rel"].values]
            summary["fits_vs_tau"][name][f"tau_{tau:.2f}"] = rec

    # Linear Vlasov benchmark table for 1D vthe=0.25 (S0=0.15, 0.25, 0.50, 1.00)
    s1 = df[df["suite"] == "1d_s0_vthe0.25"]
    for S in [0.15, 0.25, 0.50, 1.00]:
        sub = s1[np.isclose(s1["S0"], S)].sort_values("tau_target")
        summary["linear_vlasov_benchmark"][f"S0_{S:.2f}"] = {
            f"tau_{r['tau_target']:.2f}": {
                "m1_pic": float(r["m1"]),
                "m1_lin_rel": float(r["m1_lin_rel"]),
                "pic_over_lin_rel": float(r["pic_over_lin_rel"]),
                "Wce_t": float(r["Wce_t"]),
            }
            for _, r in sub.iterrows()
        }

    # Existing cached CSV fits
    d1_orig = pd.read_csv(os.path.join(DATA, "exp2_1d_S0_scan.csv"))
    d2_orig = pd.read_csv(os.path.join(DATA, "exp3_2d_S0_scan.csv"))
    dr_ext = pd.read_csv(os.path.join(DATA, "rev_shear_extended.csv"))
    dr1 = dr_ext[(dr_ext["dim"] == "1D") & (dr_ext["L_di"] == 16)].sort_values("S0")

    summary["existing_csv_fits"] = {
        "orig_1d_m1_vs_S0_all": fit_loglog(d1_orig["S0"], d1_orig["m1_end"]),
        "orig_1d_m1_vs_S0_0.15_0.75": fit_loglog(d1_orig[d1_orig["S0"] <= 0.75]["S0"], d1_orig[d1_orig["S0"] <= 0.75]["m1_end"]),
        "orig_1d_m1_vs_Mi_max_all": fit_loglog(d1_orig["Mi_max"], d1_orig["m1_end"]),
        "orig_1d_m1_vs_Mi_max_0.15_0.75": fit_loglog(d1_orig[d1_orig["S0"] <= 0.75]["Mi_max"], d1_orig[d1_orig["S0"] <= 0.75]["m1_end"]),
        "orig_2d_m1_vs_S0_all": fit_loglog(d2_orig["S0"], d2_orig["m1_end"]),
        "orig_2d_m1_vs_S0_0.25_1.0": fit_loglog(d2_orig[d2_orig["S0"] <= 1.0]["S0"], d2_orig[d2_orig["S0"] <= 1.0]["m1_end"]),
        "orig_2d_m1_vs_Mi_max_all": fit_loglog(d2_orig["Mi_max"], d2_orig["m1_end"]),
        "orig_2d_m1_vs_Mi_max_0.25_1.0": fit_loglog(d2_orig[d2_orig["S0"] <= 1.0]["Mi_max"], d2_orig[d2_orig["S0"] <= 1.0]["m1_end"]),
        "ext_1d_m1_tau1_vs_S0_all": fit_loglog(dr1["S0"], dr1["m1_tau1"]),
        "ext_1d_m1_tau1_vs_S0_0.15_0.75": fit_loglog(dr1[dr1["S0"] <= 0.75]["S0"], dr1[dr1["S0"] <= 0.75]["m1_tau1"]),
        "ext_1d_m1_tau2_vs_S0_all": fit_loglog(dr1["S0"], dr1["m1_tau2"]),
        "ext_1d_m1_tau2_vs_S0_0.15_0.75": fit_loglog(dr1[dr1["S0"] <= 0.75]["S0"], dr1[dr1["S0"] <= 0.75]["m1_tau2"]),
    }

    with open(os.path.join(DATA, "rev2_m1_slippage_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)

    # ================= FIGURE 5: m=1 slippage drive-strength & linear Vlasov benchmark =================
    plt.rcParams.update({"font.size": 9.2, "axes.grid": True, "grid.alpha": 0.25})
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.2))

    # Panel (a): 1D vthe=0.25 PIC vs exact relativistic linear Vlasov-Maxwell across tau
    ax = axes[0]
    for tau, col, mk in [(0.10, "#1f77b4", "o"), (0.25, "#ff7f0e", "s"), (0.50, "#2ca02c", "^"), (1.00, "#d62728", "D")]:
        sub = s1[s1["tau_target"] == tau].sort_values("S0")
        sl = summary["fits_vs_tau"]["1d_s0_0.15_0.75"][f"tau_{tau:.2f}"]["vs_S0"]["slope"]
        ax.loglog(sub["S0"], sub["m1"], marker=mk, color=col, lw=1.6, ms=4.8,
                  label=rf"PIC $\tau={tau:.2f}$ ($[0.15,0.75]$: {sl:.2f})")
        if tau in (0.10, 0.25, 1.00):
            ax.loglog(sub["S0"], sub["m1_lin_rel"], color=col, ls=":", lw=1.25, alpha=0.8)
    ax.plot([], [], "k:", lw=1.25, label=r"Linear Vlasov ($\propto S_0^2$, dotted)")
    ax.set_xlabel(r"Driving strength $S_0$")
    ax.set_ylabel(r"$\beta_{m=1}^{-1}$ ($L/d_i=16, m_i/m_e=25$)")
    ax.set_title(r"1D3V PIC vs exact linear Vlasov–Maxwell")
    ax.legend(fontsize=6.8, loc="lower right")

    # Panel (b): Time evolution of drive-strength exponent alpha_S0(tau)
    ax = axes[1]
    t_arr = np.array(taus)
    curves = [
        ("1d_s0_0.15_0.75", r"1D $v_{{\rm th},e}=0.25$ ($S_0\in[0.15,0.75]$)", "#1f77b4", "o", "-"),
        ("1d_s0_0.15_1.50", r"1D $v_{{\rm th},e}=0.25$ ($S_0\in[0.15,1.50]$)", "#1f77b4", "s", "--"),
        ("1d_nonrel_0.15_0.75", r"1D non-rel $v_{{\rm th},e}=0.08$ ($[0.15,0.75]$)", "#2ca02c", "^", "-."),
        ("2d_s0_0.25_2.00", r"2D $v_{{\rm th},e}=0.25$ ($S_0\in[0.25,2.00]$)", "#d62728", "D", "-"),
        ("2d_nonrel_0.25_1.00", r"2D non-rel $v_{{\rm th},e}=0.125$ ($[0.25,1.0]$)", "#9467bd", "v", ":"),
    ]
    for key, lbl, col, mk, ls in curves:
        if key not in summary["fits_vs_tau"]:
            continue
        ys = [summary["fits_vs_tau"][key][f"tau_{t:.2f}"]["vs_S0"]["slope"] for t in taus]
        errs = [summary["fits_vs_tau"][key][f"tau_{t:.2f}"]["vs_S0"]["se"] for t in taus]
        ax.errorbar(t_arr, ys, yerr=errs, fmt=mk + ls, color=col, lw=1.5, ms=4.8, capsize=2.3, label=lbl)
    ax.axhline(2.0, color="black", ls=":", lw=1.1, label=r"Linear Vlasov ref. ($2.0$)")
    ax.set_xlabel(r"Normalized time $\tau = t v_{{\rm th},i} / L$")
    ax.set_ylabel(r"Drive-strength exponent $d\ln\beta_{m=1}^{-1}/d\ln S_0$")
    ax.set_title(r"Drift of $m=1$ drive-strength exponent with $\tau$")
    ax.set_ylim(1.1, 3.3)
    ax.legend(fontsize=6.5, loc="lower right")

    # Panel (c): Normalization check at tau=1.0: raw inertial vs relativistic gamma_e^2
    ax = axes[2]
    for suite, col, mk, lbl in [
        ("1d_s0_vthe0.25", "#1f77b4", "o", r"1D $v_{{\rm th},e}=0.25$"),
        ("1d_s0_vthe0.08", "#2ca02c", "^", r"1D $v_{{\rm th},e}=0.08$"),
        ("2d_s0_vthe0.25", "#d62728", "D", r"2D $v_{{\rm th},e}=0.25$"),
        ("2d_s0_vthe0.125", "#9467bd", "v", r"2D $v_{{\rm th},e}=0.125$"),
    ]:
        sub = df[(df["suite"] == suite) & (df["tau_target"] == 1.0) & (df["S0"] >= 0.15)].sort_values("S0")
        if len(sub) == 0:
            continue
        ax.loglog(sub["S0"], sub["ratio_in"], marker=mk, mfc="none", color=col, ls="--", lw=1.2, ms=5.5,
                  label=lbl + r" $/ \beta_{\rm slip,in}^{-1}$")
        ax.loglog(sub["S0"], sub["ratio_rel"], marker=mk, color=col, ls="-", lw=1.5, ms=4.8,
                  label=lbl + r" $/ (\langle\gamma_e\rangle^2\beta_{\rm slip,in}^{-1})$")
    ax.axhline(1.0, color="black", ls=":", lw=1.1)
    ax.set_xlabel(r"Driving strength $S_0$")
    ax.set_ylabel(r"Normalized $\beta_{m=1}^{-1}$ at $\tau=1.0$")
    ax.set_title(r"Inertial $M_i^2$ breakdown vs $\langle\gamma_e\rangle^2$ collapse ($\tau=1$)")
    ax.legend(fontsize=5.8, ncol=1, loc="upper left")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig5_m1_slippage_drive.png"), dpi=160)
    plt.close(fig)

    print("Updated data/rev2_m1_slippage_scan.csv, data/rev2_m1_slippage_summary.json, figures/fig5_m1_slippage_drive.png")


if __name__ == "__main__":
    main()
