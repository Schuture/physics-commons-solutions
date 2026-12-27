"""Analyze all revision datasets for PC-005927:
  1) 1D3V beam ablations with exact matched no-beam (u_beam_i=0) controls and b0 extended to t=4000.
  2) 2D3V TSC beam ablations extended to t=2400 (b0 to t=4000) with matched no-beam control.
  3) Extended 1D3V (tau=2.5-3.0) and 2D3V (tau=2.0) shear-driven runs testing non-saturation past tau=1.
Exports CSVs and revision_summary.json in data/, updates figures/fig1_ablation_and_dispersion.png,
and generates figures/fig4_shear_nonsaturation.png.
"""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from theory_check import max_growth

OUT = os.path.dirname(os.path.abspath(__file__))
REV = os.path.abspath(os.path.join(OUT, "..", ".tmp", "rev"))
DATA = os.path.join(OUT, "data")
FIG = os.path.join(OUT, "figures")
os.makedirs(DATA, exist_ok=True)
os.makedirs(FIG, exist_ok=True)


def fit_loglog(x, y):
    lx, ly = np.log(np.asarray(x, float)), np.log(np.asarray(y, float))
    p, cov = np.polyfit(lx, ly, 1, cov=True)
    se = float(np.sqrt(cov[0, 0])) if (len(x) > 2 and np.isfinite(cov[0, 0])) else float("nan")
    pred = np.polyval(p, lx)
    ss_res = float(np.sum((ly - pred) ** 2))
    ss_tot = float(np.sum((ly - np.mean(ly)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return {"slope": float(p[0]), "se": se, "r2": r2}


def load_beam_band(path, kcut_di, di=5.0, Pi0=0.0625):
    d = pd.read_csv(os.path.join(path, "history.csv"))
    sp = pd.read_csv(os.path.join(path, "spectra.csv"))
    rows = []
    for tv, g in sp.groupby("t"):
        sub = g[g["k_de"] * di < kcut_di]
        b_ion = float(sub["MB_z"].sum() / Pi0)
        kp_di = float(sub.loc[sub["MB_z"].idxmax(), "k_de"] * di) if (len(sub) and sub["MB_z"].max() > 0) else np.nan
        rows.append((float(tv), b_ion, kp_di))
    return d, pd.DataFrame(rows, columns=["t", "b_ion", "kp_di"])


def load_shear_band(path, Lx, di=5.0, Pi0=0.0625, kcut_di=6.0):
    d = pd.read_csv(os.path.join(path, "history.csv"))
    sp = pd.read_csv(os.path.join(path, "spectra.csv"))
    k1 = 2.0 * np.pi / Lx
    rows = []
    for tv, g in sp.groupby("t"):
        m1 = float(g.loc[g["k_de"] <= 1.1 * k1, "MB_z"].sum() / Pi0)
        g2 = g.loc[(g["k_de"] > 1.1 * k1) & (g["k_de"] * di < kcut_di)]
        m2 = float(g2["MB_z"].sum() / Pi0) if len(g2) else 0.0
        kp = float(g2.loc[g2["MB_z"].idxmax(), "k_de"] * di) if (len(g2) and g2["MB_z"].max() > 0) else np.nan
        km = float((g2["k_de"] * g2["MB_z"]).sum() / max(1e-30, g2["MB_z"].sum()) * di) if len(g2) else np.nan
        rows.append((float(tv), float(tv * 0.05 / Lx), m1, m2, kp, km))
    return d, pd.DataFrame(rows, columns=["t", "tau", "m1", "m2", "kp_di", "km_di"])


def nearest_val(df, col_x, x_target, col_y):
    idx = int((df[col_x] - x_target).abs().idxmin())
    return float(df.loc[idx, col_y]), float(df.loc[idx, col_x])


def main():
    rev_summary = {}
    b1 = os.path.join(REV, "exp1_ext")
    b2 = os.path.join(REV, "exp3_2d")
    bs = os.path.join(REV, "exp2_1d")

    # ================================================================
    # 1. 1D3V Beam Ablation + Matched No-Beam Controls + b0(t=4000)
    # ================================================================
    orig_1d = pd.read_csv(os.path.join(DATA, "exp1_1d_ablation.csv")).set_index("case")
    d0_2k, v0_2k = load_beam_band(os.path.join(b1, "1d_m25_b0"), 2.8)
    d0_4k, v0_4k = load_beam_band(os.path.join(b1, "1d_m25_b0_t4000"), 2.8)
    dc0, vc0 = load_beam_band(os.path.join(b1, "ctrl_1d_m25_b0"), 2.8)

    b0_2k_pk = float(v0_2k["b_ion"].max())
    b0_2k_late = float(v0_2k[v0_2k["t"] >= 1500]["b_ion"].mean())
    b0_4k_pk = float(v0_4k["b_ion"].max())
    b0_4k_t_pk = float(v0_4k.loc[int(v0_4k["b_ion"].idxmax()), "t"])
    b0_4k_late = float(v0_4k[v0_4k["t"] >= 3500]["b_ion"].mean())
    b0_4k_end = float(v0_4k["b_ion"].iloc[-1])

    rev_summary["1d_b0_saturation"] = {
        "b0_t2000_pk": b0_2k_pk,
        "b0_t2000_end": float(v0_2k["b_ion"].iloc[-1]),
        "b0_t2000_late_mean": b0_2k_late,
        "b0_t4000_pk": b0_4k_pk,
        "b0_t4000_t_pk": b0_4k_t_pk,
        "b0_t4000_end": b0_4k_end,
        "b0_t4000_late_mean_3500_4000": b0_4k_late,
        "b0_t4000_Di_drop": float(d0_4k["Delta_i_glob"].iloc[0] - d0_4k["Delta_i_glob"].iloc[-1]),
        "b0_t4000_dE_rel": float((d0_4k["Etot"].max() - d0_4k["Etot"].min()) / d0_4k["Etot"].iloc[0]),
        "ctrl_b0_max": float(vc0["b_ion"].max()),
        "ctrl_b0_end": float(vc0["b_ion"].iloc[-1]),
    }

    rows_1d = []
    traces_1d = {"b0_4k": v0_4k, "b0_2k": v0_2k, "ctrl_b0": vc0}

    case_specs_1d = [
        ("b0_t2000", 0.0, 1.50, "1d_m25_b0", "ctrl_1d_m25_b0"),
        ("b0_t4000", 0.0, 1.50, "1d_m25_b0_t4000", "ctrl_1d_m25_b0"),
        ("b1e-4", 1e-4, 1.50, None, "ctrl_1d_m25_b1e-4"),
        ("b3e-4", 3e-4, 1.50, None, "ctrl_1d_m25_b3e-4"),
        ("b1e-3", 1e-3, 1.50, "1d_m25_b1e-3", "ctrl_1d_m25_b1e-3"),
        ("b3e-3", 3e-3, 1.50, "1d_m25_b3e-3", "ctrl_1d_m25_b3e-3"),
        ("b1e-2", 1e-2, 1.50, "1d_m25_b1e-2", "ctrl_1d_m25_b1e-2"),
        ("ks0.6_b1e-2", 1e-2, 3.00, None, "ctrl_1d_m25_ks0.6_b1e-2"),
        ("ks1.2_b1e-2", 1e-2, 6.00, None, "ctrl_1d_m25_ks1.2_b1e-2"),
    ]

    for lbl, b0, ks_di, beam_dir, ctrl_dir in case_specs_1d:
        ctrl_path = os.path.join(b1, ctrl_dir)
        has_ctrl = os.path.exists(os.path.join(ctrl_path, "spectra.csv"))
        dc, vc = load_beam_band(ctrl_path, 2.8) if has_ctrl else (None, None)
        if vc is not None:
            traces_1d[f"ctrl_{lbl}"] = vc

        if beam_dir is not None and os.path.exists(os.path.join(b1, beam_dir, "spectra.csv")):
            db, vb = load_beam_band(os.path.join(b1, beam_dir), 2.8)
            traces_1d[lbl] = vb
            ipk = int(vb["b_ion"].idxmax())
            t_pk = float(vb.loc[ipk, "t"])
            b_pk = float(vb.loc[ipk, "b_ion"])
            kp_pk = float(vb.loc[ipk, "kp_di"])
            b_end = float(vb["b_ion"].iloc[-1])
            b_late = float(vb[vb["t"] >= (3500 if lbl == "b0_t4000" else 1500)]["b_ion"].mean())
            di_drop = float(db["Delta_i_glob"].iloc[0] - db["Delta_i_glob"].iloc[-1])
            if vc is not None and len(vc) == len(vb):
                diff = vb["b_ion"].values - vc["b_ion"].values
                idpk = int(np.argmax(diff))
                c_at_pk = float(vc.loc[ipk, "b_ion"])
                ex_at_pk = float(diff[ipk])
                ex_pk = float(diff[idpk])
                t_ex_pk = float(vb.loc[idpk, "t"])
                c_late = float(vc[vc["t"] >= 1500]["b_ion"].mean())
                ex_late = b_late - c_late
                c_end = float(vc["b_ion"].iloc[-1])
                ex_end = b_end - c_end
            else:
                c_at_pk = float(vc["b_ion"].iloc[-1]) if vc is not None else 0.0
                ex_at_pk = b_pk - c_at_pk
                ex_pk = ex_at_pk
                t_ex_pk = t_pk
                c_late = float(vc[vc["t"] >= 1500]["b_ion"].mean()) if vc is not None else 0.0
                ex_late = b_late - c_late
                c_end = float(vc["b_ion"].iloc[-1]) if vc is not None else 0.0
                ex_end = b_end - c_end
        else:
            # Use original CSV row + matched no-beam control evaluated at t_ion_pk and late time
            r = orig_1d.loc[lbl]
            t_pk = float(r["t_ion_pk"])
            b_pk = float(r["b_ion_pk"])
            kp_pk = float(r["kp_ion_pk_di"])
            b_end = float(r["b_ion_end"])
            b_late = b_end
            di_drop = float(r["Di_init"] - r["Di_end"])
            c_at_pk = nearest_val(vc, "t", t_pk, "b_ion")[0] if vc is not None else np.nan
            c_late = float(vc[vc["t"] >= 1500]["b_ion"].mean()) if vc is not None else np.nan
            c_end = float(vc["b_ion"].iloc[-1]) if vc is not None else np.nan
            ex_at_pk = b_pk - c_at_pk
            ex_pk = ex_at_pk
            t_ex_pk = t_pk
            ex_late = b_late - c_late
            ex_end = b_end - c_end

        rows_1d.append({
            "case": lbl,
            "beta_e0": b0,
            "k_seed_di": ks_di,
            "b_ion_pk": b_pk,
            "t_ion_pk": t_pk,
            "kp_pk_di": kp_pk,
            "ctrl_at_pk": c_at_pk,
            "excess_at_pk": ex_at_pk,
            "excess_pk": ex_pk,
            "t_excess_pk": t_ex_pk,
            "b_ion_late": b_late,
            "ctrl_late": c_late,
            "excess_late": ex_late,
            "b_ion_end": b_end,
            "ctrl_end": c_end,
            "excess_end": ex_end,
            "ratio_raw_vs_b0_2k": b_pk / b0_2k_pk,
            "ratio_excess_pk_vs_b0_2k": ex_at_pk / b0_2k_pk,
            "ratio_excess_pk_vs_b0_4k": ex_at_pk / b0_4k_pk,
            "ratio_excess_max_vs_b0_4k": ex_pk / b0_4k_pk,
            "ratio_excess_late_vs_b0_4k": ex_late / b0_4k_late,
            "Di_drop": di_drop,
        })

    df_rev_1d = pd.DataFrame(rows_1d)
    df_rev_1d.to_csv(os.path.join(DATA, "rev_1d_beam_controls.csv"), index=False)
    rev_summary["1d_beam_controls"] = rows_1d

    # 1D shear no-shear seed=0.02 control
    dcs, vcs = load_shear_band(os.path.join(b1, "ctrl_1d_shear_seed0.02"), 80.0, di=5.0, Pi0=0.0625, kcut_di=6.0)
    rev_summary["1d_shear_seed0.02_ctrl"] = {
        "m2_init": float(vcs["m2"].iloc[0]),
        "m2_end_t1600": float(vcs["m2"].iloc[-1]),
        "beam_m2_end": 0.17822557808,
        "unseeded_m2_end": 0.006866389504,
        "excess_m2_end": float(0.17822557808 - vcs["m2"].iloc[-1]),
        "ratio_excess_vs_unseeded": float((0.17822557808 - vcs["m2"].iloc[-1]) / 0.006866389504),
    }

    # ================================================================
    # 2. 2D3V TSC Beam Ablation Extended (t=2400, b0 to t=4000) + Control
    # ================================================================
    d2_0, v2_0 = load_beam_band(os.path.join(b2, "ab2d_m25_b0_t4000"), 3.0)
    d2_3, v2_3 = load_beam_band(os.path.join(b2, "ab2d_m25_b3e-3"), 3.0)
    d2_1, v2_1 = load_beam_band(os.path.join(b2, "ab2d_m25_b1e-2"), 3.0)
    d2_c1, v2_c1 = load_beam_band(os.path.join(b2, "ctrl2d_m25_b1e-2"), 3.0)

    b2_0_600 = nearest_val(v2_0, "t", 600.0, "b_ion")[0]
    b2_0_2400 = nearest_val(v2_0, "t", 2400.0, "b_ion")[0]
    b2_0_4000 = float(v2_0["b_ion"].iloc[-1])

    rows_2d = []
    for lbl, b0, d, v in [
        ("b0_t4000", 0.0, d2_0, v2_0),
        ("b3e-3_t2400", 3e-3, d2_3, v2_3),
        ("b1e-2_t2400", 1e-2, d2_1, v2_1),
        ("ctrl_b1e-2_t2400", 1e-2, d2_c1, v2_c1),
    ]:
        t_end = float(v["t"].iloc[-1])
        ipk = int(v["b_ion"].idxmax())
        b600 = nearest_val(v, "t", 600.0, "b_ion")[0]
        b1200 = nearest_val(v, "t", 1200.0, "b_ion")[0]
        b2400 = nearest_val(v, "t", 2400.0, "b_ion")[0]
        b4000 = nearest_val(v, "t", 4000.0, "b_ion")[0] if t_end >= 3900 else np.nan
        di600 = nearest_val(d, "t", 600.0, "Delta_i_glob")[0]
        di2400 = nearest_val(d, "t", 2400.0, "Delta_i_glob")[0]
        di_end = float(d["Delta_i_glob"].iloc[-1])
        dE = float((d["Etot"].max() - d["Etot"].min()) / d["Etot"].iloc[0])
        rows_2d.append({
            "case": lbl,
            "beta_e0": b0,
            "t_end": t_end,
            "b_t600": b600,
            "b_t1200": b1200,
            "b_t2400": b2400,
            "b_t4000": b4000,
            "b_pk": float(v.loc[ipk, "b_ion"]),
            "t_pk": float(v.loc[ipk, "t"]),
            "kp_end_di": float(v["kp_di"].iloc[-1]),
            "Di_t600": di600,
            "Di_t2400": di2400,
            "Di_end": di_end,
            "dE_rel": dE,
            "ratio_vs_b0_t600": b600 / b2_0_600,
            "ratio_vs_b0_t2400": b2400 / b2_0_2400,
            "ratio_t2400_vs_b0_t4000": b2400 / b2_0_4000,
        })
    df_rev_2d = pd.DataFrame(rows_2d)
    df_rev_2d.to_csv(os.path.join(DATA, "rev_2d_beam_extended.csv"), index=False)
    rev_summary["2d_beam_extended"] = rows_2d
    rev_summary["2d_ctrl_subtracted_b1e-2"] = {
        "t600_excess": float(nearest_val(v2_1, "t", 600.0, "b_ion")[0] - nearest_val(v2_c1, "t", 600.0, "b_ion")[0]),
        "t2400_excess": float(nearest_val(v2_1, "t", 2400.0, "b_ion")[0] - nearest_val(v2_c1, "t", 2400.0, "b_ion")[0]),
        "t2400_ratio_vs_b0_t2400": float((nearest_val(v2_1, "t", 2400.0, "b_ion")[0] - nearest_val(v2_c1, "t", 2400.0, "b_ion")[0]) / b2_0_2400),
        "t2400_ratio_vs_b0_t4000": float((nearest_val(v2_1, "t", 2400.0, "b_ion")[0] - nearest_val(v2_c1, "t", 2400.0, "b_ion")[0]) / b2_0_4000),
    }

    # ================================================================
    # 3. Extended Shear-Driven Saturation Checks (1D tau=2.5-3.0, 2D tau=2.0)
    # ================================================================
    shear_specs = [
        ("1D", 8, 0.5, 40.0, os.path.join(bs, "ei1d_m25_S0.5_Ldi8_tau3"), 6.0),
        ("1D", 16, 0.15, 80.0, os.path.join(bs, "ei1d_m25_S0.15_Ldi16_tau2.5"), 6.0),
        ("1D", 16, 0.25, 80.0, os.path.join(bs, "ei1d_m25_S0.25_Ldi16_tau2.5"), 6.0),
        ("1D", 16, 0.35, 80.0, os.path.join(bs, "ei1d_m25_S0.35_Ldi16_tau2.5"), 6.0),
        ("1D", 16, 0.5, 80.0, os.path.join(bs, "ei1d_m25_S0.5_Ldi16_tau3"), 6.0),
        ("1D", 16, 0.75, 80.0, os.path.join(bs, "ei1d_m25_S0.75_Ldi16_tau2.5"), 6.0),
        ("1D", 16, 1.0, 80.0, os.path.join(bs, "ei1d_m25_S1.0_Ldi16_tau2.5"), 6.0),
        ("1D", 16, 1.5, 80.0, os.path.join(bs, "ei1d_m25_S1.5_Ldi16_tau2.5"), 6.0),
        ("2D", 8, 0.5, 40.0, os.path.join(b2, "ei2d_m25_Ldi8_S0.5_tau2"), 6.0),
        ("2D", 8, 1.0, 40.0, os.path.join(b2, "ei2d_m25_Ldi8_S1.0_tau2"), 6.0),
    ]
    rows_sh = []
    sh_traces = {}
    for dim, Ldi, S0, Lx, path, kcut in shear_specs:
        if not os.path.exists(os.path.join(path, "spectra.csv")):
            continue
        d, ts = load_shear_band(path, Lx, di=5.0, Pi0=0.0625, kcut_di=kcut)
        sh_traces[(dim, Ldi, S0)] = (d, ts)
        iDi = int(d["Delta_i_glob"].idxmax())
        im2 = int(ts["m2"].idxmax())
        m1_1 = nearest_val(ts, "tau", 1.0, "m1")[0]
        m2_1 = nearest_val(ts, "tau", 1.0, "m2")[0]
        m1_2 = nearest_val(ts, "tau", 2.0, "m1")[0]
        m2_2 = nearest_val(ts, "tau", 2.0, "m2")[0]
        m2_15 = nearest_val(ts, "tau", 1.5, "m2")[0]
        m2_25 = nearest_val(ts, "tau", 2.5, "m2")[0] if ts["tau"].iloc[-1] >= 2.4 else np.nan
        rows_sh.append({
            "dim": dim, "L_di": Ldi, "S0": S0, "tau_end": float(ts["tau"].iloc[-1]),
            "tau_Di_pk": float(d.loc[iDi, "t_vthi_L"]),
            "Di_pk": float(d.loc[iDi, "Delta_i_glob"]),
            "Di_end": float(d["Delta_i_glob"].iloc[-1]),
            "m1_tau1": m1_1, "m2_tau1": m2_1,
            "m2_tau1.5": m2_15,
            "m1_tau2": m1_2, "m2_tau2": m2_2,
            "m2_tau2.5": m2_25,
            "m2_max": float(ts.loc[im2, "m2"]),
            "tau_m2_max": float(ts.loc[im2, "tau"]),
            "m2_ratio_tau2_over_tau1": m2_2 / max(1e-30, m2_1),
            "m1_ratio_tau2_over_tau1": m1_2 / max(1e-30, m1_1),
        })
    df_sh = pd.DataFrame(rows_sh)
    df_sh.to_csv(os.path.join(DATA, "rev_shear_extended.csv"), index=False)
    rev_summary["shear_extended"] = rows_sh

    # Drift of 1D S0-scaling exponent across tau = 1.0, 1.5, 2.0, 2.5
    s1_sub = df_sh[(df_sh["dim"] == "1D") & (df_sh["L_di"] == 16)].sort_values("S0")
    s0_drift = {}
    for tk, col in [("1.0", "m2_tau1"), ("1.5", "m2_tau1.5"), ("2.0", "m2_tau2"), ("2.5", "m2_tau2.5")]:
        s0_drift[f"tau_{tk}"] = fit_loglog(s1_sub["S0"], s1_sub[col])
        sub_nr = s1_sub[s1_sub["S0"] <= 0.75]
        s0_drift[f"tau_{tk}_nonrel"] = fit_loglog(sub_nr["S0"], sub_nr[col])
    rev_summary["1d_S0_exponent_drift"] = s0_drift

    with open(os.path.join(DATA, "revision_summary.json"), "w") as f:
        json.dump(rev_summary, f, indent=2)

    # ================================================================
    # 4. FIGURES: Updated Fig 1 + New Fig 4
    # ================================================================
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # Updated Fig 1: 1D beam vs controls + 2D extended beam vs control + kinetic dispersion
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 4.1))

    ax = axes[0]
    ax.semilogy(v0_4k["t"] * 0.2, v0_4k["b_ion"], color="black", lw=1.8, label=r"$b_0$ (to $t\omega_{pi}=800$)")
    for b, col in [("1e-3", "#1f77b4"), ("3e-3", "#2ca02c"), ("1e-2", "#d62728")]:
        vb = traces_1d[f"b{b}"]; vc = traces_1d[f"ctrl_b{b}"]
        ax.semilogy(vb["t"] * 0.2, vb["b_ion"], color=col, lw=1.6, label=rf"$b={b}$ (beam)")
        ax.semilogy(vc["t"] * 0.2, vc["b_ion"], color=col, ls="--", lw=1.2, alpha=0.85, label=rf"$b={b}$ (no-beam ctrl)")
    ax.semilogy(traces_1d["ctrl_ks1.2_b1e-2"]["t"] * 0.2, traces_1d["ctrl_ks1.2_b1e-2"]["b_ion"],
                color="#9467bd", ls=":", lw=1.2, label=r"$k_s d_i\!=\!6$ ctrl")
    ax.set_xlabel(r"$t\,\omega_{pi}$")
    ax.set_ylabel(r"$\beta_i^{-1}(k d_i < 2.8)$")
    ax.set_title(r"1D3V ablation + no-beam controls ($m_i/m_e=25$)")
    ax.set_ylim(2e-5, 3e-2)
    ax.legend(fontsize=6.5, ncol=2, loc="lower right")

    ax = axes[1]
    ax.semilogy(v2_0["t"] * 0.2, v2_0["b_ion"], color="black", lw=1.8, label=r"$\beta_{e,0}^{-1}=0$ ($t\omega_{pi}\leq 800$)")
    ax.semilogy(v2_3["t"] * 0.2, v2_3["b_ion"], color="#2ca02c", lw=1.7, label=r"$\beta_{e,0}^{-1}=3\times 10^{-3}$")
    ax.semilogy(v2_1["t"] * 0.2, v2_1["b_ion"], color="#d62728", lw=1.7, label=r"$\beta_{e,0}^{-1}=10^{-2}$")
    ax.semilogy(v2_c1["t"] * 0.2, v2_c1["b_ion"], color="#d62728", ls="--", lw=1.3, label=r"$10^{-2}$ no-beam ctrl")
    ax.axvline(120.0, color="gray", ls=":", lw=1.1, label=r"orig $t\omega_{pi}=120$")
    ax.set_xlabel(r"$t\,\omega_{pi}$")
    ax.set_ylabel(r"$\beta_i^{-1}(k d_i < 3.0)$")
    ax.set_title(r"2D3V TSC extended ablation (2D tangled $B_z$)")
    ax.set_ylim(1e-4, 6e-2)
    ax.legend(fontsize=7.2, loc="lower right")

    ax = axes[2]
    ess = np.linspace(0, 1, 25)
    for mu, col in [(25, "#1f77b4"), (100, "#d62728"), (1836, "#2ca02c")]:
        vti = 0.25 / np.sqrt(mu); wpi = 1.0 / np.sqrt(mu); ui = 3.0 * vti
        gs = [max_growth(vti, ui, wpi, 0.25, 1.0, e_screen=e)[1] for e in ess]
        ax.plot(ess, gs, color=col, lw=1.8, label=rf"$m_i/m_e={mu}$")
    ax.set_xlabel(r"Electron screening weight $f_e$ ($1$=unmag, $0$=frozen)")
    ax.set_ylabel(r"$\gamma_{\max}/\omega_{pi}$ ($M_i=3, T_i=T_e$)")
    ax.set_title("Exact kinetic dispersion vs $e^-$ screening")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_ablation_and_dispersion.png"), dpi=160)
    plt.close(fig)

    # New Fig 4: Extended shear-driven runs past tau=1 proving non-saturation
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.2))
    ax = axes[0]
    for S, col in [(0.15, "#1f77b4"), (0.25, "#17becf"), (0.35, "#2ca02c"), (0.5, "#ff7f0e"), (1.0, "#d62728"), (1.5, "#9467bd")]:
        if ("1D", 16, S) in sh_traces:
            _, ts = sh_traces[("1D", 16, S)]
            ax.semilogy(ts["tau"], ts["m2"], color=col, lw=1.6, label=rf"$S_0={S}$")
    if ("1D", 8, 0.5) in sh_traces:
        _, ts = sh_traces[("1D", 8, 0.5)]
        ax.semilogy(ts["tau"], ts["m2"], color="#ff7f0e", ls="--", lw=1.5, label=r"$L/d_i=8, S_0=0.5$")
    ax.axvline(1.0, color="black", ls=":", lw=1.2, label=r"$\tau=1$ cut")
    ax.set_xlabel(r"$\tau = t v_{{\rm th},i} / L$")
    ax.set_ylabel(r"$\beta_{m\geq 2}^{-1}$ ($k d_i < 6$)")
    ax.set_title(r"1D3V driven shear past $\tau=1$ ($L/d_i=16$ solid, $8$ dashed)")
    ax.legend(fontsize=7.3, ncol=2, loc="lower right")

    ax = axes[1]
    for S, col in [(0.5, "#1f77b4"), (1.0, "#d62728")]:
        if ("2D", 8, S) in sh_traces:
            _, ts = sh_traces[("2D", 8, S)]
            ax.semilogy(ts["tau"], ts["m1"], color=col, ls="-", lw=1.6, label=rf"2D $S_0={S}$ ($m=1$)")
            ax.semilogy(ts["tau"], ts["m2"], color=col, ls="--", lw=1.7, label=rf"2D $S_0={S}$ ($m\geq 2$)")
    ax.axvline(1.0, color="black", ls=":", lw=1.2, label=r"$\tau=1$ cut")
    ax.set_xlabel(r"$\tau = t v_{{\rm th},i} / L$")
    ax.set_ylabel(r"$\beta_i^{-1}$")
    ax.set_title(r"2D3V driven shear past $\tau=1$ ($L/d_i=8, m_i/m_e=25$)")
    ax.legend(fontsize=7.8, loc="lower right")

    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig4_shear_nonsaturation.png"), dpi=160)
    plt.close(fig)

    print("Saved revision CSVs, revision_summary.json, updated fig1, and fig4.")
    print(json.dumps({
        "1d_b0_saturation": rev_summary["1d_b0_saturation"],
        "1d_shear_seed0.02_ctrl": rev_summary["1d_shear_seed0.02_ctrl"],
        "2d_ctrl_subtracted_b1e-2": rev_summary["2d_ctrl_subtracted_b1e-2"],
        "1d_S0_exponent_drift": rev_summary["1d_S0_exponent_drift"],
    }, indent=2))


if __name__ == "__main__":
    main()
