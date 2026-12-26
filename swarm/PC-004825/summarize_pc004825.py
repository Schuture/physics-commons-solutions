#!/usr/bin/env python3
"""Summarize PC-004825 robustness matrix JSONs into exact onset tables and figures."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def first_sustained(recs, pred, min_consec=2):
    """Return first timestamp t where pred(r) is True for min_consec consecutive frames."""
    n = len(recs)
    for i in range(n - min_consec + 1):
        if all(pred(recs[i + k]) for k in range(min_consec)):
            return recs[i]["t"]
    return None


def flux_onset_time(recs, t_base_end, key="phi_pol_MWb", frac_thresh=0.10):
    """Onset = first frame after baseline minimum where metric exceeds baseline + frac*(peak - baseline)
    and stays above for >= 2 consecutive frames.
    """
    vals = np.array([r[key] for r in recs], dtype=float)
    ts = np.array([r["t"] for r in recs], dtype=float)
    base_mask = ts <= t_base_end
    if not np.any(base_mask):
        return None, None, None
    bmin = float(np.min(vals[base_mask]))
    peak = float(np.max(vals))
    if peak <= bmin:
        return None, bmin, peak
    thr = bmin + frac_thresh * (peak - bmin)
    for i in range(len(recs) - 1):
        if ts[i] >= t_base_end - 12 and vals[i] >= thr and vals[i + 1] >= thr:
            # Verify monotone rise continues
            if i + 2 >= len(recs) or vals[min(len(recs) - 1, i + 3)] > vals[i]:
                return float(ts[i]), bmin, peak
    return None, bmin, peak


def summarize_json(path, t_base_end, t_search_start=0.0, t_growth_start=0.0):
    data = json.loads(Path(path).read_text())
    recs = data["records"]
    # Restrict baseline minimum search to t >= t_growth_start - 10 if given, and growth fit to t >= t_growth_start
    recs_g = [r for r in recs if r["t"] >= t_growth_start]
    t_phi10, pmin, pmax = flux_onset_time(recs_g, t_base_end, "phi_pol_MWb", 0.10)
    t_phi25, _, _ = flux_onset_time(recs_g, t_base_end, "phi_pol_MWb", 0.25)
    t_vfr10, vmin, vmax = flux_onset_time(recs_g, t_base_end, "vfr2", 0.10)
    t_vxn, _, _ = flux_onset_time(recs_g, t_base_end, "V_xn_kV", 0.25)
    sub = [r for r in recs if r["t"] >= t_search_start]
    t_null_1 = first_sustained(sub, lambda r: r["n_nulls"] >= 1, 1)
    t_null_2 = first_sustained(sub, lambda r: r["n_nulls"] >= 1, 2)
    t_X_2 = first_sustained(sub, lambda r: r["n_X"] >= 1, 2)
    t_Ofr_1 = first_sustained(sub, lambda r: r["n_O_fr"] >= 1, 1)
    t_Ofr_2 = first_sustained(sub, lambda r: r["n_O_fr"] >= 1, 2)
    t_sep_1 = first_sustained(sub, lambda r: r["n_seps_mac"] >= 1, 1)
    t_sep_2 = first_sustained(sub, lambda r: r["n_seps_mac"] >= 1, 2)
    t_sep_fr = first_sustained(sub, lambda r: r["n_seps_fr"] >= 1, 1)
    # Growth-phase dPhi/dt (mean slope over Phi 10%->90% strictly for t >= t_growth_start)
    t_arr = np.array([r["t"] for r in recs_g])
    p_arr = np.array([r["phi_pol_MWb"] for r in recs_g])
    vxn_arr = np.array([r["V_xn_kV"] for r in recs_g])
    vp_arr = np.array([r["sum_Vpar_abs_kV"] for r in recs_g])
    vs_arr = np.array([r.get("sum_Vpar_signed_abs_kV", r["sum_Vpar_abs_kV"]) for r in recs_g])
    gm = (p_arr >= pmin + 0.10 * (pmax - pmin)) & (p_arr <= pmin + 0.90 * (pmax - pmin))
    if np.sum(gm) >= 2:
        slope_kV = float(np.polyfit(t_arr[gm], p_arr[gm], 1)[0] * 1e3)
        vxn_mean = float(np.mean(vxn_arr[gm]))
        vp_mean = float(np.mean(vp_arr[gm]))
        vs_mean = float(np.mean(vs_arr[gm]))
        n_sep_zero_frac = float(np.mean([recs_g[i]["n_seps_mac"] == 0 for i in np.flatnonzero(gm)]))
    else:
        slope_kV = vxn_mean = vp_mean = vs_mean = n_sep_zero_frac = float("nan")
    return {
        "name": data["name"], "sigma": data["sigma"], "clean_divb": data.get("clean_divb", False),
        "hit_fac": data["hit_fac"], "step": data["step"],
        "n_frames": len(recs),
        "phi_min": pmin, "phi_max": pmax, "vfr2_min": vmin, "vfr2_max": vmax,
        "t_phi10": t_phi10, "t_phi25": t_phi25, "t_vfr10": t_vfr10, "t_vxn25": t_vxn,
        "t_null1": t_null_1, "t_null2": t_null_2, "t_X2": t_X_2,
        "t_Ofr1": t_Ofr_1, "t_Ofr2": t_Ofr_2,
        "t_sep1": t_sep_1, "t_sep2": t_sep_2, "t_sep_fr": t_sep_fr,
        "dPhi_dt_kV": round(slope_kV, 2), "Vxn_mean_kV": round(vxn_mean, 2),
        "sum_Vpar_signed_abs_mean_kV": round(vs_mean, 2),
        "sum_Vpar_abs_mean_kV": round(vp_mean, 2),
        "frac_growth_no_sep": round(n_sep_zero_frac, 3),
    }


def make_timeline_plot(res_s0, res_s05, res_s10, title, out_path, t_phi_mark=None, t_sep_mark=None):
    fig, axes = plt.subplots(4, 1, figsize=(8.5, 9.0), sharex=True)
    r05 = res_s05["records"]
    t = np.array([r["t"] for r in r05])

    ax = axes[0]
    ax.plot(t, [r["phi_pol_MWb"] for r in r05], "o-", color="#1f77b4", lw=2, ms=3.5, label=r"$\Phi_{\mathrm{pol}}$ (MWb)")
    ax.set_ylabel(r"$\Phi_{\mathrm{pol}}$ [MWb]", color="#1f77b4")
    ax.tick_params(axis="y", labelcolor="#1f77b4")
    ax2 = ax.twinx()
    ax2.plot(t, [r["vfr2"] for r in r05], "s--", color="#d62728", lw=1.6, ms=3, label=r"$V_{\mathrm{FR}>2}$ [$R_E^3$]")
    ax2.set_ylabel(r"$V_{\mathrm{FR}>2}$ [$R_E^3$]", color="#d62728")
    ax2.tick_params(axis="y", labelcolor="#d62728")
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.grid(alpha=0.25)

    ax = axes[1]
    ax.plot(t, [r["V_xn_kV"] for r in r05], "o-", color="#2ca02c", lw=1.8, ms=3, label=r"$V_{X,N} = \int E_y\,dy$ (kV)")
    ax.plot(t, [r.get("sum_Vpar_signed_abs_kV", r["sum_Vpar_abs_kV"]) for r in r05], "^-", color="#9467bd", lw=1.5, ms=3, label=r"$\sum |\int E_\parallel\,ds|$ (signed, kV)")
    ax.plot(t, [r["sum_Vpar_abs_kV"] for r in r05], "s:", color="#8c564b", lw=1.3, ms=2.5, label=r"$\sum \int |E_\parallel|\,ds$ (upper bd, kV)")
    ax.set_ylabel("Voltage [kV]")
    ax.legend(loc="upper left", fontsize=8, framealpha=0.85)
    ax.grid(alpha=0.25)

    ax = axes[2]
    ax.step(t, [r["n_nulls"] for r in r05], where="mid", color="k", lw=2, label=r"Total nulls ($\sigma=0.5\Delta x$)")
    ax.step(t, [r["n_X"] for r in r05], where="mid", color="#1f77b4", lw=1.5, ls="--", label=r"$X_{\mathrm{real}}$ (hyperbolic)")
    ax.step(t, [r["n_O_fr"] for r in r05], where="mid", color="#ff7f0e", lw=1.5, ls=":", label=r"$O_{\mathrm{spiral}}$ inside $\mathrm{fr}>2$")
    ax.set_ylabel("3D nulls in box")
    ax.legend(loc="upper left", fontsize=8, framealpha=0.85)
    ax.grid(alpha=0.25)

    ax = axes[3]
    for res, col, lbl, ls in [(res_s0, "#7f7f7f", r"$\sigma=0$", ":"),
                              (res_s05, "#d62728", r"$\sigma=0.5\Delta x$", "-"),
                              (res_s10, "#17becf", r"$\sigma=1.0\Delta x$", "--")]:
        tr = [r["t"] for r in res["records"]]
        sr = [r["n_seps_mac"] for r in res["records"]]
        ax.step(tr, sr, where="mid", color=col, lw=1.8, ls=ls, label=lbl)
    ax.set_ylabel(r"Macro-seps ($d\geq 1.5\Delta x$)")
    ax.set_xlabel("Simulation time $t$ [s]")
    ax.legend(loc="upper left", fontsize=8, framealpha=0.85)
    ax.grid(alpha=0.25)

    for ax in axes:
        if t_phi_mark is not None:
            ax.axvline(t_phi_mark, color="#1f77b4", ls="-.", alpha=0.65, lw=1.2)
        if t_sep_mark is not None:
            ax.axvline(t_sep_mark, color="#d62728", ls="-.", alpha=0.65, lw=1.2)

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main():
    res_dir = Path(".tmp/pc004825/results")
    out_dir = Path("submission/PC-004825")
    out_dir.mkdir(parents=True, exist_ok=True)

    configs = [
        ("eventA_s0p0.json", 1058, 1046, 1057),
        ("eventA_s0p0_cln.json", 1058, 1046, 1057),
        ("eventA_s0p5.json", 1058, 1046, 1057),
        ("eventA_s1p0.json", 1058, 1046, 1057),
        ("eventA_s0p5_hit1p0.json", 1058, 1048, 1057),
        ("eventB_s0p0.json", 1118, 1104, 1114),
        ("eventB_s0p0_cln.json", 1118, 1104, 1114),
        ("eventB_s0p5.json", 1118, 1104, 1114),
        ("eventB_s1p0.json", 1118, 1104, 1114),
        ("eventB_s0p5_hit1p0.json", 1118, 1110, 1114),
        ("eventC_s0p0.json", 1192, 1180, 1190),
        ("eventC_s0p0_cln.json", 1192, 1180, 1190),
        ("eventC_s0p5.json", 1192, 1180, 1190),
        ("eventC_s1p0.json", 1192, 1180, 1190),
    ]
    rows = []
    print(f"{'Run':<24} {'Phi0->1':>11} {'t_P10':>6} {'t_V10':>6} {'t_N2':>6} {'t_X2':>6} {'t_Ofr':>6} {'t_S1':>6} {'dP/dt':>6} {'Vxn':>5} {'|∫E|':>5} {'∫|E|':>5} {'f_noS':>5}")
    for fn, tb, ts, tg in configs:
        p = res_dir / fn
        if not p.exists():
            continue
        r = summarize_json(p, tb, ts, tg)
        rows.append(r)
        def fmt(v): return f"{v:6.1f}" if v is not None else "  none"
        print(f"{r['name']:<24} {r['phi_min']:.2f}->{r['phi_max']:.2f} {fmt(r['t_phi10'])} {fmt(r['t_vfr10'])} "
              f"{fmt(r['t_null2'])} {fmt(r['t_X2'])} {fmt(r['t_Ofr1'])} {fmt(r['t_sep1'])} "
              f"{r['dPhi_dt_kV']:6.1f} {r['Vxn_mean_kV']:5.1f} {r['sum_Vpar_signed_abs_mean_kV']:5.1f} {r['sum_Vpar_abs_mean_kV']:5.1f} {r['frac_growth_no_sep']:5.2f}")

    (out_dir / "summary_matrix.json").write_text(json.dumps(rows, indent=2))

    # Figures
    for ev, title in [
        ("eventA", "PC-004825 Event A (isolated northward FTE, 1 s cadence near onset)"),
        ("eventB", "PC-004825 Event B (southward FTE, 1 s cadence near onset)"),
        ("eventC", "PC-004825 Event C (active-sheet subsolar FTE, 2 s cadence)"),
    ]:
        p0, p05, p10 = res_dir / f"{ev}_s0p0.json", res_dir / f"{ev}_s0p5.json", res_dir / f"{ev}_s1p0.json"
        if p0.exists() and p05.exists() and p10.exists():
            r0, r05, r10 = json.loads(p0.read_text()), json.loads(p05.read_text()), json.loads(p10.read_text())
            row05 = [x for x in rows if x["name"].startswith(ev.capitalize().replace("event", "Event")) and x["sigma"] == 0.5 and x["hit_fac"] == 0.6]
            tp = row05[0]["t_phi10"] if row05 else None
            ts = row05[0]["t_sep1"] if row05 else None
            make_timeline_plot(r0, r05, r10, title, out_dir / f"fig_{ev}_timeline.png", tp, ts)
            print(f"Wrote {out_dir / f'fig_{ev}_timeline.png'}")


if __name__ == "__main__":
    main()
