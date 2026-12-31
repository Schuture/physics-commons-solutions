#!/usr/bin/env python3
"""Summarize PC-004825 robustness matrix JSONs and two-sided flux-budget/topology JSON
into uniform onset tables, summary_matrix.json, and publication figures.

Uniform primary flux-onset definition applied identically to all three events:
  t_Phi10 = first timestamp after pre-growth baseline minimum (t >= t_min) where
  Phi_pol(t) >= Phi_min + 0.10 * (Phi_max - Phi_min) for >= 2 consecutive frames
  and continues rising.
Also evaluates f in {1%, 2%, 5%, 10%, 25%} identically across all three events.
"""
import argparse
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
    """Uniform sustained fractional-rise onset criterion:
    Let Phi_min = min(metric[t <= t_base_end]) at timestamp t_min, and Phi_max = max(metric).
    Returns first timestamp t >= t_min where metric >= Phi_min + frac*(Phi_max - Phi_min)
    for >= 2 consecutive frames and continues rising.
    """
    vals = np.array([r[key] for r in recs], dtype=float)
    ts = np.array([r["t"] for r in recs], dtype=float)
    base_mask = ts <= t_base_end
    if not np.any(base_mask):
        return None, None, None, None
    b_idx = np.flatnonzero(base_mask)
    i_min = b_idx[int(np.argmin(vals[b_idx]))]
    bmin = float(vals[i_min])
    bstd = float(np.std(vals[b_idx]))
    peak = float(np.max(vals))
    if peak <= bmin:
        return None, bmin, peak, bstd
    thr = bmin + frac_thresh * (peak - bmin)
    for i in range(i_min, len(recs) - 1):
        if vals[i] >= thr and vals[i + 1] >= thr:
            if i + 2 >= len(recs) or vals[min(len(recs) - 1, i + 3)] > vals[i]:
                return float(ts[i]), bmin, peak, bstd
    return None, bmin, peak, bstd


def summarize_json(path, t_base_end, t_search_start=0.0, t_growth_start=0.0,
                   flux_override_recs=None, budget_summary=None):
    data = json.loads(Path(path).read_text())
    recs = data["records"]
    # If cleanly isolated Event A Phi series is supplied, use it for uniform Phi onset
    if flux_override_recs is not None:
        phi_map = {round(r["t"], 1): r["phi_pol_MWb"] for r in flux_override_recs}
        recs_phi = [{"t": r["t"], "phi_pol_MWb": phi_map[round(r["t"], 1)]}
                    for r in flux_override_recs]
        t_phi1, pmin, pmax, pstd = flux_onset_time(recs_phi, t_base_end, "phi_pol_MWb", 0.01)
        t_phi2, _, _, _ = flux_onset_time(recs_phi, t_base_end, "phi_pol_MWb", 0.02)
        t_phi5, _, _, _ = flux_onset_time(recs_phi, t_base_end, "phi_pol_MWb", 0.05)
        t_phi10, _, _, _ = flux_onset_time(recs_phi, t_base_end, "phi_pol_MWb", 0.10)
        t_phi25, _, _, _ = flux_onset_time(recs_phi, t_base_end, "phi_pol_MWb", 0.25)
    else:
        recs_g = [r for r in recs if r["t"] >= t_growth_start]
        t_phi1, pmin, pmax, pstd = flux_onset_time(recs_g, t_base_end, "phi_pol_MWb", 0.01)
        t_phi2, _, _, _ = flux_onset_time(recs_g, t_base_end, "phi_pol_MWb", 0.02)
        t_phi5, _, _, _ = flux_onset_time(recs_g, t_base_end, "phi_pol_MWb", 0.05)
        t_phi10, _, _, _ = flux_onset_time(recs_g, t_base_end, "phi_pol_MWb", 0.10)
        t_phi25, _, _, _ = flux_onset_time(recs_g, t_base_end, "phi_pol_MWb", 0.25)

    recs_g = [r for r in recs if r["t"] >= t_growth_start]
    t_vfr10, vmin, vmax, _ = flux_onset_time(recs_g, t_base_end if t_base_end >= t_growth_start else t_growth_start + 1.5, "vfr2", 0.10)
    sub = [r for r in recs if r["t"] >= t_search_start]
    t_null_1 = first_sustained(sub, lambda r: r["n_nulls"] >= 1, 1)
    t_null_2 = first_sustained(sub, lambda r: r["n_nulls"] >= 1, 2)
    t_X_2 = first_sustained(sub, lambda r: r["n_X"] >= 1, 2)
    t_Ofr_1 = first_sustained(sub, lambda r: r["n_O_fr"] >= 1, 1)
    t_Ofr_2 = first_sustained(sub, lambda r: r["n_O_fr"] >= 1, 2)
    t_sep_1 = first_sustained(sub, lambda r: r["n_seps_mac"] >= 1, 1)
    t_sep_2 = first_sustained(sub, lambda r: r["n_seps_mac"] >= 1, 2)
    t_sep_fr = first_sustained(sub, lambda r: r["n_seps_fr"] >= 1, 1)

    # Growth-phase metrics on the 10%->90% interval starting at t_phi10
    if flux_override_recs is not None:
        phi_map = {round(r["t"], 1): r["phi_pol_MWb"] for r in flux_override_recs}
        recs_eval = [r for r in recs if round(r["t"], 1) in phi_map]
        t_arr = np.array([r["t"] for r in recs_eval])
        p_arr = np.array([phi_map[round(r["t"], 1)] for r in recs_eval])
    else:
        recs_eval = recs_g
        t_arr = np.array([r["t"] for r in recs_eval])
        p_arr = np.array([r["phi_pol_MWb"] for r in recs_eval])

    vp_arr = np.array([r["sum_Vpar_abs_kV"] for r in recs_eval])
    vs_arr = np.array([r.get("sum_Vpar_signed_abs_kV", r["sum_Vpar_abs_kV"]) for r in recs_eval])
    gm = (p_arr >= pmin + 0.10 * (pmax - pmin)) & (p_arr <= pmin + 0.90 * (pmax - pmin))
    if t_phi10 is not None:
        gm = gm & (t_arr >= t_phi10 - 0.1)
    if np.sum(gm) >= 2:
        slope_kV = float(np.polyfit(t_arr[gm], p_arr[gm], 1)[0] * 1e3)
        vp_mean = float(np.mean(vp_arr[gm]))
        vs_mean = float(np.mean(vs_arr[gm]))
        n_sep_zero_frac = float(np.mean([recs_eval[i]["n_seps_mac"] == 0 for i in np.flatnonzero(gm)]))
    else:
        slope_kV = vp_mean = vs_mean = n_sep_zero_frac = float("nan")

    out = {
        "name": data["name"], "sigma": data["sigma"], "clean_divb": data.get("clean_divb", False),
        "hit_fac": data["hit_fac"], "step": data["step"],
        "n_frames": len(recs),
        "phi_min": round(pmin, 4), "phi_base_std": round(pstd, 4), "phi_max": round(pmax, 4),
        "vfr2_min": vmin, "vfr2_max": vmax,
        "t_phi1": t_phi1, "t_phi2": t_phi2, "t_phi5": t_phi5, "t_phi10": t_phi10, "t_phi25": t_phi25,
        "t_vfr10": t_vfr10,
        "t_null1": t_null_1, "t_null2": t_null_2, "t_X2": t_X_2,
        "t_Ofr1": t_Ofr_1, "t_Ofr2": t_Ofr_2,
        "t_sep1": t_sep_1, "t_sep2": t_sep_2, "t_sep_fr": t_sep_fr,
        "dPhi_dt_kV": round(slope_kV, 2),
        "sum_Vpar_signed_abs_mean_kV": round(vs_mean, 2),
        "sum_Vpar_abs_mean_kV": round(vp_mean, 2),
        "frac_growth_no_sep": round(n_sep_zero_frac, 3),
    }
    if budget_summary is not None:
        gb = budget_summary["growth_budget"]
        out.update({
            "frac_S_lim_mean": gb.get("frac_S_lim_mean"),
            "V_O_mean_kV": gb.get("V_O_mean_kV"),
            "V_XN_minus_O_mean_kV": gb.get("V_XN_minus_O_mean_kV"),
            "V_XS_minus_O_mean_kV": gb.get("V_XS_minus_O_mean_kV"),
            "V_Xlim_minus_O_mean_kV": gb.get("V_Xlim_minus_O_mean_kV"),
            "Vni_Xlim_minus_O_mean_kV": gb.get("Vni_Xlim_minus_O_mean_kV"),
            "XS_4dom_frac_mean": gb.get("XS_4dom_frac_mean"),
            "XN_4dom_frac_mean": gb.get("XN_4dom_frac_mean"),
            "XS_dz_to_sep4_RE_mean": gb.get("XS_dz_to_sep4_RE_mean"),
            "XN_dz_to_sep4_RE_mean": gb.get("XN_dz_to_sep4_RE_mean"),
        })
    return out


def make_timeline_plot(res_s0, res_s05, res_s10, fb_recs, title, out_path,
                       t_phi10=None, t_sep1=None, t_early_band=None):
    fig, axes = plt.subplots(4, 1, figsize=(8.8, 9.5), sharex=True)
    r05 = res_s05["records"]
    t_topo = np.array([r["t"] for r in r05])

    # Align flux-budget records onto the event's timeline
    t_fb = np.array([r["t"] for r in fb_recs])
    m_fb = (t_fb >= t_topo[0] - 0.6) & (t_fb <= t_topo[-1] + 0.6)
    fb_sub = [r for r, ok in zip(fb_recs, m_fb) if ok]
    tf = np.array([r["t"] for r in fb_sub])
    phi_f = np.array([r["phi_pol_MWb"] for r in fb_sub])
    dphi_dt = np.gradient(phi_f, tf) * 1e3  # kV

    # Panel 0: Phi_pol & V_{FR>2}
    ax = axes[0]
    ax.plot(tf, phi_f, "o-", color="#1f77b4", lw=2, ms=3.5, label=r"$\Phi_{\mathrm{pol}}$ (MWb)")
    ax.set_ylabel(r"$\Phi_{\mathrm{pol}}$ [MWb]", color="#1f77b4")
    ax.tick_params(axis="y", labelcolor="#1f77b4")
    ax2 = ax.twinx()
    ax2.plot(t_topo, [r["vfr2"] for r in r05], "s--", color="#d62728", lw=1.6, ms=3, label=r"$V_{\mathrm{FR}>2}$ [$R_E^3$]")
    ax2.set_ylabel(r"$V_{\mathrm{FR}>2}$ [$R_E^3$]", color="#d62728")
    ax2.tick_params(axis="y", labelcolor="#d62728")
    ax.set_title(title, fontsize=10.8, fontweight="bold")
    ax.grid(alpha=0.25)

    # Panel 1: Two-sided X-minus-O flux budget vs dPhi/dt & internal separator voltages
    ax = axes[1]
    ax.plot(tf, dphi_dt, "k--", lw=1.8, label=r"$d\Phi_{\mathrm{pol}}/dt$ (kV)")
    ax.plot(tf, [r["V_XS_minus_O_kV"] for r in fb_sub], "o-", color="#1f77b4", lw=1.7, ms=3, label=r"$V_{X,S} - V_O$ (kV)")
    ax.plot(tf, [r["V_XN_minus_O_kV"] for r in fb_sub], "s:", color="#2ca02c", lw=1.5, ms=2.5, label=r"$V_{X,N} - V_O$ (kV)")
    ax.plot(tf, [r["V_Xlim_minus_O_kV"] for r in fb_sub], "-", color="#ff7f0e", lw=1.4, alpha=0.85, label=r"$V_{X,\mathrm{lim}} - V_O$ (kV)")
    ax.plot(t_topo, [r.get("sum_Vpar_signed_abs_kV", r["sum_Vpar_abs_kV"]) for r in r05], "^-", color="#9467bd", lw=1.4, ms=3, label=r"$\sum |\int E_\parallel\,ds|$ (signed)")
    ax.plot(t_topo, [r["sum_Vpar_abs_kV"] for r in r05], "d:", color="#8c564b", lw=1.2, ms=2.5, label=r"$\sum \int |E_\parallel|\,ds$ (upper bd)")
    ax.axhline(0.0, color="gray", lw=0.7, alpha=0.6)
    ax.set_ylabel("Rate / Voltage [kV]")
    yhi = max(np.nanmax(dphi_dt), np.nanmax([r["V_XS_minus_O_kV"] for r in fb_sub]),
              np.nanmax([r["V_XN_minus_O_kV"] for r in fb_sub]),
              np.nanmax([r["sum_Vpar_abs_kV"] for r in r05]))
    ylo = min(0.0, np.nanmin(dphi_dt), np.nanmin([r["V_XS_minus_O_kV"] for r in fb_sub]))
    ax.set_ylim(ylo - 0.08 * (yhi - ylo), yhi * 1.28)
    ax.legend(loc="upper left", ncol=3, fontsize=7.3, framealpha=0.9)
    ax.grid(alpha=0.25)

    # Panel 2: 3D nulls
    ax = axes[2]
    ax.step(t_topo, [r["n_nulls"] for r in r05], where="mid", color="k", lw=2, label=r"Total nulls ($\sigma=0.5\Delta x$)")
    ax.step(t_topo, [r["n_X"] for r in r05], where="mid", color="#1f77b4", lw=1.5, ls="--", label=r"$X_{\mathrm{real}}$ (hyperbolic)")
    ax.step(t_topo, [r["n_O_fr"] for r in r05], where="mid", color="#ff7f0e", lw=1.5, ls=":", label=r"$O_{\mathrm{spiral}}$ inside $\mathrm{fr}>2$")
    ax.set_ylim(-0.3, max([r["n_nulls"] for r in r05]) * 1.28 + 0.5)
    ax.set_ylabel("3D nulls in box")
    ax.legend(loc="upper left", ncol=3, fontsize=7.5, framealpha=0.9)
    ax.grid(alpha=0.25)

    # Panel 3: Macro-separators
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
        if t_early_band is not None:
            ax.axvspan(t_early_band[0], t_early_band[1], color="#cccccc", alpha=0.35, zorder=0)
        if t_phi10 is not None:
            ax.axvline(t_phi10, color="#1f77b4", ls="-.", alpha=0.75, lw=1.3)
        if t_sep1 is not None:
            ax.axvline(t_sep1, color="#d62728", ls="-.", alpha=0.75, lw=1.3)

    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def make_flux_budget_and_sep4_plot(fb_data, out_path, audit_data=None):
    """3x3 summary figure across Events A, B, C:
    Row 1: z_XN, z_O, z_XS vs global 4-domain topological separator z_sep4(t)
           (showing both 3 R_E and unclipped 8 R_E northern crest in Event B).
    Row 2: Northern vs southern flux differences Phi_N, Phi_S, Phi_pol, and
           intervening sheath flux Phi_N - Phi_S.
    Row 3: Two-sided voltages dPhi_pol/dt vs V_XS-V_O, V_XN-V_O, V_Xlim-V_O, V_O,
           with shading marking the early V_XN-V_O > V_XS-V_O phase.
    """
    specs = [
        ("EventA_isolated_raw", "Event A (isolated virgin, $z_O \\geq 1 R_E$)", 1048, 1078, 1061.0, (1052.0, 1064.5)),
        ("EventB_raw", "Event B (southward, active trough)", 1100, 1142, 1125.0, (1112.0, 1131.5)),
        ("EventC_raw", "Event C (subsolar, active sheet)", 1180, 1212, 1192.0, None),
    ]
    fig, axes = plt.subplots(3, 3, figsize=(13.8, 9.4), sharex="col")
    for col, (key, title, t0, t1, t10, xn_band) in enumerate(specs):
        recs = [r for r in fb_data["events"][key] if t0 - 0.5 <= r["t"] <= t1 + 0.5]
        t = np.array([r["t"] for r in recs])
        def arr(k, src=recs):
            return np.array([np.nan if r[k] is None else float(r[k]) for r in src])
        zxs, zo, zxn, zs4 = arr("z_XS_wt"), arr("z_O_wt"), arr("z_XN_wt"), arr("z_sep4_med_RE")
        phi = arr("phi_pol_MWb")
        phi_s = arr("phi_S_MWb")
        phi_n = arr("phi_N_MWb")
        dphi = np.gradient(phi, t) * 1e3
        vo, vxno, vxso, vxl = arr("V_O_kV"), arr("V_XN_minus_O_kV"), arr("V_XS_minus_O_kV"), arr("V_Xlim_minus_O_kV")

        # Optional unclipped 8 R_E northern crest overlay for Event B
        b8_recs = None
        if col == 1 and audit_data is not None and "EventB_raw_cr8_unclipped" in audit_data.get("series", {}):
            b8_recs = [r for r in audit_data["series"]["EventB_raw_cr8_unclipped"] if t0 - 0.5 <= r["t"] <= t1 + 0.5]
            t8 = np.array([r["t"] for r in b8_recs])

        # Row 0: z positions vs 4-domain separator
        ax = axes[0, col]
        ax.plot(t, zs4, "c-", lw=2.8, alpha=0.85, label=r"4-domain sep $z_{\mathrm{sep},4}$")
        l_xn3, = ax.plot(t, zxn, "^--", color="#2ca02c", lw=1.4, ms=3.2,
                         label=(r"$z_{X,N}$ ($3\,R_E$ win)" if col == 1 else r"Northern crest $z_{X,N}$"))
        l_xn8 = None
        if b8_recs is not None:
            l_xn8, = ax.plot(t8, arr("z_XN_wt", b8_recs), "o:", color="#006400", lw=1.5, ms=2.6,
                             label=r"$z_{X,N}$ (unclipped $8\,R_E$)")
        ax.plot(t, zo, "o-", color="#7f7f7f", lw=1.5, ms=3.0, label=r"O-line $z_O$")
        ax.plot(t, zxs, "v-", color="#1f77b4", lw=1.8, ms=3.4, label=r"Southern crest $z_{X,S}$")
        ax.axvline(t10, color="#1f77b4", ls="-.", lw=1.1, alpha=0.7)
        if xn_band is not None:
            ax.axvspan(xn_band[0], xn_band[1], color="#2ca02c", alpha=0.08, zorder=0)
        ax.set_title(title, fontsize=10, fontweight="bold")
        if col == 0:
            ax.set_ylim(0.45, 5.15)
            ax.set_ylabel(r"$z_{\mathrm{GSE}}$ [$R_E$]")
            ax.legend(loc="lower left", fontsize=7.0, framealpha=0.92)
        elif col == 1 and l_xn8 is not None:
            ax.set_ylim(-3.9, 5.3)
            ax.legend(handles=[l_xn3, l_xn8], loc="lower left", fontsize=7.2, framealpha=0.92)
        ax.grid(alpha=0.25)

        # Row 1: Northern vs southern flux differences Phi_N, Phi_S, Phi_pol, Phi_N - Phi_S
        ax = axes[1, col]
        l_pn3, = ax.plot(t, phi_n, "^--", color="#2ca02c", lw=1.7, ms=3.2,
                         label=(r"$\Phi_N$ ($3\,R_E$ win)" if col == 1 else r"Northern $\Phi_N$"))
        l_pn8 = None
        if b8_recs is not None:
            l_pn8, = ax.plot(t8, arr("phi_N_MWb", b8_recs), "o:", color="#006400", lw=1.5, ms=2.6,
                             label=r"$\Phi_N$ (unclipped $8\,R_E$)")
        ax.plot(t, phi_s, "v-", color="#1f77b4", lw=1.8, ms=3.2, label=r"Southern $\Phi_S$")
        ax.plot(t, phi, "k-", lw=1.3, alpha=0.8, label=r"Closed island $\Phi_{\mathrm{pol}}$")
        ax.plot(t, phi_n - phi_s, ":", color="#9467bd", lw=1.5, label=r"Sheath $\Phi_N - \Phi_S$")
        ax.axhline(0.0, color="gray", lw=0.7, alpha=0.6)
        ax.axvline(t10, color="#1f77b4", ls="-.", lw=1.1, alpha=0.7)
        if xn_band is not None:
            ax.axvspan(xn_band[0], xn_band[1], color="#2ca02c", alpha=0.08, zorder=0)
        if col == 0:
            ax.set_ylabel("Poloidal flux [MWb]")
            ax.legend(loc="upper left", fontsize=7.2, framealpha=0.92)
        elif col == 1 and l_pn8 is not None:
            ax.legend(handles=[l_pn3, l_pn8], loc="upper left", fontsize=7.2, framealpha=0.92)
        ax.grid(alpha=0.25)

        # Row 2: Two-sided voltages
        ax = axes[2, col]
        ax.plot(t, dphi, "k--", lw=2.0, label=r"$d\Phi_{\mathrm{pol}}/dt$")
        ax.plot(t, vxso, "v-", color="#1f77b4", lw=1.7, ms=3.2, label=r"$V_{X,S} - V_O$")
        l_vn3, = ax.plot(t, vxno, "^:", color="#2ca02c", lw=1.6, ms=3.0,
                         label=(r"$V_{X,N} - V_O$ ($3\,R_E$ win)" if col == 1 else r"$V_{X,N} - V_O$"))
        l_vn8 = None
        if b8_recs is not None:
            l_vn8, = ax.plot(t8, arr("V_XN_minus_O_kV", b8_recs), "o:", color="#006400", lw=1.5, ms=2.5,
                             label=r"$V_{X,N} - V_O$ (unclipped $8\,R_E$)")
        ax.plot(t, vxl, "-", color="#ff7f0e", lw=1.4, alpha=0.9, label=r"$V_{X,\mathrm{lim}} - V_O$")
        ax.plot(t, vo, "s:", color="#d62728", lw=1.2, ms=2.4, alpha=0.75, label=r"$V_O$")
        ax.axhline(0.0, color="gray", lw=0.7, alpha=0.6)
        ax.axvline(t10, color="#1f77b4", ls="-.", lw=1.1, alpha=0.7)
        if xn_band is not None:
            ax.axvspan(xn_band[0], xn_band[1], color="#2ca02c", alpha=0.08, zorder=0,
                       label=r"Early $V_{X,N}\!-\!V_O > V_{X,S}\!-\!V_O$ ($3\,R_E$)" if col == 0 else None)
        ax.set_xlabel("Simulation time $t$ [s]")
        if col == 0:
            ax.set_ylabel("Rate / Voltage [kV]")
            ax.legend(loc="upper left", fontsize=6.7, framealpha=0.92)
        elif col == 1 and l_vn8 is not None:
            ax.set_ylim(-22, 74)
            ax.legend(handles=[l_vn3, l_vn8], loc="upper left", fontsize=7.0, framealpha=0.92)
        ax.grid(alpha=0.25)

    fig.suptitle(
        r"Two-X-line flux differences ($\Phi_N, \Phi_S$), X-minus-O rates, and global 4-domain separator across Events A, B, and C ($\sigma = 0$)",
        fontsize=10.8, fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, default=Path(__file__).parent / "results")
    ap.add_argument("--budget", type=Path, default=Path(__file__).parent / "flux_budget_and_topology.json")
    ap.add_argument("--audit", type=Path, default=Path(__file__).parent / "two_xline_audit.json")
    ap.add_argument("--out", type=Path, default=Path(__file__).parent)
    args = ap.parse_args()

    res_dir = args.results
    out_dir = args.out
    fb = json.loads(args.budget.read_text())
    audit = json.loads(args.audit.read_text()) if args.audit.exists() else None
    bsum = {s["label"]: s for s in fb["summaries"]}

    configs = [
        ("eventA_s0p0.json", 1051.5, 1046, 1057, fb["events"]["EventA_isolated_raw"], bsum["EventA_isolated_raw"]),
        ("eventA_s0p0_cln.json", 1051.5, 1046, 1057, fb["events"]["EventA_isolated_cln"], bsum["EventA_isolated_cln"]),
        ("eventA_s0p5.json", 1051.5, 1046, 1057, fb["events"]["EventA_isolated_raw"], bsum["EventA_isolated_raw"]),
        ("eventA_s1p0.json", 1051.5, 1046, 1057, fb["events"]["EventA_isolated_raw"], bsum["EventA_isolated_raw"]),
        ("eventA_s0p5_hit1p0.json", 1051.5, 1048, 1057, fb["events"]["EventA_isolated_raw"], bsum["EventA_isolated_raw"]),
        ("eventB_s0p0.json", 1118.5, 1104, 1114, None, bsum["EventB_raw"]),
        ("eventB_s0p0_cln.json", 1118.5, 1104, 1114, None, bsum["EventB_cln"]),
        ("eventB_s0p5.json", 1118.5, 1104, 1114, None, bsum["EventB_raw"]),
        ("eventB_s1p0.json", 1118.5, 1104, 1114, None, bsum["EventB_raw"]),
        ("eventB_s0p5_hit1p0.json", 1118.5, 1110, 1114, None, bsum["EventB_raw"]),
        ("eventC_s0p0.json", 1192.5, 1180, 1180, None, bsum["EventC_raw"]),
        ("eventC_s0p0_cln.json", 1192.5, 1180, 1180, None, bsum["EventC_cln"]),
        ("eventC_s0p5.json", 1192.5, 1180, 1180, None, bsum["EventC_raw"]),
        ("eventC_s1p0.json", 1192.5, 1180, 1180, None, bsum["EventC_raw"]),
    ]
    rows = []
    print(f"{'Run':<22} {'Phi0->1':>11} {'t2%':>6} {'t10%':>6} {'tN2':>6} {'tS1':>6} {'tS2':>6} {'dP/dt':>5} {'XS-O':>5} {'XN-O':>5} {'Xlm-O':>5} {'|∫E|':>5} {'f_noS':>5}")
    for fn, tb, ts, tg, ov, bs in configs:
        p = res_dir / fn
        if not p.exists():
            continue
        r = summarize_json(p, tb, ts, tg, flux_override_recs=ov, budget_summary=bs)
        rows.append(r)
        def fmt(v): return f"{v:6.1f}" if v is not None else "  none"
        print(f"{r['name']:<22} {r['phi_min']:.2f}->{r['phi_max']:.2f} {fmt(r['t_phi2'])} {fmt(r['t_phi10'])} "
              f"{fmt(r['t_null2'])} {fmt(r['t_sep1'])} {fmt(r['t_sep2'])} "
              f"{r['dPhi_dt_kV']:5.1f} {r.get('V_XS_minus_O_mean_kV', 0):5.1f} {r.get('V_XN_minus_O_mean_kV', 0):5.1f} "
              f"{r.get('V_Xlim_minus_O_mean_kV', 0):5.1f} {r['sum_Vpar_signed_abs_mean_kV']:5.1f} {r['frac_growth_no_sep']:5.2f}")

    (out_dir / "summary_matrix.json").write_text(json.dumps(rows, indent=2))
    print(f"Wrote {out_dir / 'summary_matrix.json'}")

    # Timeline figures
    for ev, fb_key, title, early in [
        ("eventA", "EventA_isolated_raw", "PC-004825 Event A (isolated virgin northward FTE, 1 s cadence near onset)", (1054.0, 1056.0)),
        ("eventB", "EventB_raw", "PC-004825 Event B (southward FTE from active trough, 1 s cadence near onset)", None),
        ("eventC", "EventC_raw", "PC-004825 Event C (active-sheet subsolar FTE, 2 s cadence)", None),
    ]:
        p0, p05, p10 = res_dir / f"{ev}_s0p0.json", res_dir / f"{ev}_s0p5.json", res_dir / f"{ev}_s1p0.json"
        if p0.exists() and p05.exists() and p10.exists():
            r0, r05, r10 = json.loads(p0.read_text()), json.loads(p05.read_text()), json.loads(p10.read_text())
            row05 = [x for x in rows if x["name"].lower().startswith(ev.lower()) and x["sigma"] == 0.5 and x["hit_fac"] == 0.6]
            tp = row05[0]["t_phi10"] if row05 else None
            ts = row05[0]["t_sep1"] if row05 else None
            make_timeline_plot(r0, r05, r10, fb["events"][fb_key], title, out_dir / f"fig_{ev}_timeline.png", tp, ts, early)
            print(f"Wrote {out_dir / f'fig_{ev}_timeline.png'}")

    make_flux_budget_and_sep4_plot(fb, out_dir / "fig_flux_budget_and_sep4.png", audit_data=audit)
    print(f"Wrote {out_dir / 'fig_flux_budget_and_sep4.png'}")


if __name__ == "__main__":
    main()
