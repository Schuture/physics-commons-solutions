#!/usr/bin/env python3
"""Unified revision analysis for PC-002433.

Merges the archived 16-run baseline (`original_results.json`) with all newly
completed revision simulations in `revision_data/`, performs:
  1. Full stationarity and cumulative energy-budget audit (Request 2).
  2. Multi-window sensitivity (narrow, primary, wide, deep, near) for C4 and C6.
  3. Empirical run-to-run scatter estimation from independent repeat realizations
     and the stationary broadband ensemble.
  4. A single unified uncertainty and symmetric decision criterion applied to
     all 'insensitive' and 'differs' claims (Request 1).
  5. Updated `final_results.json` and `figures/fig4_stationarity_and_unified_errors.png`.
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
sys.path.insert(0, HERE)
from build_final_report_data import analyze_one, choose_fit_window
from analyze_suite import ess_fit, local_slope
from sqg_solver import SQGConfig, SQGSolver


ESS_KEYS = ("C4_up", "C6_up", "C4_th", "C6_th")


def extended_stationarity_and_windows(run_dir, base_res):
    """Add full production time-series audit and deep/near windows for all p=3..7."""
    dg = np.load(os.path.join(run_dir, "diag.npz"))
    sf = np.load(os.path.join(run_dir, "sf.npz"))
    summ = json.load(open(os.path.join(run_dir, "summary.json")))
    cfg = summ["config"]

    tsd = float(dg["t_spin_done"])
    pm = dg["t"] >= tsd - 1e-12
    tp = dg["t"][pm] - tsd
    Ep = dg["E"][pm]
    enp = dg["eps_nu"][pm]
    eap = dg["eps_alpha"][pm]
    Ip = dg["I_inj"][pm]
    hp = max(1, len(Ep) // 2)

    mean_I = float(np.mean(Ip))
    mean_I_h1 = float(np.mean(Ip[:hp]))
    mean_I_h2 = float(np.mean(Ip[hp:]))
    budg_h1 = float((np.mean(enp[:hp]) + np.mean(eap[:hp]) - mean_I_h1) / max(abs(mean_I_h1), 1e-12))
    budg_h2 = float((np.mean(enp[hp:]) + np.mean(eap[hp:]) - mean_I_h2) / max(abs(mean_I_h2), 1e-12))
    T_span = float(tp[-1] - tp[0]) if len(tp) >= 2 else float("nan")
    dE_dt_net = float((Ep[-1] - Ep[0]) / T_span) if (math.isfinite(T_span) and T_span > 0) else float("nan")

    # OLS linear slope of E(t) over production window
    if len(tp) >= 3:
        A = np.vstack([np.ones_like(tp), tp]).T
        coef, _, _, _ = np.linalg.lstsq(A, Ep, rcond=None)
        E_slope = float(coef[1])
        resid = Ep - (A @ coef)
        s2 = float(np.sum(resid ** 2) / max(len(tp) - 2, 1))
        var_slope = s2 / max(float(np.sum((tp - np.mean(tp)) ** 2)), 1e-12)
        E_slope_se = float(math.sqrt(var_slope))
    else:
        E_slope = E_slope_se = float("nan")

    # Cumulative running means
    n = len(tp)
    idx_c = np.arange(1, n + 1, dtype=np.float64)
    E_cum = np.cumsum(Ep) / idx_c
    en_cum = np.cumsum(enp) / idx_c
    ea_cum = np.cumsum(eap) / idx_c
    I_cum = np.cumsum(Ip) / idx_c
    budg_cum = (en_cum + ea_cum - I_cum) / np.maximum(np.abs(I_cum), 1e-12)
    phi_cum = en_cum / np.maximum(en_cum + ea_cum, 1e-12)

    # Exact finite-time white-noise injection martingale SD over T_span (for W and N forcing)
    sigma_M = float("nan")
    z_M = float("nan")
    if cfg["forcing"] in ("W", "N") and math.isfinite(T_span) and T_span > 0:
        sp = np.load(os.path.join(run_dir, "spec.npz"))
        Ek = np.mean(sp["E_k"], axis=0)
        scfg = SQGConfig(
            N=cfg["N"], nu=cfg["nu"], m_visc=cfg["m_visc"], alpha=cfg["alpha"],
            damp_type=cfg["damp_type"], k_damp=cfg["k_damp"], forcing=cfg["forcing"],
            I_inj=cfg["I_inj"], k_f=cfg["k_f"], dk_f=cfg["dk_f"], dtype="float32",
        )
        slv = SQGSolver(scfg)
        w_p2 = 0.5 * slv.rfft_weight_64 * (slv.force_amp_64 ** 2)
        n_modes = np.bincount(slv.k_bins.ravel(), weights=slv.rfft_weight_64.ravel(), minlength=slv.n_shells)
        Q_shell = np.bincount(slv.k_bins.ravel(), weights=w_p2.ravel(), minlength=slv.n_shells)
        ok_m = n_modes > 0
        var_rate = float(np.sum(4.0 * Ek[ok_m] * Q_shell[ok_m] / n_modes[ok_m]))
        sigma_M = float(math.sqrt(var_rate / T_span))
        if sigma_M > 0:
            # Exact finite-T identity: (eps_nu + eps_alpha - I) + (E_end - E_start)/T = M_T
            z_M = float((base_res["budget_err_rel"] * mean_I + dE_dt_net) / sigma_M)

    # Full production window stationary check:
    # closed energy budget (|budg| <= 0.12) and bounded half-window E drift (|dE/E| <= 0.25)
    E_half_rel = float((base_res["window_halving"]["E_h2"] - base_res["window_halving"]["E_h1"]) / max(base_res["E_mean"], 1e-12))
    base_res["stationarity"] = {
        "T_prod": T_span,
        "E_start": float(Ep[0]),
        "E_end": float(Ep[-1]),
        "E_h1": float(np.mean(Ep[:hp])),
        "E_h2": float(np.mean(Ep[hp:])),
        "E_half_rel_diff": E_half_rel,
        "dE_dt_net": dE_dt_net,
        "E_slope_ols": E_slope,
        "E_slope_ols_se": E_slope_se,
        "budg_total": float(base_res["budget_err_rel"]),
        "budg_h1": budg_h1,
        "budg_h2": budg_h2,
        "sigma_M_martingale": sigma_M,
        "z_martingale": z_M,
        "eps_nu_h1": float(np.mean(enp[:hp])),
        "eps_nu_h2": float(np.mean(enp[hp:])),
        "eps_alpha_h1": float(np.mean(eap[:hp])),
        "eps_alpha_h2": float(np.mean(eap[hp:])),
        "phi_h1": float(base_res["window_halving"]["phi_h1"]),
        "phi_h2": float(base_res["window_halving"]["phi_h2"]),
        "stationary_pass": bool(abs(base_res["budget_err_rel"]) <= 0.12 and abs(E_half_rel) <= 0.25),
    }

    # Extended deep/near windows for C6_up, C6_th, and sk_t scale dependence
    r_sf = sf["r"]
    p_list = sf["p_list"]
    i2 = int(np.where(p_list == 2)[0][0])
    r_deep_lo, r_deep_hi = max(3.0 * cfg["L"] / cfg["N"], 0.025), 0.10
    r_near_lo, r_near_hi = 0.12, 0.30
    for field, key in [("up", "S_up"), ("ut", "S_ut"), ("th", "S_th")]:
        am = np.mean(sf[key], axis=0)
        for p in (4, 6):
            pi = int(np.where(p_list == p)[0][0])
            base_res["scale_dep"][f"C{p}_{field}_deep"] = ess_fit(am[:, i2], am[:, pi], r_sf, r_deep_lo, r_deep_hi)[0]
            base_res["scale_dep"][f"C{p}_{field}_near"] = ess_fit(am[:, i2], am[:, pi], r_sf, r_near_lo, r_near_hi)[0]

    # Scalar skewness deep vs near (especially informative for NG512!)
    st_m = np.mean(sf["S_th"], axis=0)
    s3t_m = np.mean(sf["S3_th"], axis=0)
    m_dp = (r_sf >= r_deep_lo) & (r_sf <= r_deep_hi)
    m_nr = (r_sf >= r_near_lo) & (r_sf <= r_near_hi)
    base_res["scale_dep"]["sk_t_deep"] = float(np.mean(s3t_m[m_dp] / (st_m[m_dp, i2] ** 1.5))) if np.any(m_dp) else float("nan")
    base_res["scale_dep"]["sk_t_near"] = float(np.mean(s3t_m[m_nr] / (st_m[m_nr, i2] ** 1.5))) if np.any(m_nr) else float("nan")

    # Compact downsampled cumulative series for reproducibility/figures
    step = max(1, n // 80)
    base_res["cum_series"] = {
        "t": [round(float(x), 3) for x in tp[::step]],
        "E": [round(float(x), 4) for x in Ep[::step]],
        "E_cum": [round(float(x), 4) for x in E_cum[::step]],
        "budg_cum": [round(float(x), 4) for x in budg_cum[::step]],
        "phi_cum": [round(float(x), 4) for x in phi_cum[::step]],
    }
    return base_res


def get_window_vals(run, key):
    """Return dict of available fit-window estimates for observable `key`."""
    e = run["ess"][key]
    sd = run.get("scale_dep", {})
    out = {
        "primary": float(e["val"]),
        "narrow": float(e["narrow"]),
        "wide": float(e["wide"]),
    }
    dp = sd.get(f"{key}_deep", float("nan"))
    nr = sd.get(f"{key}_near", float("nan"))
    if isinstance(dp, (int, float)) and math.isfinite(dp):
        out["deep"] = float(dp)
    if isinstance(nr, (int, float)) and math.isfinite(nr):
        out["near"] = float(nr)
    return out


def window_error(run, key):
    """Inertial-range fit-window half-spread: max deviation over narrow, wide, and (if available) deep."""
    w = get_window_vals(run, key)
    v0 = w["primary"]
    devs = [abs(w["narrow"] - v0), abs(w["wide"] - v0)]
    if "deep" in w:
        devs.append(abs(w["deep"] - v0))
    return float(max(devs))


def _dersimonian_laird_tau(groups_vals_ses):
    """Pooled DerSimonian-Laird random-effects excess SD tau across >=1 groups."""
    Q = 0.0
    dof = 0
    C_sum = 0.0
    for vals, ses in groups_vals_ses:
        if len(vals) < 2:
            continue
        v = np.asarray(vals, dtype=np.float64)
        s = np.maximum(np.asarray(ses, dtype=np.float64), 1e-12)
        w = 1.0 / (s * s)
        sw = float(np.sum(w))
        mu_w = float(np.sum(w * v) / sw)
        Q += float(np.sum(w * (v - mu_w) ** 2))
        dof += len(v) - 1
        C_sum += sw - float(np.sum(w * w)) / sw
    if dof < 1 or C_sum <= 0.0:
        return 0.0, Q, dof
    tau2 = max(0.0, (Q - dof) / C_sum)
    return math.sqrt(tau2), Q, dof


def estimate_tau_run(runs_by_name):
    """Estimate excess run-to-run scatter tau_run(N, key) via DerSimonian-Laird.

    At N=256: pooled across identical-parameter repeat groups
              (W256_m4_b01 family, NG256_m4_b01 family, K256_m4_b01 family if present).
    At N=512: computed via DerSimonian-Laird across the stationary broadband W512
              ensemble (conservative upper bound on pure realization scatter, floored
              below by N=256 identical-parameter tau_run).
    """
    out = {"256": {}, "512": {}, "1024": {}, "groups_used": {}}

    # N=256 identical-parameter repeat groups
    g256 = []
    for prefix, names in [
        ("W256_m4_b01", [n for n in sorted(runs_by_name) if n in ("W256_m4_b01", "W256_m4_b01_f64") or n.startswith("W256_m4_b01_r")]),
        ("NG256_m4_b01", [n for n in sorted(runs_by_name) if n == "NG256_m4_b01" or n.startswith("NG256_m4_b01_r")]),
        ("K256_m4_b01", [n for n in sorted(runs_by_name) if n == "K256_m4_b01" or n.startswith("K256_m4_b01_r")]),
    ]:
        if len(names) >= 2:
            g256.append((prefix, names))
    out["groups_used"]["256"] = {p: nms for p, nms in g256}

    for k in ESS_KEYS:
        g_vs = [
            ([runs_by_name[n]["ess"][k]["val"] for n in nms], [runs_by_name[n]["ess"][k]["se"] for n in nms])
            for _, nms in g256
        ]
        tau_dl, Q, dof = _dersimonian_laird_tau(g_vs)
        num = sum(float(np.sum((np.array(v) - np.mean(v)) ** 2)) for v, _ in g_vs)
        s_pool = math.sqrt(num / dof) if dof >= 1 else 0.0
        out["256"][k] = {
            "s_rep_pooled": s_pool,
            "Q_dl": Q,
            "tau_run": tau_dl,
            "dof": dof,
        }

    # N=512: stationary broadband W512 ensemble (conservative upper bound on pure realization scatter)
    w512_candidates = []
    for n, r in sorted(runs_by_name.items()):
        if r["N"] == 512 and r["m_visc"] == 4 and r["forcing"] == "W":
            # Exclude superseded short non-stationary originals if _long exists
            if n == "W512_m4_b040" and "W512_m4_b040_long" in runs_by_name:
                continue
            if n == "W512_m4_ek008" and "W512_m4_ek008_long" in runs_by_name:
                continue
            # Unified stationarity criterion: |budg| <= 0.12 and half-window |dE/E| <= 0.25
            wh = r["window_halving"]
            e_rel = abs(wh["E_h2"] - wh["E_h1"]) / max(r["E_mean"], 1e-12)
            if abs(r["budget_err_rel"]) <= 0.12 and e_rel <= 0.25:
                w512_candidates.append(n)
    out["groups_used"]["512_stationary_W"] = w512_candidates

    # Also check identical-parameter 512 repeats if present (e.g. W512_m4_b01_r2)
    g512_rep = []
    for base in ("W512_m4_b01", "K512_m4_b01"):
        nms = [n for n in sorted(runs_by_name) if n == base or n.startswith(base + "_r")]
        if len(nms) >= 2:
            g512_rep.append((base, nms))
    out["groups_used"]["512_identical_repeats"] = {p: nms for p, nms in g512_rep}

    for k in ESS_KEYS:
        vals = [runs_by_name[n]["ess"][k]["val"] for n in w512_candidates]
        ses = [runs_by_name[n]["ess"][k]["se"] for n in w512_candidates]
        tau_w, Q_w, dof_w = _dersimonian_laird_tau([(vals, ses)])
        s_w = float(np.std(vals, ddof=1)) if len(vals) >= 2 else 0.0
        tau_512 = max(tau_w, out["256"][k]["tau_run"])
        out["512"][k] = {
            "s_W_ensemble": s_w,
            "Q_dl": Q_w,
            "tau_run_W_ensemble": tau_w,
            "tau_run": tau_512,
            "n_W": len(w512_candidates),
        }
        # For N=1024 (single short run, T/tau_I=2.2), conservatively inherit N=512 tau_run
        out["1024"][k] = {"tau_run": tau_512, "inherited_from": "512"}

    return out


def group_summary(runs, key, tau_run):
    """Combine n independent realizations of a protocol under the unified error model."""
    n = len(runs)
    vals = np.array([r["ess"][key]["val"] for r in runs], dtype=np.float64)
    stats = np.array([r["ess"][key]["se"] for r in runs], dtype=np.float64)
    wins = np.array([window_error(r, key) for r in runs], dtype=np.float64)
    mean_val = float(np.mean(vals))
    rms_stat = float(math.sqrt(np.mean(stats ** 2)))
    mean_win = float(np.mean(wins))
    # Empirical within-group SD (for transparency when n>=2)
    emp_sd = float(np.std(vals, ddof=1)) if n >= 2 else float("nan")
    # Random-effects variance component for the mean:
    # (mean(sigma_stat^2) + tau_run^2)/n + mean(sigma_win)^2
    sigma_stat_run = math.sqrt((float(np.mean(stats ** 2)) + tau_run ** 2) / n)
    sigma_tot = math.sqrt(sigma_stat_run ** 2 + mean_win ** 2)

    # Window means across realizations
    win_means = {}
    for wname in ("primary", "narrow", "wide", "deep", "near"):
        wvals = [get_window_vals(r, key).get(wname, float("nan")) for r in runs]
        wvals = [v for v in wvals if math.isfinite(v)]
        if wvals:
            win_means[wname] = float(np.mean(wvals))

    return {
        "n": n,
        "runs": [r["name"] for r in runs],
        "mean": mean_val,
        "emp_sd": emp_sd,
        "rms_stat": rms_stat,
        "tau_run": tau_run,
        "sigma_win": mean_win,
        "sigma_tot": sigma_tot,
        "windows": win_means,
    }


def compare_groups(gA, gB, labelA, labelB, key, N_res, has_512_deep_confirm=True):
    """Apply ONE symmetric decision criterion to gA vs gB on observable `key`.

    Criterion:
      Delta = mean_A - mean_B
      sigma_Delta = sqrt(sigma_tot_A^2 + sigma_tot_B^2)
      Z_tot = |Delta| / sigma_Delta
      - 'consistent' ('insensitive'): Z_tot <= 2.0
      - 'differs': Z_tot >= 3.0 AND same sign of Delta across all shared windows
                   (narrow, primary, wide, deep [if present], near) AND
                   (for inertial-range scaling claims) confirmed at N>=512 deep window.
      - 'inconclusive': otherwise.
    """
    delta = gA["mean"] - gB["mean"]
    s_del = math.sqrt(gA["sigma_tot"] ** 2 + gB["sigma_tot"] ** 2)
    z_tot = abs(delta) / s_del if s_del > 0 else float("nan")
    z_signed = delta / s_del if s_del > 0 else float("nan")

    win_diffs = {}
    for wname in ("narrow", "primary", "wide", "deep", "near"):
        if wname in gA["windows"] and wname in gB["windows"]:
            win_diffs[wname] = gA["windows"][wname] - gB["windows"][wname]

    signs = [1 if d > 0 else (-1 if d < 0 else 0) for d in win_diffs.values()]
    ir_signs = [1 if win_diffs[w] > 0 else (-1 if win_diffs[w] < 0 else 0)
                for w in ("narrow", "primary", "wide", "deep") if w in win_diffs]
    all_windows_same_sign = (len(set(signs)) == 1 and signs[0] != 0) if signs else False
    ir_windows_same_sign = (len(set(ir_signs)) == 1 and ir_signs[0] != 0) if ir_signs else False

    if z_tot <= 2.0:
        verdict = "consistent"
    elif z_tot >= 3.0 and all_windows_same_sign and has_512_deep_confirm:
        verdict = "differs"
    else:
        verdict = "inconclusive"

    return {
        "pair": f"{labelA} vs {labelB}",
        "N": N_res,
        "key": key,
        "val_A": gA["mean"], "sigma_tot_A": gA["sigma_tot"], "n_A": gA["n"],
        "val_B": gB["mean"], "sigma_tot_B": gB["sigma_tot"], "n_B": gB["n"],
        "delta": delta,
        "sigma_delta": s_del,
        "z_signed": z_signed,
        "z_tot": z_tot,
        "win_diffs": win_diffs,
        "ir_windows_same_sign": ir_windows_same_sign,
        "all_windows_same_sign": all_windows_same_sign,
        "verdict": verdict,
    }


def make_fig4(runs_by_name, tau_info, comparisons, fig_path):
    """Create Fig 4: (a-b) Stationarity & cumulative energy-budget closure for long
    low-leakage 512^2 runs; (c) Unified total-error comparison across protocols &
    leakage at N=512; (d) Scale-dependent C4_th(l) including NG512 if available."""
    plt.rcParams.update({"font.size": 8.5, "axes.grid": True, "grid.alpha": 0.25})
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.4))

    # Panel (a): E(t) & cumulative mean E(t) for W512_m4_b040_long and W512_m4_ek008_long
    ax = axes[0, 0]
    long_names = [n for n in ("W512_m4_b040_long", "W512_m4_ek008_long") if n in runs_by_name and "cum_series" in runs_by_name[n]]
    colors = {"W512_m4_b040_long": "#1f77b4", "W512_m4_ek008_long": "#d62728"}
    for nm in long_names:
        cs = runs_by_name[nm]["cum_series"]
        st = runs_by_name[nm]["stationarity"]
        c = colors[nm]
        ax.plot(cs["t"], cs["E"], color=c, alpha=0.35, lw=1.0)
        ax.plot(cs["t"], cs["E_cum"], color=c, lw=2.0,
                label=f"{nm} (h1={st['E_h1']:.2f}, h2={st['E_h2']:.2f})")
    ax.set_xlabel(r"Production time $t - t_{\mathrm{spin}}$")
    ax.set_ylabel(r"SPE $E(t)$ (faint) & cumulative mean (bold)")
    ax.set_title("Stationarity of Low-Leakage $512^2$ Runs: $E(t)$")
    if long_names:
        ax.legend(fontsize=7.5)

    # Panel (b): Cumulative energy budget residual (eps_nu + eps_alpha - I)/I and leakage phi_nu
    ax = axes[0, 1]
    for nm in long_names:
        cs = runs_by_name[nm]["cum_series"]
        st = runs_by_name[nm]["stationarity"]
        c = colors[nm]
        ax.plot(cs["t"], cs["budg_cum"], color=c, lw=2.0,
                label=f"{nm}: budg={st['budg_total']:+.3f}, $\\phi_\\nu$={runs_by_name[nm]['phi_nu']:.3f}")
    ax.axhline(0.0, color="k", lw=1.0, ls="-")
    ax.axhspan(-0.12, 0.12, color="green", alpha=0.08, label=r"$|\mathrm{budg}| \leq 0.12$ band")
    # Mark original short runs' residuals for direct comparison
    if "W512_m4_b040" in runs_by_name:
        ax.scatter([10.0], [runs_by_name["W512_m4_b040"]["budget_err_rel"]], color="#1f77b4", marker="x", s=55,
                   label="orig b040 (+0.230, T=10)")
    if "W512_m4_ek008" in runs_by_name:
        ax.scatter([22.0], [runs_by_name["W512_m4_ek008"]["budget_err_rel"]], color="#d62728", marker="x", s=55,
                   label="orig ek008 (+0.263, T=22)")
    ax.set_xlabel(r"Production time $t - t_{\mathrm{spin}}$")
    ax.set_ylabel(r"Cumulative $(\overline{\varepsilon_\nu}+\overline{\varepsilon_\alpha}-I)/I$")
    ax.set_title("Cumulative Energy-Budget Closure")
    ax.set_ylim(-0.35, 0.40)
    ax.legend(fontsize=7.0, loc="lower right")

    # Panel (c): Unified total error bars (sigma_stat vs sigma_tot) for C4_up & C4_th at N=512
    ax = axes[1, 0]
    order_512 = [
        n for n in (
            "W512_m4_ek008_long", "W512_m4_b040_long", "W512_m4_hy050",
            "W512_m4_b01", "W512_m4_b003", "N512_m4_b01", "K512_m4_b01",
            "NG512_m4_b01", "W1024_m4_b01",
        )
        if n in runs_by_name
    ]
    xs = np.arange(len(order_512))
    tau_u = tau_info["512"]["C4_up"]["tau_run"]
    tau_t = tau_info["512"]["C4_th"]["tau_run"]
    for idx_k, (key, tau_v, off, col, mk, lbl) in enumerate([
        ("C4_up", tau_u, -0.14, "#1f77b4", "o", r"$C_4^{u_\parallel}$"),
        ("C4_th", tau_t, +0.14, "#ff7f0e", "s", r"$C_4^\theta$"),
    ]):
        ys = [runs_by_name[n]["ess"][key]["val"] for n in order_512]
        se_st = [runs_by_name[n]["ess"][key]["se"] for n in order_512]
        se_tot = [math.sqrt(runs_by_name[n]["ess"][key]["se"] ** 2 + window_error(runs_by_name[n], key) ** 2 + tau_v ** 2)
                  for n in order_512]
        # Total error bar (faint wide cap) and bootstrap-only error bar (bold inner)
        ax.errorbar(xs + off, ys, yerr=se_tot, fmt="none", ecolor=col, alpha=0.45, elinewidth=2.5, capsize=4)
        ax.errorbar(xs + off, ys, yerr=se_st, fmt=mk, color=col, ms=4.5, elinewidth=1.2, capsize=2, label=f"{lbl} (inner: boot, outer: tot)")
    ax.set_xticks(xs)
    ax.set_xticklabels([n.replace("_m4_", "\n").replace("_long", "*") for n in order_512], fontsize=7.0)
    ax.axhline(1.80, color="r", ls=":", lw=1.0, label="Valade LN(0.16)=1.80")
    ax.set_ylabel(r"Fourth-order ESS exponent $C_4$")
    ax.set_title(r"Unified Error Bars ($\sigma_{\mathrm{tot}}$ vs $\sigma_{\mathrm{stat}}$) at $512^2$–$1024^2$")
    ax.set_ylim(1.45, 2.00)
    ax.legend(fontsize=6.8, loc="upper right")

    # Panel (d): Window-dependence summary (deep / primary / near) for C4_up and C4_th across protocols
    ax = axes[1, 1]
    rev_dir = os.path.join(HERE, "revision_data")
    plotted_curve = False
    for nm, col, ls in [
        ("W512_m4_b040_long", "#1f77b4", "-"),
        ("W512_m4_ek008_long", "#d62728", "-"),
        ("NG512_m4_b01", "#9467bd", "-"),
        ("W512_m4_b01_r2", "#2ca02c", "--"),
    ]:
        sf_path = os.path.join(rev_dir, nm, "sf.npz")
        if os.path.exists(sf_path):
            sf = np.load(sf_path)
            rf = sf["r"]; pl = sf["p_list"]
            i2 = int(np.where(pl == 2)[0][0]); i4 = int(np.where(pl == 4)[0][0])
            st = np.mean(sf["S_th"], axis=0)
            _, s2 = local_slope(rf, st[:, i2]); _, s4 = local_slope(rf, st[:, i4])
            ok = (rf >= 0.02) & (rf <= 0.45) & np.isfinite(s2) & np.isfinite(s4) & (s2 > 0.05)
            ax.semilogx(rf[ok], s4[ok] / s2[ok], color=col, ls=ls, lw=1.8, label=f"{nm} (local $C_4^\\theta$)")
            plotted_curve = True
    # Overlay deep/primary/near markers for archived W512_m4_b01 and K512_m4_b01
    for nm, col, mk in [("W512_m4_b01", "k", "o"), ("K512_m4_b01", "#ff7f0e", "^")]:
        if nm in runs_by_name:
            w = get_window_vals(runs_by_name[nm], "C4_th")
            pts_r = [0.055, 0.095, 0.19]
            pts_y = [w.get("deep", float("nan")), w["primary"], w.get("near", float("nan"))]
            ax.plot(pts_r, pts_y, color=col, marker=mk, ls=":", ms=5, label=f"{nm} (deep/prim/near)")
            plotted_curve = True
    ax.axhline(2.0, color="k", ls="--", lw=0.8, label="K41 / smooth (2.0)")
    ax.axhline(1.80, color="r", ls=":", lw=1.0, label="Valade LN (1.80)")
    ax.axvspan(0.025, 0.10, color="blue", alpha=0.06, label="deep window")
    ax.axvspan(0.12, 0.30, color="orange", alpha=0.06, label="near window")
    ax.set_ylim(1.40, 2.20)
    ax.set_xlim(0.02, 0.45)
    ax.set_xlabel(r"Separation $\ell$")
    ax.set_ylabel(r"Scalar ESS $C_4^\theta(\ell)$")
    ax.set_title(r"Scale-Dependent $C_4^\theta(\ell)$: New $512^2$ Runs vs Baselines")
    if plotted_curve:
        ax.legend(fontsize=6.3, ncol=2, loc="lower right")

    fig.tight_layout()
    fig.savefig(fig_path, dpi=160)
    plt.close(fig)


def main():
    orig_path = os.path.join(HERE, "original_results.json")
    orig = json.load(open(orig_path))
    orig_runs = orig["runs"]

    rev_dir = os.path.join(HERE, "revision_data")
    rev_runs = []
    if os.path.isdir(rev_dir):
        for sd in sorted(glob.glob(os.path.join(rev_dir, "*"))):
            if os.path.exists(os.path.join(sd, "summary.json")) and os.path.exists(os.path.join(sd, "sf.npz")):
                res = analyze_one(sd)
                res = extended_stationarity_and_windows(sd, res)
                rev_runs.append(res)

    # Index all runs (keep both original archived runs and new revision runs)
    runs_by_name = {r["name"]: r for r in orig_runs}
    for r in rev_runs:
        runs_by_name[r["name"]] = r

    all_runs = sorted(
        runs_by_name.values(),
        key=lambda r: (r["N"], -r["m_visc"], r["forcing"], r["damp_type"], r["alpha"], r["name"]),
    )

    tau_info = estimate_tau_run(runs_by_name)

    # Build unified comparisons: N=512 FIRST so N=256 can check whether N=512 confirms!
    comparisons_512 = []
    w512_stat_names = tau_info["groups_used"]["512_stationary_W"]
    w512_b01_names = [n for n in sorted(runs_by_name) if n == "W512_m4_b01" or n.startswith("W512_m4_b01_r")]
    k512_names = [n for n in sorted(runs_by_name) if n == "K512_m4_b01" or n.startswith("K512_m4_b01_r")]
    confirmed_512 = {}

    for key in ESS_KEYS:
        tau512 = tau_info["512"][key]["tau_run"]
        g_w512_b01 = group_summary([runs_by_name[n] for n in w512_b01_names], key, tau512)
        g_w512_ens = group_summary([runs_by_name[n] for n in w512_stat_names], key, tau512)
        for nm in w512_stat_names:
            if nm in w512_b01_names:
                continue
            gA = group_summary([runs_by_name[nm]], key, tau512)
            comparisons_512.append(compare_groups(gA, g_w512_b01, nm, "W512_b01", key, 512, has_512_deep_confirm=True))
        for lbl, nms in [
            ("W512_m4_ek008_long", ["W512_m4_ek008_long"]),
            ("N512_m4_b01", ["N512_m4_b01"]),
            ("K512_ens", k512_names),
            ("NG512_m4_b01", ["NG512_m4_b01"]),
            ("W1024_m4_b01", ["W1024_m4_b01"]),
        ]:
            nms_ok = [n for n in nms if n in runs_by_name]
            if not nms_ok:
                continue
            gA = group_summary([runs_by_name[n] for n in nms_ok], key, tau512)
            c_b01 = compare_groups(gA, g_w512_b01, lbl, "W512_b01", key, 512, has_512_deep_confirm=True)
            c_ens = compare_groups(gA, g_w512_ens, lbl, "W512_stat_ens", key, 512, has_512_deep_confirm=True)
            comparisons_512.append(c_b01)
            comparisons_512.append(c_ens)
            confirmed_512[(lbl, key)] = (c_b01["verdict"] == "differs" and c_ens["verdict"] == "differs")

    comparisons_256 = []
    w256_names = [n for n in sorted(runs_by_name) if n in ("W256_m4_b01", "W256_m4_b01_f64") or n.startswith("W256_m4_b01_r")]
    ng256_names = [n for n in sorted(runs_by_name) if n == "NG256_m4_b01" or n.startswith("NG256_m4_b01_r")]
    k256_names = [n for n in sorted(runs_by_name) if n == "K256_m4_b01" or n.startswith("K256_m4_b01_r")]

    for key in ESS_KEYS:
        tau256 = tau_info["256"][key]["tau_run"]
        g_w256 = group_summary([runs_by_name[n] for n in w256_names], key, tau256)
        for lbl, nms, confirm512 in [
            ("N256_m4_b01", ["N256_m4_b01"], True),
            ("W256_m4_ek008", ["W256_m4_ek008"], True),
            ("W256_m4_hy050", ["W256_m4_hy050"], True),
            ("K256_ens", k256_names, confirmed_512.get(("K512_ens", key), False)),
            ("NG256_ens", ng256_names, confirmed_512.get(("NG512_m4_b01", key), False)),
            ("C256_m4_b01", ["C256_m4_b01"], True),  # non-stationary runaway
        ]:
            nms_ok = [n for n in nms if n in runs_by_name]
            if not nms_ok:
                continue
            gA = group_summary([runs_by_name[n] for n in nms_ok], key, tau256)
            comparisons_256.append(compare_groups(gA, g_w256, lbl, "W256_b01_ens", key, 256, has_512_deep_confirm=confirm512))

    comparisons = comparisons_256 + comparisons_512

    # Leakage-range summary (only stationary closed-budget W512 runs!)
    leakage_runs = [runs_by_name[n] for n in w512_stat_names]
    leakage_summary = {
        "stationary_W512_runs": w512_stat_names,
        "phi_nu_min": min(r["phi_nu"] for r in leakage_runs) if leakage_runs else float("nan"),
        "phi_nu_max": max(r["phi_nu"] for r in leakage_runs) if leakage_runs else float("nan"),
        "spans": {},
    }
    for k in ESS_KEYS:
        vals = [r["ess"][k]["val"] for r in leakage_runs]
        if vals:
            leakage_summary["spans"][k] = {
                "min": float(min(vals)),
                "max": float(max(vals)),
                "span": float(max(vals) - min(vals)),
                "mean": float(np.mean(vals)),
                "sd": float(np.std(vals, ddof=1)) if len(vals) >= 2 else 0.0,
            }

    # Stationarity table for all W512 runs (archived + long)
    stat_audit = {}
    for n in ("W512_m4_b003", "W512_m4_b01", "W512_m4_hy050", "W512_m4_b040", "W512_m4_b040_long", "W512_m4_ek008", "W512_m4_ek008_long"):
        if n in runs_by_name:
            r = runs_by_name[n]
            wh = r["window_halving"]
            st = r.get("stationarity", {})
            stat_audit[n] = {
                "phi_nu": r["phi_nu"],
                "budget_err_rel": r["budget_err_rel"],
                "T_prod_over_tau_I": r["T_prod_over_tau_I"],
                "n_snaps": r["n_snaps"],
                "E_mean": r["E_mean"],
                "E_h1": wh["E_h1"],
                "E_h2": wh["E_h2"],
                "E_half_rel_diff": (wh["E_h2"] - wh["E_h1"]) / max(r["E_mean"], 1e-12),
                "phi_h1": wh["phi_h1"],
                "phi_h2": wh["phi_h2"],
                "budg_h1": st.get("budg_h1", float("nan")),
                "budg_h2": st.get("budg_h2", float("nan")),
                "dE_dt_net": st.get("dE_dt_net", float("nan")),
                "included_in_stationary_sweep": n in w512_stat_names,
            }

    payload = {
        "n_runs_total": len(all_runs),
        "n_runs_original": len(orig_runs),
        "n_runs_revision": len(rev_runs),
        "runs": all_runs,
        "stationarity_audit_W512": stat_audit,
        "leakage_summary_stationary_W512": leakage_summary,
        "repeat_scatter": tau_info,
        "unified_comparisons": comparisons,
        "pairwise_vs_W512_m4_b01": orig.get("pairwise_vs_W512_m4_b01", []),
        "pairwise_vs_W256_m4_b01": orig.get("pairwise_vs_W256_m4_b01", []),
    }
    out_json = os.path.join(HERE, "final_results.json")
    with open(out_json, "w") as f:
        json.dump(payload, f, indent=2)

    if rev_runs:
        make_fig4(runs_by_name, tau_info, comparisons, os.path.join(HERE, "figures", "fig4_stationarity_and_unified_errors.png"))

    # Print crisp console report
    print(f"=== REVISION ANALYSIS COMPLETE ({len(orig_runs)} original + {len(rev_runs)} new = {len(all_runs)} total) ===")
    print("\n--- Stationarity Audit (W512) ---")
    for n, s in stat_audit.items():
        print(
            f"{n:18s} phi={s['phi_nu']:.3f} budg={s['budget_err_rel']:+.3f} T/tI={s['T_prod_over_tau_I']:5.1f} "
            f"E={s['E_mean']:.2f} ({s['E_h1']:.2f}->{s['E_h2']:.2f}, {s['E_half_rel_diff']:+.1%}) "
            f"stat_incl={s['included_in_stationary_sweep']}"
        )
    print("\n--- Stationary W512 Leakage Range & Spans ---")
    print(f"Runs: {leakage_summary['stationary_W512_runs']}")
    print(f"phi_nu range: [{leakage_summary['phi_nu_min']:.3f}, {leakage_summary['phi_nu_max']:.3f}]")
    for k, sp in leakage_summary["spans"].items():
        print(f"  {k:6s}: [{sp['min']:.3f}, {sp['max']:.3f}] (span={sp['span']:.3f}, mean={sp['mean']:.3f}, sd={sp['sd']:.3f})")

    print("\n--- Excess Run-to-Run Scatter tau_run ---")
    for res_str in ("256", "512"):
        print(f"  N={res_str}: " + ", ".join(f"{k}={tau_info[res_str][k]['tau_run']:.4f}" for k in ESS_KEYS))

    print("\n--- Unified Criterion Comparisons (C4_up, C4_th, C6_up, C6_th) ---")
    for c in comparisons:
        if c["key"] in ("C4_up", "C4_th", "C6_up", "C6_th"):
            wd_str = " ".join(f"{w}:{v:+.3f}" for w, v in c["win_diffs"].items())
            print(
                f"N={c['N']:3d} {c['key']:5s} {c['pair']:32s} "
                f"d={c['delta']:+.3f}±{c['sigma_delta']:.3f} Z={c['z_tot']:4.2f} "
                f"same_sgn={str(c['all_windows_same_sign']):5s} -> {c['verdict']:12s} | {wd_str}"
            )


if __name__ == "__main__":
    main()
