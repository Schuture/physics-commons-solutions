#!/usr/bin/env python3
"""
analyze_campaign.py
Post-processes all RMHD, FLR-MHD, and 3D Incompressible Hall-MHD DNS outputs in .tmp/PC-001748/,
computes exact autocorrelation-adjusted standard errors (N_eff via initial-positive-sequence tau_int),
summarizes the exact closed k_parallel field-line energy budget
  d/dt E_FL(k_par) = T_FL^quad + T_FL^lin + T_FL^geom + F_FL - D_FL,
runs Table 6c convergence audits across (N0, M, dT) on saved 64^3 checkpoints,
and writes all compact CSV and JSON summaries alongside this script.
"""

import os
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd

TMP = ".tmp/PC-001748"
SUB = os.path.dirname(os.path.abspath(__file__))


def load_ts(prefix):
    p = os.path.join(TMP, f"{prefix}_ts.csv")
    return pd.read_csv(p) if os.path.exists(p) else None


def load_par(prefix):
    for suf in ("_par_full.csv", "_par.csv"):
        p = os.path.join(TMP, f"{prefix}{suf}")
        if os.path.exists(p):
            return pd.read_csv(p)
    return None


def load_perp(prefix):
    p = os.path.join(TMP, f"{prefix}_perp.csv")
    return pd.read_csv(p) if os.path.exists(p) else None


def autocorr_se(arr):
    x = np.asarray(arr, dtype=np.float64)
    n = len(x)
    if n <= 1:
        return float(x[0]) if n == 1 else np.nan, 0.0, 0.0, float(n)
    xm = x - np.mean(x)
    var = float(np.dot(xm, xm) / (n - 1))
    sd = np.sqrt(max(var, 0.0))
    se_naive = sd / np.sqrt(n)
    c0 = float(np.dot(xm, xm) / n)
    if c0 <= 1e-30 or n < 4:
        return float(np.mean(x)), float(se_naive), float(se_naive), float(n)
    tau_int = 1.0
    max_lag = n // 2
    for lag in range(1, max_lag + 1):
        rho = float(np.dot(xm[:-lag], xm[lag:]) / (n * c0))
        if rho <= 0.0:
            break
        tau_int += 2.0 * rho
    n_eff = max(1.0, min(float(n), float(n) / tau_int))
    se_eff = sd / np.sqrt(n_eff)
    return float(np.mean(x)), float(se_eff), float(se_naive), float(n_eff)


def summarize_flr_run(prefix, eps_in=1.0):
    ts = load_ts(prefix)
    par = load_par(prefix)
    perp = load_perp(prefix)
    if ts is None or par is None or perp is None:
        return None
    half = ts.iloc[len(ts) // 2:]
    dt_span = half["t"].iloc[-1] - half["t"].iloc[0]
    dEdt = (half["E"].iloc[-1] - half["E"].iloc[0]) / dt_span if dt_span > 0 else 0.0
    Dp_mean = half["Dp"].mean()
    Dz_mean = half["Dz"].mean()
    E_mean = half["E"].mean()
    E_end = half["E"].iloc[-1]
    sig_c = half["sigma_c"].mean()
    max_sumTE = float(np.max(np.abs(ts["sum_TE"])))
    max_sumTH = float(np.max(np.abs(ts["sum_TH"])))

    pip_rmhd = perp.loc[perp["k_perp"] == 4, "Pi_perp"].values[0] if (perp["k_perp"] == 4).any() else np.nan
    pip_kaw = perp.loc[perp["k_perp"] == 12, "Pi_perp"].values[0] if (perp["k_perp"] == 12).any() else np.nan

    def get_par(col, kz):
        if col not in par.columns:
            return np.nan
        r = par.loc[par["k_z"] == kz, col]
        return float(r.values[0]) if len(r) else np.nan

    diss_above_2 = float(par.loc[par["k_z"] > 2, "Dz_shell"].sum() + par.loc[par["k_z"] > 2, "Dp_in_kz"].sum())
    diss_z_above_2 = float(par.loc[par["k_z"] > 2, "Dz_shell"].sum())
    diss_p_above_2 = float(par.loc[par["k_z"] > 2, "Dp_in_kz"].sum())

    _, se_piz2_eff, se_piz2_naive, neff_piz2 = autocorr_se(half["Pi_z_2"].values)
    _, se_piz4_eff, _, _ = autocorr_se(half["Pi_z_4"].values)
    _, se_pizlow2_eff, _, neff_pizlow2 = autocorr_se(half["Pi_z_low_2"].values)
    _, se_pizlow4_eff, _, neff_pizlow4 = autocorr_se(half["Pi_z_low_4"].values)

    Ez_tot = float(par["Ez"].sum())
    Ez_hi = float(par.loc[par["k_z"] > 2, "Ez"].sum())
    Ez_low_hi = float(par.loc[par["k_z"] > 2, "Ez_low"].sum())
    has_budget = "res_fl" in par.columns and par["E_fl"].sum() > 0

    Efl_tot = float(par["E_fl"].sum()) if has_budget else np.nan
    Efl_hi = float(par.loc[par["k_z"] > 2, "E_fl"].sum()) if has_budget else np.nan

    row = {
        "run": prefix,
        "n_snap_half": int(len(half)),
        "t_end": float(ts["t"].iloc[-1]),
        "E_mean": float(E_mean),
        "E_end": float(E_end),
        "dEdt_over_eps": float(dEdt / eps_in),
        "sigma_c": float(sig_c),
        "Dp_over_eps": float(Dp_mean / eps_in),
        "Dz_over_eps": float(Dz_mean / eps_in),
        "Dz_over_Dp": float(Dz_mean / (Dp_mean + 1e-30)),
        "budget_closure": float((Dp_mean + Dz_mean + dEdt) / eps_in),
        "max_sumTE": max_sumTE,
        "max_sumTH": max_sumTH,
        "Pi_perp_k4_over_eps": float(pip_rmhd / eps_in),
        "Pi_perp_k12_over_eps": float(pip_kaw / eps_in),
        "Pi_z2_over_eps": get_par("Pi_z", 2) / eps_in,
        "Pi_z2_se_over_eps": se_piz2_eff / eps_in,
        "Pi_z2_se_naive_over_eps": se_piz2_naive / eps_in,
        "Pi_z2_neff": neff_piz2,
        "Pi_z4_over_eps": get_par("Pi_z", 4) / eps_in,
        "Pi_z4_se_over_eps": se_piz4_eff / eps_in,
        "Pi_z6_over_eps": get_par("Pi_z", 6) / eps_in,
        "Pi_z8_over_eps": get_par("Pi_z", 8) / eps_in,
        "Pi_z_low2_over_eps": get_par("Pi_z_low", 2) / eps_in,
        "Pi_z_low2_se_over_eps": se_pizlow2_eff / eps_in,
        "Pi_z_low2_neff": neff_pizlow2,
        "Pi_z_low4_over_eps": get_par("Pi_z_low", 4) / eps_in,
        "Pi_z_low4_se_over_eps": se_pizlow4_eff / eps_in,
        "Pi_z_low4_neff": neff_pizlow4,
        "Pi_z_low6_over_eps": get_par("Pi_z_low", 6) / eps_in,
        "Pi_z_low8_over_eps": get_par("Pi_z_low", 8) / eps_in,
        "Pi_z_high2_over_eps": get_par("Pi_z_high", 2) / eps_in,
        "Pi_z_swAll2_over_eps": get_par("Pi_z_swAll", 2) / eps_in,
        "Pi_fl2_over_eps": get_par("Pi_fl", 2) / eps_in if has_budget else np.nan,
        "Pi_fl4_over_eps": get_par("Pi_fl", 4) / eps_in if has_budget else np.nan,
        "Pi_fl6_over_eps": get_par("Pi_fl", 6) / eps_in if has_budget else np.nan,
        "Pi_fl8_over_eps": get_par("Pi_fl", 8) / eps_in if has_budget else np.nan,
        "Pi_fl2_quad_over_eps": get_par("Pi_fl_quad", 2) / eps_in if has_budget else np.nan,
        "Pi_fl2_lin_over_eps": get_par("Pi_fl_lin", 2) / eps_in if has_budget else np.nan,
        "Pi_fl2_geom_over_eps": get_par("Pi_fl_geom", 2) / eps_in if has_budget else np.nan,
        "Pi_fl2_bud_over_eps": get_par("Pi_fl_bud", 2) / eps_in if has_budget else np.nan,
        "sum_Tfl_over_eps": float(par["T_fl"].sum() / eps_in) if has_budget else np.nan,
        "max_abs_res_fl_over_eps": float(par["res_fl"].abs().max() / eps_in) if has_budget else np.nan,
        "max_abs_res_quad_only_over_eps": float((par["dE_fl_dt"] - (par["T_fl_quad"] + par["F_fl"] - par["D_fl"])).abs().max() / eps_in) if has_budget else np.nan,
        "diss_tot_above2_over_eps": diss_above_2 / eps_in,
        "diss_z_above2_over_eps": diss_z_above_2 / eps_in,
        "diss_p_above2_over_eps": diss_p_above_2 / eps_in,
        "Ez_hi_frac": Ez_hi / (Ez_tot + 1e-30),
        "Efl_hi_frac": Efl_hi / (Efl_tot + 1e-30) if has_budget else np.nan,
        "Ez_low_hi_frac": Ez_low_hi / (Ez_tot + 1e-30),
    }
    return row


def summarize_hall_run(prefix, eps_in=0.25, di=0.15, is_conv=False, run_alias=None, t_offset=0.0):
    ts = load_ts(prefix)
    par = load_par(prefix)
    perp = load_perp(prefix)
    if ts is None or par is None or perp is None:
        return None
    half = ts.iloc[len(ts) // 2:]
    dt_span = half["t"].iloc[-1] - half["t"].iloc[0]
    dEdt = (half["E"].iloc[-1] - half["E"].iloc[0]) / dt_span if dt_span > 0 else 0.0
    Dtot_mean = float(half["Dtot"].mean())
    kz_di = int(round(1.0 / di)) if di > 0 else 7

    def gp(col, kz):
        if col not in par.columns:
            return np.nan
        r = par.loc[par["k_z"] == kz, col]
        return float(r.values[0]) if len(r) else np.nan

    _, se_piz_di, se_piz_di_naive, neff_di = autocorr_se(half["Pi_z_di"].values)
    _, se_piz_icw, _, _ = autocorr_se(half["Pi_z_ICW_di"].values)
    _, se_piz_qpar, _, _ = autocorr_se(half["Pi_z_qpar_di"].values)

    Ez_tot = float(par["Ez"].sum())
    E_icw_di = float(par.loc[par["k_z"] >= kz_di, "E_ICW"].sum())
    E_icw_qp_di = float(par.loc[par["k_z"] >= kz_di, "E_ICW_qpar"].sum())
    E_w_di = float(par.loc[par["k_z"] >= kz_di, "E_W"].sum())
    has_budget = "res_fl" in par.columns and par["E_fl"].sum() > 0

    sum_Efl = float(par["E_fl"].sum()) if has_budget else np.nan
    sum_Tfl = float(par["T_fl"].sum()) if has_budget else np.nan
    pi_fl_di_top = gp("Pi_fl", kz_di) if has_budget else np.nan
    pi_fl_di_bot = float(-par.loc[par["k_z"] <= kz_di, "T_fl"].sum()) if has_budget else np.nan
    pi_z_di = gp("Pi_z", kz_di)

    return {
        "run": run_alias or prefix,
        "di": float(di),
        "is_conv_run": bool(is_conv),
        "n_snap_half": int(len(half)),
        "t_win_start": float(half["t"].iloc[0] + t_offset),
        "t_end": float(ts["t"].iloc[-1] + t_offset),
        "E_mean": float(half["E"].mean()),
        "E_end": float(half["E"].iloc[-1]),
        "dEdt_over_eps": float(dEdt / eps_in),
        "Dtot_over_eps": float(Dtot_mean / eps_in),
        "Dtot_end_over_eps": float(half["Dtot"].iloc[-1] / eps_in),
        "sigma_c": float(half["sigma_c"].mean()),
        "H_gen_over_E": float((half["H_gen"] / half["E"]).mean()),
        "max_sumTE": float(np.max(np.abs(ts["sum_TE"]))),
        "kz_di": kz_di,
        "Pi_z2_over_eps": gp("Pi_z", 2) / eps_in,
        "Pi_z_di_over_eps": pi_z_di / eps_in,
        "Pi_z_di_over_Dtot": pi_z_di / (Dtot_mean + 1e-30),
        "Pi_z_di_se_over_eps": se_piz_di / eps_in,
        "Pi_z_di_se_naive_over_eps": se_piz_di_naive / eps_in,
        "Pi_z_di_neff": neff_di,
        "Pi_z_ICW_di_over_eps": gp("Pi_z_ICW", kz_di) / eps_in,
        "Pi_z_ICW_di_se_over_eps": se_piz_icw / eps_in,
        "Pi_z_W_di_over_eps": gp("Pi_z_W", kz_di) / eps_in,
        "Pi_z_qpar_di_over_eps": gp("Pi_z_qpar", kz_di) / eps_in,
        "Pi_z_qpar_di_se_over_eps": se_piz_qpar / eps_in,
        "Pi_z_ICW_qpar_di_over_eps": gp("Pi_z_ICW_qpar", kz_di) / eps_in,
        "Pi_fl2_over_eps": gp("Pi_fl", 2) / eps_in if has_budget else np.nan,
        "Pi_fl_di_over_eps": pi_fl_di_top / eps_in if has_budget else np.nan,
        "Pi_fl_di_bot_over_eps": pi_fl_di_bot / eps_in if has_budget else np.nan,
        "Pi_fl_di_over_Dtot": pi_fl_di_top / (Dtot_mean + 1e-30) if has_budget else np.nan,
        "Pi_fl_quad_di_over_eps": gp("Pi_fl_quad", kz_di) / eps_in if has_budget else np.nan,
        "Pi_fl_lin_di_over_eps": gp("Pi_fl_lin", kz_di) / eps_in if has_budget else np.nan,
        "Pi_fl_geom_di_over_eps": gp("Pi_fl_geom", kz_di) / eps_in if has_budget else np.nan,
        "Pi_fl_bud_di_over_eps": gp("Pi_fl_bud", kz_di) / eps_in if has_budget else np.nan,
        "D_fl_gt_di_over_eps": gp("D_fl_gt", kz_di) / eps_in if has_budget else np.nan,
        "sum_Tfl_over_eps": sum_Tfl / eps_in if has_budget else np.nan,
        "sum_Tfl_quad_over_eps": float(par["T_fl_quad"].sum() / eps_in) if has_budget else np.nan,
        "sum_Tfl_lin_over_eps": float(par["T_fl_lin"].sum() / eps_in) if has_budget else np.nan,
        "sum_Tfl_geom_over_eps": float(par["T_fl_geom"].sum() / eps_in) if has_budget else np.nan,
        "sum_Ffl_over_eps": float(par["F_fl"].sum() / eps_in) if has_budget else np.nan,
        "sum_Dfl_over_eps": float(par["D_fl"].sum() / eps_in) if has_budget else np.nan,
        "sum_dEfldt_over_eps": float(par["dE_fl_dt"].sum() / eps_in) if has_budget else np.nan,
        "max_abs_res_fl_over_eps": float(par["res_fl"].abs().max() / eps_in) if has_budget else np.nan,
        "sum_res_fl_over_eps": float(par["res_fl"].sum() / eps_in) if has_budget else np.nan,
        "max_abs_res_quad_only_over_eps": float((par["dE_fl_dt"] - (par["T_fl_quad"] + par["F_fl"] - par["D_fl"])).abs().max() / eps_in) if has_budget else np.nan,
        "Efl_over_E": sum_Efl / (Ez_tot + 1e-30) if has_budget else np.nan,
        "E_ICW_ge_di_frac": E_icw_di / (Ez_tot + 1e-30),
        "E_W_ge_di_frac": E_w_di / (Ez_tot + 1e-30),
        "E_ICW_qpar_ge_di_frac": E_icw_qp_di / (Ez_tot + 1e-30),
    }


def run_fieldline_convergence():
    """
    Reproducibly generate Table 6c (conv_fieldline_flr.csv & conv_fieldline_hall.csv)
    auditing the exact closed k_parallel field-line energy budget across line count (N0^3),
    trace length (M), and macro-step stride (dT), and directly comparing full budget residuals
    against incomplete quadratic-only residuals.
    """
    flr_bin = os.path.join(TMP, "flrmhd_solver")
    hall_bin = os.path.join(TMP, "hallmhd_solver")
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    flr_rows = []
    if os.path.exists(flr_bin):
        flr_cfgs = []
        if os.path.exists(os.path.join(TMP, "flr_sat_s90_64.bin")):
            # Burst T = 0.12 (40 steps at dt=0.003)
            flr_cfgs.extend([
                ("flr_sat_s90_64.bin", 0.125, 5e-7, 0.9, 1, 0.003, 40, 40, 12, 4), # dT=0.12, N0=12
                ("flr_sat_s90_64.bin", 0.125, 5e-7, 0.9, 1, 0.003, 40, 20, 12, 4), # dT=0.06, N0=12
                ("flr_sat_s90_64.bin", 0.125, 5e-7, 0.9, 1, 0.003, 40, 20, 16, 4), # dT=0.06, N0=16
                ("flr_sat_s90_64.bin", 0.125, 5e-7, 0.9, 1, 0.003, 40, 20, 12, 8), # dT=0.06, M=8
            ])
        if os.path.exists(os.path.join(TMP, "flr_inst_64.bin")):
            # Burst T = 0.16 (40 steps at dt=0.004)
            flr_cfgs.extend([
                ("flr_inst_64.bin", 0.125, 5e-7, 0.9, 2, 0.004, 40, 20, 12, 4), # dT=0.08
                ("flr_inst_64.bin", 0.125, 5e-7, 0.9, 2, 0.004, 40, 10, 12, 4), # dT=0.04
                ("flr_inst_64.bin", 0.125, 5e-7, 0.9, 2, 0.004, 40,  5, 12, 4), # dT=0.02
            ])
        if os.path.exists(os.path.join(TMP, "rmhd_sat_nuz0_64.bin")):
            # Burst T = 0.16 (40 steps at dt=0.004)
            flr_cfgs.extend([
                ("rmhd_sat_nuz0_64.bin", 0.0, 0.0, 0.0, 1, 0.004, 40, 20, 12, 4), # dT=0.08
            ])
        def _run_flr_cfg(cfg):
            ckpt, rhoi, nuz, sig, fmode, dt, steps, fl_ev, n0, M = cfg
            outp = os.path.join(TMP, f"flc_flr_{ckpt[:-4]}_n0{n0}_M{M}_fl{fl_ev}")
            cmd = [flr_bin, "-N", "64", "-Nz", "64", "-rhoi", str(rhoi), "-tau", "0.5",
                   "-nup", "2e-7", "-nuz", str(nuz), "-eps", "1.0", "-sigma", str(sig),
                   "-force", str(fmode), "-kinst", "7",
                   "-dt", str(dt), "-steps", str(steps), "-diag", str(steps),
                   "-fl", str(fl_ev), "-flall", "1", "-flmode", "2", "-flup", "2",
                   "-fln0", str(n0), "-flM", str(M), "-flord", "3", "-flbudget", "1",
                   "-load", os.path.join(TMP, ckpt), "-out", outp]
            subprocess.run(cmd, env=env, check=True, stdout=subprocess.DEVNULL)
            par = pd.read_csv(outp + "_par.csv")
            E_ex = float(par["Ez"].sum())
            kref = 5 if fmode == 2 else 2
            res_qonly = (par["dE_fl_dt"] - (par["T_fl_quad"] + par["F_fl"] - par["D_fl"])).abs().max()
            return {
                "checkpoint": ckpt, "N0": n0, "n_fl": n0**3, "M": M,
                "dT": round(fl_ev * dt, 4), "T_burst": round(steps * dt, 4),
                "Efl_over_E": float(par["E_fl"].sum() / (E_ex + 1e-30)),
                "sum_Tfl_over_eps": float(par["T_fl"].sum()),
                "sum_Tfl_quad_over_eps": float(par["T_fl_quad"].sum()),
                "sum_Tfl_lin_over_eps": float(par["T_fl_lin"].sum()),
                "sum_Tfl_geom_over_eps": float(par["T_fl_geom"].sum()),
                "max_abs_res_fl": float(par["res_fl"].abs().max()),
                "max_abs_res_quad_only": float(res_qonly),
                "k_ref": kref,
                "Pi_fl_tot_top": float(par.loc[par["k_z"] == kref, "Pi_fl"].values[0]),
                "Pi_fl_tot_bot": float(-par.loc[par["k_z"] <= kref, "T_fl"].sum()),
                "Pi_fl_quad": float(par.loc[par["k_z"] == kref, "Pi_fl_quad"].values[0]),
                "Pi_fl_lin": float(par.loc[par["k_z"] == kref, "Pi_fl_lin"].values[0]),
                "Pi_fl_geom": float(par.loc[par["k_z"] == kref, "Pi_fl_geom"].values[0]),
                "Pi_fl_bud": float(par.loc[par["k_z"] == kref, "Pi_fl_bud"].values[0]),
            }
        with ThreadPoolExecutor(max_workers=2) as pool:
            flr_rows = list(pool.map(_run_flr_cfg, flr_cfgs))
        if flr_rows:
            pd.DataFrame(flr_rows).to_csv(os.path.join(SUB, "conv_fieldline_flr.csv"), index=False)

    hall_rows = []
    if os.path.exists(hall_bin):
        hall_cfgs = []
        if os.path.exists(os.path.join(TMP, "hall_s90_64_t12.bin")):
            # Burst T = 0.20 (50 steps at dt=0.004)
            hall_cfgs.extend([
                ("hall_s90_64_t12.bin", 0.15, 0.9, 0.004, 50, 50, 12, 4), # dT=0.20, N0=12
                ("hall_s90_64_t12.bin", 0.15, 0.9, 0.004, 50, 25, 12, 4), # dT=0.10, N0=12
                ("hall_s90_64_t12.bin", 0.15, 0.9, 0.004, 50, 10, 12, 4), # dT=0.04, N0=12
                ("hall_s90_64_t12.bin", 0.15, 0.9, 0.004, 50, 25, 16, 4), # dT=0.10, N0=16
                ("hall_s90_64_t12.bin", 0.15, 0.9, 0.004, 50, 25, 20, 4), # dT=0.10, N0=20
                ("hall_s90_64_t12.bin", 0.15, 0.9, 0.004, 50, 25, 12, 8), # dT=0.10, M=8
            ])
        if os.path.exists(os.path.join(TMP, "hall_di0_s90_64_t12.bin")):
            hall_cfgs.extend([
                ("hall_di0_s90_64_t12.bin", 0.0, 0.9, 0.004, 50, 25, 12, 4),
            ])
        if os.path.exists(os.path.join(TMP, "hall_s00_64_t8.bin")):
            hall_cfgs.extend([
                ("hall_s00_64_t8.bin", 0.15, 0.0, 0.005, 40, 20, 12, 4), # dT=0.10
                ("hall_s00_64_t8.bin", 0.15, 0.0, 0.005, 40, 10, 12, 4), # dT=0.05
            ])
        def _run_hall_cfg(cfg):
            ckpt, di, sig, dt, steps, fl_ev, n0, M = cfg
            steps_eff = (steps // fl_ev) * fl_ev
            outp = os.path.join(TMP, f"flc_hall_{ckpt[:-4]}_n0{n0}_M{M}_fl{fl_ev}")
            cmd = [hall_bin, "-N", "64", "-di", str(di), "-kzdi", "7", "-nu", "2e-7",
                   "-eps", "0.25", "-sigma", str(sig),
                   "-dt", str(dt), "-steps", str(steps_eff), "-diag", str(steps_eff),
                   "-fl", str(fl_ev), "-flall", "1", "-flmode", "2", "-flup", "2",
                   "-fln0", str(n0), "-flM", str(M), "-flord", "3", "-flliouv", "1", "-flbudget", "1",
                   "-load", os.path.join(TMP, ckpt), "-out", outp]
            subprocess.run(cmd, env=env, check=True, stdout=subprocess.DEVNULL)
            par = pd.read_csv(outp + "_par.csv")
            E_ex = float(par["Ez"].sum())
            res_qonly = (par["dE_fl_dt"] - (par["T_fl_quad"] + par["F_fl"] - par["D_fl"])).abs().max() / 0.25
            return {
                "checkpoint": ckpt, "di": di, "N0": n0, "n_fl": n0**3, "M": M,
                "dT": round(fl_ev * dt, 4), "T_burst": round(steps_eff * dt, 4),
                "Efl_over_E": float(par["E_fl"].sum() / (E_ex + 1e-30)),
                "sum_Tfl_over_eps": float(par["T_fl"].sum() / 0.25),
                "sum_Tfl_quad_over_eps": float(par["T_fl_quad"].sum() / 0.25),
                "sum_Tfl_lin_over_eps": float(par["T_fl_lin"].sum() / 0.25),
                "sum_Tfl_geom_over_eps": float(par["T_fl_geom"].sum() / 0.25),
                "max_abs_res_fl_over_eps": float(par["res_fl"].abs().max() / 0.25),
                "max_abs_res_quad_only_over_eps": float(res_qonly),
                "Pi_fl7_tot_top_over_eps": float(par.loc[par["k_z"] == 7, "Pi_fl"].values[0] / 0.25),
                "Pi_fl7_tot_bot_over_eps": float(-par.loc[par["k_z"] <= 7, "T_fl"].sum() / 0.25),
                "Pi_fl7_quad_over_eps": float(par.loc[par["k_z"] == 7, "Pi_fl_quad"].values[0] / 0.25),
                "Pi_fl7_lin_over_eps": float(par.loc[par["k_z"] == 7, "Pi_fl_lin"].values[0] / 0.25),
                "Pi_fl7_geom_over_eps": float(par.loc[par["k_z"] == 7, "Pi_fl_geom"].values[0] / 0.25),
                "Pi_fl7_bud_over_eps": float(par.loc[par["k_z"] == 7, "Pi_fl_bud"].values[0] / 0.25),
            }
        with ThreadPoolExecutor(max_workers=2) as pool:
            hall_rows = list(pool.map(_run_hall_cfg, hall_cfgs))
        if hall_rows:
            pd.DataFrame(hall_rows).to_csv(os.path.join(SUB, "conv_fieldline_hall.csv"), index=False)

    return flr_rows, hall_rows


def main():
    flr_runs = [
        ("rmhd_sat_s00_64", 1.0), ("rmhd_sat_nuz0_64", 1.0), ("rmhd_sat_s90_64", 1.0), ("rmhd_sat_s90_128", 1.0),
        ("flr_sat_s00_64", 1.0), ("flr_sat_s50_64", 1.0), ("flr_sat_s80_64", 1.0),
        ("flr_sat_s90_64", 1.0), ("flr_sat_s95_64", 1.0),
        ("flr_nuz_hi", 1.0), ("flr_nuz_lo", 1.0), ("flr_nuz_0", 1.0),
        ("flr_inst_64", 1.0),
        ("flr_conv_64_dt1", 1.0), ("flr_conv_64_dt2", 1.0), ("flr_conv_96", 1.0),
        ("flr_conv_128", 1.0), ("flr_conv_192", 1.0),
    ]
    hall_runs = [
        ("hall_di0_s00_64_sat",  0.25, 0.0,  False, "hall_di0_s00_64_sat",  0.0),
        ("hall_s00_64_sat",      0.25, 0.15, False, "hall_s00_64_sat",      0.0),
        ("hall_di0_s50_64_sat",  0.25, 0.0,  False, "hall_di0_s50_64_sat",  0.0),
        ("hall_s50_64_sat",      0.25, 0.15, False, "hall_s50_64_sat",      0.0),
        ("hall_di0_s90_64",      0.25, 0.0,  False, "hall_di0_s90_64",      0.0),
        ("hall_s90_64",          0.25, 0.15, False, "hall_s90_64",          0.0),
        ("hall_di0_s90_64_cont", 0.25, 0.0,  False, "hall_di0_s90_64_cont", 6.0),
        ("hall_s90_64_cont",     0.25, 0.15, False, "hall_s90_64_cont",     6.0),
        ("hall_conv_64_dt1",     0.25, 0.15, True,  "hall_conv_64_dt1",     0.0),
        ("hall_conv_64_dt2",     0.25, 0.15, True,  "hall_conv_64_dt2",     0.0),
        ("hall_conv_96",         0.25, 0.15, True,  "hall_conv_96",         0.0),
        ("hall_conv_128",        0.25, 0.15, True,  "hall_conv_128",        0.0),
        ("hall_conv_192",        0.25, 0.15, True,  "hall_conv_192",        0.0),
    ]

    # Load existing CSVs so non-rerun fixed-nu conv runs and non-FLR-budget runs preserve exact global columns
    # while clearing any legacy unclosed Pi_fl columns on runs not recomputed with closed k_par budget.
    old_flr_p = os.path.join(SUB, "summary_flr_rmhd.csv")
    old_flr_map = {}
    if os.path.exists(old_flr_p):
        for r in pd.read_csv(old_flr_p).to_dict(orient="records"):
            for k in ("Pi_fl2_over_eps", "Pi_fl4_over_eps", "Pi_fl6_over_eps", "Pi_fl8_over_eps",
                      "Pi_fl2_quad_over_eps", "Pi_fl2_lin_over_eps", "Pi_fl2_geom_over_eps",
                      "Pi_fl2_bud_over_eps", "sum_Tfl_over_eps", "max_abs_res_fl_over_eps",
                      "max_abs_res_quad_only_over_eps", "Efl_hi_frac"):
                r[k] = np.nan
            old_flr_map[r["run"]] = r

    old_hall_p = os.path.join(SUB, "summary_hall_mhd.csv")
    old_hall_map = {}
    if os.path.exists(old_hall_p):
        for r in pd.read_csv(old_hall_p).to_dict(orient="records"):
            for k in ("Pi_fl2_over_eps", "Pi_fl_di_over_eps", "Pi_fl_di_bot_over_eps", "Pi_fl_di_over_Dtot",
                      "Pi_fl_quad_di_over_eps", "Pi_fl_lin_di_over_eps", "Pi_fl_geom_di_over_eps",
                      "Pi_fl_bud_di_over_eps", "D_fl_gt_di_over_eps", "sum_Tfl_over_eps",
                      "sum_Tfl_quad_over_eps", "sum_Tfl_lin_over_eps", "sum_Tfl_geom_over_eps",
                      "sum_Ffl_over_eps", "sum_Dfl_over_eps", "sum_dEfldt_over_eps",
                      "max_abs_res_fl_over_eps", "sum_res_fl_over_eps", "max_abs_res_quad_only_over_eps", "Efl_over_E"):
                r[k] = np.nan
            old_hall_map[r["run"]] = r

    flr_summary = []
    for r, eps in flr_runs:
        res = summarize_flr_run(r, eps_in=eps)
        if res is not None:
            flr_summary.append(res)
        elif r in old_flr_map:
            flr_summary.append(old_flr_map[r])

    hall_summary = []
    print("\n=== 3D HALL-MHD vs PURE 3D MHD SUMMARY (EXACT CLOSED k_par BUDGET, eps_in = 0.25) ===")
    for r, eps, di, is_c, alias, toff in hall_runs:
        res = summarize_hall_run(r, eps_in=eps, di=di, is_conv=is_c, run_alias=alias, t_offset=toff)
        if res is not None:
            hall_summary.append(res)
            if not is_c:
                print(f"{res['run']:20s} | t=[{res['t_win_start']:.1f},{res['t_end']:.1f}] D/e={res['Dtot_over_eps']:.3f} "
                      f"| Piz7={res['Pi_z_di_over_eps']:.4f} "
                      f"| Pifl7_tot={res['Pi_fl_di_over_eps']:+.4f} (q={res['Pi_fl_quad_di_over_eps']:+.4f} l={res['Pi_fl_lin_di_over_eps']:+.4f} g={res['Pi_fl_geom_di_over_eps']:+.4f} bud={res['Pi_fl_bud_di_over_eps']:+.4f}) "
                      f"| sumT={res['sum_Tfl_over_eps']:+.4f} maxRes={res['max_abs_res_fl_over_eps']:.4f} (qOnly={res['max_abs_res_quad_only_over_eps']:.4f})")
        elif alias in old_hall_map:
            hall_summary.append(old_hall_map[alias])

    os.makedirs(SUB, exist_ok=True)
    if flr_summary:
        pd.DataFrame(flr_summary).to_csv(os.path.join(SUB, "summary_flr_rmhd.csv"), index=False)
    if hall_summary:
        pd.DataFrame(hall_summary).to_csv(os.path.join(SUB, "summary_hall_mhd.csv"), index=False)
    flr_fl_rows, hall_fl_rows = run_fieldline_convergence()

    # Write hall_par_profiles.csv (all 8 production runs with full closed budget columns)
    hall_frames = []
    for name in ["hall_di0_s00_64_sat", "hall_s00_64_sat",
                 "hall_di0_s50_64_sat", "hall_s50_64_sat",
                 "hall_di0_s90_64", "hall_s90_64",
                 "hall_di0_s90_64_cont", "hall_s90_64_cont"]:
        df = load_par(name)
        if df is not None:
            sub = df.copy()
            sub.insert(0, "run", name)
            hall_frames.append(sub)
    if hall_frames:
        pd.concat(hall_frames, ignore_index=True).to_csv(os.path.join(SUB, "hall_par_profiles.csv"), index=False)

    # Write flr_par_profiles.csv: update rerun runs with full closed budget; clear unclosed legacy fl cols on non-rerun rows
    old_flr_par_p = os.path.join(SUB, "flr_par_profiles.csv")
    old_flr_par = pd.read_csv(old_flr_par_p) if os.path.exists(old_flr_par_p) else None
    flr_par_names = ["rmhd_sat_nuz0_64", "rmhd_sat_s90_64", "rmhd_sat_s90_128",
                     "flr_sat_s00_64", "flr_sat_s90_64", "flr_conv_128", "flr_conv_192",
                     "flr_nuz_hi", "flr_nuz_0", "flr_inst_64"]
    flr_frames = []
    for name in flr_par_names:
        df = load_par(name)
        if df is not None and "res_fl" in df.columns:
            sub = df.copy()
            sub.insert(0, "run", name)
            flr_frames.append(sub)
        elif old_flr_par is not None and (old_flr_par["run"] == name).any():
            sub = old_flr_par.loc[old_flr_par["run"] == name].copy()
            for col in ("E_fl", "T_fl", "Pi_fl"):
                if col in sub.columns:
                    sub[col] = np.nan
            flr_frames.append(sub)
    if flr_frames:
        pd.concat(flr_frames, ignore_index=True).to_csv(os.path.join(SUB, "flr_par_profiles.csv"), index=False)

    ab_src = os.path.join(TMP, "analytical_bounds.json")
    if os.path.exists(ab_src):
        with open(ab_src) as fsrc, open(os.path.join(SUB, "analytical_bounds.json"), "w") as fdst:
            fdst.write(fsrc.read())

    # Rebuild summary_results.json consistently from all CSVs
    def csv_records(fname):
        p = os.path.join(SUB, fname)
        if not os.path.exists(p):
            return []
        df = pd.read_csv(p)
        return json.loads(df.to_json(orient="records"))

    summary_json = {
        "flr_rmhd": csv_records("summary_flr_rmhd.csv"),
        "hall_mhd": csv_records("summary_hall_mhd.csv"),
        "conv_flr_t012": csv_records("conv_flr_t012.csv"),
        "conv_flr_t120": csv_records("conv_flr_t120.csv"),
        "conv_hall_t040": csv_records("conv_hall_t040.csv"),
        "conv_hall_t240": csv_records("conv_hall_t240.csv"),
        "conv_fieldline_flr": csv_records("conv_fieldline_flr.csv"),
        "conv_fieldline_hall": csv_records("conv_fieldline_hall.csv"),
    }
    with open(os.path.join(SUB, "summary_results.json"), "w") as f:
        json.dump(summary_json, f, indent=2)

    print(f"\nSaved updated summaries, profiles, and summary_results.json to {SUB}/.")


if __name__ == "__main__":
    main()
