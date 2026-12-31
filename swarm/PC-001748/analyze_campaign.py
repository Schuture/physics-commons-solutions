#!/usr/bin/env python3
"""
analyze_campaign.py
Post-processes all RMHD, FLR-MHD, and 3D Incompressible Hall-MHD DNS outputs in .tmp/PC-001748/,
computes exact autocorrelation-adjusted standard errors (N_eff via initial-positive-sequence tau_int),
evaluates reproducible legacy 2D vs 2x-upsampled 3D symmetric positive-Liouville field-line
convergence diagnostics on saved checkpoints (Table 6c), prints all headline & convergence tables,
and saves compact JSON/CSV summaries alongside this script.
"""

import os
import json
import subprocess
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
    """
    Compute sample mean, autocorrelation-adjusted SE = std(ddof=1) / sqrt(N_eff), naive SE,
    and effective sample size N_eff = N / tau_int using initial-positive-sequence truncation.
    """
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
    Efl_tot = float(par["E_fl"].sum())
    Efl_hi = float(par.loc[par["k_z"] > 2, "E_fl"].sum())
    Ez_low_hi = float(par.loc[par["k_z"] > 2, "Ez_low"].sum())
    sum_Tfl = float(par["T_fl"].sum())

    return {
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
        "Pi_fl2_over_eps": get_par("Pi_fl", 2) / eps_in,
        "Pi_fl4_over_eps": get_par("Pi_fl", 4) / eps_in,
        "Pi_fl6_over_eps": get_par("Pi_fl", 6) / eps_in,
        "sum_Tfl_over_eps": sum_Tfl / eps_in,
        "diss_tot_above2_over_eps": diss_above_2 / eps_in,
        "diss_z_above2_over_eps": diss_z_above_2 / eps_in,
        "diss_p_above2_over_eps": diss_p_above_2 / eps_in,
        "Ez_hi_frac": Ez_hi / (Ez_tot + 1e-30),
        "Efl_hi_frac": Efl_hi / (Efl_tot + 1e-30),
        "Ez_low_hi_frac": Ez_low_hi / (Ez_tot + 1e-30),
    }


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
        r = par.loc[par["k_z"] == kz, col]
        return float(r.values[0]) if len(r) else np.nan

    _, se_piz_di, se_piz_di_naive, neff_di = autocorr_se(half["Pi_z_di"].values)
    _, se_piz_icw, _, _ = autocorr_se(half["Pi_z_ICW_di"].values)
    _, se_piz_qpar, _, _ = autocorr_se(half["Pi_z_qpar_di"].values)

    Ez_tot = float(par["Ez"].sum())
    E_icw_di = float(par.loc[par["k_z"] >= kz_di, "E_ICW"].sum())
    E_icw_qp_di = float(par.loc[par["k_z"] >= kz_di, "E_ICW_qpar"].sum())
    E_w_di = float(par.loc[par["k_z"] >= kz_di, "E_W"].sum())
    sum_Efl = float(par["E_fl"].sum())
    sum_Tfl = float(par["T_fl"].sum())
    pi_fl_di_top = gp("Pi_fl", kz_di)
    pi_fl_di_bot = float(-par.loc[par["k_z"] <= kz_di, "T_fl"].sum())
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
        "Pi_fl2_over_eps": gp("Pi_fl", 2) / eps_in,
        "Pi_fl_di_over_eps": pi_fl_di_top / eps_in,
        "Pi_fl_di_bot_over_eps": pi_fl_di_bot / eps_in,
        "Pi_fl_di_over_Dtot": pi_fl_di_top / (Dtot_mean + 1e-30),
        "sum_Tfl_over_eps": sum_Tfl / eps_in,
        "Efl_over_E": sum_Efl / (Ez_tot + 1e-30) if sum_Efl > 0 else np.nan,
        "E_ICW_ge_di_frac": E_icw_di / (Ez_tot + 1e-30),
        "E_W_ge_di_frac": E_w_di / (Ez_tot + 1e-30),
        "E_ICW_qpar_ge_di_frac": E_icw_qp_di / (Ez_tot + 1e-30),
    }


def run_fieldline_convergence():
    """
    Reproducibly generate Table 6c (conv_fieldline_flr.csv & conv_fieldline_hall.csv)
    comparing legacy 2D z=0 tracing against 2x Fourier-upsampled 3D volume-seeded symmetric
    positive-Liouville RK4 tracing across line count N0^3 and trace length M.
    """
    flr_bin = os.path.join(TMP, "flrmhd_solver")
    hall_bin = os.path.join(TMP, "hallmhd_solver")
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "2"

    flr_rows = []
    if os.path.exists(flr_bin) and os.path.exists(os.path.join(TMP, "flr_sat_s90_64.bin")):
        flr_configs = [
            ("flr_sat_s90_64.bin", 0.125, 1, 1, 1,   225, 4),
            ("flr_sat_s90_64.bin", 0.125, 1, 1, 3,   400, 4),
            ("flr_sat_s90_64.bin", 0.125, 2, 1, 3, 13824, 4),
            ("flr_sat_s90_64.bin", 0.125, 2, 2, 3,  4096, 4),
            ("flr_sat_s90_64.bin", 0.125, 2, 2, 3, 13824, 4),
            ("flr_sat_s90_64.bin", 0.125, 2, 2, 3, 32768, 4),
            ("flr_sat_s90_64.bin", 0.125, 2, 2, 3, 13824, 2),
            ("flr_sat_s90_64.bin", 0.125, 2, 2, 3, 13824, 8),
        ]
        if os.path.exists(os.path.join(TMP, "rmhd_sat_nuz0_64.bin")):
            flr_configs.extend([
                ("rmhd_sat_nuz0_64.bin", 0.0, 1, 1, 1,   225, 4),
                ("rmhd_sat_nuz0_64.bin", 0.0, 2, 2, 3, 13824, 4),
                ("rmhd_sat_nuz0_64.bin", 0.0, 2, 2, 3, 32768, 4),
                ("rmhd_sat_nuz0_64.bin", 0.0, 2, 2, 3, 13824, 8),
            ])
        for ckpt, rhoi, fm, fu, ord_, nfl, M in flr_configs:
            outp = os.path.join(TMP, f"flc_flr_{ckpt[:-4]}_m{fm}_u{fu}_o{ord_}_n{nfl}_M{M}")
            cmd = [flr_bin, "-N", "64", "-Nz", "64", "-rhoi", str(rhoi), "-tau", "0.5",
                   "-nup", "2e-7", "-nuz", "5e-7" if rhoi > 0 else "0.0", "-eps", "1.0",
                   "-sigma", "0.9" if rhoi > 0 else "0.0",
                   "-dt", "0.003", "-steps", "0", "-diag", "1", "-fl", "1",
                   "-flmode", str(fm), "-flup", str(fu), "-nfl", str(nfl),
                   "-flM", str(M), "-flord", str(ord_),
                   "-load", os.path.join(TMP, ckpt), "-out", outp]
            subprocess.run(cmd, env=env, check=True, stdout=subprocess.DEVNULL)
            ts = pd.read_csv(outp + "_ts.csv")
            par = pd.read_csv(outp + "_par.csv")
            E_ex = float(ts["E"].iloc[0])
            flr_rows.append({
                "checkpoint": ckpt, "fl_mode": fm, "fl_up": fu, "interp_order": ord_,
                "n_fl": nfl, "M": M,
                "E_exact": E_ex, "sum_Efl": float(par["E_fl"].sum()),
                "Efl_over_E": float(par["E_fl"].sum() / E_ex),
                "sum_Tfl_over_eps": float(par["T_fl"].sum()),
                "Pi_fl2_top_over_eps": float(par.loc[par["k_z"] == 2, "Pi_fl"].values[0]),
                "Pi_fl2_bot_over_eps": float(-par.loc[par["k_z"] <= 2, "T_fl"].sum()),
                "Pi_fl4_top_over_eps": float(par.loc[par["k_z"] == 4, "Pi_fl"].values[0]),
                "Pi_fl4_bot_over_eps": float(-par.loc[par["k_z"] <= 4, "T_fl"].sum()),
            })
        pd.DataFrame(flr_rows).to_csv(os.path.join(SUB, "conv_fieldline_flr.csv"), index=False)

    hall_rows = []
    if os.path.exists(hall_bin) and os.path.exists(os.path.join(TMP, "hall_s90_64.bin")):
        hall_cfgs = [
            ("hall_s90_64.bin", 0.15, 1, 1, 1, 0,   225, 4),
            ("hall_s90_64.bin", 0.15, 1, 1, 3, 1,   400, 4),
            ("hall_s90_64.bin", 0.15, 2, 1, 3, 1, 13824, 4),
            ("hall_s90_64.bin", 0.15, 2, 2, 3, 1,   512, 4),
            ("hall_s90_64.bin", 0.15, 2, 2, 3, 1,  1728, 4),
            ("hall_s90_64.bin", 0.15, 2, 2, 3, 1,  4096, 4),
            ("hall_s90_64.bin", 0.15, 2, 2, 3, 1, 13824, 4),
            ("hall_s90_64.bin", 0.15, 2, 2, 3, 1, 32768, 4),
            ("hall_s90_64.bin", 0.15, 2, 2, 3, 1, 13824, 2),
            ("hall_s90_64.bin", 0.15, 2, 2, 3, 1, 13824, 6),
            ("hall_s90_64.bin", 0.15, 2, 2, 3, 1, 13824, 8),
        ]
        for ckpt, di, extr in [
            ("hall_s90_64_t12.bin", 0.15, [(1,1,3,1,400,4),(2,2,3,1,4096,4),(2,2,3,1,13824,4),(2,2,3,1,32768,4),(2,2,3,1,13824,8)]),
            ("hall_di0_s90_64_t12.bin", 0.0, [(2,2,3,1,4096,4),(2,2,3,1,13824,4),(2,2,3,1,32768,4),(2,2,3,1,13824,8)]),
            ("hall_di0_s00_64_t8.bin", 0.0, [(2,2,3,1,13824,4),(2,2,3,1,32768,4)]),
            ("hall_s00_64_t8.bin", 0.15, [(2,2,3,1,13824,4),(2,2,3,1,32768,4)]),
        ]:
            if os.path.exists(os.path.join(TMP, ckpt)):
                for tup in extr:
                    hall_cfgs.append((ckpt, di) + tup)
        for ckpt, di, fm, fu, ord_, liouv, nfl, M in hall_cfgs:
            outp = os.path.join(TMP, f"flc_hall_{ckpt[:-4]}_m{fm}_u{fu}_o{ord_}_L{liouv}_n{nfl}_M{M}")
            cmd = [hall_bin, "-N", "64", "-di", str(di), "-kzdi", "7", "-nu", "2e-7",
                   "-eps", "0.25", "-sigma", "0.9", "-dt", "0.004", "-steps", "0",
                   "-diag", "1", "-fl", "1", "-flmode", str(fm), "-flup", str(fu),
                   "-nfl", str(nfl), "-flM", str(M), "-flord", str(ord_), "-flliouv", str(liouv),
                   "-load", os.path.join(TMP, ckpt), "-out", outp]
            subprocess.run(cmd, env=env, check=True, stdout=subprocess.DEVNULL)
            ts = pd.read_csv(outp + "_ts.csv")
            par = pd.read_csv(outp + "_par.csv")
            E_ex = float(ts["E"].iloc[0])
            hall_rows.append({
                "checkpoint": ckpt, "di": di, "fl_mode": fm, "fl_up": fu,
                "interp_order": ord_, "liouville": liouv, "n_fl": nfl, "M": M,
                "E_exact": E_ex, "sum_Efl": float(par["E_fl"].sum()),
                "Efl_over_E": float(par["E_fl"].sum() / E_ex),
                "sum_Tfl_over_eps": float(par["T_fl"].sum() / 0.25),
                "Pi_fl2_over_eps": float(par.loc[par["k_z"] == 2, "Pi_fl"].values[0] / 0.25),
                "Pi_fl7_top_over_eps": float(par.loc[par["k_z"] == 7, "Pi_fl"].values[0] / 0.25),
                "Pi_fl7_bot_over_eps": float(-par.loc[par["k_z"] <= 7, "T_fl"].sum() / 0.25),
            })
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

    flr_summary = []
    for r, eps in flr_runs:
        res = summarize_flr_run(r, eps_in=eps)
        if res is not None:
            flr_summary.append(res)

    hall_summary = []
    print("\n=== 3D HALL-MHD vs PURE 3D MHD SUMMARY (eps_in = 0.25, autocorrelation-adjusted SEs) ===")
    for r, eps, di, is_c, alias, toff in hall_runs:
        res = summarize_hall_run(r, eps_in=eps, di=di, is_conv=is_c, run_alias=alias, t_offset=toff)
        if res is not None:
            hall_summary.append(res)
            tag = "[conv]" if is_c else "[prod]"
            print(f"{res['run']:20s} {tag} | t=[{res['t_win_start']:.1f},{res['t_end']:.1f}] E={res['E_mean']:.3f} D/e={res['Dtot_over_eps']:.3f} "
                  f"| Piz7/e={res['Pi_z_di_over_eps']:.4f}±{res['Pi_z_di_se_over_eps']:.4f} (Piz7/D={res['Pi_z_di_over_Dtot']:.3f}) "
                  f"| Pifl7_t={res['Pi_fl_di_over_eps']:+.4f} Pifl7_b={res['Pi_fl_di_bot_over_eps']:+.4f} sumT={res['sum_Tfl_over_eps']:+.4f}")

    os.makedirs(SUB, exist_ok=True)
    flr_fl_rows, hall_fl_rows = run_fieldline_convergence()

    if flr_summary:
        pd.DataFrame(flr_summary).to_csv(os.path.join(SUB, "summary_flr_rmhd.csv"), index=False)
    if hall_summary:
        pd.DataFrame(hall_summary).to_csv(os.path.join(SUB, "summary_hall_mhd.csv"), index=False)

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

    ab_src = os.path.join(TMP, "analytical_bounds.json")
    if os.path.exists(ab_src):
        with open(ab_src) as fsrc, open(os.path.join(SUB, "analytical_bounds.json"), "w") as fdst:
            fdst.write(fsrc.read())

    print(f"\nSaved updated summaries & profiles to {SUB}/.")


if __name__ == "__main__":
    main()
