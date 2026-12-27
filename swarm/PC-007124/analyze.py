import sys, glob, os, json
import numpy as np
import pandas as pd

def block_se(x, n_blocks=6):
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 12:
        return float(np.std(x, ddof=1) / np.sqrt(max(1, n))) if n > 1 else 0.0, 1.0
    # Compute autocorrelation time tau_int (Sokal-style positive sum up to first negative)
    xm = x - np.mean(x)
    var = np.mean(xm * xm)
    tau_int = 0.5
    if var > 0:
        max_lag = min(n // 3, 200)
        for lag in range(1, max_lag):
            c = np.mean(xm[:-lag] * xm[lag:]) / var
            if c <= 0:
                break
            tau_int += c
    # Standard error from tau_int
    se_acf = np.sqrt(var * (2.0 * tau_int) / n)
    # Non-overlapping block standard error (take max of ACF and block SE for conservatism)
    nb = min(n_blocks, n // 4)
    if nb >= 3:
        bs = n // nb
        bmeans = np.array([np.mean(x[i*bs:(i+1)*bs]) for i in range(nb)])
        se_blk = np.std(bmeans, ddof=1) / np.sqrt(nb)
    else:
        se_blk = se_acf
    return float(max(se_acf, se_blk)), float(2.0 * tau_int)

def summarize_run(prefix, t_avg_start=None, t_avg_end=None):
    ts = pd.read_csv(prefix + "_ts.csv")
    hm = pd.read_csv(prefix + "_hermite.csv")
    kp = pd.read_csv(prefix + "_kperp.csv")
    if t_avg_start is None:
        t_avg_start = 0.4 * ts["t"].iloc[-1]
    if t_avg_end is None:
        sub = ts[ts["t"] >= t_avg_start - 1e-9].copy()
    else:
        sub = ts[(ts["t"] >= t_avg_start - 1e-9) & (ts["t"] <= t_avg_end + 1e-9)].copy()
    if len(sub) < 5:
        sub = ts.iloc[len(ts)//2:].copy()
    eps = sub["epsW"].values
    eps_mean = float(np.mean(eps))
    # Use ratio-of-means (avoids Jensen's inequality bias when epsW(t) fluctuates, e.g. OU forcing)
    def ratio_stats(num_arr, den_arr, n_blocks=6):
        den_m = float(np.mean(den_arr))
        val = float(np.mean(num_arr) / den_m) if den_m != 0 else np.nan
        # Linearized ratio residual for ACF-adjusted SE + block-ratio SE
        if abs(den_m) > 0:
            lin = (num_arr - val * den_arr) / den_m
            se_lin, tau_lin = block_se(lin, n_blocks)
        else:
            se_lin, tau_lin = 0.0, 1.0
        nb = min(n_blocks, len(num_arr) // 4)
        if nb >= 3:
            bs = len(num_arr) // nb
            br = np.array([np.mean(num_arr[i*bs:(i+1)*bs]) / np.mean(den_arr[i*bs:(i+1)*bs]) for i in range(nb)])
            se_blk = float(np.std(br, ddof=1) / np.sqrt(nb))
        else:
            se_blk = se_lin
        return val, float(max(se_lin, se_blk)), float(tau_lin)

    dp_m, dp_se, dp_tau = ratio_stats(sub["Dpar"].values, eps)
    dk_m, dk_se, _      = ratio_stats(sub["Dperp_kin"].values, eps)
    df_m, df_se, _      = ratio_stats(sub["Dperp_fl"].values, eps)
    g2_m, g2_se, _      = ratio_stats(sub["G2"].values, eps)
    budget_sum_val, _, _ = ratio_stats(sub["Dpar"].values + sub["Dperp_kin"].values + sub["Dperp_fl"].values, eps)
    sc_m, sc_se_tau = float(np.mean(sub["sigma_c"].values)), block_se(sub["sigma_c"].values)

    m_arr = hm["m"].values
    Em = hm["Em"].values
    Gm = hm["Gamma_norm"].values
    Dpar_m = hm["Dpar_m_norm"].values
    Dperp_m = hm["Dperp_m_norm"].values

    # Cutoff m_cut = location of peak of Dpar_m (m >= 3)
    kin_mask = m_arr >= 3
    if np.any(kin_mask) and np.max(Dpar_m[kin_mask]) > 0:
        idx_pk = np.argmax(Dpar_m[kin_mask])
        m_cut = int(m_arr[kin_mask][idx_pk])
        m_95 = int(m_arr[kin_mask][np.searchsorted(np.cumsum(Dpar_m[kin_mask]) / np.sum(Dpar_m[kin_mask]), 0.95)])
    else:
        m_cut, m_95 = 0, 0
    M = int(m_arr[-1])
    # Fit Em slope and Gamma_m slope on inertial subrange [4, max(6, m_cut//2)]
    fit_hi = max(8, min(m_cut // 2 if m_cut > 16 else M // 2, M - 2))
    fm = (m_arr >= 4) & (m_arr <= fit_hi) & (Em > 0)
    alpha_E = float(-np.polyfit(np.log(m_arr[fm]), np.log(Em[fm]), 1)[0]) if np.sum(fm) >= 3 else np.nan
    fg = (m_arr >= 4) & (m_arr <= fit_hi) & (Gm > 1e-6)
    delta_G = float(-np.polyfit(np.log(m_arr[fg]), np.log(Gm[fg]), 1)[0]) if np.sum(fg) >= 3 else np.nan

    # Hermite budget check: Gamma_m vs sum_{j>=m}(Dpar_j + Dperp_j)
    tail_D = np.cumsum((Dpar_m + Dperp_m)[::-1])[::-1]
    bud_err = float(np.max(np.abs(Gm[2:] - tail_D[2:]))) if len(Gm) > 2 else np.nan

    # Parallel dissipation peak kperp*d_e
    Dpk_arr = kp["Dpar_k_norm"].values
    k_peak_de = float(kp["kperp_de"].iloc[np.argmax(Dpk_arr)]) if np.max(Dpk_arr) > 0 else np.nan
    frac_de_lt1 = float(np.sum(Dpk_arr[kp["kperp_de"].values < 1.5]) / max(1e-30, np.sum(Dpk_arr)))

    return {
        "prefix": os.path.basename(prefix),
        "M": M,
        "t_start": float(sub["t"].iloc[0]),
        "t_end": float(sub["t"].iloc[-1]),
        "n_pts": int(len(sub)),
        "W_mean": float(np.mean(sub["W"].values)),
        "W_kin_frac": float(np.mean(sub["W_kin"].values / sub["W"].values)),
        "sigma_c": sc_m,
        "sigma_c_se": sc_se_tau[0],
        "chi_o": float(np.mean(sub["chi_o"].values)),
        "epsW_mean": eps_mean,
        "Dpar_frac": dp_m,
        "Dpar_se": dp_se,
        "tau_int": dp_tau,
        "Dpk_frac": dk_m,
        "Dpk_se": dk_se,
        "Dpf_frac": df_m,
        "Dpf_se": df_se,
        "budget_sum": budget_sum_val,
        "G2_frac": g2_m,
        "G2_se": g2_se,
        "G_mid_frac": float(Gm[M//2]) if M >= 4 else float(Gm[2]),
        "G_M_frac": float(Gm[M]),
        "m_cut_peak": m_cut,
        "m_95": m_95,
        "Em_ratio_M_2": float(Em[M] / max(1e-30, Em[2])),
        "alpha_E": alpha_E,
        "delta_G": delta_G,
        "herm_bud_maxerr": bud_err,
        "kpeak_de": k_peak_de,
        "Dpar_lowk_frac": frac_de_lt1,
        "Dpar_ratio_m": float(np.sum(Dpar_m[m_arr >= 3])),
    }

if __name__ == "__main__":
    args = sys.argv[1:]
    t_start_arg = None
    t_end_arg = None
    prefixes = []
    i = 0
    while i < len(args):
        if args[i] == "--t_avg_start" and i + 1 < len(args):
            t_start_arg = float(args[i + 1]); i += 2
        elif args[i] == "--t_avg_end" and i + 1 < len(args):
            t_end_arg = float(args[i + 1]); i += 2
        else:
            prefixes.append(args[i]); i += 1
    rows = []
    for p in prefixes:
        if os.path.exists(p + "_ts.csv"):
            rows.append(summarize_run(p, t_avg_start=t_start_arg, t_avg_end=t_end_arg))
    df = pd.DataFrame(rows)
    pd.set_option("display.max_columns", 30)
    pd.set_option("display.width", 220)
    print(df[["prefix","M","t_start","t_end","Dpar_frac","Dpar_se","Dpk_frac","Dpf_frac","G2_frac","G_mid_frac","G_M_frac","m_cut_peak","m_95","alpha_E","delta_G","sigma_c","budget_sum","herm_bud_maxerr"]].to_string(index=False))
