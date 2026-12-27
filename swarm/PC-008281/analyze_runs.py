#!/usr/bin/env python3
"""
analyze_runs.py — Quantitative analysis, error estimation, steady-state budget checks,
Gamma_DNS autocorrelation extraction, and comparison of exact DNS triadic transfer
against the broadened wave-kinetic (EDQNM) analytical theory.
"""

import os
import sys
import json
import math
import numpy as np
import pandas as pd
from edqnm_theory import eval_broadened_kinetic, bin_upper_edges


def block_stderr(x, nblocks=5):
    """Block-averaged standard error of the mean to account for time correlation."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 4:
        return float(np.std(x, ddof=1) / math.sqrt(max(n, 1))) if n > 1 else 0.0
    nb = min(nblocks, n // 2)
    bsz = n // nb
    blocks = np.array([np.mean(x[i * bsz:(i + 1) * bsz]) for i in range(nb)])
    return float(np.std(blocks, ddof=1) / math.sqrt(nb))


def ratio_block_stderr(num, den, nblocks=5):
    """Jackknife / block standard error for a ratio <num>/<den>."""
    num = np.asarray(num, dtype=float)
    den = np.asarray(den, dtype=float)
    n = len(num)
    if n < 4:
        return 0.0
    nb = min(nblocks, n // 2)
    bsz = n // nb
    b_num = np.array([np.mean(num[i * bsz:(i + 1) * bsz]) for i in range(nb)])
    b_den = np.array([np.mean(den[i * bsz:(i + 1) * bsz]) for i in range(nb)])
    # Leave-one-block-out jackknife for ratio
    jacks = []
    for i in range(nb):
        mask = np.ones(nb, dtype=bool)
        mask[i] = False
        d = np.mean(b_den[mask])
        if abs(d) > 1e-30:
            jacks.append(np.mean(b_num[mask]) / d)
    if len(jacks) < 2:
        return 0.0
    jacks = np.array(jacks)
    return float(math.sqrt((nb - 1.0) / nb * np.sum((jacks - np.mean(jacks)) ** 2)))


def extract_gamma_dns(ac_df):
    """
    Extract 3D wave decorrelation rate Gamma_DNS from interaction-picture autocorrelation
    |C_b(tau)| = |<a_p^s*(t0) a_p^s(t0+tau) e^{-i w tau}>| / <|a_p^s|^2>.
    Uses both integral timescale (1 / integral |C| dtau up to first drop below 0.1)
    and exponential fit over 0.2 <= |C| <= 0.9.
    """
    tau = ac_df["tau"].values
    out = {}
    for b, name in [(0, "kf_fast"), (1, "kf_slow"), (2, "hi_fast"), (3, "lo_3d")]:
        c_abs = np.hypot(ac_df[f"C{b}_re"].values, ac_df[f"C{b}_im"].values)
        if c_abs[0] <= 0:
            out[name] = {"gamma_exp": np.nan, "gamma_int": np.nan}
            continue
        c_abs = c_abs / c_abs[0]
        # Integral decorrelation time up to first time c_abs < 0.05 (or end)
        below = np.where(c_abs < 0.05)[0]
        iend = int(below[0]) + 1 if len(below) > 0 else len(c_abs)
        iend = max(iend, 2)
        tau_c = float(np.trapezoid(c_abs[:iend], tau[:iend]))
        # Add exponential tail correction if not decayed to 0
        if c_abs[iend - 1] > 0.05 and tau[iend - 1] > 0:
            rate_est = -math.log(max(c_abs[iend - 1], 1e-6)) / tau[iend - 1]
            if rate_est > 0:
                tau_c += c_abs[iend - 1] / rate_est
        gamma_int = 1.0 / tau_c if tau_c > 0 else np.nan

        # Exponential fit on 0.25 <= c_abs <= 0.85 (before first dip below 0.25)
        dip = np.where(c_abs < 0.25)[0]
        i_hi = int(dip[0]) if len(dip) > 0 else len(c_abs)
        mask = (np.arange(len(c_abs)) > 0) & (np.arange(len(c_abs)) < i_hi) & (c_abs > 0.1) & (c_abs < 0.95)
        if np.sum(mask) >= 2:
            slope = np.polyfit(tau[mask], np.log(c_abs[mask]), 1)[0]
            gamma_exp = float(-slope)
        else:
            gamma_exp = gamma_int
        out[name] = {"gamma_exp": float(gamma_exp), "gamma_int": float(gamma_int)}
    return out


def analyze_single_run(outdir, Omega, nu, nu4=0.0, eps_f=0.5, kf=7.0, damp_type="hypo",
                       alpha_ls=4.0, hypo_p=2, kd_ls=2.5, run_theory=True):
    sb = pd.read_csv(os.path.join(outdir, "spectra_budget.csv"))
    td = pd.read_csv(os.path.join(outdir, "triads_detuning.csv"))
    sn = pd.read_csv(os.path.join(outdir, "triad_snapshots.csv"))
    ts = pd.read_csv(os.path.join(outdir, "timeseries.csv"))
    s3 = pd.read_csv(os.path.join(outdir, "spec3d_kpkz.csv"))
    ac_path = os.path.join(outdir, "autocorr.csv")
    ac = pd.read_csv(ac_path) if os.path.exists(ac_path) else None

    kmax = int(sb["k"].max())
    two_Omega = 2.0 * Omega
    w_nl_f = (eps_f * kf * kf) ** (1.0 / 3.0)
    Ro_eps = w_nl_f / two_Omega if Omega > 0 else float("inf")

    # Stationary window from triad_snapshots
    t_stat0 = sn["t"].iloc[0] if len(sn) > 0 else ts["t"].iloc[len(ts) // 2]
    ts_st = ts[ts["t"] >= t_stat0]

    E3D = float(ts_st["E_3D"].mean())
    E2Dh = float(ts_st["E_2Dh"].mean())
    E2Dv = float(ts_st["E_2Dv"].mean())
    Ek1 = float(ts_st["E_k1"].mean())
    Z2Dh = float(ts_st["Z_2Dh"].mean())
    eps_real = float(ts_st["eps_inj"].mean())
    D_visc_3D = float(ts_st["D_visc_3D"].mean())
    D_visc_2Dh = float(ts_st["D_visc_2Dh"].mean())
    D_ls_2Dh = float(ts_st["D_ls_2Dh"].mean())
    D_2Dh_tot = D_visc_2Dh + D_ls_2Dh

    u_rms_3D = math.sqrt(2.0 * E3D)
    u_rms_2Dh = math.sqrt(2.0 * E2Dh)
    S_2D = math.sqrt(2.0 * Z2Dh)  # rms 2D vorticity / shear rate sqrt(<|omega_2D|^2>)
    Ro_u = u_rms_3D * kf / two_Omega if Omega > 0 else float("inf")
    Re_f = u_rms_3D / (nu * kf) if nu > 0 else float("inf")
    k_eta = (eps_real / (nu ** 3)) ** 0.25 if nu > 0 else float("inf")

    # Exact 2D horizontal budget from shell spectra
    T3D2D_tot = float(sb["T3D2D_dir"].sum())
    T_hom_tot = float(sb["T_hom"].sum())
    T_het_tot = float(sb["T_het"].sum())
    T_nl_hom = float(sb["T_nl_hom"].sum())
    T_nl_het = float(sb["T_nl_het"].sum())
    T_mid_hom = float(sb["T_mid_hom"].sum())
    T_mid_het = float(sb["T_mid_het"].sum())
    T_loc_hom = float(sb["T_loc_hom"].sum())
    T_loc_het = float(sb["T_loc_het"].sum())
    D2Dh_spec = float((sb["Dvisc_2Dh"] + sb["Dls_2Dh"]).sum())
    budget_res = abs(T3D2D_tot - D2Dh_spec) / (abs(D2Dh_spec) + 1e-30)
    # Finite-window exact energy balance check: (E_2Dh(t_end)-E_2Dh(t_start))/(t_end-t_start) vs (T_3D2D - D_2Dh)
    if len(sn) >= 2:
        dE_dt_win = float((sn["E_2Dh"].iloc[-1] - sn["E_2Dh"].iloc[0]) / max(sn["t"].iloc[-1] - sn["t"].iloc[0], 1e-12))
    else:
        dE_dt_win = 0.0
    budget_res_exact = abs(dE_dt_win - (T3D2D_tot - D2Dh_spec)) / (abs(T3D2D_tot) + 1e-30)

    # Inverse-cascade flux Pi_{2D->2D,h}(k) in k < kf
    inv_rows = sb[sb["k"] < kf - 0.5]
    Pi_inv_peak = float(inv_rows["Pi2D2D_h"].min()) if len(inv_rows) > 0 else 0.0  # negative = upscale!
    Pi_inv_k_peak = int(inv_rows.loc[inv_rows["Pi2D2D_h"].idxmin(), "k"]) if len(inv_rows) > 0 else 0
    T3D2D_inv_range = float(inv_rows["T3D2D_dir"].sum())
    T3D2D_hi_range = float(sb[sb["k"] >= kf - 0.5]["T3D2D_dir"].sum())

    # Cumulative detuning curve
    dw_u = td["dw_upper"].values
    dw_r = td["dw_over_2Omega"].values
    cum_hom = np.cumsum(td["T_hom"].values)
    cum_het = np.cumsum(td["T_het"].values)
    cum_tot = np.cumsum(td["T_tot"].values)
    cum_frac = cum_tot / (T3D2D_tot + 1e-30)
    cum_hom_frac = cum_hom / (T_hom_tot + 1e-30)

    # Interpolate characteristic detuning bandwidths dw_50, dw_80, dw_90 (where cum_tot reaches 50%, 80%, 90% of T3D2D_tot)
    def find_dw_q(frac_arr, q):
        idx = np.where(frac_arr >= q)[0]
        if len(idx) == 0:
            return float(dw_u[-1])
        i = int(idx[0])
        if i == 0:
            return 0.0
        f0, f1 = frac_arr[i - 1], frac_arr[i]
        if f1 == f0:
            return float(dw_u[i])
        t = (q - f0) / (f1 - f0)
        return float(dw_u[i - 1] + t * (dw_u[i] - dw_u[i - 1]))

    dw_50 = find_dw_q(cum_frac, 0.50)
    dw_80 = find_dw_q(cum_frac, 0.80)
    dw_90 = find_dw_q(cum_frac, 0.90)
    dw_50_hom = find_dw_q(cum_hom_frac, 0.50)
    dw_80_hom = find_dw_q(cum_hom_frac, 0.80)

    # Extract Gamma_DNS from autocorrelation
    gammas = extract_gamma_dns(ac) if ac is not None else {}
    gamma_kf_fast = gammas.get("kf_fast", {}).get("gamma_int", w_nl_f)
    gamma_kf_slow = gammas.get("kf_slow", {}).get("gamma_int", w_nl_f)

    # Evaluate cumulative fraction at physical thresholds: dw <= Gamma_DNS, 2*Gamma_DNS, 3*Gamma_DNS, w_nl_f, 2*w_nl_f, S_2D
    def frac_at_dw(thresh):
        mask = dw_u <= thresh
        return float(td.loc[mask, "T_tot"].sum() / (T3D2D_tot + 1e-30))

    def hom_at_dw(thresh):
        mask = dw_u <= thresh
        return float(td.loc[mask, "T_hom"].sum() / (T3D2D_tot + 1e-30))

    # Block-averaged standard errors from snapshots
    T_se = block_stderr(sn["T_3D2D_tot"].values)
    f_hom = T_hom_tot / (T3D2D_tot + 1e-30)
    f_het = T_het_tot / (T3D2D_tot + 1e-30)
    f_hom_se = ratio_block_stderr(sn["T_hom_tot"].values, sn["T_3D2D_tot"].values)
    f_nonloc = (T_nl_hom + T_nl_het) / (T3D2D_tot + 1e-30)
    f_nonloc_se = ratio_block_stderr(sn["T_nonloc_tot"].values, sn["T_3D2D_tot"].values)
    f_nr005 = float(sn["T_nr_005"].mean() / (sn["T_3D2D_tot"].mean() + 1e-30))
    f_nr005_se = ratio_block_stderr(sn["T_nr_005"].values, sn["T_3D2D_tot"].values)
    f_nr010 = float(sn["T_nr_010"].mean() / (sn["T_3D2D_tot"].mean() + 1e-30))
    f_nr010_se = ratio_block_stderr(sn["T_nr_010"].values, sn["T_3D2D_tot"].values)
    f_nr020 = float(sn["T_nr_020"].mean() / (sn["T_3D2D_tot"].mean() + 1e-30))
    f_nr020_se = ratio_block_stderr(sn["T_nr_020"].values, sn["T_3D2D_tot"].values)

    res = {
        "outdir": outdir,
        "kmax": kmax,
        "Omega": Omega,
        "nu": nu,
        "damp_type": damp_type,
        "alpha_ls": alpha_ls,
        "Ro_eps": Ro_eps,
        "Ro_u": Ro_u,
        "Re_f": Re_f,
        "kmax_over_keta": kmax / k_eta if k_eta > 0 else 0.0,
        "n_snaps": int(len(sn)),
        "E_3D": E3D,
        "E_2Dh": E2Dh,
        "E_2Dv": E2Dv,
        "E_k1_over_E2Dh": Ek1 / (E2Dh + 1e-30),
        "E_2Dh_over_Etot": E2Dh / (E3D + E2Dh + E2Dv + 1e-30),
        "eps_real": eps_real,
        "w_nl_f": w_nl_f,
        "S_2D": S_2D,
        "Gamma_DNS_kf_fast": gamma_kf_fast,
        "Gamma_DNS_kf_slow": gamma_kf_slow,
        "T_3D2D_tot": T3D2D_tot,
        "T_3D2D_se": T_se,
        "T_3D2D_over_eps": T3D2D_tot / (eps_real + 1e-30),
        "D_2Dh_spec": D2Dh_spec,
        "dE2Dh_dt_win": dE_dt_win,
        "budget_rel_res": budget_res,
        "budget_rel_res_exact": budget_res_exact,
        "D_ls_frac": D_ls_2Dh / (D_2Dh_tot + 1e-30),
        "Pi_2D2D_inv_peak": Pi_inv_peak,
        "Pi_2D2D_k_peak": Pi_inv_k_peak,
        "Pi_inv_over_T3D2D": -Pi_inv_peak / (T3D2D_tot + 1e-30),
        "T3D2D_frac_k_lt_kf": T3D2D_inv_range / (T3D2D_tot + 1e-30),
        "f_hom": f_hom,
        "f_hom_se": f_hom_se,
        "f_het": f_het,
        "f_nonloc": f_nonloc,
        "f_nonloc_se": f_nonloc_se,
        "f_mid": (T_mid_hom + T_mid_het) / (T3D2D_tot + 1e-30),
        "f_loc": (T_loc_hom + T_loc_het) / (T3D2D_tot + 1e-30),
        "f_nr_dw_005_2Om": f_nr005,
        "f_nr_dw_005_se": f_nr005_se,
        "f_nr_dw_010_2Om": f_nr010,
        "f_nr_dw_010_se": f_nr010_se,
        "f_nr_dw_020_2Om": f_nr020,
        "f_nr_dw_020_se": f_nr020_se,
        "f_nr_1GammaDNS": frac_at_dw(gamma_kf_fast),
        "f_nr_2GammaDNS": frac_at_dw(2.0 * gamma_kf_fast),
        "f_nr_3GammaDNS": frac_at_dw(3.0 * gamma_kf_fast),
        "f_nr_1wnlf": frac_at_dw(w_nl_f),
        "f_nr_2wnlf": frac_at_dw(2.0 * w_nl_f),
        "f_nr_3wnlf": frac_at_dw(3.0 * w_nl_f),
        "dw_50": dw_50,
        "dw_80": dw_80,
        "dw_90": dw_90,
        "dw_50_over_2Om": dw_50 / two_Omega if two_Omega > 0 else 0.0,
        "dw_80_over_2Om": dw_80 / two_Omega if two_Omega > 0 else 0.0,
        "dw_50_over_GammaDNS": dw_50 / gamma_kf_fast if gamma_kf_fast > 0 else 0.0,
        "dw_80_over_GammaDNS": dw_80 / gamma_kf_fast if gamma_kf_fast > 0 else 0.0,
        "dw_50_hom": dw_50_hom,
        "dw_80_hom": dw_80_hom,
        "max_exact_res": float(sn["T_exact_res"].max()),
        "max_shell_err": float(sn["max_shell_err"].max()),
    }

    # --- Evaluate Analytical Broadened Wave-Kinetic Theory on Exact DNS Spectra ---
    if run_theory:
        K = kmax + 1
        # Count 2D modes per integer shell k_perp to get exact modal energy E_h(k) = E2Dh_k / N_modes(k)
        n2d_shell = np.zeros(K)
        for kx in range(-kmax, kmax + 1):
            for ky in range(-kmax, kmax + 1):
                kp2 = kx * kx + ky * ky
                if 0 < kp2 <= kmax * kmax:
                    kb = int(round(math.sqrt(kp2)))
                    if kb <= kmax:
                        n2d_shell[kb] += 1.0
        E2d_modal = np.zeros(K)
        for _, row in sb.iterrows():
            kb = int(row["k"])
            if kb <= kmax and n2d_shell[kb] > 0:
                E2d_modal[kb] = row["E2Dh"] / n2d_shell[kb]

        E3d_modal = np.zeros((K, K))
        for _, row in s3.iterrows():
            kp = int(row["kp"])
            kz = int(row["kz"])
            if kp <= kmax and kz <= kmax:
                E3d_modal[kp, kz] = 0.5 * (row["E_plus_modal"] + row["E_minus_modal"])

        # Model 1: Directly measured DNS decorrelation rate Gamma_DNS (ZERO free parameters!)
        # For 2D modes: viscous + LS damping + 2D eddy rate S_2D(k)
        # For 3D modes: measured Gamma_DNS_kf_fast (or viscous + eddy broadening)
        E_tot_k = np.zeros(K)
        for _, row in sb.iterrows():
            kb = int(row["k"])
            if kb <= kmax:
                E_tot_k[kb] = row["E3D"] + row["E2Dh"] + row["E2Dv"]

        # Standard EDQNM eddy-damping rate eta_p = nu*p^2 + lambda_ed * sqrt(sum_{q<=p} q^2 E(q))
        def run_kin_model(lam_ed, use_gamma_dns=False):
            g2d = np.zeros(K)
            g3d = np.zeros((K, K))
            k2E_cum = np.cumsum(np.arange(K) ** 2 * E_tot_k)
            for k in range(1, K):
                d_ls = 0.0
                if damp_type == "hypo":
                    d_ls = alpha_ls * (k ** (-2 * hypo_p))
                elif damp_type == "ekman":
                    d_ls = alpha_ls
                elif damp_type == "ekman_lowk" and k <= kd_ls:
                    d_ls = alpha_ls
                dv_k = nu * k * k + nu4 * (k ** 8)
                if use_gamma_dns:
                    g2d[k] = dv_k + d_ls + 0.5 * S_2D * min(1.0, k / kf)
                else:
                    g2d[k] = dv_k + d_ls + lam_ed * math.sqrt(max(k2E_cum[k], 0.0))
            for kp in range(0, K):
                for kz in range(1, K):
                    p2 = kp * kp + kz * kz
                    pb = min(int(round(math.sqrt(p2))), kmax)
                    dv_p = nu * p2 + nu4 * (p2 ** 4)
                    if use_gamma_dns:
                        g3d[kp, kz] = gamma_kf_fast + max(0.0, dv_p - (nu * kf * kf + nu4 * (kf ** 8)))
                    else:
                        g3d[kp, kz] = dv_p + lam_ed * math.sqrt(max(k2E_cum[pb], 0.0))
            ts_h, ti_h, ts_e, ti_e = eval_broadened_kinetic(kmax, Omega, E2d_modal, E3d_modal, g2d, g3d)
            tot_h = ts_h + ti_h
            tot_e = ts_e + ti_e
            tot = tot_h + tot_e
            T_th = float(tot.sum())
            cum_th = np.cumsum(tot.sum(axis=0)) / (T_th + 1e-30)
            return {
                "T_th_tot": T_th,
                "T_th_over_DNS": T_th / (T3D2D_tot + 1e-30),
                "T_spont_hom": float(ts_h.sum()),
                "T_ind_hom": float(ti_h.sum()),
                "T_spont_het": float(ts_e.sum()),
                "T_ind_het": float(ti_e.sum()),
                "T_th_hom": float(tot_h.sum()),
                "T_th_het": float(tot_e.sum()),
                "f_th_hom": float(tot_h.sum() / (T_th + 1e-30)),
                "f_th_spont": float((ts_h.sum() + ts_e.sum()) / (T_th + 1e-30)),
                "dw_50_th": find_dw_q(cum_th, 0.50),
                "dw_80_th": find_dw_q(cum_th, 0.80),
                "f_nr_1GammaDNS_th": float(tot[:, dw_u <= gamma_kf_fast].sum() / (T_th + 1e-30)),
                "f_nr_2GammaDNS_th": float(tot[:, dw_u <= 2.0 * gamma_kf_fast].sum() / (T_th + 1e-30)),
                "T_k_tot": tot.sum(axis=1).tolist(),
                "T_k_spont": (ts_h + ts_e).sum(axis=1).tolist(),
                "T_k_ind_hom": ti_h.sum(axis=1).tolist(),
                "T_k_ind_het": ti_e.sum(axis=1).tolist(),
                "cum_dw_th": cum_th.tolist(),
            }

        res["theory_GammaDNS"] = run_kin_model(0.0, use_gamma_dns=True)
        res["theory_EDQNM_036"] = run_kin_model(0.36, use_gamma_dns=False)

    return res


if __name__ == "__main__":
    # Inspect the 4 pilot runs if invoked with 'pilot'
    if len(sys.argv) > 1 and sys.argv[1] == "pilot":
        pilots = [
            (".tmp/PC-008281/pilot_hypo", 10.0, 0.008, "hypo", 1.0),
            (".tmp/PC-008281/pilot_ekman", 10.0, 0.008, "ekman", 0.3),
            (".tmp/PC-008281/pilot_om25", 25.0, 0.008, "hypo", 1.0),
            (".tmp/PC-008281/pilot_cond", 10.0, 0.008, "none", 0.0),
        ]
        for d, om, nu, dt, al in pilots:
            if not os.path.exists(os.path.join(d, "spectra_budget.csv")):
                continue
            r = analyze_single_run(d, om, nu, damp_type=dt, alpha_ls=al, run_theory=True)
            th = r["theory_GammaDNS"]
            th2 = r["theory_EDQNM_036"]
            print(f"\n=== {os.path.basename(d)} (Omega={om}, Ro_eps={r['Ro_eps']:.4f}, damp={dt}({al})) ===")
            print(f"  Re_f={r['Re_f']:.2f}, kmax/keta={r['kmax_over_keta']:.2f}, E3D={r['E_3D']:.4f}, E2Dh={r['E_2Dh']:.4f}, "
                  f"Ek1/E2Dh={r['E_k1_over_E2Dh']:.3f}, E2Dh/Etot={r['E_2Dh_over_Etot']:.3f}")
            print(f"  T3D2D={r['T_3D2D_tot']:.4e} +- {r['T_3D2D_se']:.2e} ({100*r['T_3D2D_over_eps']:.1f}% of eps), "
                  f"D2Dh={r['D_2Dh_spec']:.4e}, budget_res={r['budget_rel_res']:.3e}")
            print(f"  Pi_2D2D_inv_peak={r['Pi_2D2D_inv_peak']:.4e} at k={r['Pi_2D2D_k_peak']} "
                  f"({100*r['Pi_inv_over_T3D2D']:.1f}% of T3D2D), T3D2D(k<kf)={100*r['T3D2D_frac_k_lt_kf']:.1f}%")
            print(f"  Chirality: f_hom={r['f_hom']:.3f} +- {r['f_hom_se']:.3f}, f_het={r['f_het']:.3f}")
            print(f"  Locality:  nonloc={r['f_nonloc']:.3f} +- {r['f_nonloc_se']:.3f}, mid={r['f_mid']:.3f}, loc={r['f_loc']:.3f}")
            print(f"  Rates: w_nl_f={r['w_nl_f']:.3f}, S_2D={r['S_2D']:.3f}, Gamma_DNS(fast)={r['Gamma_DNS_kf_fast']:.3f}, Gamma_DNS(slow)={r['Gamma_DNS_kf_slow']:.3f}")
            print(f"  Detuning DNS: dw_50={r['dw_50']:.3f} ({r['dw_50_over_2Om']:.4f}*2Om, {r['dw_50_over_GammaDNS']:.2f}*G_DNS), "
                  f"dw_80={r['dw_80']:.3f} ({r['dw_80_over_2Om']:.4f}*2Om, {r['dw_80_over_GammaDNS']:.2f}*G_DNS)")
            print(f"  Near-res frac: <=1*G_DNS: {r['f_nr_1GammaDNS']:.3f}, <=2*G_DNS: {r['f_nr_2GammaDNS']:.3f}, <=3*G_DNS: {r['f_nr_3GammaDNS']:.3f} | "
                  f"<=0.05*2Om: {r['f_nr_dw_005_2Om']:.3f}+-{r['f_nr_dw_005_se']:.3f}, <=0.1*2Om: {r['f_nr_dw_010_2Om']:.3f}+-{r['f_nr_dw_010_se']:.3f}, <=0.2*2Om: {r['f_nr_dw_020_2Om']:.3f}+-{r['f_nr_dw_020_se']:.3f}")
            print(f"  Theory(Gamma_DNS): T_th/T_DNS={th['T_th_over_DNS']:.3f}, f_hom={th['f_th_hom']:.3f}, f_spont={th['f_th_spont']:.3f}, "
                  f"T_spont_hom={th['T_spont_hom']:+.3e}, T_ind_hom={th['T_ind_hom']:+.3e}, T_spont_het={th['T_spont_het']:+.3e}, T_ind_het={th['T_ind_het']:+.3e}, "
                  f"dw_50_th={th['dw_50_th']:.3f}, dw_80_th={th['dw_80_th']:.3f}")
            print(f"  Theory(EDQNM .36): T_th/T_DNS={th2['T_th_over_DNS']:.3f}, f_hom={th2['f_th_hom']:.3f}, f_spont={th2['f_th_spont']:.3f}, "
                  f"dw_50_th={th2['dw_50_th']:.3f}, dw_80_th={th2['dw_80_th']:.3f}")
