#!/usr/bin/env python3
"""
Full quantitative analysis for PC-013896:
  - Parses all 3D+t lattice SU(3) Bodeker-EFT, overdamped, and Hamiltonian runs
  - Computes weighted diffusive-plateau rates, O(a)-corrected rates (Moore 1011.1167
    & hep-lat/9709053: 1/a_corr = 1/a_bare - 0.10232 * Nc g^2 T)
  - Fits the universal Bodeker-EFT crossover curve F(sigma_tilde) = Gamma_S / (alpha_s^4 T^4)
    with both kappa_ovd fixed to Moore-Tassler (132/27 = 4.889) and free (cross-check!)
  - Evaluates the physical N_f=0, N_f=2+1, and SM N_f=2+1+1(+b+t) bridge rates and
    exact N_f correction factors across T = 0.5..1e12 GeV with mu in [pi T, 4 pi T] bands
  - Tests 2308.01287 Table II, ans_log, ans_pow, and 2210.05507 Table I quantitatively.
"""
import csv
import json
import math
import re
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit

sys.path.insert(0, str(Path(__file__).resolve().parent))
import running_and_matching as rm

# 2308.01287 Table II: physical Nf=2+1 continuum Gamma_S/T^4
DATA_2308 = [
    (0.230, 0.310, 0.080),
    (0.300, 0.165, 0.040),
    (0.365, 0.115, 0.030),
    (0.430, 0.065, 0.020),
    (0.570, 0.045, 0.012),
]

# 2210.05507 Table I: pure-gauge Nf=0 continuum Gamma_S/T^4 (Tc = 287.4 MeV)
TC_PURE = 0.2874
DATA_2210 = [
    (1.3 * TC_PURE, 0.061, 0.002),
    (2.0 * TC_PURE, 0.029, 0.002),
    (3.0 * TC_PURE, 0.016, 0.001),
    (4.0 * TC_PURE, 0.0115, 0.0006),
    (5.0 * TC_PURE, 0.0080, 0.0003),
    (7.0 * TC_PURE, 0.0069, 0.0007),
    (10.0 * TC_PURE, 0.0043, 0.0002),
    (20.0 * TC_PURE, 0.0027, 0.0003),
]

# 1011.1167 Table I (overdamped SU(3) Gamma_L/alpha_s^5) & Table III (Hamiltonian SU(3))
DATA_MT_OVD = {
    2.00: (233.2, 8.4),
    1.72: (206.4, 3.2),
    1.50: (193.4, 4.0),
    1.20: (195.8, 6.0),
    1.00: (184.8, 6.0),
    0.80: (182.4, 6.0),
    0.75: (185.2, 6.8),
    0.60: (193.6, 7.6),
}
DATA_MT_HAM = {
    2.40: (17.28, 0.30),
    2.00: (14.06, 0.20),
    1.72: (12.60, 0.27),
    1.50: (11.45, 0.26),
    1.20: (10.41, 0.22),
    1.00: (9.18, 0.23),
    0.75: (8.51, 0.16),
    0.60: (7.81, 0.20),
}

C_OA_SU3 = 0.10232  # Moore 1011.1167 eq. (orderA2) / hep-lat/9709053
C_TAU_SU3 = 0.06301 # Moore hep-ph/9810313 eq. (the_result) evaluated for N=3
KAPPA_OVD_MT = 132.0 / 27.0  # 4.88889 +/- 0.14815 (from 132 +/- 4 in 1011.1167)
KAPPA_OVD_MT_ERR = 4.0 / 27.0


def load_anc(path: Path):
    arr = np.loadtxt(path, comments="#")
    return arr[:, 0] / 1000.0, arr[:, 1], arr[:, 2]


def parse_lattice_logs(run_dir: Path):
    results = []
    if not run_dir.exists():
        return results
    for p in sorted(run_dir.glob("*.log")):
        txt = p.read_text(errors="replace")
        m_hdr = re.search(
            r"# mode=(\w+) Ns=(\d+) a_g2T=([0-9.eE+-]+) a_Ncg2T=([0-9.eE+-]+) .*?"
            r"sigma_a=([0-9.eE+-]+) dt=([0-9.eE+-]+) t_H=([0-9.eE+-]+) "
            r"tau_cool=([0-9.eE+-]+) dt_meas=([0-9.eE+-]+) t_meas=([0-9.eE+-]+) n_confs=(\d+)",
            txt,
        )
        m_obs = re.search(
            r"# <E\^2>/\(a_g2T\)=([0-9.eE+-]+) <plaq_action>=([0-9.eE+-]+) .*? rms_frac_end=([0-9.eE+-]+)",
            txt,
        )
        m_end = re.search(
            r"# END_TO_END: dt_tot=([0-9.eE+-]+) <Q\^2>=([0-9.eE+-]+)\+/-([0-9.eE+-]+) "
            r"Gamma/\(g2T\)\^p=([0-9.eE+-]+)\+/-([0-9.eE+-]+) Gamma/\(alpha\^p\)=([0-9.eE+-]+)\+/-([0-9.eE+-]+)",
            txt,
        )
        if not (m_hdr and m_obs and m_end):
            continue
        m_cal = re.search(r"cal_step_rms_frac=([0-9.eE+-]+)", txt)
        m_tim = re.search(r"ms_evol_per_step=([0-9.eE+-]+) ms_cool_per_snap=([0-9.eE+-]+)", txt)
        lags = []
        for lm in re.finditer(
            r"^\s+(\d+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+"
            r"([0-9.eE+-]+)\s+\+/-\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+\+/-\s+([0-9.eE+-]+)",
            txt,
            re.M,
        ):
            lags.append({
                "lag": int(lm.group(1)),
                "dt_lag": float(lm.group(2)),
                "msd": float(lm.group(3)),
                "msd_err": float(lm.group(4)),
                "gamma_g2T": float(lm.group(5)),
                "gamma_g2T_err": float(lm.group(6)),
                "gamma_alpha": float(lm.group(7)),
                "gamma_alpha_err": float(lm.group(8)),
            })
        mode = m_hdr.group(1)
        Ns = int(m_hdr.group(2))
        a_g2T = float(m_hdr.group(3))
        aN = float(m_hdr.group(4))
        sigma_a = float(m_hdr.group(5))
        p_exp = 5 if mode == "overdamped" else 4
        fac_oa = (1.0 - C_OA_SU3 * aN) ** p_exp if (1.0 - C_OA_SU3 * aN) > 0 else float("nan")
        fac_tau = ((1.0 - C_OA_SU3 * aN) ** 3 / (1.0 - C_TAU_SU3 * aN)) if (mode == "overdamped" and aN < 9.0) else fac_oa

        # Pick diffusive plateau estimator: weighted fit to MSD = c0 + D * dt over dt_lag >= 4 (or >= 2 if short)
        # Convert D directly via scaling factor from lags table
        plat = [lg for lg in lags if lg["dt_lag"] >= 4.0 and lg["dt_lag"] <= 0.75 * float(m_hdr.group(10)) and lg["msd_err"] > 0]
        if len(plat) < 2:
            plat = [lg for lg in lags if lg["dt_lag"] >= 2.0 and lg["msd_err"] > 0]
        # Primary estimator: lag closest to dt_lag ~ 8 (or ~0.4 * t_meas), where finite-t0 UV offset is negligible & error is tight
        target_lag = min(16.0, max(4.0, 0.45 * float(m_hdr.group(10))))
        best = min(lags, key=lambda lg: abs(lg["dt_lag"] - target_lag))
        g_bare = best["gamma_alpha"]
        e_bare = best["gamma_alpha_err"]
        # Linear slope cross-check (unweighted/WLS on MSD = c0 + D*dt)
        slope_bare, slope_err, c0_val = float("nan"), float("nan"), float("nan")
        if len(plat) >= 2:
            # Conversion ratio alpha_val / (msd / dt)
            conv = best["gamma_alpha"] * best["dt_lag"] / max(best["msd"], 1e-30)
            xs = np.array([lg["dt_lag"] for lg in plat])
            ys = np.array([lg["msd"] for lg in plat])
            ws = 1.0 / np.array([lg["msd_err"] for lg in plat]) ** 2
            S = np.sum(ws)
            Sx = np.sum(ws * xs)
            Sy = np.sum(ws * ys)
            Sxx = np.sum(ws * xs * xs)
            Sxy = np.sum(ws * xs * ys)
            det = S * Sxx - Sx * Sx
            if det > 0:
                D = (S * Sxy - Sx * Sy) / det
                c0_val = (Sxx * Sy - Sx * Sxy) / det
                D_err = math.sqrt(S / det)
                slope_bare = D * conv
                slope_err = D_err * conv

        results.append({
            "file": p.name,
            "mode": mode,
            "Ns": Ns,
            "a_g2T": a_g2T,
            "a_Ncg2T": aN,
            "L_Ncg2T": Ns * aN,
            "sigma_a": sigma_a,
            "sigma_tilde": sigma_a / aN if mode == "bodeker" else (0.0 if mode == "hamiltonian" else float("inf")),
            "dt": float(m_hdr.group(6)),
            "t_H": float(m_hdr.group(7)),
            "tau_cool": float(m_hdr.group(8)),
            "dt_meas": float(m_hdr.group(9)),
            "t_meas": float(m_hdr.group(10)),
            "n_confs": int(m_hdr.group(11)),
            "E2_norm": float(m_obs.group(1)),
            "plaq": float(m_obs.group(2)),
            "rms_frac": float(m_obs.group(3)),
            "cal_rms_frac": float(m_cal.group(1)) if m_cal else None,
            "ms_evol": float(m_tim.group(1)) if m_tim else None,
            "ms_cool": float(m_tim.group(2)) if m_tim else None,
            "plateau_dt_lag": best["dt_lag"],
            "gamma_bare": g_bare,
            "gamma_bare_err": e_bare,
            "gamma_oa": g_bare * fac_oa,
            "gamma_oa_err": e_bare * fac_oa,
            "gamma_tau_oa": g_bare * fac_tau,
            "slope_oa": slope_bare * fac_oa if not math.isnan(slope_bare) else None,
            "slope_oa_err": slope_err * fac_oa if not math.isnan(slope_err) else None,
            "c0_offset": c0_val if not math.isnan(c0_val) else None,
            "end_gamma_bare": float(m_end.group(6)),
            "end_gamma_bare_err": float(m_end.group(7)),
            "end_gamma_oa": float(m_end.group(6)) * fac_oa,
            "end_gamma_oa_err": float(m_end.group(7)) * fac_oa,
            "fac_oa": fac_oa,
            "lags": lags,
        })
    return results


def f_pade_fixed(st, G0, p):
    return (G0 ** (-p) + (st / KAPPA_OVD_MT) ** p) ** (-1.0 / p)


def f_pade_free(st, G0, k_ovd, p):
    return (G0 ** (-p) + (st / k_ovd) ** p) ** (-1.0 / p)


def f_pade_p2(st, G0):
    return 1.0 / np.sqrt(G0 ** (-2) + (st / KAPPA_OVD_MT) ** 2)


def main():
    root = Path(__file__).resolve().parents[2]
    out_dir = Path(__file__).resolve().parent
    anc_log = root / ".tmp/triage/anc/sphaleron_rate_2p1QCD_vs_T_ans_log.dat"
    anc_pow = root / ".tmp/triage/anc/sphaleron_rate_2p1QCD_vs_T_ans_pow.dat"
    T_log, v_log, e_log = load_anc(anc_log)
    T_pow, v_pow, e_pow = load_anc(anc_pow)

    def interp_anc(T_arr, v_arr, e_arr, T):
        i = int(np.argmin(np.abs(T_arr - T)))
        return float(v_arr[i]), float(e_arr[i])

    # 1. Parse lattice runs & export CSV
    run_dir = root / ".tmp/PC-013896/runs"
    lat_runs = parse_lattice_logs(run_dir)
    csv_cols = [
        "file", "mode", "Ns", "a_g2T", "a_Ncg2T", "L_Ncg2T", "sigma_a", "sigma_tilde",
        "dt", "t_H", "tau_cool", "t_meas", "n_confs", "E2_norm", "plaq", "rms_frac",
        "cal_rms_frac", "plateau_dt_lag", "gamma_bare", "gamma_bare_err",
        "gamma_oa", "gamma_oa_err", "slope_oa", "slope_oa_err", "end_gamma_oa", "fac_oa"
    ]
    with open(out_dir / "lattice_runs_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=csv_cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(lat_runs)

    # 2. Aggregate well-controlled Bodeker runs (aN <= 2.0, L_Ncg2T >= 16, exclude pilot/vol/dt/cal dupes?
    #    No, combine independent statistical samples by sigma_tilde bin cleanly via inverse variance!)
    fit_runs = [
        r for r in lat_runs
        if r["mode"] == "bodeker"
        and r["a_Ncg2T"] <= 2.01
        and r["L_Ncg2T"] >= 15.9
        and not r["file"].startswith("conv_")
        and not math.isnan(r["gamma_oa"])
        and r["gamma_oa_err"] > 0
    ]
    # Also include Hamiltonian aN=1.0 (mt_ham_a1.0_N18) as sigma_tilde=0 check (separately printed)
    print(f"=== PARSED {len(lat_runs)} TOTAL RUNS; {len(fit_runs)} CONTINUUM-CONTROLLED BODEKER RUNS (aN<=2.0, LNcg2T>=16) ===")
    for r in fit_runs:
        print(f"  {r['file']:30s} N={r['Ns']:2d} aN={r['a_Ncg2T']:4.2f} sig~={r['sigma_tilde']:5.3f} "
              f"oa={r['gamma_oa']:5.2f}+/-{r['gamma_oa_err']:4.2f} (slope={r['slope_oa'] if r['slope_oa'] else float('nan'):5.2f}) "
              f"MT={KAPPA_OVD_MT/r['sigma_tilde']:5.2f}")

    # Combine same sigma_tilde (within 0.01) for clean table
    bins = {}
    for r in fit_runs:
        k = round(r["sigma_tilde"], 2)
        bins.setdefault(k, []).append(r)
    comb_pts = []
    print("\n=== COMBINED UNIVERSAL BODEKER-EFT CURVE F(sigma_tilde) = Gamma_S / (alpha_s^4 T^4) ===")
    for k in sorted(bins):
        rs = bins[k]
        ws = np.array([1.0 / r["gamma_oa_err"] ** 2 for r in rs])
        vs = np.array([r["gamma_oa"] for r in rs])
        mean = float(np.sum(ws * vs) / np.sum(ws))
        err = float(1.0 / math.sqrt(np.sum(ws)))
        mt_val = KAPPA_OVD_MT / k
        comb_pts.append({"sigma_tilde": k, "F": mean, "F_err": err, "MT_ovd": mt_val, "ratio_to_MT": mean / mt_val, "n_runs": len(rs)})
        print(f"  sig~={k:5.2f} (n={len(rs)}): F = {mean:5.2f} +/- {err:4.2f}  |  MT_ovd = {mt_val:6.2f}  |  F/MT = {mean/mt_val:.3f}")

    # Fit universal crossover curve to ALL individual fit_runs (avoiding binning bias!)
    xs = np.array([r["sigma_tilde"] for r in fit_runs])
    ys = np.array([r["gamma_oa"] for r in fit_runs])
    es = np.array([r["gamma_oa_err"] for r in fit_runs])

    # Fit 1: p=2 fixed, kappa_ovd fixed to MT (132/27) -> 1 parameter G0
    popt_p2, pcov_p2 = curve_fit(f_pade_p2, xs, ys, sigma=es, absolute_sigma=True, p0=[7.5])
    G0_p2 = float(popt_p2[0])
    G0_p2_err = float(math.sqrt(pcov_p2[0, 0]))
    chi2_p2 = float(np.sum(((ys - f_pade_p2(xs, G0_p2)) / es) ** 2))
    dof_p2 = len(xs) - 1

    # Fit 2: G0 and p free, kappa_ovd fixed to MT (132/27)
    popt_2, pcov_2 = curve_fit(f_pade_fixed, xs, ys, sigma=es, absolute_sigma=True, p0=[7.5, 2.0], bounds=([3.0, 0.5], [20.0, 8.0]))
    G0_2, p_2 = float(popt_2[0]), float(popt_2[1])
    G0_2_err, p_2_err = float(math.sqrt(pcov_2[0, 0])), float(math.sqrt(pcov_2[1, 1]))
    chi2_2 = float(np.sum(((ys - f_pade_fixed(xs, G0_2, p_2)) / es) ** 2))
    dof_2 = len(xs) - 2

    # Fit 3: G0, kappa_ovd free, p=2 (independent check of Moore-Tassler 4.889!)
    def f_p2_freek(st, G0, ko):
        return 1.0 / np.sqrt(G0 ** (-2) + (st / ko) ** 2)
    popt_3, pcov_3 = curve_fit(f_p2_freek, xs, ys, sigma=es, absolute_sigma=True, p0=[7.5, 4.9], bounds=([3.0, 1.0], [20.0, 15.0]))
    G0_3, ko_3 = float(popt_3[0]), float(popt_3[1])
    G0_3_err, ko_3_err = float(math.sqrt(pcov_3[0, 0])), float(math.sqrt(pcov_3[1, 1]))
    chi2_3 = float(np.sum(((ys - f_p2_freek(xs, G0_3, ko_3)) / es) ** 2))
    dof_3 = len(xs) - 2

    # Fit 4: p=1 (additive resistances 1/F = 1/G0 + sig~/kappa_ovd)
    def f_p1(st, G0):
        return 1.0 / (1.0 / G0 + st / KAPPA_OVD_MT)
    popt_p1, pcov_p1 = curve_fit(f_p1, xs, ys, sigma=es, absolute_sigma=True, p0=[9.0])
    G0_p1 = float(popt_p1[0])
    chi2_p1 = float(np.sum(((ys - f_p1(xs, G0_p1)) / es) ** 2))

    # Also test pure overdamped MT (no inertial turnover)
    chi2_mt_only = float(np.sum(((ys - KAPPA_OVD_MT / xs) / es) ** 2))

    print("\n=== UNIVERSAL CROSSOVER FIT RESULTS (F(sigma_tilde) = [G0^-p + (sig~/kappa_ovd)^p]^(-1/p)) ===")
    print(f"  Pure overdamped MT (4.889/sig~)         : chi2/dof = {chi2_mt_only:.1f}/{len(xs)}")
    print(f"  p=1 (additive), kappa_ovd=4.889 fixed   : G0 = {G0_p1:.2f}, chi2/dof = {chi2_p1:.2f}/{dof_p2}")
    print(f"  p=2 (quadrature), kappa_ovd=4.889 fixed : G0 = {G0_p2:.2f} +/- {G0_p2_err:.2f}, chi2/dof = {chi2_p2:.2f}/{dof_p2} (sig*={KAPPA_OVD_MT/G0_p2:.3f})")
    print(f"  G0, p free, kappa_ovd=4.889 fixed       : G0 = {G0_2:.2f} +/- {G0_2_err:.2f}, p = {p_2:.2f} +/- {p_2_err:.2f}, chi2/dof = {chi2_2:.2f}/{dof_2}")
    print(f"  G0, kappa_ovd free, p=2 (MT check!)     : G0 = {G0_3:.2f} +/- {G0_3_err:.2f}, kappa_ovd = {ko_3:.2f} +/- {ko_3_err:.2f} (MT: {KAPPA_OVD_MT:.2f}+/-{KAPPA_OVD_MT_ERR:.2f}), chi2/dof = {chi2_3:.2f}/{dof_3}")

    # 3. Evaluate full physical-T bridge table for Nf=0, Nf=2+1, SM
    T_key = [0.50, 0.57, 0.60, 0.80, 1.0, 1.15, 2.0, 5.0, 10.0, 100.0, 1e5, 1e10, 1e12]
    print("\n=== FULL BODEKER-EFT BRIDGE RATE Gamma_S/T^4 = alpha_s^4 * F_p2(sigma_tilde) [mu=2piT, band piT..4piT] ===")
    print(f"{'T[GeV]':>8s} | {'2308 log':>13s} | {'2308 pow':>13s} | {'EFT Nf=0':>18s} | {'EFT Nf=2+1':>18s} | {'EFT SM':>18s} | {'2p1/0':>5s} {'SM/0':>5s} | {'MT 2p1/0':>8s} {'MT SM/0':>7s}")
    bridge_rows = []
    for T in T_key:
        vl, el = interp_anc(T_log, v_log, e_log, T) if T <= 10.0 else (None, None)
        vp, ep = interp_anc(T_pow, v_pow, e_pow, T) if T <= 10.0 else (None, None)
        def eval_model(model, mu_m):
            r = rm.compute_row(T, mu_m, model, "NLL_sc", 1)
            F = float(f_pade_p2(r["sigma_over_Ncg2T"], G0_p2))
            G_eft = (r["alpha_s"] ** 4) * F
            # Also LL_AY & 2-loop m_E for central
            r2 = rm.compute_row(T, mu_m, model, "NLL_sc", 2)
            F2 = float(f_pade_p2(r2["sigma_over_Ncg2T"], G0_p2))
            G_eft_2l = (r2["alpha_s"] ** 4) * F2
            return r, G_eft, G_eft_2l, F
        r0c, g0c, g0_2l, F0 = eval_model("Nf0", 2.0)
        r0_4, g0_4, _, _ = eval_model("Nf0", 4.0)
        r0_1, g0_1, _, _ = eval_model("Nf0", 1.0)
        r3c, g3c, g3_2l, F3 = eval_model("Nf2p1", 2.0)
        r3_4, g3_4, _, _ = eval_model("Nf2p1", 4.0)
        r3_1, g3_1, _, _ = eval_model("Nf2p1", 1.0)
        rsc, gsc, gs_2l, Fs = eval_model("SM", 2.0)
        rs_4, gs_4, _, _ = eval_model("SM", 4.0)
        rs_1, gs_1, _, _ = eval_model("SM", 1.0)

        # Fixed-g ratio using EFT curve too!
        g2s = rsc["g2"]
        m0s = math.sqrt(g2s)
        _, sig0s, _, el0s = rm.solve_gamma_and_sigma(T, g2s, m0s, "NLL_sc")
        st0s = sig0s / (3.0 * g2s)
        rat_fg_eft = Fs / float(f_pade_p2(st0s, G0_p2))
        rat_fg_mt = (m0s**2 / rsc["mD_LO_over_T"]**2) * (rsc["eff_log"] / el0s)

        rat30_eft = g3c / g0c
        rats0_eft = gsc / g0c
        rat30_mt = r3c["Gamma_sph_MT_over_T4"] / r0c["Gamma_sph_MT_over_T4"]
        rats0_mt = rsc["Gamma_sph_MT_over_T4"] / r0c["Gamma_sph_MT_over_T4"]

        l_str = f"{vl:.4f}({el:.4f})" if vl is not None else "    —        "
        p_str = f"{vp:.4f}({ep:.4f})" if vp is not None else "    —        "
        print(f"{T:8.2g} | {l_str:>13s} | {p_str:>13s} | "
              f"{g0c:6.2e}[{g0_4:.1e},{g0_1:.1e}] | {g3c:6.2e}[{g3_4:.1e},{g3_1:.1e}] | "
              f"{gsc:6.2e}[{gs_4:.1e},{gs_1:.1e}] | {rat30_eft:5.2f} {rats0_eft:5.2f} | {rat30_mt:8.2f} {rats0_mt:7.2f}")
        bridge_rows.append({
            "T_GeV": T,
            "ans_log": [vl, el] if vl is not None else None,
            "ans_pow": [vp, ep] if vp is not None else None,
            "Nf0_EFT": {"c": g0c, "mu4piT": g0_4, "mu1piT": g0_1, "c_2loop_mE": g0_2l, "F": F0, "sigma_tilde": r0c["sigma_over_Ncg2T"], "alpha_s": r0c["alpha_s"], "mD_LO_T": r0c["mD_LO_over_T"], "MT_c": r0c["Gamma_sph_MT_over_T4"], "MT_4pi": r0_4["Gamma_sph_MT_over_T4"], "MT_1pi": r0_1["Gamma_sph_MT_over_T4"]},
            "Nf2p1_EFT": {"c": g3c, "mu4piT": g3_4, "mu1piT": g3_1, "c_2loop_mE": g3_2l, "F": F3, "sigma_tilde": r3c["sigma_over_Ncg2T"], "alpha_s": r3c["alpha_s"], "mD_LO_T": r3c["mD_LO_over_T"], "MT_c": r3c["Gamma_sph_MT_over_T4"], "MT_4pi": r3_4["Gamma_sph_MT_over_T4"], "MT_1pi": r3_1["Gamma_sph_MT_over_T4"]},
            "SM_EFT": {"c": gsc, "mu4piT": gs_4, "mu1piT": gs_1, "c_2loop_mE": gs_2l, "F": Fs, "sigma_tilde": rsc["sigma_over_Ncg2T"], "alpha_s": rsc["alpha_s"], "mD_LO_T": rsc["mD_LO_over_T"], "mD_NLO_T": rsc["mD_NLO_over_T"], "nf_eff": rsc["nf_eff_LO"], "MT_c": rsc["Gamma_sph_MT_over_T4"], "MT_4pi": rs_4["Gamma_sph_MT_over_T4"], "MT_1pi": rs_1["Gamma_sph_MT_over_T4"]},
            "ratio_Nf2p1_Nf0_EFT": rat30_eft,
            "ratio_SM_Nf0_EFT": rats0_eft,
            "ratio_Nf2p1_Nf0_MT": rat30_mt,
            "ratio_SM_Nf0_MT": rats0_mt,
            "ratio_SM_Nf0_fixed_g_EFT": rat_fg_eft,
            "ratio_SM_Nf0_fixed_g_MT": rat_fg_mt,
        })

    # 4. Exact matching-window & ans_log vs ans_pow discrimination table (using log-space tension!)
    print("\n=== LOG-SPACE DISCRIMINATION: 2308.01287 ans_log & ans_pow vs Nf=2+1 & SM EFT BRIDGE (mu in [piT, 4piT]) ===")
    for row in bridge_rows:
        if row["ans_log"] is None or row["T_GeV"] < 0.55:
            continue
        T = row["T_GeV"]
        vl, el = row["ans_log"]
        vp, ep = row["ans_pow"]
        g3, g3_lo, g3_hi = row["Nf2p1_EFT"]["c"], row["Nf2p1_EFT"]["mu4piT"], row["Nf2p1_EFT"]["mu1piT"]
        gs, gs_lo, gs_hi = row["SM_EFT"]["c"], row["SM_EFT"]["mu4piT"], row["SM_EFT"]["mu1piT"]
        # Conservative log-space distance in sigma to closest edge of [4piT, piT] scale band!
        def sig_to_band(val, err, lo, hi):
            if lo <= val <= hi:
                return 0.0
            edge = lo if val < lo else hi
            return math.log(edge / val) / (err / val)
        print(f"  T={T:4.2f} GeV: ans_log/EFT_2p1={vl/g3:.2f} (log_z={sig_to_band(vl, el, g3_lo, g3_hi):+.2f}), "
              f"ans_pow/EFT_2p1={vp/g3:.3f} (log_z={sig_to_band(vp, ep, g3_lo, g3_hi):+.2f}) | "
              f"ans_pow/EFT_SM={vp/gs:.3f} (log_z={sig_to_band(vp, ep, gs_lo, gs_hi):+.2f})")

    # 5. Also compare Nf=0 EFT bridge vs 2210.05507 4D pure-glue lattice data!
    print("\n=== PURE-GAUGE Nf=0 VALIDATION: 2210.05507 (4D LATTICE) vs OUR Nf=0 BODEKER-EFT BRIDGE ===")
    for T, val, err in DATA_2210:
        r0 = rm.compute_row(T, 2.0, "Nf0", "NLL_sc", 1)
        r0_4 = rm.compute_row(T, 4.0, "Nf0", "NLL_sc", 1)
        r0_1 = rm.compute_row(T, 1.0, "Nf0", "NLL_sc", 1)
        g0 = r0["alpha_s"] ** 4 * float(f_pade_p2(r0["sigma_over_Ncg2T"], G0_p2))
        g0_4 = r0_4["alpha_s"] ** 4 * float(f_pade_p2(r0_4["sigma_over_Ncg2T"], G0_p2))
        g0_1 = r0_1["alpha_s"] ** 4 * float(f_pade_p2(r0_1["sigma_over_Ncg2T"], G0_p2))
        print(f"  T={T:5.2f} GeV ({T/TC_PURE:4.1f}Tc): 2210={val:.4f}({err:.4f}), EFT_Nf0={g0:.4f} [{g0_4:.4f}, {g0_1:.4f}], ratio={val/g0:.2f}")

    # 6. Also compare 2308.01287 Table II vs Nf=2+1 EFT bridge (note: strong coupling g~1.7..2.3!)
    print("\n=== 2308.01287 (4D Nf=2+1 LATTICE) vs OUR Nf=2+1 BODEKER-EFT BRIDGE (note T<0.6 GeV: g>1.7!) ===")
    for T, val, err in DATA_2308:
        r3 = rm.compute_row(T, 2.0, "Nf2p1", "NLL_sc", 1)
        r3_4 = rm.compute_row(T, 4.0, "Nf2p1", "NLL_sc", 1)
        r3_1 = rm.compute_row(T, 1.0, "Nf2p1", "NLL_sc", 1)
        g3 = r3["alpha_s"] ** 4 * float(f_pade_p2(r3["sigma_over_Ncg2T"], G0_p2))
        g3_4 = r3_4["alpha_s"] ** 4 * float(f_pade_p2(r3_4["sigma_over_Ncg2T"], G0_p2))
        g3_1 = r3_1["alpha_s"] ** 4 * float(f_pade_p2(r3_1["sigma_over_Ncg2T"], G0_p2))
        print(f"  T={T:5.3f} GeV ({T/0.155:4.2f}Tc): 2308={val:.4f}({err:.4f}), EFT_2p1={g3:.4f} [{g3_4:.4f}, {g3_1:.4f}], ratio={val/g3:.2f}, g={r3['g']:.2f}")

    summary = {
        "data_2308": DATA_2308,
        "data_2210": DATA_2210,
        "kappa_ovd_MT": [KAPPA_OVD_MT, KAPPA_OVD_MT_ERR],
        "universal_fits": {
            "mt_overdamped_only_chi2_ndof": [chi2_mt_only, len(xs)],
            "pade_p1_fixed_MT": {"G0": G0_p1, "chi2": chi2_p1, "dof": dof_p2},
            "pade_p2_fixed_MT": {"G0": G0_p2, "G0_err": G0_p2_err, "sigma_star": KAPPA_OVD_MT / G0_p2, "chi2": chi2_p2, "dof": dof_p2},
            "pade_free_p_fixed_MT": {"G0": G0_2, "G0_err": G0_2_err, "p": p_2, "p_err": p_2_err, "chi2": chi2_2, "dof": dof_2},
            "pade_p2_free_kappa_ovd": {"G0": G0_3, "G0_err": G0_3_err, "kappa_ovd": ko_3, "kappa_ovd_err": ko_3_err, "chi2": chi2_3, "dof": dof_3},
        },
        "combined_curve_points": comb_pts,
        "bridge_table": bridge_rows,
        "lattice_runs": lat_runs,
    }
    out_json = out_dir / "matching_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\nWrote {out_json} and lattice_runs_summary.csv")


if __name__ == "__main__":
    main()
