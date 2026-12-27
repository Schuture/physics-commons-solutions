#!/usr/bin/env python3
"""
Comprehensive reproducible analysis for PC-005287.
Reads data/suite*.txt, data/aval_*.dat, data/dt_*.dat, data/corr_*.dat,
runs exact zero-parameter analytical checks & HL-ind / HL-reset / MF-Levy solvers,
prints formatted tables, and writes data_summary.json.
"""
import glob
import json
import os
import sys
import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyze import parse_results_file, parse_corr_file, parse_lag_file, agg_by
from mf_theory import hl_reset_solve, mf_levy_solve
from theory_checks import exact_turnover_D_coeffs, check_tahaei_eqC6_typo, crossover_ddiv_HL_reset

MODEL_NAMES = {
    0: "passive",
    1: "rod_only",
    2: "bal_dipole",
    3: "bal_reset_sra",
    4: "bal_reset_both",
    5: "bal_ext",
    6: "bal_ext_srd",
    7: "ind_gauss",
    8: "ind_shuffled",
    9: "ind_shuffled_rod",
    10: "bal_dipole_noiso",
    12: "ind_gauss_fb",
    13: "mf_levy",
}


def find_data_dir():
    for cand in (os.path.join(HERE, "data"), os.path.join(os.getcwd(), "data")):
        if os.path.isdir(cand):
            return cand
    raise FileNotFoundError("Could not locate data/ directory")


def fit_hb(gd, sig, err=None):
    def f(x, sc, A, n):
        return sc + A * (x ** n)
    p0 = [float(np.min(sig)) * 0.98, 0.05, 0.5]
    bounds = ([0.0, 0.0, 0.05], [1.0, 5.0, 1.5])
    popt, pcov = curve_fit(f, gd, sig, p0=p0, sigma=err,
                           absolute_sigma=(err is not None), bounds=bounds, maxfev=10000)
    perr = np.sqrt(np.diag(pcov))
    resid = sig - f(gd, *popt)
    chi2 = float(np.sum((resid / err) ** 2)) if err is not None else float(np.sum(resid ** 2))
    dof = max(1, len(gd) - 3)
    return popt, perr, chi2, dof


def fit_power(x, y, xmin, xmax, w=None):
    m = (x >= xmin) & (x <= xmax) & (y > 0) & np.isfinite(y)
    if m.sum() < 3:
        return float("nan"), float("nan"), 0
    lx, ly = np.log(x[m]), np.log(y[m])
    if w is not None:
        coeffs, cov = np.polyfit(lx, ly, 1, w=w[m], cov=True)
    else:
        coeffs, cov = np.polyfit(lx, ly, 1, cov=True)
    return float(coeffs[0]), float(np.sqrt(cov[0, 0])), int(m.sum())


def agg_extra(rows, keys):
    """Aggregate all numeric fields with mean and SEM."""
    groups = {}
    for r in rows:
        gk = tuple(r[k] for k in keys)
        groups.setdefault(gk, []).append(r)
    out = []
    cols = ("sigma", "Gamma", "gdot_pl", "kd_eff", "ka_eff", "mean_Pi", "s2_mean",
            "D_to_xy", "D_pl_xy", "C_xy", "D_tot_xy",
            "D_to_xx", "D_pl_xx", "C_xx", "D_to_pi", "D_pl_pi", "C_pi",
            "rho_step", "mac_rho0", "kurt_to", "kurt_pl", "kurt_tot",
            "Sig_to2", "Sig_pl2", "Sig_cov")
    for gk, rs in sorted(groups.items()):
        rec = {k: v for k, v in zip(keys, gk)}
        rec["n_seeds"] = len(rs)
        for col in cols:
            if col not in rs[0]:
                continue
            vals = np.array([x[col] for x in rs], dtype=float)
            rec[col] = float(vals.mean())
            if len(vals) > 1:
                rec["sem_" + col] = float(vals.std(ddof=1) / np.sqrt(len(vals)))
            else:
                rec["sem_" + col] = float(rs[0].get("sem_" + col, 0.0))
        out.append(rec)
    return out


def sem_ratio(a, sa, b, sb):
    if b == 0 or not np.isfinite(a) or not np.isfinite(b):
        return float("nan")
    r = a / b
    return float(abs(r) * np.hypot(sa / a if a != 0 else 0.0, sb / b))


def exact_energy_rates(rec, P0, mu=1.0, Pi_c=2.0, dPi_over_est=0.0):
    """Exact theoretical elastic energy injection rates per site per unit time (for k, d_div, d_iso)."""
    m = int(rec["model"])
    k = float(rec["k"])
    gd = float(rec["gdot"])
    ddiv = float(rec.get("d_div", 1.0))
    diso = float(rec.get("d_iso", 1.0))
    P0x, P0y, P0i = float(P0[0]), float(P0[1]), float(P0[2])
    e_shear = gd * float(rec["sigma"])
    e_div = 0.0
    e_iso = 0.0
    if m in (1, 2, 5):  # ROD shear dipole
        e_div = k * (ddiv ** 2 / 12.0) * (1.0 / P0x + 1.0 / P0y)
    if m in (2, 3, 4):  # balanced random isotropic dipoles
        e_iso = 2.0 * k * (0.5 * mu * diso ** 2 / P0i)
    elif m in (5, 6):   # uniform growth + extrusion at Pi_i >= Pi_c
        pi_h = float(rec["mean_Pi"])
        e_iso = k * (mu * Pi_c / P0i) * (pi_h - 0.5 * Pi_c - dPi_over_est)
    if m == 12:  # ind_gauss_fb matches bal_dipole exact energy injection!
        e_div = k * (ddiv ** 2 / 12.0) * (1.0 / P0x + 1.0 / P0y)
        e_iso = 2.0 * k * (0.5 * mu * diso ** 2 / P0i)
    return dict(e_div=e_div, e_iso=e_iso, e_shear=e_shear, e_tot=e_div + e_iso + e_shear)


def run_all(data_dir, out_json=None):
    summary = {}

    # ------------------------------------------------------------------
    # 0. Exact analytical coefficients & prior-art formula checks
    # ------------------------------------------------------------------
    print("=" * 78)
    print("0. EXACT ANALYTICAL COEFFICIENTS & PRIOR-ART FORMULA CHECKS")
    print("=" * 78)
    c3 = exact_turnover_D_coeffs(64, 1.0, 1.0, 1.0, scalar=False)
    c3_0 = exact_turnover_D_coeffs(64, 1.0, 1.0, 0.0, scalar=False)
    c3_s2 = exact_turnover_D_coeffs(64, 1.0, 1.0, np.sqrt(2.0), scalar=False)
    cs = exact_turnover_D_coeffs(64, 1.0, 1.0, 1.0, scalar=True)
    cs_0 = exact_turnover_D_coeffs(64, 1.0, 1.0, 0.0, scalar=True)
    P0 = c3["P0"]
    print(f"3-comp mu=1 L=64 P0 = [{P0[0]:.6f}, {P0[1]:.6f}, {P0[2]:.6f}]")
    print(f"  ker(P) fractions: xx={c3['ker_frac_xx']:.4f}, xy={c3['ker_frac_xy']:.4f}, Pi={c3['ker_frac_pi']:.4f}")
    print(f"  unprojected alpha_eff: xx={c3['alpha_uncorr_xx']:.4f}, xy={c3['alpha_uncorr_xy']:.4f} (HL instability alpha_c=0.5)")
    print(f"  d_div=1,d_iso=1: D_to_xx/k={c3['D_to_xx_over_k']:.6f}, D_to_xy/k={c3['D_to_xy_over_k']:.6f}, D_to_pi/k={c3['D_to_pi_over_k']:.6f} (iso frac of xy={c3['iso_frac_xy']:.4f})")
    print(f"  d_div=1,d_iso=0: D_to_xx/k={c3_0['D_to_xx_over_k']:.6f}, D_to_xy/k={c3_0['D_to_xy_over_k']:.6f}, D_to_pi/k={c3_0['D_to_pi_over_k']:.6f}")
    print(f"  d_div=1,d_iso=sqrt(2): D_to_xy/k={c3_s2['D_to_xy_over_k']:.6f}")
    print(f"  scalar L=64: P0_xy={cs['P0_xy']:.6f}, D_to_xy/k(diso=1)={cs['D_to_xy_over_k']:.6f}, D_to_xy/k(diso=0)={cs_0['D_to_xy_over_k']:.6f}")

    # PRL 118, 158105 Eq. S24 correction
    prl_rows = []
    for D0 in (1e-2, 1e-3, 1e-4, 1e-5):
        s = hl_reset_solve(1e-7, D0, 0.0, 0.25)
        eta = s["sigma"] / 1e-7
        prl_rows.append(dict(D0=D0, eta=float(eta), eta_12D0=float(eta * 12.0 * D0)))
    print("PRL 118 Eq. S24 check (alpha=0.25, sc=1): eta*12*D0 =",
          ", ".join(f"{r['D0']:.0e}:{r['eta_12D0']:.4f}" for r in prl_rows), "-> exact 0.5000 (vs naive 1.0000)")

    # Tahaei 2605.12109 App. C Eq. C6/C7 check
    tc = check_tahaei_eqC6_typo()
    print(f"Tahaei 2605.12109 Eq. C6/C7 check (k=1e-8): Dm={tc['Dm']:.6f}, ratio_exact={tc['ratio_exact']:.5f}, ratio_paper={tc['ratio_paper']:.5f}")

    # Exact Maxwell plateau for bal_reset_both (d_iso=0, k=1e-2, dt=0.1)
    maxwell_cont = float(P0[1] / (2.0 * 1e-2))
    maxwell_dt = float(maxwell_cont * (1.0 - 2.0 * 1e-2 * 0.1 / P0[1]))
    print(f"Exact Maxwell plateau (d_iso=0, k=1e-2): cont={maxwell_cont:.3f}, dt=0.1 corr={maxwell_dt:.3f}")

    # HL-reset vs HL-ind crossover
    cD_s, dd_s, hl_x_rows = crossover_ddiv_HL_reset(0.25, 1.0, 1e-2, 1.0)
    print(f"HL-reset vs HL-ind crossover (alpha=0.25, phi=1, d_iso=0): c_D*={cD_s:.5f}, d_div*={dd_s:.3f}")

    summary["theory"] = dict(
        P0_3comp=[float(x) for x in P0],
        ker_frac=[float(c3["ker_frac_xx"]), float(c3["ker_frac_xy"]), float(c3["ker_frac_pi"])],
        alpha_uncorr=[float(c3["alpha_uncorr_xx"]), float(c3["alpha_uncorr_xy"])],
        D_to_over_k_diso1=[float(c3["D_to_xx_over_k"]), float(c3["D_to_xy_over_k"]), float(c3["D_to_pi_over_k"])],
        D_to_over_k_diso0=[float(c3_0["D_to_xx_over_k"]), float(c3_0["D_to_xy_over_k"]), float(c3_0["D_to_pi_over_k"])],
        D_to_xy_over_k_disos2=float(c3_s2["D_to_xy_over_k"]),
        scalar_P0_xy=float(cs["P0_xy"]),
        scalar_D_to_xy_over_k_diso1=float(cs["D_to_xy_over_k"]),
        scalar_D_to_xy_over_k_diso0=float(cs_0["D_to_xy_over_k"]),
        prl118_eqS24=prl_rows,
        tahaei_eqC6={k: float(v) for k, v in tc.items()},
        maxwell_cont_k1e2=maxwell_cont,
        maxwell_dt01_k1e2=maxwell_dt,
        hl_crossover_cD=float(cD_s),
        hl_crossover_ddiv=float(dd_s),
        hl_crossover_table=[dict(d_div=float(r[0]), D0=float(r[1]), eta_ind=float(r[2]), eta_reset=float(r[3]), ratio=float(r[4])) for r in hl_x_rows],
    )

    # ------------------------------------------------------------------
    # 1. Suite 1: Passive HB, Avalanches/P(x), dt convergence, mu scaling
    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("1. BASELINE & CONVERGENCE CHECKS")
    print("=" * 78)
    p_file = os.path.join(data_dir, "suite1_passive.txt")
    if os.path.exists(p_file):
        rows = parse_results_file(p_file)
        summary["passive_hb"] = {}
        for L in sorted({r["L"] for r in rows}):
            agg = agg_extra([r for r in rows if r["L"] == L], ["gdot"])
            gd = np.array([a["gdot"] for a in agg])
            sig = np.array([a["sigma"] for a in agg])
            sem = np.array([max(a["sem_sigma"], 1e-5) for a in agg])
            popt, perr, chi2, dof = fit_hb(gd, sig, sem)
            # Also exclude gd=3e-4 short-strain point check
            popt2, perr2, chi2_2, dof2 = fit_hb(gd[1:], sig[1:], sem[1:]) if len(gd) >= 5 else (popt, perr, chi2, dof)
            print(f"Passive HB L={L}: Sigma_c={popt[0]:.5f}+-{perr[0]:.5f}, A={popt[1]:.4f}+-{perr[1]:.4f}, n={popt[2]:.3f}+-{perr[2]:.3f} (chi2/dof={chi2:.1f}/{dof})")
            print(f"  (gd>=1e-3): Sigma_c={popt2[0]:.5f}+-{perr2[0]:.5f}, A={popt2[1]:.4f}+-{perr2[1]:.4f}, n={popt2[2]:.3f}+-{perr2[2]:.3f} (chi2/dof={chi2_2:.1f}/{dof2})")
            summary["passive_hb"][str(L)] = dict(
                all=dict(Sigma_c=float(popt[0]), e_Sc=float(perr[0]), A=float(popt[1]), e_A=float(perr[1]), n=float(popt[2]), e_n=float(perr[2]), chi2=chi2, dof=dof),
                gd_ge_1e3=dict(Sigma_c=float(popt2[0]), e_Sc=float(perr2[0]), A=float(popt2[1]), e_A=float(perr2[1]), n=float(popt2[2]), e_n=float(perr2[2]), chi2=chi2_2, dof=dof2),
                rows=agg,
            )

    aval_out = []
    for af, tag in [("suite1_aval.txt", ""), ("suite1_aval_L128fix.txt", "L128fix")]:
        ap = os.path.join(data_dir, af)
        if not os.path.exists(ap):
            continue
        print(f"\nAvalanches & P(x) ({af}):")
        with open(ap) as f:
            for line in f:
                if not line.startswith("AVAL "):
                    continue
                d = {tok.split("=")[0]: float(tok.split("=")[1]) for tok in line.split()[1:]}
                mod = MODEL_NAMES[int(d["model"])]
                L = int(d["L"])
                sig = d["sigma"]
                if tag:
                    pat = os.path.join(data_dir, f"aval_{mod}_{tag}_s*.dat")
                else:
                    pat = os.path.join(data_dir, f"aval_{mod}_L{L}_s*.dat")
                dat = None
                for c in glob.glob(pat):
                    try:
                        sv = float(c.split("_s")[-1].replace(".dat", ""))
                        if abs(sv - sig) < 1e-4:
                            dat = c
                            break
                    except ValueError:
                        pass
                theta, theta_e, tau, tau_e = float("nan"), float("nan"), float("nan"), float("nan")
                if dat and os.path.exists(dat):
                    px_pts, ps_pts = [], []
                    with open(dat) as df:
                        for dl in df:
                            if dl.startswith("px "):
                                p = dl.split(); px_pts.append((float(p[1]), float(p[2]), float(p[3])))
                            elif dl.startswith("ps "):
                                p = dl.split(); ps_pts.append((float(p[1]), float(p[2]), float(p[3])))
                    if px_pts:
                        pxa = np.array(px_pts)
                        m = pxa[:, 2] >= 10
                        if m.sum() >= 3:
                            theta, theta_e, _ = fit_power(pxa[m, 0], pxa[m, 1], 1e-3, 3e-2)
                    if ps_pts:
                        psa = np.array(ps_pts)
                        m = psa[:, 2] >= 10
                        if m.sum() >= 3:
                            ta, tau_e, _ = fit_power(psa[m, 0], psa[m, 1], 2.0, 200.0)
                            tau = -ta
                prod = d["mean_S"] * (0.54 - sig)
                print(f"  {mod:14s} L={L:3d}{' (eq)' if tag else '     '} sig={sig:.2f} <S>={d['mean_S']:6.3f} <S>(0.54-sig)={prod:.4f} theta={theta:.3f}+-{theta_e:.3f} tau={tau:.2f}")
                aval_out.append(dict(file=af, model=mod, L=L, sigma=sig, mean_S=d["mean_S"], std_S=d["std_S"],
                                     S_times_ds=prod, theta=theta, theta_e=theta_e, tau=tau, tau_e=tau_e))
    summary["avalanches"] = aval_out

    dt_file = os.path.join(data_dir, "suite1_dt.txt")
    if os.path.exists(dt_file):
        rows = parse_results_file(dt_file)
        print("\ndt convergence (L=64, k=1e-2):")
        dt_out = []
        for rec in agg_extra(rows, ["model", "gdot", "dt"]):
            mod = MODEL_NAMES[rec["model"]]
            # Look up multi-lag wdt=2.0 and 8.0 from dt_*.dat
            lag_info = {}
            for c in glob.glob(os.path.join(data_dir, f"dt_{mod}_g{rec['gdot']:.0e}_dt*_s*.dat")):
                tok_dt = c.split("_dt")[1].split("_s")[0]
                if abs(float(tok_dt) - rec["dt"]) < 1e-6:
                    cd = parse_corr_file(c)
                    for ls in cd["lagstat"]:
                        lag_info.setdefault(round(ls["wdt"], 2), []).append((ls["D_to"], ls["D_pl"], ls["C"], ls["D_tot"], ls["rho"]))
            lag_avg = {str(k): [float(x) for x in np.mean(v, axis=0)] for k, v in sorted(lag_info.items())}
            extra = ""
            if "8.0" in lag_avg:
                a = lag_avg["8.0"]
                extra = f" | wdt=8: Dtot={a[3]:.4e} rho={a[4]:+.4f}"
            print(f"  {mod:13s} gd={rec['gdot']:.0e} dt={rec['dt']:.3f}: sig={rec['sigma']:.5f}+-{rec['sem_sigma']:.5f} Gam={rec['Gamma']:.4e} Dto={rec['D_to_xy']:.4e} rho0={rec['rho_step']:+.4f}{extra}")
            rec["model_name"] = mod
            rec["multilag"] = lag_avg
            dt_out.append(rec)
        summary["dt_conv"] = dt_out

    mu_file = os.path.join(data_dir, "suite1_mu.txt")
    if os.path.exists(mu_file):
        rows = parse_results_file(mu_file)
        print("\nmu scaling (L=64, k=1e-2):")
        mu_out = []
        for rec in agg_extra(rows, ["model", "mu", "gdot"]):
            mod = MODEL_NAMES[rec["model"]]
            sp = rec["sigma"] * (1.0 + rec["mu"])
            print(f"  {mod:12s} mu={rec['mu']:.1f} gd={rec['gdot']:.0e}: sig={rec['sigma']:.5f} sig*(1+mu)={sp:.5f} Gam={rec['Gamma']:.4e} Dto={rec['D_to_xy']:.4e} rho0={rec['rho_step']:+.4f}")
            rec["model_name"] = mod
            rec["sig_times_1pmu"] = sp
            mu_out.append(rec)
        summary["mu_scaling"] = mu_out

    # ------------------------------------------------------------------
    # 2. Suite 2: Full flow curves (4 turnover rates) + HL fits + bal_ext energy balance
    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("2. FLOW CURVES & DEPARTURES FROM INDEPENDENT-NOISE MEAN FIELD")
    print("=" * 78)
    f64 = os.path.join(data_dir, "suite2_flow_L64.txt")
    if os.path.exists(f64):
        rows = parse_results_file(f64)
        agg = agg_extra(rows, ["k", "model", "gdot"])
        lookup = {(a["k"], a["model"], a["gdot"]): a for a in agg}
        ks = sorted({a["k"] for a in agg})
        mods = sorted({a["model"] for a in agg})
        gds = sorted({a["gdot"] for a in agg})
        summary["flow_L64"] = {
            "ks": ks, "models": [MODEL_NAMES[m] for m in mods], "gdots": gds,
            "rows": [dict(r, model_name=MODEL_NAMES[r["model"]]) for r in agg],
        }
        for k in ks:
            print(f"\n--- k = {k:.0e} (ratios relative to ind_gauss_fb m=12) ---")
            print("  gdot     | bd/ig   +-e    | sra/ig  +-e    | both/ig +-e    | ext/ig  +-e    | rod/bd  +-e    | sig_bd   sig_ext  sig_ig")
            for gd in gds:
                def rat(m1, m2):
                    if (k, m1, gd) not in lookup or (k, m2, gd) not in lookup:
                        return float("nan"), float("nan")
                    a, b = lookup[(k, m1, gd)], lookup[(k, m2, gd)]
                    return sem_ratio(a["sigma"], a["sem_sigma"], b["sigma"], b["sem_sigma"]), (a["sigma"] / b["sigma"])
                e1, r1 = rat(2, 12); e2, r2 = rat(3, 12); e3, r3 = rat(4, 12); e4, r4 = rat(5, 12); e5, r5 = rat(1, 2)
                s_bd = lookup.get((k, 2, gd), {}).get("sigma", float("nan"))
                s_ex = lookup.get((k, 5, gd), {}).get("sigma", float("nan"))
                s_ig = lookup.get((k, 12, gd), {}).get("sigma", float("nan"))
                print(f"  {gd:8.2e} | {r1:6.3f} {e1:6.3f} | {r2:6.3f} {e2:6.3f} | {r3:6.3f} {e3:6.3f} | {r4:6.3f} {e4:6.3f} | {r5:6.3f} {e5:6.3f} | {s_bd:7.4f}  {s_ex:7.4f}  {s_ig:7.4f}")

        # Fit HL-ind effective (alpha, tau) to ind_gauss_fb across all (k, gd) with sigma > 0.004
        ig_pts = [a for a in agg if a["model"] == 12 and a["sigma"] > 0.004]
        def hl_res_curve(alpha, sc=0.544):
            # Fit sc (effective yield stress) and alpha in HL-ind with D0 = D_to_xy, G0=P0_xy?
            # Note: in dimensionless EPM, local stress drifts at gdot, relaxes at P0_xy * (gdot_pl) -> wait: local yield surface is s^2=1, so use sc=1, G0=1, and fit alpha_eff!
            # Actually in 2D isotropic tensorial EPM with sigma_Y=1, G0=1, macro stress sigma_xy is smaller than 1 by ~0.544/1.0 (random angle + 2-comp projection)!
            pass
        # Fit HL-ind with (c_sig, alpha, tau) to ind_gauss_fb sigma(gd, D0=D_to_xy)
        gd_arr = np.array([p["gdot"] for p in ig_pts])
        D0_arr = np.array([p["D_to_xy"] for p in ig_pts])
        sig_arr = np.array([p["sigma"] for p in ig_pts])
        sem_arr = np.array([max(p["sem_sigma"], 5e-4) for p in ig_pts])
        def hl_pred_vec(alpha, c_sig, tau_hl):
            out = np.zeros(len(gd_arr))
            for i in range(len(gd_arr)):
                s = hl_reset_solve(gd_arr[i], D0_arr[i], 0.0, alpha, G0=1.0, sigma_c=1.0, tau=tau_hl)
                out[i] = c_sig * s["sigma"]
            return out
        # Fit HL-ind with alpha spanning fluid (<0.5) AND yield-stress solid (>0.5, HL glass phase!)
        # 2D EPM has Sigma_c = 0.544 > 0 at k=0, so physical HL lies in alpha > 0.5 (Wait: 1D scalar HL with s_c=1).
        # Compare both exact D_to_xy input and (alpha, c_sig) with relative-error weighting!
        best_rel = (1e99, 0.55, 0.55)
        for alpha in np.linspace(0.45, 0.85, 41):
            p = hl_pred_vec(alpha, 1.0, 1.0)
            # Optimal c_sig minimizing relative MSE sum((c*p/sig - 1)^2)
            r = p / sig_arr
            c_sig = float(np.sum(r) / np.sum(r * r))
            rel_rms = float(np.sqrt(np.mean((c_sig * r - 1.0) ** 2)))
            if rel_rms < best_rel[0]:
                best_rel = (rel_rms, float(alpha), c_sig)
        # Also test 1D HL with fixed G0=1, c_sig=1, sc=0.544 (matching passive yield stress directly)
        best_mac = (1e99, 0.15)
        for alpha in np.linspace(0.10, 0.28, 37):
            ps = np.array([hl_reset_solve(gd_arr[i], D0_arr[i], 0.0, alpha, G0=1.0, sigma_c=0.544, tau=1.0)["sigma"] for i in range(len(gd_arr))])
            rm = float(np.sqrt(np.mean((ps / sig_arr - 1.0) ** 2)))
            if rm < best_mac[0]:
                best_mac = (rm, float(alpha))
        p_t1 = hl_pred_vec(best_rel[1], best_rel[2], 1.0)
        rel_rms_t1 = best_rel[0]
        # Print residuals at k=1e-2 to inspect shape
        low_ig = [p for p in ig_pts if p["gdot"] <= 1.5e-3]
        print(f"\nHL-ind rel-LS fit to ind_gauss_fb ({len(ig_pts)} pts, k=1e-3..3e-2, tau=1, sc=1): alpha={best_rel[1]:.3f}, c_sig={best_rel[2]:.4f}, rel_RMS={rel_rms_t1:.3f}")
        print(f"  min/max rel error: {float(np.min(p_t1/sig_arr-1)):+.3f} .. {float(np.max(p_t1/sig_arr-1)):+.3f} (measured D_pl_xy/Gamma={np.mean([p['D_pl_xy']/p['Gamma'] for p in low_ig]):.3f})")
        print(f"  HL-ind (sc=0.544, c_sig=1, tau=1; note alpha_c=sc^2/2={0.5*0.544**2:.4f}): alpha={best_mac[1]:.3f}, rel_RMS={best_mac[0]:.3f}")
        # Check sample points at k=1e-2
        for i in range(len(ig_pts)):
            if abs(ig_pts[i]["k"] - 1e-2) < 1e-12:
                print(f"    k=1e-2 gd={gd_arr[i]:.1e}: ig={sig_arr[i]:.5f} hl_fit={p_t1[i]:.5f} (err={p_t1[i]/sig_arr[i]-1:+.3f})")
        # Also evaluate HL-ind (best alpha, c_sig) on bal_dipole & HL-reset on bal_reset_sra/both? Store best params
        best_t1 = (rel_rms_t1, best_rel[1], best_rel[2])
        # Check gdot/k collapse at fixed gd/k ~ 1.0 across k=1e-3..3e-2
        print("\nFinite k*tau_0 scaling at gdot/k = 1.0 (k=1e-3 gd=1e-3 from ksweep? check nearest in flow_L64):")
        for k, gd in [(1e-3, 1.5e-3), (3e-3, 4e-3), (1e-2, 1e-2), (3e-2, 2.5e-2)]:
            bd = lookup[(k, 2, gd)]; ex = lookup[(k, 5, gd)]; ig = lookup[(k, 12, gd)]; rs = lookup[(k, 3, gd)]
            print(f"  k={k:.0e} gd={gd:.1e} (gd/k={gd/k:.2f}): bd sig/(gd/k)={bd['sigma']/(gd/k):.4f} ig={ig['sigma']/(gd/k):.4f} ext={ex['sigma']/(gd/k):.4f} bd/ig={bd['sigma']/ig['sigma']:.3f} ext/ig={ex['sigma']/ig['sigma']:.3f}")
        summary["hl_fit_ind_gauss_fb"] = dict(
            n_pts=len(ig_pts), tau=1.0, alpha=best_t1[1], c_sig=best_t1[2],
            rel_rms=rel_rms_t1,
            measured_Dpl_over_Gam=float(np.mean([p["D_pl_xy"] / p["Gamma"] for p in low_ig])),
            macro_sc0544_alpha=best_mac[1], macro_sc0544_rel_rms=best_mac[0],
        )

    # Energy balance collapse across Suite 2A (k=1e-2), Suite 2B (balext_ctrl), Suite 3C (pure extrusion d_div=0)
    print("\n--- Energy-balance collapse (D_pl_xy / dot_e_tot) at k=1e-2 ---")
    eb_rows = []
    sources = []
    if os.path.exists(f64):
        sources += [r for r in parse_results_file(f64) if abs(r["k"] - 1e-2) < 1e-12 and r["gdot"] in (1.5e-3, 4e-3, 1e-2, 2.5e-2) and r["model"] in (1, 2, 5, 12)]
    ctrl_file = os.path.join(data_dir, "suite2_balext_ctrl.txt")
    if os.path.exists(ctrl_file):
        sources += [r for r in parse_results_file(ctrl_file) if r["gdot"] in (1.5e-3, 4e-3, 1e-2, 2.5e-2)]
    fk = os.path.join(data_dir, "suite3_ksweep.txt")
    if os.path.exists(fk):
        sources += [r for r in parse_results_file(fk) if r["model"] == 5 and abs(r["d_div"]) < 1e-6]
    # Also check bal_dipole d_iso=0 at k=1e-2, gd=4e-4 from suite3_diso
    fdiso = os.path.join(data_dir, "suite3_diso.txt")
    if os.path.exists(fdiso):
        sources += [r for r in parse_results_file(fdiso) if r["model"] in (2, 12) and r["d_iso"] in (0.0, 0.5, 1.0, 1.5, 2.0)]
    for rec in agg_extra(sources, ["model", "k", "d_div", "d_iso", "gdot"]):
        mod = MODEL_NAMES[rec["model"]]
        # Estimate overshoot dPi_over for bal_ext (0.04 rough check vs 0.0)
        er0 = exact_energy_rates(rec, P0, 1.0, 2.0, dPi_over_est=0.0)
        dpl_sum = rec.get("D_pl_xx", 0.0) + rec["D_pl_xy"] + rec.get("D_pl_pi", 0.0)
        ratio = rec["D_pl_xy"] / er0["e_tot"] if er0["e_tot"] > 0 else float("nan")
        ratio_sum = rec["D_pl_xy"] / dpl_sum if dpl_sum > 0 else float("nan")
        if rec["gdot"] in (1.5e-3, 1e-2) or rec["gdot"] == 4e-4:
            print(f"  {mod:12s} dd={rec['d_div']:.1f} di={rec['d_iso']:.3f} gd={rec['gdot']:.1e}: sig={rec['sigma']:.5f} Gam={rec['Gamma']:.4e} Dto={rec['D_to_xy']:.4e} e_tot/k={er0['e_tot']/rec['k']:.3f} DplSum/k={dpl_sum/rec['k']:.3f} Dpl_xy/e_tot={ratio:.4f} Dpl_xy/DplSum={ratio_sum:.4f} Pi={rec['mean_Pi']:.3f}")
        eb_rows.append(dict(model=mod, d_div=rec["d_div"], d_iso=rec["d_iso"], gdot=rec["gdot"],
                            sigma=rec["sigma"], sem_sigma=rec["sem_sigma"], Gamma=rec["Gamma"],
                            D_to_xy=rec["D_to_xy"], D_pl_xy=rec["D_pl_xy"], D_pl_sum=dpl_sum,
                            mean_Pi=rec["mean_Pi"],
                            e_div=er0["e_div"], e_iso=er0["e_iso"], e_shear=er0["e_shear"], e_tot=er0["e_tot"],
                            Dpl_over_etot=ratio, Dpl_over_sum=ratio_sum))
    summary["energy_balance"] = eb_rows

    # Matched D_to_xy comparison at k=1e-2 (single-step w=0.1 baseline from suite2_balext_ctrl.txt)
    print("\n--- Single-step (w=0.1) matched-D_to_xy test for bal_ext (k=1e-2, suite2_balext_ctrl.txt) ---")
    mb = {(r["model"], round(r["d_div"], 2), round(r["d_iso"], 3), r["gdot"]): r for r in eb_rows}
    for gd in (1.5e-3, 4e-3, 1e-2, 2.5e-2):
        be = mb.get(("bal_ext", 1.0, 1.0, gd))
        be0 = mb.get(("bal_ext", 0.0, 1.0, gd))
        bd = mb.get(("bal_dipole", 1.0, 1.414, gd))
        ig = mb.get(("ind_gauss_fb", 1.0, 1.414, gd))
        if be and bd and ig:
            print(f"  gd={gd:.1e}: ext={be['sigma']:.5f} (Dto={be['D_to_xy']:.4e}, Gam={be['Gamma']:.4e}) | "
                  f"bd(s2)={bd['sigma']:.5f} ({bd['D_to_xy']:.4e}, {bd['Gamma']:.4e}) | "
                  f"ig(s2)={ig['sigma']:.5f} ({ig['D_to_xy']:.4e}, {ig['Gamma']:.4e}) | "
                  f"ext/bd={be['sigma']/bd['sigma']:.2f}x ext/ig={be['sigma']/ig['sigma']:.2f}x"
                  + (f" | ext(dd=0)={be0['sigma']:.5f}" if be0 else ""))

    # ------------------------------------------------------------------
    # 2B. Long-lag extrusion diffusivity, exact decomposition & lag-matched controls
    # ------------------------------------------------------------------
    lag_files = sorted(glob.glob(os.path.join(data_dir, "lag_*.dat")))
    lag_summary = {}
    if lag_files:
        print("\n" + "=" * 78)
        print("2B. LONG-LAG DIFFUSIVITY, ENERGY DECOMPOSITION & LAG-MATCHED EXTRUSION COMPARISON")
        print("=" * 78)
        for lf in lag_files:
            bn = os.path.basename(lf)
            ld = parse_lag_file(lf)
            xs = ld["xlags"]
            # Integrated local shear-stress autocorrelation time tau_sigma = int_0^{w_cut} Csxy(w) dw
            # Integrate up to w = 100 (or 350 for k=3e-3) where Csxy has settled to ~0
            w_arr = np.array([0.0] + [r["wdt"] for r in xs])
            c_arr = np.array([1.0] + [r["Csxy"] for r in xs])
            w_cut = 350.0 if ld["meta"].get("k", 1e-2) < 5e-3 else 100.0
            m_cut = w_arr <= w_cut + 1e-9
            tau_sig = float(np.trapezoid(c_arr[m_cut], w_arr[m_cut]))
            # Lookup key lags
            by_w = {round(r["wdt"], 2): r for r in xs}
            r01 = by_w.get(0.1, xs[0])
            r50 = by_w.get(50.0, xs[min(8, len(xs)-1)])
            r200 = by_w.get(200.0, xs[min(10, len(xs)-1)])
            r2000 = by_w.get(2000.0, xs[-1])
            en = ld["energy"]; wt = ld["waittime"]; sm = ld["summary"]
            print(f"\n  {bn}:")
            print(f"    sig={sm['sigma']:.5f}+-{sm['sem_sigma']:.5f} Gam={sm['Gamma']:.4e} mean_Pi={sm['mean_Pi']:.4f} dPi_over={sm['dPi_over']:.4f}")
            print(f"    timescales: tau_M={sm['sigma']/max(ld['meta']['gdot'],1e-12):.2f} tau_sig={tau_sig:.2f} tau_ex={wt['wt_ap_mean']:.1f} (CV2={wt['wt_ap_cv2']:.3f}) tau_pl={wt['wt_pl_mean']:.1f} (CV2={wt['wt_pl_cv2']:.3f})")
            print(f"    energy: bare={en['e_to_bare']:.4e} fb={en['e_to_fb']:+.4e} growth={en['e_growth']:.4e} to_net={en['e_to_net']:.4e} shear={en['e_shear']:.4e} tot={en['e_tot']:.4e} pl_diss={en['e_pl_diss']:.4e}")
            print(f"    Dto_xy_c: w=0.1:{r01['Dto_xy_c']:.4e} w=50:{r50['Dto_xy_c']:.4e} w=200:{r200['Dto_xy_c']:.4e} w=2000:{r2000['Dto_xy_c']:.4e} | Dpl_xy_c(2000)={r2000['Dpl_xy_c']:.4e}")
            if int(ld["meta"].get("model", -1)) in (5, 6):
                print(f"    decomp(w=2000): Dex={r2000['Dex_xy_c']:.4e} (F_ex={r2000['F_ex']:.4f}) Drod={r2000['Drod_xy_c']:.4e} 2*Crod_ex={2*r2000['Crod_ex_c']:+.4e}")
            lag_summary[bn] = dict(meta=ld["meta"], summary=sm, energy=en, waittime=wt,
                                   tau_sig=tau_sig, xlags=xs)
        summary["balext_lag_curves"] = lag_summary

    lm_files = [os.path.join(data_dir, fn) for fn in ("suite2_balext_lagmatch.txt", "suite2_balext_lagmatch_extra.txt")]
    lm_rows = []
    for fpath in lm_files:
        if os.path.exists(fpath):
            lm_rows += parse_results_file(fpath)
    if lm_rows:
        lm_agg = agg_extra(lm_rows, ["tag", "model"])
        lm_lk = {(r["tag"], r["model"]): r for r in lm_agg}
        lm_out = {}

        def print_lm_block(title, prefix, labels):
            ext = lm_lk.get((f"{prefix}_ext", 5))
            if not ext:
                return
            print(f"\n--- {title} (bal_ext: sig={ext['sigma']:.5f}+-{ext['sem_sigma']:.5f}, Gam={ext['Gamma']:.4e}, n={ext['n_seeds']}) ---")
            print("  match   | d_iso  | bd sig(+-)       Gam       ext/bd(+-)     | ig sig(+-)       Gam       ext/ig(+-)     | Gam_ext/bd")
            blk = dict(ext=ext, points=[])
            for lbl in labels:
                bd = lm_lk.get((f"{prefix}_{lbl}", 2))
                ig = lm_lk.get((f"{prefix}_{lbl}", 12))
                raw_di = [r["d_iso"] for r in lm_rows if r.get("tag") == f"{prefix}_{lbl}"]
                di = float(raw_di[0]) if raw_di else float("nan")
                if bd:
                    r_bd = ext["sigma"] / bd["sigma"]
                    e_bd = sem_ratio(ext["sigma"], ext["sem_sigma"], bd["sigma"], bd["sem_sigma"])
                    g_rat = ext["Gamma"] / bd["Gamma"]
                    bd_s = f"{bd['sigma']:.5f}({bd['sem_sigma']:.5f}) {bd['Gamma']:.3e} {r_bd:6.3f}({e_bd:.3f})"
                else:
                    r_bd = e_bd = g_rat = float("nan")
                    bd_s = f"{'---':38s}"
                if ig:
                    r_ig = ext["sigma"] / ig["sigma"]
                    e_ig = sem_ratio(ext["sigma"], ext["sem_sigma"], ig["sigma"], ig["sem_sigma"])
                    ig_s = f"{ig['sigma']:.5f}({ig['sem_sigma']:.5f}) {ig['Gamma']:.3e} {r_ig:6.3f}({e_ig:.3f})"
                else:
                    r_ig = e_ig = float("nan")
                    ig_s = f"{'---':38s}"
                print(f"  {lbl:7s} | {di:6.3f} | {bd_s} | {ig_s} | {g_rat:6.3f}")
                blk["points"].append(dict(
                    match=lbl, d_iso=di,
                    bd=bd, ig=ig,
                    ext_over_bd=r_bd, sem_ext_over_bd=e_bd,
                    ext_over_ig=r_ig, sem_ext_over_ig=e_ig,
                    gam_ext_over_bd=g_rat,
                ))
            lm_out[prefix] = blk

        print_lm_block("Lag-matched sweep at L=64, k=1e-2, gdot=1e-2", "g1e-2",
                       ["w0.1", "w2", "w10", "w20", "w50", "w100", "w200", "w500", "w1000", "w2000", "dinf_g0", "en_net"])
        print_lm_block("Lag-matched check at L=64, k=1e-2, gdot=1.5e-3", "g1.5e-3",
                       ["w0.1", "w10", "w50", "w200", "w2000", "en_net"])
        print_lm_block("Lag-matched check at L=64, k=1e-2, gdot=4e-3", "g4e-3",
                       ["w0.1", "w10", "w50", "w200", "w2000", "dinf_g0", "en_net"])
        print_lm_block("Lag-matched check at L=64, k=1e-2, gdot=2.5e-2", "g2.5e-2",
                       ["w0.1", "w10", "w50", "w200", "w2000", "dinf_g0", "en_net"])
        print_lm_block("Pure extrusion (d_div=0) lag-matched check at L=64, k=1e-2, gdot=1e-2", "dd0_g1e-2",
                       ["w0.1", "w50", "w200", "w2000", "en_net"])
        print_lm_block("Slower turnover scaling check: L=64, k=3e-3, gdot=3e-3", "k3e-3",
                       ["w0.1", "w50", "w200", "w500", "w4000", "en_net"])
        print_lm_block("Finite-size check: L=128, k=1e-2, gdot=1e-2", "L128",
                       ["w0.1", "w50", "w200", "w2000", "en_net"])
        print_lm_block("Time-step convergence check: dt=0.05, L=64, k=1e-2, gdot=1e-2", "dt0.05",
                       ["w0.1", "w50", "w2000", "dinf_g0", "en_net"])
        summary["balext_lagmatch"] = lm_out

    # ------------------------------------------------------------------
    # 3. Suite 3: d_div, d_iso, k sweeps
    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("3. PARAMETER SWEEPS (d_div, d_iso, Newtonian k)")
    print("=" * 78)
    fd = os.path.join(data_dir, "suite3_ddiv.txt")
    if os.path.exists(fd):
        rows = parse_results_file(fd)
        agg = agg_extra(rows, ["d_iso", "d_div", "model", "gdot"])
        lk = {(a["d_iso"], a["d_div"], a["model"]): a for a in agg}
        summary["ddiv_sweep"] = [dict(r, model_name=MODEL_NAMES[r["model"]]) for r in agg]
        for diso in sorted({a["d_iso"] for a in agg}):
            print(f"\n--- d_div sweep (k=1e-2, gd=4e-4, d_iso={diso:.1f}) ---")
            print("  d_div | bd eta(+-)    | ig eta(+-)    | sra eta       | both eta      | rod eta       | bd/ig  sra/ig both/ig")
            for dd in sorted({a["d_div"] for a in agg if a["d_iso"] == diso}):
                def gete(m):
                    r = lk.get((diso, dd, m))
                    if not r:
                        return float("nan"), float("nan")
                    return r["sigma"] / r["gdot"], r["sem_sigma"] / r["gdot"]
                eb, seb = gete(2); eg, seg = gete(12); es, _ = gete(3); eo, _ = gete(4); er, _ = gete(1)
                print(f"  {dd:5.2f} | {eb:6.2f}({seb:5.2f}) | {eg:6.2f}({seg:5.2f}) | {es:13.2f} | {eo:13.2f} | {er:13.2f} | {eb/eg:5.2f}  {es/eg:6.2f} {eo/eg:7.2f}")

    if os.path.exists(fdiso):
        rows = parse_results_file(fdiso)
        agg = agg_extra(rows, ["d_iso", "model", "gdot"])
        lk = {(a["d_iso"], a["model"]): a for a in agg}
        summary["diso_sweep"] = [dict(r, model_name=MODEL_NAMES[r["model"]]) for r in agg]
        print("\n--- d_iso sweep (k=1e-2, gd=4e-4, d_div=1.0) ---")
        for di in sorted({a["d_iso"] for a in agg}):
            def g(m): return lk.get((di, m), {}).get("sigma", float("nan")) / 4e-4
            print(f"  d_iso={di:.2f}: bd={g(2):6.2f} ig={g(12):6.2f} sra={g(3):6.2f} both={g(4):6.2f} | bd/ig={g(2)/g(12):.2f} sra/ig={g(3)/g(12):.2f}")

    if os.path.exists(fk):
        rows = [r for r in parse_results_file(fk) if abs(r["gdot"] - 1e-4) < 1e-9]
        agg = agg_extra(rows, ["k", "model"])
        summary["newtonian_k"] = [dict(r, model_name=MODEL_NAMES[r["model"]]) for r in agg]
        print("\n--- Newtonian viscosity eta(k) and eta*k (gd=1e-4, L=64) ---")
        for k in sorted({a["k"] for a in agg}):
            sub = [a for a in agg if a["k"] == k]
            parts = [f"{MODEL_NAMES[a['model']]}={a['sigma']/1e-4:.1f}({a['sigma']*k/1e-4:.3f})" for a in sub]
            print(f"  k={k:.0e}: " + " ".join(parts))

    # ------------------------------------------------------------------
    # 4. Suite 4: Space-time correlations & FSS
    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("4. SPACE-TIME CORRELATIONS, DISTRIBUTIONS & FINITE-SIZE SCALING")
    print("=" * 78)
    fss = os.path.join(data_dir, "suite4_fss.txt")
    if os.path.exists(fss):
        rows = parse_results_file(fss)
        agg = agg_extra(rows, ["model", "gdot", "L"])
        summary["fss"] = [dict(r, model_name=MODEL_NAMES[r["model"]]) for r in agg]
        print("--- Finite-size scaling (k=1e-2) ---")
        for a in agg:
            print(f"  {MODEL_NAMES[a['model']]:14s} gd={a['gdot']:.0e} L={a['L']:3d} (n={a['n_seeds']}): "
                  f"sig={a['sigma']:.5f}+-{a['sem_sigma']:.5f} Gam={a['Gamma']:.4e} Dto={a['D_to_xy']:.4e} Dpl={a['D_pl_xy']:.4e} rho0={a['rho_step']:+.4f}")

    cfiles = sorted(glob.glob(os.path.join(data_dir, "corr_*.dat")))
    corr_sum = {}
    if cfiles:
        print("\n--- Correlation files summary ---")
        for cf in cfiles:
            bn = os.path.basename(cf)
            d = parse_corr_file(cf)
            entry = dict(meta=d["meta"], lagstat=d["lagstat"], mac=d["mac"][:8], c0={}, cr_decay={})
            print(f"\n  {bn} (L={int(d['meta'].get('L',0))}, k={d['meta'].get('k',0):.0e}, gd={d['meta'].get('gdot',0):.1e}):")
            for ls in d["lagstat"]:
                print(f"    lag wdt={ls['wdt']:6.2f}: Dto={ls['D_to']:.3e} Dpl={ls['D_pl']:.3e} C={ls['C']:+.3e} Dtot={ls['D_tot']:.3e} rho={ls['rho']:+.4f} kurt=({ls['k_to']:.1f},{ls['k_pl']:.1f},{ls['k_tot']:.1f})")
            if d["mac"]:
                m0, m1, m2 = d["mac"][0], (d["mac"][1] if len(d["mac"]) > 1 else None), (d["mac"][2] if len(d["mac"]) > 2 else None)
                print(f"    MAC tl=0: to_pl={m0['c_to_pl']:+.3e} to_to={m0['c_to_to']:.3e} pl_pl={m0['c_pl_pl']:.3e}"
                      + (f" | tl=1(dt={m1['dt']:.1f}): to_pl={m1['c_to_pl']:+.3e} pl_to={m1['c_pl_to']:+.3e}" if m1 else ""))
            for name in ("cto_pl", "cpl_to", "ediv_pl", "eap_pl", "epl_ap", "epl_pl"):
                for tl in (0, 1, 2):
                    if (name, tl) in d["c0"]:
                        dt_t, v0, v10, v01, v11 = d["c0"][(name, tl)]
                        entry["c0"][f"{name}_tl{tl}"] = dict(dt=dt_t, r0=v0, r10=v10, r01=v01, r11=v11)
                if (name, 1) in d["c0"]:
                    dt1, w0, w10, w01, w11 = d["c0"][(name, 1)]
                    v0 = d["c0"].get((name, 0), (0, 0, 0, 0, 0))[1]
                    # Check r-decay exponent of |m0|, |c4|, |s2| on r=2..12 at tl=1
                    dec_str = ""
                    cr1 = d["cr"].get((name, 1))
                    if cr1 is not None and len(cr1) >= 12:
                        r = cr1[:, 0]
                        bg = float(np.mean(cr1[15:, 1])) if len(cr1) > 15 else 0.0
                        s_m0, _, _ = fit_power(r, np.abs(cr1[:, 1] - bg), 2, 12)
                        s_s2, _, _ = fit_power(r, np.abs(cr1[:, 3]), 2, 12)
                        s_c4, _, _ = fit_power(r, np.abs(cr1[:, 4]), 2, 12)
                        entry["cr_decay"][name] = dict(bg_m0=bg, exp_m0_sub=s_m0, exp_s2=s_s2, exp_c4=s_c4,
                                                       r2=[float(x) for x in cr1[1]], r4=[float(x) for x in cr1[3]])
                        dec_str = f" | bg={bg:+.2e} r=4:(m0-bg={cr1[3,1]-bg:+.2e},s2={cr1[3,3]:+.2e},c4={cr1[3,4]:+.2e}) exp=({s_m0:.2f},{s_s2:.2f},{s_c4:.2f})"
                    print(f"    {name:7s} tl0 r0={v0:+.2e} | tl1({dt1:.1f}) r0={w0:+.2e} (1,0)={w10:+.2e} (0,1)={w01:+.2e} (1,1)={w11:+.2e}{dec_str}")
            # Measure P(x) pseudogap & h1 tail slope
            if d["px"] is not None:
                px = d["px"]
                th, the, nt = fit_power(px[:, 0], px[:, 1], 1e-3, 3e-2)
                entry["px_theta"] = dict(theta=th, err=the, n=nt)
                print(f"    P(x) low-x slope (1e-3..3e-2): theta={th:.3f}+-{the:.3f} (n={nt})")
            if d["h1"] is not None:
                h1 = d["h1"]
                al_to, ale_to, _ = fit_power(h1[:, 0], h1[:, 1], 2e-2, 3e-1)
                al_pl, ale_pl, _ = fit_power(h1[:, 0], h1[:, 2], 2e-2, 3e-1)
                entry["h1_tails"] = dict(to_exp=al_to, to_err=ale_to, pl_exp=al_pl, pl_err=ale_pl)
                print(f"    h1 tail slopes (0.02..0.3): TO={al_to:.3f}+-{ale_to:.3f}, PL={al_pl:.3f}+-{ale_pl:.3f}")
            corr_sum[bn] = entry
    summary["corr"] = corr_sum

    # ------------------------------------------------------------------
    # 5. Suite 5: Scalar EPM (bal_dipole vs mf_levy vs ind_gauss_fb) + unprojected diagnostic
    # ------------------------------------------------------------------
    print("\n" + "=" * 78)
    print("5. SCALAR 2D EPM (SPATIAL CORRELATIONS vs POISSON KICKS) & UNPROJECTED DIAGNOSTIC")
    print("=" * 78)
    fs = os.path.join(data_dir, "suite5_scalar.txt")
    if os.path.exists(fs):
        rows = parse_results_file(fs)
        fc_rows = [r for r in rows if abs(r["d_iso"] - 1.0) < 1e-6]
        dd_rows = [r for r in rows if abs(r["d_iso"]) < 1e-6]
        if fc_rows:
            agg = agg_extra(fc_rows, ["gdot", "model"])
            lk = {(a["gdot"], a["model"]): a for a in agg}
            summary["scalar_flow"] = [dict(r, model_name=MODEL_NAMES[r["model"]]) for r in agg]
            print("--- Scalar flow curve (L=64, k=1e-2, d_div=1, d_iso=1) ---")
            print("  gdot     | bd sig    Gam       | mf sig    Gam       | ig sig    Gam       | bd/mf  mf/ig  bd/ig")
            for gd in sorted({a["gdot"] for a in agg}):
                bd, mf, ig = lk.get((gd, 2)), lk.get((gd, 13)), lk.get((gd, 12))
                if bd and mf and ig:
                    print(f"  {gd:8.2e} | {bd['sigma']:.5f} {bd['Gamma']:.3e} | {mf['sigma']:.5f} {mf['Gamma']:.3e} | {ig['sigma']:.5f} {ig['Gamma']:.3e} | {bd['sigma']/mf['sigma']:5.2f}  {mf['sigma']/ig['sigma']:5.2f}  {bd['sigma']/ig['sigma']:5.2f}")
        if dd_rows:
            agg = agg_extra(dd_rows, ["d_div", "model", "gdot"])
            lk = {(a["d_div"], a["model"]): a for a in agg}
            summary["scalar_ddiv"] = [dict(r, model_name=MODEL_NAMES[r["model"]]) for r in agg]
            gd_dd = dd_rows[0]["gdot"]
            print(f"\n--- Scalar d_div sweep (L=64, k=1e-2, gd={gd_dd:.0e}, d_iso=0) ---")
            for dd in sorted({a["d_div"] for a in agg}):
                bd, mf, ig = lk.get((dd, 2)), lk.get((dd, 13)), lk.get((dd, 12))
                if bd and mf and ig:
                    print(f"  dd={dd:4.1f}: bd={bd['sigma']/bd['gdot']:6.1f} (Gam={bd['Gamma']:.3e}) | mf={mf['sigma']/mf['gdot']:6.1f} (Gam={mf['Gamma']:.3e}) | ig={ig['sigma']/ig['gdot']:6.1f} (Gam={ig['Gamma']:.3e}) | bd/mf={bd['sigma']/mf['sigma']:.2f} mf/ig={mf['sigma']/ig['sigma']:.2f}")

    fu = os.path.join(data_dir, "suite5_diag_unproj.txt")
    if os.path.exists(fu):
        rows = parse_results_file(fu)
        summary["diag_unproj"] = [dict(r, model_name=MODEL_NAMES[r["model"]]) for r in rows]
        print("\n--- Diagnostic: unprojected ind_gauss / ind_shuffled instability ---")
        for r in rows:
            print(f"  {MODEL_NAMES[r['model']]:13s} sig={r['sigma']:.5f} Gam={r['Gamma']:.4e} s2={r['s2_mean']:.3f} Dto={r['D_to_xy']:.3e} Dpl={r['D_pl_xy']:.3e}")

    # Optional high-SNR d_div supplement
    fh = os.path.join(data_dir, "suite3_ddiv_hisnr.txt")
    if os.path.exists(fh):
        rows = parse_results_file(fh)
        agg = agg_extra(rows, ["d_iso", "d_div", "model", "gdot"])
        lk = {(a["d_iso"], a["d_div"], a["model"]): a for a in agg}
        summary["ddiv_hisnr"] = [dict(r, model_name=MODEL_NAMES[r["model"]]) for r in agg]
        print("\n--- High-SNR d_div check (k=1e-2, gd=4e-3) ---")
        for diso in sorted({a["d_iso"] for a in agg}):
            for dd in sorted({a["d_div"] for a in agg if a["d_iso"] == diso}):
                bd, ig = lk.get((diso, dd, 2)), lk.get((diso, dd, 12))
                if bd and ig:
                    r = bd["sigma"] / ig["sigma"]
                    re = sem_ratio(bd["sigma"], bd["sem_sigma"], ig["sigma"], ig["sem_sigma"])
                    print(f"  di={diso:.1f} dd={dd:.1f}: bd={bd['sigma']:.5f}+-{bd['sem_sigma']:.5f} ig={ig['sigma']:.5f}+-{ig['sem_sigma']:.5f} bd/ig={r:.3f}+-{re:.3f}")

    if out_json:
        with open(out_json, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"\nSaved summary JSON to {out_json}")
    return summary


if __name__ == "__main__":
    d = find_data_dir()
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(d, "data_summary.json")
    run_all(d, out)
