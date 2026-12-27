#!/usr/bin/env python3
"""Reanalyse PC-013896 from the published lag rows, with no network or raw logs.

Rates are dimensionless Gamma/T^4. The target is the fixed N_f=2+1 scenario.
No comparison data from 4D QCD enter the fit. Run after analyze_spacing.py.
"""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit

import running_and_matching as rm

HERE = Path(__file__).resolve().parent
INPUTS = HERE / "inputs"
# Moore & Tassler, arXiv:1011.1167, (1.3)-(1.5), (4.1), Table III.
KAPPA_OVD_MT = 132.0 / 27.0
KAPPA_OVD_MT_ERR = 4.0 / 27.0
C_OA_SU3 = 0.10232
# Hamiltonian rows covering A from 0.60 up to the low-sigma fit spacing 1.50.
MT_HAM = [(0.60, 7.81, 0.20), (0.75, 8.51, 0.16), (1.00, 9.18, 0.23),
          (1.20, 10.41, 0.22), (1.50, 11.45, 0.26)]
HAM_MIN, HAM_MAX = MT_HAM[0][1], MT_HAM[-1][1]
# M. Barroso, G. D. Moore and J. H. Weber, Lattice 2023 poster,
# "Sphaleron Rate from Lattice Gauge Theory", Eq. (7), Fig. 4. Preliminary.
POSTER = dict(A=14.6, A_error=0.6, B=1.6, C=23.7, C_error=2.5,
              Tmin_GeV=0.2, Tmax_GeV=3.0,
              url="https://indico.fnal.gov/event/57249/contributions/270661/"
                  "attachments/169511/227503/PosterLattice2023.pdf")
# Bonanno, D'Angelo, D'Elia, Maio & Naviglio, arXiv:2308.01287, Table II.
DATA_2308 = [(0.230, 0.310, 0.080), (0.300, 0.165, 0.040), (0.365, 0.115, 0.030),
             (0.430, 0.065, 0.020), (0.570, 0.045, 0.012)]
# Barroso Mancha & Moore, arXiv:2210.05507, Table 2 (pure glue at Nt=10).
TC_PURE = 0.2874
DATA_2210 = [(x * TC_PURE, y, e) for x, y, e in
             [(1.3, .061, .002), (2., .029, .002), (3., .016, .001),
              (4., .0115, .0006), (5., .0080, .0003), (7., .0069, .0007),
              (10., .0043, .0002), (20., .0027, .0003)]]

KEY_T = [0.50, 0.57, 0.60, 0.80, 1., 1.15, 1.5, 2., 2.5, 3., 5., 10.,
         100., 1e5, 1e10, 1e12]
# 50 MeV steps, plus the 570 MeV anchor. All are exact ancillary rows.
MATCH_T = sorted({t / 1000 for t in range(500, 10001, 50)} | {0.57})


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_ancillary():
    with (INPUTS / "bonanno_ancillary.csv").open() as f:
        return {int(r["T_MeV"]): {key: float(r[key]) for key in
                ("ans_log", "err_log", "ans_pow", "err_pow")} for r in csv.DictReader(f)}


def summarize_run(run):
    """Original finite-lag selector and alternative diagonal WLS, from lag data."""
    lags = run["lags"]
    stop = run["t_meas"]
    target = min(16.0, max(4.0, 0.45 * stop))
    best = min(lags, key=lambda row: abs(row["dt_lag"] - target))
    a = run["a_Ncg2T"]
    power = 5 if run["mode"] == "overdamped" else 4
    fac = (1 - C_OA_SU3 * a)**power
    st = {"bodeker": run["sigma_a"] / a, "hamiltonian": 0.0, "overdamped": None}[run["mode"]]
    # As in the submitted analysis, retain its conversion from the chosen
    # printed lag (gamma and MSD are rounded separately). Lags are correlated.
    subset = [d for d in lags if 4 <= d["dt_lag"] <= .75 * stop and d["msd_err"] > 0]
    if len(subset) < 2:
        subset = [d for d in lags if d["dt_lag"] >= 2 and d["msd_err"] > 0]
    t, y, err = np.array([[d["dt_lag"], d["msd"], d["msd_err"]] for d in subset]).T
    w = 1.0 / err**2
    tbar, ybar = np.average(t, weights=w), np.average(y, weights=w)
    variance = np.sum(w * (t - tbar)**2)
    slope = np.sum(w * (t - tbar) * (y - ybar)) / variance
    conv = fac * best["gamma_alpha"] * best["dt_lag"] / best["msd"]
    rec = {k: v for k, v in run.items() if k != "lags"}
    rec.update(
        L_Ncg2T=run["Ns"] * a, sigma_tilde=st,
        plateau_dt_lag=best["dt_lag"], lag_steps=best["lag"],
        gamma_bare=best["gamma_alpha"], gamma_bare_err=best["gamma_alpha_err"],
        gamma_oa=best["gamma_alpha"] * fac, gamma_oa_err=best["gamma_alpha_err"] * fac,
        slope_oa=float(conv * slope), slope_oa_err=float(conv / math.sqrt(variance)),
        c0_offset=float(ybar - tbar * slope), end_gamma_oa=run["end_gamma_bare"] * fac,
        end_gamma_oa_err=run["end_gamma_bare_err"] * fac, fac_oa=fac,
    )
    rec["in_fit"] = (rec["mode"] == "bodeker" and a <= 2.0 and rec["L_Ncg2T"] >= 16
                     and not rec["file"].startswith("conv_") and rec["gamma_oa_err"] > 0)
    return rec


def curve(st, G, kappa=KAPPA_OVD_MT, p=2.0):
    return (G**(-p) + (st / kappa)**p)**(-1.0 / p)


def fit(rows, field="gamma_oa", free="none", p=2.0):
    x, y, e = np.array([[r["sigma_tilde"], r[field], r[field + "_err"]] for r in rows]).T
    if free == "kappa":
        fun = lambda z, g, k: curve(z, g, kappa=k)
        names, guess = ["G0", "kappa_ovd"], [7.5, 4.9]
    elif free == "p":
        fun = lambda z, g, power: curve(z, g, p=power)
        names, guess = ["G0", "p"], [7.5, 2.0]
    elif free == "none":
        fun = lambda z, g: curve(z, g, p=p)
        names, guess = ["G0"], [7.5]
    else:
        raise ValueError(free)
    pars, cov = curve_fit(fun, x, y, p0=guess, sigma=e, absolute_sigma=True,
                          bounds=(1e-6, np.inf), ftol=1e-13, xtol=1e-13, gtol=1e-13)
    out = {name: float(v) for name, v in zip(names, pars)}
    out.update({name + "_err": float(v) for name, v in zip(names, np.sqrt(np.diag(cov)))})
    out.update(chi2=float(np.sum(((y - fun(x, *pars)) / e)**2)), dof=len(x) - len(pars))
    return out


def fit_all(runs):
    selected = [r for r in runs if r["in_fit"]]
    low = sorted([r for r in selected if r["sigma_tilde"] < .29], key=lambda r: r["sigma_tilde"])
    if (len(runs), len(selected), len(low)) != (33, 23, 4) or {r["a_Ncg2T"] for r in low} != {1.5}:
        raise ValueError("Unexpected archival fit sample")
    cuts = dict(total=len(runs), fitted=len(selected), below_0p29=[
        {k: r[k] for k in ("file", "sigma_tilde", "a_Ncg2T", "Ns", "gamma_oa", "gamma_oa_err")}
        for r in low])
    base = fit(selected)
    base["sigma_star"] = KAPPA_OVD_MT / base["G0"]
    fits = dict(pade_p2_fixed_MT=base,
                slope_p2_fixed_MT=fit(selected, "slope_oa"),
                pade_free_p_fixed_MT=fit(selected, free="p"),
                pade_p2_free_kappa_ovd=fit(selected, free="kappa"),
                slope_p2_free_kappa_ovd=fit(selected, "slope_oa", free="kappa"),
                pade_p1_fixed_MT=fit(selected, p=1.0),
                no_pilot=fit([r for r in selected if not r["file"].startswith("pilot_")]),
                a_le_1p5=fit([r for r in selected if r["a_Ncg2T"] <= 1.5]),
                only_below_0p29=fit(low))
    return cuts, fits


def rate(r, g0):
    return r["alpha_s"]**4 * curve(r["sigma_over_Ncg2T"], g0)


def plateau_scenarios(fits):
    """Keep the original fit. Enlarge its sensitivity range with separate spacing data."""
    slope = fits["slope_p2_fixed_MT"]["G0"]
    G = fits["pade_p2_fixed_MT"]["G0"]
    spacing = []
    with (HERE / "spacing_check.csv").open() as f:
        for row in csv.DictReader(f):
            if int(row["lag_steps"]) != 8:
                continue
            st, F = float(row["sigma_tilde"]), float(row["gamma_oa"])
            if st != .10 or float(row["lag_Ncg2T"]) != 12. or not 0 < F < KAPPA_OVD_MT/st:
                raise ValueError("Unexpected independent spacing data")
            g = (F**-2 - (st/KAPPA_OVD_MT)**2)**(-.5)
            spacing.append(dict(A=float(row["a_Ncg2T"]), F=F, G=g, chains=int(row["chains"])))
    if [r["A"] for r in spacing] != [1.2, 1.5, 2.0]:
        raise ValueError("Missing independent spacing comparison")
    values = [G, slope, HAM_MIN, HAM_MAX] + [r["G"] for r in spacing]
    return dict(low_slope=slope, nominal=G, Hamiltonian_low=HAM_MIN, high_Hamiltonian=HAM_MAX,
                independent_spacing=spacing, lower=min(values), upper=max(values))


def model_values(T, fits, scenarios, model="Nf2p1"):
    """Hold two inputs fixed while varying the third. No probabilistic band."""
    base = fits["pade_p2_fixed_MT"]
    G, err = base["G0"], base["G0_err"]
    g_low, g_high = scenarios["lower"], scenarios["upper"]
    r4, rc, r1 = [rm.compute_row(T, mult, model, "NLL_sc", 1) for mult in (4., 2., 1.)]
    central = rate(rc, G)
    low, high = rate(r4, G), rate(r1, G)
    if not low <= central <= high:
        raise ValueError(f"Scale ordering failed for {T} and {model}")
    st = rc["sigma_over_Ncg2T"]
    return dict(
        c=central, alpha_s=rc["alpha_s"], sigma_tilde=st, g=rc["g"],
        mD_LO_T=rc["mD_LO_over_T"], F=curve(st, G),
        mu4piT=low, mu1piT=high,
        fit_lo=rate(rc, G - err), fit_hi=rate(rc, G + err),
        plateau_lo=rate(rc, g_low), plateau_hi=rate(rc, g_high),
        G0_slope=rate(rc, scenarios["low_slope"]), G0_7p81=rate(rc, HAM_MIN),
        G0_11p45=rate(rc, HAM_MAX),
        scale_plateau_lo=rate(r4, g_low), scale_plateau_hi=rate(r1, g_high),
        MT_c=rc["Gamma_sph_MT_over_T4"], ratio_to_MT=central / rc["Gamma_sph_MT_over_T4"],
    )


def poster_values(T, row=None):
    """Eq. (7) at N_tau -> infinity, with our fixed-nf=3 coupling convention."""
    if not POSTER["Tmin_GeV"] <= T <= POSTER["Tmax_GeV"]:
        raise ValueError("This comparison is confined to the reported temperature range")
    alpha = rm.alpha_s_nf3(POSTER["B"] * math.pi * T)
    val = POSTER["A"] * alpha**4
    err = POSTER["A_error"] * alpha**4
    ratios = {"poster_over_c": "c", "poster_over_scale_hi": "mu1piT",
              "poster_over_plateau_hi": "plateau_hi",
              "poster_over_scale_plateau_hi": "scale_plateau_hi"}
    out = dict(T_GeV=T, alpha_1p6piT=alpha, poster=val, poster_coeff_err=err)
    for k in ["c", "mu4piT", "mu1piT", "plateau_lo", "plateau_hi", "scale_plateau_lo", "scale_plateau_hi"]:
        out[k] = row[k] if row else None
    for key, denom in ratios.items():
        out[key] = val / row[denom] if row else None
    return out


def comparison(T, row, ancillary):
    # No nearest-grid extrapolation. Only use the published temperature.
    m = round(T * 1000)
    if abs(T * 1000 - m) > 1e-8:
        raise ValueError(T)
    data = ancillary[m]
    out = {"T_GeV": T, **{k: row[k] for k in
           ("c", "mu4piT", "mu1piT", "plateau_lo", "plateau_hi",
            "scale_plateau_lo", "scale_plateau_hi")}, **data}
    for name in ("log", "pow"):
        val, err = data["ans_" + name], data["err_" + name]
        out[name + "_over_c"] = val / row["c"]
        out[name + "_inside_scale"] = row["mu4piT"] <= val <= row["mu1piT"]
        # Original log-distance statistic, an extrapolation-only diagnostic.
        # This is NOT a significance or probability for the physical theory.
        for edge in ["mu4piT", "scale_plateau_lo"]:
            out[name + "_over_" + edge] = val / row[edge]
            out[name + "_log_gap_" + edge] = math.log(row[edge] / val) / (err / val)
    return out


def main():
    records = json.loads((INPUTS / "lattice_lags.json").read_text())
    runs = [summarize_run(r) for r in records]
    cuts, fits = fit_all(runs)
    write_csv(HERE / "lattice_runs_summary.csv", runs)
    print("Fit selection", cuts)
    print("Fits", json.dumps(fits, indent=2), flush=True)
    scenarios = plateau_scenarios(fits)
    print("Plateau sensitivity", scenarios)
    ancillary = read_ancillary()
    # First make the table at the stated temperatures, including 3 GeV.
    rates = {T: model_values(T, fits, scenarios) for T in KEY_T}
    write_csv(HERE / "rates_2p1.csv", [dict(T_GeV=T, **r) for T, r in rates.items()])
    ptemp = sorted({t / 1000 for t in range(200, 3001, 50)} |
                   {t for t, _, _ in DATA_2308})
    # Other tabulated points and low-temperature anchors for comparison.
    for T in MATCH_T:
        if T not in rates:
            rates[T] = model_values(T, fits, scenarios)
    poster = {T: poster_values(T, rates.get(T)) for T in ptemp}
    write_csv(HERE / "poster_comparison.csv", list(poster.values()))
    comp = {T: comparison(T, rates[T], ancillary) for T in MATCH_T}
    write_csv(HERE / "extrapolation_check.csv", list(comp.values()))
    bridge = []
    for T in KEY_T:
        c = comp.get(T)
        r = rates[T].copy()
        r["c_2loop_mE"] = rate(rm.compute_row(T, 2., "Nf2p1", "NLL_sc", 2),
                               fits["pade_p2_fixed_MT"]["G0"])
        pure = model_values(T, fits, scenarios, "Nf0")
        sm = model_values(T, fits, scenarios, "SM")
        bridge.append(dict(T_GeV=T, Nf2p1_EFT=r, Nf0_EFT=pure, SM_EFT=sm,
                           ratio_Nf2p1_Nf0_EFT=r["c"] / pure["c"],
                           ratio_SM_Nf0_EFT=sm["c"] / pure["c"],
                           poster=poster.get(T),
                           ans_log=[c["ans_log"], c["err_log"]] if c else None,
                           ans_pow=[c["ans_pow"], c["err_pow"]] if c else None))
    bench = []
    for model, data in [("Nf2p1", DATA_2308), ("Nf0", DATA_2210)]:
        for T, y, e in data:
            r = model_values(T, fits, scenarios, model)
            bench.append(dict(model=model, T_GeV=T, data=y, data_err=e, **r, data_over_c=y / r["c"]))
    match = [r for t, r in comp.items() if t >= .57]
    csummary = dict(count=len(match), log_inside_scale=sum(r["log_inside_scale"] for r in match),
                    first=match[0], last=match[-1])
    summary = dict(
        selection=cuts, kappa_ovd_MT=[KAPPA_OVD_MT, KAPPA_OVD_MT_ERR],
        fits=fits, Hamiltonian_comparators=MT_HAM, poster_parameters=POSTER,
        plateau_scenarios=scenarios,
        data_2308=DATA_2308, data_2210=DATA_2210, benchmark_comparison=bench,
        ancillary_scan=csummary, bridge_table=bridge, lattice_runs=runs)
    (HERE / "matching_summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    for T in (1., 2., 3.):
        print("Poster", poster[T])
    print("Log curve within scale endpoints", csummary["log_inside_scale"], "of", len(match))
    print("Wrote fit summaries, rates_2p1.csv, poster_comparison.csv and extrapolation_check.csv")


if __name__ == "__main__":
    main()
