#!/usr/bin/env python3
"""Numerical checks independent of the main fitting and running routines.

Read the published inputs and analysis outputs. No network or simulations.
This verifies numerical consistency, not the validity of the model as QCD.
"""
import csv
import hashlib
import json
import math
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import lambertw, zeta

HERE = Path(__file__).resolve().parent
K = 132.0 / 27
PI = math.pi
LAM = 0.338
Z3 = float(zeta(3., 1.))
B0, B1, B2, B3 = 9., 64., 3863./6, 140599./18 + 3560*Z3
M0, M1, M2 = 4., 182./3, 8885./9 - 160*Z3


def read(name):
    with (HERE / name).open() as fp:
        return list(csv.DictReader(fp))


def reject_nan(text):
    raise ValueError("Nonfinite value in JSON: " + text)


def load(name):
    return json.loads((HERE / name).read_text(), parse_constant=reject_nan)


def close(a, b, tol=2e-8):
    if not math.isclose(float(a), float(b), rel_tol=tol, abs_tol=1e-15):
        raise ValueError(f"{a} differs from {b} (relative tolerance {tol})")


def require(test, msg):
    if not test:
        raise ValueError(msg)


def poly(a):
    return B0 + a * (B1 + a * (B2 + a * B3))


@lru_cache(maxsize=4096)
def independent_alpha(mu):
    # Invert the integrated four-loop equation with the asymptotic Lambda
    # convention, without an expansion at finite mu. The integrand is
    # 1/(B0 x^2) - B1/(B0^2 x) - 1/(x^2 poly(x)), after cancellation.
    def finite(x):
        return (B0*B2-B1**2 + (B0*B3-B1*B2)*x - B1*B3*x*x)/(B0**2*poly(x))
    def residual(a):
        val = 1./(B0*a) + B1/B0**2*math.log(B0*a) + quad(finite, 0., a, epsabs=1e-13)[0]
        return val - 2*math.log(mu/LAM)
    return 4*PI*brentq(residual, 1e-6, .1, xtol=1e-16)


@lru_cache(maxsize=4096)
def independent_inputs(T, multiple):
    """Quadrature for mass running, alternative Fermi integral and a Lambert W root."""
    mu = multiple*PI*T
    alpha = independent_alpha(mu)
    # d ln m / da = gamma_m(a) / (-beta(a)), a = alpha_s/(4 pi).
    def dlogm(a):
        return (M0 + M1*a + M2*a*a)/(a*poly(a))
    m = .0934*math.exp(quad(dlogm, independent_alpha(2.)/(4*PI), alpha/(4*PI),
                             epsabs=1e-12, epsrel=1e-12)[0])
    x = m/T
    # Integrate by parts once in h_F, keeping finite m_s even at very high T.
    def quark(y):
        w = math.hypot(x, y)
        return (2*y*y + x*x)*(math.exp(-w)/(1+math.exp(-w)))/(w*PI**2)
    phi = quad(quark, 0., math.inf, epsabs=1e-13, epsrel=1e-12, limit=120)[0]
    g2 = 4*PI*alpha
    mD = math.sqrt(g2*(1 + 1./3 + phi))
    gamma = 3*alpha*lambertw(math.exp(3.041)*mD/(3*alpha)).real
    return alpha, mD, mD**2/(9*g2*gamma)


def independently_fit(samples):
    """Solve the one-dimensional normal equation and evaluate the Gauss-Newton error."""
    s, y, err = np.asarray(samples).T
    def normal(G):
        u = 1 + (s*G/K)**2
        return np.sum((G/np.sqrt(u) - y) * u**(-1.5) / err**2)
    G = brentq(normal, 2., 18., xtol=1e-13)
    u = 1 + (s*G/K)**2
    dG = 1/math.sqrt(np.sum(u**(-3) / err**2))
    chi2 = np.sum(((G/np.sqrt(u) - y)/err)**2)
    return G, dG, chi2


def check_fits(summary):
    runs = load("inputs/lattice_lags.json")
    output = {r["file"]: r for r in read("lattice_runs_summary.csv")}
    require(len(runs) == len(output) == 33 and sum(len(r["lags"]) for r in runs) == 237,
            "Unexpected lag sample")
    chosen, slopes, small = [], [], []
    for r in runs:
        dest = output[r["file"]]
        a = r["a_Ncg2T"]
        power = 5 if r["mode"] == "overdamped" else 4
        mult = (1-.10232*a)**power
        lags = r["lags"]
        # The archived table contains both the displacement and the bare
        # rate. Allow half a unit of rounding at each printed precision.
        for d in lags:
            factor = (12*PI/a)**power / (r["Ns"]**3 * d["dt_lag"])
            for suffix in ["", "_err"]:
                discrepancy = abs(d["msd"+suffix] * factor - d["gamma_alpha"+suffix])
                require(discrepancy <= .000005*factor + .0005 + 1e-12,
                        f"Displacement/rate mismatch at lag {d['lag']} of {r['file']}")
        target = np.clip(.45*r["t_meas"], 4, 16)
        point = lags[int(np.argmin([abs(row["dt_lag"]-target) for row in lags]))]
        y, e = point["gamma_alpha"]*mult, point["gamma_alpha_err"]*mult
        close(point["lag"], dest["lag_steps"])
        close(y, dest["gamma_oa"])
        close(e, dest["gamma_oa_err"])
        keep = (r["mode"] == "bodeker" and a <= 2. and a*r["Ns"] >= 16
                and not r["file"].startswith("conv_"))
        require(keep == (dest["in_fit"] == "True"), "Selection mismatch")
        if not keep:
            continue
        st = r["sigma_a"]/a
        chosen.append((st, y, e))
        if st < .29:
            small.append((round(st, 4), a, r["Ns"]))
        # WLS with intercept via a whitened design and QR decomposition.
        use = [d for d in lags if 4 <= d["dt_lag"] <= .75*r["t_meas"] and d["msd_err"] > 0]
        if len(use) < 2:
            use = [d for d in lags if d["dt_lag"] >= 2 and d["msd_err"] > 0]
        w = np.array([1 / d["msd_err"] for d in use])
        design = np.stack([w, w*np.array([d["dt_lag"] for d in use])], axis=1)
        rhs = w*np.array([d["msd"] for d in use])
        q, R = np.linalg.qr(design)
        c0, slope = np.linalg.solve(R, q.T @ rhs)
        dslope = np.linalg.norm(np.linalg.inv(R)[1])
        conv = y*point["dt_lag"]/point["msd"]
        close(c0, dest["c0_offset"])
        close(conv*slope, dest["slope_oa"])
        close(conv*dslope, dest["slope_oa_err"])
        slopes.append((st, conv*slope, conv*dslope))
    require(len(chosen) == 23 and sorted(small) == [(x, 1.5, 12) for x in (.04, .08, .10, .15)],
            "Low-conductivity coverage mismatch")
    largest = max(st for st, _, _ in chosen)
    top, = [r for r in runs if output[r["file"]]["in_fit"] == "True"
            and r["sigma_a"]/r["a_Ncg2T"] == largest]
    fac = (1-.10232*top["a_Ncg2T"])**4
    print(f"Largest fitted conductivity {largest:g}, overdamped F = {K/largest:.6f}")
    for d in top["lags"]:
        if d["dt_lag"] in (16, 32):
            print(f"  lag {d['dt_lag']:g}: F = {fac*d['gamma_alpha']:.6f}"
                  f" +/- {fac*d['gamma_alpha_err']:.6f}")
    base = independently_fit(chosen)
    alt = independently_fit(slopes)
    for name, result in [("pade_p2_fixed_MT", base), ("slope_p2_fixed_MT", alt)]:
        fit = summary["fits"][name]
        for key, v in zip(["G0", "G0_err", "chi2"], result):
            close(fit[key], v, 5e-7)
        print(f"{name}: G0 = {result[0]:.6f} +/- {result[1]:.6f}, chi2 = {result[2]:.6f}/22")
    print("Verified 237 lag conversions in 33 runs, 23 selected, all four below 0.29 at A = 1.5")
    return base[0], base[1], alt[0]


def estimate(alpha, s, G):
    return alpha**4 * G / math.hypot(1., G*s/K)


def check_rates(summary, G, dG, slope, low, high):
    table = read("rates_2p1.csv")
    thermal = {(float(r["T_GeV"]), float(r["mu_mult_piT"])): r for r in read("pert_tables.csv")
               if r["model"] == "Nf2p1" and r["order_mD"] == "1" and r["scheme"] == "NLL_sc"}
    require([float(r["T_GeV"]) for r in table] == [v["T_GeV"] for v in summary["bridge_table"]],
            "Key temperature grids differ")
    diffs = dict(alpha=0., mass=0., sigma=0., rate=0.)
    def track(key, a, b):
        diffs[key] = max(diffs[key], abs(a/b - 1))
    for row, obj in zip(table, summary["bridge_table"]):
        T = float(row["T_GeV"])
        for key in row:
            if key != "T_GeV":
                close(row[key], obj["Nf2p1_EFT"][key])
        for mu, keylist in [(1, [("mu1piT", G), ("scale_plateau_hi", high)]),
                            (2, [("c", G), ("fit_lo", G-dG), ("fit_hi", G+dG),
                                 ("plateau_lo", low), ("plateau_hi", high), ("G0_slope", slope),
                                 ("G0_7p81", 7.81), ("G0_11p45", 11.45)]),
                            (4, [("mu4piT", G), ("scale_plateau_lo", low)])]:
            p = thermal[T, mu]
            alpha, m, s = (float(p[k]) for k in ["alpha_s", "mD_LO_over_T", "sigma_over_Ncg2T"])
            direct = independent_inputs(T, mu)
            for name, val, reference in zip(["alpha", "mass", "sigma"], [alpha, m, s], direct):
                track(name, val, reference)
            close(3*alpha*lambertw(math.exp(3.041)*m/(3*alpha)).real, p["gamma_over_T"])
            for key, plateau in keylist:
                close(estimate(alpha, s, plateau), row[key], 5e-7)
                track("rate", float(row[key]), estimate(direct[0], direct[2], plateau))
            if mu == 2:
                close(alpha, row["alpha_s"])
                close(s, row["sigma_tilde"])
                close(alpha**4*K/s, row["MT_c"])
                close(float(row["c"])/float(row["MT_c"]), row["ratio_to_MT"])
            require(p["nf_run"] == "3", "Flavor threshold found in fixed-three-flavor table")
    print("Max relative deviations from independent RG, mass, integral and root calculation:")
    print("  " + ", ".join(f"{k}={v:.3g}" for k, v in diffs.items()))
    require(diffs["rate"] < .0005, "Check finite-seed RG deviations")
    return {float(r["T_GeV"]): r for r in table}


def check_comparisons(table, G, low, high):
    posters = read("poster_comparison.csv")
    extrapolations = read("extrapolation_check.csv")
    grid = {int(row["T_MeV"]): row for row in read("inputs/bonanno_ancillary.csv")}
    check_t = {r/1000 for r in range(500, 10001, 50)} | {.57}
    require([float(r["T_GeV"]) for r in extrapolations] == sorted(check_t), "Temperature grid mismatch")
    poster_t = {t/1000 for t in range(200, 3001, 50)} | {.23, .365, .43, .57}
    require([float(r["T_GeV"]) for r in posters] == sorted(poster_t), "Poster range mismatch")
    maxdiff = 0.
    by_T = {}
    for row in posters:
        T = float(row["T_GeV"])
        a = float(row["alpha_1p6piT"])
        val, err = 14.6*a**4, .6*a**4
        close(row["poster"], val)
        close(row["poster_coeff_err"], err)
        maxdiff = max(maxdiff, abs(val/(14.6*independent_alpha(1.6*PI*T)**4)-1))
        if T < .5:
            require(not row["c"], "Comparison outside stated model range")
            continue
        by_T[T] = row
        for col, den in [("poster_over_c", "c"), ("poster_over_scale_hi", "mu1piT"),
                         ("poster_over_plateau_hi", "plateau_hi"),
                         ("poster_over_scale_plateau_hi", "scale_plateau_hi")]:
            close(row[col], val / float(row[den]))
            if T in table:
                close(row[den], table[T][den])
        if T >= 1:
            require(max(float(row["mu1piT"]), float(row["plateau_hi"]))
                    < val < float(row["scale_plateau_hi"]),
                    "Unexpected poster comparison")
        if T in (1., 2., 3.):
            print(f"T = {T:g} GeV: poster {val:.7g} +/- {err:.4g},"
                  f" poster/central {float(row['poster_over_c']):.6f},"
                  f" poster/upper scale {float(row['poster_over_scale_hi']):.6f}")
    print(f"Poster: maximum relative shift with integrated four-loop coupling = {maxdiff:.3g}")
    require(maxdiff < .0008, "Poster running mismatch")
    count, grid_diff = 0, 0.
    for r in extrapolations:
        T = float(r["T_GeV"])
        anc = grid[round(T*1000)]
        for field in ["ans_log", "err_log", "ans_pow", "err_pow"]:
            close(anc[field], r[field])
        # Recompute *all* model columns independently, including temperatures
        # between the selected values in rates_2p1.csv.
        for mult, scenarios in ((1, (("mu1piT", G), ("scale_plateau_hi", high))),
                                (2, (("c", G), ("plateau_lo", low), ("plateau_hi", high))),
                                (4, (("mu4piT", G), ("scale_plateau_lo", low)))):
            alpha, _, sigma = independent_inputs(T, mult)
            for field, value in scenarios:
                ref = estimate(alpha, sigma, value)
                grid_diff = max(grid_diff, abs(float(r[field])/ref - 1.))
        for kind in ("log", "pow"):
            v, e = float(anc["ans_"+kind]), float(anc["err_"+kind])
            inside = float(r["mu4piT"]) <= v <= float(r["mu1piT"])
            require(r[kind+"_inside_scale"] == str(inside), "Grid membership mismatch")
            for col in ("c", "mu4piT", "scale_plateau_lo"):
                edge = float(r[col])
                close(v/edge, r[kind+"_over_"+col])
                if col != "c":
                    close(math.log(edge/v)*v/e, r[kind+"_log_gap_"+col])
        for col in ["c", "mu1piT", "mu4piT", "plateau_hi", "plateau_lo",
                    "scale_plateau_hi", "scale_plateau_lo"]:
            if T in by_T:
                close(r[col], by_T[T][col])
            if T in table:
                close(r[col], table[T][col])
        if T >= .57:
            require(float(r["mu4piT"]) < float(r["ans_log"]) < float(r["mu1piT"]),
                    "Log curve outside scale variation")
            count += 1
        if T in (5., 10.):
            v, e = float(r["ans_pow"]), float(r["err_pow"])
            gap = []
            for edge in ["mu4piT", "scale_plateau_lo"]:
                lo = float(r[edge])
                gap.append(math.log(lo/v)*v/e)
                close(r["pow_log_gap_"+edge], gap[-1])
            print(f"T = {T:g} GeV: power log distances {gap[0]:.4f}, {gap[1]:.4f}")
    require(count == 190, "Unexpected number of logarithmic comparisons")
    require(grid_diff < .0005, "Full-grid running mismatch")
    print(f"Independent calculation on {len(extrapolations)} temperatures at three scales:"
          f" maximum relative rate shift = {grid_diff:.3g}")
    print(f"Verified {len(posters)} preliminary-fit rows and {count} logarithmic comparisons")


def check_spacing(summary, G, slope):
    """Recompute the separate test by array differences and a chain jackknife."""
    rows = read("spacing_check.csv")
    reports = load("spacing_chains.json")
    count = len(reports["15"])
    files = list((HERE / "inputs" / "spacing").glob("N*_chain*.csv"))
    require(len(files) == count*3 and len(rows) == 18, "Unexpected sample size")
    seeds = set()
    scenarios = summary["plateau_scenarios"]
    variations = [slope, G, 7.81, 11.45]
    for field, val in zip(("low_slope", "nominal", "Hamiltonian_low", "high_Hamiltonian"), variations):
        close(scenarios[field], val, 5e-7)
    for n in (15, 12, 9):
        histories = []
        A = 18/n
        for i, run in enumerate(reports[str(n)], start=1):
            seed = 13896000 + 100*n + i
            require(run["seed"] == seed and seed not in seeds, "Inconsistent seed")
            seeds.add(seed)
            params = run["parameters"]
            for key, ref in {"a_g2T": A/3, "sigma_a": .1*A, "tau_cool": 1.6875/A**2,
                             "t_therm": 60/A, "dt": .075/A, "dt_meas": 1.5/A,
                             "t_meas": 24/A, "seed": seed}.items():
                close(params[key], ref)
            data = np.loadtxt(HERE / f"inputs/spacing/N{n:02d}_chain{i:02d}.csv",
                              skiprows=2, delimiter=",")
            histories.append(data[:, 3].reshape(2, 17))
        hist = np.array(histories)
        require(hist.shape == (count, 2, 17), "Inconsistent chain lengths")
        if n == 12:
            check_cooling(hist, reports[str(n)])
        selected = {int(r["lag_steps"]): r for r in rows if int(r["Ns"]) == n}
        for lag in [1, 2, 4, 8, 12, 16]:
            r = selected[lag]
            require(int(r["chains"]) == count and int(r["windows"]) == 2*count,
                    "Inconsistent chain count")
            close(r["sigma_tilde"], .1)
            close(r["a_Ncg2T"], A)
            close(r["lag_Ncg2T"], 1.5*lag)
            # In matched magnetic units, A cancels out of the bare prefactor.
            delta = hist[:, :, lag:] - hist[:, :, :-lag]
            bare = np.mean(delta**2, axis=(1, 2)) * (12*PI)**4 / (18**3 * 1.5*lag)
            for name, vals in [("gamma_bare", bare), ("gamma_oa", bare*(1-.10232*A)**4)]:
                close(r[name], np.mean(vals))
                omit = np.array([np.delete(vals, i).mean() for i in range(count)])
                close(r[name+"_err"], math.sqrt(count-1)*np.std(omit))
                if name == "gamma_oa":
                    close(r["omit_one_min"], omit.min())
                    close(r["omit_one_max"], omit.max())
                    for rep, v in zip(reports[str(n)], vals):
                        close(rep["lags"][str(lag)]["F"], v)
        r = selected[8]
        # Independently invert the interpolation by scalar root finding.
        F = float(r["gamma_oa"])
        inferred = brentq(lambda g: estimate(1., .1, g) - F, .001, 1000.)
        variations.append(inferred)
        linked, = [item for item in scenarios["independent_spacing"] if item["A"] == A]
        close(linked["G"], inferred)
        close(linked["F"], F)
        close(linked["chains"], count)
        print(f"  G matching the central value at A={A:.2f}: {inferred:.5f}")
        print(f"A = {A:.2f}, {count} chains: F = {float(r['gamma_oa']):.5f}"
              f" +/- {float(r['gamma_oa_err']):.5f}, omit one"
              f" [{float(r['omit_one_min']):.4f}, {float(r['omit_one_max']):.4f}]")
    low, high = min(variations), max(variations)
    close(low, scenarios["lower"], 5e-7)
    close(high, scenarios["upper"], 5e-7)
    print(f"Plateau variations from {low:.6f} to {high:.6f}")
    ref = [estimate(1., .10, p) for p in (low, G, high)]
    print(f"At sigma_tilde = 0.10 the model gives F = {ref[1]:.4f}"
          f" with plateau range [{ref[0]:.4f}, {ref[2]:.4f}]")
    print(f"Verified {count*3} independent chains and all 18 jackknife errors per normalization")
    return low, high


def check_cooling(shallow, records):
    """Use identical chain indices at the two cooling depths."""
    repeats = []
    for j, row in enumerate(records, start=1):
        deep = row["pilot_depth"]
        require(deep["parameters"] == dict(row["parameters"], tau_cool=1.5),
                "Other parameters changed with cooling depth")
        data = np.loadtxt(HERE / f"inputs/spacing/pilot_depth_N12_chain{j:02d}.csv",
                          skiprows=2, delimiter=",")
        repeats.append(data[:, 3].reshape(2, 17))
    n = len(records)
    table = read("paired_cooling.csv")
    require([int(r["lag_steps"]) for r in table] == [1, 2, 4, 8, 12, 16],
            "Paired comparison lags differ")
    for r in table:
        k = int(r["lag_steps"])
        def F(hist):
            delta = hist[:, :, k:] - hist[:, :, :-k]
            return np.mean(delta**2, axis=(1, 2))*(8*PI*(1-1.5*.10232))**4/(12**3*k)
        a, b = F(shallow), F(np.array(repeats))
        for vals, key, se in [(a, "F_depth_0p75", "SE_depth_0p75"),
                              (b, "F_depth_1p50", "SE_depth_1p50"),
                              (b-a, "deep_minus_shallow", "SE_difference")]:
            close(np.mean(vals), r[key])
            close(np.std(vals, ddof=1)/math.sqrt(n), r[se])
    print(f"Verified {n} same-seed cooling comparisons at all six lags")


def main():
    for path in ["result.json", "matching_summary.json", "pert_summary.json"]:
        load(path)
    for name, digest in {
        "bonanno_ancillary.csv": "ddf0d0d5e2c51284657d3808ccb24ca8d27d46dc85545d05c19d41fdbc551b2a",
        "lattice_lags.json": "e1f8b79386c07ebd7db34aa5ed4b00b3f4a5e2519f015decb31d84fae3578e83",
    }.items():
        require(hashlib.sha256((HERE / "inputs" / name).read_bytes()).hexdigest() == digest,
                "Input digest mismatch: " + name)
    summary = load("matching_summary.json")
    G, dG, slope = check_fits(summary)
    low, high = check_spacing(summary, G, slope)
    table = check_rates(summary, G, dG, slope, low, high)
    check_comparisons(table, G, low, high)
    print("Numerical consistency checks passed.")


if __name__ == "__main__":
    main()
