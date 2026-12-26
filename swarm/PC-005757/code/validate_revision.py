#!/usr/bin/env python3
"""Check the published-input arithmetic and identities in the supplied records.

Runs offline with the Python standard library. The table entries below are
independent transcriptions of the inputs identified in solution.md. This
script does not import the analysis modules. It checks numerical consistency,
not the underlying gauge averages or the choice of uncertainty model.
"""

import csv
import json
from math import fsum, hypot, isclose, pi, sqrt
from pathlib import Path
from statistics import median

DATA = Path(__file__).resolve().parents[1] / "data"


def read_json(name):
    return json.loads((DATA / name).read_text(encoding="utf-8"))


def read_csv(name):
    with (DATA / name).open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def require(condition, label):
    if not condition:
        raise ValueError(label)


def close(label, actual, expected, *, atol=1e-11, rtol=1e-10):
    if isinstance(expected, (list, tuple)):
        require(len(actual) == len(expected), label + " length")
        for i, (a, b) in enumerate(zip(actual, expected)):
            close(f"{label}[{i}]", a, b, atol=atol, rtol=rtol)
    elif not isclose(actual, expected, abs_tol=atol, rel_tol=rtol):
        raise ValueError(f"{label} has {actual!r}, expected {expected!r}")


def check_inputs(h):
    """Request 1. Closed-form two-input arithmetic, then two distinct fits."""
    shifts = h["published_shift_comparison"]
    x, dx = -1.33, 0.19  # BMW Appendix B.2, continuum, linearized
    y, dy = -1.0, 0.50  # Mainz IV.4.3, no a fit, assigned error
    close("BMW", shifts["bmw25_continuum_linearized"], (x, dx))
    close("Mainz", shifts["mainz19_no_continuum_extrapolation_with_minus_without"], (y, dy))
    close("Lin 64I", shifts["lin25_64I_finite_a"], (1.59, 0.10))
    close("Lin 24D point", shifts["lin25_24D_point_finite_a"], (1.92, 0.27))
    close("Lin 24D stochastic", shifts["lin25_24D_U1_finite_a"], (1.70, 0.23))
    mixed = shifts["illustrative_mixed_average_BMW_Mainz"]
    variance = dx**2 + dy**2
    mean = (x * dy**2 + y * dx**2) / variance
    close("mixed mean", mixed["val"], mean)
    close("mixed error", mixed["err"], dx * dy / sqrt(variance))
    close("two-input chi2", mixed["chi2"], (x - y)**2 / variance)
    close("two-input dof", mixed["dof"], 1)

    # Independent centered regression, x = lattice spacing squared.
    rows = read_csv("bmw2025_amu_disc.csv")
    require(len(rows) == 6, "BMW point count")
    points = [(float(r["a2_fm2"]), float(r["amu_disc_1e11"]), 1 / float(r["err_1e11"])**2)
              for r in rows]
    wsum = fsum(w for a, b, w in points)
    xbar = fsum(a * w for a, b, w in points) / wsum
    ybar = fsum(b * w for a, b, w in points) / wsum
    xx = fsum(w * (a - xbar)**2 for a, b, w in points)
    slope = fsum(w * (a - xbar) * (b - ybar) for a, b, w in points) / xx
    intercept = ybar - slope * xbar
    error = sqrt(1 / wsum + xbar**2 / xx)
    chi2 = fsum(w * (b - intercept - slope * a)**2 for a, b, w in points)
    close("BMW linear a^2 fit", h["bmw_cont_extrap_check"]["linear_all6"], (intercept, error, chi2))

    # Mainz mass fit. Treat each point as a slope and average the slopes.
    rows = read_csv("mainz2019_damu_disc.csv")
    require(len(rows) == 5, "Mainz point count")
    slopes = []
    for r in rows:
        delta = float(r["mK2_minus_mpi2_GeV2"])
        slopes.append((float(r["Damu_disc_1e11"]) / delta, (delta / float(r["err_1e11"]))**2))
    mass_gap = (495.6**2 - 135**2) / 1e6
    sw = fsum(w for b, w in slopes)
    estimate = mass_gap * fsum(w * b for b, w in slopes) / sw
    m = h["mainz19_mass_fit_only"]
    close("Mainz mass variable", m["mK2_minus_mpi2_GeV2"], mass_gap)
    close("Mainz mass fit", m["fit_value"], estimate)
    close("Mainz diagonal fit error", m["diagonal_fit_error"], mass_gap / sqrt(sw))
    print(f"1. BMW a^2 intercept {intercept:+.3f} +/- {error:.3f}, Mainz mass fit {estimate:+.3f} "
          f"+/- {mass_gap / sqrt(sw):.3f}, illustrative mixed mean {mean:+.4f} (units of 1e-11).")


def check_ratios(h):
    """Request 2. Ratios of different observables with diagonal errors."""
    comp = h["24ID_24D_comparison"]
    table = {
        "christ_24ID_Im": (-1.11, 0.55, 38.58, 0.54),
        "christ_24ID_Re": (0.62, 0.40, -23.06, 0.40),
        "lin_24D_SO3": (4.1, 0.7, 283.0, 1.6),
        "lin_24D_SO4": (4.1, 0.7, 284.6, 1.7),
    }
    ratios = {}
    for name, values in table.items():
        close(name, comp["inputs_d_ed_c_ec"][name], values)
        d, ed, c, ec = values
        r = 100 * d / c
        er = abs(r) * sqrt((ed / d)**2 + (ec / c)**2)
        ratios[name] = (r, er)
        close(name + " ratio", comp["ratios_pct"][name], ratios[name])

    im, eim = ratios["christ_24ID_Im"]
    close("24ID zero distance", comp["24ID_Im_absolute_distance_from_zero_sigma"], abs(im / eim))
    for key in ("lin_24D_SO3", "lin_24D_SO4"):
        r, er = ratios[key]
        diff = r - im
        err = sqrt(eim**2 + er**2)
        row = comp["lin_minus_christ_Im"][key]
        close(key + " comparison",
              (row["difference_pp"], row["error_pp"], row["separation_in_quadrature_errors"]),
              (diff, err, diff / err))
    print(f"2. 24ID Im ratio {im:+.2f} +/- {eim:.2f}%, {abs(im/eim):.2f} errors from zero. "
          f"Nominal SO(3) separation {comp['lin_minus_christ_Im']['lin_24D_SO3']['separation_in_quadrature_errors']:.2f}.")


def check_charged(wick):
    """Recompute the residuals directly from the complex components."""
    control = wick["intermediate_time_control"]
    full = complex(*wick["vector_loop_re_im"])
    by_time = [complex(*z) for z in control["terms_re_im"]]
    require(abs(sum(by_time) - full) < 1e-11, "full resolvent sum")
    change = abs(by_time[control["t_y"]] - full)
    close("single-time control", control["abs_change_same_time_only"], change)
    require(change > 1e-6, "uninformative projector control")
    record = wick["charged_SU2_check"]
    residuals, relative = [], []
    for sample in record["components_re_im_by_sample"]:
        neutral = [complex(*z) for z in sample["neutral"]]
        require(len(neutral) == 4 and min(map(abs, neutral)) > 1e-16, "trivial neutral component")
        for assignment in ("pion_Tplus", "pion_Tminus"):
            charged = [complex(*z) for z in sample[assignment]]
            require(len(charged) == 4, "missing charged component")
            for c, n in zip(charged, neutral):
                residuals.append(abs(c - n))
                relative.append(abs(c - n) / abs(n))
    require(len(relative) == 24 and max(relative) < 1e-10, "charged identity")
    close("charged absolute residual", record["max_absolute_residual"], max(residuals), atol=1e-30)
    close("charged relative residual", record["max_relative_residual"], max(relative), atol=1e-25)
    require(record["same_charge_control_max_abs"] == 0, "same-charge control")
    for key, test in wick["trace_ordering_examples"].items():
        close(key + " crossing current", test["cross_vertex_ratio_re_im"], (-1, 0))
        require(abs(test["cross_propagator_ratio_re_im"][1]) > 1e-3, key + " crossing propagator")
    print(f"   Charged-operator check, {len(relative)} components, maximum relative residual {max(relative):.2e}.")


def check_c7(p):
    """Request 3. Recompute both the central values and errors in MeV units."""
    section = p["lin_rslice_and_2608"]
    # One unit of the tabulated coefficient is 10^-3 GeV^-2 = 10^-9 MeV^-2.
    scale = 100 * 4 * pi**2 * 64 * 135**2 * 1e-9 / 3
    close("C7 mass [MeV]", 1000 * section["c7w_mass_GeV"], 135)
    close("relative IS factor", section["relative_mass_squared_factor_24D"], 135**2 / 143.1**2)
    close("C7 scale", section["c7w_factor_pct_per_1e-3_GeV^-2"], scale)
    close("anomaly", section["K0"], 1 / (2 * pi)**2)
    total = 0.36 - 0.14
    total_error = sqrt(0.16**2 + 0.20**2)
    close("reconstructed IS error", section["reference_total_unrounded_error_pct"], total_error)
    comparisons = {
        "conn_lin25": (-0.61, 0.11, 0.36, 0.16),
        "disc_lin25_64I": (-0.77, 0.07, -0.14, 0.20),
        "tot_lin25": (-1.38, 0.13, total, round(total_error, 2)),
        "tot_mainz19": (0.16, 0.18, total, round(total_error, 2)),
    }
    checks = section["c7w_2608_checks"]
    require(checks.keys() == comparisons.keys(), "unexpected C7 comparison")
    print("3. 135 MeV IS comparisons with diagonal errors")
    for label, (c, ec, ref, eref) in comparisons.items():
        row = checks[label]
        pred, epred = -c * scale, ec * scale
        z = (pred - ref) / sqrt(epred**2 + eref**2)
        close(label + " C7", row["C7_in_1e-3_GeV^-2"], (c, ec))
        close(label + " prediction", row["pred_pct"], (pred, epred))
        close(label + " reference", row["meas_2608_pct"], (ref, eref))
        close(label + " nominal z", row["sigma"], z)
        if label.startswith("tot_"):
            close(label + " unrounded z", row["sigma_unrounded_reference_error"],
                  (pred - ref) / sqrt(epred**2 + total_error**2))
        print(f"   {label:15s} {pred:+.2f} +/- {epred:.2f}% vs {ref:+.2f} +/- {eref:.2f}%  z = {z:+.2f}")


def check_expansions(h, p):
    """Check that both vertex placements give the first-order coefficient."""
    prop = h["proportional_example"]
    f, ac = prop["D_over_C"], prop["A_C"]
    close("proportional double-virtual insertion", prop["B_DC"], f * ac)
    close("proportional single-virtual insertion", prop["B_CD"], f * ac)
    close("scaling", prop["derivative"], 2 * f * ac)
    close("quadratic", prop["A_D"], f**2 * ac)
    close("finite change", prop["finite_difference"], ((1 + f)**2 - 1) * ac)
    model = p["nonproportional_derivative"]
    for row in model["grids"]:
        close("two placements", row["sum"], row["B_DC"] + row["B_CD"])
    grid = next(r for r in model["grids"] if (r["nQ"], r["ntau"], r["Qmax_GeV"]) == (64, 36, 50))
    e = model["expansion_64_36_50"]
    relabel = model["momentum_labels_64_36_50"]
    close("reference shape", e["A_C"], ac)
    close("relabeling", relabel["sum_relabeled"], grid["sum"])
    close("two kernel terms", relabel["w1_term_relabeled"] + relabel["w2_term"], grid["sum"])
    require(abs(relabel["sum_mismatched_control"] - grid["sum"]) > 1e-3, "weight control")
    close("model derivative", grid["sum"], p["lowQ2_fits"]["bmw"]["p2_free"]["dA"])
    close("symmetric difference", grid["sum"], (e["A_C_plus_D"] - e["A_C_minus_D"]) / 2)
    close("reported symmetric difference", grid["sum"], e["symmetric_difference"])
    close("finite shift", e["finite_difference"], e["A_C_plus_D"] - ac)
    close("finite minus derivative", e["A_D"], e["finite_difference"] - grid["sum"])
    print(f"   Two placements sum to {grid['sum']:+.6f}, finite change {e['finite_difference']:+.6f} "
          f"(model only, units of 1e-11).")


def check_radial_sums(p):
    """Check the three radial series including the first positive-radius bin."""
    rows = read_csv("lin2025_amu_rslice.csv")
    for label in ("conn_64I", "10xdisc_64I", "10xdisc_24D"):
        sample = sorted((float(r["r_fm"]), float(r["integrand_1e11_per_fm"]), float(r["err"]))
                        for r in rows if r["series"] == label)
        require(len(sample) == 19 and 0.22 < sample[0][0] < 0.23, label + " bin count")
        dr = median(b[0] - a[0] for a, b in zip(sample, sample[1:]))
        factor = dr / (10 if label.startswith("10x") else 1)
        record = p["lin_rslice_and_2608"][label]
        for key, rmin, rmax in [("I_le_1p8", 0, 1.8), ("I_1p8_3p0", 1.8, 3),
                                ("I_gt_1p8", 1.8, 4), ("I_all", 0, 4)]:
            selected = [(v, e) for r, v, e in sample if rmin < r <= rmax]
            integral = factor * fsum(v for v, e in selected)
            error = factor * hypot(*(e for v, e in selected))
            close(label + " " + key, record[key], (integral, error))


if __name__ == "__main__":
    h = read_json("hlbl_analysis_summary.json")
    p = read_json("pheno_and_systematics.json")
    check_inputs(h)
    check_ratios(h)
    check_charged(read_json("wick_checks.json"))
    check_c7(p)
    check_expansions(h, p)
    check_radial_sums(p)
    print("Numerical consistency checks passed.")
