"""Numerical regression checks for the two revisions. No files are modified.

Run python3 verify_revision.py for the packaged data and a fresh calculation
of the fixed-duration targets. Add --ode for independent phase-coupled runs
at different eps, eta, number of phases and window width.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

import circular_targets as ct
import kerr_geodesics as kg
import resonance_1pa as resonance
from range_certificate import check_ranges
import wasabi_circular_check as refgrid

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"


def read(path):
    return json.loads(path.read_text())


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def close(x, y, rtol=1.e-10, atol=1.e-12):
    np.testing.assert_allclose(x, y, rtol=rtol, atol=atol)


def check_circular(summary, claim):
    """Cross-check endpoint convention, normalization and the earlier numbers."""
    setup = claim["circular_response"]
    close(setup["epsilon"], ct.EPS)
    close(setup["budget_gw_rad"], ct.PHASE_BUDGET)
    close(setup["years"], 1.)
    close(setup["M_solar"], 1.e6)
    close(setup["spins"], [-.9, .9])
    close(ct.T_YEAR, 64.0699584, atol=6.e-8)
    windows = ct.all_windows()
    require(tuple(windows) == ("-0.9", "-0.5", "0.0", "0.5", "0.9"), "Spin samples")
    max_r, max_fd = 0., 0.
    for key, val in windows.items():
        a = float(key)
        ref = val["one_year"]
        f = summary["kerr_1pa_kernels_and_targets"][key]
        s = f["sensitivities_gw_rad"]
        omega_f = 1/(val["p_f"]**1.5 + a)
        close(ref["years"], 1.)
        close(val["p_f"], kg.kerr_isco(a) + .5)
        close(ref["abs_delta_F1_over_F0"] * abs(ref["S_fixed_time"]), ct.PHASE_BUDGET)
        close(ref["S_fixed_time"] - ref["S_fixed_pf"], 2*omega_f*ct.T_YEAR)
        close(ref["S_fixed_pf"], -ct.EPS*ref["Phi0_gw"])
        close(f["p_i"], ref["p_i"])
        close(f["p_f"], val["p_f"])
        close(s["S_circ0_fixed_pf"], ref["S_fixed_pf"], 3e-7)
        close(s["S_circ0"], ref["S_fixed_time"], 3e-7)
        close(s["S_circ0"] * f["req_dphi_0p1rad"]["circ0"], ct.PHASE_BUDGET)
        close(s["S_FE2"] + s["S_FL2"], s["S_EL2_coh"], 1e-9)
        close(f["trapezoidal_years"], 1., 1.e-7)
        max_r = max(max_r, abs(s["S_circ0"]/ref["S_fixed_time"]-1))
        fd = val["centered_differences"][-1]
        max_fd = max(max_fd, fd["rel"])
        require(fd["rel"] < 1.e-7, "Fixed-time nonlinear endpoint difference")
        require(ref["S_fixed_time"] > 0 > ref["S_fixed_pf"], "Endpoint sign")
        dyn = val["time_evolution"]
        close(dyn["reference_end"], val["p_f"], atol=2.e-8)
        close(dyn["flux_step"], ct.EPS*ref["abs_delta_F1_over_F0"], atol=1.e-16)
        require(dyn["plus_end"] < dyn["reference_end"] < dyn["minus_end"],
                "Fixed-time endpoint displacement")
        for label, sign in [("plus", 1), ("minus", -1)]:
            key_phase = label + "_phase_gw_rad"
            close(dyn[key_phase], sign * ct.PHASE_BUDGET, atol=5.e-7)
            close(f["circular_window_check"]["time_evolution"][key_phase],
                  dyn[key_phase], atol=8.e-8)
        for section in ("snapped_start", "one_year"):
            cached = f["circular_window_check"][section]
            for name, value in val[section].items():
                close(cached[name], value, 1.e-8)
    for idx, a in enumerate(setup["spins"]):
        ref = windows[str(a)]["one_year"]
        old = windows[str(a)]["snapped_start"]
        close(setup["allowed_ratio"][idx], ref["abs_delta_F1_over_F0"], atol=6.e-9)
        close(setup["S_gw_rad"][idx], ref["S_fixed_time"], atol=6.e-9)
        close(setup["previous_actual_years"][idx], old["years"], atol=6.e-9)
        require(round(100*old["abs_delta_F1_over_F0"], idx+1) ==
                setup["previous_grid_rounded_percent"][idx], "Earlier rounded percentage")
        print(f"a={a:+.1f} fixed-year allowed |delta F^(1)/F^(0)| = "
              f"{100*ref['abs_delta_F1_over_F0']:.6f}%, "
              f"old window {old['years']:.8f} yr")
    print(f"Maximum relative deviations: forward {max_r:.3g}, centered {max_fd:.3g}")

    check_refined_grid(windows, claim)


def check_refined_grid(windows, claim):
    """Re-sum the stored infinity and horizon modes before solving for a year."""
    saved = read(DATA / "circular_convergence.json")
    orig = read(DATA / "kerr_sn_flux_grid.json")["grid"]
    for key in ("-0.9", "0.9"):
        rows = saved["points"][key]
        tests = saved["comparison"][key]["tests"]
        require(len(rows) == 19 and len(tests) == 15, "Incomplete cutoff comparison")
        close([r["p"] for r in rows[::2]], [r["p"] for r in orig[key]])
        for trial in tests:
            sample = rows[::2] if trial["n"] == 10 else rows
            grid = []
            for p in sample:
                modes = np.asarray(p["dE_inf_hor_by_l_from_2"])
                require(modes.shape == (9, 2), "Need l=2,...,10 and both boundaries")
                energy = np.sum(modes[:trial["l_max"]-1], axis=0)
                grid.append(dict(p=p["p"], dE_tot0=energy[0]+energy[1]))
            if trial["n"] == 10 and trial["l_max"] == 5:
                close([r["dE_tot0"] for r in grid], [r["dE_tot0"] for r in orig[key]],
                      rtol=5.e-9, atol=0.)
                close(trial["S_fixed_time"], windows[key]["one_year"]["S_fixed_time"])
            fitted = ct.circular_window(float(key), grid, compare_snap=False,
                                        finite_difference=False, log_flux=trial["log_flux"])
            ref = fitted["one_year"]
            close(ref["years"], 1.)
            close(trial["allowed_percent"], 100*ref["abs_delta_F1_over_F0"])
            close(trial["S_fixed_time"], ref["S_fixed_time"])
            close(trial["p_i"], ref["p_i"])
            if trial["n"] == 19 and trial["l_max"] == 10 and not trial["log_flux"]:
                close(trial["allowed_percent"],
                      claim["circular_response"]["refined_percent"][key], atol=6.e-8)
                print(f"a={float(key):+.1f} 19 sites, l_max=10: {trial['allowed_percent']:.6f}%")


def check_reference_fluxes(claim):
    """Recompute the circular sensitivity from a second source of 0PA flux."""
    table = read(refgrid.PACKED)
    require(table["git_blob"] == refgrid.BLOB and len(table["rows"]) == 36**2,
            "WaSABI table version or size")
    interp = refgrid.transform(table["rows"])
    schw = read(BASE / "ref_data/wasabi_schw_benchmarks.json")["data"]
    p = np.array([7., 10., 20.])
    inf, hor = refgrid.evaluate(interp, 0., p, "barycentric")
    for label, values, tol in [("inf", inf, 1.e-9), ("hor", hor, 3.e-6)]:
        ref = dict(schw["schw_1sf_"+label])
        close(values, [ref[x] for x in p], rtol=tol, atol=0.)
    saved = read(refgrid.OUTPUT)
    for key, rows in refgrid.compare(table, verbose=False).items():
        for idx, r in enumerate(rows):
            expected = saved[key][idx]
            require(r["method"] == expected["method"], "WaSABI interpolation convention")
            close(r["allowed_percent"], expected["allowed_percent"])
            close(r["sample_fluxes"], expected["sample_fluxes"], rtol=1.e-8, atol=1.e-21)
            diff = r["max_rel_total_flux"]
            require(diff["5"] > diff["7"] > diff["10"], "Circular flux cutoff comparison")
            close(diff["10"], expected["max_rel_total_flux"]["10"], atol=2.e-9)
        close(rows[0]["allowed_percent"], rows[1]["allowed_percent"], rtol=2.e-6)
        close(rows[0]["allowed_percent"],
              claim["circular_response"]["wasabi_percent_19_sites"][key], atol=6.e-8)
        print(f"a={float(key):+.1f} with WaSABI fluxes: {rows[0]['allowed_percent']:.6f}%")


def check_positive_eps(record, target):
    """Fit the same raw means by solving a Vandermonde system."""
    deltas = record["delta_step"] * np.arange(1., 4.)
    fits = []
    for row in record["rows"]:
        poly = np.polynomial.polynomial.polyfit(deltas, np.array(row["means"]), 2)
        close(poly[1], row["coefficient"])
        fits.append(poly[1])
    close(2*record["rows"][-1]["eta"], record["rows"][0]["eta"])
    ext = (4*fits[-1]-fits[0])/3
    close(ext, record["extrapolated"])
    rel = np.linalg.norm(ext-target)/np.linalg.norm(target)
    close(rel, record["rel"])
    require(rel < 2.e-6, "One-sided eps fit vs Abel limit")


def check_constant_amplitude(rows):
    """Compare the two lower-order Fourier coefficients at each window."""
    F, w, g, _, _ = resonance.test_cases()["vector"]
    g = np.array(g)
    a = w@F
    for row in rows:
        lam = abs(a)/row["L"]**2
        L0 = 2*np.sqrt(2*np.pi*lam)/(4*lam**2 + a**2)
        L2 = np.sqrt(np.pi/2)/(lam-.5j*a)**1.5
        mean = 2*np.real(1j*g*np.conjugate(w@g)*L0)
        h2 = 1j*g*(w@g)*L2
        close(row["dc"], mean)
        close(row["harmonic_re_im"], np.stack([h2.real, h2.imag], axis=-1))
        for suffix, exact, ode in (("dc", row["dc"], row["numerical_dc"]),
                                   ("harmonic", row["harmonic_re_im"],
                                    row["numerical_harmonic_re_im"])):
            diff = np.linalg.norm(np.subtract(ode, exact))/np.linalg.norm(exact)
            close(diff, row["rel_"+suffix])
            require(diff < 1.e-4, "Constant-amplitude lower order")


def check_family(row):
    """Recombine the signed two-mode means in physical J variables."""
    total = sum(resonance.affine_drift(*a)["total"] for a in resonance.family_inputs())
    close(total, row["total"])
    for trial in row["rows"]:
        pp, pm, mp, mm = np.asarray(trial["signed_means"])
        coeff = (pp-mp+pm-mm)/(4*row["eps"]*trial["eta"]**2)
        close(coeff, trial["drift"])
    first, second = row["rows"]
    close(first["eta"], 2*second["eta"])
    ext = (4*np.asarray(second["drift"])-first["drift"])/3
    close(ext, row["extrapolated"])
    rel = np.linalg.norm(ext-total)/np.linalg.norm(total)
    close(rel, row["rel"])
    require(rel < 5.e-6, "Averaging a family of two harmonics")
    print(f"Two harmonics: extrapolated relative error {rel:.3g}")


def check_isolated_feedback(run_ode):
    """Select a force with zero action term and zero D c, but nonzero c D g."""
    args = ([1., 0.], [1., 1.], [0., 1.], [[1., 0.], [-1., 0.]], 1)
    coeff = resonance.affine_drift(*args)
    expected = 2*np.pi*np.array([-1., 1.])
    close(coeff["action"], [0., 0.])
    close(coeff["phase_d"], [0., 0.])
    close(coeff["phase_h"], expected)
    close(coeff["total"], expected)
    if run_ode:
        values = [np.array(resonance.paired_ode(
            *args, eps=5.e-4, eta=eta, L=14., nphase=24)["drift"])
            for eta in (.004, .002)]
        ext = (4*values[1]-values[0])/3
        close(values[1], expected, rtol=5.e-6)
        close(ext, expected, rtol=2.e-6)
        print(f"Isolated h c* feedback: eta=0.002 gives {values[1]}, extrapolated {ext}")


def check_drift(claim, run_ode):
    """Check both signs, the partial-vs-total distinction and the raw means."""
    saved = read(DATA / "resonance_checks.json")
    check_constant_amplitude(saved["constant_amplitude"])
    check_family(saved["family"])
    check_isolated_feedback(run_ode)
    drifts = {}
    for name, args in resonance.test_cases().items():
        F, w, g, B, s = args
        row = saved[name]
        d = resonance.affine_drift(*args)
        drifts[name] = d
        inputs = row["inputs"]
        close(inputs["F"], F)
        close(inputs["w"], w)
        close(inputs["g_re_im"], resonance._pairs(g))
        close(inputs["B_re_im"], resonance._pairs(B))
        close(inputs["s"], s)
        close(row["alpha"], d["alpha"])
        for val in ("c", "h", "d"):
            close(row[val+"_re_im"], resonance._pairs(d[val]))
        # A change in the origin of the resonant phase rotates all
        # amplitudes and their gradients by the same harmonic factor.
        rotation = np.exp(1j*s*.73)
        rotated = resonance.affine_drift(F, w, rotation*np.asarray(g),
                                          rotation*np.asarray(B), s)
        for q in ("action", "phase_h", "phase_d", "phase", "total"):
            close(d[q], row[q])
            close(rotated[q], d[q])
        # Also check the public single-harmonic interface from the original.
        n = len(F)
        jumps = resonance.analytical_jumps_single_mode(
            d["alpha"], 0., np.asarray(g), d["h"], np.asarray(w),
            np.zeros((n, n)), np.asarray(F), np.zeros(n), np.zeros((n, n)),
            0.2, s=s, g_s_grad=np.asarray(B))
        close(jumps["dJ_05_eta2_DC"], np.zeros(n))
        close(jumps["dJ_10_DC"], d["total"])
        slopes_only = resonance.analytical_jumps_single_mode(
            d["alpha"], 0., np.asarray(g), d["h"], np.asarray(w),
            np.zeros((n, n)), np.asarray(F), np.zeros(n), np.zeros((n, n)),
            0.2, s=s)
        close(slopes_only["dJ_10_phase_DC"], d["phase"])
        require(slopes_only["dJ_10_DC"] is None, "Total requires the action gradient")
        close(jumps["dJ_10_grad_DC"] + jumps["dJ_10_phase_DC"], d["total"])
        seq = row["eta_sweep"]
        for trial in seq + list(row.get("controls", {}).values()):
            jumps = np.subtract(trial["mean_jump_plus"], trial["mean_jump_minus"])
            value = jumps/(2*trial["eps"]*trial["eta"]**2)
            close(value, trial["drift"])
            window = resonance._moment_check(*args, trial["L"], trial["power"])
            close(window, trial["window_limit"], atol=1.e-9)
            close(np.linalg.norm(value-window)/np.linalg.norm(window),
                  trial["ode_rel_window"], atol=1.e-9)
            close(np.linalg.norm(window-d["total"])/np.linalg.norm(d["total"]),
                  trial["window_rel"], atol=1.e-9)
            require(trial["ode_rel_window"] < 1.e-4, "Direct ODE vs finite window")
        close(seq[-2]["eta"], 2*seq[-1]["eta"])
        ext = (4*np.asarray(seq[-1]["drift"]) - seq[-2]["drift"]) / 3
        close(ext, row["extrapolated"])
        rel = np.linalg.norm(ext-d["total"])/np.linalg.norm(d["total"])
        close(rel, row["extrapolated_rel"])
        require(rel < 2.e-6, "Extrapolated ODE vs Abel limit")
        if name in ("scalar", "vector"):
            check_positive_eps(row["positive_eps"], d["total"])
            window = np.asarray(seq[-1]["window_limit"])
            window_err = np.linalg.norm(ext-window)/np.linalg.norm(window)
            close(window_err, row["extrapolated_rel_window"])
            require(window_err < 5.e-8, "Finite-window extrapolation")
            require(row["controls"]["window_8"]["window_rel"] >
                    row["controls"]["window_12"]["window_rel"] > seq[-1]["window_rel"],
                    "Window refinement")
            require(abs(d["c"]) > .1 and np.linalg.norm(d["h"]) > .1 and abs(d["d"]) > .1,
                    "The feedback must be active")
            close(d["total"], np.atleast_1d(claim["resonance"][name+"_total"]), atol=6.e-9)
            if run_ode:
                fresh = resonance.paired_ode(*args, eps=5.e-4, eta=.003, L=14., nphase=24)
                close(fresh["drift"], d["total"], rtol=2.e-5)
                print(f"{name}: independent phase average {fresh['drift']}")
        print(f"{name}: C={d['total']}, extrapolated relative error {rel:.3g}")
    # Exact one-action sign check and pointwise counterexample at c(0)=0.
    sc = drifts["scalar"]
    close(sc["action"], [2*np.pi*.42])
    close(sc["phase"], -2*sc["action"])
    close(sc["total"], -sc["action"])
    for part in ("action", "phase"):
        close(sc[part], [claim["resonance"]["scalar_"+part]], atol=6.e-9)
    close(drifts["null_only_at_crossing"]["total"], [0, -1.5*np.pi])
    for key in ("null_everywhere", "null_orthogonal"):
        close(drifts[key]["phase"], [0, 0])
    F, w, g, B, s = resonance.test_cases()["scalar"]
    neg = resonance.affine_drift(F, w, g, -np.array(B), s)
    close(neg["total"], -sc["total"])


def check_flux_balance():
    """Insert the saved rates into both balance equations at all 50 sites.

    Use analytic E0' and L0' here, independently of the finite differences
    for L0' used by flux_to_py_rates. Normalize both residuals to the
    circular flux, since the eccentric coefficient may pass through zero.
    """
    data = read(DATA / "kerr_sn_flux_grid.json")
    require(data["l_max"] == 5 and len(data["grid"]) == 5, "Leading flux grid")
    worst = [0., 0.]
    for key, rows in data["grid"].items():
        a = float(key)
        require(len(rows) == 10, "Incomplete spin grid")
        for r in rows:
            p = r["p"]
            close(p-r["dp"], kg.kerr_isco(a))
            om = 1/(p**1.5+a)
            E0p = ct.dE_dp(p, a)
            ex = kg.kerr_y_expansion(p, a)
            der = kg.kerr_y_expansion_derivs(p, a)
            for X, derivative in (("E", E0p), ("L", E0p/om)):
                F0, F2 = (r["d"+X+"_tot"+k] for k in ("0", "2"))
                require(F0 > 0, "The circular orbit must lose energy and angular momentum")
                for order in ("0", "2"):
                    residual = (r["d"+X+"_tot"+order] - r["d"+X+"_inf"+order]
                                - r["d"+X+"_hor"+order])
                    require(abs(residual)/F0 < 1.e-10, "Signed horizon sum")
                b0 = derivative*r["f0"] + F0
                b2 = (derivative*r["f2"] + der[X+"1"]*r["f0"]
                      + ex[X+"1"]*r["alpha0"] + F2)
                worst[0] = max(worst[0], abs(b0/F0))
                worst[1] = max(worst[1], abs(b2/F0))
        alpha = CubicSpline([r["p"] for r in rows], [r["alpha0"] for r in rows])
        close(alpha(data["p_crits"][key]["p_crit"]), 0., atol=2.e-8)
    require(worst[0] < 1.e-8 and worst[1] < 1.e-6, "Balance residuals")
    print(f"Maximum balance residuals in units of F0: {worst[0]:.3g}, {worst[1]:.3g}")
    local = read(DATA / "o_e4_and_pcrit.json")
    rows = local["p_crit_schw_l7_rows"]
    alpha = CubicSpline([r["p"] for r in rows], [r["alpha0"] for r in rows])
    close(alpha(local["p_crit_schw_l7"]), 0., atol=2.e-8)


def check_background():
    """Confirm the determinant identity and separatrix roots used in section 1."""
    for a in (-.9, -.5, 0., .5, .9):
        root = kg.kerr_separatrix(.2, a)
        close(root*kg.kerr_EL_from_py(root, .2**2, a)[3], 1.2)
        for offset in (.001, .5, 2.5):
            p = kg.kerr_isco(a) + offset
            c = kg.kerr_circular(p, a)
            coeff = kg.kerr_y_expansion(p, a)
            DE = coeff["E1"] - c["Omega_phi"] * coeff["L1"]
            ref = p*p*c["Gamma"]*c["Omega_r"]**2 / (2*(p*p - 2*p + a*a))
            close(DE, ref, rtol=1.e-8)
    rows = read(DATA / "quadrature_checks.json")
    for prev, nxt in zip(rows, rows[1:]):
        for x in ("Phi1_0", "Phi1_2"):
            require(nxt["rel"][x] < .4*prev["rel"][x], "Quadrature convergence")
    for err in ("err_k0", "err_k2"):
        require(rows[-1][err] < 2e-7, "Fubini kernel check")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ode", action="store_true")
    args = parser.parse_args()
    claim = read(BASE / "result.json")
    science = read(DATA / "pc000982_science_results.json")
    require(claim["verdict"] == "partial", "Scope changed")
    check_circular(science, claim)
    check_reference_fluxes(claim)
    check_drift(claim, args.ode)
    check_background()
    check_flux_balance()
    rows = science["resonance_2609_flux_ranges"]
    require([r["resonance"] for r in rows] == ["3:1", "2:1", "3:2"], "Flux range labels")
    close([r["energy_half_range_fraction"] for r in rows], [9e-6, 1.15e-4, 1.05e-3])
    check_ranges()
    print("Numerical revision checks passed.")


if __name__ == "__main__":
    main()
