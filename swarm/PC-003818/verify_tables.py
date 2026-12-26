"""Quick consistency checks on the saved tables, using only the standard library.

This recomputes the comparisons from their numerical inputs. To recompute
the profiles and differential equations themselves, run bash reproduce.sh.
"""
import json
from math import cos, exp, fsum, isclose, log, pi
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def read(key):
    return json.loads((ROOT / f"results_{key}.json").read_text())


def check(condition, what):
    if not condition:
        raise AssertionError(what)


def close(x, y, atol=1e-12, rtol=2e-11):
    check(isclose(x, y, abs_tol=atol, rel_tol=rtol), f"{x} vs {y}")


def radial(a):
    m1 = a["M1_curved"]
    spec = m1["spectrum"]
    for block in (spec, a["M4_three_field_spec"]):
        check(block["n_neg_H"] == block["n_neg_Htt"] == 1, "radial index")
        check(block["lam1_S"] >= block["lam2_H"] > 0, "min-max bound")
        close(block["alpha_crit"], 2/block["lam_max_S"])
    for row in m1["alpha_sweep"]:
        alpha = row["alpha"]
        pred = max(abs(1-alpha*spec[k]) for k in ("lam1_S", "lam_max_S"))
        close(pred, row["rho_predicted"])
    for row in a["M3_stiff_mesh_sweep"]:
        close(row["alpha_crit"], 2/row["lam_max_S"])
        check(row["explicit_alpha005_conv"] == (0.005 < row["alpha_crit"]), "M3 step")
        check(row["conv_wf"] and row["iters_wf"] == 5, "M3 preconditioner")
    for row in a["bifurcation_arc_sweep"]:
        check(row["n_neg_Htt"] == 1, "tangent index")
        check((row["lam1_S"] < 0) == (row["n_neg_H"] > 1), "index crossing")
    toy = a["theorem2_counterexample_2x2"]
    close(toy["S_perp"], toy["b"] + toy["c"]**2 / toy["a"])
    close(toy["T_inf"], 1 - toy["S_perp"]/toy["b"])
    print(f"radial step threshold {spec['alpha_crit']:.10g}")


def max_curvature_rate(h, speed_squared):
    """Recompute the frozen rate from knot speeds, without a spline library.

    Put D = tridiag(-1, 2, -1), V = diag(speed) on the interior.
    For s = lambda*h^2/6 the characteristic matrix is
      s*(6I-D) - D V^2 = [6s*(sI+V^2)^(-1) - D] (sI+V^2).
    The symmetric bracket is increasing with s. Its last zero is the
    threshold for positive definiteness, tested here by tridiagonal LDL.
    """
    interior = speed_squared[1:-1]
    check(min(interior) >= 0 and max(interior) > 0, "initial speeds")
    lo, hi = 0.0, 2 * max(interior)
    for _ in range(60):
        s = (lo + hi) / 2
        correction = 0.0
        for v2 in interior:
            pivot = 6 * s / (s + v2) - 2 - correction
            if pivot <= 0:
                lo = s
                break
            correction = 1 / pivot
        else:
            hi = s
    return 6 * hi / h**2


def spline(a, data):
    check({row["n_x"] for row in data["grids"]} == {25, 70}, "spline grids")
    for grid in data["grids"]:
        n = grid["n_x"]
        ref = grid["reference"]
        h = ref["length"] / (n-1)
        scale = h**2 / (6 * ref["speed_max"]**2)
        close(h, ref["dx"])
        close(scale, ref["alpha_x_est"])
        old, sub = grid["original_f"], grid["fraction_0.75"]
        close(old["f_step"], 0.004)
        close(sub["alpha"], 0.75 * scale)
        close(old["error_by_updates"][0], sub["error_by_updates"][0])
        for run in (old, sub):
            close(run["alpha"], run["f_step"] * ref["d_phi"] / ref["g_max"])
            close(run["alpha_over_est"], run["alpha"] / scale)
            modal = run["first_frozen_check"]
            c = cos(pi / (n-1))
            close(modal["dx2_times_unweighted_max_eigenvalue"], 6*(1+c)/(2-c))
            first = run["selected_profiles"][0]
            check(first["updates"] == 0 and len(first["speed_sq_knots"]) == n, "initial knots")
            rate = max_curvature_rate(first["dx"], first["speed_sq_knots"])
            close(modal["weighted_max_eigenvalue"], rate)
            close(modal["alpha_over_frozen_limit"], run["alpha"] * rate / 2)
            close(modal["top_mode_multiplier"], 1 - run["alpha"] * rate)
            errors = run["error_by_updates"]
            ratios = run["current_ratio_by_updates"]
            check(len(errors) == len(ratios) == run["profiles"], "trace length")
            increments = [v-u for u, v in zip(errors, errors[1:])]
            check(sum(d < 0 for d in increments) == run["strict_decreases"], "decrease count")
            close(max(increments), run["max_error_increment"])
            close(max(ratios), run["max_alpha_over_current_est"])
            for sample in run["selected_profiles"]:
                k = sample["updates"]
                close(sample["error"], errors[k])
                close(6*run["alpha"]*(sample["speed_max"]/sample["dx"])**2, ratios[k])
        check(old["first_frozen_check"]["top_mode_multiplier"] < -1, "original mode")
        check(abs(sub["first_frozen_check"]["top_mode_multiplier"]) < 1, "reduced mode")
        check(sub["strict_decreases"] == 800 and sub["profiles"] == 801, "800 decreases")
        check(sub["inner_tolerance_met_count"] == 0, "inner cap")
        check(sub["max_alpha_over_current_est"] < 1, "moving step estimate")
        check(sub["first_all_at_end_after_updates"] is None, "reduced profile retained")
        collapse = 4 if n == 70 else 17
        check(old["first_all_at_end_after_updates"] == collapse, "original endpoint collapse")
        check(any(p["updates"] == collapse and p["all_at_end"]
                  for p in old["selected_profiles"]), "endpoint sample")
        if n == 70:
            check(old["alpha"] < a["M1_curved"]["spectrum"]["alpha_crit"], "radial comparison")
            for x, y in zip(a["M1_curved"]["cosmo_eq368"][0]["errs_sample"][:5],
                            old["error_by_updates"][:5]):
                close(x, y)
        errors = sub["error_by_updates"]
        print(f"{n} knots, original alpha/estimate {old['alpha_over_est']:.6f}, "
              f"control E0={errors[0]:.8f}, E800={errors[-1]:.8f}")


def richardson(row, fd=True):
    v1, v2 = row["vals"][-2:]
    if fd:
        q = (v1["h"]/v2["h"])**2
        for point in row["vals"]:
            close(point["h"], 16.0/(point["nr"]+1))
            if row["l"] == 1:
                check(abs(point["lambda0"]) < 0.01 and point["lambda1"] > 0.5,
                      "isolated finite-difference translation")
                close(point["val"], point["raw_ratio"]/point["lambda0"])
    else:
        q = (v2["M"]/v1["M"])**2
    r = (q*v2["val"]-v1["val"])/(q-1)
    close(r, row["richardson"])
    close(abs(r/row["GY_ref"]-1), row["rel_diff"])


def modes(b, z):
    for key in ("M1_curved", "M4_three_field"):
        rows = z[key]
        check([r["radius"] for r in rows] == [14, 18, 22], "cofactor endpoints")
        for row in rows:
            ratio = row["u0_norm2"] * row["minor11"] / (row["c1"] * row["w1_integral"])
            diff = abs(ratio / row["R1_prime_z1"] - 1)
            close(ratio, row["R1_prime_cofactor"])
            close(diff, row["rel_diff_cofactor_z1"], atol=2e-15)
        close(rows[-1]["radius"], b[key]["rmax"])
        close(rows[-1]["R1_prime_z1"], b[key]["R1_prime_gy"])
        check(rows[-1]["rel_diff_cofactor_z1"] < 1e-8, "cofactor comparison")
        fd = z["fd_checks"][key]
        close(fd["GY_ref"], rows[-1]["R1_prime_z1"])
        check(fd["l"] == 1 and [v["nr"] for v in fd["vals"]] == [200,400,800],
              "primed finite-difference grids")
        richardson(fd)
        check(fd["rel_diff"] < 2e-4, "independent primed comparison")
        print(f"{key} relative differences from the column: "
              f"cofactor {rows[-1]['rel_diff_cofactor_z1']:.5g}, FD {fd['rel_diff']:.5g}")
    for name in ("M1_fredholm_check", "M1_fd_check"):
        check([r["l"] for r in b[name]] == [0,1,2,5], "low partial waves")
        for row in b[name]:
            richardson(row, fd=name == "M1_fd_check")
    close(b["M1_fd_check"][1]["richardson"], z["fd_checks"]["M1_curved"]["richardson"])


def sums(b, extra):
    for key in ("M1_curved", "M2_strong_bend", "M4_three_field",
                "M5_decoupled", "M5_rotated", "M6_single"):
        row = b[key]
        close(row["u0_norm2"], 3*row["S3"]/(4*pi))
        close(row["coll_coord_factor_T1"], (row["S3"]/(2*pi))**1.5)
        close(row["wkb2_analytic"], -row["I2"]*(pi**2/2-40/9)/4)
        total = (log(abs(row["R0_gy"])) + 3*log(abs(row["R1_prime_gy"]))
                 - 2*row["I1"] + row["wkb2_analytic"] + row["sum_sub"])
        close(total, row["ln_det_abs"])
        close(exp(-total/2), row["D_factor"])
    ref = b["M1_curved"]
    low = log(abs(ref["R0_gy"])) + 3*log(abs(ref["R1_prime_gy"])) - 2*ref["I1"]
    one, two = low, low + ref["wkb2_analytic"]
    cuts = {r["lmax"]: r for r in b["M1_lmax_convergence"]}
    ext = {r["lmax"]: r for r in extra["M1_lmax_ext"]}
    check(sorted(ext) == [100, 120, 140], "angular cutoffs")
    check(100 in cuts, "first sum cutoff")
    moments = {r["l"]: r for r in b["M1_wkb_I2_check"]}
    rows = b["M1_terms"] + extra["M1_terms_ext"]
    check([r["l"] for r in rows] == list(range(2,141)), "partial-wave coverage")
    for row in rows:
        l = row["l"]
        nu = l + 0.5
        first = 2*nu * log(row["Rl"]) - ref["I1"]
        rem = first + ref["I2"]/(4*nu**2)
        close(rem, row["rem"])
        if l in moments:
            close(-4*nu**2 * first, moments[l]["est_I2"], atol=1e-9)
            close(ref["I2"], moments[l]["exact_I2"])
        one += first
        two += rem
        if l in cuts:
            close(one, cuts[l]["ln_det_WKB1"])
            close(two, cuts[l]["ln_det_WKB2"])
            close(rem, cuts[l]["rem_l"])
        if l in ext:
            close(one, ext[l]["ln_det_WKB1"])
            close(two, ext[l]["ln_det_WKB2"])
            close(rem, ext[l]["rem_l"])
            close(exp(-two/2), ext[l]["D_factor"])
            remaining = rem * nu/3
            close(remaining, ext[l]["tail_integral"])
            # Sum the fitted inverse-fourth-power tail directly, plus an
            # integral for the part beyond 10,000 terms.
            z = fsum((nu+i)**-4 for i in range(1,10001)) + (nu+10000.5)**-3/3
            close(rem * nu**4 * z, ext[l]["tail_zeta_model"], atol=1e-11)
            close(two + rem * nu**4 * z, ext[l]["ln_det_zeta_model"])
    estimate = two + remaining
    close(estimate, extra["M1_ln_det_extrapolated"])
    close(exp(-estimate/2), extra["M1_D_extrapolated"])
    # Use b_100 alone to predict the next 40 terms, then compare with
    # the computed extension before modeling the uncomputed tail.
    prediction = ext[100]["rem_l"] * fsum((100.5/(l+0.5))**4 for l in range(101,141))
    measured = fsum(row["rem"] for row in extra["M1_terms_ext"])
    close(measured, ext[140]["ln_det_WKB2"] - ext[100]["ln_det_WKB2"])
    print(f"M1 waves 101 to 140, model={prediction:.8g}, measured={measured:.8g}")
    close(ref["A_over_T4_at_T1"], ref["D_factor"] * ref["coll_coord_factor_T1"]
          * abs(ref["fd_l0_eigs"][0])**0.5 / (2*pi))
    for row in extra["M1_group_check"] + b["M4_group_check"]:
        close(row["relative_difference"], abs(row["grouped"]/row["single"]-1))
        check(row["relative_difference"] < 1e-8, "individual vs grouped integrations")
    print(f"M1 L140={two:.9f}, integral-tail estimate={estimate:.9f}, "
          f"D={exp(-estimate/2):.9g}")


def baselines(b, extra):
    for row in b["cw_feynman_check"]:
        m, a, width = row["m"], row["amp"], row["R"]
        close(row["minus_2I1_sensitivity"], a * width**2 / 2)
        close(row["exact_tadpole"], -m*a*width**3*pi**0.5/8)
        close(row["exact_sum"], row["exact_tadpole"] + row["exact_bubble"])
        close(row["rel_diff"], abs(row["GY_half_ln_det"]/row["exact_sum"] - 1))
    for row in b["thin_wall_2202"]:
        close(row["analytic_limit"], (20 + 9*log(3))/54)
        close(row["Delta2_half_ln_det"], row["Delta"]**2 * row["ln_det_abs"]/2)
        close(row["rel_err_vs_leading"], row["Delta2_half_ln_det"]/row["analytic_limit"]-1)
    dec = b["M5_decoupled"]["ln_det_abs"]
    f = b["M5_factorization_check"]
    close(dec, f["ln_det_M5_dec"])
    close(abs(dec - f["ln_det_M6_plus_v"]), f["abs_diff"])
    close(abs(dec - b["M5_rotated"]["ln_det_abs"]), b["M5_rotation_invariance_diff"])
    for row in b["M1_rmax_convergence"] + b["M1_tol_convergence"]:
        close(row["D_factor"], exp(-row["ln_det_abs"]/2))
    for row in b["M1_mpmath_check"] + extra["M1_mpmath_fine"]:
        close(row["rel_diff"], abs(row["GY_float64"]/row["GY_mpmath_dps50"]-1))
    z = extra["Z2_eig_seeded"]
    close(z["pred_rate"], 1-z["alpha"]*z["lam1_S"])


if __name__ == "__main__":
    a, b, extra = read("partA"), read("partB"), read("extra")
    radial(a)
    spline(a, read("spline"))
    modes(b, read("zero_mode"))
    sums(b, extra)
    baselines(b, extra)
    print("Table consistency checks passed.")
