"""Check the finite scan and flavor comparison without rerunning the bounces.

The default uses only Python's standard library. With --recompute-cuts, also
rebuild all 120 zero-temperature inputs with the numerical modules. For new
transport results, see the regeneration order in README.md.
"""
import argparse
import csv
import io
import itertools
import json
import math
from pathlib import Path

import bs_mixing as bs

HERE = Path(__file__).resolve().parent
SPEEDS = ("010", "030", "055")
OBS = 8.7e-11
JILA = 4.1e-30


def read(name):
    return json.loads((HERE / name).read_text())


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def close(got, expected, *, rel=1e-11, absolute=0.):
    require(math.isfinite(got) and math.isclose(got, expected, rel_tol=rel, abs_tol=absolute),
            f"Expected {expected!r}, found {got!r}")


def quartic_witness(row):
    """V_4 / |Phi_1|^4 at Phi_2 = (i/500) Phi_1 in the sampled polynomial."""
    t = 1 / 500
    z = 1j * t
    # X1 = 1, X2 = t^2, Z = i t. Test both the original and reduced forms.
    value = (row["l1"] / 2 + row["l2"] * t ** 4 / 2 + row["l3"] * t ** 2
             + row["l4"] * abs(z) ** 2 + (complex(*row["l5"]) * z * z).real
             + 2 * ((complex(*row["l6"]) + t ** 2 * complex(*row["l7"])) * z).real)
    close(value, row["l1"] / 2 + row["l2"] * t ** 4 / 2
          + row["l3"] * t ** 2 - 2 * row["l6"][1] * t, absolute=1e-18)
    return value


def check_selection(cuts, recompute=False):
    if recompute:
        from run_nogo_cc_g2hdm import eval_pure_point
    points = list(itertools.product(
        (0.5, 1.), (0., -1., -1.5, -2., -2.5),
        (0., 0.03, 0.1, 0.2, 0.5, 1.), (0.2, 0.5)))
    require(len(cuts) == len(points) == 120, "Wrong grid size")
    selected = []
    for i, (r, (l2, l4, l7, mag)) in enumerate(zip(cuts, points), 1):
        require(r["grid_id"] == i and r["ok"], f"Grid error at {i}")
        require((r["l2"], r["l4"], r["l5"], r["l7"]) ==
                (l2, l4, [l4, 0.], [l7, 0.]), f"Wrong couplings for grid {i}")
        rho = complex(*r["rho"])
        target = mag * (1 + 1j) / math.sqrt(2) if l7 == 0 and l4 < 0 else mag * 1j
        close(abs(rho - target), 0, absolute=1e-15)
        close(r["mHp_tree_GeV"], 246.22 * math.sqrt(r["l3"] / 2))
        close(r["kappa_V2"], r["R_sm"][0] ** 2)
        close(r["de_BZ_ecm"], r["de_BZ_gam_ecm"] + r["de_BZ_Z_ecm"], absolute=1e-44)
        close(r["de_ov_JILA"], abs(r["de_BZ_ecm"]) / JILA)
        tests = (r["kappa_V2"] >= 0.90, abs(r["de_BZ_ecm"]) < JILA,
                 r["l2"] > 0 and r["bfb_min"] > 0)
        require(tests == (r["pass_higgs"], r["pass_jila"], r["pass_bfb"]),
                f"Cut flags disagree at grid {i}")
        if all(tests):
            selected.append(r)
        if recompute:
            fresh = eval_pure_point(l2, l4, l4, l7, rho, run_ewbg=False)
            for k in ("ok", "pass_higgs", "pass_jila", "pass_bfb"):
                require(fresh[k] == r[k], f"Recomputed {k} differs at grid {i}")
            for k in ("kappa_V2", "de_ov_JILA", "bfb_min", "l1", "l3"):
                close(fresh[k], r[k], rel=2e-5, absolute=1e-8)
            close(fresh["l6"][1], r["l6"][1], rel=2e-5, absolute=1e-8)
    counts = tuple(sum(r[k] for r in cuts) for k in ("pass_higgs", "pass_bfb", "pass_jila"))
    require(counts == (105, 106, 23) and len(selected) == 23,
            "Selection counts changed")
    close(cuts[13]["de_ov_JILA"], 0.99350, absolute=5e-6)
    close(cuts[73]["de_ov_JILA"], 1.00223, absolute=5e-6)
    return selected


def check_scan(scan, recompute=False):
    rows = scan["edm_grid_passing_higgs_jila_bfb"]
    selected = check_selection(scan["edm_grid"], recompute)
    require(len(rows) == scan["n_pass_higgs_jila_bfb"] == 23 and
            scan["scan_size"] == 120, "Counts changed")
    require(scan["n_transport_passing"] == len(rows) * len(SPEEDS) == 69,
            "Expected 69 grid estimates")
    require(scan["speeds"] == dict(zip(SPEEDS, (0.10, 0.30, 0.55))),
            "Wrong velocity labels")
    close(scan["YB_obs"], OBS)
    ts = scan["transport_settings"]
    require(ts["zT_interval"] == [-1000.0, 3000.0] and ts["wall_core_zT"] == [-20.0, 30.0]
            and ts["dz_wall_T"] == 0.125 and ts["initial_nodes"] == 761
            and ts["tol"] == 1e-6 and ts["bc"] == "dirichlet",
            "Unexpected transport settings")
    max_asymp_diff = 0.0
    for i, (row, cut) in enumerate(zip(rows, selected), 1):
        require(row["pass_id"] == i and all(row[k] == cut[k] for k in cut),
                f"Survivor {i} does not match its input")
        require(row["transverse_ok"] and 0 < row["Tn_GeV"] < row["Tc_GeV"],
                f"Missing wall for {i}")
        lo_s, hi_s = row["wall_support_zT"]
        require(-20.0 < lo_s < 0.0 < hi_s < 30.0, f"Wall support outside core at {i}")
        for tag in SPEEDS:
            d = row["transport"][tag]
            require(d["ok"] and d["nodes"] >= 761 and d["max_bc"] < 1e-8,
                    f"Transport issue on row {i} at {tag}")
            ratio = row["YB_ov_obs_vw" + tag]
            close(row["YB_vw" + tag], OBS * ratio, absolute=1e-32)
            diff_a = abs(ratio - d["ratio_asymptotic_bc"])
            close(d["abs_diff_asymptotic_bc"], diff_a, absolute=1e-15)
            require(diff_a < 1e-7, f"Asymptotic BC mismatch on row {i} at {tag}: {diff_a}")
            max_asymp_diff = max(max_asymp_diff, diff_a)
            if row["l4"] == 0 and row["l7"][0] == 0:
                close(ratio, 0., absolute=1e-8)
    close(ts["max_abs_diff_vs_asymptotic_bc"], max_asymp_diff, absolute=1e-15)
    im = max(abs((complex(*r["l7"]) * complex(*r["rho"])).imag) for r in rows)
    close(scan["max_Im_l7rho_passing_JILA_Higgs_BFB"], im)
    # The nine named comparisons have their own list. The originally quoted
    # split example is outside the grid.
    examples = scan["ewbg_benchmarks"]
    require(len({x["name"] for x in examples}) == len(examples) == 9,
            "Expected nine named comparisons")
    old = next(x for x in examples if x["name"] == "BM_cust_m2p0_l7_0p02")
    require(all(r["l2"] != old["l2"] and r["l7"] != old["l7"]
                for r in scan["edm_grid"]), "Old off-grid illustration now in grid")
    maximum = 0.
    expected_peaks = {
        "010": (37, 10, +0.09987115),
        "030": (14, 6, -0.12785658),
        "055": (14, 6, -0.11661813),
    }
    for tag in SPEEDS:
        field = "YB_ov_obs_vw" + tag
        winner = max(rows, key=lambda x: abs(x[field]))
        r = winner[field]
        maximum = max(maximum, abs(r))
        peak = scan["max_abs_YB_ov_obs_by_speed"][tag]
        close(peak["abs_ratio"], abs(r))
        close(peak["ratio"], r)
        close(peak["YB"], winner["YB_vw" + tag])
        close(peak["speed"], int(tag) / 100)
        exp_gid, exp_pid, exp_val = expected_peaks[tag]
        require((peak["grid_id"], peak["pass_id"]) ==
                (winner["grid_id"], winner["pass_id"]) == (exp_gid, exp_pid),
                f"Wrong maximizer for {tag}")
        close(r, exp_val, absolute=5e-7)
        print(f"v = {int(tag)/100:.2f}   max |YB|/obs = {abs(r):.9f}   "
              f"signed {r:+.9f}   grid {winner['grid_id']} (pass {winner['pass_id']})")
    close(scan["max_abs_YB_ov_obs"], maximum)
    for splitting in (0, -1, -1.5, -2, -2.5):
        candidates = (r for r in rows if r["l4"] == splitting)
        _, gid, tag, ratio = max(
            (abs(r["YB_ov_obs_vw" + v]), r["grid_id"], v, r["YB_ov_obs_vw" + v])
            for r in candidates for v in SPEEDS)
        print(f"lambda4 = lambda5 = {splitting:4}   largest magnitude at grid {gid:3d}, "
              f"v = {int(tag)/100:.2f}   signed {ratio:+.9f}")
    witness = [quartic_witness(r) for r in rows]
    require(max(witness) < 0, "Quartic diagnostic changed")
    max_virial = max(abs(r["virial_1d"] - 1) for r in rows)
    max_bc = max(r["transport"][k]["max_bc"] for r in rows for k in SPEEDS)
    print(f"120 inputs, 23 screen passes, 69 converged estimates (max |diff vs asymp BC| = {max_asymp_diff:.3e}). "
          f"V4(i/500) from {min(witness):.8g} to {max(witness):.8g}.")
    print(f"Max. 1D virial departure {max_virial:.4g}, max. endpoint residual {max_bc:.4g}.")
    return rows


def check_benchmarks(results, saved):
    # Cross-check the saved flavor numbers with the direct rational integrals.
    test = bs.calculate(results)
    require(saved["inputs"] == test["inputs"], "Changed mixing constants")
    for key in ("reference", "BM_A", "BM_B"):
        row = saved[key]
        mhp, rho = row["mHp_GeV"], complex(*row["rho_tt"])
        ww, wh, hh = bs.integrated_boxes(mhp, n=8192)
        xi2 = abs(rho) ** 2 / (2 * (bs.MT / bs.VEV) ** 2)
        close(row["WH_fraction_of_SM"], xi2 * wh / ww, rel=1e-10)
        close(row["HH_fraction_of_SM"], xi2 ** 2 * hh / ww, rel=1e-10)
        close(row["relative_shift"], row["WH_fraction_of_SM"] + row["HH_fraction_of_SM"])
        close(row["DeltaMs_over_SM"], 1 + row["relative_shift"])
        for name, value in test[key].items():
            if isinstance(value, (float, int)):
                close(row[name], value, absolute=1e-13)
            else:
                require(row[name] == value, f"Flavor input mismatch at {key}.{name}")
        for name in ("relative_shift", "DeltaMs_over_SM", "mt_GeV"):
            close(saved["mt_sensitivity"][key][name], test["mt_sensitivity"][key][name])
        rs = sum(bs.shifts(mhp, row["approx_abs_rho_at_reference_shift"]))
        close(rs, saved["reference"]["relative_shift"])
        close(sum(bs.shifts(mhp, rho * 1j)), row["relative_shift"])
        close(sum(bs.shifts(mhp, 0)), 0.)
        print(f"{key}   DeltaMs/SM = {row['DeltaMs_over_SM']:.8f}   "
              f"shift {row['relative_shift']:+.4%}")
        if key == "reference":
            continue
        bm = results[key]
        require(row["excluded_by_Fig5_comparison"] and
                row["relative_shift"] > saved["reference"]["relative_shift"],
                f"{key} flavor status changed")
        attached = bm["constraints"]["Bs_mixing"]
        require(attached["excluded_by_Fig5_comparison"] is True,
                f"Missing flavor exclusion on {key}")
        close(attached["DeltaMs_over_SM"], row["DeltaMs_over_SM"])
        close(attached["reference_DeltaMs_over_SM"], saved["reference"]["DeltaMs_over_SM"])
        require(mhp == (350. if key == "BM_A" else 360.) and rho == -0.5j,
                f"Changed benchmark {key}")
        require(bm["bounce_3d"]["full_coupled_used"], f"Missing coupled bounce in {key}")
        history = bm["step2_history"]
        require(history["Tc"] > history["Tn"] > history["Tp"] > history["Te_1ov_e"]
                and history["completion_3pTdIdT"] < 0, f"History changed for {key}")
        factor = bm["washout"]["survival_factor"] / history["entropy_dilution_D"]
        for mode in ("twz", "twzphi", "LTE"):
            wall = bm["wall_and_transport"][mode]
            require(wall["transport_ok"], f"Failed benchmark transport in {key}")
            close(wall["YB_final_ov_obs_at_vp"], factor * wall["YB_init_ov_obs_at_vp"])
            close(wall["YB_final_ov_obs_at_vw"], factor * wall["YB_init_ov_obs_at_vw"])
        close(bm["step2_history"]["vw_used_for_perc"], bm["wall_and_transport"]["twz"]["vw"])


def check_washout(results, tests):
    for key in ("BM_A", "BM_B"):
        test = tests[key]
        wash = results[key]["washout"]
        history = results[key]["step2_history"]
        close(history["Tn_used_for_hydro_GeV"], history["Tn"], rel=0., absolute=0.003)
        close(test["I_washout_original"], wash["I_washout"])
        close(test["I_washout_transformed"], wash["I_washout"], rel=1e-6)
        close(wash["survival_factor"], math.exp(-wash["I_washout"]))
        close(test["abs_change_survival"], 0., absolute=1e-14)
        lo, hi = test["argument_range"]
        require(-(2 * math.pi) ** 2 < lo <= hi < -4 and test["unique_direct_arguments"] > 0,
                "Unsupported range for endpoint test")
        require(0 <= test["max_abs_change_JB"] < 1e-8, "Large thermal quadrature change")
        for d in test["flagged"]:
            require(lo <= d["a"] <= hi and d["abs_change"] <= test["max_abs_change_JB"],
                    "Inconsistent diagnostic for flagged thermal integral")
            close(d["abs_change"], abs(d["production"] - d["transformed"]), absolute=1e-15)
        print(f"{key}   largest change in JB = {test['max_abs_change_JB']:.3g}")


def check_summary(summary, scan, mixing, main_data):
    require(summary["verdict"] == "partial result", "Incorrect claim level")
    close(summary["YB_obs"], OBS)
    grid = summary["singlet_free"]
    for k in ("scan_size", "n_pass_higgs_jila_bfb", "n_transport_passing",
              "transport_settings", "max_abs_YB_ov_obs", "max_abs_YB_ov_obs_by_speed"):
        require(grid[k] == scan[k], f"Outdated scan summary in {k}")
    rows = scan["edm_grid_passing_higgs_jila_bfb"]
    by_gid = {r["grid_id"]: r for r in rows}
    close(grid["Lw_Tn_range"][0], min(r["LwT"] for r in rows))
    close(grid["Lw_Tn_range"][1], max(r["LwT"] for r in rows))
    subsets = grid["max_abs_YB_ov_obs_by_lambda4_eq_lambda5"]
    require({float(k) for k in subsets} == {r["l4"] for r in rows}, "Missing subset")
    for k, peak in subsets.items():
        close(peak, max(abs(r["YB_ov_obs_vw" + v]) for r in rows
                        if r["l4"] == float(k) for v in SPEEDS))
    sens = read("scan_sensitivity.json")
    conv = grid["transport_convergence_check"]
    for gid in (14, 37):
        gkey = f"grid_{gid}"
        by_name = {c["change"]: c["transport"] for c in sens["points"][gkey]["comparisons"]}
        for cname in ("original_short", "review_50_500", "review_80_500",
                      "ext_500_1500", "uniform_500_1500", "production",
                      "ext_1500_4000", "asymptotic_bc", "radial_129_fine"):
            for sp in SPEEDS:
                close(conv[gkey]["ratio_by_case"][cname][sp], by_name[cname][sp]["ratio_obs"])
    for mkey, expected_gid, expected_im in (("overall_and_vw030_vw055", 14, -0.25), ("vw010", 37, -0.08)):
        best = grid["maximizers"][mkey]
        row = by_gid[expected_gid]
        require(row["grid_id"] == best["grid_id"] == expected_gid and row["pass_id"] == best["pass_id"],
                f"Wrong maximizer {mkey}")
        close(best["abs_de_BZ_over_JILA"], row["de_ov_JILA"])
        close((complex(*row["l5"]) * complex(*row["rho"]) ** 2).imag, expected_im)
        require(best["rho_tt_re_im"] == row["rho"] and best["lambda7"] == row["l7"][0]
                and best["lambda2"] == row["l2"] and best["lambda4"] == best["lambda5"] == row["l4"],
                f"Incorrect maximizer parameters for {mkey}")
        close(best["LO_DeltaMs_relative_shift_without_filtering"],
              sum(bs.shifts(row["mHp_tree_GeV"], complex(*row["rho"]))))
    for key in ("BM_A", "BM_B"):
        bm = summary["singlet_extended"][key]
        require(bm["excluded_by_Fig5_comparison"] is True, f"Wrong status for {key}")
        for k in ("DeltaMs_over_SM", "relative_shift", "mHp_GeV", "illustrative_DeltaMs_ps_inv"):
            close(bm[k], mixing[key][k])
        for mode, rates in main_data[key]["wall_and_transport"].items():
            close(bm["illustrative_YB_final_over_obs"][mode], rates["YB_final_ov_obs_at_vp"])


def check_sensitivity(scan, test):
    """Check convergence tests at both grid maximizers (grids 14 and 37)."""
    require(test["speeds"] == scan["speeds"], "Wrong sensitivity speeds")
    by_gid = {r["grid_id"]: r for r in scan["edm_grid_passing_higgs_jila_bfb"]}
    expected_cases = [
        ("original_short", 65, [-30.0, 50.0], "uniform", 320, 1e-4, "dirichlet"),
        ("short_fine", 65, [-30.0, 50.0], "uniform", 641, 1e-6, "dirichlet"),
        ("review_50_500", 65, [-50.0, 500.0], "stretched", None, 1e-6, "dirichlet"),
        ("review_80_500", 65, [-80.0, 500.0], "stretched", None, 1e-6, "dirichlet"),
        ("ext_150_500", 65, [-150.0, 500.0], "stretched", None, 1e-6, "dirichlet"),
        ("ext_300_1000", 65, [-300.0, 1000.0], "stretched", None, 1e-6, "dirichlet"),
        ("ext_500_1500", 65, [-500.0, 1500.0], "stretched", None, 1e-6, "dirichlet"),
        ("uniform_500_1500", 65, [-500.0, 1500.0], "uniform", 16001, 1e-6, "dirichlet"),
        ("production", 65, [-1000.0, 3000.0], "stretched", 761, 1e-6, "dirichlet"),
        ("ext_1500_4000", 65, [-1500.0, 4000.0], "stretched", 761, 1e-6, "dirichlet"),
        ("asymptotic_bc", 65, [-20.0, 30.0], "uniform", 401, 1e-6, "asymptotic"),
        ("tol_1e7", 65, [-1000.0, 3000.0], "stretched", 761, 1e-7, "dirichlet"),
        ("wall_dx_00625", 65, [-1000.0, 3000.0], "stretched", None, 1e-6, "dirichlet"),
        ("radial_129", 129, [-1000.0, 3000.0], "stretched", 761, 1e-6, "dirichlet"),
        ("radial_129_fine", 129, [-1000.0, 3000.0], "stretched", None, 1e-6, "dirichlet"),
    ]
    require(set(test["points"]) == {"grid_14", "grid_37"}, "Expected convergence checks for grids 14 and 37")
    for gid in (14, 37):
        pt = test["points"][f"grid_{gid}"]
        row = by_gid[gid]
        require(pt["grid_id"] == gid and pt["pass_id"] == row["pass_id"], f"Wrong point metadata for {gid}")
        close(pt["Tn_GeV"], row["Tn_GeV"], rel=1e-7)
        cases = pt["comparisons"]
        require(len(cases) == len(expected_cases), f"Missing sensitivity cases at grid {gid}")
        for case, exp in zip(cases, expected_cases):
            name, nr, zT, grid_k, nz_exp, tol_e, bc_e = exp
            require((case["change"], case["nr"], case["zT"], case["grid"], case["tol"], case["bc"])
                    == (name, nr, zT, grid_k, tol_e, bc_e), f"Changed settings at grid {gid}, {name}")
            if nz_exp is not None:
                require(case["nz"] == nz_exp, f"Unexpected nz at grid {gid}, {name}")
            if nr == 65:
                close(case["LwT"], row["LwT"], rel=1e-6)
                close(case["dtheta"], row["dth"], rel=1e-6)
            for tag in SPEEDS:
                out = case["transport"][tag]
                require(out["ok"] and out["nodes"] >= case["nz"] and
                        out["max_bc"] < 1e-8 and math.isfinite(out["ratio_obs"]),
                        f"Sensitivity solve failed at grid {gid}, {name}, {tag}")
                if name == "production":
                    close(out["ratio_obs"], row["YB_ov_obs_vw" + tag], rel=1e-10, absolute=1e-12)
        by_name = {c["change"]: c["transport"] for c in cases}
        for tag in SPEEDS:
            p = by_name["production"][tag]["ratio_obs"]
            e = by_name["ext_1500_4000"][tag]["ratio_obs"]
            a = by_name["asymptotic_bc"][tag]["ratio_obs"]
            s5 = by_name["ext_500_1500"][tag]["ratio_obs"]
            u5 = by_name["uniform_500_1500"][tag]["ratio_obs"]
            close(p, e, absolute=1e-7)
            close(p, a, absolute=1e-7)
            close(s5, u5, absolute=1e-7)
        if gid == 14:
            # Verify review reference numbers on [-50, 500] and [-80, 500]
            close(by_name["review_50_500"]["010"]["ratio_obs"], +0.021, absolute=0.0005)
            close(by_name["review_50_500"]["030"]["ratio_obs"], -0.130, absolute=0.0005)
            close(by_name["review_50_500"]["055"]["ratio_obs"], -0.117, absolute=0.0005)
            close(by_name["review_80_500"]["010"]["ratio_obs"], +0.051, absolute=0.0005)
            close(by_name["original_short"]["010"]["ratio_obs"], -0.256741, absolute=5e-7)
        else:
            close(by_name["original_short"]["010"]["ratio_obs"], -0.118161, absolute=5e-7)
        mod = pt["modeling_checks"]
        require({"full_coupled_3d", "phase_cutoff_0p01", "tight_Tn", "ck_quad_fine"} <= set(mod),
                f"Missing modeling checks at grid {gid}")
        for mname in ("full_coupled_3d", "phase_cutoff_0p01", "tight_Tn", "ck_quad_fine"):
            for tag in SPEEDS:
                require(math.isfinite(mod[mname]["ratio_obs"][tag]),
                        f"Non-finite modeling check {mname} at grid {gid}, {tag}")
        print(f"Grid {gid}: production vs [-1500,4000] & asymptotic_bc agree to <1e-7; "
              f"uniform vs stretched [-500,1500] agree to <1e-7.")
    ext = test["extended_domain_check"]
    require(set(ext) == {"BM_A", "BM_B"}, "Missing extended domain checks")
    main_data = read("results_main.json")
    for bkey in ("BM_A", "BM_B"):
        for mode in ("LTE", "twz", "twzphi"):
            e = ext[bkey]["modes"][mode]
            close(e["archived_short_init"], main_data[bkey]["wall_and_transport"][mode]["YB_init_ov_obs_at_vp"])
            close(e["rel_change"], (e["converged_long_init"] - e["archived_short_init"]) / e["archived_short_init"])
            require(e["abs_diff_asymptotic_bc"] < 1e-7, f"Extended asymp mismatch at {bkey} {mode}")
    v010 = ext["BM_A"]["vw_scan_fixed_Tp"]["0.10"]
    close(v010["archived_short"], main_data["convergence_BM_A"]["transport"]["vw_scan_signed"]["0.10"])
    close(v010["rel_change"], (v010["converged_long"] - v010["archived_short"]) / v010["archived_short"])


def table_csv(rows):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(["pass_id", "grid_id", "lambda2", "lambda4_eq_lambda5", "lambda7",
                     "abs_rho_tt", "arg_rho_tt_deg", "kappa_V2", "sample_min_V4",
                     "V4_Phi2_i_Phi1_over_500", "abs_de_over_JILA", "Tn_proxy_GeV",
                     "Lw_Tn", "Delta_theta", "YB_vw010", "YB_vw030", "YB_vw055",
                     "YB_over_obs_vw010", "YB_over_obs_vw030", "YB_over_obs_vw055"])
    for r in rows:
        rho = complex(*r["rho"])
        writer.writerow([r["pass_id"], r["grid_id"], r["l2"], r["l4"], r["l7"][0],
                         round(abs(rho), 8), round(math.degrees(math.atan2(rho.imag, rho.real))),
                         r["kappa_V2"], r["bfb_min"], quartic_witness(r), r["de_ov_JILA"],
                         r["Tn_GeV"], r["LwT"], r["dth"],
                         *(r["YB_vw" + tag] for tag in SPEEDS),
                         *(r["YB_ov_obs_vw" + tag] for tag in SPEEDS)])
    return buf.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-csv", action="store_true", help="regenerate scan.csv")
    parser.add_argument("--recompute-cuts", action="store_true",
                        help="also recalculate the 120 numerical screen decisions")
    args = parser.parse_args()
    scan = read("nogo_cc_g2hdm.json")
    rows = check_scan(scan, args.recompute_cuts)
    thermal, mixing = read("results_main.json"), read("bs_mixing.json")
    check_benchmarks(thermal, mixing)
    check_washout(thermal, read("washout_check.json"))
    check_summary(read("result.json"), scan, mixing, thermal)
    check_sensitivity(scan, read("scan_sensitivity.json"))
    contents = table_csv(rows)
    path = HERE / "scan.csv"
    if args.write_csv:
        path.write_text(contents)
    else:
        require(path.read_text() == contents, "scan.csv out of sync")
    print("Saved-data checks passed.")


if __name__ == "__main__":
    main()
