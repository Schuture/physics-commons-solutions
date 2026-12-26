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
    t = 1/500
    z = 1j*t
    # X1 = 1, X2 = t^2, Z = i t. Test both the original and reduced forms.
    value = (row["l1"]/2 + row["l2"]*t**4/2 + row["l3"]*t**2
             + row["l4"]*abs(z)**2 + (complex(*row["l5"])*z*z).real
             + 2*((complex(*row["l6"]) + t**2*complex(*row["l7"]))*z).real)
    close(value, row["l1"]/2 + row["l2"]*t**4/2
          + row["l3"]*t**2 - 2*row["l6"][1]*t, absolute=1e-18)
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
        target = mag*(1+1j)/math.sqrt(2) if l7 == 0 and l4 < 0 else mag*1j
        close(abs(rho-target), 0, absolute=1e-15)
        close(r["mHp_tree_GeV"], 246.22*math.sqrt(r["l3"]/2))
        close(r["kappa_V2"], r["R_sm"][0]**2)
        close(r["de_BZ_ecm"], r["de_BZ_gam_ecm"] + r["de_BZ_Z_ecm"], absolute=1e-44)
        close(r["de_ov_JILA"], abs(r["de_BZ_ecm"])/JILA)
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
    require(scan["n_transport_passing"] == len(rows)*len(SPEEDS) == 69,
            "Expected 69 grid estimates")
    require(scan["speeds"] == dict(zip(SPEEDS, (0.10, 0.30, 0.55))),
            "Wrong velocity labels")
    close(scan["YB_obs"], OBS)
    for i, (row, cut) in enumerate(zip(rows, selected), 1):
        require(row["pass_id"] == i and all(row[k] == cut[k] for k in cut),
                f"Survivor {i} does not match its input")
        require(row["transverse_ok"] and 0 < row["Tn_GeV"] < row["Tc_GeV"],
                f"Missing wall for {i}")
        for tag in SPEEDS:
            d = row["transport"][tag]
            require(d["ok"] and d["nodes"] >= 320 and d["max_bc"] < 1e-8,
                    f"Transport issue on row {i} at {tag}")
            ratio = row["YB_ov_obs_vw"+tag]
            close(row["YB_vw"+tag], OBS*ratio, absolute=1e-32)
            if row["l4"] == 0 and row["l7"][0] == 0:
                close(ratio, 0., absolute=1e-8)
    im = max(abs((complex(*r["l7"])*complex(*r["rho"])).imag) for r in rows)
    close(scan["max_Im_l7rho_passing_JILA_Higgs_BFB"], im)
    # The nine named comparisons have their own list. One also occurs in
    # the grid. The originally quoted split example is outside the grid.
    examples = scan["ewbg_benchmarks"]
    require(len({x["name"] for x in examples}) == len(examples) == 9,
            "Expected nine named comparisons")
    old = next(x for x in examples if x["name"] == "BM_cust_m2p0_l7_0p02")
    require(all(r["l2"] != old["l2"] and r["l7"] != old["l7"]
                for r in scan["edm_grid"]), "Old off-grid illustration now in grid")
    close(abs(old["YB_ov_obs_vw010"]), 0.03425778, absolute=1e-7)
    maximum = 0.
    for tag in SPEEDS:
        field = "YB_ov_obs_vw"+tag
        winner = max(rows, key=lambda x: abs(x[field]))
        r = winner[field]
        maximum = max(maximum, abs(r))
        peak = scan["max_abs_YB_ov_obs_by_speed"][tag]
        close(peak["abs_ratio"], abs(r))
        close(peak["ratio"], r)
        close(peak["YB"], winner["YB_vw"+tag])
        close(peak["speed"], int(tag)/100)
        require((peak["grid_id"], peak["pass_id"]) ==
                (winner["grid_id"], winner["pass_id"]), "Wrong maximizer")
        print(f"v = {int(tag)/100:.2f}   max |YB|/obs = {abs(r):.9f}   "
              f"signed {r:+.9f}   grid {winner['grid_id']}")
    close(scan["max_abs_YB_ov_obs"], maximum)
    # Magnitudes in the review are rounded to three decimals. In the
    # unflipped convention both examples have negative signed yields.
    for gid, values in [(14, (0.257, 0.166, 0.116)), (37, (0.118,))]:
        r = next(x for x in rows if x["grid_id"] == gid)
        for tag, expected in zip(SPEEDS, values):
            close(r["YB_ov_obs_vw"+tag], -expected, absolute=0.0005)
    for splitting in (0, -2):
        candidates = (r for r in rows if r["l4"] == splitting)
        _, gid, tag, ratio = max(
            (abs(r["YB_ov_obs_vw"+v]), r["grid_id"], v, r["YB_ov_obs_vw"+v])
            for r in candidates for v in SPEEDS)
        print(f"lambda4 = lambda5 = {splitting}   largest magnitude at grid {gid}, "
              f"v = {int(tag)/100:.2f}   signed {ratio:+.9f}")
    witness = [quartic_witness(r) for r in rows]
    require(max(witness) < 0, "Quartic diagnostic changed")
    max_virial = max(abs(r["virial_1d"] - 1) for r in rows)
    max_bc = max(r["transport"][k]["max_bc"] for r in rows for k in SPEEDS)
    print(f"120 inputs, 23 screen passes, 69 signed estimates. "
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
        xi2 = abs(rho)**2/(2*(bs.MT/bs.VEV)**2)
        close(row["WH_fraction_of_SM"], xi2*wh/ww, rel=1e-10)
        close(row["HH_fraction_of_SM"], xi2**2*hh/ww, rel=1e-10)
        close(row["relative_shift"], row["WH_fraction_of_SM"] + row["HH_fraction_of_SM"])
        close(row["DeltaMs_over_SM"], 1+row["relative_shift"])
        for name, value in test[key].items():
            if isinstance(value, (float, int)):
                close(row[name], value, absolute=1e-13)
            else:
                require(row[name] == value, f"Flavor input mismatch at {key}.{name}")
        for name in ("relative_shift", "DeltaMs_over_SM", "mt_GeV"):
            close(saved["mt_sensitivity"][key][name], test["mt_sensitivity"][key][name])
        rs = sum(bs.shifts(mhp, row["approx_abs_rho_at_reference_shift"]))
        close(rs, saved["reference"]["relative_shift"])
        close(sum(bs.shifts(mhp, rho*1j)), row["relative_shift"])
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
        factor = bm["washout"]["survival_factor"]/history["entropy_dilution_D"]
        for mode in ("twz", "twzphi", "LTE"):
            wall = bm["wall_and_transport"][mode]
            require(wall["transport_ok"], f"Failed benchmark transport in {key}")
            close(wall["YB_final_ov_obs_at_vp"], factor*wall["YB_init_ov_obs_at_vp"])
            close(wall["YB_final_ov_obs_at_vw"], factor*wall["YB_init_ov_obs_at_vw"])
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
        require(-(2*math.pi)**2 < lo <= hi < -4 and test["unique_direct_arguments"] > 0,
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
              "max_abs_YB_ov_obs", "max_abs_YB_ov_obs_by_speed"):
        require(grid[k] == scan[k], f"Outdated scan summary in {k}")
    rows = scan["edm_grid_passing_higgs_jila_bfb"]
    close(grid["Lw_Tn_range"][0], min(r["LwT"] for r in rows))
    close(grid["Lw_Tn_range"][1], max(r["LwT"] for r in rows))
    subsets = grid["max_abs_YB_ov_obs_by_lambda4_eq_lambda5"]
    require({float(k) for k in subsets} == {r["l4"] for r in rows}, "Missing subset")
    for k, peak in subsets.items():
        close(peak, max(abs(r["YB_ov_obs_vw"+v]) for r in rows
                        if r["l4"] == float(k) for v in SPEEDS))
    test = grid["transport_interval_check"]
    for case in read("scan_sensitivity.json")["comparisons"]:
        close(test["ratio_at_010_by_case"][case["change"]], case["transport"]["010"]["ratio_obs"])
    best = grid["maximizer"]
    row = rows[best["pass_id"]-1]
    require(row["grid_id"] == best["grid_id"] == 14, "Wrong maximizing point")
    close(best["abs_de_BZ_over_JILA"], row["de_ov_JILA"])
    close((complex(*row["l5"]) * complex(*row["rho"])**2).imag, -0.25)
    require(best["rho_tt_re_im"] == row["rho"] and best["lambda7"] == row["l7"][0]
            and best["lambda2"] == row["l2"] and best["lambda4"] == best["lambda5"] == row["l4"],
            "Incorrect maximizer parameters")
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
    """Check that the extra solves use the reported grid maximum at fixed Tn."""
    require(test["speeds"] == scan["speeds"], "Wrong sensitivity speeds")
    row = max(scan["edm_grid_passing_higgs_jila_bfb"],
              key=lambda r: max(abs(r["YB_ov_obs_vw"+k]) for k in SPEEDS))
    require(all(test[k] == row[k] for k in ("grid_id", "pass_id")),
            "Sensitivity test at the wrong point")
    close(test["Tn_GeV"], row["Tn_GeV"], rel=1e-7)
    settings = [
        ("original", 65, [-30, 50], 320, 1e-4),
        ("tolerance", 65, [-30, 50], 320, 1e-6),
        ("mesh", 65, [-30, 50], 641, 1e-6),
        ("ahead", 65, [-30, 80], 881, 1e-6),
        ("domain", 65, [-50, 80], 1041, 1e-6),
        ("long", 65, [-50, 140], 1521, 1e-6),
        ("longer", 65, [-50, 240], 2321, 1e-6),
        ("radial", 129, [-50, 80], 1041, 1e-6),
    ]
    cases = test["comparisons"]
    require(len(cases) == len(settings), "Missing sensitivity case")
    for case, expected in zip(cases, settings):
        require(tuple(case[k] for k in ("change", "nr", "zT", "nz", "tol")) == expected,
                "Changed sensitivity settings")
        if case["nr"] == 65:
            close(case["LwT"], row["LwT"], rel=1e-6)
            close(case["dtheta"], row["dth"], rel=1e-6)
        for tag in SPEEDS:
            out = case["transport"][tag]
            require(out["ok"] and out["nodes"] >= case["nz"] and
                    out["max_bc"] < 1e-8 and math.isfinite(out["ratio_obs"]),
                    "Sensitivity solve failed")
            if case["change"] == "original":
                close(out["ratio_obs"], row["YB_ov_obs_vw"+tag], rel=1e-6, absolute=1e-9)
    by_name = {c["change"]: c["transport"] for c in cases}
    short = by_name["mesh"]["010"]["ratio_obs"]
    long = by_name["longer"]["010"]["ratio_obs"]
    require(short < 0 < long, "Revisit the reported interval sensitivity at v = 0.10")
    print(f"v = 0.10, same spacing   [-30,50] {short:+.6f}   [-50,240] {long:+.6f}")
    for base, end in (("mesh", "domain"), ("domain", "radial")):
        delta = [by_name[end][k]["ratio_obs"] / by_name[base][k]["ratio_obs"] - 1
                 for k in SPEEDS]
        print(f"At the grid maximum, relative changes from {base} to {end}:",
              ", ".join(f"{x:+.3%}" for x in delta))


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
                         *(r["YB_vw"+tag] for tag in SPEEDS),
                         *(r["YB_ov_obs_vw"+tag] for tag in SPEEDS)])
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
