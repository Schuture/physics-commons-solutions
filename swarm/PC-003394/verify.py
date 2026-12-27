"""Quick consistency tests for the revised data products (standard library).

This is not a physics referee or an independent error estimate. The equation
solves can be rerun separately with reproduce.sh. No original files needed.
"""

import json
import math
from pathlib import Path
from radial_bound import certificate


DATA = Path(__file__).resolve().parent / "data"
KEYS = ("LO", "Z1", "Z1e-2", "Z1e-4", "HTL")


def require(condition, what):
    if not condition:
        raise ValueError(what)


def close(x, y, atol=0.0, rtol=0.0):
    require(math.isclose(x, y, abs_tol=atol, rel_tol=rtol), f"{x} differs from {y}")


def strictly_finite(obj):
    if isinstance(obj, float):
        require(math.isfinite(obj), "non-finite JSON number")
    elif isinstance(obj, list):
        for item in obj:
            strictly_finite(item)
    elif isinstance(obj, dict):
        for item in obj.values():
            strictly_finite(item)


def read(name):
    obj = json.loads((DATA / (name + ".json")).read_text())
    strictly_finite(obj)
    return obj


def check_branch():
    grid = read("bounce_check")
    hot = read("branch_checks")
    tension, act = certificate()
    close(hot["action_lower"], float(act), 1.0e-12)
    close(hot["tension_lower"], float(tension), 1.0e-12)
    require(len(grid) == len(hot["hot_checks"]) == 6, "branch scan length")
    for row, test in zip(grid, hot["hot_checks"]):
        close(test["M_S"], row["M_S"])
        require(
            len(row["samples"]) >= 51
            and row["min_radial"][0] < 0 < row["min_radial"][1],
            "radial branch",
        )
        require(
            test["min_k"] >= 2.6
            and test["min_scale"] >= 2.15
            and test["min_increment_p"] > 0,
            "hot coefficients",
        )
        require(
            all(r["B"] > 140 and r["dB_dT"] > 0 for r in test["extra"]), "upper branch"
        )
        if row["M_S"] <= 215.5:
            require(
                min(t[1] for t in row["samples"]) > 140 and row["B_min"] > 140,
                "numerical action minimum",
            )
        else:
            require(row["B_min"] < 140, "missing lower bracket")
    phases = hot["phases"]
    require(
        phases["T_yS_zero"] > phases["T_y_zero"] > phases["T_c"] > phases["T_n"]
        and phases["min_higgs_curvature_singlet"] > 0
        and phases["tree"]["ew_global_T0"],
        "order of tree phases",
    )
    bound = hot["singlet"]
    close(bound["maximum"], max(r[1] for r in bound["rows"]))
    require(
        len(bound["rows"]) == 33 and max(max(r[1:]) for r in bound["rows"]) < 0.255,
        "singlet quadratic form",
    )
    r = next(q for q in grid if q["M_S"] == 215.0)
    close(r["T_c"], 123.474956, 1.0e-6)
    close(r["vc_over_Tc"], 0.929717, 1.0e-6)
    close(r["B_min"], 170.318865, 1.0e-5)
    close(r["mass_terms_Tc"]["ell"], 0.7498895523, 1.0e-10)
    return r


def check_history(r):
    close(r["B"], 140.0, 2.0e-5)
    require(r["T_n"] < r["T_c"] and r["dB_dT"] > 0, "high-temperature crossing")
    require(r["radial_eigenvalues"][0] < 0 < r["radial_eigenvalues"][1], "radial index")
    require(
        abs(r["bounce_virial"]) < 2.0e-5 and r["bounce_residual"] < 1.0e-6,
        "bounce accuracy",
    )
    close(r["y_Tc"] ** 2 / r["x_Tc"], r["yS_Tc"] ** 2 / r["x_S_Tc"], rtol=1.0e-9)
    vp = math.sqrt(-r["y_Tn"] / r["x_Tn"])
    close(r["vn_over_Tn"], vp * math.sqrt(r["g3_sq_over_T_n"]), rtol=1.0e-11)
    singlet = math.sqrt(r["yS_Tn"] + 0.5 * r["x_HS_Tn"] * vp**2)
    close(singlet / vp, r["mS_ew_over_2mW_Tn"], rtol=1.0e-10)
    sph = r["sphaleron"]
    close(4 * math.pi * vp * sph["E"], r["S3D_Tn"], rtol=1.0e-8)
    close(r["Gamma_LO_over_T4_n"], math.exp(-r["S3D_Tn"]), rtol=1.0e-11)
    require(
        sph["omega0_sq_fine"] > 0 and sph["n_neg_rad"] == 0 and sph["mu_d2E"] < 0,
        "restricted stability",
    )


def check_grid(r):
    for k in KEYS:
        x = r["W"][k]
        require(x > 0, "positive washout required")
        close(x, r["W_by_intervals"]["1024"][k])
        close(x, r["W_by_intervals"]["512"][k], rtol=5.0e-8)
        close(x, r["W_GL"][k], rtol=5.0e-8)
    close(r["W"]["Z1"] * 0.01, r["W"]["Z1e-2"], rtol=1.0e-12)
    close(r["W"]["Z1"] * 0.0001, r["W"]["Z1e-4"], rtol=1.0e-12)
    return max(
        abs(r["W"][k] / rule[k] - 1.0)
        for rule in [r["W_GL"], r["W_by_intervals"]["512"]]
        for k in KEYS
    )


def check_thermal():
    ctrl = read("controls")
    inputs = read("posted_inputs")["points"]
    paired = read("refit_inputs")
    rows = list(ctrl["posted_Tn"])
    require(
        len(rows) == len(inputs) == len(paired["posted_models"]) == 11, "posted inputs"
    )
    for orig, r, updated in zip(inputs, rows, paired["posted_models"]):
        for k, v in orig.items():
            require(v == r[k], "wrong posted control")
            if k not in ("T_n", "sample"):
                require(updated["model"][k] == v, "refit model changed")
        close(r["redetermined_B"], 140.0, 2.0e-6)
    for r, x in zip(rows, (0.00044027716, 2.43746124, 1991.76241)):
        close(r["W"]["LO"], x, rtol=2.0e-7)
        close(r["W_grid_only"]["LO"], x, rtol=2.0e-7)
        require(r["W_28_replay"]["LO"] > r["W"]["LO"], "old-grid control")
    close(ctrl["interpolated_LO_control"]["vc_over_Tc"], 0.55500, 1.0e-5)
    close(ctrl["interpolated_LO_control"]["vn_over_Tn"], 0.88706, 1.0e-5)
    more = []
    for r in paired["posted_models"] + list(paired["mass_variants_215"].values()):
        require(abs(r["fd_dB_dT_at_min"]) < 1.0e-4, "minimum slope")
        if r["status"] == "crossing":
            require(r["B_min"] < 140, "threshold at minimum")
            more.append(r)
        else:
            require(
                r["B_min"] > 140 and r["W"] is None and r["T_n"] is None, "unassigned W"
            )
    th = read("thresholds")
    var = read("variations")
    for group in ("F2", "F1", "control_F2"):
        require(tuple(r["key"] for r in th[group]) == KEYS, "threshold prescriptions")
    roots = (
        sum(th.values(), [])
        + [d["crossing"] for d in var["variations"]]
        + list(var["Z1_at_mu_double"].values())
    )
    for r in roots:
        close(r["W"][r["key"]], r["target"], rtol=5.0e-8)
    r = th["F2"][0]
    for k, x in zip(
        ("M_S", "T_c", "T_n", "vc_over_Tc", "vn_over_Tn", "S3D_Tn"),
        (218.032341, 131.893262, 124.424413, 0.619727, 0.887471, 34.203845),
    ):
        close(r[k], x, 2.0e-6)
    checks = read("checks")
    for label in checks:
        d = checks[label]
        close(d["fd_dB_dT"], th[label][0]["dB_dT"], rtol=2.0e-6)
        side = [s["W"]["LO"] for s in d["side_checks"]]
        require(side == sorted(side) and side[1] < 1 < side[3], "local direction")
        for k in ("M_S", "T_n", "vc_over_Tc", "vn_over_Tn"):
            close(d["roots"][-1][k], th[label][0][k], 2.0e-7)
    res = read("threshold_resolution")
    require(len(roots) == len(res["thresholds"]) == 31, "missing tight solves")
    for n in res["normalization"]["rows"]:
        a = n["projection"]
        close(a["source"], a["quadratic"], rtol=1.0e-7)
        close(
            n["Nrot_regular"] ** 2, 2.0 / 3.0 * (a["raw"] - a["source"]), rtol=1.0e-12
        )
    for d in res["thresholds"]:
        close(d["refined"]["W_GL"], d["target"], rtol=1.0e-7)
        require(
            max(abs(x) for x in d["change"].values()) < 1.0e-5, "refined root moved"
        )
    histories = sum(read("central").values(), []) + roots + more
    for h in histories:
        check_history(h)
    err = max(check_grid(h) for h in rows + histories)
    print(
        f"{len(rows)} posted controls, {len(roots)} refined thresholds, {len(rows + histories)} thermal rows"
    )
    print(f"Largest relative quadrature difference at fixed endpoints {err:.3g}")
    print(f"F2 W0=1 at M={r['M_S']:.6f}, Tc={r['T_c']:.6f}, Tn={r['T_n']:.6f} GeV")
    return r


def check_fluctuations():
    det = read("singlet_loop")
    for name, x in (
        ("posted_214.5", 11.75721),
        ("posted_215.0", 11.84116),
        ("control_F2", 11.83419),
        ("F2", 11.85562),
    ):
        data = det[name].get("det", det[name])
        f = data["series"][-1]["sph"]
        close(f["D"], x, 1.0e-5)
        close(f["kappa"], math.exp(-f["D"]), rtol=1.0e-9)
        for d in data["series"][-1].values():
            close(d["D"], d["born"] + d["partial_sum"] + d["tail"], 1.0e-9)
            require(d["lowest_eigenvalue"] > 0, "SS operator positivity")
        if "check" in det[name]:
            c = det[name]["check"]
            for a, b in (("fixed_M", "predicted_fixed_M"), ("crossing", "predicted")):
                for u, v in zip(c[a], c[b]):
                    close(u, v, 0.0001)
    lr = det["F2"]["linear_response"]
    close(lr["dTn"], -lr["D_bubble_SS"] / lr["dB_dT"], 1.0e-8)
    close(lr["D_bubble_SS"], 315.52146, 0.0001)
    wd = lr["crossing_derivatives"]["weighted_D"]
    close(wd["mean_D"], wd["half"]["mean_D"], 0.0001)
    print(
        f"Singlet half log determinants at revised crossing {lr['D_sph']:.6f}, {lr['D_bubble_SS']:.5f} (bubble block)"
    )


def check_alternatives(row, minimum):
    a = read("crosschecks")
    close(a["matching"]["direct_degeneracy_215"], minimum["T_c"], 1.0e-8)
    require(
        max(d["max_abs_mass2_error"] for d in a["matching"]["mass2_checks"]) < 1.0e-7,
        "matching",
    )
    close(a["minimum_215"]["B"], minimum["B_min"], 1.0e-5)
    close(a["F2"]["B"], row["B"], 1.0e-5)
    close(a["F2"]["S_sph"], row["S3D_Tn"], 1.0e-6)
    for name in ("F2", "posted_214.5", "posted_215.0"):
        require(
            abs(a[name]["sph"]["difference"]) < 1.0e-5,
            "alternate sphaleron determinant",
        )
    require(
        abs(a["F2"]["SS_bubble"]["difference"]) < 1.0e-4, "alternate bubble determinant"
    )
    for h in a["direct_W"]:
        close(h["W_by_step_GeV"]["0.0625"], h["W_GL"], rtol=1.0e-6)
    refs = read("minimal_reference")
    for r in refs.values():
        close(r["B"], 140.0, 1.0e-7)
        close(r["W_GL"], 1.0, 1.0e-7)
        close(r["W_by_intervals"]["512"], 1.0, 1.0e-7)
        close(r["T_c"], row["T_c"], 1.0e-7)
        for k in ("vn_over_Tn", "vc_over_Tc"):
            close(row[k] - r[k], r["differences_F2_minus_minimal"][k], 1.0e-9)
            close(r[k], refs["finite_GL"][k], 1.0e-7)
        close(r["x"], 0.03091763, 1.0e-7)


def check_archived_quadrature():
    controls = read("controls")["posted_Tn"]
    grid = read("posted_grid")
    require(len(grid["posted_Tn"]) == len(controls), "incomplete archived check")
    for r, test in zip(controls, grid["posted_Tn"]):
        for k in ("M_S", "T_n", "a2", "b4", "mu_4d_factor"):
            close(r[k], test[k])
        for k in KEYS:
            close(r["W_grid_only"][k], test["W_GL"][k], rtol=1.0e-7)
        const = test["constant_eta"]
        close(const["eta"], const["eta_half"], rtol=1.0e-7)
        close(const["W_by_intervals"]["1024"], r["W_const_eta"], rtol=1.0e-7)
        close(
            const["W_by_intervals"]["1024"], const["W_by_intervals"]["512"], rtol=1.0e-6
        )
    roots = grid["F2_unit_targets"]
    require(
        tuple(d["key"] for d in roots) == KEYS + ("Z1",), "missing archival threshold"
    )
    for d in roots:
        close(d["B"], 140.0, 2.0e-5)
        close(d["W_GL"], 1.0, 1.0e-7)
        close(d["W_by_intervals"]["1024"], 1.0, 1.0e-7)
        require(
            max(abs(x) for x in d["GL_minus_512"].values()) < 1.0e-5, "archived grid"
        )
    print(
        "Six additional W=1 controls passed with the spatial prescription held fixed."
    )


def check_result(row):
    path = DATA.parent / "result.json"
    if not path.is_file():
        return
    doc = json.loads(path.read_text())
    ref = read("minimal_reference")["finite_GL"]
    for section, history in (
        ("unit_crossing_GeV", row),
        ("minimal_reference_GeV", ref),
    ):
        for k, value in doc[section].items():
            if k in ("M_S", "T_c", "T_n"):
                close(value, history[k], atol=5.1e-7)
            elif k == "S3D_Tn":
                close(value, history[k], atol=5.1e-8)
            elif k == "Gamma_LO_over_T4_n":
                close(value, history[k], rtol=5.1e-9)
            else:
                close(value, history[k], atol=5.1e-10)
    if "singlet_loop_at_crossing" in doc:
        sl = read("singlet_loop")["F2"]
        sph = sl["det"]["series"][-1]["sph"]
        lr = sl["linear_response"]
        s = doc["singlet_loop_at_crossing"]
        close(s["D_sph_minus_ln_kappa_S"], sph["D"], atol=5.1e-6)
        close(s["kappa_S"], sph["kappa"], rtol=5.1e-7)
        close(s["D_bubble_SS"], lr["D_bubble_SS"], atol=5.1e-6)
        close(s["tree_bubble_action_B"], 140.0, atol=1.0e-12)


if __name__ == "__main__":
    minimum = check_branch()
    row = check_thermal()
    check_fluctuations()
    check_alternatives(row, minimum)
    check_result(row)
    check_archived_quadrature()
    from review_tables import OUTPUT, summary

    if OUTPUT.is_file():
        require(OUTPUT.read_text() == summary(), "stale comparison tables")
    print("All revision consistency checks passed.")
