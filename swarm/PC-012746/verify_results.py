"""Audit saved numerical evidence independently of the ODE solver (standard library).

Recomputes signs, layer balances, normalized consumption and refinement
differences. Run from any directory with python3 path/to/verify_results.py.
"""

from __future__ import annotations

import json
from math import isclose, isfinite
from pathlib import Path

from model_params import F, M_H2O, RHO_W, make_case

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
AN, CH = "F_w_an_mmol", "F_w_CH_mmol"
NET = "net_cons_over_stoich"
CASES = ("20um_8M", "50um_8M", "80um_8M", "50um_ideal", "50um_15M", "50um_5M")


def require(valid, message):
    if not valid:
        raise ValueError(message)


def close(a, b, tol=2e-10):
    require(isclose(a, b, rel_tol=1.0e-11, abs_tol=tol), f"{a} vs {b}, tolerance {tol}")


def load(name):
    text = (DATA / f"{name}.json").read_text(encoding="utf-8")
    return json.loads(text, parse_constant=lambda x: require(False, x))


def trap(t, y):
    return sum(0.5 * (a + b) * (v - u) for a, b, u, v in zip(y, y[1:], t, t[1:]))


def point(rows, t):
    return next(r for r in rows if r["t_s"] == t)


def check_quadrature(case):
    """Rebuild nested time grids from saved samples and integrate each domain."""
    z = case["up_trace"]
    t = z["t_s"]
    require(all(b > a for a, b in zip(t, t[1:])), "output order")
    require(all(len(arr) == len(t) for arr in z.values()), "trace lengths")
    fixed = {t.index(r["t_s"]) for r in case["up"]}
    # Of the fixed output times, only 300 s also lies on the log grid.
    geom = sorted((set(range(len(t))) - fixed) | {len(t) - 1})
    require(len(geom) == 961, "log sample count")
    for j in range(len(t)):
        close(z["F_an"][j], z["diff_an"][j] + z["EOD_an"][j])
        close(z["reaction"][j], z["R5"][j] + z["CT"][j] + z["R12"][j])
        close(z["rate_MEA"][j], z["F_an"][j] - z["F_CH"][j] + z["reaction"][j])
        close(z["rate_MEA"][j], sum(z["rate_" + layer][j] for layer in ("M", "CL", "DM")))
        close(z["inv_MEA"][j], sum(z["inv_" + layer][j] for layer in ("M", "CL", "DM")))
    for end in (0.001, 300.0):
        residues = []
        series = case["integrated_check"][f"{end:g}s"]
        require([r["log_intervals"] for r in series] == [240, 480, 960], "quadrature levels")
        for row in series:
            stride = 960 // row["log_intervals"]
            ix = [j for j in sorted(fixed | set(geom[::stride])) if t[j] <= end]
            require(len(ix) == row["samples"] and t[ix[-1]] == end, "quadrature endpoints")
            for domain in ("M", "CL", "DM", "CH", "MEA"):
                stored = row["by_domain"][domain]
                v = z["inv_" + domain]
                change = v[ix[-1]] - v[0]
                rates = [z["rate_" + domain][j] for j in ix]
                if domain == "MEA":
                    rates = [
                        z["F_an"][j] - z["F_CH"][j] + z["R5"][j] + z["R12"][j] + z["CT"][j] for j in ix
                    ]
                integral = trap([t[j] for j in ix], rates)
                close(change, stored["change_mmol_m2"])
                close(integral, stored["integral_mmol_m2"])
                close(change - integral, stored["residual_mmol_m2"])
            residues.append(change - integral)
        print(
            f"  {end:g} s, MEA ΔW={change:+.8g}, integral={integral:+.8g}, gaps (240,480,960 intervals)",
            *[f"{gap:+.4g}" for gap in residues],
        )
        require(abs(residues[-1]) < (0.000001 if end == 0.001 else 0.02), "integrated balance")


def check_step(protocols, result):
    d = load("step_budget")
    p = make_case("hydrated")
    close(d["F_C_mol"], F)
    close(d["xi_L"], p.xi_L_base)
    close(d["xi_V"], p.xi_V_base)
    close(d["EOD_pure_liquid"], -1.0e3 * p.xi_L_base * 2000.0 / F)
    p1b = protocols["P1_current_steps"]["sharp_steps_0_200_0"]["hydrated_50um"]
    t = p1b["trajectory"]
    k = t["t_s"].index(0.001)

    def old(name):
        return t[name][k]

    raw = d["original_1ms"]
    close(raw["R5"], old("src_B_R5_mmol"))
    close(raw["R12"], old("src_B_w_mmol") - old("src_B_R5_mmol"))
    close(raw["CT"], old("src_CT_w_mmol"))
    close(raw["reaction"], raw["CT"] + raw["R5"] + raw["R12"])
    close(raw["F_an"], old(AN))
    close(raw["F_CH"], old("F_w_CH_tot_mmol"))
    close(raw["EOD_an"], old("F_w_an_eod_mmol"))
    close(raw["rate_MEA"], raw["reaction"] + raw["F_an"] - raw["F_CH"])
    require(abs(t["src_B_R5_mmol"][0]) < 1e-6, "startup R5 at t=0")
    print(
        "Original 1 ms",
        "R5={R5:+.6f} CT={CT:+.6f} R12={R12:+.6f} S={reaction:+.6f} dW={rate_MEA:+.6f}".format(**raw),
    )
    print("Pure liquid EOD %+.6f mmol m^-2 s^-1" % d["EOD_pure_liquid"])
    for name in ("initial_start", "held_step", "held_step_finer", "held_step_radau"):
        case = d[name]
        require(case["hold_s"] == (0 if name == "initial_start" else 900), name)
        if case["hold_s"]:
            close(case["before"]["i_mA_cm2"], 0.01)
            pairs = [(case["before"], case["up"][0])]
            if "down" in case:
                pairs.append((case["up"][-1], case["down"][0]))
            for left, right in pairs:
                for key in (
                    "inv_MEA",
                    "inv_CH",
                    "inv_M",
                    "inv_CL",
                    "inv_DM",
                    "diff_an",
                    "F_CH",
                    "R5",
                    "R12",
                    "CT",
                ):
                    close(left[key], right[key])
                close(right["rate_MEA"] - left["rate_MEA"], right["EOD_an"] - left["EOD_an"])
            print(
                name,
                "upward step ΔEOD = Δstorage rate",
                case["up"][0]["EOD_an"] - case["before"]["EOD_an"],
            )
        pre = [case["before"]] if case["hold_s"] else []
        for r in pre + case["up"] + case.get("down", []):
            xi = r["S_M_face"] * p.xi_L_base + (1 - r["S_M_face"]) * p.xi_V_base
            close(r["xi_face"], xi)
            close(r["EOD_an"], -xi * r["i_mA_cm2"] * 1.0e4 / F)
            close(r["F_an"], r["EOD_an"] + r["diff_an"])
            close(r["R5"], r["R5_M"] + r["R5_CL"])
            close(r["R12"], r["R12_M"] + r["R12_CL"])
            close(r["reaction_M"], r["R5_M"] + r["R12_M"])
            close(r["reaction_CL"], r["R5_CL"] + r["R12_CL"] + r["CT"])
            close(r["reaction"], r["reaction_M"] + r["reaction_CL"])
            close(r["rate_M"], r["F_an"] - r["F_M_CL"] + r["reaction_M"])
            close(r["rate_CL"], r["F_M_CL"] - r["F_CL_DM"] + r["reaction_CL"])
            close(r["rate_L_CL"], -r["F_CL_DM_liquid"] + r["GL_CL"] - r["LI"])
            close(r["rate_DM"], r["F_CL_DM"] - r["F_CH"])
            close(r["rate_MEA"], r["F_an"] - r["F_CH"] + r["reaction"])
            close(r["rate_MEA"], r["rate_M"] + r["rate_CL"] + r["rate_DM"])
            close(r["inv_MEA"], r["inv_M"] + r["inv_CL"] + r["inv_DM"])
            close(r["inv_L_CL"], r["s_CL"] * p.L_CL * p.eps_pore_CL * RHO_W / M_H2O * 1.0e3)
            require(r["max_layer_rate_error"] < 1.0e-7, "layer sum")
        r = point(case["up"], 0.001)
        print(
            name,
            "xi={xi_face:.7f} EOD={EOD_an:+.6f} S={reaction:+.6f} "
            "dW={rate_MEA:+.6f} M={rate_M:+.6f} CL={rate_CL:+.6f} "
            "DM={rate_DM:+.6f} CH={rate_CH:+.6f}".format(**r),
        )
        if name == "initial_start":
            delta = max(abs(r[k] - v) for k, v in raw.items())
            close(delta, d["max_original_rerun_difference_1ms"])
            require(delta < 0.002, "original startup reproduction")
        else:
            close(r["reaction"], 10.3204, 0.002)
            require(r["rate_MEA"] < 0 and r["rate_CL"] < 0 and r["rate_M"] < 0, "storage signs")
        if "up_trace" not in case:
            continue
        z = case["up_trace"]
        check_quadrature(case)
        for key, times in case["tau90_brackets_s"].items():
            v = z[key]
            i = next(i for i, x in enumerate(v) if (x - v[0]) / (v[-1] - v[0]) >= 0.90)
            require(z["t_s"][i - 1 : i + 1] == times, "90% sampling bracket")
        tau_key = (
            "held_0.01_to_200_brackets_16_10_12"
            if name == "held_step"
            else "held_0.01_to_200_brackets_32_20_20"
        )
        for key, times in case["tau90_brackets_s"].items():
            saved_t = result["step_budget"]["tau90_s"][tau_key][key]
            require(saved_t[0] <= times[0] < times[1] <= saved_t[1], f"result.json bracket {saved_t} vs {times}")
            close(times[0], saved_t[0], 1e-4)
            close(times[1], saved_t[1], 1e-4)
        print(
            "  90% brackets (s)",
            {key: [round(x, 5) for x in ts] for key, ts in case["tau90_brackets_s"].items()},
        )
        n_m, n_c, n_d = case["grid"]
        faces = case["cell_faces_um"]
        require(len(faces) == n_m + n_c + n_d + 1, "cell count")
        dx = [b - a for a, b in zip(faces, faces[1:])]
        for direction in ("up", "down"):
            for profile in case[direction + "_profiles"]:
                r = point(case[direction], profile["t_s"])
                for key, widths in (("s_CL", dx[n_m : n_m + n_c]), ("s_DM", dx[n_m + n_c :])):
                    close(r[key], sum(v * w for v, w in zip(profile[key], widths)) / sum(widths))
                close(r["lam_min"], min(profile["lambda_M"]))
    for key, row in (
        ("original_initialized_start", raw),
        ("held_0.01_to_200", point(d["held_step"]["up"], 0.001)),
    ):
        for kw, f in {
            "drag": "EOD_an",
            "R5_AEM_and_CL": "R5",
            "buffer_R1_R2": "R12",
            "charge_transfer": "CT",
            "net_reactions": "reaction",
            "anode_in": "F_an",
            "channel_out": "F_CH",
            "MEA_storage_rate": "rate_MEA",
        }.items():
            close(result["step_budget"][key][kw], row[f], 0.002)


def check_state(r, current_mA):
    require(all(isfinite(x) for x in r.values()), "finite data required")
    close(r[AN], r["F_w_an_diff_mmol"] + r["F_w_an_eod_mmol"])
    close(r["net_mmol"], r[AN] - r[CH])
    total_current = 10.0 * current_mA + r["i_err_A_m2"]
    close(r["stoich_w_mmol"], (1.0 - 0.5 * r["FE_CO"]) * total_current * 1.0e3 / F)
    require(r["stoich_w_mmol"] > 0, "nonpositive stoichiometric water demand")
    close(r[NET], r["net_mmol"] / r["stoich_w_mmol"])
    close(r["MEA_rate_mmol"], r["net_mmol"] - r["consumption_from_reactions_mmol"])


def check_sweep(result):
    v = load("validation_steady")
    require("ion_mode_comparison_1000mA" not in v, "old ion table")
    for data in v.values():
        if isinstance(data, dict) and "rows" in data:
            require(all(row["i_mA_cm2"] <= 600 for row in data["rows"]), "unrefined endpoint")
            require("1000" not in data["profiles"], "unrefined profile")
            for r in data["rows"]:
                if not r.get("ok"):
                    continue
                diff = r[AN] - r["F_w_CH_tot_mmol"]
                close(r[NET], diff / r["stoich_w_mmol"])
                close(r["MEA_rate_mmol"], diff + r["src_B_w_mmol"] + r["src_CT_w_mmol"])
    old = {r["i_mA_cm2"]: r for r in v["hydrated_50um"]["rows"] if r["ok"]}
    summary = result["steady_comparison"]["original_300s_sweep"]
    for i in (50, 100, 130):
        close(old[i][AN], summary[f"F_an_at_{i}"], 0.001)
    close(old[130]["F_w_CH_tot_mmol"], summary["F_CH_at_130"], 0.001)
    close(old[130][NET], summary["net_over_stoich_at_130"], 0.0001)
    require(old[50][AN] < 0 < old[100][AN] and abs(old[130][NET]) < 0.001, "old sign checks")
    print("Original F_an at 50, 100, 130", *[round(old[i][AN], 6) for i in [50, 100, 130]])
    print(
        "At 130: F_CH, Net/St, storage",
        old[130]["F_w_CH_tot_mmol"],
        old[130][NET],
        old[130]["MEA_rate_mmol"],
    )
    s = load("crossing_check")
    max_delta = {AN: 0.0, CH: 0.0}
    max_storage = 0.0
    for run in s["runs"]:
        require([x["i_mA_cm2"] for x in run["holds"]] == s["sequence"], "hold order")
        for x in run["holds"]:
            for r in x["at"].values():
                check_state(r, x["i_mA_cm2"])
            a, b = x["at"]["1200s"], x["at"]["2400s"]
            for field in max_delta:
                max_delta[field] = max(max_delta[field], abs(b[field] - a[field]))
            max_storage = max(max_storage, abs(b["MEA_rate_mmol"]))
        r = {x["i_mA_cm2"]: x["at"]["2400s"] for x in run["holds"]}
        require(r[50][AN] < 0 < r[60][AN], "anode flux bracket")
        require(r[120][NET] < 0 < r[130][NET], "net consumption bracket")
        print(
            run["grid"],
            *[
                f"{x:+.7f}"
                for x in [
                    r[50][AN],
                    r[60][AN],
                    r[100][AN],
                    r[130][AN],
                    r[130][CH],
                    r[120][NET],
                    r[130][NET],
                ]
            ],
        )
    print("Max 1200 to 2400 s changes", max_delta, "max final storage", max_storage)
    require(max_storage < 1.0e-4 and max(max_delta.values()) < 0.001, "settling check")


def high_metrics(data):
    rows = data["rows"]
    require(data["i_mA_cm2"] == 1000, "high current")
    require(
        [sum(x["grid"]) for x in rows] == [38, 54, 72, 100, 200, 400, 800, 1600],
        "high-current mesh sequence",
    )
    require(
        all(all(2 * x == y for x, y in zip(a["grid"], b["grid"])) for a, b in zip(rows[3:], rows[4:])),
        "joint mesh doubling",
    )
    extra = data["alternate_grading"]
    require(extra["grid"] == rows[-1]["grid"] and extra["stretch"] != data["stretch"], "grading check")
    for row in rows + [extra]:
        for r in row["at"].values():
            check_state(r, data["i_mA_cm2"])
    last = [x["at"]["600s"] for x in rows[-3:] + [extra]]
    prev, end, alt = last[1:]
    for r in last:
        require(r["min_c_ion_mol_m3"] > 0 and r["min_gas_mol_m3"] > 0, "negative concentration")
        require(0 <= r["min_s"] <= r["max_s"] <= 1, "saturation bounds")
        require(abs(r["i_err_A_m2"]) < 1.0e-4, "charge balance at 1000")
        require(r[AN] * end[AN] > 0 and r[NET] * end[NET] > 0, "unsettled signs")
    drift = [
        max(abs(x["at"]["600s"][k] - x["at"]["300s"][k]) for x in rows[-2:] + [extra])
        for k in [AN, CH, NET]
    ]
    rate = max(abs(x["MEA_rate_mmol"]) for x in last[1:])
    return {
        "end": end,
        "alt": alt,
        "last_fa": [x[AN] for x in last],
        "last_net": [x[NET] for x in last],
        "delta": {k: abs(end[k] - prev[k]) for k in (AN, CH, "net_mmol", NET)},
        "alternate_delta": {k: abs(end[k] - alt[k]) for k in (AN, CH, "net_mmol", NET)},
        "drift": drift,
        "rate": rate,
    }


def check_high(result):
    print("1000 mA cm^-2  F_an and Net/St on 400, 800, 1600 cells and alternate 1600 cells")
    metrics = {}
    for case in CASES:
        d = load("high_current_" + case)
        m = metrics[case] = high_metrics(d)
        print(
            f"{case:12}",
            *(f"{v:+.6f}" for v in m["last_fa"]),
            "|",
            *(f"{v:+.7f}" for v in m["last_net"]),
        )
        e = m["end"]
        print(
            "  channel, net, demand, Kmax, ion max, channel film rate",
            *(
                f"{e[k]:.7g}"
                for k in (CH, "net_mmol", "stoich_w_mmol", "K_max_M", "ions_max_M", "CH_film_rate_mmol")
            ),
        )
        print("  peak |ds/dt|", e["max_abs_dsdt"], "current residual", e["i_err_A_m2"])
        print("  max storage %.2e, max drift %.2e" % (m["rate"], max(m["drift"])))
        # Regression checks for this data set, not a bound on the continuum solution.
        require(
            m["rate"] < 0.0001
            and m["drift"][0] < 0.0001
            and m["drift"][1] < 0.002
            and m["drift"][2] < 0.0001,
            "residual storage or drift",
        )
        h = result["high_current"]
        require(d["rows"][-1]["grid"] == h["primary_mesh"], "reported grid")
        require(d["relaxation_per_grid_s"] == h["relaxation_per_mesh_s"], "hold length")
        require(d["stretch"] == h["stretch"] and d["i_mA_cm2"] == h["current_mA_cm2"], "settings")
        scale = f"{d['c_max_M']}M" if d["ion_mode"] == "steric" else "ideal"
        require(case == f"{d['L_M_um']}um_{scale}", "case label")
        for key in (AN, CH, "net_mmol", "stoich_w_mmol", NET):
            close(e[key], h["cases"][case][key], 1.0e-5 if key == NET else 0.0005)
        for comp in ("delta", "alternate_delta"):
            require(
                max(m[comp][k] for k in (AN, CH, "net_mmol")) < 0.02 and m[comp][NET] < 0.0003,
                "refinement sensitivity",
            )
    for comparison in ("delta", "alternate_delta"):
        maxima = {
            key: max(m[comparison][key] for m in metrics.values()) for key in (AN, CH, "net_mmol", NET)
        }
        print("Largest absolute differences", comparison, maxima)
        record = (
            "max_change_last_doubling"
            if comparison == "delta"
            else "max_change_alternate_mesh_and_tolerance"
        )
        for key, value in maxima.items():
            close(value, result["high_current"][record][key], 1.0e-5 if key == NET else 0.0005)
    print(
        "Max 300 to 600 s change in F_an, F_CH, Net/St",
        [max(m["drift"][j] for m in metrics.values()) for j in range(3)],
    )
    print("Largest absolute MEA rate at 600 s", max(m["rate"] for m in metrics.values()))
    return metrics


def check_history(result):
    suite = load("history_check")
    high = result["high_current"]
    require(set(suite) == set(high["initialization_checks"]) == set(CASES), "set of fresh starts")
    differences = []
    for case, test in suite.items():
        baseline = load("high_current_" + case)
        require(
            test["i_mA_cm2"] == baseline["i_mA_cm2"] and test["stretch"] == baseline["stretch"],
            "start check",
        )
        require(len(test["runs"]) == 2, "both initialization tests required")
        for run, idx, rtol in zip(test["runs"], (4, -1), (1.0e-5, 1.0e-6)):
            ref = baseline["rows"][idx]
            require(run["grid"] == ref["grid"] and run["rtol"] == rtol, "matching grid and tolerance")
            for r in run["at"].values():
                check_state(r, test["i_mA_cm2"])
            e = run["at"]["600s"]
            diff = {k: abs(e[k] - ref["at"]["600s"][k]) for k in (AN, CH, "net_mmol", NET)}
            print(case, "alternate start", run["grid"], "absolute changes", diff)
            if idx == -1:
                differences.append(diff)
                require(
                    diff[AN] < 0.01 and diff[CH] < 0.01 and diff[NET] < 0.0005,
                    "initialization sensitivity",
                )
                require(abs(e["MEA_rate_mmol"]) < 0.001, "initialization check storage")
                for key in (AN, CH, NET):
                    require(e[key] * ref["at"]["600s"][key] > 0, "alternate initialization sign")
                    if case == "50um_8M":
                        close(
                            e[key],
                            high["independent_start_50um_8M"][key],
                            1.0e-5 if key == NET else 0.0005,
                        )
    maxima = {key: max(x[key] for x in differences) for key in differences[0]}
    for key, value in maxima.items():
        close(value, high["max_change_fresh_start_and_tolerance"][key], 1.0e-5 if key == NET else 0.0005)
    print("Largest start and tolerance differences on 1600 cells", maxima)


def check_protocols(d, result):
    """Rebuild the reported relative audit from the raw trajectories once each."""
    values = []

    def inspect(items):
        for case in items.values():
            if not isinstance(case, dict):
                continue
            if "trajectory" not in case:
                inspect(case)
                continue
            z = case["trajectory"]
            t = z["t_s"]
            require(all(b > a for a, b in zip(t, t[1:])), "sample order")
            series = zip(*(z[k] for k in (AN, "F_w_CH_tot_mmol", "src_CT_w_mmol", "src_B_w_mmol")))
            terms = [
                (an - ch + ct + buf, abs(an) + abs(ch) + abs(ct) + abs(buf))
                for an, ch, ct, buf in series
            ]
            amount = sum(
                z[k][-1] - z[k][0]
                for k in (
                    "inv_I_M_uL_cm2",
                    "inv_I_CL_uL_cm2",
                    "inv_L_CL_uL_cm2",
                    "inv_L_DM_uL_cm2",
                    "inv_V_CL_DM_uL_cm2",
                )
            )
            change = amount / (1.0e5 * M_H2O / RHO_W)
            residual = change - 1.0e-3 * trap(t, [x[0] for x in terms])
            norm = max(1.0e-9, 1.0e-3 * trap(t, [x[1] for x in terms]))
            close(residual, z["res_MEA_mol_m2"])
            close(abs(residual) / norm, z["rel_res_MEA"])
            values.append(abs(residual) / norm)

    inspect(d)
    require(len(values) >= 26, "missing protocol trajectories")
    print(
        f"{len(values)} distinct protocol audits, relative residuals {min(values):.4g} to {max(values):.4g}"
    )
    r = d["P2_bohn2025"]["bohn2025_piperion_40um_KHCO3"]
    z = r["trajectory"]

    def refill(key):
        return z[key][z["t_s"].index(660.0)] - z[key][z["t_s"].index(600.0)]

    dm = refill("inv_L_DM_uL_cm2")
    cl = refill("inv_L_CL_uL_cm2") + refill("inv_I_CL_uL_cm2")
    tot = dm + cl
    close(tot, r["dV_cath_CL_DM_1min_uL_cm2"])
    bohn = result["bohn_proxy_rest"]
    close(dm, bohn["DM_liquid_1min"], 1e-5)
    close(cl, bohn["CL_liquid_and_ionomer_1min"], 1e-5)
    close(tot, bohn["total_CL_DM_1min"], 1e-5)
    close(
        d["P2_bohn2025"]["bohn2025_piperion_40um_xi4"]["dV_cath_CL_DM_1min_uL_cm2"],
        bohn["doubled_drag_total_1min"],
        1e-5,
    )
    close(
        d["P2_bohn2025"]["bohn2025_piperion_40um_0.1MKOH"]["dV_cath_CL_DM_1min_uL_cm2"],
        bohn["KOH_0.1M_total_1min"],
        1e-5,
    )
    print(f"P2 rest (23 C, 100% RH, 0.5 M KHCO3 proxy): DM {dm:.6g}, CL {cl:.6g}, total {tot:.6g} µL cm^-2")
    onset = [x for x in load("onset_and_sensitivity")["onset_map"] if x["ok"]]
    print(
        "Onset trajectories, minimum λ and activity",
        len(onset),
        min(r["lam_min_transient"] for r in onset),
        min(r["aw_min_transient"] for r in onset),
    )


def check_other_tables(d, result):
    """Independently select time windows, initial conditions and grid endpoints."""
    z = d["P1_current_steps"]["sharp_steps_0_200_0"]["hydrated_50um"]
    tr = z["trajectory"]
    stop = tr["t_s"].index(300.0)
    tau = []
    tau_old = result["step_budget"]["tau90_s"]["original_initialized_startup_first_crossings"]
    for field, summary in (
        ("cHCO3_CL_M", "tau90_ion_HCO3_s"),
        ("T_CL_max_C", "tau90_T_s"),
        ("lam_min", "tau90_lam_s"),
        ("s_CL_avg", "tau90_cap_sCL_s"),
    ):
        x = tr[field]
        t = next(t for t, y in zip(tr["t_s"], x) if (y - x[0]) / (x[stop] - x[0]) >= 0.9)
        close(t, z[summary])
        close(t, tau_old[field], 1e-4)
        tau.append(t)
    print("P1b startup first sampled 90% times", tau)
    z = d["P1_current_steps"]["disch2022_sustainion_74um"]
    tr = z["trajectory"]

    def cathode(t):
        j = tr["t_s"].index(t)
        return sum(tr[key][j] for key in ("inv_I_CL_uL_cm2", "inv_L_CL_uL_cm2", "inv_L_DM_uL_cm2"))

    for k, row in enumerate(z["step_summary"], 1):
        close(cathode(k * 900) - cathode(900), row["dV_cath_uL_cm2"])
    print("P1a cathode changes", [round(cathode(k * 900) - cathode(900), 5) for k in range(1, 7)])

    for name, r in d["P3_marufu2026"].items():
        tr = r["trajectory"]
        # Each interval (3600j,3600j+900] is the final 15 min of a cycle.
        peaks = [
            max(y for t, y in zip(tr["t_s"], tr["s_CL_avg"]) if 3600 * j < t <= 3600 * j + 900)
            for j in range(1, 5)
        ]
        peak_flow = max(tr["F_w_CH_liq_mmol"])
        peak_channel = max(tr["M_L_CH_uL_cm2"])
        close(peak_flow, r["peak_Fw_CH_liq_mmol"])
        close(peak_channel, r["max_M_L_CH_uL_cm2"])
        print(
            "P3",
            name,
            "maximum CL cell mean in final quarter, peak liquid flux, peak channel",
            *(f"{x:.6g}" for x in (max(peaks), peak_flow, peak_channel)),
        )
    tr = d["P4_RH_steps"]["balanced_200mA"]["trajectory"]
    cycle = [tr["lam_min"][tr["t_s"].index(j * 600)] for j in range(1, 6)]
    print("P4 reduced transport, λ minima", *[round(v, 5) for v in cycle])
    for key in ("hydrated_peak600_intrinsic", "hydrated_peak600_TiMass"):
        tr = d["P5_diurnal_solar"][key]["trajectory"]
        am = tr["t_s"].index(9 * 3600)
        pm = tr["t_s"].index(15 * 3600)
        close(tr["i_mA_cm2"][am], tr["i_mA_cm2"][pm])
        print("P5", key, "F_an afternoon minus morning", tr[AN][pm] - tr[AN][am])
    c = load("convergence")
    ref = c["spatial"][-1]["at"]["300s"]
    for row in c["spatial"][:-1]:
        x = row["at"]["300s"]
        for key in ("V_cell", AN, CH, "s_CL_avg"):
            close(abs(x[key] / ref[key] - 1), row["rel_err_vs_finest_300s"][key])
        print("200 mA/cm²", row["grid"], "relative F_an difference", abs(x[AN] / ref[AN] - 1))
    time = c["temporal_radau_crosscheck"]
    runs = [r for r in time["radau_runs"] if r["ok"] and r["rtol"] == 1.0e-7]
    require(len(runs) == 1, "missing Radau reference")
    diff = abs(runs[0]["FwAn_300s_mmol"] - time["bdf_ref_300s"]["FwAn_300s_mmol"])
    close(diff, runs[0]["err_FwAn_300s_mmol"])
    print("200 mA/cm² Radau/BDF difference at rtol=1e-7", diff)


def check_controls():
    """Reconstruct the ratios and end-point sensitivities in section 4."""
    d = load("validation_steady")["analytical_limits"]
    no_buf = d["zero_buffer_isothermal_200mA"]
    close(no_buf["beta_stoich"], 1 - no_buf["FE_CO"] / 2)
    close(no_buf["src_B_w"], 0)
    print("Buffers off, beta and stoichiometric reference", no_buf["beta_num"], no_buf["beta_stoich"])
    tests = d["isothermal_vs_nonisothermal_600mA"]
    vapor = [tests[name]["F_w_CH_vap_mmol"] for name in ["isothermal", "non_isothermal"]]
    require(vapor[0] < 0 < vapor[1], "thermal sensitivity")
    print("600 mA/cm² vapor flux, fixed and varying temperature", vapor)
    diffusion = d["linear_diffusion_fourier_benchmark"]
    close(max(diffusion["linf_err"]), diffusion["max_linf_err"])
    print("Fourier test, maximum error", diffusion["max_linf_err"])
    baseline, *rows = d["regularization_sensitivity_200mA"]
    print(
        "Regularization, changes in mV",
        {r["label"]: 1e3 * (r["V_cell"] - baseline["V_cell"]) for r in rows},
    )
    s = load("onset_and_sensitivity")
    cases = [r for r in s["onset_map"] if r["ok"]]
    require(len(s["onset_map"]) == 20, "scan size")
    print(
        "Lowest hydration case",
        min((r["lam_min_transient"], r["i_target_mA_cm2"], r["alpha_scale"]) for r in cases),
    )
    print(
        "Indicators crossed",
        [
            (r["alpha_scale"], r["i_target_mA_cm2"])
            for r in cases
            if r["lam_min_transient"] < 10 or r["aw_min_transient"] < 0.85
        ],
    )
    print("Uniform sensitivity grid, baseline anode flux", s["sensitivity"][0]["F_w_an_ss_mmol"])


def main():
    summary = json.loads((ROOT / "result.json").read_text())
    require(summary["problem_id"] == "PC-012746" and summary["verdict"] == "partial", "claim")
    protocols = load("transients_protocols")
    check_step(protocols, summary)
    check_sweep(summary)
    check_high(summary)
    check_history(summary)
    check_protocols(protocols, summary)
    check_other_tables(protocols, summary)
    check_controls()
    print("Saved numerical checks passed.")


if __name__ == "__main__":
    main()
