"""Independent tabulation from the saved data. No numerical packages needed.

Use --maps-only to check the original experiments before running the
focused numerical checks. Without it, also check the new data files.
"""
from __future__ import annotations

import argparse
import json
import math
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parent
CHANNELS = (0, 1, -1)
LAYERS = (4, 5, 6, 7, 8, 9, 10, 11, 12, 16, 20)


def require(test, message):
    if not test:
        raise ValueError(message)


def bad_constant(token):
    raise ValueError(f"Non-standard JSON number {token}")


def read(name):
    return json.loads((BASE / name).read_text(encoding="utf-8"), parse_constant=bad_constant)


def coord(row):
    return row["n"], row["D_ext"], row["ne_1e12"]


def values(block, field=None):
    return tuple(block[f"m{m}"][field] if field else block[f"m{m}"] for m in CHANNELS)


def winner(triple):
    require(all(math.isfinite(x) for x in triple), f"Nonfinite eigenvalue {triple}")
    return CHANNELS[triple.index(max(triple))]


def eligible(rows):
    return [r for r in rows if r["status"] == "ok" and not r["semimetal"]
            and r["h_conv"] and r["h_err"] < 2e-6]


def static_max(r):
    return max(values(r["pb_50mK"]))


def maxima(rows):
    good = eligible(rows)
    return [max((r for r in good if r["n"] == n), key=static_max) for n in LAYERS]


def top_five(rows):
    pool = [r for r in eligible(rows) if r["n"] > 6 and winner(values(r["pb_50mK"])) == 0]
    return sorted(pool, key=static_max, reverse=True)[:5]


def static_summary(rows):
    """Count leaders by recomputing all three-way comparisons."""
    f = [r for r in rows if winner(values(r["pb_50mK"])) == 0]
    cuts = []
    for t in (0.5, 1.0):
        selected = [r for r in rows if static_max(r) >= t]
        require(all(winner(values(r["pb_50mK"])) == 1 for r in selected),
                f"Unexpected channel at cutoff {t}")
        cuts.append(len(selected))
    return len(rows), len(f), max(map(static_max, f), default=0.0), *cuts


def check_static(rows):
    good = eligible(rows)
    thick = [r for r in good if r["n"] > 6]
    require(len(rows) == len({coord(r) for r in rows}) == 847, "Hartree scan size")
    require(all(not r["c2_occupied"] for r in good), "second conduction band")
    require(all(winner(values(r["pb_50mK"])) == r["pb_50mK"]["winner_m"] for r in good),
            "static winner label")
    print("Table 3.1: n accepted m0-leads max-winning-m0 m+1>=0.5 m+1>=1")
    for n in LAYERS:
        size, f, peak, half, unit = static_summary([r for r in good if r["n"] == n])
        print(f"{n:2} {size:4} {f:4} {peak:12.6f} {half:4} {unit:4}")
    print("Exclusions:", Counter((r["status"], r["h_conv"]) for r in rows if r["n"] > 6))
    size, f, peak, half, unit = static_summary(thick)
    require((size, f, round(peak, 4), half, unit) == (401, 69, 0.2258, 117, 65),
            "thick-stack counts")
    require(all(r["gauge_mode"] == "sublattice_0" for r in thick if static_max(r) >= 0.5),
            "gauge of large eigenvalues")
    print("n>6:", static_summary(thick))
    print("Gauge modes:", Counter(r["gauge_mode"] for r in thick))
    alternate = [r for r in thick if r["gauge_mode"] != "sublattice_0"]
    print("Other gauge: count and largest eigenvalue", len(alternate), max(map(static_max, alternate)))
    print("Largest m=0 win:", coord(top_five(rows)[0]), peak)
    ratio = lambda r: r["pb_50mK"]["m0"] / max(values(r["pb_50mK"])[1:])
    closest = max((r for r in thick if r["pb_50mK"]["m0"] >= 0.5), key=ratio)
    print("Largest m=0/p with m=0 >=0.5:", coord(closest), ratio(closest))
    for label, subset in (("all", thick), ("one pair contour", [r for r in thick if r["topo"] == "single"])):
        high = [r for r in subset if r["bk2_dos"] >= 2.5]
        print(label, "summary", static_summary(subset), "high-curvature points", len(high))
        for kernel in ("ideal_lll_bare", "bare", "pb_50mK"):
            counts = Counter(winner(values(r[kernel])) for r in high)
            print(" ", kernel, "counts (+1,0,-1)", tuple(counts[m] for m in (1, 0, -1)))
    linear = [r for r in read("exp1_linear_map.json") if r["status"] == "ok" and r["n"] > 6]
    print("Linear:", static_summary(linear))
    clean = read("exp2_inf_clean.json")
    require(all(r["err"] < 2e-6 and not r["semi"] for r in clean), "damped Hartree cuts")
    print("Damped Hartree:", Counter(winner(values(r)) for r in clean))


def tc_status(tc):
    """Decode the m=+1 result of solve_dynamic_c3_Tc."""
    if tc is None:
        return "skipped"
    x = tc["Tc_m1_over_O0"]
    require(math.isclose(tc["Tc_m1_k"], x * tc["omega0_k"]), "Tc unit conversion")
    if x == 0:
        return f"none to {tc['T_lo_k']*1000:.2f} mK"
    if x == 0.25:
        return "upper limit"
    require(5e-4 < x < 0.25, "outside search interval")
    return f"{tc['Tc_m1_k']:.4f} K"


def check_dynamic(rows):
    all_dynamic = read("exp2_dynamic_results.json")
    dyn = {coord(d): d for d in all_dynamic}
    require(len(dyn) == len(all_dynamic), "duplicate dynamic record")
    peaks = maxima(rows)
    z_other = []
    floors, capped, over, no_z_over = [], [], [], []
    print("Table 3.2: (n,D,ne) static max | no Z (0,+1,-1) | with Z (0,+1,-1) | m=+1 searches")
    for s in peaks + top_five(rows):
        d = dyn[coord(s)]
        n = d["n"]
        triples = []
        for name in ("dyn_noZ", "dyn_Z"):
            b = d[name]
            require(b["temp_over_O0"] == 5e-3 and b["include_Z"] == (name == "dyn_Z")
                    and b["use_pair_breaking"] and b["mode"] == "bloch", f"{name} parameters")
            t = values(b, "mu")
            require(winner(t) == b["winner_m"], f"{name} winner")
            triples.append(t)
        no_z, with_z = triples
        tc = d["tc_g0_noZ"]
        print(coord(s), f"{static_max(s):.6f}",
              *[tuple(round(x, 5) for x in t) for t in triples],
              "|", tc_status(tc), "|", tc_status(d["tc_g0_Z"]))
        if s not in peaks:
            require(tc is None and d["tc_g0_Z"] is None, "unexpected search for m=0 sample")
            continue
        require(d["label"] == f"static_max_n{n}", "point-selection label")
        require(winner(no_z) == winner(with_z) == 1, f"dynamic ranking at n={n}")
        require(all(d[k]["m1"]["dominant_L"] == d[k]["m1"]["winding"] == 1
                    for k in ("dyn_noZ", "dyn_Z")), f"harmonics at n={n}")
        if max(no_z) > 1.0:
            no_z_over.append(n)
        require((d["tc_g0_Z"] is not None) == (max(with_z) >= 0.5), "Z search selection")
        require(tc is not None and math.isclose(tc["T_lo_k"], 5e-4 * tc["omega0_k"])
                and math.isclose(d["dyn_noZ"]["temp_k"], 10 * tc["T_lo_k"]), "temperature scale")
        if all(tc[f"Tc_m{m}_over_O0"] == 0 for m in CHANNELS):
            floors.append((n, round(1000 * tc["T_lo_k"], 2)))
        if tc["Tc_m1_over_O0"] == 0.25:
            capped.append(n)
        if max(with_z) > 1.0:
            over.append((n, round(max(with_z), 2)))
        else:
            z_other.append(max(with_z))
    require(floors == [(11, 47.49), (20, 49.75)], f"no-Z floors {floors}")
    require(no_z_over == [n for n in LAYERS if n not in (11, 20)], "no-Z threshold")
    require(capped == [5, 8, 12, 16], f"upper limit {capped}")
    require(over == [(12, 1.15)] and len(z_other) == 10 and
            (round(min(z_other), 2), round(max(z_other), 2)) == (0.41, 0.83), "Z thresholds")
    print("No-Z lower endpoints (n,mK)", floors, "upper limits", capped)
    print("With Z above one", over, "other ten", min(z_other), max(z_other))
    return dyn


def check_rpa():
    grid = read("coulomb_grid.json")
    scan = grid["contour_scan"]
    require([r["n_wedge"] for r in scan] == [16, 24, 32, 48, 80], "contour settings")
    require(all((r["cutoff_meV"], r["gate_nm"], r["hartree"]) == (25, 30, "damped")
                and r["N_k"] == 3 * r["n_wedge"] for r in scan), "scan controls")
    other = grid["other_cutoffs_or_gate"]
    require(all(r["n_wedge"] == 24 and r["hartree"] == "damped" for r in other),
            "fixed-grid controls")
    print("Tables 3.5 and 4: Hartree nw cutoff gate (0,+1,-1) ratio L0 winding")
    for r in scan + other + [grid["exp3_check"]]:
        triple = values(r, "lambda")
        ratio = triple[0] / max(triple[1:])
        require(winner(triple) == r["winner_m"] == 0, "RPA channel")
        require(math.isclose(ratio, r["ratio_m0_over_p"]), "RPA ratio")
        print(r["hartree"], r["n_wedge"], r["cutoff_meV"], r["gate_nm"],
              tuple(round(x, 6) for x in triple), f"{ratio:.5f}",
              r["m0"]["dominant_L"], r["m0"]["winding"])
    require([round(r["m0"]["lambda"], 2) for r in scan] == [0.71, 0.84, 0.96, 1.05, 1.17],
            "RPA contour series")
    require(all(r["m0"]["dominant_L"] == r["m0"]["winding"] == 3 and
                r["m0"]["lambda"] > r["m-1"]["lambda"] > r["m1"]["lambda"]
                for r in scan), "RPA ordering and harmonics")
    fixed = {(r["cutoff_meV"], r["gate_nm"]): round(r["m0"]["lambda"], 3)
             for r in scan + other if r["n_wedge"] == 24}
    require(fixed == {(15, 30): 0.503, (25, 30): 0.840, (35, 30): 1.114, (25, 15): 0.720},
            f"RPA cutoff/gate series {fixed}")
    exp3 = next(r for r in read("exp3_checks.json")["rpa_coulomb"] if r["n"] == 12)
    for x, y in zip(values(exp3["dynamical"]), values(grid["exp3_check"], "lambda")):
        require(abs(x - y) < 1e-5, "experiment 3 comparison")


def check_phonons(rows, dyn):
    fresh = read("phonon_checks.json")["static_maxima"]
    require([coord(r) for r in fresh] == [coord(s) for s in maxima(rows)], "selected points")
    errors = []
    sampled = []
    print("Fresh phonon checks, static on dynamic grids (0,+1,-1):")
    for r, original in zip(fresh, maxima(rows)):
        s = dyn[coord(r)]
        require(math.isclose(r["selection_lambda"], static_max(original)), "static maximum")
        require(r["gauge_mode"] == "sublattice_0" and r["topo"] == s["topo"],
                "dynamic gauge or topology")
        require(r["hartree_residual_eV"] < 1e-6 and r["N_k"] == 3 * s["M_sec"], "phonon mesh")
        print(r["n"], tuple(round(x, 6) for x in values(r["static_on_dynamic_grid"])))
        for name in ("dyn_noZ", "dyn_Z"):
            new, old = r[name], s[name]
            require(new["grid"] == old["grid_kind"] and new["temp_over_O0"] == old["temp_over_O0"]
                    and new["include_Z"] == old["include_Z"], "fixed-temperature settings")
            require(winner(values(new)) == old["winner_m"], "rerun winner")
            errors.extend(abs(x-y) for x, y in zip(values(new), values(old, "mu")))
        if "noZ_search_samples" in r:
            series = r["noZ_search_samples"]
            sampled.append(r["n"])
            require(len(series) == 18 and series[0]["temp_over_O0"] == 5e-4
                    and series[-1]["temp_over_O0"] == 0.25 and all(not b["include_Z"] for b in series),
                    "no-Z temperature grid")
            require(math.isclose(series[0]["temp_K"], s["tc_g0_noZ"]["T_lo_k"]), "no-Z lower endpoint")
            require(all(a["temp_over_O0"] < b["temp_over_O0"] for a,b in zip(series, series[1:])),
                    "distinct increasing sample temperatures")
            require(all(winner(values(b)) == b["winner_m"] for b in series), "sampled winners")
            peak = max(max(values(b)) for b in series)
            print("  no Z: floor (mK), eigenvalue at floor, sampled maximum:",
                  1000 * series[0]["temp_K"], max(values(series[0])), peak)
            require(peak < 1, "threshold exceeded in independent no-Z samples")
    require(sampled == [11, 20], "supplementary samples")
    print("Largest fixed-temperature difference in", len(errors), "eigenvalues:", max(errors))
    require(len(errors) == 66 and max(errors) < 1e-7, "fixed-temperature phonon mismatch")


def check_control():
    grid = read("coulomb_grid.json")
    control = read("screening_control.json")
    require((control["n"], control["temp_K"], control["gate_nm"], control["cutoff_meV"],
             control["eps_r"]) == (12, 0.10, 30, 25, 5), "screening parameters")
    ref = next(r for r in grid["contour_scan"] if r["n_wedge"] == 80)
    k = ref["k_max_on_contour_nm_inv"]
    require(math.isclose(control["q_max_nm_inv"], 2.04 * k + 1e-4) and
            math.isclose(control["k_max_pol_nm_inv"], max(0.68, k + 0.15)),
            "locked polarization ranges")
    setting = lambda r: (r["n_wedge"], r["n_omega"], r["nk_pol"], r["nq_r"])
    data = {setting(r): r for r in control["results"]}
    settings = [(20, 41, 18), (28, 41, 18), (20, 61, 18), (20, 41, 35)]
    expected = {(n, *s) for s in settings for n in (24, 80)}
    expected.update({(n, *settings[0]) for n in (160, 320)})
    require(set(data) == expected and len(data) == len(control["results"]), "control cases")
    err = max(abs(x-y) for x,y in zip(values(data[(80, *settings[0])]), values(ref, "lambda")))
    require(err < 1e-7 and math.isclose(err, control["max_dense_difference_nwedge80"],
                                      abs_tol=1e-12), "dense vs reduced solver")
    residual = max(r["max_residual"] for r in data.values())
    require(residual < 1e-8, "eigenpair residual")
    print("Fixed screening, n_wedge n_omega nk_pol nq_r (0,+1,-1)")
    for key, r in data.items():
        require(winner(values(r)) == 0 and r["m-1"] > r["m1"], "control ordering")
        print(*key, tuple(round(x, 6) for x in values(r)))
    print("Dense comparison / largest residual:", err, residual)


def check_pockets():
    data = read("pocket_check.json")
    require((data["n"], data["D_V_nm"], data["tau"], data["kmax_nm_inv"]) ==
            (12, 0.8, -1, 0.72), "pocket parameters")
    hartree = read("coulomb_grid.json")["hartree"]
    require([c["setup"] for c in data["cases"]] == ["phonon", "damped", "exp3"],
            "pocket cases")
    for case in data["cases"]:
        name = case["setup"]
        if name in hartree:
            for key in ("u_eV", "mu_eV"):
                require(case[key] == hartree[name][key], "Hartree background for contour count")
        require(case["ne_1e12_cm2"] == (1.3 if name == "phonon" else 1.7), "density")
        require([r["nk"] for r in case["grids"]] == [161, 321], "pocket grids")
        for r in case["grids"]:
            for k in ("normal", "pair"):
                demand = 7 if (name, k) == ("phonon", "pair") else 1
                require(r[k]["min_edge_eV"] > 0 and r[k]["loops"] == len(r[k]["vertices"]) == demand,
                        "level set check")
            print("Loops", name, r["nk"], r["normal"]["loops"], r["pair"]["loops"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--maps-only", action="store_true")
    args = parser.parse_args()
    rows = read("exp1_hartree_map.json")
    check_static(rows)
    dyn = check_dynamic(rows)
    if not args.maps_only:
        check_rpa()
        check_control()
        check_pockets()
        check_phonons(rows, dyn)
    print("All requested numerical checks passed.")


if __name__ == "__main__":
    main()
