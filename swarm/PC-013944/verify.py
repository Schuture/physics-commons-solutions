#!/usr/bin/env python3
"""Offline numerical record audit, Python standard library only.

Checks saved inputs, selection rules, cutoffs, sector rankings, unit brackets,
coarse-grid coverage, density endpoints and compatibility tables. This does
not solve the physics model. For a fresh eigenvalue comparison use
test_reduction.py --live, or rerun the producers listed in solution.md.
"""
import argparse
import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent
UNITS = (1 / 11.60451812) * 1.e-3


def require(condition, msg):
    if not condition:
        raise ValueError(msg)


def bad_constant(name):
    raise ValueError(f"Non-finite JSON number {name}")


def read(name):
    return json.loads((ROOT / name).read_text(), parse_constant=bad_constant)


def close(x, y, tol=1.e-8):
    require(math.isfinite(x) and math.isfinite(y) and abs(x-y) <= tol,
            f"mismatch {x} vs {y}, absolute tolerance {tol}")


def key(r):
    return r["n"], r["D0"], r["ne"]


def selection():
    src = read("results_scan.json")
    sets = {}
    for n in src["ns"]:
        ckpt = read(f"checkpoints/n_{n}.json")
        sub = [r for r in src["rows"] if r["n"] == n]
        require(sub == ckpt["rows"] and ckpt["opt"] == src["per_n_opt"][str(n)],
                f"checkpoint inconsistent for n={n}")
        rows = {}
        if n == 20:
            for r in read("results_n20_surface_clean.json")["n20_clean_grid"]:
                if r["conv"] and min(r["gap_meV"], r["ef_vb_meV"]) > 2:
                    rows[key(r)] = (r["lam0_g0"], r["sp_topo"])
        else:
            for r in sub:
                if (r["hartree_conv"] and r["n_pts"] > 0 and
                        min(r["direct_gap_meV"], r["ef_minus_vb_meV"]) > 2):
                    coord = n, r["D0_V_nm"], r["ne_1e12"]
                    rows[coord] = (max(r["tier2_static"]["const_g0"]["lam0"].values()),
                                   r["sp_topo"])
        sets[n] = rows
    return sets


def check_field(r):
    h = r["hartree"]
    require(key(r) == key(h), f"field and row differ at {key(r)}")
    require(h["converged"] and h["residual_eV"] < h["tol_eV"], str(key(r)))
    require(len(h["u_eV"]) == r["n"], "wrong layer count")
    close(sum(h["u_eV"]), 0.)
    close(1000 * (h["u_eV"][0] - h["u_eV"][-1]), h["V_outer_meV"])
    require(min(h["gap_meV"], h["ef_vb_meV"]) > 2, "gap screen failed")
    require((r["n"] == 20) == (h["solver"] == "damped"), "wrong Hartree solver")


def check_value(p):
    energy = p["T_K"] * UNITS
    scale = p["O0_meV"] / 1000
    expected = max(20, math.ceil(scale * p["target"] / (2 * math.pi * energy)))
    if p["cap"] is not None:
        expected = min(p["cap"], expected)
    require(expected == p["Nh"], "frequency count")
    close((2 * expected - 1) * math.pi * energy / scale, p["Lambda_actual_over_O0"])
    require(math.isfinite(p["mu_Z"]) and 0 <= p.get("residual", 0.) < 1.e-6, "eigenvalue")


def check_crossing(values, result):
    pts = sorted((p["T_K"], p["mu_Z"]) for p in values)
    pairs = [(a, b) for a, b in zip(pts, pts[1:]) if a[1] >= 1 > b[1]]
    if not pairs:
        require(result is None, "unbracketed temperature")
        return
    (ta, x), (tb, y) = pairs[-1]
    for a, b in zip((ta, tb, x, y), ("lo_K", "hi_K", "mu_lo", "mu_hi")):
        close(a, result[b])
    # Linear in log(T) between the two evaluated points.
    log_t = ((1 - y)*math.log(ta) + (x - 1)*math.log(tb)) / (x - y)
    close(math.exp(log_t), result["log_interpolated_K"])


def review(sets):
    data = read("results_review.json")
    table = data["table"]
    require([r["n"] for r in table] == sorted(sets), "missing layer")
    for r in table:
        s = sets[r["n"]]
        require(key(r) == max(s, key=lambda coord: s[coord][0]), "wrong selection")
        close(r["selection_row"]["lam0"], s[key(r)][0])
        require(r["selection_row"]["sp_topo"] == s[key(r)][1], "selection topology")
    require([key(r) for r in data["density"]] == [(12, 1., 2.25), (16, 1., 2.6),
                                                 (20, 1., 2.75)], "density probes")
    require(key(data["audit"]) == (12, .8, 1.3), "control point")
    comparisons = 0
    for r in table + data["density"] + [data["audit"]]:
        check_field(r)
        close(r["lam0"], max(r["lam0_by_m"].values()))
        require(set(r["g0"]) == {"0", "1", "-1"}, "missing symmetry sector")
        for m, p in r["g0"].items():
            require(p["m"] == int(m) and p["cap"] == 180 and p["T_K"] == .1,
                    "wrong reference settings")
            close(p["g"], .474)
        require(max(r["g0"], key=lambda m: r["g0"][m]["mu_Z"]) == "1", "other sector leads")
        close(r["four_g0_over_n"]["g"], 4 * .474 / r["n"])
        values = [*r["g0"].values(), r["four_g0_over_n"]]
        if r["n"] == 20:
            values += [r["g0_cap220"], r["four_g0_over_n_cap220"]]
        temps = r["temperatures"] + r["extra_temperatures"]
        require([p["T_K"] for p in r["temperatures"]] == [.05, .1, .2, .5, 1., 2.],
                "temperature coverage")
        for p in temps:
            require(p["m"] == 1 and p["cap"] == 280, "wrong temperature convention")
            close(p["g"], .474)
        for p in values + temps:
            check_value(p)
        comparisons += len(values) + len(temps)
        check_crossing(r["temperatures"], r["coarse_crossing"])
        check_crossing(temps, r["crossing"])
        print(f"{r['role']:7s} {key(r)}  lambda0={r['lam0']:.6f}"
              f"  muZ={r['g0']['1']['mu_Z']:.6f}  4g/n={r['four_g0_over_n']['mu_Z']:.6f}"
              f"  Tc in K={r['crossing']['log_interpolated_K'] if r['crossing'] else 'unbracketed'}")
    winner = max(table, key=lambda r: r["g0"]["1"]["mu_Z"])
    print("Table 3.2 leader", key(winner), winner["crossing"])
    for r in data["density"]:
        a = next(x for x in table if x["n"] == r["n"])
        require(r["g0"]["1"]["mu_Z"] > a["g0"]["1"]["mu_Z"], "no increase")
    test = read("results_reduction.json")
    require({key(p) for p in test["points"]} == {key(p) for p in
            table + data["density"] + [data["audit"]]}, "reduction coverage")
    require(comparisons == sum(p["comparisons"] for p in test["points"])
            == test["summary"]["comparisons"], "comparison count")
    for label in ("max_abs_static", "max_abs_dynamic", "max_residual"):
        close(max(p[label] for p in test["points"]), test["summary"][label], 1.e-15)
        require(test["summary"][label] < 1.e-6, "reduced operator check failed")
    print("Operator comparisons", test["summary"])
    return data


def check_printed_table(data):
    """Catch stale Table 3.2 values even if all JSON files agree."""
    article = (ROOT / "solution.md").read_text()
    section = article.split("### 3.2 ", 1)[1].split("### 3.3 ", 1)[0]
    lines = [line.replace("**", "").replace("†", "") for line in section.splitlines()
             if line.startswith("| ")]
    for r in data["table"]:
        tc = r["crossing"]
        estimate = f"{tc['log_interpolated_K']:.3f}" if tc else "—"
        nums = [r["selection_row"]["lam0"], r["g0"]["1"]["mu_Z"], r["four_g0_over_n"]["mu_Z"]]
        values = " | ".join(f"{v:.3f}" for v in nums)
        row = f"| {r['n']} | ({r['D0']:.1f}, {r['ne']:.2f}) | {values} | {estimate} |"
        require(row in lines, f"check the printed row for n={r['n']} against {row}")
    print("Table 3.2 matches the direct data.")


def grid_checks(sets):
    all_rows = []
    for n, coords in sets.items():
        d = read(f"grid/n_{n}.json")
        rows = d["rows"]
        require(len(coords) == len(rows) and set(coords) == set(map(key, rows)),
                f"omitted or repeated point for n={n}")
        for r in rows:
            check_field(r)
            lam, sp = coords[key(r)]
            close(lam, r["lam0_rerun"], max(1.e-8, 1.e-6 * lam))
            close(r["mu_Z"], max(r["g0_by_m"].values()))
            require(sp == r["sp_topo"] and r["max_residual"] < 1.e-6, str(key(r)))
            require(r["Nh"] == min(180, r["Nh_target"]), "grid cap")
            require(set(r["g0_by_m"]) == {"1", "0", "-1"} and
                    r["mu_Z"] == r["g0_by_m"][str(r["best_m"])], "grid sectors")
        single = [r for r in rows if r["sp_topo"] == "single"]
        require(len(single) == d["summary"]["count_single"] and
                len(rows) == d["summary"]["count"], "grid counts")
        close(max(r["max_residual"] for r in rows), d["summary"]["max_residual"], 1.e-15)
        close(max(abs(r["lam0"]-r["lam0_rerun"]) for r in rows),
              d["summary"]["max_abs_static_error"], 1.e-15)
        for label, sub in (("gapped", rows), ("single", single)):
            for field in ("mu_Z", "target_m1", "scaled_m1"):
                x = max(sub, key=lambda r: r[field])
                rec = d["summary"][field][label]
                require(key(x) == key(rec), "grid index")
                close(x[field], rec["value"])
        print("grid", n, len(rows), len(single), d["summary"]["mu_Z"])
        all_rows.extend(rows)
    for sub in (all_rows, [r for r in all_rows if r["sp_topo"] == "single"]):
        leader = max(sub, key=lambda r: r["mu_Z"])
        print("grid leader", len(sub), key(leader), leader["mu_Z"])


def density_checks(data):
    for ref in data["density"]:
        d = read(f"density_{ref['n']}.json")
        rows = d["rows"]
        require([r["ne"] for r in rows] == [i/100 for i in range(210, 311, 5)],
                "density coverage")
        for r in rows:
            require(r["D0"] == 1 and r["n"] == ref["n"], "density coordinate")
            require(r["eligible"], "invalid point on density cut")
            check_field(r)
            require(r["pair_grid"] == dict(n_r=280, r_max=.78, n_th=72), "wide mesh")
            for p in [*r["g0"].values(), r["g0_cap280"], r["g0_full_target"],
                      r["four_g0_over_n"]]:
                check_value(p)
            if key(r) == key(ref):
                direct = ref.get("wide", ref)["g0"]
                close(r["g0"]["1"]["mu_Z"], direct.get("1", direct)["mu_Z"])
        for label, rec in d["sampled_highs_m1"].items():
            def score(r):
                return (r[label]["1"] if label == "g0" else r[label])["mu_Z"]
            top = max(rows, key=score)
            close(top["ne"], rec["ne"])
            close(score(top), rec["mu_Z"])
        print("density", d["n"], d["sampled_highs_m1"])


def local_checks(data):
    expected = [(8, 1., 1.45), (9, 1., 1.75)]
    pocket_coords = set(map(key, data["density"]))
    for ref in data["density"]:
        n = ref["n"]
        d = read(f"density_{n}.json")
        sub = read(f"local_{n}.json")
        center = d["sampled_highs_m1"]["g0"]["ne"]
        close(center, sub["center"])
        require([r["ne"] for r in sub["extra"]] ==
                [(round(center*100)+i)/100 for i in range(-4, 5) if i], "local coverage")
        for r in sub["extra"]:
            check_field(r)
            require(r["eligible"] and r["n"] == n and r["D0"] == 1., "local point")
            require(r["pair_grid"] == ref.get("wide", ref)["pair_grid"], "local pair mesh")
            for p in [*r["g0"].values(), r["g0_cap280"], r["g0_full_target"],
                      r["four_g0_over_n"]]:
                check_value(p)
        rows = d["rows"] + sub["extra"]
        best = max(rows, key=lambda r: r["g0"]["1"]["mu_Z"])
        close(sub["high"]["ne"], best["ne"])
        close(sub["high"]["mu_Z"], best["g0"]["1"]["mu_Z"])
        for r in rows:
            if r["ne"] in (center, sub["high"]["ne"]):
                expected.append(key(r))
                pocket_coords.add(key(r))
        print("combined density samples", n, len(rows), sub["high"])

    seq = read("results_local_mesh.json")
    require(list(map(key, seq)) == [k for k in expected for _ in range(3)], "mesh coverage")
    for a, b, c in zip(seq[::3], seq[1::3], seq[2::3]):
        require([r["tag"] for r in (a, b, c)] ==
                ["as_sampled", "denser_contour", "both_denser"], "wrong mesh tag")
        p = a["pair_grid"]
        require(a["hartree"] == b["hartree"] and b["pair_grid"] == c["pair_grid"]
                == dict(p, n_th=2*p["n_th"], n_r=2*p["n_r"]-1)
                and c["hartree"]["grid"] == [44, 16, 12], "mesh comparison")
        for r in (a, b, c):
            check_field(r)
            check_value(r["cap180"])
            check_value(r["target"])
            require(r["target"]["cap"] is None and r["cap180"]["cap"] == 180,
                    "frequency convention")
            t = r["temperature_check"]
            if t:
                for point in t["points"]:
                    check_value(point)
                check_crossing(t["points"], t["crossing"])
                if t["crossing"]:
                    expected_points = {(t["crossing"][side], m)
                                       for side in ("lo_K", "hi_K") for m in (0, -1)}
                    require({(p["T_K"], p["m"]) for p in t["other_sectors"]}
                            == expected_points, "bracket sectors")
                    for point in t["other_sectors"]:
                        check_value(point)
        print("mesh at", key(a), "target", *(round(r["target"]["mu_Z"], 6)
                                                for r in (a, b, c)))
    base = {key(r): r for r in seq if r["tag"] == "as_sampled"}
    rotated = read("results_quadrature.json")
    require([r["n"] for r in rotated] == [8, 9, 12, 16, 20], "angular check coverage")
    for r in rotated:
        ref = base[key(r)]
        require(r["hartree"] == ref["hartree"], "rotated grid changed the field")
        if r["n"] > 9:
            close(r["ne"], read(f"local_{r['n']}.json")["high"]["ne"])
        cfg = ref["pair_grid"]
        radial = dict(cfg, n_r=2*cfg["n_r"] - 1)
        grids = [dict(cfg, theta_shift=.5), radial,
                 dict(radial, n_th=2*cfg["n_th"], theta_shift=.5)]
        require([s["pair_grid"] for s in r["samples"]] == grids, "angular rule")
        for a in r["samples"]:
            check_value(a["cap180"])
            check_value(a["target"])
        print("shift, radial, denser shift", key(r),
              *(round(a["cap180"]["mu_Z"], 6) for a in r["samples"]))
    alt = read("results_16_check.json")
    require(key(alt) == key(read("grid/n_16.json")["summary"]["mu_Z"]["gapped"]),
            "alternative n=16 coordinate")
    check_field(alt)
    require(alt["hartree"]["grid"] == [28, 10, 8], "n=16 Hartree comparison")
    for x in alt["g0"].values():
        check_value(x)
    print("n=16 grid leader with Table 3.2 settings", key(alt), alt["g0"]["1"]["mu_Z"])
    return pocket_coords


def pocket_checks(data, density_coords):
    pocket = read("results_pockets.json")
    require(list(map(key, pocket["table"])) == list(map(key, data["table"])), "pocket table")
    require(list(map(key, pocket["audit"])) == [key(data["audit"])], "control topology")
    require(set(map(key, pocket["density"])) == density_coords, "density topology")
    require(list(map(key, pocket["restricted"])) == [
        key(read(f"grid/n_{r['n']}.json")["summary"]["mu_Z"]["single"])
        for r in data["table"]], "restricted sample")
    ranked = read("results_ranked_pockets.json")
    require([g["n"] for g in ranked] == [r["n"] for r in data["table"]], "ranking layers")
    pocket["ranked"] = []
    for g in ranked:
        n = g["n"]
        tests = g["tested"]
        grid = sorted(read(f"grid/n_{n}.json")["rows"], key=lambda r: -r["mu_Z"])
        require(len(grid) == g["grid_count"] and
                list(map(key, grid[:len(tests)])) == list(map(key, tests)), "ranking prefix")
        for r, t in zip(grid, tests):
            close(t["mu_Z"], r["mu_Z"])
        require(not any(t["passes"] for t in tests[:-1]) and
                (tests[-1]["passes"] or len(tests) == len(grid)), "ranking stop")
        print("ranked first pass", n, len(tests), key(tests[-1]) if tests[-1]["passes"]
              else None, tests[-1]["mu_Z"] if tests[-1]["passes"] else None)
        pocket["ranked"].extend(tests)
    for group, rows in pocket.items():
        for r in rows:
            results = set()
            require(len(r["meshes"]) == 2, "missing nested disk")
            for m, size in zip(r["meshes"], (216, 432)):
                require(m["rays"] == sum(m["radial_crossing_histogram"].values()) == size,
                        "ray count")
                require(m["radial_samples"] == 1+5*size//3, "radial sample count")
                require([t["connectivity"] for t in m["tests"]] == [4, 8], "connectivity")
                results.update((t["filled_regions"], t["holes"]) for t in m["tests"])
            require(r["agreement"] == (len(results) == 1), "connectivity disagreement")
            if group == "ranked":
                ok = results == {(1, 0)} and min(r["mu_minus_v_meV"], r["c2_minus_mu_meV"]) > 0
                require(ok == r["passes"], "disk criterion mismatch")
                continue
            print("pocket", group, key(r), sorted(results), "second band offset (meV)",
                  round(r["c2_minus_mu_meV"], 4))


def extra_checks(data):
    dyn = [r for r in read("results_dynamical.json")["dynamical_realistic"]
           if r["tag"] == "best_gapped"]
    temps = read("results_followup.json")["dyn_Tc_brackets"]
    table = data["table"]
    require(list(map(key, dyn)) == list(map(key, temps)) == list(map(key, table)),
            "dynamical tables omit or misidentify a row")
    for r, d, t in zip(table, dyn, temps):
        for name, z in (("const_g0", r["g0"]["1"]), ("inv_n_norm4", r["four_g0_over_n"])):
            e = d["evals"][name]["0.1K"]
            close(e["with_Z_best"], z["mu_Z"])
            require(e["best_m"] == 1, "sector mismatch")
        require(t["bracket"] == r["crossing"], "stale temperature estimate")
    checks = read("results_sensitivity.json")
    for r in checks["frequency"]:
        for p in r["caps"] + r["uncapped"] + r.get("low_T_check", []):
            check_value(p)
        for group in r.get("temperature_checks", []):
            check_crossing(group["points"], group["crossing"])
    for r in checks["followup_mix"]:
        check_field(r)
        close(r["hartree"]["mix"], .25)
        check_value(r["cap180"])
        for p in r["temperatures"]:
            check_value(p)
        check_crossing(r["temperatures"], r["coarse_crossing"])
    for r in checks["spatial"]:
        check_field(r)
        check_value(r["cap180"])
    for group in read("results_n20_surface_clean.json")["surface_limit_clean"]:
        for r in group["seq"]:
            require(r["conv"] and r["res"] < 2.e-5, "damped field")
            close(r["lam0_4g_n"], r["lam0_g0"]*4/r["n"])
    print("Consistency of dynamical tables, cutoff checks and surface data OK")


def _extract_markdown_tables(text):
    tables, cur = [], []
    for line in text.splitlines():
        if line.startswith("|"):
            cur.append(line)
        elif cur:
            tables.append(cur)
            cur = []
    if cur:
        tables.append(cur)
    parsed = []
    for tbl in tables:
        rows = [[c.strip().replace("**", "").replace("†", "")
                 for c in line.strip().strip("|").split("|")]
                for line in tbl[2:]]
        parsed.append(rows)
    return parsed


def check_all_printed_tables(data):
    """Verify every printed markdown table in solution.md against saved JSONs."""
    tables = _extract_markdown_tables((ROOT / "solution.md").read_text())
    require(len(tables) == 8, f"expected 8 tables in solution.md, found {len(tables)}")

    # Table 2: direct ranking on original grids (Section 3.2)
    t2 = tables[1]
    layers = [r["n"] for r in data["table"]]
    require(len(t2) == len(layers), "grid ranking table row count")
    for cells, n in zip(t2, layers):
        s = read(f"grid/n_{n}.json")["summary"]
        g, sg = s["mu_Z"]["gapped"], s["mu_Z"]["single"]
        exp = [str(n), str(s["count"]), f"({g['D0']:.1f}, {g['ne']:.2f})", f"{g['value']:.3f}",
               str(s["count_single"]), f"({sg['D0']:.1f}, {sg['ne']:.2f})", f"{sg['value']:.3f}"]
        require(cells == exp, f"grid ranking row mismatch for n={n}: {cells} != {exp}")

    # Table 3: direct density probes (Section 3.3)
    t3 = tables[2]
    require(len(t3) == len(data["density"]), "density probe table row count")
    for cells, r in zip(t3, data["density"]):
        trow = next(x for x in data["table"] if x["n"] == r["n"])
        wide_v = r["wide"]["g0"]["mu_Z"] if "wide" in r else r["g0"]["1"]["mu_Z"]
        exp = [str(r["n"]), f"{trow['g0']['1']['mu_Z']:.3f}", f"{r['ne']:.2f}",
               f"{r['g0']['1']['mu_Z']:.3f}", f"{wide_v:.3f}"]
        require(cells == exp, f"density probe row mismatch for n={r['n']}: {cells} != {exp}")

    # Table 4: wide-mesh density scan highs (Section 3.3)
    t4 = tables[3]
    require(len(t4) == 3, "wide density table row count")
    for cells, n in zip(t4, (12, 16, 20)):
        d = read(f"density_{n}.json")
        r210 = next(x for x in d["rows"] if x["ne"] == 2.10)
        sel_ne = d["sampled_highs_m1"]["g0"]["ne"]
        rsel = next(x for x in d["rows"] if x["ne"] == sel_ne)
        exp = [str(n), f"{r210['g0']['1']['mu_Z']:.3f}", f"{sel_ne:.2f}",
               f"{rsel['g0']['1']['mu_Z']:.3f}", f"{rsel['g0_cap280']['mu_Z']:.3f}",
               f"{rsel['g0_full_target']['mu_Z']:.3f}"]
        require(cells == exp, f"wide density row mismatch for n={n}: {cells} != {exp}")

    # Table 5: Matsubara cutoff table (Section 4.1)
    sens = read("results_sensitivity.json")
    freq_map = {(r["n"], r["D0"], r["ne"]): r for r in sens["frequency"]}
    t5 = tables[4]
    require(len(t5) == 8, "cutoff table row count")
    for cells in t5:
        nums = [float(x) for x in re.findall(r"[0-9.]+", cells[0])]
        r = freq_map[(int(nums[0]), nums[1], nums[2])]
        exp = [cells[0]] + [f"{p['mu_Z']:.3f}" for p in r["caps"] + r["uncapped"]]
        require(cells == exp, f"cutoff row mismatch for {cells[0]}: {cells} != {exp}")

    # Table 6: n=9 spatial sensitivity (Section 4.2)
    sp9 = {(tuple(r["hartree"]["grid"]), r["hartree"]["tol_eV"],
            r["pair_grid"]["n_th"], r["pair_grid"]["n_r"]): r
           for r in sens["spatial"] if r["n"] == 9 and r["ne"] == 1.75}
    t6 = tables[5]
    require(len(t6) == 7, "n=9 spatial table row count")
    for cells in t6:
        hg = tuple(int(x) for x in cells[0].split(","))
        tol = 2e-5 if "2" in cells[1] else 1e-7
        p_th, p_r = [int(x) for x in re.findall(r"\d+", cells[2])]
        r = sp9[(hg, tol, p_th, p_r)]
        exp = [f"{r['rho_pair']:.2f}", f"{max(r['lam0_by_m'].values()):.3f}", f"{r['cap180']['mu_Z']:.3f}"]
        require(cells[3:] == exp, f"spatial row mismatch: {cells[3:]} != {exp}")

    # Table 7: local density mesh comparison (Section 4.2)
    lm_map = {(r["n"], r["ne"], r["tag"]): r for r in read("results_local_mesh.json")}
    q_map = {(r["n"], r["ne"]): {s["tag"]: s for s in r["samples"]}
             for r in read("results_quadrature.json")}
    t7 = tables[6]
    require(len(t7) == 5, "local mesh table row count")
    for cells in t7:
        n, ne = int(cells[0]), float(cells[1])
        vals = (lm_map[(n, ne, "as_sampled")]["cap180"]["mu_Z"],
                q_map[(n, ne)]["half_step"]["cap180"]["mu_Z"],
                q_map[(n, ne)]["radial_only"]["cap180"]["mu_Z"],
                lm_map[(n, ne, "denser_contour")]["cap180"]["mu_Z"],
                lm_map[(n, ne, "both_denser")]["cap180"]["mu_Z"])
        exp = [f"{v:.3f}" for v in vals]
        require(cells[2:] == exp, f"local mesh row mismatch for {(n, ne)}: {cells[2:]} != {exp}")

    # Table 8: fixed-density surface sequence (Section 5)
    seq = next(g["seq"] for g in read("results_n20_surface_clean.json")["surface_limit_clean"]
               if g["ne"] == 0.85)
    t8 = tables[7]
    require(len(t8) == len(seq), "surface sequence table row count")
    for cells, r in zip(t8, seq):
        exp = [str(r["n"]), f"{r['gap_meV']:.1f}", f"{r['Bk2_sp']:.2f}",
               f"{r['lam0_g0']:.3f}", f"{r['lam0_4g_n']:.3f}", f"{r['mu_Z_0p1K_g0']:.3f}"]
        require(cells == exp, f"surface row mismatch for n={r['n']}: {cells} != {exp}")
    print("All 8 printed tables in solution.md match the saved numerical records.")


def check_summary_documents():
    """Verify result.json and README.md (when present) match the revised numbers."""
    res = read("result.json")
    require(res.get("verdict") == "partial", "unexpected verdict in result.json")
    claim = res.get("claim", "")
    for token in ("1.792", "1.577", "1.82", "1.515", "0.949", "0.871", "0.361"):
        require(token in claim, f"result.json claim missing {token}")
    for bad in ("1.146", "2445", "PC-013945"):
        require(bad not in claim, f"result.json claim contains withdrawn {bad}")
    readme_path = ROOT / "README.md"
    if readme_path.exists():
        txt = readme_path.read_text()
        for token in ("1.792", "1.577", "1.82", "1.515", "0.949", "0.871", "0.361"):
            require(token in txt, f"README.md missing {token}")
        for bad in ("1.146", "2445", "PC-013945", "depends on phonon coupling scaling"):
            require(bad.lower() not in txt.lower(), f"README.md contains withdrawn/stale {bad}")
    print("Summary document consistency checks (result.json, README.md) OK.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--review-only", action="store_true")
    args = parser.parse_args()
    sets = selection()
    d = review(sets)
    check_printed_table(d)
    if not args.review_only:
        grid_checks(sets)
        density_checks(d)
        pocket_checks(d, local_checks(d))
        extra_checks(d)
        check_all_printed_tables(d)
        check_summary_documents()
    print("All requested data checks passed.")


if __name__ == "__main__":
    main()
