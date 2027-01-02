"""Cross-check archived records without rerunning the large sweeps."""
import csv
import json
from fractions import Fraction
from math import ceil, comb, isclose, isfinite, log
from bench import cases, DATA
from frames import load, key as frame_key
from common import cutoff
from fresh import lower_probability
from integer_audit import grid as audit_grid, integer_frame, bound20
from joint_audit import grid as joint_grid, budget, S, BITS
from top_audit import key as top_key, Q
import numpy as np
from timing import grid


def read(name):
    with (DATA/(name+".csv")).open() as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        for key, value in row.items():
            try:
                row[key] = float(value)
                assert isfinite(row[key])
            except ValueError:
                pass
    return rows


def near(a, b):
    assert isclose(a, b, rel_tol=1.e-9, abs_tol=1.e-10), (a, b)


def case(x):
    return x["m"], x["alpha"], x["nu"], x["rep"]


def full_columns(archive):
    # Recompute all analytic charges exactly. The discrepancy column itself
    # can be regenerated only by running the independent full replay.
    with (DATA/"joint_audit.csv").open() as f:
        rows = list(csv.DictReader(f))
    configs = joint_grid()
    assert len(rows) == len(configs) == len(set(configs)) == 327
    for row, setting in zip(rows, configs):
        m, a, v, N, i = setting
        k = ceil(a*m)
        assert (int(row["m"]), float(row["alpha"]), float(row["nu"]),
                int(row["N"]), int(row["rep"])) == setting
        assert int(row["B"]) == BITS and int(row["k"]) == k
        R = archive[frame_key(m, i)][:, :k]
        _, _, unit, defect = integer_frame(R)
        assert unit == 1 << int(row["input_bits"])
        frame, power, floors = budget(m, k, Fraction(v), N, defect)
        assert bound20(frame) == row["frame_bound"]
        assert bound20(power) == row["power_bound"]
        difference = int(row["units"])
        assert difference >= 0
        total = frame+power+floors+Fraction(difference, S)
        assert bound20(total) == row["joint_bound"]
        assert total < Fraction(row["ref_l1"])
    print("Joint integer budgets", len(rows), "settings, largest bound",
          max(r["joint_bound"] for r in rows))


def stopped_intervals():
    with (DATA/"fresh.csv").open() as f:
        runs = {top_key(x): x for x in csv.DictReader(f)}
    with (DATA/"top_audit.csv").open() as f:
        integer = list(csv.DictReader(f))
    assert len(integer) == len(runs) == 42 and set(map(top_key, integer)) == set(runs)
    with np.load(DATA/"top.npz", allow_pickle=False) as tables:
        assert set(tables.files) == set(runs)
        for r in integer:
            original = runs[top_key(r)]
            m = int(original["m"])
            table = tables[top_key(r)]
            assert table.shape == (1 << m, 9) and table.dtype == np.float64
            assert np.all((0 <= table) & (table <= 1))
            assert r["attempts"] == original["attempts"] and r["hits"] == original["hits"]
            radius = int(r["radius_units"])
            slack = int(r["slack_units"])
            assert 0 <= slack <= m*m*((m+3)*(1 << m)+m+1)+(1 << m)
            assert 0 <= radius <= Q
            near(radius/Q, float(original["worst_tv"]))
            for col in ("joint", "click"):
                low, high = col+"_lo", col+"_hi"
                assert (Fraction(original[low]) <= Fraction(r[low]) <=
                        Fraction(r[high]) <= Fraction(original[high]))
    print("Nested stopped-count intervals", 2*len(runs))


def integer_intervals():
    # Independent exact check by direct enumeration, including censored paths.
    # Use a coarse grid for this test, not the experimental grid.
    count = 0
    for goal in (1, 2, 4, 6):
        for level in (4, 16, 1024):
            lowers = []
            for n in range(goal, 19):
                p = Fraction(lower_probability(n, goal, 64, level))
                for v in (p, p+Fraction(1, 64)):
                    cdf = sum(comb(n, j)*v**j*(1-v)**(n-j) for j in range(goal, n+1))
                    assert (level*cdf <= 1) == (v == p)
                    count += 1
                lowers.append(p)
            for i in range(65):
                p = Fraction(i, 64)
                miss = sum(comb(n-1, goal-1)*p**goal*(1-p)**(n-goal)
                           for n, low in enumerate(lowers, goal) if low > p)
                assert level*miss <= 1
    print("Exact binomial endpoint tests", count)


def main():
    integer_intervals()
    top, arrivals, diagnostics = {}, {}, {}
    for name, degrees in [("closed", (0, 2, 3)), ("path", (0, 2, 3)),
                          ("info", (0, 2, 4)), ("fixed", (0, 2, 4)),
                          ("reference18", (None,)), ("excursion", (None,))]:
        records = read(name)
        expect = {(c, d) for c in cases(name) for d in degrees}
        seen = {(case(r), r.get("degree")) for r in records}
        assert len(records) == len(seen) and seen == expect, name
        for r in records:
            m, a, v, i = case(r)
            if name in ("closed", "info", "reference18"):
                diagnostics[case(r)] = (r["N"], r["ref_l1"])
            m = int(m)
            k, N, e = ceil(a*m), int(r["N"]), r["ref_l1"]
            assert r["k"] == k
            assert max(r["total_error"], r["mass_error"]) <= e < 3.e-5
            assert r["c1_click"] <= r["c1_joint"]+2*e
            if name == "reference18":
                continue
            assert 0 <= r["click"] <= r["joint"]+2*e <= 1.001
            assert r["joint"] >= r["tail"]-e
            if name == "closed":
                assert N == cutoff(k, v, 1.e-10) and r["tail"] < 1.e-10
            if name in ("closed", "path"):
                assert r["Z"] > 0 and r["trials"] >= 1-1.e-10
                near(r["timeout"], (1-r["Z"]/m)**ceil(2*m*log(1.e6)))
                near(r["trials"], (1-r["timeout"])*m/r["Z"])
            if name in ("info", "fixed"):
                assert r["eligible"]+e >= r["fitted"] >= max(r["nominal"], r["aligned"])-e
                assert r["max_residual"] <= 1.e-10
                assert abs(r["Z"]-1) <= r["pre_l1"]+e
                for key in ("joint", "click"):
                    assert abs(r[key]-r["stat_"+key]) <= r["mixing"]+1.e-10
                assert r["stat_joint"] <= r["pre_l1"]+2**(m-m*m)+e
                if name == "info" and r["degree"] == 4:
                    top[case(r)] = r
            if name == "excursion":
                near(r["timeout"], (1-r["success"])**(m**4))
                near(r["attempts"], (1-r["timeout"])/r["success"])
                assert r["propagation_error"] <= m**4*1.e-14
                assert r["final_tv"] <= r["arrival_tv"]+1.e-10
                arrivals[case(r)] = r
        print(name, len(records), "rows, maximum reference allowance",
              max(x["ref_l1"] for x in records))

    fresh = read("fresh")
    assert len(fresh) == len(arrivals) == len(set(case(x) for x in fresh))
    for r in fresh:
        w = top[case(r)]
        s = arrivals[case(r)]
        m = int(r["m"])
        if r["hits"] == r["requested"]:
            p = lower_probability(int(r["attempts"]), int(r["hits"]))
        else:
            assert r["attempts"] == 20000
            p = 0.
        near(r["success_lower"], p)
        near(r["timeout_upper"], (1-p)**(m**4))
        assert max(w["mixing"], s["final_tv"]) <= r["worst_tv"]+1.e-10
        width = r["timeout_upper"] + r["worst_tv"] + r["ref_l1"]
        for key in ("joint", "click"):
            cen = w["stat_"+key]
            near(cen, r[key+"_center"])
            near(max(0., cen-width), r[key+"_lo"])
            near(min(1., cen+width), r[key+"_hi"])
            assert abs(s[key]-cen) <= s["final_tv"]+s["timeout"]+1.e-10
    print("Fresh and propagated path consistency", len(fresh), "circuits")
    mesh = read("mesh")
    assert len(mesh) == len(arrivals) and set(map(case, mesh)) == set(arrivals)
    for r in mesh:
        m, a, v, i = case(r)
        assert r["spacing"] <= 1/m**2+1.e-14
        assert r["aligned"] <= r["fitted"]+1.e-14
        near(r["eligible"], top[case(r)]["eligible"])
        rejected = r["eligible"]-r["aligned"]
        floor_charge = 2**(m-m*m)*(1+v)**(r["k"]/2)
        assert r["screened_joint"]+r["screened_mixing"]+floor_charge+2*r["ref_l1"] >= rejected
        if i == 0:
            assert r["draw_timeout"] == 0 and int(r["draw_mask"]).bit_count() <= r["draw_n"]
    window = {(x["m"], x["k"], x["nu"], x["rep"], x["window"]): x for x in read("windows")}
    gated = read("gated_p3")
    assert len(window) == 27 and len(gated) == 18
    for x in gated:
        y = window[x["m"], x["k"], x["nu"], x["rep"], x["window"]]
        near(x["warm"], y["joint"])
        assert y["open_check"] < 1.e-10 and x["propagation_error"] <= 1.e-10
        if x["window"] == "both":
            assert int(x["draw_mask"]).bit_count() <= x["draw_n"]
            assert x["draw_n"] % 2 == 0
    cost = read("path_cost")
    assert len(cost) == 84
    assert set((x["m"], x["alpha"], x["nu"], x["method"], x["rep"])
               for x in cost) == {
                   (m, a, v, method, rep)
                   for m in range(4, 17, 2) for a, v in [(1., .5), (.5, 2.)]
                   for method in ("path", "direct") for rep in range(3)}
    assert all(x["seconds"] > 0 and x["degree"] == 3 and 2*x["N"] == x["m"]**2
               for x in cost)
    times = read("timing")
    assert len(times) == len(grid())
    assert set((t["method"], t["m"], t["alpha"], t["nu"], t["degree"], t["rep"])
               for t in times) == set(grid())
    assert all(t["seconds"] > 0 and t["cpu_s"] > 0 for t in times)
    checks = json.loads((DATA/"checks.json").read_text())
    assert max(x["bound"] for x in checks["fallback"]) < 2.41e-7
    correction = json.loads((DATA/"corrected.json").read_text())
    for x in correction["test_masks"]:
        assert max(x["subset_error"], x["site_error"]) < 1.e-10
        assert (x["omitted_at_degree6"] == 0) == (x["h"] <= 4)
    assert correction["complete_table"]["max_error"] < 1.e-11
    # Preserve the full decimal strings and integer counts in these rows.
    with (DATA/"integer_audit.csv").open() as f:
        certified = list(csv.DictReader(f))
    assert len(certified) == len(audit_grid()) == len(diagnostics) == 270
    archive = load(DATA/"frames.npz")
    assert len(archive) == 46
    for x, config in zip(certified, audit_grid()):
        m, a, v, N, i = config
        k = ceil(a*m)
        assert config == (int(x["m"]), float(x["alpha"]), float(x["nu"]),
                          int(x["N"]), int(x["rep"]))
        ncheck, allowance = diagnostics[(m, a, v, i)]
        assert ncheck == N and k == int(x["k"])
        near(allowance, float(x["ref_l1"]))
        _, _, unit, d = integer_frame(archive[frame_key(m, i)][:, :k])
        assert unit == 1 << int(x["input_bits"])
        z = ((k+1)//2)*Fraction(v)*((1+d)**4-1)
        frame = z/(1-z)
        assert bound20(frame) == x["frame_bound"]
        for key, count in (("click", 1), ("joint_0_2", 3)):
            diff = int(x[key+"_units"])
            assert diff >= 0
            total = frame + Fraction(diff+count*(3**m+2**m), 1 << int(x["B"]))
            assert bound20(total) == x[key+"_bound"]
            assert total <= Fraction(x["ref_l1"])
    full_columns(archive)
    stopped_intervals()
    print("Gate, time, corrected-site and integer records OK")
    print("All archive checks passed.")


if __name__ == "__main__":
    main()
