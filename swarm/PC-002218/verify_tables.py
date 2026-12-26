#!/usr/bin/env python3
"""Independent arithmetic checks for the reported tables, standard library only.

Compare the paper's rounded cells with the original compact inputs. Does not
rerun MD or WHAM and does not import the analysis/plotting code.
"""

import csv
import gzip
from collections import defaultdict
import math
import re
from fractions import Fraction
from pathlib import Path
from statistics import mean, stdev

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
TABLE = ROOT / "tables"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(s for s in stream if not s.startswith("#")))


def check(printed, value, tol=0.005001):
    x = float(printed.strip().replace("−", "-"))
    if abs(x - value) > tol or not math.isfinite(x + value):
        raise ValueError(f"found {printed}, recomputed {value}")


def summary(v):
    return mean(v), stdev(v) / math.sqrt(len(v))


def check_pair(cell, numbers):
    m, err = cell.split(" ± ")
    check(m, mean(numbers))
    check(err, stdev(numbers) / math.sqrt(len(numbers)))


def paper_rows(title):
    lines = (ROOT / "solution.md").read_text().splitlines()
    i = next(i for i, line in enumerate(lines) if line.startswith("| ") and title in line)
    rows = []
    for line in lines[i + 2 :]:
        if not line.startswith("|"):
            break
        rows.append([s.strip() for s in line.strip("|").split("|")])
    return rows


def get_series(T, N):
    tag = f"N1000_T{T:.2f}" if N == 1000 else f"T{T:.2f}_N{N}"
    return read(DATA / f"mfpt_{tag}.csv")


def check_kinetics():
    series = paper_rows("Runs $R$")
    assert len(series) == 9
    columns = ["t_n15", "t_n25", "t_n40", "t_qb40"]
    points = {}
    for t, n, r, *cells in series:
        T, N = float(t), int(n)
        d = get_series(T, N)
        assert len(d) == int(r) and len(set(x["seed"] for x in d)) == int(r)
        assert len(cells) == len(columns)
        for cell, k in zip(cells, columns):
            data = [float(x[k]) for x in d]
            assert min(data) > 0
            check_pair(cell, data)
            m, se = summary(data)
            points.setdefault((T, k), []).append((1 / N, m, se**-2))
        before = sum(float(x["t_n40"]) < float(x["t_fs05"]) for x in d)
        multiple = sum(int(x["n_nuc_at_40"]) >= 2 for x in d)
        row = next(
            x for x in read(TABLE / "kinetics.csv") if int(x["N"]) == N and float(x["T"]) == T
        )
        assert before == int(row["before_5pct"]) and multiple == int(row["multiple_ge10_at40"])
    fits = paper_rows("| Model |")
    assert len(fits) == 4
    for t, model, *cells in fits:
        for k, cell in zip(columns, cells):
            v = points[float(t), k]
            # Use centred weighted moments instead of solving normal equations.
            total = sum(w for _, _, w in v)
            mx = sum(w * x for x, _, w in v) / total
            my = sum(w * y for _, y, w in v) / total
            slope = 0.0
            if model != "constant":
                slope = sum(w * (x - mx) * (y - my) for x, y, w in v) / sum(
                    w * (x - mx) ** 2 for x, _, w in v
                )
            q = sum(w * ((y - my) - slope * (x - mx)) ** 2 for x, y, w in v)
            x, df = cell.split("/")
            check(x, q)
            assert int(df) == len(v) - (1 if model == "constant" else 2)
            if model == "constant":
                z = 0.5 * q
                p = (
                    math.exp(-z) * (1 + z)
                    if int(df) == 4
                    else (math.erfc(math.sqrt(z)) + 2 * math.sqrt(z / math.pi) * math.exp(-z))
                )
                rr = next(
                    a
                    for a in read(TABLE / "fits.csv")
                    if a["clock"] == k and float(a["T"]) == float(t)
                )
                check(rr["nominal_p_flat"], p, tol=p * 1e-8)
    print("Checked all 36 uncensored means and SEs, weighted fits, nominal tails and patch counts.")


def check_projection():
    tags = ["T0.58", "N1000_nqb", "N1000_Q6", "N1000_u", "N500_nmax"]
    profiles = paper_rows("Biased coordinate")
    allc = paper_rows("$g_N(2)$")
    assert len(profiles) == 4 and len(allc) == 5
    for idx, tag in enumerate(tags):
        bins = read(DATA / f"wham_{tag}_fes_cv.csv")
        low = min(bins, key=lambda r: float(r["F_kBT"]))
        if idx < 4:
            _, ref, target, rise, error = profiles[idx]
            check(ref, float(low["cv"]), 0.0000051)
            point = min(bins, key=lambda r: abs(float(r["cv"]) - float(target.replace("−", "-"))))
            check(target, float(point["cv"]), 0.0000051)
            check(rise, float(point["F_kBT"]) - float(low["F_kBT"]))
            check(error, float(point["F_err"]))
        if idx in (0, 4):
            b = {int(float(r["cv"])): float(r["F_kBT"]) for r in bins}
            if idx == 0:
                assert {i for i in b if not math.isfinite(b[i])} == {68, 70}
                for n, number in [
                    (38, "1.88"),
                    (46, "3.94"),
                    (60, "3.11"),
                    (63, "2.47"),
                    (72, "5.73"),
                    (83, "2.93"),
                ]:
                    check(number, b[n])
                assert all(not r["F_err"] for r in bins if int(float(r["cv"])) in (81, 82))
            else:
                check("5.77", b[38])
        elif idx == 1:
            b = {int(float(r["cv"])): r for r in bins}
            assert {n for n, x in b.items() if math.isinf(float(x["F_kBT"]))} == {52}
            for n, printed in [(63, "4.42"), (64, "4.40"), (66, "4.57")]:
                check(printed, float(b[n]["F_kBT"]))
            assert all(not b[n]["F_err"] for n in [66, 68, 69])
        elif idx == 2:
            j = min(range(len(bins)), key=lambda i: abs(float(bins[i]["cv"]) - 0.08713))
            check("0.08713", float(bins[j]["cv"]), 0.0000051)
            check("3.66", float(bins[j]["F_kBT"]))
            assert all(not bins[i]["F_err"] for i in [j - 1, j, j + 1, -1])
            check("0.10784", float(bins[-1]["cv"]), 0.0000051)
            check("4.83", float(bins[-1]["F_kBT"]))
        elif idx == 3:
            assert not bins[0]["F_err"] and not bins[2]["F_err"]
            check("5.84", float(bins[0]["F_kBT"]))
            check("5.97", float(bins[2]["F_kBT"]))
            (empty,) = [x for x in bins if math.isinf(float(x["F_kBT"]))]
            check("-5.88854", float(empty["cv"]), 0.0000051)
        N, _, *columns = allc[idx]
        values = {
            int(r["n"]): float(r["avg_N_n"]) for r in read(DATA / f"wham_{tag}_all_clusters.csv")
        }
        for printed, n in zip(columns, [2, 35, 37, 38, 39, 42, 60]):
            if printed == "—":
                assert values[n] == 0
            else:
                check(printed, math.log(int(N) / values[n]))
    for row in read(TABLE / "splitting.csv"):
        stages = []
        for s in (DATA / f"ffs_T{row['T']}.txt").read_text().splitlines():
            found = re.search(r"lam_from=(\d+) .*?succ=(\d+) fail=(\d+) un=(\d+)", s)
            if found:
                n, a, b, u = map(int, found.groups())
                assert a + b == 50 and u == 0
                stages.append((n, Fraction(a, a + b)))
        p = Fraction(1)
        values = {}
        for n, stage in reversed(stages):
            p *= stage
            values[n] = p
            check(row[f"pB{n}"], float(p), 1.0e-9)
        mid = 28 + 14 * (Fraction(1, 2) - values[28]) / (values[42] - values[28])
        check(row["linear_half"], float(mid), 1.0e-7)
    print("Checked the four rises, individual bins and gaps, per-particle counts and FFS products.")


def check_extremes():
    rows = paper_rows("Model mode")
    assert len(rows) == 5
    hist = read(DATA / "mfpt_N1000_T0.58.csv.hist.csv")
    total = sum(int(r["max_count"]) for r in hist)
    assert total == 8715
    counts = {int(r["n"]): int(r["all_count"]) for r in hist}
    check("7.56", math.log(counts[1] / counts[60]))
    assert sum(counts[i + 1] > counts[i] for i in range(1, 60)) == 15
    for n, mode, g, obs, ratio in rows:
        N = int(n)
        # Direct finite differences of the CDF, including the zero-cluster atom.
        cdf = [
            math.exp(-N * sum(v for j, v in counts.items() if j > i) / (1000 * total))
            for i in range(100)
        ]
        p = [cdf[0]] + [right - left for left, right in zip(cdf, cdf[1:])]
        assert int(mode) == p.index(max(p))
        check(g, math.log(max(p) / p[60]))
        tag = "N1000_T0.58" if N == 1000 else f"T0.58_N{N}"
        f = DATA / f"mfpt_{tag}.csv.hist.csv"
        if not f.exists():
            assert N == 2000 and obs == ratio == "—"
            continue
        empirical = {int(r["n"]): int(r["max_count"]) for r in read(f)}
        assert int(obs) == max(empirical, key=empirical.get)
        check(ratio, math.log(max(empirical.values()) / empirical[60]))
    print("Checked the Poisson illustration by CDF differences and compared archived modes.")


def check_times():
    liq = [
        dict(z.split("=", 1) for z in s.split() if "=" in z)
        for s in (DATA / "liq_eq_p568.txt").read_text().splitlines()
        if s.startswith("LIQ_EQ")
    ]
    cells = paper_rows("Restricted mean to 80")
    assert len(cells) == 5
    for t, alpha, f40, f60, restricted in cells:
        T = float(t)
        raw = get_series(T, 1000)
        times = [float(d["t_n60"]) for d in raw]
        good = [x for x in times if x > 0]
        relax = [
            float(r["tau_alpha"]) for r in liq if float(r["T"]) == T and float(r["tau_alpha"]) > 0
        ]
        assert f60.endswith(f"({len(good)})") and alpha.endswith(f"({len(relax)})")
        check_pair(f40, [float(d["t_n40"]) for d in raw])
        check_pair(f60.split(" (")[0], good)
        check_pair(alpha.split(" (")[0], relax)
        check(restricted, (sum(min(80, x) for x in good) + (24 - len(good)) * 80) / 24)
        assert all(x > 0 or float(d["t_end"]) >= 80 for x, d in zip(times, raw))
    print("Checked relaxation and passage summaries including both right-censored runs.")


def check_geometry(histories, reports):
    """Independent minimum-image graph and extent check using integer images.

    The trajectory file lists particles in simulation order. Printed witness
    loops use one-based row numbers within a seed, including non-solid rows.
    """
    from itertools import combinations

    xyz = defaultdict(dict)
    count = defaultdict(int)
    with gzip.open(DATA / "matched" / "matched_hits.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            s = r["seed"]
            count[s] += 1
            if int(r["solid"]):
                xyz[s][count[s]] = tuple(float(r[k]) for k in ("x", "y", "z"))
    assert set(xyz) == {s for s, r in reports.items() if r["hit40"] == "1"}
    for seed, x in xyz.items():
        row = histories[seed][-1]
        box = float(row["L"])
        assert count[seed] == int(row["N"]) and len(x) == int(row["nsolid"])
        graph = {i: {} for i in x}
        for i, j in combinations(x, 2):
            # x[j] + box * delta is the closest replica of j to i.
            delta = tuple(round((u - v) / box) for u, v in zip(x[i], x[j]))
            if sum((u - v - box * d) ** 2 for u, v, d in zip(x[i], x[j], delta)) < 1.4**2:
                graph[i][j] = delta
                graph[j][i] = tuple(-d for d in delta)
        unseen = set(x)
        groups = []
        while unseen:
            start = min(unseen)
            unseen.remove(start)
            image = {start: (0, 0, 0)}
            paths = {start: [start]}
            stack = [start]
            loop = []
            while stack:
                i = stack.pop()
                for j, delta in graph[i].items():
                    target = tuple(s + d for s, d in zip(image[i], delta))
                    if j in unseen:
                        image[j] = target
                        paths[j] = paths[i] + [j]
                        stack.append(j)
                        unseen.remove(j)
                    elif target != image[j] and not loop:
                        # Close a cycle via the two paths' last common vertex.
                        common = 0
                        for a, b in zip(paths[i], paths[j]):
                            if a != b:
                                break
                            common += 1
                        loop = paths[i][common - 1 :] + paths[j][common - 1 :][::-1]
            groups.append((image, loop))
        (images, loop) = max(groups, key=lambda g: len(g[0]))
        assert len(images) == int(row["nmax"])
        assert sum(len(g[0]) >= 10 for g in groups) == int(row["c10"])
        result = reports[seed]
        assert int(result["winding"]) == bool(loop)
        if loop:
            assert loop[0] == loop[-1] and not result["Rg"]
            jumps = [graph[i][j] for i, j in zip(loop, loop[1:])]
            net = tuple(map(sum, zip(*jumps)))
            assert any(net)
            print(f"Seed {seed} winding {net}, solid-particle loop {loop}")
        else:
            # Use the sum over pairs instead of displacements from a centroid.
            u = [tuple(v + box * d for v, d in zip(x[i], shift)) for i, shift in images.items()]
            radius = math.sqrt(
                math.fsum(math.dist(a, b) ** 2 for a, b in combinations(u, 2))
            ) / len(u)
            check(result["Rg"], radius, 1e-7)
            check(result["Rg_over_L"], radius / box, 1e-8)
    print(f"Checked connectivity, integer winding and pairwise radii for {len(xyz)} frames.")


def check_controls():
    # Recompute the restricted times directly from each crossing record, first
    # for the archive, then for the step-by-step controlled histories.
    for row in read(TABLE / "archive_restricted.csv"):
        original = get_series(float(row["T"]), int(row["N"]))
        assert int(row["runs"]) == len(original)
        for m in (15, 25, 40):
            x = [float(r[f"t_n{m}"]) for r in original]
            assert min(x) > 0
            assert sum(t <= 40 for t in x) == int(row[f"hits{m}"])
            mu, error = summary([min(t, 40) for t in x])
            check(row[f"capped{m}"], mu, tol=1e-7)
            check(row[f"capped{m}_SE"], error, tol=1e-7)

    raw = defaultdict(list)
    with gzip.open(DATA / "matched" / "matched_history.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            raw[r["seed"]].append(r)
    reports = {r["seed"]: r for r in read(TABLE / "matched_seeds.csv")}
    assert set(reports) == set(raw)
    cells = defaultdict(list)
    for seed, path in raw.items():
        first, last = path[0], path[-1]
        box = float(first["T"]), int(first["N"])
        cells[box].append(seed)
        assert int(first["step"]) == 0
        assert int(last["nmax"]) >= 40 or int(last["step"]) == 8000
        for m in (15, 25, 40):
            hit = next((int(r["step"]) for r in path if int(r["nmax"]) >= m), None)
            assert int(reports[seed][f"hit{m}"]) == (hit is not None)
            capped = hit / 200 if hit is not None else 40
            check(reports[seed][f"capped{m}"], capped, tol=1.0e-8)
        if int(last["nmax"]) >= 40:
            check(reports[seed]["fsolid_hit"], int(last["nsolid"]) / box[1], tol=1.0e-8)
        else:
            assert not reports[seed]["fsolid_hit"] and not reports[seed]["Rg_over_L"]
    for entry in read(TABLE / "matched_contrasts.csv"):
        t, m = float(entry["T"]), int(entry["threshold"])
        y = [[float(reports[j][f"capped{m}"]) for j in cells[t, n]] for n in (512, 2197)]
        delta = mean(y[0]) - mean(y[1])
        error = math.sqrt(sum(stdev(z) ** 2 / len(z) for z in y))
        check(entry["difference"], delta, 1.0e-7)
        check(entry["SE"], error, 1.0e-7)
        if m == 40:
            assert f"{delta:.2f} ± {error:.2f}" in (ROOT / "solution.md").read_text()
    for row in read(TABLE / "matched_summary.csv"):
        cell = cells[float(row["T"]), int(row["N"])]
        assert len(cell) == int(row["runs"])
        for m in (15, 25, 40):
            assert sum(int(reports[s][f"hit{m}"]) for s in cell) == int(row[f"hits{m}"])
    assert all(r["hit15"] == "1" for r in reports.values())
    missed = [(float(r["T"]), int(r["N"])) for r in reports.values() if r["hit25"] == "0"]
    assert missed == [(0.65, 512)] * 3
    check_geometry(raw, reports)
    printed = paper_rows("Hits of 40")
    assert len(cells) == len(printed) == 9
    for t, n, hits, t15, t25, t40, frac, extent in printed:
        seeds = cells.pop((float(t), int(n)))
        crosses = [s for s in seeds if int(raw[s][-1]["nmax"]) >= 40]
        wind = sum(int(reports[s]["winding"]) for s in crosses)
        assert hits == f"{len(crosses)}/{len(seeds)} ({wind})"
        for m, cell in [(15, t15), (25, t25), (40, t40)]:
            check_pair(cell, [float(reports[s][f"capped{m}"]) for s in seeds])
        check(frac, mean(int(raw[s][-1]["nsolid"]) / int(n) for s in crosses), 0.000501)
        # Radii and periodic winding are independently calculated from the
        # saved coordinates in verify_matched.py. Check the aggregation here.
        radius = [
            float(reports[s]["Rg"]) / float(raw[s][-1]["L"])
            for s in crosses
            if reports[s]["winding"] == "0"
        ]
        check(extent, mean(radius), 0.000501)
    assert not cells
    print(f"Checked the common time limit and the paper's control table for {len(raw)} runs.")


if __name__ == "__main__":
    for test in (check_kinetics, check_projection, check_extremes, check_times, check_controls):
        test()
