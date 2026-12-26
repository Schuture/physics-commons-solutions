#!/usr/bin/env python3
"""Cross-check displayed numbers against the supplied CSVs, using only Python.

This checks transcription and rounding in the numerical tables of sections
3–5 in the supplied solution.md. It assumes their present layout. The
independent recounts are in audit.py and the refits are in revision.py.
"""

import itertools
import json
import math
import re
from functools import lru_cache
from audit import read, FLAGS, ROOT, DATA, BANDS, POINTS

if not __debug__:
    raise SystemExit("Run without Python optimization to enable assertions.")

# Split on non-table lines and remove each table's header and separator.
tables = [
    list(g)
    for yes, g in itertools.groupby(
        (ROOT / "solution.md").read_text().splitlines(), lambda s: s.startswith("|")
    )
    if yes
]
tables = [
    [[s.strip() for s in line.strip("|").split("|")] for line in table[2:]] for table in tables
]
assert list(map(len, tables)) == [4, 2, 8, 10, 4, 5, 6, 4, 2, 5, 3, 4, 3, 5, 4, 5]


@lru_cache(None)
def records(name):
    return list(read(name))


def row(name, **kw):
    candidates = [r for r in records(name) if all(r[f] == v for f, v in kw.items())]
    assert len(candidates) == 1, (name, kw, len(candidates))
    return candidates[0]


def fields(r, cols):
    return [r[col] for col in cols.split()]


checked = 0
failures = []


def check_numbers(words, values):
    """Allow half a unit in the last displayed place, and require exact counts."""
    global checked
    tokens = re.findall(r"-?(?:\d*\.\d+|\d+)", " ".join(words).replace("−", "-"))
    assert len(tokens) == len(values), (tokens, values, words)
    for w, v in zip(tokens, values):
        tol = 0.50001 * 10 ** -len(w.split(".")[1]) if "." in w else 1e-8
        if not math.isfinite(v) or abs(float(w) - v) > tol:
            failures.append((words, w, v))
        checked += 1


# Section 3. Population references and acceptance limits.
for t in tables[2]:
    r = row("lineage_reference", m=float(t[0]))
    check_numbers(t[1:], fields(r, "tau_3 ks_s3 alp_2 ks_d2 alp_w gam_2_30 gam_5_100"))
for t in tables[3]:
    p = [float(x) for x in re.findall(r"\d+\.\d+", t[0])]
    r = row(
        "sensitivity",
        basis="common",
        half_tau=p[0],
        half_alpha=p[1],
        half_gamma=p[2],
        KS_lt=float(t[1].strip("*")),
    )
    check_numbers(t[2:], fields(r, "lineage raw core"))

# Sections 4.1–4.3. All three neighboring old seeds, means, SDs, widths and supports.
for t in tables[4]:
    pt = t[0]
    replay = sorted({r["seed"] for r in records("replay") if r["label"].startswith(pt + "_")})
    fresh = sorted(
        {r["seed"] for r in records("centers") if r["point"] == pt and r["cohort"] == "fresh"}
    )
    assert len(fresh) == 5 and fresh == list(range(int(fresh[0]), int(fresh[0]) + 5))
    assert replay == (list(range(777000, 777005)) if pt == "A" else [replay[0]])
    check_numbers(t[1:5], POINTS[pt])
    check_numbers(
        t[5:], ([replay[0], replay[-1]] if len(replay) > 1 else replay) + [fresh[0], fresh[-1]]
    )
for t in tables[5]:
    pt, co = t[0].split()
    r = row("widths", point=pt, cohort={"reviewer": "review", "fresh": "fresh"}[co], mult=1)
    check_numbers(
        t[1:],
        fields(
            r,
            "iei_mean tau_3 tau_3_sd alp_2 alp_2_sd gam_2_30 gam_2_30_sd ks_s3 ks_d2 tau_w alp_w pair win_pair strict cal",
        ),
    )
for t in tables[6]:
    vals = []
    for b in (0.8, 0.9, 1, 1.1, 1.2):
        r = row("widths", point=t[0], cohort="fresh", mult=b)
        vals.extend(fields(r, "tau_3 alp_2" if t[1].startswith("Lower") else "tau_w alp_w"))
    check_numbers(t[2:], vals)
for t in tables[7]:

    def window(s, d):
        return row("windows", point=t[0], cohort="fresh", mult=1, s_lo=3, s_hi=s, d_lo=2, d_hi=d)

    r = row("window_stability", point=t[0], cohort="fresh", s_lo=3, s_hi=500, d_lo=2, d_hi=30)
    vals = [window(s, 30)["tau"] for s in (50, 100, 200, 500)] + [
        window(50, 30)["alpha"],
        window(200, 60)["alpha"],
        r["wide"],
        window(500, 30)["n"],
    ]
    check_numbers(t[1:], vals)

# Section 4.4. Nearby points and unanimous passes across the grid.
for t in tables[9]:
    p = dict(cohort="fresh", rho=1.3, z=2.85, m=float(t[0]), h=0.5)
    r = row("cells", mult=1, **p)
    s = row("stability", **p)
    check_numbers(
        t[1:], fields(r, "tau_3 alp_2 tau_w alp_w strict n cal n") + fields(s, "near_pair near_n")
    )
for t in tables[10]:
    vals = []
    for m, z in [(0.998, 2.5), (0.999, 2.4), (0.999, 2.5), (0.999, 2.6), (0.9995, 2.5)]:
        r = row("cells", mult=1, cohort="fresh", rho=1.5, z=z, m=m, h=float(t[0]))
        vals.extend(fields(r, "tau_w alp_w"))
    check_numbers(t[1:], vals)
settings = [r for r in records("stability") if r["cohort"] == "fresh"]
record = json.loads((ROOT / "result.json").read_text())["measurement"]["unanimous_fresh_settings"]
assert len(settings) == record["denominator"]
assert [list(w) for w in BANDS.values()] == record["bands_in_IEIs"]
for t, (g, band), summary in zip(tables[11], BANDS.items(), record["rows"], strict=True):
    u = {f: sum(r[g + "_" + f] == r["mean_n"] for r in settings) for f in FLAGS}
    joint = sum(r[g + "_pair"] == r[g + "_win_pair"] == r["mean_n"] for r in settings)
    vals = [u["pair"], u["win_pair"], joint, u["strict"], u["cal"]]
    check_numbers(t[1:], vals)
    assert [len(band)] + vals == summary

# Sections 4.5–4.6. Additional records and nested prefixes.
report = json.loads((DATA / "revision_results.json").read_text())
for t in tables[12]:
    h = float(t[0])
    mid = row("validation_summary", h=h, z=2.85)
    p = report["replication"]["all_seven_and_five"][str(h)]
    vals = (
        fields(mid, "tau_3 alp_2 tau_w alp_w")
        + [r["joint"] for r in records("validation_summary") if r["h"] == h]
        + [p["joint"], 5, p["strict"], 5, p["cal"], 5]
    )
    check_numbers(t[1:], vals)
for t in tables[13]:
    r = row(
        "length_summary",
        point="A",
        cohort="fresh",
        n_steps=int(t[0].split()[0]) * 1000000,
        mult=1,
        mode="rounded",
    )
    check_numbers(
        t[1:],
        [r["gamma_n_min"]]
        + ([r["gamma_n_max"]] if "–" in t[1] else [])
        + fields(r, "tau_3 alp_2 gam_2_30 ks_s3 ks_d2 strict"),
    )

# Section 5.1. Common-support controls, observed fits and renewal calculation.
sources = [
    ("control_fits", "true_lin_poisson_m0.9990"),
    ("control_fits", "raw_m0.9990_h0.0050_dt1"),
    ("summary", "r1_th0.0_m0.999"),
    ("summary", "r1_th10.5_m0.999"),
]
for t, (source, label) in zip(tables[14], sources, strict=True):
    r = row(source, label=label)
    check_numbers(t[1:], fields(r, "dt_bins tau_3 alp_2 gam_2_30"))
for t in tables[15]:
    r = row("renewal_reference", m=0.9995, h=float(t[0]))
    area = row("summary", label=f"zex_poisson_m0.9995_h{float(t[0]):.3f}")["tau_w"]
    check_numbers(t[1:4], [area] + fields(r, "alpha_sim alpha_20_400"))
    k = r["kappa_critical"]
    if k != 1:
        check_numbers(t[4:], [1 + abs(1 - k)])
    else:
        assert t[4] == "—"
print(f"Checked {checked} numerical entries in solution.md with {len(failures)} discrepancies.")
for bad in failures:
    print(bad)
assert not failures
