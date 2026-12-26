#!/usr/bin/env python3
"""Verify the five numerical tables in solution.md against the distributed CSVs."""
from decimal import Decimal, ROUND_HALF_UP
from itertools import groupby
from audit_rates import ROOT, PRIMARY, BONDS, compute, definition, key, read_csv, require

DATA = ROOT / "data"
IS = ("IS", "isa=0.25_R=2.50_K=1", 20.)
CELL = ("CELL", "a=0.30_lc=2.0_Kh=2_Kc=1", 10.)
ALT = ("CR", "a=0.30_R=2.50_K=1_b=1_wp=2", 4.)

def show(value, places=2):
    if value is None or value == "":
        return "—"
    step = Decimal(1).scaleb(-places)
    return str(Decimal(value).quantize(step, rounding=ROUND_HALF_UP))

def estimate(row, col="R_plus", places=2):
    return f'{show(row[col], places)} ({show(row[col+"_se"], places)})'

def sci(value):
    return f"{float(value):.2e}".replace("e-0", "e−")

def match(actual, expected):
    require(actual == expected, f"Table differs from CSV:\n{actual}\nexpected:\n{expected}")

def check():
    text = (ROOT / "solution.md").read_text(encoding="utf-8")
    tables = []
    for is_table, block in groupby(text.splitlines(), lambda s: s.startswith("|")):
        if is_table:
            tables.append([[a.strip() for a in line[1:-1].split("|")] for line in list(block)[2:]])
    primary, alternatives, off, selection, stress = tables
    rates = read_csv(DATA / "main_rates.csv")
    diagnostics = compute(DATA)
    raw = {key(r): r for r in rates}
    diag = {key(r): r for r in diagnostics}
    require(len(primary) == sum(definition(r) == PRIMARY for r in rates), "Missing primary row")
    for row in primary:
        r = raw[(*PRIMARY, float(row[0]), 1000)]
        match(row, [show(r["T"], 3), r["ns"], r["b_unf"], r["b_fac"], sci(r["kp_unf"]),
                    sci(r["kp_fac"]), estimate(r), show(r["fp_unf"], 3), show(r["p0_unf"], 3)])
    for row in alternatives:
        expected = [row[0]]
        for spec in ALT, IS, BONDS, CELL:
            r = raw[(*spec, float(row[0]), 1000)]
            expected.append(estimate(r) if int(r["b_fac"]) else "—")
        match(row, expected)
    for row in off:
        expected = [row[0]]
        for spec in PRIMARY, BONDS:
            r = diag.get((*spec, float(row[0]), 1000))
            if r is None:
                expected.extend(["—"] * 4)
                continue
            expected.extend(show(r[k], 3) for k in ("p_off_unf", "p_off_fac", "p_off"))
            expected.append(f"{r['d_unf']+r['d_fac']}/{r['n1']}")
        match(row, expected)
    kept = [r for r in diagnostics if r["keep"]]
    lowest, highest = (fn(kept, key=lambda r:float(r["R_minus_kept"])) for fn in (min, max))
    require(len(selection) == 4, "Missing switch-off examples")
    for row in selection:
        r, = [r for r in diagnostics if float(r["T"]) == float(row[2])
              and float(r["dtw"]) == float(row[3]) and raw[key(r)]["R_minus"] == row[-1]]
        if row[0] == "Excluded":
            require(not r["keep"], "Unexpected exclusion")
        else:
            require(r == {"Minimum retained":lowest,"Maximum retained":highest}[row[0]],
                    f"Wrong range endpoint: {row}")
        require(row[1].startswith(r["obs"] + ","), "Wrong observable in range table")
        fractions = [f"{r['d_'+x]}/{r['n1_'+x]}" for x in ("unf", "fac")]
        ratio = (r["d_fac"]/r["n1_fac"]) / (r["d_unf"]/r["n1_unf"])
        match(row[4:], [*fractions, f"{ratio:.4f}"])
    kicks = {float(r["T"]):r for r in read_csv(DATA / "kick_controls.csv")}
    for row in stress:
        r = kicks[float(row[0])]
        diff = "—"
        if int(r["ws_n_hop"]):
            signed = ("+" if float(r["ws_dtau_diff"]) > 0 else "") + show(r["ws_dtau_diff"], 5)
            diff = f"{signed} ({show(r['ws_dtau_se'], 5)})".replace("-", "−")
        match(row, [row[0], f"{show(r['raw_ratio'], 3)} ({show(r['raw_se'], 3)})",
                    f"{show(r['clean_dtau_ratio'], 3)} ({show(r['clean_se'], 3)})",
                    r["ws_n_hop"], diff])
    print(f"Verified {sum(map(len, tables))} data rows in {len(tables)} tables in solution.md.")

if __name__ == "__main__":
    check()
