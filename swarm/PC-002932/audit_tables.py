"""Check the numbers in the Markdown tables at their displayed precision.

This checks transcription. The archive audit in audit_results.py performs
a separate check on the data, including errors, SEMs and BP diagnostics.
"""
from decimal import Decimal
import json
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent


def read(filename):
    return json.loads((HERE / filename).read_text())


def tables():
    text = (HERE / "solution.md").read_text()
    for block in re.findall(r"^(?:\|[^\n]+\|\n){3,}", text, re.MULTILINE):
        head, _, *rows = block.splitlines()
        cells = [[x.strip() for x in row.strip("|").split("|")] for row in rows]
        if any(len(row) != head.count("|")-1 for row in cells):
            raise ValueError(f"Column count in {head}")
        yield cells


def verify():
    p1 = read("p1_results.json")["blocks"]
    p2 = read("p2bc_results.json")["blocks"]
    p3 = read("p3_results.json")["blocks"]
    p2a = read("p2a_parsed.json")
    girth = read("girth_check.json")["groups"]
    rows = list(tables())
    if list(map(len, rows)) != [3, 4, 10, 8, 4, 8, 16, 4, 4]:
        raise ValueError("Unexpected table layout")
    dt, caps, ensembles, groups, damped, c1, loops, k55, cylinder = rows
    count = 0

    def number(s, value):
        nonlocal count
        printed = Decimal(s.replace("−", "-"))
        place = Decimal(10) ** printed.as_tuple().exponent
        if abs(printed - Decimal(str(value))) > place / 2:
            raise ValueError(f"Printed {s}, expected {value}")
        count += 1

    def stats(s, d):
        m, se = s.split(" ± ")
        number(m, d["mean"])
        number(se, d["sem"])

    def cell(block, name, chi, law):
        name = "K66" if name == "$K_{6,6}$" else name.strip("`")
        if name.startswith("RRG"):
            block = {"c1": "controls", "loops": "loop_controls"}[block]
        match, = [c for c in p2[block] if c["graph"] == name and c["chi"] == int(chi)
                  and c["ensemble"] == law]
        return match

    for row, graph in zip(dt, ["cyl4x4", "rrg16_g4", "K44"]):
        d = p3["trotter_dt"][graph]["bimodal"]
        number(row[1], d["kry_002_vs_001"])
        for s, r in zip(row[2:], d["rows"], strict=True):
            number(s, r["eps_vs_krylov"])

    for row in caps:
        graph = "cyl4x4" if "cylinder" in row[0] else "rrg16_g4"
        d = p3["chi_conv"][graph][row[1]+".0"]["bimodal"]
        for chi, s in zip(("2", "4", "8", "12", "16"), row[2:], strict=True):
            if s == "—" and chi not in d:
                continue
            number(s, d[chi]["eps_c1"]["mean"])

    laws = ("unif_128", "bimodal", "unif_matched", "gauss_matched")
    for row in ensembles:
        if "quadratic" in row[0]:
            source = p1["quad_cyl3x4"]
        elif "Cubic" in row[0]:
            source = p1["rrg16_g4"]["data"]
        elif "3\\times4" in row[0]:
            source = p1["cyl3x4"]["data"]
        else:
            source = p3["cyl4x4"]
        for s, law in zip(row[3:], laws, strict=True):
            if s == "—" and law not in source:
                continue
            d = source[law][row[2]+".0"]["eps_c1"]
            if d["n"] != int(row[1]):
                raise ValueError("Coupling sample count")
            stats(s, d)

    law_id = {"Bimodal": "bimodal", "Gaussian": "gauss_matched"}
    for row in groups:
        d = p2a[law_id[row[0]]][row[1]]
        for s, t in zip(row[2:], ("2.0", "4.0", "6.0", "8.0"), strict=True):
            edge, all_pairs = s.rstrip(")").split(" (")
            number(edge, d[t]["eps_edge_mean"])
            number(all_pairs, d[t]["eps_c1_mean"])

    for g, edge, all_pairs in damped:
        d = girth[g]["damped"]
        stats(edge, d["eps_edge"])
        stats(all_pairs, d["eps_c1"])

    for graph, chi, first, avg, residual, change in c1:
        d = cell("c1", graph, chi, "bimodal")
        number(first, d["raw"][0]["eps_c1"])
        stats(avg, d["eps_c1"])
        number(residual, d["max_residual"])
        number(change, max(r["evolution"]["max_bp_diff"] for r in d["raw"]))

    for law, graph, chi, e0, e4, diff in loops:
        d = cell("loops", graph, chi, law_id[law])
        stats(e0, d["eps_l0"])
        stats(e4, d["eps_l4"])
        stats(diff, d["delta"])

    fields = ("seed", "eps_l0", "eps_l4", "delta", "max_iterations",
              "max_last_change", "max_residual")
    for row, r in zip(k55, p2["k55"][0]["raw"], strict=True):
        for s, key in zip(row[:-1], fields, strict=True):
            number(s, r[key])
        number(row[-1], r["superseded_45_steps"]["max_last_change"])

    fields = ("eps_evo", "eps_read_c1", "eps_read_l0", "eps_read_l4")
    for row in cylinder:
        d = p1["cyl3x4"]["data"]["bimodal"][row[0]+".0"]
        for s, key in zip(row[1:], fields, strict=True):
            number(s, d[key]["mean"])
    print(f"Verified {count} numerical entries in {len(rows)} solution tables.")


if __name__ == "__main__":
    verify()
