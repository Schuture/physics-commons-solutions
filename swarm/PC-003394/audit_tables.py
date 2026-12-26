"""Check the printed precision of numerical entries in solution.md.

This optional check ties the nine hand-written numerical tables to their
source data. It checks rounding of the supplied values, not physical errors.
Run from any directory with Python 3. The generated comparison tables are
checked separately in verify.py.
"""

from decimal import Decimal
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT / "data" / (name + ".json")).read_text())


def fields(row, keys):
    return [row[k] for k in keys.split()]


def sources():
    """Yield the table headers and source columns in display order.

    None denotes a text label or an empty cell, not a numerical zero.
    """
    th = read("thresholds")
    main = th["F2"][0]
    old = read("controls")["posted_Tn"]
    variants = {r["name"]: r for r in read("variations")["variations"]}
    scan = read("bounce_check")
    central = read("central")["F2"]

    def variant(name):
        v = variants[name]
        return v["critical_215"], v["crossing"]

    def at_215(rows):
        (r,) = [
            r
            for r in rows
            if r["M_S"] == 215 and r.get("sample", "F2_fine") == "F2_fine"
        ]
        return r

    pairs = [
        (at_215(old), th["control_F2"][0]),
        variant("leading"),
        (at_215(scan), main),
        variant("Lambda3_half"),
        variant("Lambda3_double"),
    ]
    yield (
        "Mass prescription",
        [
            [None]
            + fields(a, "T_c vc_over_Tc")
            + fields(b, "M_S T_n vc_over_Tc vn_over_Tn")
            for a, b in pairs
        ],
    )

    tn = {r["M_S"]: r["T_n"] for r in central}
    yield (
        "minimum",
        [fields(r, "M_S T_c T_min B_min") + [tn.get(r["M_S"])] for r in scan],
    )

    fixed = [r for r in old if r["sample"] == "F2_fine"]

    def integral(r, key):
        return (r[key] if key in r else r["W_by_intervals"][key])["LO"]

    yield (
        "calculation",
        [
            [None] + [integral(r, k) for r in fixed]
            for k in ("W_28_replay", "32", "64", "128", "256", "512", "1024", "W_GL")
        ],
    )

    coords = "M_S T_c T_n vc_over_Tc vn_over_Tn"
    yield (
        "F2 $M_S$",
        [
            fields(r, coords + " S3D_Tn") + [r["W"]["LO"]]
            for r in sorted(central + [main], key=lambda r: r["M_S"])
        ],
    )

    yield (
        "Re-solved grid",
        [
            [None] + fields(r, "M_S T_n vc_over_Tc vn_over_Tn")
            for r in read("checks")["F2"]["roots"]
            if r["grid"] != 256
        ],
    )

    cases = {r["key"]: r for r in th["F2"]}
    yield (
        "F2 example",
        [
            [None] + fields(cases[k], coords)
            for k in ("LO", "Z1e-4", "Z1e-2", "Z1", "HTL")
        ],
    )

    d = read("singlet_loop")
    yield (
        "Background",
        [
            [None] + fields(r.get("det", r)["series"][-1]["sph"], "D kappa")
            for r in (d["posted_214.5"], d["posted_215.0"], d["control_F2"], d["F2"])
        ],
    )

    yield (
        "Input",
        [
            [None, r["T_n"], r["axes_at_Tn"]["dv_over_v"]]
            + fields(r, "dTc D_bubble_SS dTn")
            for r in (
                d["posted_214.5"]["response_at_resolved_root"],
                d["posted_215.0"]["response_at_resolved_root"],
                d["F2"]["linear_response"],
            )
        ],
    )

    reference = read("minimal_reference")["finite_GL"]
    yield (
        "Trajectory",
        [
            [None] + fields(reference, "x T_c T_n vc_over_Tc vn_over_Tn"),
            [None] + fields(main, "x_Tc T_c T_n vc_over_Tc vn_over_Tn"),
            [None] * 4
            + fields(
                reference["differences_F2_minus_minimal"], "vc_over_Tc vn_over_Tn"
            ),
        ],
    )


def audit():
    text = (ROOT / "solution.md").read_text()
    tables = re.findall(r"(?:^\|.*\n)+", text + "\n", re.M)
    count = 0
    for header, rows in sources():
        (table,) = [t for t in tables if header in t.splitlines()[0]]
        lines = table.splitlines()[2:]
        for line, values in zip(lines, rows, strict=True):
            cells = line.strip("|").split("|")
            for cell, value in zip(cells, values, strict=True):
                if value is None:
                    continue
                printed = cell.strip(" $").replace(r"\times10^{", "e").replace("}", "")
                dec = Decimal(printed)
                unit = Decimal(1).scaleb(dec.as_tuple().exponent)
                if abs(dec - Decimal(str(value))) > unit / 2:
                    raise ValueError(f"{header} printed {cell}, calculated {value}")
                count += 1
    print(f"Checked rounding for {count} numerical entries in solution.md.")


if __name__ == "__main__":
    audit()
