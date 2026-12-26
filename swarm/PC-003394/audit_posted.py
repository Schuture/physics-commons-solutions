"""Optional provenance check against the data directory of the posting.

Usage: python3 audit_posted.py DIRECTORY_WITH_ORIGINAL_JSON
Only compares to already-computed controls. Nothing here is used as an
input to the thermal map, profile, integral or threshold calculations.
"""

import argparse
import json
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
KEYS = ("M_S", "a2", "b4", "mu_4d_factor", "T_n")
PRESCRIPTIONS = {
    "W_LO": "LO",
    "W_NLO_k1": "Z1",
    "W_NLO_k1e2": "Z1e-2",
    "W_NLO_k1e4": "Z1e-4",
    "W_NLO_htl_k1": "HTL",
}


def key(row):
    return tuple(row[k] for k in KEYS)


def collect(data, table):
    """Include scale-only sub-rows which inherit the four-dimensional couplings."""
    if isinstance(data, list):
        for item in data:
            collect(item, table)
    elif isinstance(data, dict):
        if "W_LO" in data and all(k in data for k in KEYS):
            table[key(data)] = data
            for child in data.get("scale_var", []):
                if "W_LO" in child:
                    t = key(data)[:3] + (child["mu_4d_over_T"], child["T_n"])
                    table.setdefault(t, child)
        for child in data.values():
            collect(child, table)


def audit(original):
    posted = {}
    for stem in ("followup_scans", "physics_scans"):
        collect(json.loads((original / (stem + ".json")).read_text()), posted)
    controls = json.loads((DATA / "controls.json").read_text())["posted_Tn"]
    if {key(r) for r in controls} != set(posted) or len(controls) != len(posted):
        raise ValueError("posted control histories differ")
    grid = json.loads((DATA / "posted_grid.json").read_text())["posted_Tn"]
    extras = {key(r): r for r in grid}
    errors, zero, const = [], [], []
    for r in controls:
        source = posted[key(r)]
        if "W_LO_s0" in source:
            zero.append(abs(r["W_28_replay"]["LO"] / source["W_LO_s0"] - 1))
        if "W_const_eta_LO" in source:
            estimate = extras[key(r)]["constant_eta"]["W_28"]
            const.append(abs(estimate / source["W_const_eta_LO"] - 1))
        for old, new in PRESCRIPTIONS.items():
            if old in source:
                errors.append(abs(r["W_28_replay"][new] / source[old] - 1))
    if (
        len(errors) != 46
        or len(zero) != 8
        or len(const) != 8
        or max(errors + zero + const) > 1.0e-6
    ):
        raise ValueError("legacy replay changed")
    # Include the additional non-unit targets in the archived JSON.
    old = json.loads((original / "followup_scans.json").read_text())[
        "followup_1b_fine"
    ]["F2_thresholds"]
    th = json.loads((DATA / "thresholds.json").read_text())
    roots = th["F2"] + th["other_tolerances_F2"]
    for target_name in old:
        rate, target = target_name.rsplit("_W", 1)
        if not any(
            abs(r["W"][PRESCRIPTIONS[rate]] / float(target) - 1.0) < 1.0e-6
            for r in roots
        ):
            raise ValueError("missing updated target " + target_name)
    print(f"{len(old)} archived targets represented, including equivalent Z scalings")
    print(f"{len(posted)} distinct histories, {len(errors)} archived integrals")
    print(f"Maximum relative difference in 28-point replay {max(errors):.6g}")
    print(
        f"Also checked {len(zero)} s=0 controls and {len(const)} constant-eta approximations."
    )
    print(
        f"Maximum relative differences {max(zero):.6g} and {max(const):.6g}, respectively."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    audit(parser.parse_args().directory)
