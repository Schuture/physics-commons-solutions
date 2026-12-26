#!/usr/bin/env python3
"""Recompute the comparisons in PC-003901 from the archived component summaries.

Uses the Python standard library. No re-equilibration, resampling or fitting is
involved. The decomposition table is used for cross-checks, never as the source
for the endpoint arithmetic.
"""

import argparse
import json
import math
from pathlib import Path
from statistics import mean, stdev

DATA = Path(__file__).with_name("rfot_ups_data.json")
HOT, COLD = "0.2", "0.07"


def check(name, computed, saved, tolerance=1e-10):
    if not math.isclose(computed, saved, abs_tol=tolerance, rel_tol=0):
        raise ValueError(f"{name}: computed {computed!r}, saved {saved!r}")


def overlap_span(pt):
    """Finite-field contrast from the two endpoint means, pooled over references."""
    p = pt["pooled"]
    jump = p["Q_asym_hi"] - p["Q_asym_lo"]
    check("pooled overlap span", jump, p["dQ_asym"])
    return jump


def profile_radius(pt):
    """Re-integrate the saved profile, including the positive-part convention."""
    r = pt["radial"]["r"]
    q = pt["radial"]["dq_r"]
    dr, radius = pt["meta"]["dr"], pt["meta"]["R"]
    inner = [value for x, value in zip(r, q) if x < 0.6 * radius]
    plateau = sum(inner) / len(inner)
    check("profile core", plateau, pt["radial"]["q_in_plateau"])
    integral = sum(max(value, 0.0) * x for x, value in zip(r, q))
    effective = math.sqrt(2.0 * dr * integral / plateau)
    check("integral radius", effective, pt["radial"]["R_eff_int"])
    far = [value for x, value in zip(r, q) if radius + 2.5 <= x <= radius + 4]
    check("far contrast", sum(far) / len(far), pt["radial"]["far_dq_mean"])
    return effective


def cavity(data, t):
    p2, p4 = (data["cav_N576"][f"T{t}_R{r}"] for r in (2, 4))
    bulk = data["bulk_L8"][t]
    for p in (p2, p4, bulk):
        check("reference SE", p["per_cfg_eps_std"] / math.sqrt(p["M"]), p["per_cfg_eps_se"])
        q = p["pooled"]
        check("peak split", q["Q_hi"] - q["Q_lo"], q["dQ"])
        check("temperature", float(t), p["meta"]["T"])
        check("references", p["M"], p["meta"]["M"])
    e2, e4, eb = (p["per_cfg_eps_mean"] for p in (p2, p4, bulk))
    s2, s4, sb = (p["per_cfg_eps_se"] for p in (p2, p4, bulk))
    q2, q4, qb = map(overlap_span, (p2, p4, bulk))
    profile_radius(p2)
    r_int = profile_radius(p4)
    r_fit = p4["radial"]["R_eff_tanh"]
    radius = p4["meta"]["R"]

    def geometry(r):
        return (radius**2 * e4 * q4 - r**2 * eb * qb) / (2 * r)

    # The reference sets differ between radii. The second SE treats q2, q4
    # as fixed multipliers, as in analyze_all.py. The two answers are correlated.
    row = {
        "Ups_GTB_pc": 2 * (e2 - e4),
        "Ups_GTB_pc_se": 2 * math.hypot(s2, s4),
        "Ups_GTB_dQasym_pc": 2 * (e2 * q2 - e4 * q4),
        "Ups_GTB_dQasym_pc_se": 2 * math.hypot(s2 * q2, s4 * q4),
        "Ups_GTB_dQbr_pc": 2 * (e2 * p2["pooled"]["dQ"] - e4 * p4["pooled"]["dQ"]),
        "Ups_GTB_pool": 2 * (p2["pooled"]["eps_star"] - p4["pooled"]["eps_star"]),
        "Ups_app_R4": radius * (e4 - eb) / 2,
        "Ups_app_R4_se": radius * math.hypot(s4, sb) / 2,
        "Ups_geom_dQasym_R4": geometry(r_int),
        "Ups_geom_tanh_dQasym_R4": geometry(r_fit),
    }
    for key, value in row.items():
        check(f"{t}, {key}", value, data["decomposition"][t][key])
    for key in ("Ups_GTB_pc", "Ups_GTB_dQasym_pc", "Ups_app_R4", "Ups_geom_dQasym_R4"):
        row[key + "_over_T"] = row[key] / float(t)
    return row


def inherent(data, size, t):
    sample = data[f"is_N{size}"][t]
    result = {}
    for k, entry in sample["by_R"].items():
        perimeter = 2 * math.pi * float(k)
        check("accepted pairs", entry["n"], sample["meta"]["n_pairs"])
        y = entry["dE_IS_mean"] / perimeter
        se = entry["dE_IS_std"] / math.sqrt(entry["n"]) / perimeter
        check("IS energy", y, entry["Y_IS_over_2piR"])
        check("IS pair SE", se, entry["dE_IS_se"] / perimeter)
        # Raw JSONL energies were separately rounded before averaging.
        check("crossing pairs", entry["dE_IS_mean"] + entry["Ecross_mean"],
              entry["Es_Cam_mean"], 1e-5)
        result[k] = {"IS": y, "IS_se": se, "IS_over_T": y / float(t),
                     "cross": entry["Ecross_mean"] / perimeter,
                     "surface": entry["Es_Cam_mean"] / perimeter}
        if size == 576:
            h = data["hess_N576"][t][k]
            energy, vib = h["dE_IS_mean"], h["dF_vib_mean"]
            check("harmonic pair count", h["n"], 12)
            check("vibrational term", vib, -float(t) * h["dS_vib_mean"])
            check("harmonic sum", energy + vib, h["dF_harm_mean"])
            yh = (energy + vib) / perimeter
            result[k].update(subset=energy / perimeter, vib=vib / perimeter,
                             harm=yh, harm_over_T=yh / float(t))
            dec = data["decomposition"][t]
            check("IS decomposition", y, dec[f"IS_Y_R{k}"])
            check("IS SE decomposition", se, dec[f"IS_Y_R{k}_se"])
            if f"Ups_harm_R{k}" in dec:
                check("harmonic decomposition", yh, dec[f"Ups_harm_R{k}"])
    return result


def compute(data):
    rows = {t: cavity(data, t) for t in (HOT, "0.115", COLD)}
    changes = {}
    for key in ("Ups_GTB_pc", "Ups_GTB_dQasym_pc"):
        diff = rows[COLD][key] - rows[HOT][key]
        se = math.hypot(rows[COLD][key + "_se"], rows[HOT][key + "_se"])
        changes[key] = {"cold_minus_warm": diff, "se": se, "one_se_range": [diff - se, diff + se]}
    out = {"cavity": rows, "changes": changes}
    for size in (576, 1024):
        group = f"is_N{size}"
        out[group] = {t: inherent(data, size, t) for t in sorted(data[group], key=float, reverse=True)}
    return out


def check_grid(data):
    """Check the original printed per-reference values separately from the main data.

    For an interior grid maximum the parabolic refinement is at most half a
    grid step, h/2. Hence the mean shifts by at most h/2. A sample SE equals
    the norm of the centered vector divided by sqrt(M*(M-1)). Centering
    cannot increase the norm, so the SE shifts by at most h/(2*sqrt(M-1)).
    This is a consistency test only. It never replaces the archived means.
    """
    printed = json.loads(DATA.with_name("cavity_grid.json").read_text())
    out = {}
    if set(printed) != set(data["cav_N576"]):
        raise ValueError("Expected the six archived cavity runs")
    for k, values in printed.items():
        p = data["cav_N576"][k]
        check(k + " count", len(values), p["M"])
        fields = p["meta"]["eps"]
        h = (fields[-1] - fields[0]) / 400
        indices = [round((x - fields[0]) / h) for x in values]
        grid = [fields[0] + i * h for i in indices]
        if any(i < 0 or i > 400 for i in indices):
            raise ValueError(f"Grid peak out of range in {k}")
        for x, g in zip(values, grid):
            check(k + " rounding", x, g, 0.00005 + 1e-14)
        m = len(values)
        avg, se = mean(grid), stdev(grid) / math.sqrt(m)
        check(k + " mean refinement", avg, p["per_cfg_eps_mean"], h / 2 + 1e-14)
        check(k + " SE refinement", se, p["per_cfg_eps_se"], h / (2 * math.sqrt(m - 1)) + 1e-14)
        out[k] = dict(step=h, grid_mean=avg, grid_se=se,
                      lower_edge_count=indices.count(0), upper_edge_count=indices.count(400))
    return out


def display(result):
    print("Cavity estimates and nominal SEs (rescaled SE holds overlap factors fixed)")
    print("T      raw +/- SE          rescaled +/- SE       raw/T    rescaled/T   app4/T   geom4/T")
    for t, r in result["cavity"].items():
        print(f"{float(t):.3f}  {r['Ups_GTB_pc']:.5f} +/- {r['Ups_GTB_pc_se']:.5f}"
              f"   {r['Ups_GTB_dQasym_pc']: .5f} +/- {r['Ups_GTB_dQasym_pc_se']:.5f}"
              f"   {r['Ups_GTB_pc_over_T']:7.3f}   {r['Ups_GTB_dQasym_pc_over_T']:9.3f}"
              f"   {r['Ups_app_R4_over_T']:7.3f}   {r['Ups_geom_dQasym_R4_over_T']:7.3f}")
    print("T=0.070 minus T=0.200, combining endpoint SEs in quadrature")
    for key, change in result["changes"].items():
        lo, hi = change["one_se_range"]
        print(f"{key:20s} {change['cold_minus_warm']:+.6f} +/- {change['se']:.6f}"
              f"   one SE range [{lo:+.6f}, {hi:+.6f}]")
    print("N=576, R=8, nominal pair SE on IS only")
    print("T      IS +/- SE           subset IS   vib       harmonic   IS/T   harmonic/T")
    for t, by_radius in result["is_N576"].items():
        r = by_radius["8"]
        print(f"{float(t):.3f}  {r['IS']:.5f} +/- {r['IS_se']:.5f}   {r['subset']:.5f}"
              f"     {r['vib']:.5f}   {r['harm']:.5f}    {r['IS_over_T']:.3f}   {r['harm_over_T']:.3f}")
    print("N=1024, T=0.070")
    for k, r in result["is_N1024"][COLD].items():
        print(f"R={k:>2s}   {r['IS']:.5f} +/- {r['IS_se']:.5f}")
    print("Component checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA, help="processed dataset")
    parser.add_argument("--json", action="store_true", help="print unrounded results as JSON")
    parser.add_argument("--grid", action="store_true", help="check printed peak locations for the archive")
    args = parser.parse_args()
    data = json.loads(args.data.read_text())
    results = compute(data)
    if args.grid:
        results["printed_grid_check"] = check_grid(data)
    if args.json:
        print(json.dumps(results, indent=2, allow_nan=False))
    else:
        display(results)
        if args.grid:
            print("Printed grid peaks before interpolation (separate consistency check)")
            for key, row in results["printed_grid_check"].items():
                print(f"{key:12s} {row['grid_mean']:.5f} +/- {row['grid_se']:.5f}"
                      f"   edge counts (lo, hi) = ({row['lower_edge_count']}, {row['upper_edge_count']})")
