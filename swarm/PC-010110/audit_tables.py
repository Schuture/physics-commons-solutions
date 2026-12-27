#!/usr/bin/env python3
"""Check the printed numerical rows against the archived JSON, including rounding.

Run this on the supplied records. Tiny differences in eigensolver roundoff
and clipped matrix logarithms can shift the last printed digits after a rerun
on a different system. For physical tolerances use verify.py.
"""

import json
import re
from pathlib import Path
from decimal import Decimal

root = Path(__file__).resolve().parent


def read(filename):
    return json.loads((root / filename).read_text())


def tables(filename):
    result = []
    for table in re.findall(r"(?:^\|.*\|[ \t]*(?:\n|$))+", (root / filename).read_text(), re.MULTILINE):
        lines = table.splitlines()
        if len(lines) < 3:
            continue
        count = len(lines[0].split("|"))
        if any(len(line.split("|")) != count for line in lines):
            raise ValueError("Unbalanced table")
        result.append([[s.strip() for s in ln.split("|")[1:-1]] for ln in lines[2:]])
    return result


def main():
    num = read("results_data.json")
    a, b, c, d = (
        num[key] for key in ["exp1_1d_lapse", "exp2_mobius_1d", "exp3_2d_scalar", "exp4_2602_and_mass"]
    )
    ref = read("refinements_data.json")
    matched = read("matched_data.json")
    sl = read("slicing_data.json")
    N = tables("numerics.md")
    _, S, L = tables("solution.md")
    n_total = 0
    n_rows = 0
    fails = []

    def check(tab, expected, key):
        nonlocal n_total, n_rows
        if len(tab) != len(expected):
            raise ValueError(f"Wrong number of rows in {key}")
        for i, (line, values) in enumerate(zip(tab, expected, strict=True)):
            n_rows += 1
            if len(line) != len(values):
                raise ValueError(f"Column mismatch in {key}")
            for j, (cell, x) in enumerate(zip(line, values, strict=True)):
                n_total += 1
                cell = cell.replace("−", "-").replace("$", "")
                if x is None:
                    if cell != "—":
                        fails.append((key, i, j, cell, "—"))
                elif isinstance(x, str):
                    if cell != x:
                        fails.append((key, i, j, cell, x))
                else:
                    cell = re.sub(r"\\times10\^\{(-?\d+)\}", r"e\1", cell)
                    prec = Decimal(cell).as_tuple().exponent
                    if abs(float(cell) - x) > 0.500001 * 10**prec:
                        fails.append((key, i, j, cell, x))
        print("Audited", key, len(tab), "rows")

    def extract(r, keys):
        return [r[k] for k in keys.split()]

    check(
        S,
        [
            [row["step"], row["g_XX"], row["abs_error"], alt["g_tauX"]]
            for row, alt in zip(sl["center"][-3:], sl["off_center"][-3:], strict=True)
        ],
        "synchronous",
    )
    records = []
    for run in matched["runs"]:
        f, m = run["flat"], run["deformed"]
        records.append(
            [
                run["L"],
                f["width_initial_rad"],
                m["width_final_rad"],
                f["initial_angular_speed"],
                m["initial_angular_speed"],
                f["final_angle_rad"],
                m["final_angle_rad"],
                m["abs_endpoint_gap_from_product_rad"],
            ]
        )
    check(L[:-1], records, "matched")
    check(
        N[0],
        [
            extract(
                r,
                "L m0_Lc dirac_max_dC dirac_hMI_ratio_r4_6 dirac_abs_dS dirac_K_cut_ratio scalar_max_dGphi scalar_hMI_ratio_r4_6",
            )
            for r in a["table_1a_semiclassical"]
        ],
        "1A",
    )
    check(
        N[1],
        [
            extract(r, "N_lat m0_a dirac_hMI_ratio dirac_dS scalar_rel_dGp_r1p5 scalar_hMI_ratio")
            for r in a["table_1b_continuum"]
        ],
        "1B",
    )
    check(
        N[2],
        [
            [label]
            + extract(
                r,
                "L initial_centroid_velocity final_x_wp_minus_xc_over_Lc final_x_lat_minus_xc_over_Lc final_x_matched_product_minus_xc_over_Lc max_err_vs_lat_ray_over_Lc max_err_vs_cont_geo_over_Lc max_err_vs_matched_product_over_Lc",
            )
            for k, label in [("wavepacket_bound", "Bound"), ("wavepacket_travel", "Traveling")]
            for r in a[k].values()
        ],
        "1C",
    )
    check(
        N[3],
        [
            extract(r, "eps max_err_exact_lattice_formula max_rel_err_continuum_lowk")
            for r in a["scalar_pert_check"]
        ],
        "1D",
    )
    check(
        N[4],
        [
            extract(r, "L BC beta v_max_over_v_min comm_norm max_dC max_dI abs_dS max_dK_near_cut")
            for r in b["state_invariance"]
        ],
        "2A",
    )
    check(
        N[5],
        [
            extract(
                r,
                "beta L max_err_wp_vs_mobius_rad max_err_wp_vs_product_rad dS_opposite_half ode_vs_closed_err",
            )
            for r in b["wavepacket"].values()
        ],
        "2B",
    )
    check(
        N[6],
        [
            extract(
                r,
                "L continuum_packet_endpoint_rad endpoint_lattice_minus_continuum_packet_rad endpoint_continuum_packet_minus_point_ray_rad",
            )
            + [r["final_angle_rad"] - r["ray_at_end_rad"]]
            for r in (row["deformed"] for row in matched["runs"])
        ],
        "2C",
    )
    titles = {
        "lapse_only": "Lapse only",
        "spatial_only": "Spatial only",
        "schwarzschild_iso": "Smoothed",
        "schwarzschild_iso_b2": "Smoothed",
    }
    check(
        N[7],
        [
            [titles[k]]
            + extract(
                r, "N m0_Lc m0_a mi_ratio phi_ratio Om_lat_estimate_avg Om_true_avg opt_Om_over_N_avg"
            )
            for k, rows in ref["mi_2d"].items()
            for r in rows
        ],
        "3A",
    )
    rec = [
        [titles[k]]
        + extract(r, "b N m0 k0")
        + [0.30 if r["b"] == 1.2 else 0.26]
        + extract(r, "k0_a dtheta_wp dtheta_wp_traj dtheta_lat_ray dtheta_cont_geo dtheta_product")
        for k, rows in c["lensing"].items()
        for r in rows
    ]
    rec += [
        [titles[k]] + extract(r, "b N m0 k0 sig k0_a wp wp_traj lat cont product")
        for k, rows in ref["lensing_2d"].items()
        for r in rows
    ]
    check(N[8], rec, "3B")
    check(
        N[9],
        [
            extract(r, "L local_ccm_mid_over_edge macro_d_MI_over_path C_ratio_cft C_ratio_flat")
            for r in d["xx_bump"]
        ],
        "4A bump",
    )
    rec = []
    for r in d["xx_rindler_2602"]:
        wp = d["xx_rindler_wp"].get("N" + str(r["N"]))
        rec.append(
            extract(r, "N true_optical_ratio_hrz_over_mid local_CCM_ratio_hrz_over_mid")
            + (
                extract(wp, "final_x_wp_over_N final_x_geo_over_N final_x_constant_speed_over_N")
                if wp
                else [None] * 3
            )
        )
    check(N[10], rec, "4A Rindler")
    rec = []
    for r in ref["mass_barrier"]:
        wp = d["mass_barrier"].get("L" + str(r["L"]))
        rec.append(
            [r["L"]]
            + extract(r["ccm_ratios"], "r6_8 r8_10 r10_12")
            + (extract(wp, "x_max_wp_over_Lc x_fin_wp_over_Lc") if wp else [None] * 2)
        )
    check(N[11], rec, "4B")
    print(n_rows, "rows", n_total, "cells", len(fails), "discrepancies")
    for f in fails:
        print(f)
    if fails:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
