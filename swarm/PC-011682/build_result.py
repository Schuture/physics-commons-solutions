#!/usr/bin/env python3
"""Assemble the machine-readable claim from the recorded projections."""

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SETS = ("IC19", "IC24")
ORDERS = ("IH", "NH")


def read(name):
    return json.loads((ROOT / "data" / (name + ".json")).read_text())


def project(entry):
    out = {k: entry[k] for k in ("n", "dM_eV", "mu", "U2")}
    out["M_GeV"] = [r["M_GeV"] for r in entry["by_mass"] if r["n"]]
    return out


def envelope(row):
    return " to ".join(f"{x:.1e}".replace("e-0", "e-") for x in row["dM_eV"])


def write_reach():
    """Show gaps explicitly. Each contiguous group is a list of grid nodes."""
    import numpy as np

    with np.load(ROOT / "data" / "fisher_maps.npz", allow_pickle=False) as f:
        M = f["ship_M"]
        lu = f["ship_logU2"]
        ld = f["ship_logdM"]
        assert np.allclose(np.diff(ld), 0.25)
        entries = {}
        for o in ORDERS:
            cr, sm, sd = (f["ship_" + t + o] for t in ("", "sm_", "sd_"))
            accepted = (
                (cr <= 0.20)
                & (sm >= 3)
                & (sd >= 3)
                & (M[:, None, None] <= 1.5)
                & (lu[None, :, None] <= -7.0)
            )
            entries[o] = [accepted]
            for label in SETS:
                passing = np.zeros_like(accepted)
                for r in read("cells_" + label + "_" + o)["rows"]:
                    if r["pass_real"]:
                        passing[tuple(r["index"])] = True
                entries[o].append(passing)

    def describe(mask):
        ids = np.flatnonzero(mask)
        if not ids.size:
            return "—"
        groups = np.split(ids, 1 + np.flatnonzero(np.diff(ids) > 1))

        def node(k):
            return f"{10.0 ** ld[k]:.2e}".replace("e-0", "e-")

        def interval(g):
            return node(g[0]) if len(g) == 1 else node(g[0]) + " to " + node(g[-1])

        return ", ".join(interval(g) for g in groups) + f" ({len(ids)})"

    lines = [
        "# SHiP splitting reach by mass and mixing",
        "",
        "Each entry gives the first and last accepted **ΔM in eV** in a run of consecutive grid points. "
        "Parentheses give the number of points. Adjacent points differ by a factor $10^{0.25}$. "
        "Separated groups are listed individually. No interpolation between samples is intended.",
        "",
        "The archived detector column uses η = 0.50 and applies the three experimental cuts alone. "
        "The last two columns recompute the detector at the indicated BAU phase and additionally "
        "require the extended relative error to be ≤ 0.5 with no sampled Re ω sign change. "
        "See [§§2.2 and 3.2](solution.md) for the assumptions. The log mixing column is exact.",
        "",
        "A dash means no accepted cells. The label *cut* marks the extra IC19 IH cap "
        "U² ≤ 3 × 10⁻⁸ at 1.5 GeV. A mass and mixing pair is omitted if no column has a passing "
        "cell there. The grid covers 0.50, 0.75, 1.00 and 1.50 GeV and log₁₀(U²) = −10 to −7 in "
        "steps of 0.25. For NH at 0.50 GeV there are no accepted cells in any column.",
    ]
    for o, eta in [("IH", "1.35"), ("NH", "1.00")]:
        masks = entries[o]
        lines.extend(
            [
                "",
                f"## {o} with joint tests at η = {eta} rad",
                "",
                "| Mass [GeV] | log₁₀(U²) | U² (rounded) | Archived detector | IC19 joint | IC24 joint |",
                "|---:|---:|---:|---|---|---|",
            ]
        )
        for i, j in np.ndindex(len(M), len(lu)):
            if not any(mask[i, j].any() for mask in masks):
                continue
            cells = [describe(mask[i, j]) for mask in masks]
            if o == "IH" and M[i] == 1.5 and 10.0 ** lu[j] > 3.0e-8:
                assert not masks[1][i, j].any()
                cells[1] = "*cut*"
            values = [f"{M[i]:.2f}", f"{lu[j]:.2f}", f"{10.0 ** lu[j]:.2e}".replace("e-0", "e-")]
            lines.append("| " + " | ".join(values + cells) + " |")
        lines.append(
            "| **Cells** | | | " + " | ".join(str(int(mask.sum())) for mask in masks) + " |"
        )
    (ROOT / "reach_by_mixing.md").write_text("\n".join(lines) + "\n")


def main():
    ship = read("ship_reach")
    matched = read("matched_reach")
    grid = {}
    for label in SETS:
        for order in ORDERS:
            key = label + "_" + order
            s = read("cells_" + key)["summary"]
            grid[key] = dict(
                project(s), **{k: s[k] for k in ("tested", "real", "best", "r_x", "flip_count")}
            )
            grid[key]["source"] = "data/cells_" + key + ".json"
    archive = {o: {k: project(ship[o][k]) for k in ("full", "low", "low_IC19_cap")} for o in ORDERS}
    a = {
        "eta_rad": {order: [phase] for order, phase in matched["eta_rad"].items()},
        "U2_max": 1.0e-7,
        "IC19_IH_U2_max_at_1p5_GeV": 3.0e-8,
        "condition": (
            "Only tested cells passing the three detector cuts, with extended "
            "relative BAU error <= 0.5 and no sign reversal across sampled Re omega. "
            "The fields best and real refer to S_best and S_ext in section 3.2. "
            "The latter includes a 15 degree Dirac phase shift."
        ),
        "matched_detector_only": {
            k: {o: project(matched[k][o]["window_a_detector"]) for o in ORDERS} for k in SETS
        },
        "matched_passing": grid,
    }
    b = {
        "ordering": "IH",
        "eta_rad": [1.35],
        "U2": 1.0e-7,
        "M_GeV": [0.75, 1.0],
        "Xe136_T12_lower_bound_years": 3.8e28,
        "condition": (
            "Cancellation centers at fixed M, U2 and eta. Best includes lambda "
            "and experimental mu displacements. Extended adds NME variation "
            "and Dirac phase shifts of +/- 15 degrees."
        ),
        "central_values": {
            k: v["bb_cancel_IH_1e7"]
            for k, v in read("revision_checks")["nufit_comparison"].items()
            if k in ("IC19_hardcoded_0308", "IC24_with_SK")
        },
    }
    phase_rows = read("phase_checks")
    control = next(x for x in read("xenon_check")["rows"] if x["eta_rad"] == 0.5)
    examples = read("matched_examples")["rows"]
    phase_tests = {
        "IH_stress_test_outside_detector_reach": {
            "M_GeV": 1.0,
            "U2": 1.0e-7,
            "dM_eV": 1.0e-4,
            "statistic": phase_rows["statistic"],
            "eta_rad": [
                r["eta_rad"]
                for r in phase_rows["rows"]
                if r["M_GeV"] == 1.0 and 1.45 <= r["eta_rad"] <= 1.60
            ],
            "spread_range": phase_rows["range_at_1GeV_eta_1p45_to_1p60"],
            "source": "data/phase_checks.json",
        },
        "IH_at_measurable_splitting_IC19": [
            {k: r[k] for k in ("M_GeV", "U2", "dM_eV", "eta_rad", "real", "flip")}
            for r in examples
            if r["order"] == "IH" and r["dM_eV"] == 1.0e-5
        ],
        "IH_xenon_outside_b_IC19": {
            "eta_rad": control["eta_rad"],
            "M_GeV": control["M_GeV"],
            "U2": control["U2"],
            "s_lambda": control["components"]["lambda"],
            "extended": control["extended"],
        },
    }
    joined = ", ".join(
        f"{k.replace('_', ' ')} {envelope(r)} eV ({r['n']}/{r['tested']})" for k, r in grid.items()
    )
    result = {
        "verdict": "result",
        "scope": "partial benchmark study in the minimal 3+2 seesaw",
        "claim": (
            "Decay-time oscillations can resolve the physical Delta M of an unresolved pair. "
            "The CP asymmetries studied have estimated SNR < 1 on the Im omega >= 1 benchmark scans. "
            "We find conditional relative BAU errors <= 0.5, excluding kinetic theory uncertainty, "
            "in two sets of benchmarks. (a) Without measuring Re omega, the SHiP claim covers "
            "only passing cells at eta = 1.35 rad (IH) or eta = 1.00 rad (NH), excluding "
            "neighborhoods of BAU zeros in both orderings. (b) For IH at eta = 1.35 rad only, "
            "Mbar = 0.75 or 1.00 GeV, U^2 = 1e-7 and a hypothetical Xe-136 T_1/2 > 3.8e28 y, "
            "conditional errors are 0.16-0.44 at the cancellation centers. No continuous eta "
            "coverage is claimed. On the archived eta = 0.50 detector map with U^2 <= 1e-7, the "
            f"SHiP projections under the common cuts of (a) are {envelope(ship['IH']['low'])} eV "
            f"(IH, 0.5-1.5 GeV) and {envelope(ship['NH']['low'])} eV (NH, 0.75-1.5 GeV, "
            "no accepted cell at 0.5 GeV). The extra IC19 IH cap U^2 <= 3e-8 at 1.5 GeV raises "
            "the archived lower edge to 1.8e-8 eV. Both full-grid SHiP edges 1.0e-9 and 1.0e-4 eV "
            "require larger U^2 and are outside (a). The joint projections at the specified "
            f"BAU phases, with passing counts out of detector-selected cells, are {joined}. "
            "These are discrete envelopes. All passing NH cells have negative central Y_B. The FCC-ee 100 um full-grid projection is 5.6e-7 to 0.10 eV."
        ),
        "phase_convention": (
            "eta in radians, second PMNS column multiplied by exp(i eta), "
            "alpha_21=2 eta, alpha_31=0, xi=+1. Each eta array lists tested central values."
        ),
        "cuts": ship["cuts"],
        "archived_ship_map": {
            "eta_rad": ship["eta_rad"],
            "source": "data/fisher_maps.npz",
            "by_ordering": archive,
            "edge_U2": 10.0**-5.5,
            "full_grid_extremes_outside_a": True,
        },
        "windows": {"a": a, "b": b},
        "phase_checks": phase_tests,
        "still_open": (
            "Continuous joint reach in phase, mixing, splitting and mass, backgrounds "
            "and systematics, parameter correlations, theoretical uncertainties in "
            "the nuclear amplitudes and kinetic evolution, and forecasts beyond two singlets."
        ),
        "closest_prior_result": (
            "De Vries et al. (arXiv:2407.10560) constrain the splitting and phase "
            "combination in double-beta decay. Antusch et al. (arXiv:2308.07297) study "
            "oscillations at FCC-ee. Sandner et al. (arXiv:2305.14427) study predictivity "
            "with symmetric-phase degeneracy. Here the physical splitting is varied and "
            "conditional errors are propagated without fitting the observed BAU."
        ),
        "searches": (
            "Compared with the problem record and the above papers, with NuFIT 6.0 inputs "
            "from arXiv:2410.05380v1. The primary IC19 NH run retains sin^2(theta12) = 0.308. "
            "See section 3.2 for the 0.307 check."
        ),
        "verification": (
            "verify_revision.py checks the projections, phase diagnostics, conditional "
            "xenon errors and the arithmetic of the matched forecasts from saved samples. "
            "See solution.md sections 2.2 and 3.2 for the generators and assumptions."
        ),
        "weakest_step": (
            "Momentum-averaged kinetic equations with instantaneous sphaleron freeze-out. "
            "The detector models assume zero background. The error estimates use finite "
            "displacements on a single local phase branch and have no coverage interpretation."
        ),
    }
    write_reach()
    (ROOT / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
