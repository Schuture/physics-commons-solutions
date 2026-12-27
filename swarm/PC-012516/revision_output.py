"""Machine-readable summary and review tables, extracted from the same run."""
import csv
import json
from pathlib import Path


def _keep(row, *keys):
    return {k: row[k] for k in keys}


def write_revision(directory, results):
    directory = Path(directory)
    phases = results["part1_zak_quantization"]["lorentz"]
    gap = results["matter_gap_T4"]
    for name, rows in (("table_zak_comparison", phases),
                       ("table_matter_thresholds", gap["fixed_w"]),
                       ("table_matter_edges", gap["fixed_g"])):
        with (directory / (name + ".csv")).open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    photon = results["part2_hopfield_dichotomy"]["cases"]["Clean_photon_incomp_T6"]
    sweep = [r for r in phases if r["series"] in {"main", "sweep"} and r["g"] > 0.]
    summary = {
        "problem_id": "PC-012516",
        "title": "Field-dependent Zak phases and local loss thresholds in a Lorentz photonic time crystal",
        "status": "partial result",
        "claim": (
            "In this symmetric single-resonance model the reported drift is a property of the "
            "electric-field Wilson loop. The isospectral magnetic-field loop is quantized "
            "for a simple closed band at a symmetry centre. Loss of real-mode dominance "
            "and local coalescence depend on momentum. Weak damping increases the finite "
            "interface contrast in the stated photon-like example."
        ),
        "model": {"w0": [1.5, 2.5], "T1_over_T": .5, "wp": 1., "sigma": 0.},
        "band_1_T4": {
            "operators": {"E": "D^2 eps_eff", "H": "D eps_eff D"},
            "phase_units": "pi",
            "d": "distance to nearest integer in units of pi",
            "contour": "Omega=x-i*g/4, material 1 centred at time zero",
            "band_rank_zero_based": 1,
            "M": 14, "N_omega": 160,
            "positive_loss_grid": [min(r["g"] for r in sweep), max(r["g"] for r in sweep)],
            "positive_loss_count": len(sweep),
            "max_d_H_pi": max(r["d_H_pi"] for r in sweep),
            "max_d_H_at_g": max(sweep, key=lambda r: r["d_H_pi"])["g"],
            "rows": [_keep(r, "g", "alpha", "theta_E_pi", "theta_H_pi", "d_E_pi", "d_H_pi")
                     for r in phases if r["series"] == "main"]},
        "matter_gap_T4": {
            "definition": "two distinct negative real multipliers and a nonreal conjugate pair",
            "lossless_w_edges": gap["lossless_edges"],
            "g_step_original": gap["g_step"],
            "g_dom_null": "no separate crossover resolved before local coalescence",
            "fixed_w": [_keep(r, "w", "g_grow", "g_dom", "g_close", "f_gap", "g_grow_grid",
                              "g_dom_grid", "g_close_grid")
                        for r in gap["fixed_w"] if r["w"] in (.622, .749, .8, .83)],
            "fixed_g": [r for r in gap["fixed_g"] if r["g"] in (.1025, .35, .40, .43, .435)],
            "numerical_landmarks": gap["landmarks"]},
        "photon_example_T6": {
            "cycles_each_side": 20, "input_direction": [1, 1, 1, 1],
            "contrast": "Euclidean state norm at interface over max(start, minimum after)",
            "w_mid": "fixed reference momentum",
            "w_c": "momentum selected by a separate overlap search",
            "rows": [_keep(r, "g", "w_mid", "fixed_contrast_min", "fixed_contrast_end",
                           "w_c", "iface_gen_contrast_min", "iface_gen_contrast_end")
                     for r in photon if r["g"] in (0., .05)]},
        "open": [
            "A physical bulk-boundary correspondence relating a specified band phase to scattering.",
            "Generality beyond the tested model, readout, inputs and disorder scans."
        ],
        "data": "results_pc012516.json",
        "issue": "issue.md"
    }
    with (directory / "result.json").open("w") as f:
        json.dump(summary, f, indent=2, allow_nan=False)
        f.write("\n")
