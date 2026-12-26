"""Compare the Fig. 6e transfer with the Fig. 5c data, without a velocity fit.

All legacy controls are confined to this comparison. No legacy law enters
the revised phase diagram, sweep or uncertainty propagation.
"""

import csv
from dataclasses import asdict, replace
import json
import math

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import brentq

if __package__:
    from .wall_kinetics import (
        DIGITIZED,
        HERE,
        A_BLUE,
        A_RED,
        C_RED,
        H_RED,
        DS_FIT,
        DS_REF,
        F_REF,
        KB_EV,
        wall_law,
        dw_velocity,
    )
else:
    from wall_kinetics import (
        DIGITIZED,
        HERE,
        A_BLUE,
        A_RED,
        C_RED,
        H_RED,
        DS_FIT,
        DS_REF,
        F_REF,
        KB_EV,
        wall_law,
        dw_velocity,
    )


def laws(T=300.0):
    current = wall_law(T)
    # Old half-cell slope from gamma=7.525 meV/A, C=0.0306 eV at
    # the nominal offset, no lambda mapping. The old cap never applies
    # to ds=0.14 meV/A^2 in the digitized temperature range.
    g_old = wall_law(T, gamma300_eVA=0.007525, lambda_half=1.0)
    old = replace(g_old, A=0.5 * g_old.B, C=0.0306 * (1 - T / 900.0) / (2.0 / 3.0))
    return {
        "posted": old,
        "posted_C0": replace(old, C=0.0),
        "slope_only_control": replace(old, A=current.A),
        "red_unmapped": wall_law(T, lambda_half=1.0),
        "corrected": current,
        "red_exact_offset": wall_law(T, ds_eVA2=DS_FIT),
        "PRX_empirical": wall_law(T, mode="prx_mu2"),
    }


def ramp_G(law, rho=1.0e8, S=2.0e4, n_grid=None):
    """Wall-only root. The optional grid repeats the original trapezoid and
    linear interpolation at E_max=2, in MV/cm. Fresh switching is negligible
    at these fields (see the combined ramp in results_crossover.json)."""
    target = S * math.log(2) / (2 * rho)
    if n_grid:
        es = np.linspace(0.0, 2.0, n_grid)
        v = [law.velocity(e) for e in es]
        return float(np.interp(target, cumulative_trapezoid(v, es, initial=0.0), es))
    return float(brentq(lambda E: law.integral(E) - target, 0.0, 2.0, xtol=1e-14))


def compare_ramp():
    rows = {}
    for label, law in laws().items():
        rows[label] = dict(
            parameters=asdict(law),
            v_045_m_s=law.velocity(0.45),
            Ec_G_grid500=ramp_G(law, n_grid=500),
            Ec_G=ramp_G(law),
        )

    def change(start, end, key):
        return 100 * (rows[end][key] / rows[start][key] - 1)

    return {
        "conditions": "300 K, 1 kHz, E_ref=5 MV/cm, rho=1e8 m^-1, ds=0.14 meV/A^2 except exact_offset",
        "cases": rows,
        "relative_change_percent": {
            "turn_on_posted_C_only_grid500": change("posted_C0", "posted", "Ec_G_grid500"),
            "replace_only_A_hold_posted_C": change("posted", "slope_only_control", "Ec_G"),
            "replace_pair_at_lambda1": change("posted", "red_unmapped", "Ec_G"),
            "apply_lambda_half_after_pair": change("red_unmapped", "corrected", "Ec_G"),
            "posted_to_corrected": change("posted", "corrected", "Ec_G"),
        },
    }


def full_cell_factor():
    """A counterfactual control for the uncalibrated full-cell mapping."""
    rows = []
    for ds in (0.14, 0.26, 0.80):
        for lb in (1.0, 0.5):
            law = wall_law(ds_eVA2=ds * 0.001, lambda_full=lb)
            ec = ramp_G(law)
            rows.append(
                dict(
                    offset_meVA2=ds,
                    lambda_half=0.5,
                    lambda_full=lb,
                    Ec_G=ec,
                    branch_at_Ec=law.active(ec),
                    lower_crossing=law.crossings()[0],
                )
            )
    return rows


def offset_constant_control():
    """Apply only the old extrapolation rule for C at 0.26 with the new fit."""
    law = wall_law(ds_eVA2=0.00026)
    scaled = replace(law, C=min(0.20, law.C * 0.26 / 0.14))
    return dict(
        offset_meVA2=0.26,
        C_eV=scaled.C,
        Ec_G=ramp_G(scaled),
        lower_crossing=scaled.crossings()[0],
        Ec_G_fixed_C=ramp_G(law),
    )


def md_rows():
    source = json.loads(DIGITIZED.read_text())
    data = source["dw_mech_c_v_md"]
    red_fields = [1.0 / x for x, _ in source["dw_lgd_e_red_dots"]]
    rows = []
    for temp, pts in data.items():
        T = float(temp)
        for invE2, v in pts:
            E = invE2 ** (-0.5)
            row = dict(T_K=T, inv_E2=invE2, E_MVcm=E, v_MD_m_s=v)
            row.update({key: law.velocity(E) for key, law in laws(T).items()})
            row["ln_corrected_over_MD"] = math.log(row["corrected"] / v)
            law = wall_law(T)
            row["active"] = law.active(E)
            row["within_red_field_range"] = min(red_fields) <= E <= max(red_fields)
            row["modeled_U_half_eV"] = law.barriers(E)[0]
            # The inverse is conditional on the same mapping and attempt
            # speed. It is a diagnostic, never an input to the field sweep.
            row["implied_U_half_from_MD_eV"] = law.thermal * math.log(law.v0 / v) / law.lambda_half
            assert math.isclose(row["corrected"], dw_velocity(E, T), rel_tol=1.0e-14)
            rows.append(row)
    return rows


def stats(rows, key):
    obs = np.array([r["v_MD_m_s"] for r in rows])
    pred = np.array([r[key] for r in rows])
    res = np.log(pred / obs)
    return dict(
        n=len(obs),
        rmse_lnv=float(np.sqrt(np.mean(res**2))),
        log_bias=float(res.mean()),
        geometric_ratio_pred_MD=float(np.exp(res.mean())),
        min_ratio=float(min(pred / obs)),
        max_ratio=float(max(pred / obs)),
        rmse_m_s=float(np.sqrt(np.mean((pred - obs) ** 2))),
        mae_m_s=float(np.mean(abs(pred - obs))),
        n_below=int(sum(pred < obs)),
    )


def audit():
    rows = md_rows()
    temps = sorted(set(r["T_K"] for r in rows))
    law = wall_law()
    red = json.loads(DIGITIZED.read_text())["dw_lgd_e_red_dots"]
    in_range = [r for r in rows if r["within_red_field_range"]]
    md_fields = [r["E_MVcm"] for r in rows]
    red_fields = [1.0 / x for x, _ in red]
    # Keep nominal and digitized fields separate. Use the exact dot for
    # required scalings and the reported mismatch.
    near = min((r for r in rows if r["T_K"] == 300.0), key=lambda r: abs(r["E_MVcm"] - 0.45))
    E, obs, v = (near[k] for k in ("E_MVcm", "v_MD_m_s", "corrected"))
    u_half, u_full = law.barriers(E)
    ln_target = math.log(law.v0 / obs)
    delta = math.log(obs / v)
    point = {
        "nearest_digitized": near,
        "nominal_E_045": {key: model.velocity(0.45) for key, model in laws().items()},
        "bare_U_half_eV": u_half,
        "bare_U_full_eV": u_full,
        "Ecorr_effective_activation_field_MVcm": E * math.sqrt(math.log(law.v0 / v)),
        "EMD_effective_activation_field_MVcm": E * math.sqrt(ln_target),
        "MD_over_corrected": obs / v,
        "excess_exponent": delta,
        "excess_in_velocity_activation_energy_eV": delta * KB_EV * 300.0,
        "lambda_half_if_only_lambda_changed": law.thermal * ln_target / u_half,
        "v0_m_s_if_only_prefactor_changed": law.v0 * obs / v,
    }
    return {
        "description": "E=x^(-1/2) with x the Fig. 5c abscissa. RMSE_lnv and log_bias use ln(predicted/MD). No Fig. 5c refit.",
        "paired_fit": dict(
            A_blue=A_BLUE,
            A_red=A_RED,
            C_red=C_RED,
            h_red=H_RED,
            ds_fit_meVA2=1.0e3 * DS_FIT,
            h_nominal=DS_REF / F_REF,
        ),
        "aggregate": {key: stats(rows, key) for key in laws()},
        "by_temperature_corrected": {
            int(t): stats([r for r in rows if r["T_K"] == t], "corrected") for t in temps
        },
        "field_coverage": {
            "red_MVcm": [min(red_fields), max(red_fields)],
            "MD_MVcm": [min(md_fields), max(md_fields)],
            "MD_min_300K_MVcm": min(r["E_MVcm"] for r in rows if r["T_K"] == 300.0),
            "MD_inside_red_field_range": stats(in_range, "corrected"),
            "temperatures_inside_red_field_range": sorted(set(r["T_K"] for r in in_range)),
            "note": "Field overlap only. The temperature transfer still applies.",
        },
        "example_300K": point,
        "ramp_comparison": compare_ramp(),
        "full_cell_factor_control": full_cell_factor(),
        "scaled_C_control": offset_constant_control(),
    }, rows


if __name__ == "__main__":
    results, records = audit()
    (HERE / "results_velocity.json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n"
    )
    with (HERE / "velocity_comparison.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    print("Compared", len(records), "Fig. 5c speeds.")
    print("All points:", results["aggregate"]["corrected"])
    print("300 K:", results["example_300K"])
    for label, r in results["ramp_comparison"]["cases"].items():
        print(f"{label:18s} v(0.45)={r['v_045_m_s']:8.3f} m/s, Ec_G={r['Ec_G']:.6f} MV/cm")
