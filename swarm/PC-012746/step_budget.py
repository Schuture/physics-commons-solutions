"""Water budgets for the original P1b startup and a controlled low-current step.

Run with python3 step_budget.py. Only the step cases are recomputed. For the
original start we compare directly to the first finite-time P1b record.
Use an actual 900 s hold for the nominal 0.01 -> 200 mA cm^-2 protocol.
All solution variables follow transient_mea_solver.py. Rates here are per
geometric area in mmol m^-2 s^-1, inventories in mmol m^-2.
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from model_params import F, M_H2O, RHO_W, make_case
from run_transients import COMMON
from transient_mea_solver import TransientMEASolver, _DONNAN_CACHE, membrane_water_state

DATA = Path(__file__).resolve().parent / "data"
UP = 2000.0  # A m^-2
REST = 0.1
BASE = (16, 10, 12)


def budget(s, t, y, current):
    """Reconstruct the three layer budgets independently by summing cells.

    For water in the ionomer use the implemented (dc_w/dmu)_T dmu/dt
    storage law. Compare the sum to the exterior fluxes plus reactions.
    """
    dy, d = s.evaluate_all(t, y, current)
    g = s.g
    nm, nc, ni = g.n_M, g.n_CL, g.n_ion
    dx = g.dx[:ni]
    wt = dx * g.eps_I
    c = membrane_water_state(d["mu_w"], d["T"][:ni], s.p)
    xi = float(c[-1][0])
    drag = -1e3 * xi * current / F
    assert np.isclose(drag, d["F_w_an_eod"] * 1e3, atol=1e-10, rtol=1e-13)
    r = d["r_buf"]
    b5 = 1e3 * wt * r[4]
    b12 = -1e3 * wt * (r[0] + r[1])
    b = b5 + b12
    ct = 1e3 * d["src_CT_w"]
    net = b.sum() + ct
    fa = 1e3 * d["F_w_an"]
    fm = 1e3 * d["F_w_M_CL"]
    fd = 1e3 * (d["N_L_f"][nc] + d["N_G_f"][1, nc])
    fc = 1e3 * d["F_w_DM_CH_tot"]
    ma = fa - fm + b[:nm].sum()
    cl = fm - fd + b[nm:].sum() + ct
    dm = fd - fc
    mea = fa - fc + net
    ch = fc + 1e3 * (d["F_w_CH_in"] - d["F_w_CH_out"] - d["M_L_CH"] / s.p.tau_drain)
    dmu, _, _, ds, dn, _, dc, dl = s.unpack(dy)
    store_i = 1e3 * wt * c[7] * dmu
    store_l = 1e3 * g.dx[nm:] * g.eps_p_eff * (RHO_W / M_H2O) * ds
    store_g = 1e3 * g.dx[nm:] * dn[1]
    store_p = store_l + store_g
    integrated = [
        store_i[:nm].sum(),
        store_i[nm:].sum() + store_p[:nc].sum(),
        store_p[nc:].sum(),
        1e3 * (s.p.H_CH * dc[1] + dl),
    ]
    discrepancy = float(np.max(np.abs(np.array(integrated) - [ma, cl, dm, ch])))
    assert discrepancy < 1e-7
    assert abs(b.sum() - 1e3 * d["src_B_w"]) < 1e-9
    assert abs(ma + cl + dm - mea) < 1e-9
    assert abs(fa - 1e3 * (d["F_w_an_diff"] + d["F_w_an_Kdrag"]) - drag) < 1e-9
    return {
        key: float(val)
        for key, val in {
            "t_s": t,
            "i_mA_cm2": current / 10.0,
            "xi_face": xi,
            "S_M_face": c[2][0],
            "EOD_an": drag,
            "diff_an": d["F_w_an_diff"] * 1e3,
            "F_an": fa,
            "F_M_CL": fm,
            "F_CL_DM": fd,
            "F_CH": fc,
            "R5": b5.sum(),
            "R12": b12.sum(),
            "R5_M": b5[:nm].sum(),
            "R5_CL": b5[nm:].sum(),
            "R12_M": b12[:nm].sum(),
            "R12_CL": b12[nm:].sum(),
            "CT": ct,
            "reaction": net,
            "reaction_CL": b[nm:].sum() + ct,
            "reaction_M": b[:nm].sum(),
            "net_transport": fa - fc,
            "rate_M": ma,
            "rate_CL": cl,
            "rate_DM": dm,
            "rate_MEA": mea,
            "rate_CH": ch,
            "rate_L_CL": store_l[:nc].sum(),
            "rate_L_DM": store_l[nc:].sum(),
            "GI": d["src_GI"] * 1e3,
            "LI": d["src_LI"] * 1e3,
            "GL_CL": d["src_GL_CL"] * 1e3,
            "GL_DM": d["src_GL_DM"] * 1e3,
            "F_CL_DM_liquid": d["N_L_f"][nc] * 1e3,
            "inv_MEA": d["inv_MEA_tot"] * 1e3,
            "inv_M": d["inv_I_M"] * 1e3,
            "inv_CL": 1e3 * (d["inv_I_CL"] + d["inv_V_CL"] + d["inv_L_CL"]),
            "inv_DM": 1e3 * (d["inv_V_DM"] + d["inv_L_DM"]),
            "inv_CH": 1e3 * (d["inv_V_CH"] + d["inv_L_CH"]),
            "inv_L_CH": d["inv_L_CH"] * 1e3,
            "inv_L_DM": d["inv_L_DM"] * 1e3,
            "inv_L_CL": d["inv_L_CL"] * 1e3,
            "lam_min": d["lam_min"],
            "T_CL_max_C": d["T_CL_max"] - 273.15,
            "s_CL_cell_mean": d["s_CL_avg"],
            "s_CL": np.average(d["s"][:nc], weights=g.dx[nm:ni]),
            "s_DM": d["s_DM_avg"],
            "HCO3_CL_M": np.average(d["c_ion"][3, nm:], weights=dx[nm:]) / 1e3,
            "max_layer_rate_error": discrepancy,
        }.items()
    }


def profiles(s, sol, current):
    """Cell means at selected times, retaining cell faces for volume weights."""
    g = s.g
    out = []
    for t, y in zip(sol.t, sol.y.T):
        if t not in (0.0, 0.001, 0.01, 0.1, 1.0, 10.0, 300.0):
            continue
        _, d = s.evaluate_all(t, y, current)
        out.append(
            {
                "t_s": float(t),
                "lambda_M": d["lam"][: g.n_M].tolist(),
                "lambda_CL": d["lam"][g.n_M :].tolist(),
                "s_CL": d["s"][: g.n_CL].tolist(),
                "s_DM": d["s"][g.n_CL :].tolist(),
                "T_C": (d["T"] - 273.15).tolist(),
            }
        )
    return out


def integrated_check(rows, times, target):
    """Separate quadrature resolution from solver step-size control.

    Use nested grids of output times from the *same* BDF solution. Compare
    the reconstructed inventory change with the integral of the external
    flux difference plus all reactions. Sum the layers separately as well.
    """
    out = {}
    sample = {r["t_s"]: r for r in rows}
    for stride in (4, 2, 1):
        selected = np.unique(np.r_[times[::stride], target])
        for end in (0.001, 300.0):
            te = selected[selected <= end]
            b = [sample[t] for t in te]
            checks = {}
            for key in ("M", "CL", "DM", "MEA", "CH"):
                change = b[-1]["inv_" + key] - b[0]["inv_" + key]
                integral = float(np.trapezoid([r["rate_" + key] for r in b], te))
                checks[key] = {
                    "change_mmol_m2": change,
                    "integral_mmol_m2": integral,
                    "residual_mmol_m2": change - integral,
                }
            out.setdefault(f"{end:g}s", []).append(
                {
                    "log_intervals": (len(times) - 1) // stride,
                    "samples": len(te),
                    "by_domain": checks,
                }
            )
    return out


def analyze_step(grid=BASE, hold_s=900.0, rtol=1e-6, method="BDF", full=True):
    # Isolate independent runs from the temperature-rounded BC lookup cache.
    _DONNAN_CACHE.clear()
    s = TransientMEASolver(make_case("hydrated", **COMMON), *grid, graded=True, stretch=5.0)
    y = s.initial_equilibrium_state()
    opts = dict(rtol=rtol, atol=1e-2 * rtol, method=method, max_wall_s=300.0)
    out = {"grid": list(grid), "hold_s": hold_s, "rtol": rtol, "method": method}
    if hold_s > 0:
        pre = s.solve_transient(y, (0.0, hold_s), lambda t: REST, **opts)
        y = pre.y[:, -1]
        out["before"] = budget(s, 0.0, y, REST)
    # Both sides of a current discontinuity have the same state. The
    # boundary flux must be re-evaluated with the new imposed current.
    end = 300.0 if full else 0.01
    target = np.array([0.0, 1e-6, 1e-5, 0.0001, 0.001, 0.01, 0.1, 1.0, 5.0, 10.0, 30.0, 300.0])
    times = np.geomspace(1.0e-7, end, 961 if full else 241)
    te = np.unique(np.r_[target[target <= end], times])
    sol = s.solve_transient(y, (0.0, end), lambda t: UP, t_eval=te, **opts)
    rows = [budget(s, t, yy, UP) for t, yy in zip(sol.t, sol.y.T)]
    out["up"] = [r for r in rows if r["t_s"] in target]
    out["max_layer_rate_error"] = max(r["max_layer_rate_error"] for r in rows)
    out["R5_plus_CT_1ms"] = next(r["R5"] + r["CT"] for r in rows if r["t_s"] == 0.001)
    if full:
        out["cell_faces_um"] = (s.g.x_faces * 1e6).tolist()
        out["up_profiles"] = profiles(s, sol, UP)
        out["integrated_check"] = integrated_check(rows, times, target)
        # Bracket first sample reaching 90% of the 0-to-300 s change.
        times = {}
        for key in ["HCO3_CL_M", "T_CL_max_C", "lam_min", "s_CL"]:
            values = np.array([r[key] for r in rows])
            frac = (values - values[0]) / (values[-1] - values[0])
            idx = np.flatnonzero(frac >= 0.9)[0]
            times[key] = [float(te[idx - 1]), float(te[idx])]
        out["tau90_brackets_s"] = times
        out["up_trace"] = {
            key: [r[key] for r in rows]
            for key in (
                "t_s",
                "EOD_an",
                "diff_an",
                "F_an",
                "F_CH",
                "R5",
                "CT",
                "reaction",
                "rate_MEA",
                "rate_CL",
                "rate_L_CL",
                "lam_min",
                "T_CL_max_C",
                "s_CL",
                "s_DM",
                "inv_M",
                "inv_CL",
                "inv_DM",
                "inv_CH",
                "R12",
                "rate_CH",
                "F_M_CL",
                "F_CL_DM",
                "HCO3_CL_M",
                "rate_M",
                "rate_DM",
                "inv_MEA",
            )
        }
        # Off-step times are relative to the 300 s interruption.
        off = s.solve_transient(sol.y[:, -1], (0.0, 300.0), lambda t: REST, t_eval=target, **opts)
        out["down_profiles"] = profiles(s, off, REST)
        out["down"] = [budget(s, t, yy, REST) for t, yy in zip(off.t, off.y.T)]
    print(grid, hold_s, method, rtol)
    for b in out["up"]:
        if b["t_s"] in [0, 0.001, 300]:
            print(
                " t={t_s:g}  an={F_an:+.6f} CH={F_CH:+.6f} R5={R5:+.6f} "
                "R12={R12:+.6f} CT={CT:+.6f} net={reaction:+.6f} "
                "dMEA={rate_MEA:+.6f}".format(**b),
                flush=True,
            )
    return out


def main():
    cases = {
        "initial_start": analyze_step(hold_s=0, rtol=1e-5, full=False),
        "held_step": analyze_step(),
        "held_step_finer": analyze_step((32, 20, 20)),
        "held_step_radau": analyze_step(rtol=1e-7, method="Radau", full=False),
    }
    # The two stored starts use different initial conditions and must not
    # be compared as if they were samples of the same transient.
    with (DATA / "transients_protocols.json").open() as f:
        tr = json.load(f)["P1_current_steps"]["sharp_steps_0_200_0"]["hydrated_50um"]["trajectory"]
    i = tr["t_s"].index(0.001)
    ref = next(r for r in cases["initial_start"]["up"] if r["t_s"] == 0.001)
    archived = {
        "EOD_an": tr["F_w_an_eod_mmol"][i],
        "F_an": tr["F_w_an_mmol"][i],
        "F_CH": tr["F_w_CH_tot_mmol"][i],
        "R5": tr["src_B_R5_mmol"][i],
        "CT": tr["src_CT_w_mmol"][i],
        "R12": tr["src_B_w_mmol"][i] - tr["src_B_R5_mmol"][i],
        "reaction": tr["src_B_w_mmol"][i] + tr["src_CT_w_mmol"][i],
    }
    archived["rate_MEA"] = archived["F_an"] - archived["F_CH"] + archived["reaction"]
    delta = max(abs(ref[k] - v) for k, v in archived.items())
    assert delta < 0.002, "Original and rerun initial starts disagree"
    result = {
        "units": "currents mA cm^-2, time s within each segment, rates mmol m^-2 s^-1, inventories mmol m^-2",
        "F_C_mol": F,
        "xi_L": 1.0,
        "xi_V": 0.5,
        "EOD_pure_liquid": -1e3 * UP / F,
        "original_1ms": archived,
        "max_original_rerun_difference_1ms": delta,
        **cases,
    }
    with (DATA / "step_budget.json").open("w") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
