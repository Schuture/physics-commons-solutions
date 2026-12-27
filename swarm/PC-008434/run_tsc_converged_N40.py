#!/usr/bin/env python3
"""Reproduce tsc_converged_N40.json with step sizes 0.5, 0.25 and 0.125 at N=40,
omega=0.02 (gap/omega=45) 1D Lutchyn-Oreg Rashba+SC MZM vs trivial ABS benchmark."""
import json
import numpy as np
from tsc_mzm_vs_abs import run_tdse, compute_hhg_metrics, tune_abs_potential


def main():
    N = 40
    t_hop, mu, alpha, Delta_b = 1.0, -2.0, 0.75, 0.75
    B_tsc, B_triv, gap = 2.4, 0.6, 0.90
    vn_edge, e_abs, Del_edge = tune_abs_potential(
        N, LN=6, offset=0, B=B_triv, mu=mu, Delta_bulk=Delta_b,
        alpha=alpha, t=t_hop, v_bracket=(-0.5, 0.0)
    )
    V_edge_abs = np.zeros(N)
    V_edge_abs[:6] = vn_edge
    V_edge_abs[-6:] = vn_edge
    V_g_tsc = np.zeros(N)
    V_g_tsc[:3] = 0.5
    V_g_tsc[-3:] = 0.5
    V_g_abs = V_edge_abs.copy()
    V_g_abs[:3] += 0.5
    V_g_abs[-3:] += 0.5

    omega, nc, A0, eps_c = 0.02, 5, 1.2, 1e-5
    xs = np.arange(N - 1) + 0.5
    p_edge = np.exp(-0.5 * (xs / 5.0) ** 2)
    p_edge *= np.sqrt(N - 1) / np.linalg.norm(p_edge)
    p_bulk = np.exp(-0.5 * ((xs - 0.5 * (N - 1)) / 5.0) ** 2)
    p_bulk *= np.sqrt(N - 1) / np.linalg.norm(p_bulk)

    res = {
        "params": {
            "N": N, "omega": omega, "nc": nc, "A0": A0, "eps_c": eps_c,
            "gap": gap, "gap_over_omega": gap / omega,
            "vn_edge": vn_edge, "E_abs": e_abs,
        },
        "runs": {},
    }

    def add(name, Bv, Dv, Vv, prof, dt, se):
        ts, js, ev, nerr = run_tdse(
            N, t_hop, mu, alpha, Bv, Dv, Vv, omega, nc, A0, eps_c, dt,
            spatial_profile=prof, sample_every=se
        )
        m = compute_hhg_metrics(ts, js, omega, gap, nc, A0, eps_c)
        m["E0"] = float(ev[2 * N])
        m["E1"] = float(ev[2 * N + 1])
        m["dt"] = dt
        m["max_norm_err"] = nerr
        res["runs"][name] = m
        print(
            f"{name:30s} dt={dt:.3f}: E0={ev[2*N]:.2e} "
            f"log10={m['log10_sub_to_above']:+5.2f} C4b={m['C_baldelli_eq4_band']:.3f}",
            flush=True,
        )

    for dt, se in [(0.5, 2), (0.25, 4), (0.125, 8)]:
        add(f"TSC_MZM_unif_dt{dt}", B_tsc, Delta_b, np.zeros(N), None, dt, se)
        add(f"Triv_ABS_unif_dt{dt}", B_triv, Del_edge, V_edge_abs, None, dt, se)
        add(f"Triv_clean_unif_dt{dt}", B_triv, Delta_b, np.zeros(N), None, dt, se)

    add("TSC_MZM_edge_dt0.25", B_tsc, Delta_b, np.zeros(N), p_edge, 0.25, 4)
    add("TSC_MZM_bulk_dt0.25", B_tsc, Delta_b, np.zeros(N), p_bulk, 0.25, 4)
    add("Triv_ABS_edge_dt0.25", B_triv, Del_edge, V_edge_abs, p_edge, 0.25, 4)
    add("Triv_ABS_bulk_dt0.25", B_triv, Del_edge, V_edge_abs, p_bulk, 0.25, 4)
    add("TSC_MZM_Vedge0.5_dt0.25", B_tsc, Delta_b, V_g_tsc, None, 0.25, 4)
    add("Triv_ABS_Vedge0.5_dt0.25", B_triv, Del_edge, V_g_abs, None, 0.25, 4)
    add("TSC_MZM_edge_dt0.125", B_tsc, Delta_b, np.zeros(N), p_edge, 0.125, 8)
    add("Triv_ABS_edge_dt0.125", B_triv, Del_edge, V_edge_abs, p_edge, 0.125, 8)
    add("Triv_clean_edge_dt0.25", B_triv, Delta_b, np.zeros(N), p_edge, 0.25, 4)
    add("Triv_clean_edge_dt0.125", B_triv, Delta_b, np.zeros(N), p_edge, 0.125, 8)
    add("Triv_clean_bulk_dt0.25", B_triv, Delta_b, np.zeros(N), p_bulk, 0.25, 4)
    add("TSC_MZM_Vedge0.5_edge_dt0.25", B_tsc, Delta_b, V_g_tsc, p_edge, 0.25, 4)
    add("Triv_ABS_Vedge0.5_edge_dt0.25", B_triv, Del_edge, V_g_abs, p_edge, 0.25, 4)

    with open("tsc_converged_N40.json", "w") as f:
        json.dump(res, f, indent=2)
    print("Saved tsc_converged_N40.json")


if __name__ == "__main__":
    main()
