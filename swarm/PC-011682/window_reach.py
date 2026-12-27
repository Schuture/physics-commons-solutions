#!/usr/bin/env python3
"""Reproduce the SHiP projections for PC-011682, section 2.2.

The archived detector maps use eta=0.50 for BOTH orderings.  Project them
without reinterpreting their phase.  In a second step, calculate fresh
maps on the same restricted grid with the phases used for the BAU tests.
All logdM axes are log10(Delta M / eV).  No nearest-point assignment.
"""

import argparse
import json
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"
ETA = {"IH": 1.35, "NH": 1.00}
CUTS = {"CR_rel_max": 0.2, "SNR_Maj_min": 3.0, "SNR_Dir_min": 3.0}
CFG = dict(
    N_pot=6e20,
    L_min=35.0,
    L_max=85.0,
    sigma_L=0.2,
    sigma_p=0.01,
    D_ship=0.4,
    n_true=400,
    n_p=32,
    n_bins=80,
)


def gate(cr, sm, sd):
    return (cr <= CUTS["CR_rel_max"]) & (sm >= CUTS["SNR_Maj_min"]) & (sd >= CUTS["SNR_Dir_min"])


def low_mass_cap(M, U2, strict_ih=False):
    """2D mask on the actual grid, including U^2=1e-7 exactly."""
    cap = np.where((M == 1.5) & strict_ih, 3e-8, 1e-7)
    return (M[:, None] <= 1.5) & (U2[None, :] <= cap[:, None])


def bounds(x):
    return [float(np.min(x)), float(np.max(x))] if len(x) else None


def project(M, U2, dM, select, max_mass=1.5):
    """Use only accepted cells, including for mu, and preserve empty rows."""

    def row(mask):
        i, j, k = np.nonzero(mask)
        return dict(
            n=int(i.size),
            U2=bounds(U2[j]),
            dM_eV=bounds(dM[k]),
            mu=bounds(dM[k] / (1.0e9 * M[i])),
            dM_axis_indices=sorted(set(k.tolist())),
        )

    out = row(select)
    out["by_mass"] = [
        dict(M_GeV=float(m), **row(select & (M[:, None, None] == m))) for m in M if m <= max_mass
    ]
    return out


def archived():
    with np.load(DATA / "fisher_maps.npz", allow_pickle=False) as f:
        M, U2, dM = f["ship_M"], 10.0 ** f["ship_logU2"], 10.0 ** f["ship_logdM"]
        result = {"source": "fisher_maps.npz", "eta_rad": 0.50, "cuts": CUTS}
        for order in ETA:
            cr, sm, sd = [f["ship_" + key + order] for key in ("", "sm_", "sd_")]
            accept = gate(cr, sm, sd)
            low = accept & low_mass_cap(M, U2)[:, :, None]
            capped = accept & low_mass_cap(M, U2, order == "IH")[:, :, None]
            edges = {}
            for edge in [1e-9, 1e-4]:
                (k,) = np.flatnonzero(np.isclose(dM, edge, rtol=1e-12, atol=0))
                i, j = np.nonzero(accept[:, :, k])
                edges[str(edge)] = [
                    dict(
                        M_GeV=float(M[a]),
                        U2=float(U2[b]),
                        CR_rel=float(cr[a, b, k]),
                        SNR_Maj=float(sm[a, b, k]),
                        SNR_Dir=float(sd[a, b, k]),
                    )
                    for a, b in zip(i, j)
                ]
            result[order] = dict(
                full=project(M, U2, dM, accept, max_mass=M.max()),
                low=project(M, U2, dM, low),
                low_IC19_cap=project(M, U2, dM, capped),
                edges=edges,
            )
    return result


def point_fisher(order, M, U2, dM_eV, eta, **overrides):
    """SHiP or FCC-ee at the stated parameters, with no nearest-grid lookup."""
    import osc_fisher_mle as osc

    experiment = "SHiP" if M <= 4.8 else "FCCee"
    cfg = (
        CFG
        if experiment == "SHiP"
        else dict(
            N_Z=5e12,
            L_min=1.0e-4,
            L_max=1.5,
            sigma_L=2e-5,
            sigma_p=0.001,
            n_true=600,
            use_2d_angle=True,
        )
    )
    cr, sm, sd, nev, _ = osc.make_grid_map(
        experiment, order, eta, [M], [np.log10(U2)], [np.log10(dM_eV)], dict(cfg, **overrides)
    )
    cr, sm, sd, nev = [a.item() for a in (cr, sm, sd, nev)]
    return dict(
        experiment=experiment,
        CR_rel=cr if np.isfinite(cr) else None,
        SNR_Maj=sm,
        SNR_Dir=sd,
        N_exp=nev,
        detector_pass=bool(gate(cr, sm, sd)),
    )


def matched():
    import osc_fisher_mle as osc
    import revision_checks as rev
    import hnl_rates as hr

    with np.load(DATA / "fisher_maps.npz", allow_pickle=False) as f:
        M, lu, ld = f["ship_M"], f["ship_logU2"], f["ship_logdM"]
    M, lu = M[M <= 1.5], lu[lu <= -7.0]
    U2, dM = 10.0**lu, 10.0**ld
    arrays = dict(M=M, logU2=lu, logdM=ld)
    result = dict(eta_rad=ETA, cfg=CFG, cuts=CUTS)
    try:
        for label, params in [("IC19", rev.IC19_HARDCODED), ("IC24", rev.NUFIT60_IC24_SK)]:
            rev.set_nufit(params)
            result[label] = {}
            for order, eta in ETA.items():
                cr, sm, sd, nev, _ = osc.make_grid_map("SHiP", order, eta, M, lu, ld, CFG)
                name = label + "_" + order
                accept = gate(cr, sm, sd)
                capped = accept & low_mass_cap(M, U2, name == "IC19_IH")[:, :, None]
                for key, arr in dict(cr=cr, sm=sm, sd=sd, nev=nev, selected=capped).items():
                    arrays[name + "_" + key] = arr
                result[label][order] = dict(
                    fractions=hr.flavor_fractions_leading(order, eta).tolist(),
                    low=project(M, U2, dM, accept),
                    window_a_detector=project(M, U2, dM, capped),
                )
                print(
                    name,
                    "eta",
                    eta,
                    "low",
                    int(accept.sum()),
                    "capped",
                    int(capped.sum()),
                    result[label][order]["window_a_detector"]["dM_eV"],
                    flush=True,
                )
    finally:
        rev.set_nufit(rev.IC19_HARDCODED)
    np.savez_compressed(DATA / "matched_fisher.npz", **arrays)
    return result


def save(name, d):
    (DATA / name).write_text(json.dumps(d, indent=2, allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--archived-only",
        action="store_true",
        help="Only project the supplied detector grid. Requires NumPy alone.",
    )
    options = p.parse_args()
    out = archived()
    for order in ETA:
        for key in ("full", "low", "low_IC19_cap"):
            r = out[order][key]
            print(order, key, r["n"], r["dM_eV"], r["mu"], flush=True)
    save("ship_reach.json", out)
    if not options.archived_only:
        save("matched_reach.json", matched())


if __name__ == "__main__":
    main()
