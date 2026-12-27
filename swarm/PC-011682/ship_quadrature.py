#!/usr/bin/env python3
"""Independent SHiP quadrature for the low-mass, low-mixing grid of §2.2.

Share the width and production functions with the original model. Compute
the decay weights, tagged probabilities, log-frequency Fisher information
and two expected log likelihood ratios without using the map generator.
The phase kernels are common to all mixings, orderings and data sets.
"""

import json
from pathlib import Path
import numpy as np
import hnl_rates as hr
import revision_checks as rev

DATA = Path(__file__).resolve().parent / "data"
SETS = {
    "archive_IH": (rev.IC19_HARDCODED, "IH", 0.50),
    "archive_NH": (rev.IC19_HARDCODED, "NH", 0.50),
    "IC19_IH": (rev.IC19_HARDCODED, "IH", 1.35),
    "IC19_NH": (rev.IC19_HARDCODED, "NH", 1.00),
    "IC24_IH": (rev.NUFIT60_IC24_SK, "IH", 1.35),
    "IC24_NH": (rev.NUFIT60_IC24_SK, "NH", 1.00),
}


def counts(M, u, ell, wp, invboost):
    """Event weights indexed by input set, mixing, momentum and position."""
    rows = []
    for params, order, phase in SETS.values():
        rev.set_nufit(params)
        f = hr.flavor_fractions_leading(order, phase)
        for mixing in u:
            ua = mixing * f
            length = hr.HBAR_C_GEV_M / hr.hnl_total_width(M, ua / 2.0)
            assert np.max(85 * invboost) < 5 * length  # no lifetime truncation here
            prob = np.exp(-35 * invboost / length) * (-np.expm1(-50 * invboost / length))
            n = 0.10 * hr.ship_produced_hnls(M, ua, N_pot=6.0e20)
            e = np.exp(-ell / length)
            rows.append((n * wp * prob)[:, None] * e / e.sum(axis=1, keepdims=True))
    return np.asarray(rows).reshape(len(rows), -1)


def integrate(M, u, dm, np_mom, ntime):
    """Integrate in log momentum and lab displacement, both by midpoints."""
    logp = np.log(5.0) + (np.arange(np_mom) + 0.5) * np.log(250.0 / 5.0) / np_mom
    wp = np.exp(-0.5 * ((logp - np.log(30.0) + 0.65**2 / 2) / 0.65) ** 2)
    wp /= wp.sum()
    ib = M / np.exp(logp)
    L = 35.0 + (np.arange(ntime) + 0.5) * 50.0 / ntime
    ell = ib[:, None] * L
    counts_matrix = counts(M, u, ell, wp, ib)
    n = counts_matrix.sum(axis=1)
    d = 0.4
    var = (0.20 * ib[:, None]) ** 2 + (0.01 * ell) ** 2
    z_values = []
    for gap in dm:
        k = gap * 1.0e-9 / hr.HBAR_C_GEV_M
        phi = k * ell
        v = k**2 * var
        scale = d * np.exp(-0.5 * v)
        A = scale * np.cos(phi)
        dlog = -(scale * phi * np.sin(phi) + A * v)
        info = dlog**2 / (1.0 - A**2)
        z0 = (1.0 + A) * np.log1p(A) + (1.0 - A) * np.log1p(-A)
        zd = z0 - (1.0 + A) * np.log1p(d) - (1.0 - A) * np.log1p(-d)
        moments = np.stack([info, z0, zd]).reshape(3, -1)
        z_values.append(counts_matrix @ moments.T)
    values = np.stack(z_values, axis=1)
    values[n < 1.0] = 0.0
    fisher, maj, direct = np.moveaxis(values, -1, 0)
    passed = (fisher >= 25.0) & (maj >= 9.0) & (direct >= 9.0)
    return (passed.reshape(len(SETS), len(u), len(dm)), n.reshape(len(SETS), len(u)))


def main():
    inputs = {}
    with (
        np.load(DATA / "fisher_maps.npz", allow_pickle=False) as a,
        np.load(DATA / "matched_fisher.npz", allow_pickle=False) as b,
    ):
        m, lu, ld = b["M"], b["logU2"], b["logdM"]
        for name in SETS:
            if name.startswith("archive"):
                o = name[-2:]
                cr, sm, sd, counts0 = [
                    a["ship_" + pref + o][: len(m), : len(lu)] for pref in ("", "sm_", "sd_", "N_")
                ]
            else:
                cr, sm, sd, counts0 = [b[name + "_" + tag] for tag in ("cr", "sm", "sd", "nev")]
            inputs[name] = ((cr <= 0.20) & (sm >= 3) & (sd >= 3), counts0)
    masks, summary = {}, []
    try:
        for np_mom, ntime in [(32, 400), (64, 800), (128, 1600)]:
            measurements = [integrate(M, 10.0**lu, 10.0**ld, np_mom, ntime) for M in m]
            for j, name in enumerate(SETS):
                orig, counts0 = inputs[name]
                refined = np.stack([s[j] for s, n in measurements])
                counts1 = np.stack([n[j] for s, n in measurements])
                if np_mom == 32:
                    np.testing.assert_allclose(counts1, counts0, rtol=1.0e-6, atol=0.0)
                    assert np.array_equal(refined, orig), name
                select = np.ones_like(orig)
                if name == "IC19_IH":
                    select[(m[:, None] == 1.5) & (10.0 ** lu[None, :] > 3.0e-8)] = False
                accepted = refined & select
                change = (refined != orig) & select
                gaps = 10.0 ** ld[np.where(accepted)[2]]
                masks[f"{name}_{np_mom}"] = accepted
                summary.append(
                    dict(
                        name=name,
                        n_p=np_mom,
                        n_true=ntime,
                        count=int(accepted.sum()),
                        dM_eV=[float(gaps.min()), float(gaps.max())],
                        changed_indices=np.argwhere(change).tolist(),
                    )
                )
                print(
                    np_mom,
                    ntime,
                    name,
                    accepted.sum(),
                    "changed",
                    change.sum(),
                    gaps.min(),
                    gaps.max(),
                    flush=True,
                )
    finally:
        rev.set_nufit(rev.IC19_HARDCODED)
    np.savez_compressed(DATA / "ship_quadrature.npz", **masks)
    (DATA / "ship_quadrature.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
